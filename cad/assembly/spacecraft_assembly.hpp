#pragma once

#include "cad/assembly/component_node.hpp"
#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "core/math/transforms.hpp"
#include "core/math/vec3.hpp"
#include "physics/mass_properties/mass_properties.hpp"

#include <cmath>
#include <cstddef>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace warpcad::cad {

struct ResolvedThruster {
    std::string name{};
    math::Vec3 position_in_s_m{};
    math::Vec3 force_dir_in_s{};          // unit vector of force applied on spacecraft in f_s/f_cm
    math::Vec3 lever_arm_in_cm_m{};       // r_t_s - r_cm_s
    math::Vec3 unit_torque_per_n_m{};     // lever_arm_in_cm_m cross force_dir_in_s (n*m per n)
    double max_thrust_vac_n = 0.0;        // authoritative value from thruster mount
    double isp_vac_s = 0.0;               // authoritative value from thruster mount
    std::size_t linked_tank_index = ThrusterMount::kNoTank;
};

struct AssemblyMassState {
    double dry_mass_kg = 0.0;
    double propellant_mass_kg = 0.0;
    double total_mass_kg = 0.0;
    math::Vec3 com_in_s_m{};
    math::Mat3 inertia_cm_kg_m2 = math::Mat3::zero();
    std::vector<ResolvedThruster> thrusters{};
};

struct StructuralDatumState {
    math::Vec3 position_i_m{};
    math::Vec3 velocity_i_m_s{};
};

// reconstruct structural cad datum f_s state from instantaneous com state in f_i
inline StructuralDatumState reconstruct_structural_datum(const math::Vec3& r_cm_i_m,
                                                         const math::Vec3& v_cm_i_m_s,
                                                         const math::Quat& q_bi,
                                                         const math::Vec3& omega_b_rad_s,
                                                         const math::Vec3& com_in_s_m,
                                                         const math::Vec3& com_dot_in_s_m_s = {}) {
    if (!r_cm_i_m.is_finite() || !v_cm_i_m_s.is_finite() || !q_bi.is_unit(1e-9) ||
        !omega_b_rad_s.is_finite() || !com_in_s_m.is_finite() || !com_dot_in_s_m_s.is_finite()) {
        throw std::domain_error("invalid input to reconstruct_structural_datum");
    }
    const math::Vec3 r_s_i = r_cm_i_m - q_bi.rotate(com_in_s_m);
    const math::Vec3 v_rel_b = omega_b_rad_s.cross(com_in_s_m) + com_dot_in_s_m_s;
    const math::Vec3 v_s_i = v_cm_i_m_s - q_bi.rotate(v_rel_b);
    if (!r_s_i.is_finite() || !v_s_i.is_finite()) {
        throw std::overflow_error("reconstructed structural datum state is non-finite");
    }
    return {r_s_i, v_s_i};
}

// immutable validated spacecraft assembly hierarchy evaluating mass properties on demand
class SpacecraftAssembly {
public:
    SpacecraftAssembly(std::vector<ComponentNode> nodes,
                       std::vector<ThrusterMount> thrusters = {})
        : nodes_(std::move(nodes)), thrusters_(std::move(thrusters)) {
        build_and_validate();
    }

    std::size_t node_count() const { return nodes_.size(); }
    std::size_t tank_count() const { return tank_node_indices_.size(); }
    std::size_t thruster_count() const { return thrusters_.size(); }
    double dry_mass_kg() const { return dry_mass_kg_; }

    const std::string& tank_id_at(std::size_t index) const {
        if (index >= tank_node_indices_.size()) {
            throw std::out_of_range("tank index out of range");
        }
        return nodes_[tank_node_indices_[index]].tank->tank_id;
    }

    std::size_t tank_index(const std::string& tank_id) const {
        const auto it = tank_id_to_index_.find(tank_id);
        if (it == tank_id_to_index_.end()) {
            throw std::out_of_range("unknown tank_id: " + tank_id);
        }
        return it->second;
    }

    const math::RigidTransform& resolved_transform_s_from_node(const std::string& node_id) const {
        const auto it = id_to_index_.find(node_id);
        if (it == id_to_index_.end()) {
            throw std::out_of_range("unknown component node id: " + node_id);
        }
        return s_from_local_[it->second];
    }

    const TankSpec& tank_spec_at(std::size_t index) const {
        if (index >= tank_node_indices_.size()) {
            throw std::out_of_range("tank index out of range");
        }
        return *nodes_[tank_node_indices_[index]].tank;
    }

    // analytical com velocity in f_s from per-tank masses and signed mass derivatives (m_dot <= 0)
    // avoids finite differences for moving axial_settled centroids
    math::Vec3 evaluate_com_velocity_in_s(const std::vector<double>& tank_propellant_masses_kg,
                                          const std::vector<double>& tank_mass_dot_kg_s,
                                          const AssemblyMassState& mass_state) const {
        const std::size_t nt = tank_node_indices_.size();
        if (tank_propellant_masses_kg.size() != nt || tank_mass_dot_kg_s.size() != nt) {
            throw std::invalid_argument("tank mass or flow array size mismatch");
        }
        if (!std::isfinite(mass_state.total_mass_kg) || mass_state.total_mass_kg <= 0.0 ||
            !mass_state.com_in_s_m.is_finite()) {
            throw std::domain_error("invalid AssemblyMassState for com derivative");
        }

        math::Vec3 accum{};
        for (std::size_t t = 0; t < nt; ++t) {
            const std::size_t node_idx = tank_node_indices_[t];
            const TankSpec& spec = *nodes_[node_idx].tank;
            const double m_i = tank_propellant_masses_kg[t];
            const double m_dot_i = tank_mass_dot_kg_s[t];
            if (!std::isfinite(m_i) || m_i < 0.0 || m_i > spec.full_propellant_mass_kg ||
                !std::isfinite(m_dot_i)) {
                throw std::domain_error("invalid tank mass or flow rate in com derivative");
            }
            if (m_i == 0.0 && m_dot_i == 0.0) {
                continue;
            }
            const physics::MassProperties fluid = spec.evaluate_fluid(m_i);
            const auto& xf = s_from_local_[node_idx];
            const math::Vec3 r_i_s = xf.apply_point(fluid.com_m);

            math::Vec3 r_dot_local{};
            switch (spec.distribution) {
                case TankDistributionModel::FixedCentroidLumped:
                    r_dot_local = {};
                    break;
                case TankDistributionModel::AxialSettled:
                    // z_i = -l/2 + (m_i * l) / (2 * m_full) => z_dot_i = (l / (2 * m_full)) * m_dot_i
                    r_dot_local = {0.0, 0.0,
                                   (spec.length_m / (2.0 * spec.full_propellant_mass_kg)) * m_dot_i};
                    break;
            }
            const math::Vec3 r_dot_s = xf.apply_vector(r_dot_local);
            accum += (r_i_s - mass_state.com_in_s_m) * m_dot_i + r_dot_s * m_i;
            if (!accum.is_finite()) {
                throw std::overflow_error("com derivative accumulation overflow");
            }
        }
        const math::Vec3 com_dot = accum / mass_state.total_mass_kg;
        if (!com_dot.is_finite()) {
            throw std::overflow_error("com derivative result non-finite");
        }
        return com_dot;
    }

    // evaluate total mass, com, inertia about com, and lever arms for supplied per-tank masses
    AssemblyMassState evaluate(const std::vector<double>& tank_propellant_masses_kg) const {
        if (tank_propellant_masses_kg.size() != tank_node_indices_.size()) {
            throw std::invalid_argument("tank_propellant_masses_kg size mismatch");
        }

        std::vector<physics::PlacedComponentMass> placed;
        placed.reserve(nodes_.size() + tank_node_indices_.size());

        // add all dry component masses using resolved s_from_local transforms
        for (std::size_t i = 0; i < nodes_.size(); ++i) {
            placed.push_back({
                nodes_[i].dry_mass,
                s_from_local_[i].translation,
                s_from_local_[i].rotation,
            });
        }

        // add propellant mass contributions separately from dry tank structure
        double total_prop = 0.0;
        for (std::size_t t = 0; t < tank_node_indices_.size(); ++t) {
            const std::size_t node_idx = tank_node_indices_[t];
            const double m_prop = tank_propellant_masses_kg[t];
            const physics::MassProperties fluid = nodes_[node_idx].tank->evaluate_fluid(m_prop);
            total_prop += fluid.mass_kg;
            if (!std::isfinite(total_prop)) {
                throw std::overflow_error("aggregate propellant mass overflow");
            }
            if (fluid.mass_kg > 0.0) {
                placed.push_back({
                    fluid,
                    s_from_local_[node_idx].translation,
                    s_from_local_[node_idx].rotation,
                });
            }
        }

        const physics::MassProperties combined = physics::combine_mass_properties(placed);

        AssemblyMassState out;
        out.dry_mass_kg = dry_mass_kg_;
        out.propellant_mass_kg = total_prop;
        out.total_mass_kg = combined.mass_kg;
        out.com_in_s_m = combined.com_m;
        out.inertia_cm_kg_m2 = combined.inertia_kg_m2;

        out.thrusters.reserve(thrusters_.size());
        for (const auto& th : thrusters_) {
            const std::size_t nidx = id_to_index_.at(th.node_id);
            const auto& xf = s_from_local_[nidx];
            const math::Vec3 pos_s = xf.apply_point(th.position_in_local);
            const math::Vec3 dir_s = xf.apply_vector(th.thrust_force_dir_in_local);
            const math::Vec3 arm = pos_s - out.com_in_s_m;
            const math::Vec3 unit_tau = arm.cross(dir_s);
            if (!pos_s.is_finite() || !dir_s.is_finite() || !arm.is_finite() || !unit_tau.is_finite()) {
                throw std::overflow_error("resolved thruster geometry is non-finite");
            }
            out.thrusters.push_back({
                th.name,
                pos_s,
                dir_s,
                arm,
                unit_tau,
                th.max_thrust_vac_n,
                th.isp_vac_s,
                th.linked_tank_index,
            });
        }

        return out;
    }

private:
    std::vector<ComponentNode> nodes_;
    std::vector<ThrusterMount> thrusters_;
    std::map<std::string, std::size_t> id_to_index_;
    std::map<std::string, std::size_t> tank_id_to_index_;
    std::vector<math::RigidTransform> s_from_local_;
    std::vector<std::size_t> tank_node_indices_;
    double dry_mass_kg_ = 0.0;

    void build_and_validate() {
        if (nodes_.empty()) {
            throw std::domain_error("spacecraft assembly must contain at least one component");
        }

        std::set<std::string> tank_ids;
        double dry_sum = 0.0;

        for (std::size_t i = 0; i < nodes_.size(); ++i) {
            const auto& n = nodes_[i];
            if (n.id.empty()) {
                throw std::domain_error("component node id must not be empty");
            }
            if (!id_to_index_.emplace(n.id, i).second) {
                throw std::domain_error("duplicate component node id: " + n.id);
            }
            if (!n.parent_from_local.translation.is_finite() ||
                !n.parent_from_local.rotation.is_unit(1e-9)) {
                throw std::domain_error("invalid parent_from_local transform on node: " + n.id);
            }
            if (!n.dry_mass.is_valid_inertia()) {
                throw std::domain_error("invalid dry mass properties on node: " + n.id);
            }
            dry_sum += n.dry_mass.mass_kg;
            if (!std::isfinite(dry_sum)) {
                throw std::overflow_error("assembly dry mass overflow");
            }
            if (n.tank.has_value()) {
                n.tank->validate();
                if (!tank_ids.insert(n.tank->tank_id).second) {
                    throw std::domain_error("duplicate tank_id: " + n.tank->tank_id);
                }
                tank_id_to_index_.emplace(n.tank->tank_id, tank_node_indices_.size());
                tank_node_indices_.push_back(i);
            }
        }

        if (dry_sum <= 0.0) {
            throw std::domain_error("assembly total dry mass must be greater than zero");
        }
        dry_mass_kg_ = dry_sum;

        // resolve absolute f_s <- local transforms iteratively with 3-color cycle detection
        // 0 = unvisited, 1 = visiting, 2 = resolved
        std::vector<int> state(nodes_.size(), 0);
        s_from_local_.resize(nodes_.size());

        for (std::size_t i = 0; i < nodes_.size(); ++i) {
            if (state[i] == 2) {
                continue;
            }
            std::vector<std::size_t> chain;
            std::size_t cur = i;
            while (true) {
                if (state[cur] == 1) {
                    throw std::domain_error("component hierarchy cycle detected at node: " + nodes_[cur].id);
                }
                if (state[cur] == 2) {
                    break;
                }
                state[cur] = 1;
                chain.push_back(cur);
                const std::string& pid = nodes_[cur].parent_id;
                if (pid.empty()) {
                    break;
                }
                const auto pit = id_to_index_.find(pid);
                if (pit == id_to_index_.end()) {
                    throw std::domain_error("dangling parent_id reference: " + pid);
                }
                cur = pit->second;
            }

            // compose top-down from root (or already-resolved ancestor) to leaf
            for (auto it = chain.rbegin(); it != chain.rend(); ++it) {
                const std::size_t idx = *it;
                const std::string& pid = nodes_[idx].parent_id;
                if (pid.empty()) {
                    s_from_local_[idx] = nodes_[idx].parent_from_local;
                } else {
                    const std::size_t pidx = id_to_index_.at(pid);
                    s_from_local_[idx] = s_from_local_[pidx].compose(nodes_[idx].parent_from_local);
                }
                if (!s_from_local_[idx].translation.is_finite() ||
                    !s_from_local_[idx].rotation.is_unit(1e-9)) {
                    throw std::overflow_error("resolved transform non-finite at node: " + nodes_[idx].id);
                }
                state[idx] = 2;
            }
        }

        // validate thruster mounts against resolved hierarchy and tank indices
        for (const auto& th : thrusters_) {
            th.validate();
            if (id_to_index_.find(th.node_id) == id_to_index_.end()) {
                throw std::domain_error("thruster references unknown node_id: " + th.node_id);
            }
            if (th.linked_tank_index != ThrusterMount::kNoTank &&
                th.linked_tank_index >= tank_node_indices_.size()) {
                throw std::out_of_range("thruster linked_tank_index out of range: " + th.name);
            }
        }
    }
};

} // namespace warpcad::cad
