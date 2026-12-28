#pragma once

#include "core/math/transforms.hpp"
#include "core/math/vec3.hpp"
#include "physics/mass_properties/mass_properties.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>

namespace warpcad::cad {

enum class TankDistributionModel {
    FixedCentroidLumped,  // lumped approx: fixed centroid, inertia scales linearly with fill
    AxialSettled,         // prescribed cylinder fill from base z = -l/2 (not fluid equilibrium)
};

// propellant tank geometry expressed in owning component local frame (axis +z, base z = -l/2)
struct TankSpec {
    std::string tank_id{};
    TankDistributionModel distribution = TankDistributionModel::FixedCentroidLumped;
    double full_propellant_mass_kg = 0.0;
    double radius_m = 0.0;
    double length_m = 0.0;

    void validate() const {
        if (tank_id.empty()) {
            throw std::domain_error("tank_id must not be empty");
        }
        if (!std::isfinite(full_propellant_mass_kg) || full_propellant_mass_kg <= 0.0) {
            throw std::domain_error("tank full_propellant_mass_kg must be finite and positive");
        }
        if (!std::isfinite(radius_m) || radius_m <= 0.0) {
            throw std::domain_error("tank radius_m must be finite and positive");
        }
        if (!std::isfinite(length_m) || length_m <= 0.0) {
            throw std::domain_error("tank length_m must be finite and positive");
        }
    }

    // evaluate fluid mass properties in owning component local frame without mutating spec
    physics::MassProperties evaluate_fluid(double propellant_mass_kg) const {
        validate();
        if (!std::isfinite(propellant_mass_kg) || propellant_mass_kg < 0.0) {
            throw std::domain_error("propellant_mass_kg must be finite and non-negative");
        }
        if (propellant_mass_kg > full_propellant_mass_kg) {
            throw std::domain_error("propellant_mass_kg exceeds tank full_propellant_mass_kg");
        }
        if (propellant_mass_kg == 0.0) {
            return physics::point_mass(0.0, {});
        }

        const double fill = propellant_mass_kg / full_propellant_mass_kg;
        switch (distribution) {
            case TankDistributionModel::FixedCentroidLumped: {
                const auto full_cyl = physics::solid_cylinder_z(full_propellant_mass_kg, radius_m, length_m);
                return {propellant_mass_kg, {}, full_cyl.inertia_kg_m2 * fill};
            }
            case TankDistributionModel::AxialSettled: {
                // axial_settled: uniform density cylinder packed from base z = -l/2 to z = -l/2 + f*l
                const double h = fill * length_m;
                const double z_cm = -0.5 * length_m + 0.5 * h;
                const auto settled = physics::solid_cylinder_z(propellant_mass_kg, radius_m, h);
                return {propellant_mass_kg, {0.0, 0.0, z_cm}, settled.inertia_kg_m2};
            }
        }
        throw std::domain_error("unknown TankDistributionModel enum value");
    }
};

// hierarchical spacecraft component node; dry structure and propellant tank tracked separately
struct ComponentNode {
    std::string id{};
    std::string parent_id{};  // empty string attaches directly to structural frame f_s
    math::RigidTransform parent_from_local{};  // q_parent_from_local and translation in parent frame
    physics::MassProperties dry_mass{};
    std::optional<TankSpec> tank{};
};

// body-mounted thruster specification in owning node local frame
// thrust_force_dir_in_local points along force applied ON spacecraft (not exhaust direction)
struct ThrusterMount {
    static constexpr std::size_t kNoTank = std::numeric_limits<std::size_t>::max();

    std::string name{};
    std::string node_id{};
    math::Vec3 position_in_local{};
    math::Vec3 thrust_force_dir_in_local{1.0, 0.0, 0.0};
    double max_thrust_vac_n = 0.0;
    double isp_vac_s = 0.0;
    std::size_t linked_tank_index = kNoTank;

    void validate() const {
        if (name.empty() || node_id.empty()) {
            throw std::domain_error("thruster name and node_id must not be empty");
        }
        if (!position_in_local.is_finite()) {
            throw std::domain_error("thruster position_in_local must be finite");
        }
        if (!thrust_force_dir_in_local.is_unit(1e-9)) {
            throw std::domain_error("thruster thrust_force_dir_in_local must be a unit vector");
        }
        if (!std::isfinite(max_thrust_vac_n) || max_thrust_vac_n < 0.0) {
            throw std::domain_error("thruster max_thrust_vac_n must be finite and non-negative");
        }
        if (max_thrust_vac_n > 0.0 && (!std::isfinite(isp_vac_s) || isp_vac_s <= 0.0)) {
            throw std::domain_error("thruster isp_vac_s must be finite and positive when thrust > 0");
        }
    }
};

} // namespace warpcad::cad
