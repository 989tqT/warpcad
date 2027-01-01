#pragma once

#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "core/units/si_units.hpp"
#include "physics/dynamics/translational_state.hpp"
#include "physics/perturbations/solar_radiation_pressure.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace warpcad::physics {

// exact si 2019 stefan-boltzmann constant: 2*pi^5*k_b^4 / (15*c^2*h^3)
constexpr double kStefanBoltzmannW_m2K4 = 5.6703744191844294e-8;

enum class ThermalStatus {
    Ok,
    InvalidInput,
    NumericalError,
};

// immutable piecewise-constant environment sample on [start_s, end_s)
// sun_dir_i points from spacecraft toward sun (opposite to phase 4c srp d_sun)
// shadow_factor is strictly binary (0.0 umbra, 1.0 sunlit) in phase 5a v0.1
struct EnvironmentPortSample {
    double start_s = 0.0;
    double end_s = 0.0;
    math::Vec3 sun_dir_i{};       // unit spacecraft-to-sun direction in f_i
    double sun_distance_m = 0.0;  // distance to sun (m, > 0)
    double shadow_factor = 1.0;   // strictly 0.0 or 1.0
    math::Quat q_bi = math::Quat::identity();
};

// immutable additive heat input mapped to a thermal node over [start_s, end_s)
struct HeatLoadPortSample {
    std::string node_id{};
    std::string source_id{};
    double start_s = 0.0;
    double end_s = 0.0;
    double power_w = 0.0; // finite, >= 0 w
};

// effective lumped isothermal node specification
struct ThermalNodeSpec {
    std::string id{};
    double heat_capacity_j_k = 0.0;        // > 0
    double initial_temperature_k = 0.0;    // > 0
    double baseline_internal_power_w = 0.0;// >= 0
    double space_emissivity = 0.0;         // [0, 1]
    double space_radiating_area_m2 = 0.0;  // >= 0
    double space_sink_temperature_k = 3.0; // >= 0 (0.0 allowed for analytical checks)
};

// undirected linear conductive link: q_cond_ab = g_w_k * (t_b - t_a)
struct ThermalConductiveLinkSpec {
    std::string node_a{};
    std::string node_b{};
    double g_w_k = 0.0; // >= 0 w/k
};

// undirected symmetric radiative link: q_rad_ab = k_rad_w_k4 * (t_b^4 - t_a^4)
// explicit coefficient without implied view-factor reciprocity
struct ThermalRadiativeLinkSpec {
    std::string node_a{};
    std::string node_b{};
    double k_rad_w_k4 = 0.0; // >= 0 w/k^4
};

// solar-absorbing surface patch attached to a thermal node
struct ThermalSurfaceSpec {
    std::string node_id{};
    double area_m2 = 0.0;           // >= 0
    math::Vec3 normal_b{};          // outward normal in f_cm/f_s (normalized on compile)
    double absorptivity_alpha = 0.0;// [0, 1]
};

struct CompiledConductiveLink {
    std::size_t a = 0;
    std::size_t b = 0;
    double g_w_k = 0.0;
};

struct CompiledRadiativeLink {
    std::size_t a = 0;
    std::size_t b = 0;
    double k_rad_w_k4 = 0.0;
};

struct CompiledThermalSurface {
    std::size_t node_index = 0;
    double area_m2 = 0.0;
    math::Vec3 normal_unit_b{};
    double absorptivity_alpha = 0.0;
};

struct CompiledEnvironmentSample {
    double start_s = 0.0;
    double end_s = 0.0;
    math::Vec3 sun_dir_unit_i{};
    double sun_distance_m = 0.0;
    double shadow_factor = 1.0;
    math::Quat q_bi_unit = math::Quat::identity();
};

struct CompiledHeatLoadSample {
    std::size_t node_index = 0;
    std::string source_id{};
    double start_s = 0.0;
    double end_s = 0.0;
    double power_w = 0.0;
};

// canonical sorted thermal network representation
struct CompiledThermalNetwork {
    std::vector<ThermalNodeSpec> nodes{};
    std::map<std::string, std::size_t, std::less<>> node_indices{};
    std::vector<CompiledConductiveLink> conductive_links{};
    std::vector<CompiledRadiativeLink> radiative_links{};
    std::vector<CompiledThermalSurface> surfaces{};

    std::size_t node_count() const { return nodes.size(); }

    bool find_node_index(const std::string& id, std::size_t& idx_out) const {
        const auto it = node_indices.find(id);
        if (it == node_indices.end()) {
            return false;
        }
        idx_out = it->second;
        return true;
    }
};

struct ThermalRhsResult {
    bool ok = false;
    ThermalStatus status = ThermalStatus::InvalidInput;
    bool non_positive_temperature = false;
    std::vector<double> dT_dt_k_s{};
    double dE_boundary_dt_w = 0.0;
    double total_q_in_w = 0.0;
    double total_q_space_w = 0.0;
    std::vector<double> node_q_sol_w{};
    std::vector<double> node_q_int_w{};
    std::vector<double> node_q_space_w{};
    std::string error{};
};

inline bool safe_pow4(double value, double& out_pow4) {
    if (!std::isfinite(value) || value < 0.0) {
        return false;
    }
    const double v2 = value * value;
    const double v4 = v2 * v2;
    if (!std::isfinite(v2) || !std::isfinite(v4)) {
        return false;
    }
    out_pow4 = v4;
    return true;
}

inline ThermalStatus evaluate_solar_flux_w_m2(double sun_distance_m,
                                              double& flux_out,
                                              std::string& error_out) {
    if (!std::isfinite(sun_distance_m) || sun_distance_m <= 0.0) {
        error_out = "sun_distance_m must be finite and positive";
        return ThermalStatus::InvalidInput;
    }
    const double ratio = units::kAstronomicalUnitM / sun_distance_m;
    const double ratio_sq = ratio * ratio;
    const double flux = kSolarIrradiance1AuW_m2 * ratio_sq;
    if (!std::isfinite(ratio) || !std::isfinite(ratio_sq) || !std::isfinite(flux) || flux < 0.0) {
        error_out = "non-finite solar irradiance flux";
        return ThermalStatus::NumericalError;
    }
    flux_out = flux;
    return ThermalStatus::Ok;
}

inline ThermalStatus compile_thermal_network(
    const std::vector<ThermalNodeSpec>& nodes_in,
    const std::vector<ThermalConductiveLinkSpec>& cond_in,
    const std::vector<ThermalRadiativeLinkSpec>& rad_in,
    const std::vector<ThermalSurfaceSpec>& surf_in,
    CompiledThermalNetwork& out,
    std::string& error_out) {
    out = CompiledThermalNetwork{};
    if (nodes_in.empty()) {
        error_out = "thermal network must contain at least one node";
        return ThermalStatus::InvalidInput;
    }

    // validate and sort nodes canonically by id
    std::vector<ThermalNodeSpec> nodes = nodes_in;
    for (const auto& n : nodes) {
        if (n.id.empty()) {
            error_out = "thermal node id must not be empty";
            return ThermalStatus::InvalidInput;
        }
        if (!std::isfinite(n.heat_capacity_j_k) || !std::isfinite(n.initial_temperature_k) ||
            !std::isfinite(n.baseline_internal_power_w) || !std::isfinite(n.space_emissivity) ||
            !std::isfinite(n.space_radiating_area_m2) || !std::isfinite(n.space_sink_temperature_k)) {
            error_out = "non-finite parameter on thermal node: " + n.id;
            return ThermalStatus::NumericalError;
        }
        if (n.heat_capacity_j_k <= 0.0 || n.initial_temperature_k <= 0.0 ||
            n.baseline_internal_power_w < 0.0 || n.space_emissivity < 0.0 ||
            n.space_emissivity > 1.0 || n.space_radiating_area_m2 < 0.0 ||
            n.space_sink_temperature_k < 0.0) {
            error_out = "out-of-range parameter on thermal node: " + n.id;
            return ThermalStatus::InvalidInput;
        }
        double sink4 = 0.0;
        if (!safe_pow4(n.space_sink_temperature_k, sink4)) {
            error_out = "space_sink_temperature_k^4 overflow on node: " + n.id;
            return ThermalStatus::NumericalError;
        }
    }

    std::sort(nodes.begin(), nodes.end(),
              [](const ThermalNodeSpec& lhs, const ThermalNodeSpec& rhs) {
                  return lhs.id < rhs.id;
              });
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        if (i > 0 && nodes[i].id == nodes[i - 1].id) {
            error_out = "duplicate thermal node id: " + nodes[i].id;
            return ThermalStatus::InvalidInput;
        }
        out.node_indices.emplace(nodes[i].id, i);
    }
    out.nodes = std::move(nodes);

    // validate and canonicalize undirected conductive links
    std::set<std::pair<std::size_t, std::size_t>> seen_cond;
    out.conductive_links.reserve(cond_in.size());
    for (const auto& lk : cond_in) {
        if (!std::isfinite(lk.g_w_k)) {
            error_out = "non-finite conductive link g_w_k";
            return ThermalStatus::NumericalError;
        }
        if (lk.g_w_k < 0.0) {
            error_out = "conductive link g_w_k must be >= 0";
            return ThermalStatus::InvalidInput;
        }
        std::size_t ia = 0;
        std::size_t ib = 0;
        if (!out.find_node_index(lk.node_a, ia) || !out.find_node_index(lk.node_b, ib)) {
            error_out = "conductive link references unknown node";
            return ThermalStatus::InvalidInput;
        }
        if (ia == ib) {
            error_out = "conductive self-link forbidden on node: " + lk.node_a;
            return ThermalStatus::InvalidInput;
        }
        const auto pair_key = std::minmax(ia, ib);
        if (!seen_cond.insert(pair_key).second) {
            error_out = "duplicate undirected conductive link between " + lk.node_a + " and " + lk.node_b;
            return ThermalStatus::InvalidInput;
        }
        out.conductive_links.push_back({pair_key.first, pair_key.second, lk.g_w_k});
    }
    std::sort(out.conductive_links.begin(), out.conductive_links.end(),
              [](const CompiledConductiveLink& x, const CompiledConductiveLink& y) {
                  return std::tie(x.a, x.b) < std::tie(y.a, y.b);
              });

    // validate and canonicalize undirected radiative links
    std::set<std::pair<std::size_t, std::size_t>> seen_rad;
    out.radiative_links.reserve(rad_in.size());
    for (const auto& lk : rad_in) {
        if (!std::isfinite(lk.k_rad_w_k4)) {
            error_out = "non-finite radiative link k_rad_w_k4";
            return ThermalStatus::NumericalError;
        }
        if (lk.k_rad_w_k4 < 0.0) {
            error_out = "radiative link k_rad_w_k4 must be >= 0";
            return ThermalStatus::InvalidInput;
        }
        std::size_t ia = 0;
        std::size_t ib = 0;
        if (!out.find_node_index(lk.node_a, ia) || !out.find_node_index(lk.node_b, ib)) {
            error_out = "radiative link references unknown node";
            return ThermalStatus::InvalidInput;
        }
        if (ia == ib) {
            error_out = "radiative self-link forbidden on node: " + lk.node_a;
            return ThermalStatus::InvalidInput;
        }
        const auto pair_key = std::minmax(ia, ib);
        if (!seen_rad.insert(pair_key).second) {
            error_out = "duplicate undirected radiative link between " + lk.node_a + " and " + lk.node_b;
            return ThermalStatus::InvalidInput;
        }
        out.radiative_links.push_back({pair_key.first, pair_key.second, lk.k_rad_w_k4});
    }
    std::sort(out.radiative_links.begin(), out.radiative_links.end(),
              [](const CompiledRadiativeLink& x, const CompiledRadiativeLink& y) {
                  return std::tie(x.a, x.b) < std::tie(y.a, y.b);
              });

    // validate and canonically sort solar surfaces
    out.surfaces.reserve(surf_in.size());
    for (const auto& sf : surf_in) {
        std::size_t idx = 0;
        if (!out.find_node_index(sf.node_id, idx)) {
            error_out = "thermal surface references unknown node: " + sf.node_id;
            return ThermalStatus::InvalidInput;
        }
        if (!std::isfinite(sf.area_m2) || !std::isfinite(sf.absorptivity_alpha) ||
            !sf.normal_b.is_finite()) {
            error_out = "non-finite parameter on thermal surface for node: " + sf.node_id;
            return ThermalStatus::NumericalError;
        }
        if (sf.area_m2 < 0.0 || sf.absorptivity_alpha < 0.0 || sf.absorptivity_alpha > 1.0) {
            error_out = "out-of-range area or absorptivity on thermal surface for node: " + sf.node_id;
            return ThermalStatus::InvalidInput;
        }
        const double n_norm = std::hypot(sf.normal_b.x, sf.normal_b.y, sf.normal_b.z);
        if (!std::isfinite(n_norm) || n_norm <= 1e-12) {
            error_out = "thermal surface normal_b must be nonzero for node: " + sf.node_id;
            return ThermalStatus::InvalidInput;
        }
        out.surfaces.push_back({idx, sf.area_m2, sf.normal_b / n_norm, sf.absorptivity_alpha});
    }
    std::sort(out.surfaces.begin(), out.surfaces.end(),
              [](const CompiledThermalSurface& x, const CompiledThermalSurface& y) {
                  return std::tie(x.node_index, x.normal_unit_b.x, x.normal_unit_b.y,
                                  x.normal_unit_b.z, x.area_m2, x.absorptivity_alpha) <
                         std::tie(y.node_index, y.normal_unit_b.x, y.normal_unit_b.y,
                                  y.normal_unit_b.z, y.area_m2, y.absorptivity_alpha);
              });

    return ThermalStatus::Ok;
}

inline ThermalStatus validate_environment_samples(
    const std::vector<EnvironmentPortSample>& samples_in,
    std::vector<CompiledEnvironmentSample>& out_sorted,
    std::string& error_out) {
    out_sorted.clear();
    out_sorted.reserve(samples_in.size());

    for (const auto& s : samples_in) {
        if (!std::isfinite(s.start_s) || !std::isfinite(s.end_s) ||
            !std::isfinite(s.sun_distance_m) || !std::isfinite(s.shadow_factor) ||
            !s.sun_dir_i.is_finite() || !s.q_bi.is_finite()) {
            error_out = "non-finite field in EnvironmentPortSample";
            return ThermalStatus::NumericalError;
        }
        if (s.end_s <= s.start_s || s.sun_distance_m <= 0.0) {
            error_out = "invalid interval or sun_distance_m in EnvironmentPortSample";
            return ThermalStatus::InvalidInput;
        }
        // strict binary illumination for cylindrical_umbra model
        if (s.shadow_factor != 0.0 && s.shadow_factor != 1.0) {
            error_out = "shadow_factor must be strictly 0.0 or 1.0 in phase 5a v0.1";
            return ThermalStatus::InvalidInput;
        }
        const double sd_norm = std::hypot(s.sun_dir_i.x, s.sun_dir_i.y, s.sun_dir_i.z);
        if (!std::isfinite(sd_norm) || sd_norm <= 1e-12) {
            error_out = "sun_dir_i must be nonzero in EnvironmentPortSample";
            return ThermalStatus::InvalidInput;
        }
        math::Quat q_u{};
        try {
            q_u = s.q_bi.normalized();
        } catch (const std::exception& ex) {
            error_out = ex.what();
            return ThermalStatus::NumericalError;
        }
        double flux_chk = 0.0;
        const ThermalStatus fst = evaluate_solar_flux_w_m2(s.sun_distance_m, flux_chk, error_out);
        if (fst != ThermalStatus::Ok) {
            return fst;
        }
        out_sorted.push_back(
            {s.start_s, s.end_s, s.sun_dir_i / sd_norm, s.sun_distance_m, s.shadow_factor, q_u});
    }

    std::sort(out_sorted.begin(), out_sorted.end(),
              [](const CompiledEnvironmentSample& a, const CompiledEnvironmentSample& b) {
                  return std::tie(a.start_s, a.end_s) < std::tie(b.start_s, b.end_s);
              });
    for (std::size_t i = 1; i < out_sorted.size(); ++i) {
        if (out_sorted[i].start_s < out_sorted[i - 1].end_s) {
            error_out = "overlapping EnvironmentPortSample intervals";
            return ThermalStatus::InvalidInput;
        }
    }
    return ThermalStatus::Ok;
}

inline ThermalStatus validate_heat_load_samples(
    const CompiledThermalNetwork& net,
    const std::vector<HeatLoadPortSample>& loads_in,
    std::vector<CompiledHeatLoadSample>& out_sorted,
    std::string& error_out) {
    out_sorted.clear();
    out_sorted.reserve(loads_in.size());

    for (const auto& h : loads_in) {
        std::size_t idx = 0;
        if (h.node_id.empty() || !net.find_node_index(h.node_id, idx)) {
            error_out = "HeatLoadPortSample references unknown node_id: " + h.node_id;
            return ThermalStatus::InvalidInput;
        }
        if (h.source_id.empty()) {
            error_out = "HeatLoadPortSample source_id must not be empty";
            return ThermalStatus::InvalidInput;
        }
        if (!std::isfinite(h.start_s) || !std::isfinite(h.end_s) || !std::isfinite(h.power_w)) {
            error_out = "non-finite field in HeatLoadPortSample";
            return ThermalStatus::NumericalError;
        }
        if (h.end_s <= h.start_s || h.power_w < 0.0) {
            error_out = "invalid interval or negative power_w in HeatLoadPortSample";
            return ThermalStatus::InvalidInput;
        }
        out_sorted.push_back({idx, h.source_id, h.start_s, h.end_s, h.power_w});
    }

    // deterministic tie-break includes power_w for identical keys
    std::sort(out_sorted.begin(), out_sorted.end(),
              [](const CompiledHeatLoadSample& a, const CompiledHeatLoadSample& b) {
                  return std::tie(a.node_index, a.source_id, a.start_s, a.end_s, a.power_w) <
                         std::tie(b.node_index, b.source_id, b.start_s, b.end_s, b.power_w);
              });
    return ThermalStatus::Ok;
}

inline bool is_closed_adiabatic_network(const CompiledThermalNetwork& net,
                                        const std::vector<CompiledHeatLoadSample>& loads) {
    for (const auto& n : net.nodes) {
        if (n.baseline_internal_power_w != 0.0) {
            return false;
        }
        if (n.space_emissivity != 0.0 && n.space_radiating_area_m2 != 0.0) {
            return false;
        }
    }
    for (const auto& s : net.surfaces) {
        if (s.area_m2 != 0.0 && s.absorptivity_alpha != 0.0) {
            return false;
        }
    }
    for (const auto& l : loads) {
        if (l.power_w != 0.0) {
            return false;
        }
    }
    return true;
}

inline ThermalRhsResult evaluate_thermal_rhs(
    const CompiledThermalNetwork& net,
    const std::vector<double>& temperatures_k,
    const CompiledEnvironmentSample* env_sample,
    const std::vector<CompiledHeatLoadSample>& sorted_active_loads) {
    ThermalRhsResult out;
    const std::size_t n = net.node_count();
    if (temperatures_k.size() != n) {
        out.status = ThermalStatus::InvalidInput;
        out.error = "temperature vector size mismatch";
        return out;
    }

    std::vector<double> t4(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const double ti = temperatures_k[i];
        if (!std::isfinite(ti)) {
            out.status = ThermalStatus::NumericalError;
            out.error = "non-finite node temperature";
            return out;
        }
        if (ti <= 0.0) {
            out.status = ThermalStatus::InvalidInput;
            out.non_positive_temperature = true;
            out.error = "non-positive node temperature (k <= 0)";
            return out;
        }
        if (!safe_pow4(ti, t4[i])) {
            out.status = ThermalStatus::NumericalError;
            out.error = "node temperature^4 overflow";
            return out;
        }
    }

    out.node_q_sol_w.assign(n, 0.0);
    out.node_q_int_w.assign(n, 0.0);
    out.node_q_space_w.assign(n, 0.0);
    std::vector<double> q_net(n, 0.0);

    // baseline internal dissipation
    for (std::size_t i = 0; i < n; ++i) {
        out.node_q_int_w[i] = net.nodes[i].baseline_internal_power_w;
    }
    // caller-supplied heat loads in canonical order
    for (const auto& hl : sorted_active_loads) {
        if (hl.node_index >= n || !std::isfinite(hl.power_w) || hl.power_w < 0.0) {
            out.status = ThermalStatus::InvalidInput;
            out.error = "invalid active heat load entry";
            return out;
        }
        out.node_q_int_w[hl.node_index] += hl.power_w;
        if (!std::isfinite(out.node_q_int_w[hl.node_index])) {
            out.status = ThermalStatus::NumericalError;
            out.error = "internal heat load sum overflow";
            return out;
        }
    }

    // absorbed solar heat using spacecraft-to-sun u_sun_i and n_s_i = r_bi * n_s_b
    if (!net.surfaces.empty()) {
        if (env_sample == nullptr) {
            out.status = ThermalStatus::InvalidInput;
            out.error = "environment sample required when solar surfaces are configured";
            return out;
        }
        double flux = 0.0;
        const ThermalStatus fst = evaluate_solar_flux_w_m2(env_sample->sun_distance_m, flux, out.error);
        if (fst != ThermalStatus::Ok) {
            out.status = fst;
            return out;
        }
        if (env_sample->shadow_factor != 0.0 && env_sample->shadow_factor != 1.0) {
            out.status = ThermalStatus::InvalidInput;
            out.error = "shadow_factor must be strictly 0.0 or 1.0";
            return out;
        }
        if (env_sample->shadow_factor == 1.0) {
            for (const auto& sf : net.surfaces) {
                const math::Vec3 n_i = env_sample->q_bi_unit.rotate(sf.normal_unit_b);
                const double cos_inc = std::max(0.0, n_i.dot(env_sample->sun_dir_unit_i));
                const double q_s = sf.absorptivity_alpha * sf.area_m2 * flux * cos_inc;
                if (!std::isfinite(q_s)) {
                    out.status = ThermalStatus::NumericalError;
                    out.error = "non-finite absorbed solar heat";
                    return out;
                }
                out.node_q_sol_w[sf.node_index] += q_s;
                if (!std::isfinite(out.node_q_sol_w[sf.node_index])) {
                    out.status = ThermalStatus::NumericalError;
                    out.error = "solar heat sum overflow";
                    return out;
                }
            }
        }
    }

    // external boundary terms (q_in and q_space) exclude internal pairwise links
    double total_in = 0.0;
    double total_space = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const auto& nd = net.nodes[i];
        double sink4 = 0.0;
        if (!safe_pow4(nd.space_sink_temperature_k, sink4)) {
            out.status = ThermalStatus::NumericalError;
            out.error = "sink temperature^4 overflow";
            return out;
        }
        const double q_space =
            nd.space_emissivity * kStefanBoltzmannW_m2K4 * nd.space_radiating_area_m2 * (t4[i] - sink4);
        const double q_in = out.node_q_int_w[i] + out.node_q_sol_w[i];
        if (!std::isfinite(q_space) || !std::isfinite(q_in)) {
            out.status = ThermalStatus::NumericalError;
            out.error = "non-finite node boundary heat";
            return out;
        }
        out.node_q_space_w[i] = q_space;
        q_net[i] = q_in - q_space;
        total_in += q_in;
        total_space += q_space;
        if (!std::isfinite(total_in) || !std::isfinite(total_space) || !std::isfinite(q_net[i])) {
            out.status = ThermalStatus::NumericalError;
            out.error = "non-finite boundary heat accumulation";
            return out;
        }
    }

    // symmetric pairwise conductive links
    for (const auto& lk : net.conductive_links) {
        const double q_ab = lk.g_w_k * (temperatures_k[lk.b] - temperatures_k[lk.a]);
        if (!std::isfinite(q_ab)) {
            out.status = ThermalStatus::NumericalError;
            out.error = "non-finite conductive heat flow";
            return out;
        }
        q_net[lk.a] += q_ab;
        q_net[lk.b] -= q_ab;
        if (!std::isfinite(q_net[lk.a]) || !std::isfinite(q_net[lk.b])) {
            out.status = ThermalStatus::NumericalError;
            out.error = "conductive heat accumulation overflow";
            return out;
        }
    }

    // symmetric pairwise radiative links
    for (const auto& lk : net.radiative_links) {
        const double q_ab = lk.k_rad_w_k4 * (t4[lk.b] - t4[lk.a]);
        if (!std::isfinite(q_ab)) {
            out.status = ThermalStatus::NumericalError;
            out.error = "non-finite radiative heat flow";
            return out;
        }
        q_net[lk.a] += q_ab;
        q_net[lk.b] -= q_ab;
        if (!std::isfinite(q_net[lk.a]) || !std::isfinite(q_net[lk.b])) {
            out.status = ThermalStatus::NumericalError;
            out.error = "radiative heat accumulation overflow";
            return out;
        }
    }

    out.dT_dt_k_s.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        out.dT_dt_k_s[i] = q_net[i] / net.nodes[i].heat_capacity_j_k;
        if (!std::isfinite(out.dT_dt_k_s[i])) {
            out.status = ThermalStatus::NumericalError;
            out.error = "non-finite dT/dt";
            return out;
        }
    }

    out.dE_boundary_dt_w = total_in - total_space;
    if (!std::isfinite(out.dE_boundary_dt_w)) {
        out.status = ThermalStatus::NumericalError;
        out.error = "non-finite dE_boundary/dt";
        return out;
    }

    out.total_q_in_w = total_in;
    out.total_q_space_w = total_space;
    out.ok = true;
    out.status = ThermalStatus::Ok;
    return out;
}

} // namespace warpcad::physics
