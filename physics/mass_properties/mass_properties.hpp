#pragma once

#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace warpcad::physics {

// mass properties expressed in a body-local or structural frame
struct MassProperties {
    double mass_kg = 0.0;
    math::Vec3 com_m{};                               // relative to declared frame origin
    math::Mat3 inertia_kg_m2 = math::Mat3::zero();    // symmetric tensor about com_m

    bool is_valid_inertia(double sym_abs_tol = 0.0, double sym_rel_tol = 1e-10,
                          double eig_abs_tol = 0.0, double eig_rel_tol = 1e-11,
                          double zero_mass_inertia_tol = 1e-15) const {
        if (!std::isfinite(mass_kg) || mass_kg < 0.0 || !com_m.is_finite() ||
            !inertia_kg_m2.is_finite() ||
            !inertia_kg_m2.is_symmetric(sym_abs_tol, sym_rel_tol)) {
            return false;
        }
        const double scale = inertia_kg_m2.max_abs_entry();
        if (mass_kg == 0.0) {
            return scale <= zero_mass_inertia_tol;
        }
        const auto eig = inertia_kg_m2.symmetric_eigenvalues(sym_abs_tol, sym_rel_tol);
        const double tol = eig_abs_tol + eig_rel_tol * scale;
        if (eig[0] < -tol || eig[1] < -tol || eig[2] < -tol) {
            return false;
        }
        // principal moment triangle inequality: i_max <= i_mid + i_min
        return eig[2] <= eig[0] + eig[1] + tol;
    }
};

inline void require_positive_finite(double v, const char* msg) {
    if (!std::isfinite(v) || v <= 0.0) {
        throw std::domain_error(msg);
    }
}

inline MassProperties point_mass(double mass_kg, const math::Vec3& position_m) {
    if (!std::isfinite(mass_kg) || mass_kg < 0.0 || !position_m.is_finite()) {
        throw std::domain_error("invalid point mass input");
    }
    return {mass_kg, position_m, math::Mat3::zero()};
}

// solid axis-aligned cuboid centered at origin with side lengths (lx, ly, lz)
inline MassProperties solid_box(double mass_kg, double lx_m, double ly_m, double lz_m) {
    require_positive_finite(mass_kg, "box mass must be positive");
    require_positive_finite(lx_m, "box lx must be positive");
    require_positive_finite(ly_m, "box ly must be positive");
    require_positive_finite(lz_m, "box lz must be positive");
    const double c = mass_kg / 12.0;
    return {
        mass_kg,
        {},
        math::Mat3::diagonal(
            c * (ly_m * ly_m + lz_m * lz_m),
            c * (lx_m * lx_m + lz_m * lz_m),
            c * (lx_m * lx_m + ly_m * ly_m)),
    };
}

// solid sphere centered at origin
inline MassProperties solid_sphere(double mass_kg, double radius_m) {
    require_positive_finite(mass_kg, "sphere mass must be positive");
    require_positive_finite(radius_m, "sphere radius must be positive");
    const double i = 0.4 * mass_kg * radius_m * radius_m;
    return {mass_kg, {}, math::Mat3::diagonal(i, i, i)};
}

// thin hollow spherical shell centered at origin
inline MassProperties spherical_shell(double mass_kg, double radius_m) {
    require_positive_finite(mass_kg, "shell mass must be positive");
    require_positive_finite(radius_m, "shell radius must be positive");
    const double i = (2.0 / 3.0) * mass_kg * radius_m * radius_m;
    return {mass_kg, {}, math::Mat3::diagonal(i, i, i)};
}

// solid right circular cylinder centered at origin with symmetry axis along +z
inline MassProperties solid_cylinder_z(double mass_kg, double radius_m, double length_m) {
    require_positive_finite(mass_kg, "cylinder mass must be positive");
    require_positive_finite(radius_m, "cylinder radius must be positive");
    require_positive_finite(length_m, "cylinder length must be positive");
    const double r2 = radius_m * radius_m;
    const double l2 = length_m * length_m;
    const double i_zz = 0.5 * mass_kg * r2;
    const double i_xx = (1.0 / 12.0) * mass_kg * (3.0 * r2 + l2);
    return {mass_kg, {}, math::Mat3::diagonal(i_xx, i_xx, i_zz)};
}

// hollow thick-walled cylinder centered at origin with symmetry axis along +z
inline MassProperties hollow_cylinder_z(double mass_kg, double inner_radius_m, double outer_radius_m,
                                        double length_m) {
    require_positive_finite(mass_kg, "hollow cylinder mass must be positive");
    if (!std::isfinite(inner_radius_m) || inner_radius_m < 0.0) {
        throw std::domain_error("inner radius must be non-negative");
    }
    require_positive_finite(outer_radius_m, "outer radius must be positive");
    if (inner_radius_m >= outer_radius_m) {
        throw std::domain_error("inner radius must be smaller than outer radius");
    }
    require_positive_finite(length_m, "hollow cylinder length must be positive");
    const double r_sum2 = inner_radius_m * inner_radius_m + outer_radius_m * outer_radius_m;
    const double l2 = length_m * length_m;
    const double i_zz = 0.5 * mass_kg * r_sum2;
    const double i_xx = (1.0 / 12.0) * mass_kg * (3.0 * r_sum2 + l2);
    return {mass_kg, {}, math::Mat3::diagonal(i_xx, i_xx, i_zz)};
}

struct PlacedComponentMass {
    MassProperties local{};
    math::Vec3 position_in_s{};              // component local origin in structural frame f_s
    math::Quat orientation_s_from_local = math::Quat::identity();
};

// combine components into structural frame f_s via parallel-axis theorem
inline MassProperties combine_mass_properties(const std::vector<PlacedComponentMass>& components) {
    double total_mass = 0.0;
    math::Vec3 weighted_pos{};
    for (const auto& c : components) {
        if (!c.local.is_valid_inertia()) {
            throw std::domain_error("component has invalid mass or inertia tensor");
        }
        if (!c.position_in_s.is_finite() || !c.orientation_s_from_local.is_unit(1e-9)) {
            throw std::domain_error("component has invalid placement transform");
        }
        const math::Vec3 com_in_s =
            c.position_in_s + c.orientation_s_from_local.rotate(c.local.com_m);
        total_mass += c.local.mass_kg;
        if (!std::isfinite(total_mass)) {
            throw std::overflow_error("assembly total mass overflow");
        }
        weighted_pos += com_in_s * c.local.mass_kg;
        if (!com_in_s.is_finite() || !weighted_pos.is_finite()) {
            throw std::overflow_error("assembly weighted position overflow");
        }
    }

    if (total_mass <= 0.0) {
        throw std::domain_error("assembly total mass must be positive");
    }

    const math::Vec3 com_total = weighted_pos / total_mass;
    if (!com_total.is_finite()) {
        throw std::overflow_error("assembly center of mass is non-finite");
    }
    math::Mat3 i_total = math::Mat3::zero();
    const math::Mat3 eye = math::Mat3::identity();

    for (const auto& c : components) {
        if (c.local.mass_kg == 0.0) {
            continue;
        }
        const math::Mat3 r = c.orientation_s_from_local.to_mat3();
        const math::Mat3 i_rot = r * c.local.inertia_kg_m2 * r.transpose();
        const math::Vec3 com_in_s =
            c.position_in_s + c.orientation_s_from_local.rotate(c.local.com_m);
        const math::Vec3 d = com_in_s - com_total;
        const math::Mat3 shift = (eye * d.norm_sq() - math::Mat3::outer(d, d)) * c.local.mass_kg;
        i_total = i_total + i_rot + shift;
        if (!i_rot.is_finite() || !shift.is_finite() || !i_total.is_finite()) {
            throw std::overflow_error("assembly inertia tensor overflow");
        }
    }

    return {total_mass, com_total, i_total};
}

} // namespace warpcad::physics
