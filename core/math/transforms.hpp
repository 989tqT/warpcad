#pragma once

#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"

namespace warpcad::math {

// rigid transform mapping local/child vector into parent frame: p_parent = q * p_local + t
struct RigidTransform {
    Vec3 translation{};
    Quat rotation = Quat::identity();

    Vec3 apply_point(const Vec3& p_local) const {
        return rotation.rotate(p_local) + translation;
    }

    Vec3 apply_vector(const Vec3& v_local) const {
        return rotation.rotate(v_local);
    }

    RigidTransform inverse() const {
        const Quat q_inv = rotation.normalized().conjugate();
        return {-q_inv.rotate(translation), q_inv};
    }

    // compose parent_from_mid * mid_from_local
    RigidTransform compose(const RigidTransform& mid_from_local) const {
        const Quat q_parent_mid = rotation.normalized();
        const Quat q_combined = (q_parent_mid * mid_from_local.rotation).normalized();
        const Vec3 t_combined = q_parent_mid.rotate(mid_from_local.translation) + translation;
        return {t_combined, q_combined};
    }
};

} // namespace warpcad::math
