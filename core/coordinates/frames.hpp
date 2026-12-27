#pragma once

#include "core/math/transforms.hpp"

#include <stdexcept>
#include <string_view>

namespace warpcad::coordinates {

// explicit normative frame ids matching docs/physics-conventions.md
enum class FrameId {
    Inertial,   // f_i: sole numerical integration frame
    Structural, // f_s: fixed cad datum on spacecraft
    CoM,        // f_cm: instantaneous center-of-mass frame parallel to f_s
    Local,      // f_l: analysis and render-origin frame (never switches integration frame)
};

constexpr std::string_view frame_name(FrameId id) {
    switch (id) {
        case FrameId::Inertial: return "F_I";
        case FrameId::Structural: return "F_S";
        case FrameId::CoM: return "F_CM";
        case FrameId::Local: return "F_L";
    }
    throw std::invalid_argument("unknown frame id");
}

// state of the four normative frames relative to f_i
struct FrameRegistry {
    math::RigidTransform i_from_s{};   // structural datum in f_i (t = s origin in f_i, q = q_bi)
    math::Vec3 com_in_s{};             // instantaneous com offset expressed in f_s (m)
    math::RigidTransform i_from_l{};   // local analysis/render frame in f_i

    void validate(double quat_tol = 1e-9) const {
        if (!i_from_s.translation.is_finite() || !i_from_s.rotation.is_unit(quat_tol)) {
            throw std::domain_error("invalid F_I <- F_S transform");
        }
        if (!com_in_s.is_finite()) {
            throw std::domain_error("non-finite CoM offset in F_S");
        }
        if (!i_from_l.translation.is_finite() || !i_from_l.rotation.is_unit(quat_tol)) {
            throw std::domain_error("invalid F_I <- F_L transform");
        }
    }

    // f_s <- f_cm (parallel axes, pure translation by com_in_s)
    math::RigidTransform s_from_cm() const {
        return {com_in_s, math::Quat::identity()};
    }

    // f_i <- f_cm
    math::RigidTransform i_from_cm() const {
        return i_from_s.compose(s_from_cm());
    }

    // transform mapping target <- source using f_i as canonical hub
    math::RigidTransform transform(FrameId target, FrameId source) const {
        validate();
        if (target == source) {
            return {};
        }
        const math::RigidTransform i_from_src = i_from(source);
        const math::RigidTransform tgt_from_i = i_from(target).inverse();
        return tgt_from_i.compose(i_from_src);
    }

    math::Vec3 transform_point(FrameId target, FrameId source, const math::Vec3& p_src) const {
        if (!p_src.is_finite()) {
            throw std::domain_error("non-finite input point");
        }
        return transform(target, source).apply_point(p_src);
    }

    math::Vec3 transform_vector(FrameId target, FrameId source, const math::Vec3& v_src) const {
        if (!v_src.is_finite()) {
            throw std::domain_error("non-finite input vector");
        }
        return transform(target, source).apply_vector(v_src);
    }

private:
    math::RigidTransform i_from(FrameId id) const {
        switch (id) {
            case FrameId::Inertial: return {};
            case FrameId::Structural: return i_from_s;
            case FrameId::CoM: return i_from_cm();
            case FrameId::Local: return i_from_l;
        }
        throw std::invalid_argument("unknown frame id");
    }
};

} // namespace warpcad::coordinates
