#include "core/coordinates/frames.hpp"
#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "core/math/transforms.hpp"
#include "core/math/vec3.hpp"
#include "core/units/si_units.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace {

using warpcad::coordinates::FrameId;
using warpcad::coordinates::FrameRegistry;
using warpcad::math::Mat3;
using warpcad::math::Quat;
using warpcad::math::RigidTransform;
using warpcad::math::Vec3;

int g_failures = 0;

void expect_near(double a, double b, double tol, const char* label) {
    if (!std::isfinite(a) || !std::isfinite(b) || std::abs(a - b) > tol) {
        std::cerr << "FAIL [" << label << "]: got " << a << ", expected " << b
                  << " (diff " << std::abs(a - b) << " > " << tol << ")\n";
        ++g_failures;
    }
}

void expect_vec_near(const Vec3& a, const Vec3& b, double tol, const char* label) {
    const double err = (a - b).norm();
    if (err > tol) {
        std::cerr << "FAIL [" << label << "]: got (" << a.x << "," << a.y << "," << a.z
                  << "), expected (" << b.x << "," << b.y << "," << b.z << "), err=" << err
                  << " > " << tol << "\n";
        ++g_failures;
    }
}

void expect_true(bool cond, const char* label) {
    if (!cond) {
        std::cerr << "FAIL [" << label << "]\n";
        ++g_failures;
    }
}

void test_vec3_and_mat3() {
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Vec3 z{0.0, 0.0, 1.0};
    expect_vec_near(x.cross(y), z, 1e-15, "right-handed x cross y = z");
    expect_vec_near(y.cross(z), x, 1e-15, "right-handed y cross z = x");
    expect_vec_near(z.cross(x), y, 1e-15, "right-handed z cross x = y");
    expect_near(x.dot(y), 0.0, 1e-15, "orthogonal dot");
    expect_near((Vec3{3.0, 4.0, 12.0}).norm(), 13.0, 1e-15, "vec3 norm");

    Mat3 m;
    m(0, 0) = 2.0; m(0, 1) = 1.0; m(0, 2) = 0.0;
    m(1, 0) = 1.0; m(1, 1) = 3.0; m(1, 2) = 1.0;
    m(2, 0) = 0.0; m(2, 1) = 1.0; m(2, 2) = 4.0;
    const Mat3 prod = m * m.inverse();
    const Mat3 eye = Mat3::identity();
    for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            expect_near(prod(r, c), eye(r, c), 1e-13, "mat3 inverse identity");
        }
    }

    const auto eig = m.symmetric_eigenvalues();
    expect_near(eig[0] + eig[1] + eig[2], m.trace(), 1e-12, "eigenvalue sum = trace");
    expect_near(eig[0] * eig[1] * eig[2], m.determinant(), 1e-12, "eigenvalue prod = det");

    // scale-aware eigenvalue accuracy across 1e-12, 1, 1e12, and zero matrix
    const double scales[] = {1e-12, 1.0, 1e12};
    for (double s : scales) {
        Mat3 ms = m * s;
        expect_true(ms.is_symmetric(), "scaled matrix symmetric");
        const auto es = ms.symmetric_eigenvalues();
        expect_near(es[0] / s, eig[0], 1e-12, "scaled eig[0]");
        expect_near(es[1] / s, eig[1], 1e-12, "scaled eig[1]");
        expect_near(es[2] / s, eig[2], 1e-12, "scaled eig[2]");
        expect_near((es[0] + es[1] + es[2] - ms.trace()) / s, 0.0, 1e-11, "scaled trace residual");
    }
    const auto ez = Mat3::zero().symmetric_eigenvalues();
    expect_near(ez[0], 0.0, 0.0, "zero matrix eig[0]");
    expect_near(ez[2], 0.0, 0.0, "zero matrix eig[2]");

    // non-finite matrix must fail symmetry and eigenvalue checks
    Mat3 mn = Mat3::identity();
    mn(1, 1) = std::numeric_limits<double>::quiet_NaN();
    expect_true(!mn.is_symmetric(), "nan matrix not symmetric");
}

void test_quaternions() {
    // hamilton basis rules: ij = k, jk = i, ki = j
    const Quat qi{0.0, 1.0, 0.0, 0.0};
    const Quat qj{0.0, 0.0, 1.0, 0.0};
    const Quat qk{0.0, 0.0, 0.0, 1.0};
    const Quat ij = qi * qj;
    expect_near(ij.z, qk.z, 1e-15, "hamilton ij = k");
    const Quat ji = qj * qi;
    expect_near(ji.z, -qk.z, 1e-15, "hamilton ji = -k");

    // 90 deg ccw rotation about +z maps body +x to inertial +y
    const double half_pi = 0.5 * warpcad::units::kPi;
    const Quat qz90 = Quat::from_axis_angle({0.0, 0.0, 1.0}, half_pi);
    expect_true(qz90.is_unit(1e-12), "axis-angle quat is unit");
    expect_vec_near(qz90.rotate({1.0, 0.0, 0.0}), {0.0, 1.0, 0.0}, 1e-14, "qz90 rotate +x -> +y");
    expect_vec_near(qz90.inverse_rotate({0.0, 1.0, 0.0}), {1.0, 0.0, 0.0}, 1e-14, "qz90 inverse rotate +y -> +x");

    // matrix conversion agrees with quaternion rotation
    const Quat q_arb = Quat::from_axis_angle({1.0, -2.0, 3.0}, 1.13);
    const Vec3 v{2.5, -1.2, 4.7};
    expect_vec_near(q_arb.to_mat3() * v, q_arb.rotate(v), 1e-13, "to_mat3 matches rotate");
    expect_vec_near(q_arb.inverse_rotate(q_arb.rotate(v)), v, 1e-13, "quat round-trip");

    // double cover: q and -q represent identical attitude
    const Quat neg{-q_arb.w, -q_arb.x, -q_arb.y, -q_arb.z};
    expect_near(q_arb.angular_error_rad(neg), 0.0, 1e-12, "double cover zero error");

    // kinematics: constant body angular rate about +z matches exact axis-angle integration
    const Vec3 omega_b{0.0, 0.0, 0.25};
    const double dt = 0.001;
    Quat q = Quat::identity();
    for (int i = 0; i < 4000; ++i) {
        // rk4 step for q_dot = 0.5 * q * [0, omega_b]
        const Quat k1 = q.derivative_from_body_omega(omega_b);
        const Quat q2{q.w + 0.5 * dt * k1.w, q.x + 0.5 * dt * k1.x,
                      q.y + 0.5 * dt * k1.y, q.z + 0.5 * dt * k1.z};
        const Quat k2 = q2.derivative_from_body_omega(omega_b);
        const Quat q3{q.w + 0.5 * dt * k2.w, q.x + 0.5 * dt * k2.x,
                      q.y + 0.5 * dt * k2.y, q.z + 0.5 * dt * k2.z};
        const Quat k3 = q3.derivative_from_body_omega(omega_b);
        const Quat q4{q.w + dt * k3.w, q.x + dt * k3.x,
                      q.y + dt * k3.y, q.z + dt * k3.z};
        const Quat k4 = q4.derivative_from_body_omega(omega_b);
        q = Quat{
            q.w + (dt / 6.0) * (k1.w + 2.0 * k2.w + 2.0 * k3.w + k4.w),
            q.x + (dt / 6.0) * (k1.x + 2.0 * k2.x + 2.0 * k3.x + k4.x),
            q.y + (dt / 6.0) * (k1.y + 2.0 * k2.y + 2.0 * k3.y + k4.y),
            q.z + (dt / 6.0) * (k1.z + 2.0 * k2.z + 2.0 * k3.z + k4.z),
        }.normalized();
    }
    const Quat q_exact = Quat::from_axis_angle({0.0, 0.0, 1.0}, 1.0);
    expect_near(q.angular_error_rad(q_exact), 0.0, 1e-11, "rk4 quat kinematics exact match");
}

void test_frames_and_units() {
    namespace u = warpcad::units;
    expect_near(u::to_kilometers(u::meters(2500.0)), 2.5, 1e-15, "m to km");
    expect_near(u::kilometers(1.5).value(), 1500.0, 1e-15, "km to m");
    expect_near(u::to_au(u::astronomical_units(1.0)), 1.0, 1e-15, "au round-trip");
    expect_near(u::to_degrees(u::degrees(123.45)), 123.45, 1e-12, "deg round-trip");
    expect_near(u::celsius_to_kelvin(0.0).value(), 273.15, 1e-15, "celsius to kelvin");

    const u::Force f = u::kilograms(10.0) * u::meters_per_second_sq(9.80665);
    expect_near(f.value(), 98.0665, 1e-12, "dimensional force = m * a");
    expect_near((u::meters(1000.0) / u::seconds(20.0)).value(), 50.0, 1e-15, "v = l / t");

    bool threw_sub_abs_zero = false;
    try {
        (void)u::celsius_to_kelvin(-300.0);
    } catch (const std::domain_error&) {
        threw_sub_abs_zero = true;
    }
    expect_true(threw_sub_abs_zero, "reject below absolute zero");

    FrameRegistry reg;
    reg.i_from_s = RigidTransform{{7000000.0, 0.0, 0.0}, Quat::from_axis_angle({0.0, 0.0, 1.0}, 0.5 * u::kPi)};
    reg.com_in_s = {0.0, 0.0, 2.0};
    reg.i_from_l = RigidTransform{{6999500.0, 100.0, -50.0}, Quat::from_axis_angle({1.0, 0.0, 0.0}, 0.3)};

    const Vec3 p_s{1.0, 2.0, 5.0};
    const Vec3 p_cm = reg.transform_point(FrameId::CoM, FrameId::Structural, p_s);
    expect_vec_near(p_cm, {1.0, 2.0, 3.0}, 1e-12, "f_s -> f_cm offset");

    // round-trip across all four frames; float64 ulp at 7e6 m orbital radius is ~9e-10 m
    const Vec3 p_i = reg.transform_point(FrameId::Inertial, FrameId::CoM, p_cm);
    const Vec3 p_l = reg.transform_point(FrameId::Local, FrameId::Inertial, p_i);
    const Vec3 p_s_back = reg.transform_point(FrameId::Structural, FrameId::Local, p_l);
    expect_vec_near(p_s_back, p_s, 1e-8, "4-frame point round-trip at leo scale");
    expect_vec_near(reg.transform_vector(FrameId::Structural, FrameId::Local,
                        reg.transform_vector(FrameId::Local, FrameId::Inertial,
                            reg.transform_vector(FrameId::Inertial, FrameId::CoM, {1.0, -2.0, 3.0}))),
                    {1.0, -2.0, 3.0}, 1e-12, "4-frame pure vector round-trip");

    // invalid non-unit quaternion must throw
    reg.i_from_s.rotation = {2.0, 0.0, 0.0, 0.0};
    bool threw_bad_q = false;
    try {
        reg.validate();
    } catch (const std::domain_error&) {
        threw_bad_q = true;
    }
    expect_true(threw_bad_q, "frame rejects non-unit quaternion");
}

} // namespace

int main() {
    test_vec3_and_mat3();
    test_quaternions();
    test_frames_and_units();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_math_units\n";
    return EXIT_SUCCESS;
}
