#include "core/math/quat.hpp"
#include "core/units/si_units.hpp"
#include "physics/mass_properties/mass_properties.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace {

using warpcad::math::Mat3;
using warpcad::math::Quat;
using warpcad::math::Vec3;
namespace phys = warpcad::physics;

int g_failures = 0;

void expect_near(double a, double b, double tol, const char* label) {
    if (!std::isfinite(a) || !std::isfinite(b) || std::abs(a - b) > tol) {
        std::cerr << "FAIL [" << label << "]: got " << a << ", expected " << b
                  << " (diff " << std::abs(a - b) << " > " << tol << ")\n";
        ++g_failures;
    }
}

void expect_mat_near(const Mat3& a, const Mat3& b, double tol, const char* label) {
    for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            if (std::abs(a(r, c) - b(r, c)) > tol) {
                std::cerr << "FAIL [" << label << "] (" << r << "," << c << "): got "
                          << a(r, c) << ", expected " << b(r, c) << "\n";
                ++g_failures;
            }
        }
    }
}

void expect_true(bool cond, const char* label) {
    if (!cond) {
        std::cerr << "FAIL [" << label << "]\n";
        ++g_failures;
    }
}

void test_analytical_primitives() {
    // solid box: m=12, lx=2, ly=3, lz=4 -> i_xx=25, i_yy=20, i_zz=13
    const auto box = phys::solid_box(12.0, 2.0, 3.0, 4.0);
    expect_true(box.is_valid_inertia(), "box valid inertia");
    expect_mat_near(box.inertia_kg_m2, Mat3::diagonal(25.0, 20.0, 13.0), 1e-12, "solid box inertia");

    // solid sphere: m=10, r=2 -> i=16
    const auto sphere = phys::solid_sphere(10.0, 2.0);
    expect_true(sphere.is_valid_inertia(), "sphere valid inertia");
    expect_mat_near(sphere.inertia_kg_m2, Mat3::diagonal(16.0, 16.0, 16.0), 1e-12, "solid sphere inertia");

    // thin spherical shell: m=6, r=3 -> i=36
    const auto shell = phys::spherical_shell(6.0, 3.0);
    expect_true(shell.is_valid_inertia(), "shell valid inertia");
    expect_mat_near(shell.inertia_kg_m2, Mat3::diagonal(36.0, 36.0, 36.0), 1e-12, "shell inertia");

    // solid cylinder along z: m=12, r=2, l=6 -> i_zz=24, i_xx=i_yy=48
    const auto cyl = phys::solid_cylinder_z(12.0, 2.0, 6.0);
    expect_true(cyl.is_valid_inertia(), "cylinder valid inertia");
    expect_mat_near(cyl.inertia_kg_m2, Mat3::diagonal(48.0, 48.0, 24.0), 1e-12, "solid cylinder inertia");

    // hollow cylinder along z: m=12, ri=1, ro=2, l=6 -> r1^2+r2^2=5 -> i_zz=30, i_xx=51
    const auto tube = phys::hollow_cylinder_z(12.0, 1.0, 2.0, 6.0);
    expect_true(tube.is_valid_inertia(), "hollow cylinder valid inertia");
    expect_mat_near(tube.inertia_kg_m2, Mat3::diagonal(51.0, 51.0, 30.0), 1e-12, "hollow cylinder inertia");
}

void test_parallel_axis_and_rotation() {
    // two equal point masses at (-d, 0, 0) and (+d, 0, 0)
    const auto two_pts = phys::combine_mass_properties({
        {phys::point_mass(5.0, {}), {-2.0, 0.0, 0.0}, Quat::identity()},
        {phys::point_mass(5.0, {}), {2.0, 0.0, 0.0}, Quat::identity()},
    });
    expect_near(two_pts.mass_kg, 10.0, 1e-15, "two-mass total mass");
    expect_near(two_pts.com_m.norm(), 0.0, 1e-15, "two-mass com origin");
    expect_mat_near(two_pts.inertia_kg_m2, Mat3::diagonal(0.0, 40.0, 40.0), 1e-12, "two-mass inertia");

    // rotating cylinder 90 deg about +y swaps z symmetry axis onto x axis
    const auto cyl = phys::solid_cylinder_z(12.0, 2.0, 6.0);
    const Quat qy90 = Quat::from_axis_angle({0.0, 1.0, 0.0}, 0.5 * warpcad::units::kPi);
    const auto rotated = phys::combine_mass_properties({
        {cyl, {0.0, 0.0, 0.0}, qy90},
    });
    expect_mat_near(rotated.inertia_kg_m2, Mat3::diagonal(24.0, 48.0, 48.0), 1e-11, "rotated cylinder inertia");

    // shifting single body rigidly must leave com-centered inertia unchanged
    const auto shifted = phys::combine_mass_properties({
        {cyl, {10.0, -5.0, 3.0}, qy90},
    });
    expect_near((shifted.com_m - Vec3{10.0, -5.0, 3.0}).norm(), 0.0, 1e-12, "shifted com");
    expect_mat_near(shifted.inertia_kg_m2, rotated.inertia_kg_m2, 1e-11, "shifted com inertia invariant");

    // asymmetric offset shifts com and produces nonzero product of inertia
    const auto asym = phys::combine_mass_properties({
        {phys::point_mass(1.0, {}), {0.0, 0.0, 0.0}, Quat::identity()},
        {phys::point_mass(1.0, {}), {2.0, 2.0, 0.0}, Quat::identity()},
    });
    expect_near((asym.com_m - Vec3{1.0, 1.0, 0.0}).norm(), 0.0, 1e-12, "asymmetric com");
    expect_near(asym.inertia_kg_m2(0, 1), -2.0, 1e-12, "product of inertia i_xy");
    expect_true(asym.is_valid_inertia(), "asymmetric tensor valid");
}

void test_invalid_inertia_rejected() {
    // violates triangle inequality: 100 > 1 + 1
    const phys::MassProperties bad_tri{10.0, {}, Mat3::diagonal(1.0, 1.0, 100.0)};
    expect_true(!bad_tri.is_valid_inertia(), "reject triangle inequality violation");

    // non-symmetric tensor
    Mat3 non_sym = Mat3::diagonal(10.0, 10.0, 10.0);
    non_sym(0, 1) = 2.0;
    const phys::MassProperties bad_sym{10.0, {}, non_sym};
    expect_true(!bad_sym.is_valid_inertia(), "reject non-symmetric tensor");

    // negative eigenvalue
    const phys::MassProperties bad_neg{10.0, {}, Mat3::diagonal(-1.0, 5.0, 5.0)};
    expect_true(!bad_neg.is_valid_inertia(), "reject negative principal inertia");

    // zero-mass with nonzero inertia must be rejected
    const phys::MassProperties bad_zero_mass{0.0, {}, Mat3::diagonal(1.0, 1.0, 1.0)};
    expect_true(!bad_zero_mass.is_valid_inertia(), "reject zero mass with nonzero inertia");

    // zero-mass with zero inertia is valid
    const phys::MassProperties ok_zero_mass{0.0, {}, Mat3::zero()};
    expect_true(ok_zero_mass.is_valid_inertia(), "accept zero mass with zero inertia");

    // non-finite mass rejected
    const phys::MassProperties bad_nan{std::numeric_limits<double>::quiet_NaN(), {}, Mat3::zero()};
    expect_true(!bad_nan.is_valid_inertia(), "reject nan mass");

    // scale invariance across 1e-12, 1, and 1e12
    const double scales[] = {1e-12, 1.0, 1e12};
    for (double s : scales) {
        const auto b = phys::solid_box(12.0 * s, 2.0, 3.0, 4.0);
        expect_true(b.is_valid_inertia(), "scaled box valid inertia");
        expect_near(b.inertia_kg_m2(0, 0) / s, 25.0, 1e-12, "scaled box i_xx");
        // tiny relative asymmetry within tolerance accepted; gross asymmetry rejected
        Mat3 bad_s = b.inertia_kg_m2;
        bad_s(0, 1) = 0.01 * s;
        expect_true(!(phys::MassProperties{12.0 * s, {}, bad_s}).is_valid_inertia(),
                    "scaled asymmetric inertia rejected");
    }

    // extreme aspect ratio slender rod (r=1e-3, l=100) remains valid
    const auto rod = phys::solid_cylinder_z(10.0, 1e-3, 100.0);
    expect_true(rod.is_valid_inertia(), "slender rod valid inertia");

    // aggregate total mass overflow must throw
    bool threw_overflow = false;
    try {
        const double huge = 1e308;
        const phys::MassProperties m1{huge, {}, Mat3::zero()};
        const phys::MassProperties m2{huge, {}, Mat3::zero()};
        (void)phys::combine_mass_properties({
            {m1, {0.0, 0.0, 0.0}, Quat::identity()},
            {m2, {1.0, 0.0, 0.0}, Quat::identity()},
        });
    } catch (const std::overflow_error&) {
        threw_overflow = true;
    }
    expect_true(threw_overflow, "combine_mass_properties rejects total mass overflow");

    // weighted position overflow must throw even when total mass is finite
    bool threw_pos_overflow = false;
    try {
        const phys::MassProperties m1{1e200, {}, Mat3::zero()};
        (void)phys::combine_mass_properties({
            {m1, {1e200, 0.0, 0.0}, Quat::identity()},
        });
    } catch (const std::overflow_error&) {
        threw_pos_overflow = true;
    }
    expect_true(threw_pos_overflow, "combine_mass_properties rejects weighted pos overflow");
}

} // namespace

int main() {
    test_analytical_primitives();
    test_parallel_axis_and_rotation();
    test_invalid_inertia_rejected();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_mass_properties\n";
    return EXIT_SUCCESS;
}
