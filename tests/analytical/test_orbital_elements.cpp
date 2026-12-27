#include "core/units/si_units.hpp"
#include "physics/dynamics/orbital_elements.hpp"
#include "physics/gravity/point_mass_gravity.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace {

using warpcad::math::Vec3;
using warpcad::physics::earth_j2000;
using warpcad::physics::elements_to_state;
using warpcad::physics::state_to_elements;

int g_failures = 0;

void expect_true(bool cond, const char* label) {
    if (!cond) {
        std::cerr << "FAIL [" << label << "]\n";
        ++g_failures;
    }
}

void expect_near(double a, double b, double tol, const char* label) {
    if (!std::isfinite(a) || !std::isfinite(b) || std::abs(a - b) > tol) {
        std::cerr << "FAIL [" << label << "]: got " << a << ", expected " << b
                  << " (diff=" << std::abs(a - b) << " > " << tol << ")\n";
        ++g_failures;
    }
}

void expect_vec_near(const Vec3& a, const Vec3& b, double tol, const char* label) {
    const double err = (a - b).norm();
    if (!std::isfinite(err) || err > tol) {
        std::cerr << "FAIL [" << label << "]: err=" << err << " > " << tol << "\n";
        ++g_failures;
    }
}

void test_vector4_inclined_roundtrip() {
    namespace u = warpcad::units;
    const double mu = earth_j2000().mu_m3_s2;

    const double a = 10000000.0;
    const double e = 0.2;
    const double inc = u::degrees(30.0).value();
    const double raan = u::degrees(40.0).value();
    const double argp = u::degrees(50.0).value();
    const double nu = u::degrees(60.0).value();

    const auto st = elements_to_state(a, e, inc, raan, argp, nu, mu);
    // wolfram + python verified reference vectors
    expect_vec_near(st.position_m, {-6851796.624806373, 3521968.417988442, 4100476.890702146},
                    1e-6, "elements_to_state r");
    expect_vec_near(st.velocity_m_s, {-4629.021525189739, -5439.215201064628, -687.741314015820},
                    1e-9, "elements_to_state v");

    const auto oe = state_to_elements(st.position_m, st.velocity_m_s, mu);
    expect_true(!oe.is_circular && !oe.is_equatorial && oe.is_elliptical, "inclined flags");
    expect_near((oe.semi_major_axis_m - a) / a, 0.0, 1e-11, "recover a");
    expect_near(oe.eccentricity, e, 1e-11, "recover e");
    expect_near(oe.inclination_rad, inc, 1e-11, "recover i");
    expect_near(oe.raan_rad, raan, 1e-11, "recover raan");
    expect_near(oe.arg_perigee_rad, argp, 1e-11, "recover arg_perigee");
    expect_near(oe.true_anomaly_rad, nu, 1e-11, "recover true_anomaly");
}

void test_singular_cases() {
    const double mu = earth_j2000().mu_m3_s2;

    // circular equatorial orbit at 7000 km
    const double r_c = 7000000.0;
    const double v_c = std::sqrt(mu / r_c);
    const auto ce = state_to_elements({0.0, r_c, 0.0}, {-v_c, 0.0, 0.0}, mu);
    expect_true(ce.is_circular && ce.is_equatorial && ce.is_elliptical, "circular equatorial flags");
    expect_near(ce.raan_rad, 0.0, 1e-15, "equatorial raan = 0");
    expect_near(ce.arg_perigee_rad, 0.0, 1e-15, "circular arg_perigee = 0");
    expect_near(ce.true_anomaly_rad, 0.5 * warpcad::units::kPi, 1e-12, "true longitude = pi/2");

    // degenerate rectilinear zero-h orbit must throw
    bool threw = false;
    try {
        (void)state_to_elements({7000000.0, 0.0, 0.0}, {1000.0, 0.0, 0.0}, mu);
    } catch (const std::domain_error&) {
        threw = true;
    }
    expect_true(threw, "reject rectilinear zero-h orbit");
}

} // namespace

int main() {
    test_vector4_inclined_roundtrip();
    test_singular_cases();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_orbital_elements\n";
    return EXIT_SUCCESS;
}
