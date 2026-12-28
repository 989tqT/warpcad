#include "environment/celestial_body.hpp"
#include "physics/gravity/multi_body_gravity.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

namespace env = warpcad::environment;
namespace phys = warpcad::physics;
using warpcad::math::Vec3;

int g_failures = 0;

void expect_true(bool cond, const char* label) {
    if (!cond) {
        std::cerr << "FAIL [" << label << "]\n";
        ++g_failures;
    }
}

void expect_near(double actual, double expected, double abs_tol, const char* label) {
    if (!std::isfinite(actual) || !std::isfinite(expected) || std::abs(actual - expected) > abs_tol) {
        std::cerr << "FAIL [" << label << "]: got " << actual << ", expected " << expected
                  << " (abs_tol=" << abs_tol << ")\n";
        ++g_failures;
    }
}

void expect_rel_near(double actual, double expected, double rel_tol, const char* label) {
    if (!std::isfinite(actual) || !std::isfinite(expected)) {
        std::cerr << "FAIL [" << label << "]: non-finite actual=" << actual
                  << " expected=" << expected << "\n";
        ++g_failures;
        return;
    }
    if (expected == 0.0) {
        if (std::abs(actual) > rel_tol) {
            std::cerr << "FAIL [" << label << "]: got " << actual << ", expected 0 (abs_tol="
                      << rel_tol << ")\n";
            ++g_failures;
        }
        return;
    }
    const double rel = std::abs(actual / expected - 1.0);
    if (!std::isfinite(rel) || rel > rel_tol) {
        std::cerr << "FAIL [" << label << "]: got " << actual << ", expected " << expected
                  << " (rel_err=" << rel << ", rel_tol=" << rel_tol << ")\n";
        ++g_failures;
    }
}

// independent direct cowell differential acceleration for cross-validation
Vec3 cowell_third_body(const Vec3& r_sc, const Vec3& r_cj, double mu_j) {
    const Vec3 d = r_sc - r_cj;
    const double d_norm = std::hypot(d.x, d.y, d.z);
    const double r_norm = std::hypot(r_cj.x, r_cj.y, r_cj.z);
    return (d / (d_norm * d_norm * d_norm) + r_cj / (r_norm * r_norm * r_norm)) * (-mu_j);
}

// static two-center point evaluation (trajectory energy conservation belongs in phase 3c)
void test_vector_3a_static_two_center() {
    const auto m1 = env::custom_body("m1", "Mass 1", 1.0e14, 1.0e3);
    const auto m2 = env::custom_body("m2", "Mass 2", 1.0e14, 1.0e3);
    const std::vector<phys::ActiveBodyState> bodies{
        {m1, {-2.0e7, 0.0, 0.0}},
        {m2, {+2.0e7, 0.0, 0.0}},
    };
    const Vec3 r{0.0, 1.0e7, 0.0};

    const auto g = phys::direct_barycentric_gravity(r, bodies);
    expect_true(g.ok && g.status == phys::MultiBodyGravityStatus::Ok, "3a gravity ok");
    expect_near(g.acceleration_m_s2.x, 0.0, 1e-16, "3a ax symmetry zero");
    expect_near(g.acceleration_m_s2.z, 0.0, 1e-16, "3a az symmetry zero");
    expect_rel_near(g.acceleration_m_s2.y, -0.1788854381999832, 1e-15, "3a ay exact");

    const auto p = phys::multi_body_potential(r, bodies);
    expect_true(p.ok && p.status == phys::MultiBodyGravityStatus::Ok, "3a potential ok");
    expect_rel_near(p.potential_j_kg, -8944271.909999159, 1e-15, "3a phi exact");

    // empty body list yields zero gravity
    const auto g0 = phys::direct_barycentric_gravity(r, {});
    expect_true(g0.ok && g0.acceleration_m_s2.norm() == 0.0, "3a empty bodies zero gravity");
}

void test_vector_3b_earth_moon_l1_de440() {
    const auto earth = env::earth_de440();
    const auto moon = env::moon_de440();
    const double d_em = 384400000.0;
    const double mu_tot = earth.mu_m3_s2 + moon.mu_m3_s2;
    const double mu_star = moon.mu_m3_s2 / mu_tot;
    const double xi_l1 = 0.836915131750372;
    const double omega = std::sqrt(mu_tot / (d_em * d_em * d_em));

    expect_rel_near(mu_star, 0.012150584394710, 1e-12, "3b mu_star");
    expect_rel_near(omega, 2.665314379296889e-6, 1e-14, "3b omega");

    // barycentric frame positions along +x earth -> moon
    const Vec3 r_e{-mu_star * d_em, 0.0, 0.0};
    const Vec3 r_m{(1.0 - mu_star) * d_em, 0.0, 0.0};
    const Vec3 r_l1{xi_l1 * d_em, 0.0, 0.0};

    expect_near((r_l1 - r_e).x, 326380861.286169, 1e-6, "3b earth distance");
    expect_near((r_m - r_l1).x, 58019138.713831, 1e-6, "3b moon distance");

    const std::vector<phys::ActiveBodyState> bodies{
        {earth, r_e},
        {moon, r_m},
    };
    const auto g_bary = phys::direct_barycentric_gravity(r_l1, bodies);
    expect_true(g_bary.ok, "3b barycentric gravity ok");

    // rotating-frame effective acceleration: a_eff = a_grav + omega^2 * r_bary
    const Vec3 a_eff = g_bary.acceleration_m_s2 + Vec3{omega * omega * r_l1.x, 0.0, 0.0};
    expect_true(a_eff.norm() <= 1e-11, "3b l1 rotating effective accel <= 1e-11");

    // verify central-body-relative battin form matches barycentric difference (a_sc - a_earth)
    const Vec3 a_earth_from_moon = (r_m - r_e) * (moon.mu_m3_s2 / (d_em * d_em * d_em));
    const auto g_rel = phys::central_body_relative_gravity_battin(r_l1 - r_e, "earth", bodies);
    expect_true(g_rel.ok, "3b battin relative ok");
    const Vec3 a_rel_expected = g_bary.acceleration_m_s2 - a_earth_from_moon;
    expect_near((g_rel.acceleration_m_s2 - a_rel_expected).norm(), 0.0, 1e-14,
                "3b battin matches barycentric difference");
}

void test_vector_3c_and_multi_ratio_battin_vs_cowell() {
    const auto earth = env::earth_de440();
    const auto moon = env::moon_de440();
    const double d_em = 384400000.0;
    const Vec3 r_moon{d_em, 0.0, 0.0};

    // vector 3c exact leo lunar tidal perturbation
    const Vec3 r_leo{6778137.0, 0.0, 0.0};
    const auto p_leo = phys::third_body_perturbation_battin(r_leo, r_moon, moon);
    const Vec3 c_leo = cowell_third_body(r_leo, r_moon, moon.mu_m3_s2);
    expect_true(p_leo.ok, "3c battin leo ok");
    expect_rel_near(p_leo.acceleration_m_s2.x, 1.201824195767183e-6, 1e-14, "3c battin vs wolfram");
    expect_rel_near(p_leo.acceleration_m_s2.x, c_leo.x, 1e-14, "3c battin vs cowell leo");
    expect_near(p_leo.acceleration_m_s2.y, 0.0, 1e-25, "3c tidal y zero");
    expect_near(p_leo.acceleration_m_s2.z, 0.0, 1e-25, "3c tidal z zero");

    // multi-ratio cross-check (exact wolfram 30-digit references for small and large ratios)
    struct RatioRef {
        double ratio;
        double exact_ax;
        double cowell_rel_limit;
    };
    const RatioRef refs[] = {
        {1.0e-6, 6.636025970457064e-11, 1.0e-10},  // cowell loses ~5 digits via cancellation
        {1.0e-4, 6.637011551559143e-9,  1.0e-12},
        {0.1,    7.782981747652814e-6,  1.0e-14},
        {0.9,    3.284827928127785e-3,  1.0e-14},
        {1.5,   -1.659004004104942e-4,  1.0e-14},
        {10.0,  -3.358971070039635e-5,  1.0e-14},
    };
    for (const auto& ref : refs) {
        const Vec3 r_sc{ref.ratio * d_em, 0.0, 0.0};
        const auto pb = phys::third_body_perturbation_battin(r_sc, r_moon, moon);
        const Vec3 pc = cowell_third_body(r_sc, r_moon, moon.mu_m3_s2);
        expect_true(pb.ok, "multi-ratio battin ok");
        // battin stays near machine precision even at ratio = 1e-6 where cowell cancels
        expect_rel_near(pb.acceleration_m_s2.x, ref.exact_ax, 1e-14, "multi-ratio battin vs exact");
        expect_rel_near(pb.acceleration_m_s2.x, pc.x, ref.cowell_rel_limit, "multi-ratio battin vs cowell");
    }

    // near-zero perturbation limit (r_sc = 0 -> tidal = 0)
    const auto p_zero = phys::third_body_perturbation_battin({0.0, 0.0, 0.0}, r_moon, moon);
    expect_true(p_zero.ok && p_zero.acceleration_m_s2.norm() == 0.0, "near-zero r_sc tidal zero");

    // 3d non-collinear check matches cowell
    const Vec3 r_3d{1.5e7, -2.0e7, 0.7e7};
    const Vec3 r_cj_3d{3.0e8, 2.2e8, -0.5e8};
    const auto p_3d = phys::third_body_perturbation_battin(r_3d, r_cj_3d, moon);
    const Vec3 c_3d = cowell_third_body(r_3d, r_cj_3d, moon.mu_m3_s2);
    expect_true(p_3d.ok, "3d battin ok");
    expect_rel_near((p_3d.acceleration_m_s2 - c_3d).norm() + c_3d.norm(), c_3d.norm(), 1e-14,
                    "3d non-collinear battin vs cowell");

    // adding a very distant body must not degrade central-body relative precision
    const std::vector<phys::ActiveBodyState> earth_moon{
        {earth, {0.0, 0.0, 0.0}},
        {moon, r_moon},
    };
    const auto g_em = phys::central_body_relative_gravity_battin(r_leo, "earth", earth_moon);
    const auto distant = env::custom_body("distant", "Distant Mass", 1.0e14, 1.0e4);
    const std::vector<phys::ActiveBodyState> with_distant{
        {earth, {0.0, 0.0, 0.0}},
        {moon, r_moon},
        {distant, {1.0e15, 0.0, 0.0}},
    };
    const auto g_em_d = phys::central_body_relative_gravity_battin(r_leo, "earth", with_distant);
    expect_true(g_em.ok && g_em_d.ok, "distant body gravity ok");
    expect_rel_near(g_em_d.acceleration_m_s2.x, g_em.acceleration_m_s2.x, 1e-15,
                    "distant body introduces zero cancellation");

    // extreme-distance regression: mu/r^3 (~1e-460) underflows, mu/r^2 (~1e-300) is representable
    const auto super_distant = env::custom_body("super_distant", "Super Distant", 1.0e20, 1.0e4);
    const auto d_ext = phys::direct_barycentric_gravity({1.0e160, 0.0, 0.0},
                                                        {{super_distant, {0.0, 0.0, 0.0}}});
    expect_true(d_ext.ok, "direct 1e160 m ok");
    expect_rel_near(d_ext.acceleration_m_s2.x, -1.0e-300, 1e-15, "direct 1e160 m nonzero exact");

    const auto b_ext = phys::third_body_perturbation_battin(
        {1.0e158, 0.0, 0.0}, {1.0e160, 0.0, 0.0}, super_distant);
    expect_true(b_ext.ok, "battin 1e160 m ok");
    expect_rel_near(b_ext.acceleration_m_s2.x, 2.0304050607080847e-302, 1e-14,
                    "battin 1e160 m nonzero exact");

    // extreme-ratio battin regression: mu/d^2 (~1e-420) underflows alone, while
    // ||bracket_hat|| (~1e100) yields representable subnormal -1.0e-320 m/s^2
    const auto b_sub = phys::third_body_perturbation_battin(
        {1.0e220, 0.0, 0.0}, {1.0e170, 0.0, 0.0}, super_distant);
    expect_true(b_sub.ok && b_sub.acceleration_m_s2.x != 0.0, "battin subnormal 1e-320 nonzero");
    expect_rel_near(b_sub.acceleration_m_s2.x, -9.9998886718268301e-321, 1e-15,
                    "battin subnormal exact");

    // overflowing q (1e104) and unrepresentable subnormal underflow (< 5e-324) fail closed
    const auto b_q_ovf = phys::third_body_perturbation_battin(
        {1.0e222, 0.0, 0.0}, {1.0e170, 0.0, 0.0}, super_distant);
    expect_true(!b_q_ovf.ok && b_q_ovf.status == phys::MultiBodyGravityStatus::NumericalError,
                "battin q^3 overflow fails closed with NumericalError");
    const auto b_true_uf = phys::third_body_perturbation_battin(
        {1.0e220, 0.0, 0.0}, {1.0e200, 0.0, 0.0}, super_distant);
    expect_true(!b_true_uf.ok && b_true_uf.status == phys::MultiBodyGravityStatus::NumericalError,
                "battin true subnormal underflow fails closed with NumericalError");

    // nonzero r_sc with r_sc / r_cj underflowing to zero must fail closed (never Ok zero)
    const auto huge_mu = env::custom_body("huge_mu", "Huge Mu", 1.0e308, 1.0);
    const auto b_zero_bracket = phys::third_body_perturbation_battin(
        {4.9406564584124654e-324, 0.0, 0.0}, {1.0e100, 0.0, 0.0}, huge_mu);
    expect_true(!b_zero_bracket.ok &&
                    b_zero_bracket.status == phys::MultiBodyGravityStatus::NumericalError,
                "battin underflowed zero bracket fails closed with NumericalError");
}

void test_vector_3e_impact_and_domain_guards() {
    const auto earth = env::earth_de440();
    const auto moon = env::moon_de440();
    const std::vector<phys::ActiveBodyState> bodies{
        {earth, {0.0, 0.0, 0.0}},
        {moon, {384400000.0, 0.0, 0.0}},
    };

    // vector 3e: spacecraft inside moon radius far from earth
    const Vec3 r_hit_moon{384400000.0 + 1700000.0, 0.0, 0.0};
    const auto g_b = phys::direct_barycentric_gravity(r_hit_moon, bodies);
    expect_true(!g_b.ok && g_b.status == phys::MultiBodyGravityStatus::ImpactOrSingularity &&
                    g_b.impact_body_id == "moon",
                "3e barycentric moon impact id");
    const auto g_r = phys::central_body_relative_gravity_battin(r_hit_moon, "earth", bodies);
    expect_true(!g_r.ok && g_r.status == phys::MultiBodyGravityStatus::ImpactOrSingularity &&
                    g_r.impact_body_id == "moon",
                "3e battin moon impact id");
    const auto p_m = phys::multi_body_potential(r_hit_moon, bodies);
    expect_true(!p_m.ok && p_m.status == phys::MultiBodyGravityStatus::ImpactOrSingularity &&
                    p_m.impact_body_id == "moon",
                "3e potential moon impact id");

    // exact surface boundary triggers impact (<= min_radius_m)
    const Vec3 r_moon_surface{384400000.0 + moon.min_radius_m, 0.0, 0.0};
    expect_true(phys::direct_barycentric_gravity(r_moon_surface, bodies).status ==
                    phys::MultiBodyGravityStatus::ImpactOrSingularity,
                "exact surface triggers impact");

    // overlapping collision determinism independent of input vector order
    const auto alpha = env::custom_body("alpha", "Alpha", 1e12, 1000.0);
    const auto beta = env::custom_body("beta", "Beta", 1e12, 1000.0);
    const auto ov1 = phys::direct_barycentric_gravity({0.0, 0.0, 0.0},
                                                     {{beta, {500.0, 0.0, 0.0}}, {alpha, {500.0, 0.0, 0.0}}});
    const auto ov2 = phys::direct_barycentric_gravity({0.0, 0.0, 0.0},
                                                     {{alpha, {500.0, 0.0, 0.0}}, {beta, {500.0, 0.0, 0.0}}});
    expect_true(ov1.status == phys::MultiBodyGravityStatus::ImpactOrSingularity &&
                    ov2.status == phys::MultiBodyGravityStatus::ImpactOrSingularity &&
                    ov1.impact_body_id == "alpha" && ov2.impact_body_id == "alpha",
                "overlapping tie-break lexicographically deterministic");
    // deeper penetration wins over lexicographical order
    const auto ov_depth = phys::direct_barycentric_gravity(
        {0.0, 0.0, 0.0}, {{alpha, {900.0, 0.0, 0.0}}, {beta, {100.0, 0.0, 0.0}}});
    expect_true(ov_depth.impact_body_id == "beta", "deeper penetration wins");

    // invalid battin f(q) domains: 1 + q <= 0 and non-finite
    expect_true(!phys::battin_f(-1.0).ok, "battin_f rejects q = -1");
    expect_true(!phys::battin_f(-1.5).ok, "battin_f rejects q < -1");
    expect_true(!phys::battin_f(std::numeric_limits<double>::quiet_NaN()).ok, "battin_f rejects nan");
    expect_true(!phys::battin_f(std::numeric_limits<double>::infinity()).ok, "battin_f rejects inf");

    // non-finite positions, duplicate ids, missing central body, coincident body
    const double nan = std::numeric_limits<double>::quiet_NaN();
    expect_true(phys::direct_barycentric_gravity({nan, 0.0, 0.0}, bodies).status ==
                    phys::MultiBodyGravityStatus::NumericalError,
                "barycentric rejects nan spacecraft position");
    expect_true(phys::central_body_relative_gravity_battin({nan, 0.0, 0.0}, "earth", bodies).status ==
                    phys::MultiBodyGravityStatus::NumericalError,
                "battin rejects nan spacecraft position");
    expect_true(phys::direct_barycentric_gravity({1e7, 0.0, 0.0}, {{alpha, {nan, 0.0, 0.0}}}).status ==
                    phys::MultiBodyGravityStatus::NumericalError,
                "barycentric returns NumericalError for nan body position");
    expect_true(phys::central_body_relative_gravity_battin(
                    {1e7, 0.0, 0.0}, "earth",
                    {{earth, {0.0, 0.0, 0.0}}, {moon, {nan, 0.0, 0.0}}}).status ==
                    phys::MultiBodyGravityStatus::NumericalError,
                "battin returns NumericalError for nan body position");
    expect_true(phys::multi_body_potential({1e7, 0.0, 0.0}, {{alpha, {nan, 0.0, 0.0}}}).status ==
                    phys::MultiBodyGravityStatus::NumericalError,
                "potential returns NumericalError for nan body position");
    expect_true(phys::direct_barycentric_gravity({1e7, 0.0, 0.0},
                                                 {{alpha, {0.0, 0.0, 0.0}}, {alpha, {1e7, 0.0, 0.0}}}).status ==
                    phys::MultiBodyGravityStatus::InvalidInput,
                "reject duplicate body id");
    expect_true(phys::central_body_relative_gravity_battin({1e7, 0.0, 0.0}, "mars", bodies).status ==
                    phys::MultiBodyGravityStatus::InvalidInput,
                "reject missing central body id");
    expect_true(phys::central_body_relative_gravity_battin(
                    {1e7, 0.0, 0.0}, "alpha",
                    {{alpha, {0.0, 0.0, 0.0}}, {beta, {0.0, 0.0, 0.0}}}).status ==
                    phys::MultiBodyGravityStatus::InvalidInput,
                "reject coincident perturbing body");

    // non-finite or invalid body hidden behind collision fails before reporting impact
    const auto nan_hidden = phys::direct_barycentric_gravity(
        {0.0, 0.0, 0.0}, {{alpha, {100.0, 0.0, 0.0}}, {beta, {nan, 0.0, 0.0}}});
    expect_true(nan_hidden.status == phys::MultiBodyGravityStatus::NumericalError,
                "nan body checked before reporting impact");
    const auto dup_hidden = phys::direct_barycentric_gravity(
        {0.0, 0.0, 0.0}, {{alpha, {100.0, 0.0, 0.0}}, {alpha, {200.0, 0.0, 0.0}}});
    expect_true(dup_hidden.status == phys::MultiBodyGravityStatus::InvalidInput,
                "duplicate id checked before reporting impact");
}

} // namespace

int main() {
    test_vector_3a_static_two_center();
    test_vector_3b_earth_moon_l1_de440();
    test_vector_3c_and_multi_ratio_battin_vs_cowell();
    test_vector_3e_impact_and_domain_guards();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_multibody_gravity\n";
    return EXIT_SUCCESS;
}
