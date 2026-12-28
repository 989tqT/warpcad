#include "core/time/time_scales.hpp"
#include "core/units/si_units.hpp"
#include "environment/celestial_body.hpp"
#include "environment/ephemeris_provider.hpp"
#include "physics/dynamics/translational_state.hpp"
#include "simulation/closed_nbody_runner.hpp"
#include "simulation/prescribed_multibody_runner.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

namespace {

namespace env = warpcad::environment;
namespace phys = warpcad::physics;
namespace sim = warpcad::simulation;
namespace tm = warpcad::time;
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

void test_static_two_center_energy_and_convergence() {
    const auto m1 = env::custom_body("m1", "Mass 1", 1.0e14, 1.0e3);
    const auto m2 = env::custom_body("m2", "Mass 2", 1.0e14, 1.0e3);
    env::EphemerisProvenance prov{"custom_static", "v1", "", "F_I", tm::TimeScale::Tdb, "m, m/s", false};
    env::StaticEphemerisProvider sp(prov, {
        {"m1", {-2.0e7, 0.0, 0.0}},
        {"m2", {+2.0e7, 0.0, 0.0}},
    });
    const tm::TdbEpoch epoch = tm::utc_to_tdb(tm::make_utc(2026, 1, 1, 0, 0, 0.0));

    auto run_with_rtol = [&](double rtol) {
        sim::PrescribedMultiBodyConfig cfg;
        cfg.epoch_tdb0 = epoch;
        cfg.dry_mass_kg = 500.0;
        cfg.initial_state = {0.0, 1.5e7, 0.0, 2200.0, 0.0, 1200.0, 0.0};
        cfg.bodies = {m1, m2};
        cfg.ephemeris = &sp;
        cfg.bodies_are_static = true;
        cfg.rk45.rtol = rtol;
        cfg.rk45.atol_pos_m = 1e-8;
        cfg.rk45.atol_vel_m_s = 1e-11;
        cfg.rk45.h_initial_s = 10.0;
        cfg.rk45.h_max_s = 300.0;

        sim::PrescribedMultiBodyRunner runner(cfg);
        const auto s0 = runner.snapshot();
        const auto st = runner.run_until(10000.0);
        const auto s1 = runner.snapshot();
        expect_true(st == sim::SimStatus::Completed, "static two-center completed");
        expect_true(s0.conservation.total_mechanical_energy == phys::ConservationTag::ConservedCheck,
                    "static energy tagged ConservedCheck");
        expect_true(s0.conservation.linear_momentum == phys::ConservationTag::DiagnosticOnly,
                    "static linear momentum tagged DiagnosticOnly");
        expect_true(s0.conservation.angular_momentum == phys::ConservationTag::DiagnosticOnly,
                    "static angular momentum tagged DiagnosticOnly");
        const double de_rel = std::abs(s1.total_mechanical_energy_j - s0.total_mechanical_energy_j) /
                              std::abs(s0.total_mechanical_energy_j);
        return de_rel;
    };

    const double de_7 = run_with_rtol(1e-7);
    const double de_9 = run_with_rtol(1e-9);
    const double de_11 = run_with_rtol(1e-11);
    std::cout << "Static 2-center dE_rel: rtol=1e-7->" << de_7 << " 1e-9->" << de_9
              << " 1e-11->" << de_11 << "\n";
    expect_true(de_11 <= 1e-10, "static two-center energy conserved <= 1e-10");
    expect_true(de_9 < de_7 && de_11 < de_9, "static two-center energy drift decreases with rtol");

    // non-origin static central body: battin mode must match direct barycentric f_i trajectory
    sim::PrescribedMultiBodyConfig direct_cfg;
    direct_cfg.epoch_tdb0 = epoch;
    direct_cfg.initial_state = {0.0, 1.5e7, 0.0, 2200.0, 0.0, 1200.0, 0.0};
    direct_cfg.bodies = {m1, m2};
    direct_cfg.ephemeris = &sp;
    direct_cfg.bodies_are_static = true;
    direct_cfg.rk45.rtol = 1e-11;
    direct_cfg.rk45.h_initial_s = 10.0;
    direct_cfg.rk45.h_max_s = 300.0;

    sim::PrescribedMultiBodyConfig battin_cfg = direct_cfg;
    battin_cfg.central_body_id = "m1"; // m1 sits at (-2e7, 0, 0), not origin

    sim::PrescribedMultiBodyRunner d_runner(direct_cfg);
    sim::PrescribedMultiBodyRunner b_runner(battin_cfg);
    expect_true(b_runner.snapshot().conservation.total_mechanical_energy ==
                    phys::ConservationTag::DiagnosticOnly,
                "central-body relative static energy tagged DiagnosticOnly");
    expect_true(d_runner.run_until(5000.0) == sim::SimStatus::Completed &&
                    b_runner.run_until(5000.0) == sim::SimStatus::Completed,
                "non-origin static direct vs battin completed");
    const auto d_s0 = d_runner.snapshot();
    const auto b_s0 = b_runner.snapshot();
    expect_near((b_s0.acceleration_m_s2 - d_s0.acceleration_m_s2).norm(), 0.0, 1e-14,
                "non-origin static battin accel matches direct barycentric");
    expect_near((b_s0.state.position() - d_s0.state.position()).norm(), 0.0, 1e-3,
                "non-origin static battin trajectory matches direct barycentric");
    expect_near((b_s0.state.velocity() - d_s0.state.velocity()).norm(), 0.0, 1e-6,
                "non-origin static battin velocity matches direct barycentric");
}

void test_prescribed_dynamic_earth_moon_and_errors() {
    const auto earth = env::earth_de440();
    const auto moon = env::moon_de440();
    const double d_em = 384400000.0;
    const double mu_tot = earth.mu_m3_s2 + moon.mu_m3_s2;
    const double mu_star = moon.mu_m3_s2 / mu_tot;
    const double r_e_bary = mu_star * d_em;
    const double r_m_bary = (1.0 - mu_star) * d_em;
    const double mu_e_eff = (moon.mu_m3_s2 * moon.mu_m3_s2 * moon.mu_m3_s2) / (mu_tot * mu_tot);
    const double mu_m_eff = (earth.mu_m3_s2 * earth.mu_m3_s2 * earth.mu_m3_s2) / (mu_tot * mu_tot);
    const double omega_em = std::sqrt(mu_tot / (d_em * d_em * d_em));
    const tm::TdbEpoch epoch = tm::utc_to_tdb(tm::make_utc(2026, 1, 1, 0, 0, 0.0));

    // exact barycentric earth-moon circular orbits sharing omega_em
    env::EphemerisProvenance prov{"analytic_kepler_v1", "1.0", "", "F_I", tm::TimeScale::Tdb, "m, m/s", false};
    env::KeplerEphemerisProvider em_kep(prov, {
        {"earth", {mu_e_eff, r_e_bary, 0.0, 0.0, 0.0, 0.0, warpcad::units::kPi, epoch}},
        {"moon",  {mu_m_eff, r_m_bary, 0.0, 0.0, 0.0, 0.0, 0.0, epoch}},
    }, 100.0);

    sim::PrescribedMultiBodyConfig cfg;
    cfg.epoch_tdb0 = epoch;
    cfg.dry_mass_kg = 1000.0;
    cfg.initial_state = {-r_e_bary + 7.0e6, 0.0, 0.0, 0.0, -omega_em * r_e_bary + 7500.0, 0.0, 0.0};
    cfg.bodies = {earth, moon};
    cfg.ephemeris = &em_kep;
    cfg.bodies_are_static = false;
    cfg.rk45.rtol = 1e-11;
    cfg.rk45.h_initial_s = 10.0;
    cfg.rk45.h_max_s = 120.0;

    sim::PrescribedMultiBodyRunner runner(cfg);
    const auto st = runner.run_until(3600.0);
    const auto snap = runner.snapshot();
    expect_true(st == sim::SimStatus::Completed, "prescribed dynamic earth-moon completed");
    expect_true(snap.conservation.total_mechanical_energy == phys::ConservationTag::DiagnosticOnly,
                "prescribed dynamic energy strictly DiagnosticOnly");
    expect_true(snap.conservation.linear_momentum == phys::ConservationTag::DiagnosticOnly,
                "prescribed dynamic P strictly DiagnosticOnly");
    expect_true(snap.conservation.angular_momentum == phys::ConservationTag::DiagnosticOnly,
                "prescribed dynamic L strictly DiagnosticOnly");
    expect_true(snap.ephemeris_provenance.source == "analytic_kepler_v1",
                "prescribed snapshot carries ephemeris provenance");

    // moving central body (earth displaced from origin): battin mode must match direct f_i
    sim::PrescribedMultiBodyConfig moving_battin_cfg = cfg;
    moving_battin_cfg.central_body_id = "earth";
    sim::PrescribedMultiBodyRunner mb_runner(moving_battin_cfg);
    expect_true(mb_runner.run_until(3600.0) == sim::SimStatus::Completed,
                "moving central-body battin completed");
    const auto mb_snap = mb_runner.snapshot();
    expect_near((mb_snap.acceleration_m_s2 - snap.acceleration_m_s2).norm(), 0.0, 1e-12,
                "moving central-body battin accel matches direct barycentric");
    expect_near((mb_snap.state.position() - snap.state.position()).norm(), 0.0, 1e-2,
                "moving central-body battin trajectory matches direct barycentric");
    expect_near((mb_snap.state.velocity() - snap.state.velocity()).norm(), 0.0, 1e-5,
                "moving central-body battin velocity matches direct barycentric");

    // lying bodies_are_static=true with moving ephemeris must fail closed
    sim::PrescribedMultiBodyConfig lie_cfg = cfg;
    lie_cfg.bodies_are_static = true;
    sim::PrescribedMultiBodyRunner lie_runner(lie_cfg);
    expect_true(lie_runner.run_until(60.0) == sim::SimStatus::InvalidConfig,
                "moving ephemeris rejected when bodies_are_static=true");

    // prescribed lunar impact reports moon id
    env::EphemerisProvenance static_prov{"custom_static", "v1", "", "F_I", tm::TimeScale::Tdb, "m, m/s", false};
    env::StaticEphemerisProvider sp(static_prov, {
        {"earth", {0.0, 0.0, 0.0}},
        {"moon", {d_em, 0.0, 0.0}},
    });
    sim::PrescribedMultiBodyConfig hit_cfg;
    hit_cfg.epoch_tdb0 = epoch;
    hit_cfg.initial_state = {d_em + 1.0e6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    hit_cfg.bodies = {earth, moon};
    hit_cfg.ephemeris = &sp;
    hit_cfg.bodies_are_static = true;
    sim::PrescribedMultiBodyRunner hit_runner(hit_cfg);
    expect_true(hit_runner.snapshot().status == sim::SimStatus::ImpactOrSingularity &&
                    hit_runner.snapshot().impact_body_id == "moon" &&
                    !hit_runner.snapshot().derived_telemetry_valid &&
                    hit_runner.snapshot().acceleration_m_s2.norm() == 0.0,
                "prescribed initial impact reports moon id and invalidates derived telemetry");
    expect_near(tm::SplitEpoch::diff_seconds(hit_runner.snapshot().epoch_tdb.raw, epoch.raw),
                0.0, 0.0, "prescribed initial impact snapshot keeps configured epoch_tdb0");
    expect_true(hit_runner.run_until(10.0) == sim::SimStatus::ImpactOrSingularity,
                "prescribed impact stays aborted");

    // null ephemeris rejected
    sim::PrescribedMultiBodyConfig bad_cfg = hit_cfg;
    bad_cfg.ephemeris = nullptr;
    sim::PrescribedMultiBodyRunner bad_runner(bad_cfg);
    expect_true(bad_runner.snapshot().status == sim::SimStatus::InvalidConfig,
                "null ephemeris fails InvalidConfig");

    // mid-trajectory max-steps failure must expose consistent state + derived telemetry
    sim::PrescribedMultiBodyConfig cap_cfg = hit_cfg;
    cap_cfg.initial_state = {7.0e6, 0.0, 0.0, 0.0, 7500.0, 0.0, 0.0};
    cap_cfg.rk45.max_total_steps = 2;
    cap_cfg.rk45.h_initial_s = 10.0;
    sim::PrescribedMultiBodyRunner cap_runner(cap_cfg);
    expect_true(cap_runner.run_until(3600.0) == sim::SimStatus::MaxStepsExceeded,
                "prescribed max_total_steps aborts cleanly");
    const auto cap_snap = cap_runner.snapshot();
    expect_true(cap_snap.accepted_steps == 2 && cap_snap.time_s > 0.0 &&
                    cap_snap.state.position().x != 7.0e6 &&
                    cap_snap.derived_telemetry_valid,
                "prescribed failure snapshot exposes last accepted state, time, and valid telemetry");
    expect_near(tm::SplitEpoch::diff_seconds(cap_snap.epoch_tdb.raw, epoch.raw),
                cap_snap.time_s, 1e-12,
                "prescribed failure snapshot epoch_tdb matches time_s");
    // independently recompute accel, P, L, specific/total energy at cap_snap state
    const Vec3 p_r = cap_snap.state.position();
    const Vec3 p_v = cap_snap.state.velocity();
    const double p_m = cap_snap.state.total_mass(cap_cfg.dry_mass_kg);
    const std::vector<phys::ActiveBodyState> static_bodies{
        {earth, {0.0, 0.0, 0.0}},
        {moon, {d_em, 0.0, 0.0}},
    };
    const auto exp_g = phys::direct_barycentric_gravity(p_r, static_bodies);
    const auto exp_pot = phys::multi_body_potential(p_r, static_bodies);
    const double exp_eps = 0.5 * p_v.norm_sq() + exp_pot.potential_j_kg;
    expect_near((cap_snap.acceleration_m_s2 - exp_g.acceleration_m_s2).norm(), 0.0, 1e-14,
                "prescribed failure accel matches recomputed value");
    expect_near((cap_snap.linear_momentum_kg_m_s - p_v * p_m).norm(), 0.0, 1e-9,
                "prescribed failure linear momentum matches recomputed value");
    expect_near((cap_snap.angular_momentum_kg_m2_s - p_r.cross(p_v * p_m)).norm(), 0.0, 1e-3,
                "prescribed failure angular momentum matches recomputed value");
    expect_near(cap_snap.specific_mechanical_energy_j_kg, exp_eps, 1e-9,
                "prescribed failure specific energy matches recomputed value");
    expect_near(cap_snap.total_mechanical_energy_j, exp_eps * p_m, 1e-6,
                "prescribed failure total energy matches recomputed value");
}

void test_vector_3f_closed_mutual_earth_moon() {
    const auto earth = env::earth_de440();
    const auto moon = env::moon_de440();
    const double d_em = 384400000.0;
    const double mu_tot = earth.mu_m3_s2 + moon.mu_m3_s2;
    const double mu_star = moon.mu_m3_s2 / mu_tot;
    const double omega = std::sqrt(mu_tot / (d_em * d_em * d_em));
    const double t_period = 2.0 * warpcad::units::kPi / omega;

    const Vec3 r_e0{-mu_star * d_em, 0.0, 0.0};
    const Vec3 v_e0{0.0, -omega * mu_star * d_em, 0.0};
    const Vec3 r_m0{(1.0 - mu_star) * d_em, 0.0, 0.0};
    const Vec3 v_m0{0.0, omega * (1.0 - mu_star) * d_em, 0.0};

    sim::ClosedNBodyConfig cfg;
    cfg.bodies = {
        {earth, r_e0, v_e0},
        {moon, r_m0, v_m0},
    };
    cfg.rk45.rtol = 1e-11;
    cfg.rk45.atol_pos_m = 1e-6;
    cfg.rk45.atol_vel_m_s = 1e-9;
    cfg.rk45.h_initial_s = 60.0;
    cfg.rk45.h_max_s = 3600.0;

    sim::ClosedNBodyRunner runner(cfg);
    const auto s0 = runner.snapshot();
    expect_true(s0.conservation.linear_momentum == phys::ConservationTag::ConservedCheck &&
                    s0.conservation.angular_momentum == phys::ConservationTag::ConservedCheck &&
                    s0.conservation.total_mechanical_energy == phys::ConservationTag::ConservedCheck &&
                    s0.conservation.orbital_specific_energy == phys::ConservationTag::DiagnosticOnly,
                "3f closed conservation tags");

    const auto st = runner.run_rk45(t_period);
    const auto s1 = runner.snapshot();
    expect_true(st == sim::SimStatus::Completed, "3f closed rk45 full orbit completed");

    const double p_scale = s0.bodies[0].mass_kg * s0.bodies[0].velocity_i_m_s.norm() +
                           s0.bodies[1].mass_kg * s0.bodies[1].velocity_i_m_s.norm();
    const double dp_rel = (s1.total_linear_momentum_kg_m_s - s0.total_linear_momentum_kg_m_s).norm() / p_scale;
    const double dl_rel = (s1.total_angular_momentum_kg_m2_s - s0.total_angular_momentum_kg_m2_s).norm() /
                          s0.total_angular_momentum_kg_m2_s.norm();
    const double de_rel = std::abs(s1.total_mechanical_energy_j - s0.total_mechanical_energy_j) /
                          std::abs(s0.total_mechanical_energy_j);
    const double pos_closure_err = (s1.bodies[1].position_i_m - r_m0).norm();
    std::cout << "Vector 3F (1T): dP_rel=" << dp_rel << " dL_rel=" << dl_rel
              << " dE_rel=" << de_rel << " moon_closure_err=" << pos_closure_err << " m\n";
    expect_true(dp_rel <= 1e-12, "3f linear momentum conserved");
    expect_true(dl_rel <= 1e-9, "3f angular momentum conserved");
    expect_true(de_rel <= 1e-9, "3f mechanical energy conserved");
    expect_true(pos_closure_err <= 10.0, "3f moon returns within 10 m after 1 period");

    // deterministic body ordering regardless of input vector order
    sim::ClosedNBodyConfig rev_cfg = cfg;
    rev_cfg.bodies = {cfg.bodies[1], cfg.bodies[0]};
    sim::ClosedNBodyRunner rev_runner(rev_cfg);
    expect_true(rev_runner.run_rk45(t_period) == sim::SimStatus::Completed, "3f reversed order completed");
    const auto sr = rev_runner.snapshot();
    expect_near((sr.bodies[0].position_i_m - s1.bodies[0].position_i_m).norm(), 0.0, 0.0,
                "deterministic earth position independent of input order");
    expect_near((sr.bodies[1].position_i_m - s1.bodies[1].position_i_m).norm(), 0.0, 0.0,
                "deterministic moon position independent of input order");

    // 4th-order rk4 timestep-refinement convergence over half period
    const double t_half = 0.5 * t_period;
    const Vec3 r_m_exact = -r_m0;
    auto err_for_dt = [&](double dt) {
        sim::ClosedNBodyRunner rk(cfg);
        expect_true(rk.run_rk4(t_half, dt) == sim::SimStatus::Completed, "3f rk4 completed");
        return (rk.snapshot().bodies[1].position_i_m - r_m_exact).norm();
    };
    const double e1 = err_for_dt(14400.0);
    const double e2 = err_for_dt(7200.0);
    const double e3 = err_for_dt(3600.0);
    const double ratio12 = e1 / e2;
    const double ratio23 = e2 / e3;
    std::cout << "Closed RK4 convergence: dt=14400/7200/3600 ratio=" << ratio12 << ", " << ratio23 << "\n";
    expect_true(ratio12 > 14.0 && ratio12 < 18.0 && ratio23 > 14.0 && ratio23 < 18.0,
                "closed rk4 exhibits ~16x 4th-order convergence");
}

void test_closed_three_body_and_guards() {
    const auto earth = env::earth_de440();
    const auto moon = env::moon_de440();
    const double d_em = 384400000.0;
    const double mu_tot = earth.mu_m3_s2 + moon.mu_m3_s2;
    const double mu_star = moon.mu_m3_s2 / mu_tot;
    const double omega = std::sqrt(mu_tot / (d_em * d_em * d_em));

    // earth + moon + massive 1000 kg spacecraft -> exact newton 3rd law conservation
    sim::ClosedNBodyConfig cfg;
    cfg.bodies = {
        {earth, {-mu_star * d_em, 0.0, 0.0}, {0.0, -omega * mu_star * d_em, 0.0}},
        {moon, {(1.0 - mu_star) * d_em, 0.0, 0.0}, {0.0, omega * (1.0 - mu_star) * d_em, 0.0}},
    };
    cfg.spacecraft = {true, 1000.0, 1.0, {1.0e8, 5.0e7, 0.0}, {-300.0, 1800.0, 150.0}};
    cfg.rk45.rtol = 1e-11;
    cfg.rk45.h_initial_s = 30.0;
    cfg.rk45.h_max_s = 1200.0;

    sim::ClosedNBodyRunner runner(cfg);
    const auto s0 = runner.snapshot();
    expect_true(runner.run_rk45(86400.0 * 3.0) == sim::SimStatus::Completed, "closed 3-body completed");
    const auto s1 = runner.snapshot();
    const double p_scale = s0.bodies[0].mass_kg * s0.bodies[0].velocity_i_m_s.norm() +
                           s0.bodies[1].mass_kg * s0.bodies[1].velocity_i_m_s.norm() +
                           s0.spacecraft_mass_kg * s0.spacecraft_velocity_i_m_s.norm();
    const double dp_rel = (s1.total_linear_momentum_kg_m_s - s0.total_linear_momentum_kg_m_s).norm() / p_scale;
    const double dl_rel = (s1.total_angular_momentum_kg_m2_s - s0.total_angular_momentum_kg_m2_s).norm() /
                          s0.total_angular_momentum_kg_m2_s.norm();
    const double de_rel = std::abs(s1.total_mechanical_energy_j - s0.total_mechanical_energy_j) /
                          std::abs(s0.total_mechanical_energy_j);
    expect_true(dp_rel <= 1e-12 && dl_rel <= 1e-9 && de_rel <= 1e-9,
                "closed 3-body P, L, E simultaneously conserved");

    // collision guards: body-body canonical pair id and spacecraft-moon id
    sim::ClosedNBodyConfig bb_hit;
    bb_hit.bodies = {
        {moon, {5.0e6, 0.0, 0.0}, {0.0, 0.0, 0.0}},
        {earth, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}},
    };
    sim::ClosedNBodyRunner bb_runner(bb_hit);
    expect_true(bb_runner.snapshot().status == sim::SimStatus::ImpactOrSingularity &&
                    bb_runner.snapshot().impact_body_id == "earth:moon" &&
                    !bb_runner.snapshot().derived_telemetry_valid &&
                    bb_runner.snapshot().total_mechanical_energy_j == 0.0,
                "body-body collision uses canonical sorted pair id and invalidates derived telemetry");

    sim::ClosedNBodyConfig sc_hit = cfg;
    sc_hit.spacecraft.position_i_m = {(1.0 - mu_star) * d_em + 1.0e6, 0.0, 0.0};
    sim::ClosedNBodyRunner sc_runner(sc_hit);
    expect_true(sc_runner.snapshot().status == sim::SimStatus::ImpactOrSingularity &&
                    sc_runner.snapshot().impact_body_id == "moon",
                "spacecraft-moon collision reports moon id");

    // invalid config and numerical error guards
    sim::ClosedNBodyConfig dup_cfg = cfg;
    dup_cfg.bodies = {{earth, {0.0, 0.0, 0.0}, {}}, {earth, {1e8, 0.0, 0.0}, {}}};
    expect_true(sim::ClosedNBodyRunner(dup_cfg).snapshot().status == sim::SimStatus::InvalidConfig,
                "duplicate body id rejected as InvalidConfig");

    sim::ClosedNBodyConfig bad_g = cfg;
    bad_g.g_m3_kg_s2 = 0.0;
    expect_true(sim::ClosedNBodyRunner(bad_g).snapshot().status == sim::SimStatus::InvalidConfig,
                "non-positive G rejected as InvalidConfig");

    sim::ClosedNBodyConfig nan_cfg = cfg;
    nan_cfg.bodies[0].position_i_m.x = std::numeric_limits<double>::quiet_NaN();
    expect_true(sim::ClosedNBodyRunner(nan_cfg).snapshot().status == sim::SimStatus::NumericalError,
                "non-finite body state rejected as NumericalError");

    // closed mid-trajectory failure exposes consistent state + derived telemetry
    sim::ClosedNBodyConfig cap_closed = cfg;
    cap_closed.rk45.max_total_steps = 2;
    cap_closed.rk45.h_initial_s = 60.0;
    sim::ClosedNBodyRunner cap_closed_runner(cap_closed);
    const Vec3 r_m0 = cap_closed_runner.snapshot().bodies[1].position_i_m;
    expect_true(cap_closed_runner.run_rk4(86400.0, 60.0) == sim::SimStatus::MaxStepsExceeded,
                "closed rk4 max_total_steps aborts cleanly");
    const auto cc_snap = cap_closed_runner.snapshot();
    expect_true(cc_snap.accepted_steps == 2 && cc_snap.time_s > 0.0 &&
                    (cc_snap.bodies[1].position_i_m - r_m0).norm() > 0.0 &&
                    cc_snap.derived_telemetry_valid,
                "closed failure snapshot exposes last accepted state, time, and valid telemetry");
    // independently recompute accelerations, P, L, E from cc_snap positions/velocities
    const double g_c = cap_closed.g_m3_kg_s2;
    const auto& cb0 = cc_snap.bodies[0]; // earth
    const auto& cb1 = cc_snap.bodies[1]; // moon
    const double m_sc = cc_snap.spacecraft_mass_kg;
    const Vec3 r_sc = cc_snap.spacecraft_position_i_m;
    const Vec3 v_sc = cc_snap.spacecraft_velocity_i_m_s;
    const Vec3 exp_p = cb0.velocity_i_m_s * cb0.mass_kg + cb1.velocity_i_m_s * cb1.mass_kg +
                       v_sc * m_sc;
    const Vec3 exp_l = cb0.position_i_m.cross(cb0.velocity_i_m_s * cb0.mass_kg) +
                       cb1.position_i_m.cross(cb1.velocity_i_m_s * cb1.mass_kg) +
                       r_sc.cross(v_sc * m_sc);
    const double d01 = (cb1.position_i_m - cb0.position_i_m).norm();
    const double d0s = (r_sc - cb0.position_i_m).norm();
    const double d1s = (r_sc - cb1.position_i_m).norm();
    const double exp_e = 0.5 * cb0.mass_kg * cb0.velocity_i_m_s.norm_sq() +
                         0.5 * cb1.mass_kg * cb1.velocity_i_m_s.norm_sq() +
                         0.5 * m_sc * v_sc.norm_sq() -
                         (cb0.mass_kg * cb1.spec.mu_m3_s2) / d01 -
                         (m_sc * cb0.spec.mu_m3_s2) / d0s -
                         (m_sc * cb1.spec.mu_m3_s2) / d1s;
    const Vec3 exp_a0 = (cb1.position_i_m - cb0.position_i_m) * (cb1.spec.mu_m3_s2 / (d01 * d01 * d01)) +
                        (r_sc - cb0.position_i_m) * ((g_c * m_sc) / (d0s * d0s * d0s));
    const Vec3 exp_a1 = (cb0.position_i_m - cb1.position_i_m) * (cb0.spec.mu_m3_s2 / (d01 * d01 * d01)) +
                        (r_sc - cb1.position_i_m) * ((g_c * m_sc) / (d1s * d1s * d1s));
    const Vec3 exp_asc = (cb0.position_i_m - r_sc) * (cb0.spec.mu_m3_s2 / (d0s * d0s * d0s)) +
                         (cb1.position_i_m - r_sc) * (cb1.spec.mu_m3_s2 / (d1s * d1s * d1s));
    expect_near((cb0.acceleration_i_m_s2 - exp_a0).norm(), 0.0, 1e-18,
                "closed failure earth accel matches recomputed value");
    expect_near((cb1.acceleration_i_m_s2 - exp_a1).norm(), 0.0, 1e-16,
                "closed failure moon accel matches recomputed value");
    expect_near((cc_snap.spacecraft_acceleration_i_m_s2 - exp_asc).norm(), 0.0, 1e-14,
                "closed failure spacecraft accel matches recomputed value");
    const double p_scale_cc = cb0.mass_kg * cb0.velocity_i_m_s.norm() +
                              cb1.mass_kg * cb1.velocity_i_m_s.norm() + m_sc * v_sc.norm();
    expect_true((cc_snap.total_linear_momentum_kg_m_s - exp_p).norm() / p_scale_cc <= 1e-15,
                "closed failure P matches recomputed value");
    expect_true((cc_snap.total_angular_momentum_kg_m2_s - exp_l).norm() / exp_l.norm() <= 1e-15,
                "closed failure L matches recomputed value");
    expect_true(std::abs(cc_snap.total_mechanical_energy_j - exp_e) / std::abs(exp_e) <= 1e-15,
                "closed failure E matches recomputed value");
}

} // namespace

int main() {
    test_static_two_center_energy_and_convergence();
    test_prescribed_dynamic_earth_moon_and_errors();
    test_vector_3f_closed_mutual_earth_moon();
    test_closed_three_body_and_guards();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_multibody_runners\n";
    return EXIT_SUCCESS;
}
