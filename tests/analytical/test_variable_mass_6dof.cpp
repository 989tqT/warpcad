#include "cad/assembly/spacecraft_assembly.hpp"
#include "core/units/si_units.hpp"
#include "physics/integrators/rigid_body_rk45.hpp"
#include "simulation/rigid_body_runner.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

namespace {

using warpcad::cad::ComponentNode;
using warpcad::cad::SpacecraftAssembly;
using warpcad::cad::TankDistributionModel;
using warpcad::cad::TankSpec;
using warpcad::cad::ThrusterMount;
using warpcad::math::Mat3;
using warpcad::math::Quat;
using warpcad::math::Vec3;
using warpcad::physics::ConservationTag;
using warpcad::physics::RotationalMode;
using warpcad::physics::exhaust_velocity_m_s;
using warpcad::physics::mass_flow_rate_kg_s;
using warpcad::simulation::RigidBodyRunner;
using warpcad::simulation::RigidBodyScenarioConfig;
using warpcad::simulation::SimStatus;
namespace phys = warpcad::physics;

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

SpacecraftAssembly make_dual_tank_assembly(double isp_a = 300.0, double isp_b = 300.0,
                                           double thrust_a = 1000.0, double thrust_b = 1000.0,
                                           double tank_full = 100.0) {
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {200.0, {}, Mat3::diagonal(100.0, 100.0, 80.0)};

    ComponentNode ta;
    ta.id = "tank_a";
    ta.parent_id = "hull";
    ta.parent_from_local = {{2.0, 0.0, 0.0}, Quat::identity()};
    ta.dry_mass = phys::point_mass(20.0, {});
    ta.tank = TankSpec{"A", TankDistributionModel::FixedCentroidLumped, tank_full, 0.5, 1.0};

    ComponentNode tb;
    tb.id = "tank_b";
    tb.parent_id = "hull";
    tb.parent_from_local = {{-2.0, 0.0, 0.0}, Quat::identity()};
    tb.dry_mass = phys::point_mass(20.0, {});
    tb.tank = TankSpec{"B", TankDistributionModel::FixedCentroidLumped, tank_full, 0.5, 1.0};

    ThrusterMount ea{"eng_a", "tank_a", {0.0, 0.0, -0.5}, {0.0, 0.0, 1.0}, thrust_a, isp_a, 0};
    ThrusterMount eb{"eng_b", "tank_b", {0.0, 0.0, -0.5}, {0.0, 0.0, 1.0}, thrust_b, isp_b, 1};
    return SpacecraftAssembly({hull, ta, tb}, {ea, eb});
}

void test_vector_e_asymmetric_drain_and_independent_flameout() {
    auto asm_sc = make_dual_tank_assembly(300.0, 300.0, 1000.0, 1000.0, 100.0);
    const double mdot_a = mass_flow_rate_kg_s(1000.0, 300.0);
    const double t_dep_a = 100.0 / mdot_a;

    RigidBodyScenarioConfig cfg;
    cfg.rotational_mode = RotationalMode::QuasiStaticInertia;
    cfg.initial_tank_masses_kg = {100.0, 100.0};
    // only fire engine a past tank a depletion
    cfg.thruster_burns.push_back({0, 0.0, t_dep_a + 20.0, 1.0});
    cfg.rk45.rtol = 1e-10;

    RigidBodyRunner runner(asm_sc, cfg);
    // half-drained tank a shifts com toward -x
    expect_true(runner.run_until(0.5 * t_dep_a) == SimStatus::Completed, "vector e half burn ok");
    const auto s_half = runner.snapshot();
    expect_true(s_half.quasi_static_inertia_approx, "quasi_static_inertia flagged");
    expect_true(!s_half.constant_mass_thrust_approx, "not constant_mass_thrust_approx");
    expect_true(s_half.telemetry.conservation.spin_angular_momentum_inertial == ConservationTag::DiagnosticOnly,
                "qs spin L strictly diagnostic_only");
    expect_true(s_half.telemetry.conservation.rotational_kinetic_energy == ConservationTag::DiagnosticOnly,
                "qs T_rot strictly diagnostic_only");
    expect_true(s_half.com_in_s_m.x < 0.0, "com shifts toward heavier tank b (-x)");
    expect_near(s_half.telemetry.state.tank_masses_kg[0], 50.0, 1e-7, "tank a half drained");
    expect_near(s_half.telemetry.state.tank_masses_kg[1], 100.0, 0.0, "tank b untouched");

    // full depletion of tank a + coast -> tank a exact 0, tank b still 100
    expect_true(runner.run_until(t_dep_a + 20.0) == SimStatus::Completed, "vector e full flameout ok");
    const auto s_end = runner.snapshot();
    expect_true(s_end.tank_depleted[0] && !s_end.tank_depleted[1], "independent tank a flameout");
    expect_near(s_end.telemetry.state.tank_masses_kg[0], 0.0, 0.0, "tank a exact zero");
    expect_near(s_end.telemetry.state.tank_masses_kg[1], 100.0, 0.0, "tank b still full");
    expect_near(s_end.net_force_b_n.norm(), 0.0, 0.0, "engine a zero thrust post-flameout");

    // now fire engine b using tank b; engine a remains dead
    RigidBodyScenarioConfig cfg2;
    cfg2.rotational_mode = RotationalMode::QuasiStaticInertia;
    cfg2.initial_tank_masses_kg = {10.0, 100.0};
    cfg2.thruster_burns.push_back({0, 0.0, 50.0, 1.0});
    cfg2.thruster_burns.push_back({1, 0.0, 50.0, 1.0});
    RigidBodyRunner r2(asm_sc, cfg2);
    expect_true(r2.run_until(40.0) == SimStatus::Completed, "both fire, only a depletes");
    const auto r2s = r2.snapshot();
    expect_true(r2s.tank_depleted[0] && !r2s.tank_depleted[1], "tank a depleted while b still firing");
    expect_near(r2s.net_force_b_n.z, 1000.0, 1e-12, "engine b continues thrusting after a flameout");
}

void test_unequal_isp_and_simultaneous_depletion() {
    // unequal isp: engine a (200 s) drains 2x faster than engine b (400 s) at equal thrust
    auto asm_u = make_dual_tank_assembly(200.0, 400.0, 1000.0, 1000.0, 100.0);
    RigidBodyScenarioConfig cfg_u;
    cfg_u.rotational_mode = RotationalMode::QuasiStaticInertia;
    cfg_u.initial_tank_masses_kg = {100.0, 100.0};
    cfg_u.thruster_burns.push_back({0, 0.0, 10.0, 1.0});
    cfg_u.thruster_burns.push_back({1, 0.0, 10.0, 1.0});
    RigidBodyRunner ru(asm_u, cfg_u);
    expect_true(ru.run_until(10.0) == SimStatus::Completed, "unequal isp burn ok");
    const auto su = ru.snapshot();
    const double dm_a = 100.0 - su.telemetry.state.tank_masses_kg[0];
    const double dm_b = 100.0 - su.telemetry.state.tank_masses_kg[1];
    expect_near(dm_a / dm_b, 2.0, 1e-10, "unequal isp 2:1 depletion ratio");

    // simultaneous depletion of two identical tanks
    auto asm_s = make_dual_tank_assembly(300.0, 300.0, 1000.0, 1000.0, 50.0);
    const double t_dep = 50.0 / mass_flow_rate_kg_s(1000.0, 300.0);
    RigidBodyScenarioConfig cfg_s;
    cfg_s.rotational_mode = RotationalMode::QuasiStaticInertia;
    cfg_s.initial_tank_masses_kg = {50.0, 50.0};
    cfg_s.thruster_burns.push_back({0, 0.0, t_dep + 5.0, 1.0});
    cfg_s.thruster_burns.push_back({1, 0.0, t_dep + 5.0, 1.0});
    RigidBodyRunner rs(asm_s, cfg_s);
    const auto sim_st = rs.run_until(t_dep + 5.0);
    const auto ss = rs.snapshot();
    if (sim_st != SimStatus::Completed) {
        std::cerr << "sim depletion status=" << static_cast<int>(sim_st)
                  << " err=" << ss.error << " t=" << ss.telemetry.time_s
                  << " acc=" << ss.accepted_steps << " rej=" << ss.rejected_steps << "\n";
    }
    expect_true(sim_st == SimStatus::Completed, "simultaneous depletion ok");
    expect_true(ss.tank_depleted[0] && ss.tank_depleted[1], "both tanks simultaneously depleted");
    expect_near(ss.telemetry.state.tank_masses_kg[0], 0.0, 0.0, "sim tank a = 0");
    expect_near(ss.telemetry.state.tank_masses_kg[1], 0.0, 0.0, "sim tank b = 0");
    expect_near(ss.telemetry.state.v_cm_i.z,
                exhaust_velocity_m_s(300.0) * std::log(340.0 / 240.0),
                1e-6, "symmetric dual-burn matches tsiolkovsky dv");
}

void test_shared_tank_and_analytical_com_derivative() {
    // shared single axial_settled tank fed to two engines
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {100.0, {}, Mat3::diagonal(50.0, 50.0, 40.0)};

    ComponentNode tank_node;
    tank_node.id = "tank_node";
    tank_node.parent_id = "hull";
    tank_node.dry_mass = phys::point_mass(0.0, {});
    tank_node.tank = TankSpec{"main", TankDistributionModel::AxialSettled, 200.0, 1.0, 4.0};

    // two engines share tank 0
    ThrusterMount e1{"e1", "hull", {0.5, 0.0, -2.0}, {0.0, 0.0, 1.0}, 1000.0, 300.0, 0};
    ThrusterMount e2{"e2", "hull", {-0.5, 0.0, -2.0}, {0.0, 0.0, 1.0}, 2000.0, 300.0, 0};
    SpacecraftAssembly asm_sc({hull, tank_node}, {e1, e2});

    // verify exact analytical com velocity at f = 0.5 with m_dot = -10 kg/s
    // derived & cross-checked: z_dot_cm = -0.025 m/s
    const auto ms = asm_sc.evaluate({100.0});
    const Vec3 com_dot = asm_sc.evaluate_com_velocity_in_s({100.0}, {-10.0}, ms);
    expect_vec_near(com_dot, {0.0, 0.0, -0.025}, 1e-12, "exact analytical axial_settled com_dot");

    // shared tank depletion rate equals sum of both engines
    RigidBodyScenarioConfig cfg;
    cfg.rotational_mode = RotationalMode::QuasiStaticInertia;
    cfg.initial_tank_masses_kg = {100.0};
    cfg.thruster_burns.push_back({0, 0.0, 5.0, 1.0});
    cfg.thruster_burns.push_back({1, 0.0, 5.0, 1.0});
    RigidBodyRunner runner(asm_sc, cfg);
    expect_true(runner.run_until(5.0) == SimStatus::Completed, "shared tank burn ok");
    const auto snap = runner.snapshot();
    const double mdot_expected = mass_flow_rate_kg_s(3000.0, 300.0);
    expect_near(snap.telemetry.state.tank_masses_kg[0], 100.0 - 5.0 * mdot_expected,
                1e-9, "shared tank sums both engine flows");

    // verify structural datum velocity includes analytical com_dot at t = 1.0 (while burning)
    RigidBodyRunner r_mid(asm_sc, cfg);
    expect_true(r_mid.run_until(1.0) == SimStatus::Completed, "mid-burn ok");
    const auto s_mid = r_mid.snapshot();
    expect_true(std::abs(s_mid.com_dot_in_s_m_s.z) > 0.0, "non-zero moving com_dot during axial burn");
    const Vec3 expected_vs = s_mid.telemetry.state.v_cm_i -
        s_mid.telemetry.state.q_bi.rotate(
            s_mid.telemetry.state.omega_b.cross(s_mid.com_in_s_m) + s_mid.com_dot_in_s_m_s);
    expect_vec_near(s_mid.structural_datum.velocity_i_m_s, expected_vs, 1e-12,
                    "datum velocity uses analytical com_dot");
}

void test_negative_trial_tank_rejection_and_validation() {
    // rk45 enforce_non_negative_tanks rejects negative intermediate trial tank masses
    phys::AugmentedState y0;
    y0.tank_masses_kg = {0.1};
    phys::RigidBodyRk45Config cfg;
    cfg.enforce_non_negative_tanks = true;
    cfg.h_initial_s = 1.0;
    cfg.h_min_s = 0.2;
    cfg.max_rejected_per_step = 4;
    auto negative_drain = [](double /*t*/, const phys::AugmentedState& y, phys::AugmentedState& dy) -> bool {
        dy = phys::AugmentedState::zero_like(y);
        dy.tank_masses_kg[0] = -10.0;  // forces negative s2 trial tank mass
        return true;
    };
    const auto res = phys::rigid_body_rk45_integrate(0.0, 2.0, y0, cfg, negative_drain);
    expect_true(res.status != phys::IntegratorStatus::Ok, "rk45 rejects negative intermediate tank mass");

    // active unlinked engine rejected in quasi_static_inertia mode
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {100.0, {}, Mat3::diagonal(50.0, 50.0, 40.0)};
    ThrusterMount unlinked{"u", "hull", {0.0, 0.0, -1.0}, {0.0, 0.0, 1.0}, 100.0, 300.0};
    SpacecraftAssembly asm_unlinked({hull}, {unlinked});
    bool threw_unlinked = false;
    try {
        RigidBodyScenarioConfig bad;
        bad.rotational_mode = RotationalMode::QuasiStaticInertia;
        bad.thruster_burns.push_back({0, 0.0, 1.0, 1.0});
        RigidBodyRunner r(asm_unlinked, bad);
        (void)r;
    } catch (const std::domain_error&) {
        threw_unlinked = true;
    }
    expect_true(threw_unlinked, "reject active unlinked engine in qs mode");

    // mismatched override thruster_max_thrust_vac_n rejected loudly
    auto asm_ok = make_dual_tank_assembly();
    bool threw_mismatch = false;
    try {
        RigidBodyScenarioConfig bad;
        bad.rotational_mode = RotationalMode::QuasiStaticInertia;
        bad.initial_tank_masses_kg = {100.0, 100.0};
        bad.thruster_max_thrust_vac_n = {999.0, 1000.0};  // disagrees with authoritative 1000.0
        RigidBodyRunner r(asm_ok, bad);
        (void)r;
    } catch (const std::domain_error&) {
        threw_mismatch = true;
    }
    expect_true(threw_mismatch, "reject mismatched thruster_max_thrust_vac_n override");
}

} // namespace

int main() {
    test_vector_e_asymmetric_drain_and_independent_flameout();
    test_unequal_isp_and_simultaneous_depletion();
    test_shared_tank_and_analytical_com_derivative();
    test_negative_trial_tank_rejection_and_validation();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_variable_mass_6dof\n";
    return EXIT_SUCCESS;
}
