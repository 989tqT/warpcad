#include "core/math/quat.hpp"
#include "core/units/si_units.hpp"
#include "physics/thermal/thermal_network.hpp"
#include "simulation/thermal_runner.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

namespace {

namespace phys = warpcad::physics;
namespace sim = warpcad::simulation;
using warpcad::math::Quat;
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
        std::cerr << "FAIL [" << label << "]: non-finite\n";
        ++g_failures;
        return;
    }
    if (expected == 0.0) {
        expect_near(actual, 0.0, rel_tol, label);
        return;
    }
    const double rel = std::abs(actual / expected - 1.0);
    if (!std::isfinite(rel) || rel > rel_tol) {
        std::cerr << "FAIL [" << label << "]: got " << actual << ", expected " << expected
                  << " (rel_err=" << rel << ", rel_tol=" << rel_tol << ")\n";
        ++g_failures;
    }
}

void test_vector_5a1_equilibrium_and_cooling() {
    // 1. radiative equilibrium with t_sink = 0 k
    sim::ThermalNetworkConfig cfg;
    cfg.nodes = {{"plate", 1000.0, 292.778476083168816, 150.0, 0.85, 1.0, 0.0}};
    cfg.surfaces = {{"plate", 0.5, {1.0, 0.0, 0.0}, 0.30}};
    cfg.environment_samples = {{0.0, 3600.0, {1.0, 0.0, 0.0}, warpcad::units::kAstronomicalUnitM,
                                1.0, Quat::identity()}};
    sim::ThermalRunner r_eq0(cfg);
    expect_true(r_eq0.status() == sim::SimStatus::Ready, "5a-1 eq0 ready");
    expect_near(r_eq0.snapshot().total_q_in_w, 354.15, 1e-12, "5a-1 eq0 q_in");
    expect_near(r_eq0.snapshot().total_q_space_w, 354.15, 1e-10, "5a-1 eq0 q_space");
    expect_true(r_eq0.snapshot().total_thermal_energy_tag == phys::ConservationTag::DiagnosticOnly,
                "5a-1 open network diagnostic_only");
    expect_true(r_eq0.run_until(3600.0) == sim::SimStatus::Completed, "5a-1 eq0 run ok");
    expect_rel_near(r_eq0.snapshot().temperatures_k[0], 292.778476083168816, 1e-12, "5a-1 eq0 stable");
    expect_near(r_eq0.snapshot().energy_balance_residual_j, 0.0, 1e-6, "5a-1 eq0 residual");

    // 2. radiative equilibrium with t_sink = 3 k
    sim::ThermalNetworkConfig cfg3 = cfg;
    cfg3.nodes[0].initial_temperature_k = 292.778476890046284;
    cfg3.nodes[0].space_sink_temperature_k = 3.0;
    sim::ThermalRunner r_eq3(cfg3);
    expect_true(r_eq3.run_until(1800.0) == sim::SimStatus::Completed, "5a-1 eq3 run ok");
    expect_rel_near(r_eq3.snapshot().temperatures_k[0], 292.778476890046284, 1e-12, "5a-1 eq3 stable");

    // 3. pure radiative cooling transient with deliberately oversized initial trial step
    // must reject negative-temperature trial stage and shrink h instead of aborting
    sim::ThermalNetworkConfig cool;
    cool.nodes = {{"plate", 1000.0, 300.0, 0.0, 0.85, 1.0, 0.0}};
    cool.rk45.h_initial_s = 1000.0; // oversized initial trial step triggers t <= 0 rejection
    cool.rk45.h_max_s = 1000.0;
    cool.rk45.rtol = 1e-11;
    cool.rk45.atol_temperature_k = 1e-11;
    cool.rk45.atol_energy_j = 1e-8;
    sim::ThermalRunner r_cool(cool);
    expect_true(r_cool.run_until(3600.0) == sim::SimStatus::Completed,
                "5a-1 cooling survives oversized trial step");
    const auto sc = r_cool.snapshot();
    expect_true(sc.rejected_steps > 0, "5a-1 cooling actually rejected trial step");
    expect_rel_near(sc.temperatures_k[0], 121.496829101587706, 1e-10, "5a-1 cooling T(3600)");
    expect_near(sc.energy_balance_residual_j, 0.0, 1e-6, "5a-1 cooling energy residual");
    expect_true(sc.total_thermal_energy_tag == phys::ConservationTag::DiagnosticOnly &&
                    sc.energy_balance_residual_tag == phys::ConservationTag::ConservedCheck,
                "5a-1 cooling conservation tags");
}

void test_vector_5a2_and_5a3_closed_networks() {
    // vector 5a-2: two-node conductive exchange
    sim::ThermalNetworkConfig c2;
    c2.nodes = {
        {"n1", 400.0, 350.0, 0.0, 0.0, 0.0, 0.0},
        {"n2", 600.0, 250.0, 0.0, 0.0, 0.0, 0.0},
    };
    c2.conductive_links = {{"n2", "n1", 2.0}}; // reverse order tests canonicalization
    c2.rk45.rtol = 1e-11;
    c2.rk45.atol_temperature_k = 1e-11;
    c2.rk45.atol_energy_j = 1e-8;
    sim::ThermalRunner r2(c2);
    expect_true(r2.snapshot().total_thermal_energy_tag == phys::ConservationTag::ConservedCheck,
                "5a-2 closed conserved tag");
    expect_true(r2.run_until(120.0) == sim::SimStatus::Completed, "5a-2 run ok");
    const auto s2 = r2.snapshot();
    expect_rel_near(s2.temperatures_k[0], 312.072766470286524, 1e-10, "5a-2 T1(120)");
    expect_rel_near(s2.temperatures_k[1], 275.284822353142317, 1e-10, "5a-2 T2(120)");
    expect_near(s2.total_thermal_energy_j, 290000.0, 1e-8, "5a-2 total energy conserved");
    expect_near(s2.energy_balance_residual_j, 0.0, 1e-8, "5a-2 residual zero");

    // vector 5a-3: two-node pure radiative exchange
    sim::ThermalNetworkConfig c3;
    c3.nodes = {
        {"a", 400.0, 350.0, 0.0, 0.0, 0.0, 0.0},
        {"b", 600.0, 250.0, 0.0, 0.0, 0.0, 0.0},
    };
    c3.radiative_links = {{"a", "b", 1.0e-7}};
    c3.rk45.rtol = 1e-11;
    c3.rk45.atol_temperature_k = 1e-11;
    c3.rk45.atol_energy_j = 1e-8;
    sim::ThermalRunner r3(c3);
    expect_true(r3.snapshot().total_thermal_energy_tag == phys::ConservationTag::ConservedCheck,
                "5a-3 closed conserved tag");
    expect_true(r3.run_until(30.0) == sim::SimStatus::Completed, "5a-3 run ok");
    const auto s3 = r3.snapshot();
    expect_rel_near(s3.temperatures_k[0], 306.291973734366818, 1e-10, "5a-3 T1(30)");
    expect_rel_near(s3.temperatures_k[1], 279.138684177088788, 1e-10, "5a-3 T2(30)");
    expect_near(s3.total_thermal_energy_j, 290000.0, 1e-8, "5a-3 total energy conserved");
    expect_near(s3.energy_balance_residual_j, 0.0, 1e-8, "5a-3 residual zero");
}

void test_solar_direction_determinism_and_refinement() {
    const double au = warpcad::units::kAstronomicalUnitM;

    // 1. spacecraft-to-sun sign check and attitude rotation
    sim::ThermalNetworkConfig cfg_sun;
    cfg_sun.nodes = {
        {"px", 100.0, 300.0, 0.0, 0.0, 0.0, 0.0},
        {"nx", 100.0, 300.0, 0.0, 0.0, 0.0, 0.0},
    };
    cfg_sun.surfaces = {
        {"px", 1.0, {1.0, 0.0, 0.0}, 1.0},
        {"nx", 1.0, {-1.0, 0.0, 0.0}, 1.0},
    };
    cfg_sun.environment_samples = {{0.0, 10.0, {1.0, 0.0, 0.0}, au, 1.0, Quat::identity()}};
    sim::ThermalRunner rs(cfg_sun);
    // canonical sort order: "nx" -> 0, "px" -> 1
    expect_near(rs.snapshot().node_q_sol_w[0], 0.0, 0.0, "sun sign back face zero");
    expect_near(rs.snapshot().node_q_sol_w[1], phys::kSolarIrradiance1AuW_m2, 1e-10,
                "sun sign front face full irradiance");

    // shadow_factor == 0 zeroes absorbed solar heat
    sim::ThermalNetworkConfig cfg_ecl = cfg_sun;
    cfg_ecl.environment_samples[0].shadow_factor = 0.0;
    sim::ThermalRunner re(cfg_ecl);
    expect_near(re.snapshot().total_q_in_w, 0.0, 0.0, "eclipse shadow zeroes solar heat");

    // rotating by -90 deg about z maps body +y to inertial +x
    sim::ThermalNetworkConfig cfg_rot;
    cfg_rot.nodes = {{"py", 100.0, 300.0, 0.0, 0.0, 0.0, 0.0}};
    cfg_rot.surfaces = {{"py", 1.0, {0.0, 1.0, 0.0}, 0.5}};
    cfg_rot.environment_samples = {
        {0.0, 10.0, {1.0, 0.0, 0.0}, au, 1.0,
         Quat::from_axis_angle({0.0, 0.0, 1.0}, -warpcad::units::kPi * 0.5)}};
    sim::ThermalRunner rr(cfg_rot);
    expect_near(rr.snapshot().node_q_sol_w[0], 0.5 * phys::kSolarIrradiance1AuW_m2, 1e-10,
                "rotated body normal faces sun");

    // 2. deterministic accumulation across permuted containers & identical heat-load keys
    sim::ThermalNetworkConfig ca;
    ca.nodes = {{"a", 200.0, 300.0, 0.0, 0.5, 1.0, 3.0},
                {"b", 300.0, 280.0, 5.0, 0.5, 1.0, 3.0}};
    ca.conductive_links = {{"a", "b", 1.5}};
    ca.radiative_links = {{"a", "b", 2e-8}};
    ca.heat_loads = {
        {"a", "dup", 0.0, 100.0, 1e-12},
        {"a", "dup", 0.0, 100.0, 10.0},
        {"a", "dup", 0.0, 100.0, 1.0},
    };
    sim::ThermalNetworkConfig cb = ca;
    cb.nodes = {ca.nodes[1], ca.nodes[0]};
    cb.conductive_links = {{"b", "a", 1.5}};
    cb.radiative_links = {{"b", "a", 2e-8}};
    cb.heat_loads = {ca.heat_loads[2], ca.heat_loads[0], ca.heat_loads[1]};

    sim::ThermalRunner ra(ca);
    sim::ThermalRunner rb(cb);
    expect_true(ra.run_until(100.0) == sim::SimStatus::Completed &&
                    rb.run_until(100.0) == sim::SimStatus::Completed,
                "permuted determinism runs ok");
    expect_near(ra.snapshot().temperatures_k[0], rb.snapshot().temperatures_k[0], 0.0,
                "bit-exact node 0 under permutation");
    expect_near(ra.snapshot().temperatures_k[1], rb.snapshot().temperatures_k[1], 0.0,
                "bit-exact node 1 under permutation");

    // 3. piecewise-constant environment sample-refinement convergence
    auto run_sweep = [&](std::size_t segments) -> double {
        sim::ThermalNetworkConfig c;
        c.nodes = {{"panel", 200.0, 280.0, 0.0, 0.8, 0.5, 3.0}};
        c.surfaces = {{"panel", 1.0, {1.0, 0.0, 0.0}, 0.7}};
        c.rk45.rtol = 1e-11;
        c.rk45.atol_temperature_k = 1e-11;
        c.rk45.atol_energy_j = 1e-8;
        const double t_end = 60.0;
        const double dt = t_end / static_cast<double>(segments);
        for (std::size_t k = 0; k < segments; ++k) {
            const double ts = dt * static_cast<double>(k);
            const double te = dt * static_cast<double>(k + 1);
            const double ang = (warpcad::units::kPi * 0.5) * (ts / t_end);
            c.environment_samples.push_back(
                {ts, te, {1.0, 0.0, 0.0}, au, 1.0, Quat::from_axis_angle({0.0, 0.0, 1.0}, ang)});
        }
        sim::ThermalRunner r(c);
        if (r.run_until(t_end) != sim::SimStatus::Completed) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        return r.snapshot().temperatures_k[0];
    };
    const double t_c = run_sweep(2);
    const double t_m = run_sweep(8);
    const double t_f = run_sweep(32);
    const double t_ref = run_sweep(128);
    const double e_c = std::abs(t_c - t_ref);
    const double e_m = std::abs(t_m - t_ref);
    const double e_f = std::abs(t_f - t_ref);
    std::cout << "5A sample-refinement err: N=2:" << e_c << " N=8:" << e_m << " N=32:" << e_f << "\n";
    expect_true(std::isfinite(e_c) && std::isfinite(e_m) && std::isfinite(e_f) &&
                    e_c > e_m && e_m > e_f,
                "environment sample refinement strictly converges");
}

void test_validation_and_failure_guards() {
    auto base_cfg = []() {
        sim::ThermalNetworkConfig c;
        c.nodes = {
            {"a", 100.0, 300.0, 0.0, 0.5, 1.0, 3.0},
            {"b", 100.0, 300.0, 0.0, 0.5, 1.0, 3.0},
        };
        return c;
    };

    // invalid config checks
    {
        auto c = base_cfg();
        c.nodes[1].id = "a";
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig, "reject dup node id");
    }
    {
        auto c = base_cfg();
        c.nodes[0].initial_temperature_k = 0.0;
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig, "reject T(0)<=0");
    }
    {
        auto c = base_cfg();
        c.nodes[0].heat_capacity_j_k = -1.0;
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig, "reject C<=0");
    }
    {
        auto c = base_cfg();
        c.nodes[0].space_emissivity = 1.1;
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig, "reject eps>1");
    }
    {
        auto c = base_cfg();
        c.conductive_links = {{"a", "a", 1.0}};
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig, "reject cond self-link");
    }
    {
        auto c = base_cfg();
        c.conductive_links = {{"a", "b", 1.0}, {"b", "a", 2.0}};
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig, "reject dup cond link");
    }
    {
        auto c = base_cfg();
        c.radiative_links = {{"a", "missing", 1e-8}};
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig, "reject missing rad node");
    }
    {
        auto c = base_cfg();
        c.radiative_links = {{"a", "b", 1e-8}, {"b", "a", 1e-8}};
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig, "reject dup rad link");
    }
    {
        auto c = base_cfg();
        c.environment_samples = {{0.0, 10.0, {1.0, 0.0, 0.0}, warpcad::units::kAstronomicalUnitM,
                                  0.5, Quat::identity()}};
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig,
                    "reject fractional shadow_factor");
    }
    {
        auto c = base_cfg();
        c.environment_samples = {
            {0.0, 6.0, {1.0, 0.0, 0.0}, warpcad::units::kAstronomicalUnitM, 1.0, Quat::identity()},
            {5.0, 10.0, {1.0, 0.0, 0.0}, warpcad::units::kAstronomicalUnitM, 1.0, Quat::identity()},
        };
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig,
                    "reject overlapping env samples");
    }
    {
        auto c = base_cfg();
        c.surfaces = {{"a", 1.0, {1.0, 0.0, 0.0}, 0.5}};
        c.environment_samples = {
            {0.0, 5.0, {1.0, 0.0, 0.0}, warpcad::units::kAstronomicalUnitM, 1.0, Quat::identity()},
            {6.0, 10.0, {1.0, 0.0, 0.0}, warpcad::units::kAstronomicalUnitM, 1.0, Quat::identity()},
        };
        sim::ThermalRunner r(c);
        expect_true(r.run_until(10.0) == sim::SimStatus::InvalidConfig, "reject env gap");
    }
    // solar surface missing environment sample at t=0 must fail init and never complete at t=0
    {
        auto c = base_cfg();
        c.surfaces = {{"a", 1.0, {1.0, 0.0, 0.0}, 0.5}};
        c.environment_samples = {
            {1.0, 10.0, {1.0, 0.0, 0.0}, warpcad::units::kAstronomicalUnitM, 1.0, Quat::identity()},
        };
        sim::ThermalRunner r(c);
        expect_true(r.status() == sim::SimStatus::InvalidConfig &&
                        !r.snapshot().derived_telemetry_valid,
                    "reject solar surface without env at t=0");
        const auto st = r.run_until(0.0);
        expect_true(st == sim::SimStatus::InvalidConfig && st != sim::SimStatus::Completed,
                    "zero-duration run_until(0.0) does not complete without valid telemetry");
    }
    {
        auto c = base_cfg();
        c.heat_loads = {{"missing", "s", 0.0, 10.0, 5.0}};
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig,
                    "reject unknown heat load node");
    }
    {
        auto c = base_cfg();
        c.rk45.atol_energy_j = 0.0;
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::InvalidConfig,
                    "reject zero atol_energy_j");
    }

    // t^4 overflow returns NumericalError
    {
        auto c = base_cfg();
        c.nodes[0].initial_temperature_k = 1.0e100;
        expect_true(sim::ThermalRunner(c).status() == sim::SimStatus::NumericalError,
                    "reject T^4 overflow");
    }

    // non-finite snapshot total energy / residual fails closed with NumericalError
    {
        sim::ThermalNetworkConfig ovf;
        ovf.nodes = {
            {"a", 1.0e308, 1.0, 0.0, 0.0, 0.0, 0.0},
            {"b", 1.0e308, 1.0, 0.0, 0.0, 0.0, 0.0},
        };
        sim::ThermalRunner r_init_ovf(ovf);
        expect_true(r_init_ovf.status() == sim::SimStatus::NumericalError &&
                        !r_init_ovf.snapshot().derived_telemetry_valid,
                    "reject initial total energy overflow");

        sim::ThermalNetworkConfig run_ovf;
        run_ovf.nodes = {{"a", 1.0e308, 1.0, 1.0e308, 0.0, 0.0, 0.0}};
        sim::ThermalRunner r_run_ovf(run_ovf);
        expect_true(r_run_ovf.status() == sim::SimStatus::Ready, "run_ovf ready");
        const auto st = r_run_ovf.run_until(1.0);
        expect_true(st == sim::SimStatus::NumericalError &&
                        !r_run_ovf.snapshot().derived_telemetry_valid,
                    "mid-run energy overflow fails closed with NumericalError");
    }

    // stiff link hitting max_total_steps syncs failure snapshot and stays sticky
    {
        auto c = base_cfg();
        c.nodes = {{"a", 1.0, 500.0, 0.0, 0.0, 0.0, 0.0},
                   {"b", 1.0, 100.0, 0.0, 0.0, 0.0, 0.0}};
        c.conductive_links = {{"a", "b", 1.0e4}};
        c.rk45.max_total_steps = 5;
        sim::ThermalRunner r(c);
        expect_true(r.run_until(1.0) == sim::SimStatus::MaxStepsExceeded, "stiff max_total_steps");
        const auto sf = r.snapshot();
        expect_true(sf.time_s == sf.last_accepted_time_s && sf.derived_telemetry_valid &&
                        sf.accepted_steps == 5,
                    "failure snapshot synced");
        expect_true(r.run_until(2.0) == sim::SimStatus::MaxStepsExceeded, "terminal status sticky");
    }

    // rtol convergence check on pure radiative cooling
    auto run_rtol = [](double rtol) {
        sim::ThermalNetworkConfig cool;
        cool.nodes = {{"plate", 1000.0, 300.0, 0.0, 0.85, 1.0, 0.0}};
        cool.rk45.rtol = rtol;
        cool.rk45.atol_temperature_k = rtol;
        cool.rk45.atol_energy_j = rtol * 1e3;
        sim::ThermalRunner r(cool);
        const bool ok = (r.run_until(3600.0) == sim::SimStatus::Completed);
        expect_true(ok, "rtol cooling ok");
        return std::abs(r.snapshot().temperatures_k[0] - 121.496829101587706);
    };
    const double er6 = run_rtol(1e-6);
    const double er8 = run_rtol(1e-8);
    const double er10 = run_rtol(1e-10);
    std::cout << "5A rtol cooling err: 1e-6:" << er6 << " 1e-8:" << er8 << " 1e-10:" << er10 << "\n";
    expect_true(er6 > er8 && er8 > er10 && er10 < 1e-8, "rk45 rtol convergence monotonic");
}

} // namespace

int main() {
    test_vector_5a1_equilibrium_and_cooling();
    test_vector_5a2_and_5a3_closed_networks();
    test_solar_direction_determinism_and_refinement();
    test_validation_and_failure_guards();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_thermal_network\n";
    return EXIT_SUCCESS;
}
