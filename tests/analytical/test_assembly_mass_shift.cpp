#include "cad/assembly/spacecraft_assembly.hpp"
#include "core/units/si_units.hpp"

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
using warpcad::cad::reconstruct_structural_datum;
using warpcad::math::Mat3;
using warpcad::math::Quat;
using warpcad::math::Vec3;
namespace phys = warpcad::physics;
namespace u = warpcad::units;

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

void expect_mat_near(const Mat3& a, const Mat3& b, double tol, const char* label) {
    if (!a.is_finite() || !b.is_finite()) {
        std::cerr << "FAIL [" << label << "]: non-finite matrix entry\n";
        ++g_failures;
        return;
    }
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

void test_vector_c_axial_settled_cylinder() {
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {100.0, {}, Mat3::diagonal(50.0, 50.0, 40.0)};

    ComponentNode tank_node;
    tank_node.id = "main_tank";
    tank_node.parent_id = "hull";
    tank_node.dry_mass = phys::point_mass(0.0, {});  // isolate vector c hull + fluid
    tank_node.tank = TankSpec{"tank_a", TankDistributionModel::AxialSettled, 200.0, 1.0, 4.0};

    SpacecraftAssembly asm_sc({hull, tank_node});
    expect_true(asm_sc.tank_count() == 1, "tank count = 1");

    // f = 1.0
    const auto s1 = asm_sc.evaluate({200.0});
    expect_near(s1.total_mass_kg, 300.0, 1e-12, "vector c f=1 mass");
    expect_vec_near(s1.com_in_s_m, {0.0, 0.0, 0.0}, 1e-12, "vector c f=1 com");
    expect_mat_near(s1.inertia_cm_kg_m2, Mat3::diagonal(366.666666666667, 366.666666666667, 140.0),
                    1e-10, "vector c f=1 inertia");

    // f = 0.5
    const auto s05 = asm_sc.evaluate({100.0});
    expect_near(s05.total_mass_kg, 200.0, 1e-12, "vector c f=0.5 mass");
    expect_vec_near(s05.com_in_s_m, {0.0, 0.0, -0.5}, 1e-12, "vector c f=0.5 com");
    expect_mat_near(s05.inertia_cm_kg_m2, Mat3::diagonal(158.333333333333, 158.333333333333, 90.0),
                    1e-10, "vector c f=0.5 inertia");

    // f = 0.0
    const auto s0 = asm_sc.evaluate({0.0});
    expect_near(s0.total_mass_kg, 100.0, 1e-12, "vector c f=0 mass");
    expect_vec_near(s0.com_in_s_m, {0.0, 0.0, 0.0}, 1e-12, "vector c f=0 com");
    expect_mat_near(s0.inertia_cm_kg_m2, Mat3::diagonal(50.0, 50.0, 40.0),
                    1e-12, "vector c f=0 inertia");

    // statelessness check: re-evaluating f=1.0 produces identical result
    const auto s1_again = asm_sc.evaluate({200.0});
    expect_near(s1_again.total_mass_kg, 300.0, 1e-12, "stateless repeat evaluation");
}

void test_fixed_centroid_lumped_and_asymmetric_tanks() {
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {200.0, {}, Mat3::diagonal(100.0, 100.0, 80.0)};

    ComponentNode tank_a;
    tank_a.id = "tank_a";
    tank_a.parent_id = "hull";
    tank_a.parent_from_local = {{2.0, 0.0, 0.0}, Quat::identity()};
    tank_a.dry_mass = phys::point_mass(20.0, {});  // dry tank structure separate from propellant
    tank_a.tank = TankSpec{"A", TankDistributionModel::FixedCentroidLumped, 100.0, 0.5, 1.0};

    ComponentNode tank_b;
    tank_b.id = "tank_b";
    tank_b.parent_id = "hull";
    tank_b.parent_from_local = {{-2.0, 0.0, 0.0}, Quat::identity()};
    tank_b.dry_mass = phys::point_mass(20.0, {});
    tank_b.tank = TankSpec{"B", TankDistributionModel::FixedCentroidLumped, 100.0, 0.5, 1.0};

    SpacecraftAssembly asm_sc({hull, tank_a, tank_b});
    expect_true(asm_sc.tank_index("A") == 0, "tank index A = 0");
    expect_true(asm_sc.tank_index("B") == 1, "tank index B = 1");
    expect_true(asm_sc.tank_id_at(0) == "A", "tank id at 0 = A");
    expect_true(asm_sc.tank_id_at(1) == "B", "tank id at 1 = B");
    const auto cfg1 = asm_sc.evaluate({100.0, 50.0});
    const auto cfg2 = asm_sc.evaluate({50.0, 100.0});

    // identical total propellant (150 kg) but opposite com displacement
    expect_near(cfg1.dry_mass_kg, 240.0, 1e-12, "separate dry tank mass included");
    expect_near(cfg1.propellant_mass_kg, 150.0, 1e-12, "cfg1 prop mass");
    expect_near(cfg2.propellant_mass_kg, 150.0, 1e-12, "cfg2 prop mass");
    expect_near(cfg1.com_in_s_m.x, 100.0 / 390.0, 1e-12, "cfg1 exact com x");
    expect_near(cfg2.com_in_s_m.x, -cfg1.com_in_s_m.x, 1e-12, "cfg2 mirrored com x");
    expect_mat_near(cfg1.inertia_cm_kg_m2, cfg2.inertia_cm_kg_m2, 1e-12, "mirrored inertia match");
}

void test_hierarchy_rotation_thrusters_and_datum() {
    // rotated parent (90 deg about +z) + translated child along parent local +x -> structural +y
    ComponentNode parent;
    parent.id = "boom";
    parent.parent_from_local = {{1.0, 0.0, 0.0}, Quat::from_axis_angle({0.0, 0.0, 1.0}, 0.5 * u::kPi)};
    parent.dry_mass = phys::point_mass(10.0, {});

    ComponentNode child;
    child.id = "pod";
    child.parent_id = "boom";
    child.parent_from_local = {{2.0, 0.0, 0.0}, Quat::identity()};
    // non-diagonal local inertia tensor (symmetric, valid)
    Mat3 non_diag = Mat3::diagonal(20.0, 30.0, 40.0);
    non_diag(0, 1) = non_diag(1, 0) = 5.0;
    child.dry_mass = {10.0, {}, non_diag};

    // thruster on child pointing along local +x -> structural +y
    ThrusterMount th;
    th.name = "rcs_1";
    th.node_id = "pod";
    th.position_in_local = {0.0, 0.0, -1.0};
    th.thrust_force_dir_in_local = {1.0, 0.0, 0.0};
    th.max_thrust_vac_n = 100.0;
    th.isp_vac_s = 300.0;

    SpacecraftAssembly asm_sc({parent, child}, {th});
    const auto xf_child = asm_sc.resolved_transform_s_from_node("pod");
    expect_vec_near(xf_child.translation, {1.0, 2.0, 0.0}, 1e-12, "nested transform translation");

    const auto state = asm_sc.evaluate({});
    // com midway between (1,0,0) and (1,2,0) => (1,1,0)
    expect_vec_near(state.com_in_s_m, {1.0, 1.0, 0.0}, 1e-12, "hierarchy com");

    // Verify off-diagonal inertia rotation: Rz(90) * non_diag * Rz(90)^T flips sign of i_xy
    const Mat3 r = Quat::from_axis_angle({0.0, 0.0, 1.0}, 0.5 * u::kPi).to_mat3();
    const Mat3 i_rot_expected = r * non_diag * r.transpose();
    expect_near(i_rot_expected(0, 1), -5.0, 1e-12, "rotated non-diag flips i_xy");
    // parallel-axis shift along y only adds m*dy^2 to i_xx and i_zz (does not alter i_xy)
    expect_near(state.inertia_cm_kg_m2(0, 1), -5.0, 1e-12, "assembly preserves rotated i_xy");

    // thruster at (1,2,-1), force_dir=(0,1,0), arm=(0,1,-1) => arm x f = (1,0,0)
    expect_true(state.thrusters.size() == 1, "one resolved thruster");
    expect_vec_near(state.thrusters[0].position_in_s_m, {1.0, 2.0, -1.0}, 1e-12, "thruster pos in f_s");
    expect_vec_near(state.thrusters[0].force_dir_in_s, {0.0, 1.0, 0.0}, 1e-12, "thruster dir in f_s");
    expect_vec_near(state.thrusters[0].lever_arm_in_cm_m, {0.0, 1.0, -1.0}, 1e-12, "thruster lever arm");
    expect_vec_near(state.thrusters[0].unit_torque_per_n_m, {1.0, 0.0, 0.0}, 1e-12, "thruster unit torque");

    // structural datum reconstruction under rotation, omega, and com_dot
    const Quat q_bi = Quat::from_axis_angle({0.0, 0.0, 1.0}, 0.5 * u::kPi);
    const Vec3 r_cm_i{100.0, 200.0, 300.0};
    const Vec3 v_cm_i{10.0, -5.0, 2.0};
    const Vec3 omega_b{0.0, 0.0, 2.0};
    const Vec3 com_s{3.0, 0.0, 0.0};
    const Vec3 com_dot_s{0.0, 1.0, 0.0};
    // r_bi*com_s = (0,3,0) -> r_s_i = (100,197,300)
    // omega x com_s + com_dot = (0,6,0) + (0,1,0) = (0,7,0) -> rotated = (-7,0,0) -> v_s_i = (17,-5,2)
    const auto datum = reconstruct_structural_datum(r_cm_i, v_cm_i, q_bi, omega_b, com_s, com_dot_s);
    expect_vec_near(datum.position_i_m, {100.0, 197.0, 300.0}, 1e-12, "datum position reconstruction");
    expect_vec_near(datum.velocity_i_m_s, {17.0, -5.0, 2.0}, 1e-12, "datum velocity reconstruction");
}

void test_invalid_inputs_fail_closed() {
    auto expect_throws = [&](auto fn, const char* label) {
        bool caught = false;
        try {
            fn();
        } catch (const std::exception&) {
            caught = true;
        }
        expect_true(caught, label);
    };

    // cycle in hierarchy
    ComponentNode a; a.id = "A"; a.parent_id = "B"; a.dry_mass = phys::point_mass(10.0, {});
    ComponentNode b; b.id = "B"; b.parent_id = "A"; b.dry_mass = phys::point_mass(10.0, {});
    expect_throws([&] { SpacecraftAssembly({a, b}); }, "reject hierarchy cycle");

    // dangling parent
    ComponentNode d; d.id = "D"; d.parent_id = "missing"; d.dry_mass = phys::point_mass(10.0, {});
    expect_throws([&] { SpacecraftAssembly({d}); }, "reject dangling parent");

    // duplicate node id
    ComponentNode dup1; dup1.id = "X"; dup1.dry_mass = phys::point_mass(10.0, {});
    ComponentNode dup2; dup2.id = "X"; dup2.dry_mass = phys::point_mass(10.0, {});
    expect_throws([&] { SpacecraftAssembly({dup1, dup2}); }, "reject duplicate node id");

    // valid assembly with one tank for evaluate() error checks
    ComponentNode ok_hull; ok_hull.id = "h"; ok_hull.dry_mass = phys::point_mass(100.0, {});
    ok_hull.tank = TankSpec{"t1", TankDistributionModel::AxialSettled, 50.0, 0.5, 1.0};
    SpacecraftAssembly ok_asm({ok_hull});

    expect_throws([&] { (void)ok_asm.evaluate({}); }, "reject wrong tank mass count");
    expect_throws([&] { (void)ok_asm.evaluate({-1.0}); }, "reject negative propellant");
    expect_throws([&] { (void)ok_asm.evaluate({51.0}); }, "reject overfill propellant");
    expect_throws([&] { (void)ok_asm.evaluate({std::numeric_limits<double>::quiet_NaN()}); }, "reject nan propellant");

    // overflow dry mass
    ComponentNode o1; o1.id = "o1"; o1.dry_mass = phys::point_mass(1e308, {});
    ComponentNode o2; o2.id = "o2"; o2.dry_mass = phys::point_mass(1e308, {});
    expect_throws([&] { SpacecraftAssembly({o1, o2}); }, "reject dry mass overflow");

    // invalid non-unit thruster direction
    ThrusterMount bad_th;
    bad_th.name = "t";
    bad_th.node_id = "h";
    bad_th.thrust_force_dir_in_local = {2.0, 0.0, 0.0};
    expect_throws([&] { SpacecraftAssembly({ok_hull}, {bad_th}); }, "reject non-unit thruster dir");

    // unknown tank distribution enum value rejected
    TankSpec bad_enum{"bad", static_cast<TankDistributionModel>(99), 50.0, 0.5, 1.0};
    expect_throws([&] { (void)bad_enum.evaluate_fluid(10.0); }, "reject unknown TankDistributionModel");

    // out-of-range tank index and unknown tank id lookups throw
    expect_throws([&] { (void)ok_asm.tank_id_at(9); }, "reject out-of-range tank_id_at");
    expect_throws([&] { (void)ok_asm.tank_index("nope"); }, "reject unknown tank_index");
}

} // namespace

int main() {
    test_vector_c_axial_settled_cylinder();
    test_fixed_centroid_lumped_and_asymmetric_tanks();
    test_hierarchy_rotation_thrusters_and_datum();
    test_invalid_inputs_fail_closed();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_assembly_mass_shift\n";
    return EXIT_SUCCESS;
}
