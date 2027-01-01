#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "core/units/si_units.hpp"
#include "environment/celestial_body.hpp"
#include "physics/perturbations/atmospheric_drag.hpp"
#include "physics/perturbations/gravity_gradient.hpp"
#include "physics/perturbations/solar_radiation_pressure.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace {

namespace env = warpcad::environment;
namespace phys = warpcad::physics;
using warpcad::math::Mat3;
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

void test_vector_4d_atmospheric_drag() {
    phys::ExponentialAtmosphereConfig atm;
    atm.enabled = true;
    atm.body_id = "earth";
    atm.eq_radius_m = 6378137.0;
    atm.rho_ref_kg_m3 = 3.725e-12;
    atm.h_ref_m = 400000.0;
    atm.scale_height_m = 60000.0;
    atm.h_max_cutoff_m = 1000000.0;

    phys::AtmosphericDragInput in;
    in.atmosphere = atm;
    in.r_sc_i_m = {atm.eq_radius_m + 400000.0, 0.0, 0.0};
    in.v_sc_i_m_s = {0.0, 7668.6, 0.0};
    in.cd = 2.2;
    in.area_m2 = 4.0;
    in.mass_kg = 500.0;

    const auto r = phys::evaluate_exponential_drag(in);
    expect_true(r.ok && r.active &&
                    r.energy_tag == phys::ConservationTag::DiagnosticOnly &&
                    r.momentum_tag == phys::ConservationTag::DiagnosticOnly,
                "4d drag active and diagnostic");
    expect_near(r.acceleration_i_m_s2.x, 0.0, 1e-20, "4d drag ax zero");
    expect_rel_near(r.acceleration_i_m_s2.y, -1.927707422968800e-6, 1e-14, "4d drag ay exact");
    expect_near(r.acceleration_i_m_s2.z, 0.0, 1e-20, "4d drag az zero");
    expect_near(r.torque_b_n_m.norm(), 0.0, 0.0, "4d zero lever arm gives zero torque");

    // co-rotating atmosphere reduces prograde relative wind speed
    phys::AtmosphericDragInput rot_in = in;
    rot_in.atmosphere.planet_omega_i_rad_s = {0.0, 0.0, 7.2921159e-5};
    const auto r_rot = phys::evaluate_exponential_drag(rot_in);
    expect_true(r_rot.ok && std::abs(r_rot.v_rel_i_m_s.y) < in.v_sc_i_m_s.y &&
                    std::abs(r_rot.acceleration_i_m_s2.y) < std::abs(r.acceleration_i_m_s2.y),
                "4d co-rotating atmosphere reduces prograde drag");

    // translating/displaced planet check (1 au, 29780 m/s) matches planet-centered evaluation
    phys::AtmosphericDragInput bary_in = rot_in;
    const Vec3 r_p{1.5e11, 0.0, 0.0};
    const Vec3 v_p{0.0, 29780.0, 0.0};
    bary_in.r_planet_i_m = r_p;
    bary_in.v_planet_i_m_s = v_p;
    bary_in.r_sc_i_m = r_p + rot_in.r_sc_i_m;
    bary_in.v_sc_i_m_s = v_p + rot_in.v_sc_i_m_s;
    const auto r_bary = phys::evaluate_exponential_drag(bary_in);
    expect_true(r_bary.ok, "4d translating planet ok");
    expect_rel_near(r_bary.acceleration_i_m_s2.y, r_rot.acceleration_i_m_s2.y, 1e-10,
                    "4d translating planet matches planet-centered drag");

    // off-com center-of-pressure drag torque in f_cm
    phys::AtmosphericDragInput tq_in = in;
    tq_in.r_cp_in_s_m = {1.0, 0.0, 0.0};
    tq_in.com_in_s_m = {0.0, 0.0, 0.0};
    const auto r_tq = phys::evaluate_exponential_drag(tq_in);
    expect_true(r_tq.ok, "4d torque eval ok");
    expect_rel_near(r_tq.torque_b_n_m.z, 1.0 * (in.mass_kg * r.acceleration_i_m_s2.y), 1e-14,
                    "4d off-com drag torque exact");

    // vacuum mode and above-cutoff strictly zero
    phys::AtmosphericDragInput vac_in = in;
    vac_in.atmosphere.enabled = false;
    const auto r_vac = phys::evaluate_exponential_drag(vac_in);
    expect_true(r_vac.ok && !r_vac.active && r_vac.acceleration_i_m_s2.norm() == 0.0,
                "4d vacuum mode zero drag");

    phys::AtmosphericDragInput hi_in = in;
    hi_in.r_sc_i_m = {atm.eq_radius_m + atm.h_max_cutoff_m + 1.0, 0.0, 0.0};
    const auto r_hi = phys::evaluate_exponential_drag(hi_in);
    expect_true(r_hi.ok && !r_hi.active && r_hi.acceleration_i_m_s2.norm() == 0.0,
                "4d above cutoff strictly zero drag");

    // impact and validation guards
    phys::AtmosphericDragInput hit_in = in;
    hit_in.r_sc_i_m = {atm.eq_radius_m, 0.0, 0.0};
    const auto r_hit = phys::evaluate_exponential_drag(hit_in);
    expect_true(r_hit.status == phys::PerturbationStatus::ImpactOrSingularity &&
                    r_hit.impact_body_id == "earth",
                "4d surface altitude triggers ImpactOrSingularity");

    phys::AtmosphericDragInput bad_m = in;
    bad_m.mass_kg = 0.0;
    expect_true(phys::evaluate_exponential_drag(bad_m).status == phys::PerturbationStatus::InvalidInput,
                "4d reject zero mass");

    phys::AtmosphericDragInput ovf_rho = in;
    ovf_rho.atmosphere.h_ref_m = 1.0e8;
    ovf_rho.atmosphere.scale_height_m = 1.0;
    expect_true(phys::evaluate_exponential_drag(ovf_rho).status == phys::PerturbationStatus::NumericalError,
                "4d reject exp density overflow");
}

void test_vector_4e_solar_radiation_pressure() {
    expect_rel_near(phys::kSolarRadiationPressure1AuN_m2, 4.539807335646850e-6, 1e-14,
                    "4e P_0 = S_0 / c exact");

    const double au = warpcad::units::kAstronomicalUnitM;
    const phys::OccultingBodySpec earth{"earth", {0.0, 0.0, 0.0}, 6378137.0};

    // exact 1 au magnitude check with no occulting body offset
    phys::SrpInput in_1au;
    in_1au.enabled = true;
    in_1au.r_sun_i_m = {au, 0.0, 0.0};
    in_1au.r_sc_i_m = {0.0, 0.0, 0.0};
    in_1au.reflectivity_cr = 1.4;
    in_1au.area_m2 = 10.0;
    in_1au.mass_kg = 500.0;

    const auto r_1au = phys::evaluate_solar_radiation_pressure(in_1au);
    expect_true(r_1au.ok && !r_1au.in_shadow && r_1au.shadow_factor == 1.0 &&
                    r_1au.shadow_model == "cylindrical_umbra" &&
                    r_1au.energy_tag == phys::ConservationTag::DiagnosticOnly,
                "4e exact 1 au srp ok and metadata");
    expect_rel_near(r_1au.acceleration_i_m_s2.x, -1.271146053981118e-7, 1e-14,
                    "4e srp accel magnitude at 1 au");
    expect_near(r_1au.acceleration_i_m_s2.y, 0.0, 1e-25, "4e srp ay zero at 1 au");
    expect_near(r_1au.acceleration_i_m_s2.z, 0.0, 1e-25, "4e srp az zero at 1 au");

    // sunlit beside earth (perpendicular offset outside earth disc)
    phys::SrpInput in = in_1au;
    in.r_sc_i_m = {0.0, 7.0e6, 0.0};
    in.occulting_bodies = {earth};

    const auto r_sun = phys::evaluate_solar_radiation_pressure(in);
    expect_true(r_sun.ok && !r_sun.in_shadow && r_sun.shadow_factor == 1.0 &&
                    r_sun.shadow_model == "cylindrical_umbra" &&
                    r_sun.energy_tag == phys::ConservationTag::DiagnosticOnly,
                "4e sunlit srp ok and metadata");
    expect_true(r_sun.acceleration_i_m_s2.x < 0.0, "4e srp points away from sun");

    // inverse-square check at 2 au
    phys::SrpInput in_2au = in;
    in_2au.r_sun_i_m = {2.0 * au, 0.0, 0.0};
    in_2au.r_sc_i_m = {0.0, 0.0, 0.0};
    in_2au.occulting_bodies.clear();
    const auto r_2au = phys::evaluate_solar_radiation_pressure(in_2au);
    expect_rel_near(r_2au.acceleration_i_m_s2.x, -1.271146053981118e-7 * 0.25, 1e-14,
                    "4e srp scales as 1/r^2");

    // inside earth cylindrical umbra (behind earth from sun)
    phys::SrpInput in_umb = in;
    in_umb.r_sc_i_m = {-1.0e7, 1.0e6, 0.0}; // perp = 1e6 < R_earth
    const auto r_umb = phys::evaluate_solar_radiation_pressure(in_umb);
    expect_true(r_umb.ok && r_umb.in_shadow && r_umb.shadow_factor == 0.0 &&
                    r_umb.occulted_by_id == "earth" &&
                    r_umb.acceleration_i_m_s2.norm() == 0.0,
                "4e cylindrical umbra zeroes srp");

    // night side outside cylinder remains sunlit
    phys::SrpInput in_miss = in;
    in_miss.r_sc_i_m = {-1.0e7, 7.0e6, 0.0}; // perp = 7e6 > R_earth
    expect_true(!phys::evaluate_solar_radiation_pressure(in_miss).in_shadow,
                "4e outside umbra cylinder remains sunlit");

    // impact and invalid guards
    phys::SrpInput in_hit = in;
    in_hit.r_sc_i_m = {1.0e6, 0.0, 0.0};
    expect_true(phys::evaluate_solar_radiation_pressure(in_hit).status ==
                    phys::PerturbationStatus::ImpactOrSingularity,
                "4e inside occulting body triggers impact");

    phys::SrpInput bad_cr = in;
    bad_cr.reflectivity_cr = 2.5;
    expect_true(phys::evaluate_solar_radiation_pressure(bad_cr).status ==
                    phys::PerturbationStatus::InvalidInput,
                "4e reject c_r > 2");
}

void test_vector_4f_gravity_gradient_torque() {
    const auto earth = env::earth_de440();
    const double r = 7.0e6;
    const double c45 = r / std::sqrt(2.0);
    const Mat3 i_cm = Mat3::diagonal(100.0, 250.0, 300.0);

    phys::GravityGradientInput in;
    in.body_id = "earth";
    in.mu_m3_s2 = earth.mu_m3_s2;
    in.min_radius_m = earth.min_radius_m;
    in.r_sc_i_m = {c45, c45, 0.0};
    in.i_cm_b = i_cm;

    const auto res = phys::evaluate_gravity_gradient_torque(in);
    expect_true(res.ok && res.spin_angular_momentum_tag == phys::ConservationTag::DiagnosticOnly,
                "4f gravity gradient ok and diagnostic");
    expect_near(res.torque_b_n_m.x, 0.0, 1e-20, "4f tau_gg x zero");
    expect_near(res.torque_b_n_m.y, 0.0, 1e-20, "4f tau_gg y zero");
    expect_rel_near(res.torque_b_n_m.z, 2.614725888894315e-4, 1e-14, "4f tau_gg z exact");

    // same physical geometry via rotated q_bi (-45 deg about z maps +x_I to 45 deg in x-y_B)
    phys::GravityGradientInput rot = in;
    rot.r_sc_i_m = {r, 0.0, 0.0};
    rot.q_bi = Quat::from_axis_angle({0.0, 0.0, 1.0}, -warpcad::units::kPi * 0.25);
    const auto res_rot = phys::evaluate_gravity_gradient_torque(rot);
    expect_true(res_rot.ok, "4f rotated q_bi ok");
    expect_rel_near(res_rot.torque_b_n_m.z, 2.614725888894315e-4, 1e-14,
                    "4f rotated frame matches exact tau_gg");

    // spherical inertia with identity and non-identity orientation gives exact zero torque
    phys::GravityGradientInput sph = in;
    sph.i_cm_b = Mat3::diagonal(200.0, 200.0, 200.0);
    const auto res_sph = phys::evaluate_gravity_gradient_torque(sph);
    expect_true(res_sph.ok && res_sph.torque_b_n_m.norm() == 0.0,
                "4f spherical inertia gives zero torque");

    phys::GravityGradientInput sph_rot = sph;
    sph_rot.r_sc_i_m = {3.0e6, -4.5e6, 5.2e6};
    sph_rot.q_bi = Quat::from_axis_angle({1.0, -2.0, 3.0}, 1.13);
    const auto res_sph_rot = phys::evaluate_gravity_gradient_torque(sph_rot);
    expect_true(res_sph_rot.ok && res_sph_rot.torque_b_n_m.x == 0.0 &&
                    res_sph_rot.torque_b_n_m.y == 0.0 && res_sph_rot.torque_b_n_m.z == 0.0,
                "4f spherical inertia rotated non-axis-aligned gives exact zero torque");

    // spherical inertia must still enforce impact and quaternion validity
    phys::GravityGradientInput sph_hit = sph;
    sph_hit.r_sc_i_m = {earth.min_radius_m, 0.0, 0.0};
    expect_true(phys::evaluate_gravity_gradient_torque(sph_hit).status ==
                    phys::PerturbationStatus::ImpactOrSingularity,
                "4f spherical inertia still triggers impact");

    phys::GravityGradientInput sph_bad_q = sph;
    sph_bad_q.q_bi = {0.0, 0.0, 0.0, 0.0};
    expect_true(phys::evaluate_gravity_gradient_torque(sph_bad_q).status ==
                    phys::PerturbationStatus::NumericalError,
                "4f spherical inertia still rejects zero quaternion");

    phys::GravityGradientInput aligned = in;
    aligned.r_sc_i_m = {r, 0.0, 0.0};
    const auto res_al = phys::evaluate_gravity_gradient_torque(aligned);
    expect_true(res_al.ok && res_al.torque_b_n_m.norm() == 0.0,
                "4f principal-axis alignment gives zero torque");

    // extreme distance r = 1e110 m (r^5 would overflow double) stays exact via frexp/ldexp
    phys::GravityGradientInput far_in = in;
    far_in.mu_m3_s2 = 1.0e20;
    far_in.r_sc_i_m = {1.0e110 / std::sqrt(2.0), 1.0e110 / std::sqrt(2.0), 0.0};
    const auto res_far = phys::evaluate_gravity_gradient_torque(far_in);
    // (3 * 1e20 / 1e330) * (0.5 * (250 - 100)) = 2.25e-308
    expect_true(res_far.ok && res_far.torque_b_n_m.z > 0.0, "4f extreme r=1e110 m ok without overflow");
    expect_rel_near(res_far.torque_b_n_m.z, 2.25e-308, 1e-13, "4f extreme r=1e110 m exact");

    // impact and invalid inertia guards
    phys::GravityGradientInput hit = in;
    hit.r_sc_i_m = {earth.min_radius_m, 0.0, 0.0};
    expect_true(phys::evaluate_gravity_gradient_torque(hit).status ==
                    phys::PerturbationStatus::ImpactOrSingularity,
                "4f surface triggers impact");

    phys::GravityGradientInput bad_i = in;
    bad_i.i_cm_b = Mat3::diagonal(-10.0, 100.0, 100.0);
    expect_true(phys::evaluate_gravity_gradient_torque(bad_i).status ==
                    phys::PerturbationStatus::NumericalError,
                "4f reject invalid inertia");
}

} // namespace

int main() {
    test_vector_4d_atmospheric_drag();
    test_vector_4e_solar_radiation_pressure();
    test_vector_4f_gravity_gradient_torque();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_perturbations\n";
    return EXIT_SUCCESS;
}
