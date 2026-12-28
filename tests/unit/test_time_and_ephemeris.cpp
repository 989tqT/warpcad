#include "core/time/time_scales.hpp"
#include "environment/celestial_body.hpp"
#include "environment/ephemeris_provider.hpp"
#include "physics/gravity/point_mass_gravity.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace {

namespace tm = warpcad::time;
namespace env = warpcad::environment;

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

void test_vector_3d_time_scales_and_roundtrip() {
    // 2000-01-01t12:00:00 -> jd 2451545.0
    const tm::SplitEpoch j2000{tm::kJ2000DayIndex, tm::kJ2000SecondsOfDay};
    expect_near(j2000.jd_approx(), 2451545.0, 0.0, "j2000 jd exact");

    // 2026-01-01t00:00:00z -> jd_utc = 2461041.5, delta_at = 37s (iers c72)
    const tm::UtcEpoch utc = tm::make_utc(2026, 1, 1, 0, 0, 0.0);
    expect_near(utc.raw.jd_approx(), 2461041.5, 0.0, "2026 jd_utc exact");

    const tm::TaiEpoch tai = tm::utc_to_tai(utc);
    const tm::TtEpoch tt = tm::tai_to_tt(tai);
    const tm::TdbEpoch tdb = tm::tt_to_tdb(tt);

    expect_near(tm::SplitEpoch::diff_seconds(tai.raw, utc.raw), 37.0, 1e-12, "tai-utc = 37s");
    expect_near(tm::SplitEpoch::diff_seconds(tt.raw, utc.raw), 69.184, 1e-12, "tt-utc = 69.184s");
    expect_near(tt.raw.days_since_j2000(), 9496.500800740741, 1e-12, "d_tt since j2000");

    // frozen nasa ntrs 20220014814 section 3.4 (0.9856003 deg/day)
    const double tdb_minus_tt = tm::tdb_minus_tt_nasa_2term_s(tt);
    expect_near(tdb_minus_tt, -7.9889158143772e-5, 1e-11, "nasa 2-term tdb-tt within 10 ps");

    // sub-nanosecond full round-trip: utc -> tai -> tt -> tdb -> tt -> tai -> utc
    const tm::UtcEpoch utc_back = tm::tdb_to_utc(tdb);
    expect_near(tm::SplitEpoch::diff_seconds(utc_back.raw, utc.raw), 0.0, 1e-9, "full round-trip <= 1 ns");

    // fractional sub-second round-trip check
    const tm::UtcEpoch utc_frac = tm::make_utc(2026, 6, 15, 18, 42, 13.123456789);
    const tm::UtcEpoch utc_frac_back = tm::tdb_to_utc(tm::utc_to_tdb(utc_frac));
    expect_near(tm::SplitEpoch::diff_seconds(utc_frac_back.raw, utc_frac.raw), 0.0, 1e-9,
                "fractional round-trip <= 1 ns");
}

void test_leap_second_history_and_continuity() {
    // spot-check historical iers leap-second boundaries
    expect_true(tm::tai_minus_utc_for_day(tm::day_index_from_civil(1972, 1, 1)) == 10, "1972-01-01 = 10s");
    expect_true(tm::tai_minus_utc_for_day(tm::day_index_from_civil(1972, 7, 1)) == 11, "1972-07-01 = 11s");
    expect_true(tm::tai_minus_utc_for_day(tm::day_index_from_civil(1999, 1, 1)) == 32, "1999-01-01 = 32s");
    expect_true(tm::tai_minus_utc_for_day(tm::day_index_from_civil(2016, 12, 31)) == 36, "2016-12-31 = 36s");
    expect_true(tm::tai_minus_utc_for_day(tm::day_index_from_civil(2017, 1, 1)) == 37, "2017-01-01 = 37s");
    expect_true(tm::LeapSecondTableMetadata::kVersion == "IERS_Bulletin_C72", "c72 metadata version");

    // preserve exact ordering and distinctness across 2016-12-31 leap second
    const tm::UtcEpoch u_before = tm::make_utc(2016, 12, 31, 23, 59, 59.0);
    const tm::UtcEpoch u_leap   = tm::make_utc(2016, 12, 31, 23, 59, 60.0);
    const tm::UtcEpoch u_after  = tm::make_utc(2017, 1, 1, 0, 0, 0.0);

    const tm::TaiEpoch t_before = tm::utc_to_tai(u_before);
    const tm::TaiEpoch t_leap   = tm::utc_to_tai(u_leap);
    const tm::TaiEpoch t_after  = tm::utc_to_tai(u_after);

    expect_near(tm::SplitEpoch::diff_seconds(t_leap.raw, t_before.raw), 1.0, 1e-12, "leap - before = 1s");
    expect_near(tm::SplitEpoch::diff_seconds(t_after.raw, t_leap.raw), 1.0, 1e-12, "after - leap = 1s");

    // round-trip must preserve 23:59:60 distinctly (never collapse to 2017-01-01 00:00:00)
    const tm::UtcEpoch r_leap = tm::tai_to_utc(t_leap);
    const tm::UtcEpoch r_after = tm::tai_to_utc(t_after);
    expect_true(r_leap.raw.day_index == u_leap.raw.day_index, "leap day preserved");
    expect_near(r_leap.raw.seconds_of_day, 86400.0, 1e-12, "leap second = 86400.0 preserved");
    expect_true(r_after.raw.day_index == u_after.raw.day_index, "midnight day preserved");
    expect_near(r_after.raw.seconds_of_day, 0.0, 1e-12, "midnight sec = 0.0 preserved");

    // invalid leap seconds and out-of-range dates fail closed
    auto expect_throws = [&](auto fn, const char* label) {
        bool caught = false;
        try {
            fn();
        } catch (const std::exception&) {
            caught = true;
        }
        expect_true(caught, label);
    };
    expect_throws([&] { (void)tm::make_utc(2025, 12, 31, 23, 59, 60.0); }, "reject fake leap second");
    expect_throws([&] { (void)tm::make_utc(1971, 12, 31, 0, 0, 0.0); }, "reject pre-1972 utc");
    expect_throws([&] { (void)tm::make_utc(2027, 6, 29, 0, 0, 0.0); }, "reject past c72 validity");
    expect_throws([&] { (void)tm::make_utc(2026, 2, 29, 0, 0, 0.0); }, "reject invalid non-leap feb 29");
    // verify all 27 historical iers leap-second transitions (1972-07-01 .. 2017-01-01)
    for (std::size_t i = 1; i < tm::kIersLeapSeconds.size(); ++i) {
        const auto& prev = tm::kIersLeapSeconds[i - 1];
        const auto& cur = tm::kIersLeapSeconds[i];
        expect_true(tm::tai_minus_utc_for_day(cur.effective_day_index - 1) == prev.tai_minus_utc_s,
                    "previous day offset matches");
        expect_true(tm::tai_minus_utc_for_day(cur.effective_day_index) == cur.tai_minus_utc_s,
                    "effective day offset matches");
        expect_true(tm::is_positive_leap_second_day(cur.effective_day_index - 1),
                    "previous day flagged positive leap-second day");

        const tm::UtcEpoch ub{cur.effective_day_index - 1, 86399.0};
        const tm::UtcEpoch ul{cur.effective_day_index - 1, 86400.0};
        const tm::UtcEpoch ua{cur.effective_day_index, 0.0};
        const tm::TaiEpoch tb = tm::utc_to_tai(ub);
        const tm::TaiEpoch tl = tm::utc_to_tai(ul);
        const tm::TaiEpoch ta = tm::utc_to_tai(ua);
        expect_near(tm::SplitEpoch::diff_seconds(tl.raw, tb.raw), 1.0, 1e-12, "all transitions leap-before=1s");
        expect_near(tm::SplitEpoch::diff_seconds(ta.raw, tl.raw), 1.0, 1e-12, "all transitions after-leap=1s");
        const tm::UtcEpoch rl = tm::tai_to_utc(tl);
        expect_true(rl.raw.day_index == ul.raw.day_index, "all transitions leap day preserved");
        expect_near(rl.raw.seconds_of_day, 86400.0, 1e-12, "all transitions leap sec preserved");
    }

    // checked overflow guards in split epoch arithmetic and normalization
    expect_throws([&] { (void)tm::normalize_uniform_day(0, 1.0e20); }, "reject float-to-int64 carry overflow");
    expect_throws([&] {
        (void)tm::normalize_uniform_day(std::numeric_limits<std::int64_t>::max(), 86400.0);
    }, "reject int64 day carry overflow");
    expect_throws([&] {
        const tm::SplitEpoch a{std::numeric_limits<std::int64_t>::max(), 0.0};
        const tm::SplitEpoch b{std::numeric_limits<std::int64_t>::min(), 0.0};
        (void)tm::SplitEpoch::diff_seconds(a, b);
    }, "reject int64 diff_seconds overflow");
    expect_true(tm::make_utc(2027, 6, 29, 0, 0, 0.0, true).raw.day_index > 0, "opt-in allows post-c72");
}

void test_celestial_catalog_and_ephemeris_providers() {
    const auto earth = env::earth_de440();
    const auto earth_p1 = env::earth_legacy_p1();
    const auto moon = env::moon_de440();
    const auto mars = env::mars_system_de440();
    const auto jup = env::jupiter_system_de440();
    const auto sun = env::sun_de440();

    // verify de440 earth distinct from preserved legacy phase 1 constant
    expect_near(earth.mu_m3_s2, 3.98600435507e14, 0.0, "de440 earth gm");
    expect_near(earth_p1.mu_m3_s2, warpcad::physics::earth_j2000().mu_m3_s2, 0.0, "legacy p1 preserved");
    expect_true(earth.mu_m3_s2 != earth_p1.mu_m3_s2, "de440 != legacy p1");
    expect_true(earth.gm_source == "JPL_DE440" && earth.radius_source == "WGS84",
                "earth separate gm and radius provenance");
    expect_true(mars.is_system_gm && jup.is_system_gm, "mars/jupiter marked system gm");
    sun.validate(); earth.validate(); moon.validate(); mars.validate(); jup.validate();

    // static provider enforces zero inertial velocity (dr/dt = v = 0)
    env::EphemerisProvenance static_prov;
    static_prov.source = "custom_static";
    static_prov.version = "v1";
    static_prov.native_time_scale = tm::TimeScale::Tdb;
    env::StaticEphemerisProvider sp(static_prov, {
        {"earth", {0.0, 0.0, 0.0}},
        {"moon", {384400000.0, 0.0, 0.0}},
    });
    const tm::TdbEpoch epoch = tm::utc_to_tdb(tm::make_utc(2026, 1, 1, 0, 0, 0.0));
    const auto q_moon = sp.query("moon", epoch);
    expect_true(q_moon.ok && q_moon.position_i_m.x == 384400000.0, "static moon query ok");
    expect_near(q_moon.velocity_i_m_s.norm(), 0.0, 0.0, "static moon zero velocity");
    expect_true(!sp.query("pluto", epoch).ok, "static unknown body fails closed");

    // malformed unnormalized query epochs rejected by both providers
    const tm::TdbEpoch bad_hi{{epoch.raw.day_index, 90000.0}};
    const tm::TdbEpoch bad_neg{{epoch.raw.day_index, -1.0}};
    const tm::TdbEpoch bad_nan{{epoch.raw.day_index, std::numeric_limits<double>::quiet_NaN()}};
    expect_true(!sp.query("moon", bad_hi).ok, "static rejects sod >= 86400");
    expect_true(!sp.query("moon", bad_neg).ok, "static rejects negative sod");
    expect_true(!sp.query("moon", bad_nan).ok, "static rejects nan sod");

    // analytical kepler provider (quarter period on circular orbit)
    const double r0 = 10000000.0;
    const double mu = earth.mu_m3_s2;
    const double t_period = 2.0 * warpcad::units::kPi * std::sqrt(r0 * r0 * r0 / mu);
    env::EphemerisProvenance kep_prov{"analytic_kepler_v1", "1.0", "", "F_I", tm::TimeScale::Tdb, "m, m/s", false};
    env::KeplerEphemerisProvider kp(kep_prov, {
        {"orbiter", {mu, r0, 0.0, 0.0, 0.0, 0.0, 0.0, epoch}},
    }, 10.0);

    const tm::TdbEpoch epoch_q = tm::TdbEpoch::from_split(epoch.raw.day_index, epoch.raw.seconds_of_day + 0.25 * t_period);
    const auto kq = kp.query("orbiter", epoch_q);
    expect_true(kq.ok, "kepler provider query ok");
    expect_near(kq.position_i_m.x, 0.0, 1e-6, "kepler provider x = 0 at t/4");
    expect_near(kq.position_i_m.y, r0, 1e-6, "kepler provider y = r0 at t/4");
    expect_true(!kp.query("orbiter", bad_hi).ok, "kepler rejects sod >= 86400");
    expect_true(!kp.query("orbiter", bad_neg).ok, "kepler rejects negative sod");
    expect_true(!kp.query("orbiter", bad_nan).ok, "kepler rejects nan sod");

    // out-of-coverage query fails closed
    const tm::TdbEpoch far_future{epoch.raw.day_index + 100, 0.0};
    expect_true(!kp.query("orbiter", far_future).ok, "kepler provider rejects out-of-window epoch");

    // bad provenance frame rejected
    bool threw_bad_prov = false;
    try {
        env::EphemerisProvenance bad{"s", "v", "", "WRONG_FRAME", tm::TimeScale::Tdb, "m, m/s", false};
        bad.validate();
    } catch (const std::domain_error&) {
        threw_bad_prov = true;
    }
    expect_true(threw_bad_prov, "reject mismatched ephemeris reference_frame");
}

} // namespace

int main() {
    test_vector_3d_time_scales_and_roundtrip();
    test_leap_second_history_and_continuity();
    test_celestial_catalog_and_ephemeris_providers();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_time_and_ephemeris\n";
    return EXIT_SUCCESS;
}
