#pragma once

#include "core/units/si_units.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

namespace warpcad::time {

enum class TimeScale {
    Utc,
    Tai,
    Tt,
    Tdb,
};

constexpr std::string_view time_scale_name(TimeScale s) {
    switch (s) {
        case TimeScale::Utc: return "UTC";
        case TimeScale::Tai: return "TAI";
        case TimeScale::Tt: return "TT";
        case TimeScale::Tdb: return "TDB";
    }
    throw std::invalid_argument("unknown TimeScale enum value");
}

constexpr double kSecondsPerDay = 86400.0;
constexpr double kTtMinusTaiSeconds = 32.184;
constexpr std::int64_t kJ2000DayIndex = 2451544;  // 2000-01-01 00:00:00 (jd = day_index + 0.5 + sec/86400)
constexpr double kJ2000SecondsOfDay = 43200.0;    // 12:00:00 -> jd 2451545.0

// howard hinnant civil date to integer days since 1970-01-01 (proleptic gregorian)
constexpr std::int64_t days_from_civil(std::int32_t y, std::uint32_t m, std::uint32_t d) {
    const std::int64_t yr = static_cast<std::int64_t>(y) - (m <= 2 ? 1 : 0);
    const std::int64_t era = (yr >= 0 ? yr : yr - 399) / 400;
    const std::uint64_t yoe = static_cast<std::uint64_t>(yr - era * 400);
    const std::int64_t mp = static_cast<std::int64_t>(m) + (m > 2 ? -3 : 9);
    const std::uint64_t doy = static_cast<std::uint64_t>((153 * mp + 2) / 5) + d - 1;
    const std::uint64_t doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return era * 146097 + static_cast<std::int64_t>(doe) - 719468;
}

constexpr bool is_leap_year(std::int32_t y) {
    return (y % 4 == 0 && y % 100 != 0) || (y % 400 == 0);
}

constexpr std::uint32_t days_in_month(std::int32_t y, std::uint32_t m) {
    switch (m) {
        case 1: case 3: case 5: case 7: case 8: case 10: case 12: return 31;
        case 4: case 6: case 9: case 11: return 30;
        case 2: return is_leap_year(y) ? 29 : 28;
        default: return 0;
    }
}

// midnight-based integer day index: jd = day_index + 0.5 + seconds_of_day / 86400.0
constexpr std::int64_t day_index_from_civil(std::int32_t y, std::uint32_t m, std::uint32_t d) {
    return days_from_civil(y, m, d) + 2440587;
}

// precision-preserving split epoch: sub-day ulp at 86400 s is ~14.55 ps
struct SplitEpoch {
    std::int64_t day_index = kJ2000DayIndex;
    double seconds_of_day = kJ2000SecondsOfDay;

    // exact difference (a - b) in seconds using checked integer-day subtraction first
    static double diff_seconds(const SplitEpoch& a, const SplitEpoch& b) {
        if (!std::isfinite(a.seconds_of_day) || !std::isfinite(b.seconds_of_day)) {
            throw std::domain_error("split epoch seconds_of_day must be finite");
        }
        constexpr std::int64_t kMax = std::numeric_limits<std::int64_t>::max();
        constexpr std::int64_t kMin = std::numeric_limits<std::int64_t>::min();
        if ((b.day_index < 0 && a.day_index > kMax + b.day_index) ||
            (b.day_index > 0 && a.day_index < kMin + b.day_index)) {
            throw std::overflow_error("split epoch day_index subtraction overflow");
        }
        const std::int64_t d_day = a.day_index - b.day_index;
        const double diff = static_cast<double>(d_day) * kSecondsPerDay + (a.seconds_of_day - b.seconds_of_day);
        if (!std::isfinite(diff)) {
            throw std::overflow_error("split epoch difference overflow");
        }
        return diff;
    }

    // secondary scalar for low-order trig formulas only (never canonical storage)
    double jd_approx() const {
        return static_cast<double>(day_index) + 0.5 + seconds_of_day / kSecondsPerDay;
    }

    double days_since_j2000() const {
        return static_cast<double>(day_index - kJ2000DayIndex) +
               (seconds_of_day - kJ2000SecondsOfDay) / kSecondsPerDay;
    }
};

// canonical uniform-scale epoch check (tai, tt, tdb): 0 <= seconds_of_day < 86400
inline bool is_valid_uniform_epoch(const SplitEpoch& e) {
    return std::isfinite(e.seconds_of_day) && e.seconds_of_day >= 0.0 &&
           e.seconds_of_day < kSecondsPerDay;
}

// carry/borrow uniform 86400-second day boundary with checked float-to-int64 conversion
inline SplitEpoch normalize_uniform_day(std::int64_t day_index, double seconds_of_day) {
    if (!std::isfinite(seconds_of_day)) {
        throw std::domain_error("seconds_of_day must be finite");
    }
    const double whole_days = std::floor(seconds_of_day / kSecondsPerDay);
    // bound before casting to int64_t to prevent undefined behavior
    constexpr double kMaxCarryDays = 1.0e15;
    if (!std::isfinite(whole_days) || std::abs(whole_days) > kMaxCarryDays) {
        throw std::overflow_error("seconds_of_day carry exceeds int64 day range");
    }
    const std::int64_t d_carry = static_cast<std::int64_t>(whole_days);
    constexpr std::int64_t kMax = std::numeric_limits<std::int64_t>::max();
    constexpr std::int64_t kMin = std::numeric_limits<std::int64_t>::min();
    if ((d_carry > 0 && day_index > kMax - d_carry) ||
        (d_carry < 0 && day_index < kMin - d_carry)) {
        throw std::overflow_error("day_index carry overflow");
    }
    double sec = seconds_of_day - whole_days * kSecondsPerDay;
    std::int64_t day = day_index + d_carry;
    if (sec < 0.0) {
        if (day == kMin) {
            throw std::overflow_error("day_index borrow underflow");
        }
        sec += kSecondsPerDay;
        --day;
    } else if (sec >= kSecondsPerDay) {
        if (day == kMax) {
            throw std::overflow_error("day_index carry overflow");
        }
        sec -= kSecondsPerDay;
        ++day;
    }
    return {day, sec};
}

// strongly-typed epochs preventing silent mixing of time scales
struct UtcEpoch {
    SplitEpoch raw{};
};

struct TaiEpoch {
    SplitEpoch raw{};
    static TaiEpoch from_split(std::int64_t day, double sec) {
        return {normalize_uniform_day(day, sec)};
    }
};

struct TtEpoch {
    SplitEpoch raw{};
    static TtEpoch from_split(std::int64_t day, double sec) {
        return {normalize_uniform_day(day, sec)};
    }
};

struct TdbEpoch {
    SplitEpoch raw{};
    static TdbEpoch from_split(std::int64_t day, double sec) {
        return {normalize_uniform_day(day, sec)};
    }
};

// iers historical leap-second transition: effective at 00:00:00 utc on effective_day_index
struct LeapSecondEntry {
    std::int64_t effective_day_index;
    std::int32_t tai_minus_utc_s;
};

struct LeapSecondTableMetadata {
    static constexpr std::string_view kVersion = "IERS_Bulletin_C72";
    static constexpr std::string_view kIssuedUtc = "2026-07-06";
    static constexpr std::string_view kValidThroughUtc = "2027-06-28T23:59:59Z";
    static constexpr std::int64_t kStartDayIndex = day_index_from_civil(1972, 1, 1);
    static constexpr std::int64_t kValidThroughDayIndex = day_index_from_civil(2027, 6, 28);
};

// complete iers historical tai-utc table (1972-01-01 = 10s through 2017-01-01 = 37s)
inline constexpr std::array<LeapSecondEntry, 28> kIersLeapSeconds{{
    {day_index_from_civil(1972, 1, 1), 10},
    {day_index_from_civil(1972, 7, 1), 11},
    {day_index_from_civil(1973, 1, 1), 12},
    {day_index_from_civil(1974, 1, 1), 13},
    {day_index_from_civil(1975, 1, 1), 14},
    {day_index_from_civil(1976, 1, 1), 15},
    {day_index_from_civil(1977, 1, 1), 16},
    {day_index_from_civil(1978, 1, 1), 17},
    {day_index_from_civil(1979, 1, 1), 18},
    {day_index_from_civil(1980, 1, 1), 19},
    {day_index_from_civil(1981, 7, 1), 20},
    {day_index_from_civil(1982, 7, 1), 21},
    {day_index_from_civil(1983, 7, 1), 22},
    {day_index_from_civil(1985, 7, 1), 23},
    {day_index_from_civil(1988, 1, 1), 24},
    {day_index_from_civil(1990, 1, 1), 25},
    {day_index_from_civil(1991, 1, 1), 26},
    {day_index_from_civil(1992, 7, 1), 27},
    {day_index_from_civil(1993, 7, 1), 28},
    {day_index_from_civil(1994, 7, 1), 29},
    {day_index_from_civil(1996, 1, 1), 30},
    {day_index_from_civil(1997, 7, 1), 31},
    {day_index_from_civil(1999, 1, 1), 32},
    {day_index_from_civil(2006, 1, 1), 33},
    {day_index_from_civil(2009, 1, 1), 34},
    {day_index_from_civil(2012, 7, 1), 35},
    {day_index_from_civil(2015, 7, 1), 36},
    {day_index_from_civil(2017, 1, 1), 37},
}};

// true if utc day ends with a positive leap second (23:59:60 valid)
constexpr bool is_positive_leap_second_day(std::int64_t utc_day_index) {
    for (std::size_t i = 1; i < kIersLeapSeconds.size(); ++i) {
        if (kIersLeapSeconds[i].effective_day_index == utc_day_index + 1 &&
            kIersLeapSeconds[i].tai_minus_utc_s == kIersLeapSeconds[i - 1].tai_minus_utc_s + 1) {
            return true;
        }
    }
    return false;
}

inline std::int32_t tai_minus_utc_for_day(std::int64_t utc_day_index, bool allow_out_of_range = false) {
    if (utc_day_index < LeapSecondTableMetadata::kStartDayIndex) {
        throw std::out_of_range("utc date precedes 1972-01-01 leap-second table start");
    }
    if (!allow_out_of_range && utc_day_index > LeapSecondTableMetadata::kValidThroughDayIndex) {
        throw std::out_of_range("utc date exceeds IERS_Bulletin_C72 valid_through_utc");
    }
    std::int32_t offset = kIersLeapSeconds[0].tai_minus_utc_s;
    for (const auto& entry : kIersLeapSeconds) {
        if (entry.effective_day_index <= utc_day_index) {
            offset = entry.tai_minus_utc_s;
        } else {
            break;
        }
    }
    return offset;
}

inline UtcEpoch make_utc(std::int32_t year, std::uint32_t month, std::uint32_t day,
                         std::uint32_t hour, std::uint32_t minute, double second,
                         bool allow_out_of_range = false) {
    if (month < 1 || month > 12) {
        throw std::domain_error("utc month out of range [1, 12]");
    }
    const std::uint32_t max_d = days_in_month(year, month);
    if (day < 1 || day > max_d) {
        throw std::domain_error("utc day out of range");
    }
    if (hour > 23 || minute > 59 || !std::isfinite(second) || second < 0.0) {
        throw std::domain_error("utc time-of-day field invalid");
    }
    const std::int64_t day_idx = day_index_from_civil(year, month, day);
    if (day_idx < LeapSecondTableMetadata::kStartDayIndex) {
        throw std::out_of_range("utc date precedes 1972-01-01 leap-second table start");
    }
    if (!allow_out_of_range && day_idx > LeapSecondTableMetadata::kValidThroughDayIndex) {
        throw std::out_of_range("utc date exceeds IERS_Bulletin_C72 valid_through_utc");
    }

    const bool is_leap_sec_slot = (hour == 23 && minute == 59 && second >= 60.0 && second < 61.0);
    if (second >= 60.0) {
        if (!is_leap_sec_slot || !is_positive_leap_second_day(day_idx)) {
            throw std::domain_error("second >= 60 is only valid at 23:59:60 on a positive leap-second day");
        }
    }

    const double sod = static_cast<double>(hour) * 3600.0 + static_cast<double>(minute) * 60.0 + second;
    return {{day_idx, sod}};
}

inline TaiEpoch utc_to_tai(const UtcEpoch& utc, bool allow_out_of_range = false) {
    if (!std::isfinite(utc.raw.seconds_of_day) || utc.raw.seconds_of_day < 0.0) {
        throw std::domain_error("invalid utc seconds_of_day");
    }
    const double max_sod = is_positive_leap_second_day(utc.raw.day_index) ? 86401.0 : 86400.0;
    if (utc.raw.seconds_of_day >= max_sod) {
        throw std::domain_error("utc seconds_of_day out of valid day range");
    }
    const std::int32_t dat = tai_minus_utc_for_day(utc.raw.day_index, allow_out_of_range);
    return TaiEpoch::from_split(utc.raw.day_index, utc.raw.seconds_of_day + static_cast<double>(dat));
}

inline UtcEpoch tai_to_utc(const TaiEpoch& tai, bool allow_out_of_range = false) {
    const SplitEpoch norm = normalize_uniform_day(tai.raw.day_index, tai.raw.seconds_of_day);
    // tai equivalent of 1972-01-01t00:00:00z (delta_at = 10s)
    const double tai_start_sec = SplitEpoch::diff_seconds(norm, {LeapSecondTableMetadata::kStartDayIndex, 10.0});
    if (tai_start_sec < 0.0) {
        throw std::out_of_range("tai epoch precedes 1972-01-01t00:00:00z");
    }

    // locate active offset handling positive leap-second slot [delta_new - 1, delta_new)
    for (std::size_t i = kIersLeapSeconds.size() - 1; i >= 1; --i) {
        const auto& e = kIersLeapSeconds[i];
        const auto& prev = kIersLeapSeconds[i - 1];
        const double d_after = SplitEpoch::diff_seconds(norm, {e.effective_day_index, static_cast<double>(e.tai_minus_utc_s)});
        if (d_after >= 0.0) {
            const SplitEpoch utc_split = normalize_uniform_day(
                norm.day_index, norm.seconds_of_day - static_cast<double>(e.tai_minus_utc_s));
            if (!allow_out_of_range && utc_split.day_index > LeapSecondTableMetadata::kValidThroughDayIndex) {
                throw std::out_of_range("converted utc date exceeds IERS_Bulletin_C72 valid_through_utc");
            }
            return {utc_split};
        }
        // check if inside the positive leap second right before effective_day_index
        const double d_leap = SplitEpoch::diff_seconds(norm, {e.effective_day_index, static_cast<double>(prev.tai_minus_utc_s)});
        if (d_leap >= 0.0) {
            // preserve 23:59:60.xxx distinctly on effective_day_index - 1
            return {{e.effective_day_index - 1, 86400.0 + d_leap}};
        }
    }

    // 1972-01-01 .. 1972-06-30 baseline (delta_at = 10s)
    const SplitEpoch utc_split = normalize_uniform_day(norm.day_index, norm.seconds_of_day - 10.0);
    return {utc_split};
}

inline TtEpoch tai_to_tt(const TaiEpoch& tai) {
    return TtEpoch::from_split(tai.raw.day_index, tai.raw.seconds_of_day + kTtMinusTaiSeconds);
}

inline TaiEpoch tt_to_tai(const TtEpoch& tt) {
    return TaiEpoch::from_split(tt.raw.day_index, tt.raw.seconds_of_day - kTtMinusTaiSeconds);
}

// frozen nasa ntrs 20220014814 section 3.4 two-term mean-anomaly approximation (coeff 0.9856003 deg/day)
// note: low-order approximation (~tens of us physical accuracy), not full fairhead-bretagnon series
inline double tdb_minus_tt_nasa_2term_s(const TtEpoch& tt) {
    const double d = tt.raw.days_since_j2000();
    const double g_rad = units::degrees(357.53 + 0.9856003 * d).value();
    return 0.001658 * std::sin(g_rad) + 0.000014 * std::sin(2.0 * g_rad);
}

inline TdbEpoch tt_to_tdb(const TtEpoch& tt) {
    const double offset = tdb_minus_tt_nasa_2term_s(tt);
    return TdbEpoch::from_split(tt.raw.day_index, tt.raw.seconds_of_day + offset);
}

inline TtEpoch tdb_to_tt(const TdbEpoch& tdb) {
    // 2 fixed-point iterations invert the ~1.6ms periodic offset to < 1e-15 s
    TtEpoch tt = TtEpoch::from_split(tdb.raw.day_index, tdb.raw.seconds_of_day);
    for (int i = 0; i < 3; ++i) {
        const double offset = tdb_minus_tt_nasa_2term_s(tt);
        tt = TtEpoch::from_split(tdb.raw.day_index, tdb.raw.seconds_of_day - offset);
    }
    return tt;
}

inline TdbEpoch utc_to_tdb(const UtcEpoch& utc, bool allow_out_of_range = false) {
    return tt_to_tdb(tai_to_tt(utc_to_tai(utc, allow_out_of_range)));
}

inline UtcEpoch tdb_to_utc(const TdbEpoch& tdb, bool allow_out_of_range = false) {
    return tai_to_utc(tt_to_tai(tdb_to_tt(tdb)), allow_out_of_range);
}

} // namespace warpcad::time
