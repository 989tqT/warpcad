#pragma once

#include <cmath>
#include <stdexcept>

namespace warpcad::units {

constexpr double kStandardGravity = 9.80665;
constexpr double kPi = 3.14159265358979323846;
constexpr double kAstronomicalUnitM = 149597870700.0;

// compile-time si dimension tag preventing unit mixing
template <typename Tag>
class Quantity {
public:
    constexpr explicit Quantity(double si_value = 0.0) : value_(si_value) {}

    constexpr double value() const { return value_; }

    constexpr Quantity operator+(Quantity r) const { return Quantity(value_ + r.value_); }
    constexpr Quantity operator-(Quantity r) const { return Quantity(value_ - r.value_); }
    constexpr Quantity operator-() const { return Quantity(-value_); }
    constexpr Quantity operator*(double s) const { return Quantity(value_ * s); }
    constexpr Quantity operator/(double s) const { return Quantity(value_ / s); }

    constexpr bool operator==(Quantity r) const { return value_ == r.value_; }
    constexpr bool operator<(Quantity r) const { return value_ < r.value_; }
    constexpr bool operator>(Quantity r) const { return value_ > r.value_; }
    constexpr bool operator<=(Quantity r) const { return value_ <= r.value_; }
    constexpr bool operator>=(Quantity r) const { return value_ >= r.value_; }

private:
    double value_;
};

template <typename Tag>
constexpr Quantity<Tag> operator*(double s, Quantity<Tag> q) {
    return q * s;
}

struct LengthTag {};
struct MassTag {};
struct TimeTag {};
struct VelocityTag {};
struct AccelerationTag {};
struct ForceTag {};
struct TorqueTag {};
struct AngleTag {};
struct TemperatureTag {};

using Length = Quantity<LengthTag>;
using Mass = Quantity<MassTag>;
using Time = Quantity<TimeTag>;
using Velocity = Quantity<VelocityTag>;
using Acceleration = Quantity<AccelerationTag>;
using Force = Quantity<ForceTag>;
using Torque = Quantity<TorqueTag>;
using Angle = Quantity<AngleTag>;
using Temperature = Quantity<TemperatureTag>;

constexpr Length meters(double v) { return Length(v); }
constexpr Length kilometers(double v) { return Length(v * 1000.0); }
constexpr Length astronomical_units(double v) { return Length(v * kAstronomicalUnitM); }
constexpr double to_kilometers(Length l) { return l.value() / 1000.0; }
constexpr double to_au(Length l) { return l.value() / kAstronomicalUnitM; }

constexpr Mass kilograms(double v) { return Mass(v); }
constexpr Time seconds(double v) { return Time(v); }
constexpr Velocity meters_per_second(double v) { return Velocity(v); }
constexpr Acceleration meters_per_second_sq(double v) { return Acceleration(v); }
constexpr Force newtons(double v) { return Force(v); }
constexpr Force kilonewtons(double v) { return Force(v * 1000.0); }
constexpr Torque newton_meters(double v) { return Torque(v); }
constexpr Angle radians(double v) { return Angle(v); }
constexpr Angle degrees(double v) { return Angle(v * (kPi / 180.0)); }
constexpr double to_degrees(Angle a) { return a.value() * (180.0 / kPi); }
constexpr Temperature kelvin(double v) { return Temperature(v); }

inline Temperature celsius_to_kelvin(double c) {
    const double k = c + 273.15;
    if (!std::isfinite(k) || k < 0.0) {
        throw std::domain_error("temperature below absolute zero or non-finite");
    }
    return Temperature(k);
}

// dimensional helper operators
constexpr Velocity operator/(Length l, Time t) { return Velocity(l.value() / t.value()); }
constexpr Acceleration operator/(Velocity v, Time t) { return Acceleration(v.value() / t.value()); }
constexpr Force operator*(Mass m, Acceleration a) { return Force(m.value() * a.value()); }
constexpr Torque operator*(Force f, Length lever) { return Torque(f.value() * lever.value()); }

} // namespace warpcad::units
