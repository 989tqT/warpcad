#pragma once

#include "core/math/vec3.hpp"

#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace warpcad::math {

// row-major 3x3 matrix in float64
struct Mat3 {
    std::array<std::array<double, 3>, 3> m{{
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0},
    }};

    static constexpr Mat3 zero() { return Mat3{}; }

    static constexpr Mat3 identity() {
        Mat3 r;
        r.m[0][0] = 1.0;
        r.m[1][1] = 1.0;
        r.m[2][2] = 1.0;
        return r;
    }

    static constexpr Mat3 diagonal(double d0, double d1, double d2) {
        Mat3 r;
        r.m[0][0] = d0;
        r.m[1][1] = d1;
        r.m[2][2] = d2;
        return r;
    }

    constexpr double operator()(std::size_t r, std::size_t c) const { return m[r][c]; }
    constexpr double& operator()(std::size_t r, std::size_t c) { return m[r][c]; }

    constexpr Mat3 operator+(const Mat3& b) const {
        Mat3 out;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                out.m[i][j] = m[i][j] + b.m[i][j];
            }
        }
        return out;
    }

    constexpr Mat3 operator-(const Mat3& b) const {
        Mat3 out;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                out.m[i][j] = m[i][j] - b.m[i][j];
            }
        }
        return out;
    }

    constexpr Mat3 operator*(double s) const {
        Mat3 out;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                out.m[i][j] = m[i][j] * s;
            }
        }
        return out;
    }

    constexpr Vec3 operator*(const Vec3& v) const {
        return {
            m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
            m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
            m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z,
        };
    }

    constexpr Mat3 operator*(const Mat3& b) const {
        Mat3 out;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                double sum = 0.0;
                for (std::size_t k = 0; k < 3; ++k) {
                    sum += m[i][k] * b.m[k][j];
                }
                out.m[i][j] = sum;
            }
        }
        return out;
    }

    constexpr Mat3 transpose() const {
        Mat3 out;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                out.m[i][j] = m[j][i];
            }
        }
        return out;
    }

    constexpr double trace() const { return m[0][0] + m[1][1] + m[2][2]; }

    constexpr double determinant() const {
        return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
               m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
               m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    }

    Mat3 inverse(double min_det = 1e-15) const {
        const double det = determinant();
        if (!std::isfinite(det) || std::abs(det) < min_det) {
            throw std::domain_error("matrix is singular or non-finite");
        }
        const double inv_det = 1.0 / det;
        Mat3 r;
        r.m[0][0] = (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv_det;
        r.m[0][1] = (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv_det;
        r.m[0][2] = (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv_det;
        r.m[1][0] = (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv_det;
        r.m[1][1] = (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv_det;
        r.m[1][2] = (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv_det;
        r.m[2][0] = (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv_det;
        r.m[2][1] = (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv_det;
        r.m[2][2] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv_det;
        return r;
    }

    bool is_finite() const {
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                if (!std::isfinite(m[i][j])) {
                    return false;
                }
            }
        }
        return true;
    }

    double max_abs_entry() const {
        double best = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                const double v = std::abs(m[i][j]);
                if (v > best) {
                    best = v;
                }
            }
        }
        return best;
    }

    double frobenius_norm() const {
        const double scale = max_abs_entry();
        if (scale == 0.0 || !std::isfinite(scale)) {
            return scale;
        }
        double sum = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                const double s = m[i][j] / scale;
                sum += s * s;
            }
        }
        return scale * std::sqrt(sum);
    }

    bool is_symmetric(double abs_tol = 0.0, double rel_tol = 1e-10) const {
        if (!is_finite()) {
            return false;
        }
        const double tol = abs_tol + rel_tol * max_abs_entry();
        return std::abs(m[0][1] - m[1][0]) <= tol &&
               std::abs(m[0][2] - m[2][0]) <= tol &&
               std::abs(m[1][2] - m[2][1]) <= tol;
    }

    static constexpr Mat3 outer(const Vec3& a, const Vec3& b) {
        Mat3 r;
        r.m[0][0] = a.x * b.x;
        r.m[0][1] = a.x * b.y;
        r.m[0][2] = a.x * b.z;
        r.m[1][0] = a.y * b.x;
        r.m[1][1] = a.y * b.y;
        r.m[1][2] = a.y * b.z;
        r.m[2][0] = a.z * b.x;
        r.m[2][1] = a.z * b.y;
        r.m[2][2] = a.z * b.z;
        return r;
    }

    // scale-normalized jacobi eigenvalue solver for symmetric 3x3 matrix
    std::array<double, 3> symmetric_eigenvalues(double sym_abs_tol = 0.0,
                                                double sym_rel_tol = 1e-10) const {
        if (!is_finite() || !is_symmetric(sym_abs_tol, sym_rel_tol)) {
            throw std::domain_error("matrix must be finite and symmetric");
        }
        const double scale = max_abs_entry();
        if (scale == 0.0) {
            return {0.0, 0.0, 0.0};
        }

        // normalize working copy to o(1) for numerical stability across scales
        Mat3 a;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                a.m[i][j] = m[i][j] / scale;
            }
        }
        a.m[1][0] = a.m[0][1] = 0.5 * (a.m[0][1] + a.m[1][0]);
        a.m[2][0] = a.m[0][2] = 0.5 * (a.m[0][2] + a.m[2][0]);
        a.m[2][1] = a.m[1][2] = 0.5 * (a.m[1][2] + a.m[2][1]);

        bool converged = false;
        constexpr int kMaxIter = 64;
        for (int iter = 0; iter < kMaxIter; ++iter) {
            std::size_t p = 0;
            std::size_t q = 1;
            double max_off = std::abs(a.m[0][1]);
            if (std::abs(a.m[0][2]) > max_off) {
                p = 0;
                q = 2;
                max_off = std::abs(a.m[0][2]);
            }
            if (std::abs(a.m[1][2]) > max_off) {
                p = 1;
                q = 2;
                max_off = std::abs(a.m[1][2]);
            }
            if (max_off <= 1e-15) {
                converged = true;
                break;
            }
            const double app = a.m[p][p];
            const double aqq = a.m[q][q];
            const double apq = a.m[p][q];
            const double phi = 0.5 * std::atan2(2.0 * apq, aqq - app);
            const double c = std::cos(phi);
            const double s = std::sin(phi);

            const std::size_t r = 3 - p - q;
            const double arp = a.m[r][p];
            const double arq = a.m[r][q];

            a.m[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
            a.m[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
            a.m[p][q] = 0.0;
            a.m[q][p] = 0.0;
            a.m[r][p] = a.m[p][r] = c * arp - s * arq;
            a.m[r][q] = a.m[q][r] = s * arp + c * arq;
        }

        if (!converged) {
            throw std::runtime_error("jacobi eigenvalue solver failed to converge");
        }

        // verify trace invariant on scaled matrix before rescaling
        const double scaled_trace = trace() / scale;
        const double eig_trace = a.m[0][0] + a.m[1][1] + a.m[2][2];
        if (!std::isfinite(eig_trace) || std::abs(eig_trace - scaled_trace) > 1e-11) {
            throw std::runtime_error("jacobi eigenvalue solver failed trace residual check");
        }

        std::array<double, 3> vals{a.m[0][0] * scale, a.m[1][1] * scale, a.m[2][2] * scale};
        if (!std::isfinite(vals[0]) || !std::isfinite(vals[1]) || !std::isfinite(vals[2])) {
            throw std::overflow_error("jacobi eigenvalue solver produced non-finite result");
        }
        // sort ascending with 3 compare-swaps
        if (vals[0] > vals[1]) std::swap(vals[0], vals[1]);
        if (vals[1] > vals[2]) std::swap(vals[1], vals[2]);
        if (vals[0] > vals[1]) std::swap(vals[0], vals[1]);
        return vals;
    }
};

} // namespace warpcad::math
