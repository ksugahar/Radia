#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

namespace rad_hdiv {

struct EnvelopePolynomial {
    const double* knots;
    const double* coefficients;
    int intervals;
    int powers;
    int width;

    void Evaluate(double x, double* values, double* first, double* second) const {
        const int interval = std::clamp(
            int(std::upper_bound(knots, knots + intervals + 1, x) - knots) - 1,
            0, intervals - 1);
        const double offset = x - knots[interval];
        const double* row = coefficients + interval * powers * width;
        for (int j = 0; j < width; ++j) {
            double value = row[j], derivative = 0.0, curvature = 0.0;
            for (int p = 1; p < powers; ++p) {
                curvature = curvature * offset + 2.0 * derivative;
                derivative = derivative * offset + value;
                value = value * offset + row[p * width + j];
            }
            values[j] = value;
            if (first) first[j] = derivative;
            if (second) second[j] = curvature;
        }
    }
};

inline void EvaluateEnvelopeStop(
    int dim, int branches, const double* radii, const double* weights,
    const double* beta, double bs, const EnvelopePolynomial& envelope,
    const EnvelopePolynomial& spline, const EnvelopePolynomial& integral,
    int grid_size, const double* grid, const double* primitive,
    const double* b, const double* state, double r_tol, double q_tol,
    double* field, double* energy, double* tangent, double* next)
{
    const int p_count = spline.width, m_count = envelope.width;
    const double cap = 1.0 - 1e-9;
    double q2 = 0.0;
    for (int i = 0; i < dim; ++i) q2 += b[i] * b[i];
    const double q = std::sqrt(q2);
    std::vector<double> t(dim);
    if (next) std::copy_n(b, dim, next + branches * dim);
    if (field) std::fill_n(field, dim, 0.0);
    if (tangent) std::fill_n(tangent, dim * dim, 0.0);
    if (energy) *energy = 0.0;

    std::vector<double> ps(m_count), dp(m_count), dd(m_count);
    std::vector<double> iv(p_count), di(p_count), ii(p_count), bhat(dim);
    double c = 0.0, dcdq = 0.0;
    if (!next) {
        envelope.Evaluate(std::min(q, bs), ps.data(), dp.data(),
                          tangent ? dd.data() : nullptr);
        for (int i = 0; i < dim; ++i) bhat[i] = q > q_tol ? b[i] / q : 0.0;
        const double z = std::min(q / bs, cap);
        spline.Evaluate(z, iv.data(), tangent ? di.data() : nullptr, nullptr);
        if (energy) integral.Evaluate(z, ii.data(), nullptr, nullptr);
        for (int p = 0; p < p_count; ++p) {
            c += beta[p] * iv[p];
            if (tangent && q / bs <= cap) dcdq += beta[p] * di[p] / bs;
            if (energy) *energy += beta[p] * bs * ii[p];
        }
        if (energy) *energy += std::max(0.0, q - bs * cap) * c;
    }

    for (int k = 0; k < branches; ++k) {
        double norm2 = 0.0;
        for (int i = 0; i < dim; ++i) {
            t[i] = state[k * dim + i] + (b[i] - state[branches * dim + i]);
            norm2 += t[i] * t[i];
        }
        const double norm = std::sqrt(norm2), eta = radii[k];
        const bool projected = norm > eta;
        const double r = std::min(norm, eta), scale = projected ? eta / norm : 1.0;
        if (next) {
            for (int i = 0; i < dim; ++i) next[k * dim + i] = t[i] * scale;
            continue;
        }
        const double z = r / eta;
        if (field || tangent)
            spline.Evaluate(std::min(z, cap), iv.data(), tangent ? di.data() : nullptr, nullptr);
        const int cell = std::clamp(int(std::lower_bound(grid, grid + grid_size, z) - grid) - 1,
                                    0, grid_size - 2);
        const double width = grid[cell + 1] - grid[cell];
        double g = 0.0, dgdr = 0.0, dgdq = 0.0, cpr = 0.0;
        for (int p = 0; p < p_count; ++p) {
            const double* w = weights + (k * p_count + p) * m_count;
            double gp = 0.0, gq = 0.0, gqq = 0.0;
            for (int m = 0; m < m_count; ++m) {
                gp += w[m] * ps[m];
                if (field || tangent) gq += w[m] * dp[m];
                if (tangent) gqq += w[m] * dd[m];
            }
            const double lo = primitive[cell * p_count + p];
            const double hi = primitive[(cell + 1) * p_count + p];
            const double slope = (hi - lo) / width;
            const double ip = z == grid[cell + 1] ? hi : lo + slope * (z - grid[cell]);
            if (energy) *energy += ip * eta * gp;
            if (field || tangent) {
                g += iv[p] * gp;
                c += ip * eta * gq;
            }
            if (tangent) {
                dgdr += di[p] * gp / eta;
                dgdq += iv[p] * gq;
                cpr += slope * gq;
                dcdq += ip * eta * gqq;
            }
        }
        const bool active = r > r_tol;
        for (double& component : t) component = active ? component * scale / r : 0.0;
        if (field)
            for (int i = 0; i < dim; ++i) field[i] += g * t[i];
        if (tangent) {
            const double a1 = !projected && active ? dgdr : 0.0;
            const double a2 = active ? g / norm : 0.0;
            const double iso = !projected && !active ? dgdr : 0.0;
            for (int i = 0; i < dim; ++i) {
                tangent[i * dim + i] += a2 + iso;
                for (int j = 0; j < dim; ++j) {
                    tangent[i * dim + j] += (a1 - a2) * t[i] * t[j]
                        + dgdq * t[i] * bhat[j]
                        + (!projected ? cpr * bhat[i] * t[j] : 0.0);
                }
            }
        }
    }
    if (field)
        for (int i = 0; i < dim; ++i) field[i] += c * bhat[i];
    if (tangent) {
        const double transverse = q > q_tol ? c / q : dcdq;
        for (int i = 0; i < dim; ++i) {
            tangent[i * dim + i] += transverse;
            for (int j = 0; j < dim; ++j)
                tangent[i * dim + j] += (dcdq - transverse) * bhat[i] * bhat[j];
        }
    }
}

}  // namespace rad_hdiv
