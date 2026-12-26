#ifndef RADIA_PIECEWISE_POLYNOMIAL_HPP
#define RADIA_PIECEWISE_POLYNOMIAL_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace radia {

class PiecewisePolynomial {
public:
    // Real inputs only. Bindings must reject complex coefficients.
    // NaN propagates through values and derivatives.
    // Each piece uses ascending coefficients in x - knots[i].
    // The last piece continues beyond the last breakpoint.
    PiecewisePolynomial(std::vector<double> knots,
                        std::vector<std::vector<double>> pieces)
        : knots_(std::move(knots)), pieces_(std::move(pieces)) {
        if (knots_.empty() || knots_.size() != pieces_.size())
            throw std::invalid_argument("one polynomial is required per breakpoint");
        for (std::size_t i = 0; i < knots_.size(); ++i)
            if (!std::isfinite(knots_[i]) || (i && knots_[i] <= knots_[i-1])
                || pieces_[i].empty())
                throw std::invalid_argument("invalid piecewise polynomial");
    }

    double Evaluate(double x, unsigned derivative = 0) const {
        if (std::isnan(x))
            return x;
        if (x < knots_.front())
            return 0.0;
        const auto i = std::upper_bound(knots_.begin(), knots_.end(), x)
                       - knots_.begin() - 1;
        const auto& coefficients = pieces_[i];
        if (std::isinf(x)) {
            // Only the highest nonzero term contributes to the limit.
            for (std::size_t degree = coefficients.size(); degree > derivative;) {
                --degree;
                const double coefficient = coefficients[degree];
                if (coefficient == 0.0)
                    continue;
                if (degree > derivative)
                    return std::copysign(x, coefficient);
                double value = coefficient;
                for (unsigned j = 0; j < derivative; ++j)
                    value *= degree - j;
                return value;
            }
            return 0.0;
        }
        double value = 0.0;
        for (std::size_t degree = coefficients.size(); degree > derivative;) {
            --degree;
            double factor = coefficients[degree];
            for (unsigned j = 0; j < derivative; ++j)
                factor *= degree - j;
            value = value * (x - knots_[i]) + factor;
        }
        return value;
    }

    template<class Pack>
    Pack EvaluateLanes(const Pack& x, unsigned derivative = 0) const {
        return Pack([&](int lane) { return Evaluate(x[lane], derivative); });
    }

    template<class Diff>
    Diff EvaluateDiff(const Diff& x, unsigned derivative = 0) const {
        auto result = x;
        result.Value() = EvaluateValue(x.Value(), derivative);
        result.DValue(0) = EvaluateValue(x.Value(), derivative + 1) * x.DValue(0);
        return result;
    }

    template<class Diff>
    Diff EvaluateDiff2(const Diff& x, unsigned derivative = 0) const {
        auto result = EvaluateDiff(x, derivative);
        result.DDValue(0, 0) =
            EvaluateValue(x.Value(), derivative + 2) * x.DValue(0) * x.DValue(0)
            + EvaluateValue(x.Value(), derivative + 1) * x.DDValue(0, 0);
        return result;
    }

private:
    double EvaluateValue(double x, unsigned derivative) const {
        return Evaluate(x, derivative);
    }

    template<class Pack>
    Pack EvaluateValue(const Pack& x, unsigned derivative) const {
        return EvaluateLanes(x, derivative);
    }

    std::vector<double> knots_;
    std::vector<std::vector<double>> pieces_;
};

} // namespace radia

#endif
