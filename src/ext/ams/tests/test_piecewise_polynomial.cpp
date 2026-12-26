#include "piecewise_polynomial.hpp"
#include <limits>
#include <stdexcept>
#include <array>

struct Pack {
    std::array<double, 2> lanes;
    template<class F> explicit Pack(F f) : lanes{f(0), f(1)} {}
    double operator[](int lane) const { return lanes[lane]; }
};

struct Diff {
    double value, first, second;
    double Value() const { return value; }
    double DValue(int) const { return first; }
    double DDValue(int, int) const { return second; }
    double& Value() { return value; }
    double& DValue(int) { return first; }
    double& DDValue(int, int) { return second; }
};

void check(bool passed) {
    if (!passed) throw std::runtime_error("piecewise polynomial check failed");
}

int main() {
    const radia::PiecewisePolynomial law({0, 2}, {{1, 2, 3}, {17, 4, 0}});
    check(law.Evaluate(-1) == 0);
    check(law.Evaluate(1) == 6);
    check(law.Evaluate(2) == 17);
    check(law.Evaluate(4) == 25);
    check(law.Evaluate(1, 1) == 8);
    check(law.Evaluate(1, 2) == 6);
    check(law.Evaluate(2, 1) == 4);
    const double infinity = std::numeric_limits<double>::infinity();
    check(law.Evaluate(infinity) == infinity);
    check(law.Evaluate(infinity, 1) == 4);
    check(law.Evaluate(infinity, 2) == 0);
    for (unsigned order = 0; order <= 2; ++order) {
        check(law.Evaluate(-0.125, order) == 0);
        check(std::isnan(law.Evaluate(std::numeric_limits<double>::quiet_NaN(), order)));
        const double left[] = {15.296875, 13.25, 6};
        const double right[] = {17.5, 4, 0};
        const double at[] = {17, 4, 0};
        check(law.Evaluate(1.875, order) == left[order]);
        check(law.Evaluate(2, order) == at[order]);
        check(law.Evaluate(2.125, order) == right[order]);
    }
    std::vector<double> knots;
    std::vector<std::vector<double>> pieces;
    for (int i = 0; i < 2000; ++i) {
        knots.push_back(i);
        pieces.push_back({double(i), 2., -3., 4.});
    }
    const radia::PiecewisePolynomial large(knots, pieces);
    for (double x = 0; x <= 2001; x += 0.25) {
        std::size_t piece = 0;
        while (piece + 1 < knots.size() && x >= knots[piece + 1]) ++piece;
        const double dx = x - knots[piece];
        check(large.Evaluate(x) == knots[piece] + 2*dx - 3*dx*dx + 4*dx*dx*dx);
        check(large.Evaluate(x, 1) == 2 - 6*dx + 12*dx*dx);
        check(large.Evaluate(x, 2) == -6 + 24*dx);
    }
    const auto values = law.EvaluateLanes(Pack([](int lane) { return 1.0 + lane; }));
    check(values[0] == 6 && values[1] == 17);
    const auto derivatives = law.EvaluateDiff2(Diff{1, 3, 5});
    check(derivatives.value == 6 && derivatives.first == 24 && derivatives.second == 94);
}
