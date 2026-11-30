#include "PolySolver.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace poly {

namespace {

void requireFiniteX(double x, const char* what) {
    if (!std::isfinite(x)) {
        throw std::domain_error(std::string(what) + " must be finite, got " + std::to_string(x));
    }
}

void requireFiniteResult(double value, const char* operation) {
    if (!std::isfinite(value)) {
        throw std::overflow_error(std::string(operation) + ": result is not a finite number (overflow)");
    }
}

} // namespace

void validateCoefficients(const double* coeffs, std::size_t n) {
    if (n == 0) throw std::invalid_argument("Coefficient set is empty");
    if (coeffs == nullptr) throw std::invalid_argument("Coefficient array must not be null");
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(coeffs[i])) throw InvalidCoefficientException(i, coeffs[i]);
    }
}

void validateSolverParams(double tol, int maxIter) {
    if (!std::isfinite(tol) || tol <= 0.0) {
        throw std::invalid_argument("Tolerance must be a positive finite number, got " +
                                    std::to_string(tol));
    }
    if (maxIter <= 0 || maxIter > kMaxIterLimit) {
        throw std::invalid_argument("maxIter must be in [1, " + std::to_string(kMaxIterLimit) +
                                    "], got " + std::to_string(maxIter));
    }
}

std::size_t normalizedSize(const double* coeffs, std::size_t n) {
    while (n > 0 && std::fabs(coeffs[n - 1]) <= kZeroCoeff) --n;
    return n;
}

double evaluate(const double* coeffs, std::size_t n, double x) {
    validateCoefficients(coeffs, n);
    requireFiniteX(x, "Point x");
    double acc = coeffs[n - 1];
    for (std::size_t i = n - 1; i > 0; --i) acc = acc * x + coeffs[i - 1];
    requireFiniteResult(acc, "evaluate");
    return acc;
}

double derivative(const double* coeffs, std::size_t n, double x) {
    validateCoefficients(coeffs, n);
    requireFiniteX(x, "Point x");
    if (n <= 1) return 0.0;
    double acc = static_cast<double>(n - 1) * coeffs[n - 1];
    for (std::size_t i = n - 1; i > 1; --i) {
        acc = acc * x + static_cast<double>(i - 1) * coeffs[i - 1];
    }
    requireFiniteResult(acc, "derivative");
    return acc;
}

double newtonRoot(const double* coeffs, std::size_t n, double x0, double tol, int maxIter) {
    validateCoefficients(coeffs, n);
    validateSolverParams(tol, maxIter);
    requireFiniteX(x0, "Initial guess x0");
    const std::size_t m = normalizedSize(coeffs, n);
    if (m < 2) throw DegeneratePolynomialException(n, m, 1);

    double x = x0;
    double fx = 0.0;
    for (int iter = 0; iter < maxIter; ++iter) {
        fx = evaluate(coeffs, m, x);
        if (std::fabs(fx) <= tol) return x;
        const double dfx = derivative(coeffs, m, x);
        if (std::fabs(dfx) < kZeroDerivative) throw ZeroDerivativeException(x, iter, dfx);
        const double next = x - fx / dfx;
        if (!std::isfinite(next)) throw ConvergenceException(x0, iter + 1, x, std::fabs(fx));
        if (std::fabs(next - x) <= tol) return next;
        x = next;
    }
    throw ConvergenceException(x0, maxIter, x, std::fabs(fx));
}

std::size_t findRoots(const double* coeffs, std::size_t n,
                      double x_min, double x_max, double step,
                      double tol, int maxIter,
                      double* out_roots, std::size_t out_cap) {
    validateCoefficients(coeffs, n);
    validateSolverParams(tol, maxIter);
    if (out_roots == nullptr) throw std::invalid_argument("Output array must not be null");
    if (!std::isfinite(x_min) || !std::isfinite(x_max) || x_min > x_max) {
        throw std::invalid_argument("Invalid search interval [" + std::to_string(x_min) + ", " +
                                    std::to_string(x_max) + "]");
    }
    if (!std::isfinite(step) || step <= 0.0) {
        throw std::invalid_argument("Search step must be a positive finite number");
    }
    if ((x_max - x_min) / step > static_cast<double>(kMaxScanPoints)) {
        throw std::invalid_argument("Too many starting points: decrease the interval or increase step");
    }

    // Prepare: усі корені збираються у тимчасовому векторі.
    std::vector<double> found;
    const auto points = static_cast<std::size_t>(std::floor((x_max - x_min) / step)) + 1;
    for (std::size_t k = 0; k < points; ++k) {
        const double start = x_min + static_cast<double>(k) * step;
        double root = 0.0;
        try {
            root = newtonRoot(coeffs, n, start, tol, maxIter);
        } catch (const ZeroDerivativeException&) {
            continue; // невдала стартова точка - очікувана ситуація при скануванні
        } catch (const ConvergenceException&) {
            continue;
        }
        const bool dup = std::any_of(found.begin(), found.end(), [&](double r) {
            return std::fabs(r - root) < std::max(tol * 10.0, 1e-7);
        });
        if (!dup) found.push_back(root);
    }
    std::sort(found.begin(), found.end());
    if (found.size() > out_cap) {
        throw std::length_error("Output buffer is too small: capacity " + std::to_string(out_cap) +
                                ", roots found " + std::to_string(found.size()));
    }
    // Commit: копіювання double не генерує винятків.
    std::copy(found.begin(), found.end(), out_roots);
    return found.size();
}

} // namespace poly
