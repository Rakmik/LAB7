#include "PolynomialEquation.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace poly {

PolynomialEquation::PolynomialEquation(const std::vector<double>& coeffs, double tol, int maxIter)
    : tol_(tol), maxIter_(maxIter) {
    validateCoefficients(coeffs.data(), coeffs.size());   // порожній набір, NaN/Inf
    validateSolverParams(tol, maxIter);                    // точність, кількість ітерацій
    const std::size_t m = normalizedSize(coeffs.data(), coeffs.size());
    if (m < 2) throw DegeneratePolynomialException(coeffs.size(), m, 1);
    coeffs_.assign(coeffs.begin(), coeffs.begin() + static_cast<std::ptrdiff_t>(m));
}

PolynomialEquation& PolynomialEquation::operator=(const PolynomialEquation& other) {
    if (this != &other) {
        PolynomialEquation temp(other);
        swap(temp);
    }
    return *this;
}

std::size_t PolynomialEquation::degree() const noexcept { return coeffs_.size() - 1; }
const std::vector<double>& PolynomialEquation::coefficients() const noexcept { return coeffs_; }
double PolynomialEquation::tolerance() const noexcept { return tol_; }
int PolynomialEquation::maxIterations() const noexcept { return maxIter_; }
const std::vector<double>& PolynomialEquation::roots() const noexcept { return roots_; }

double PolynomialEquation::root(std::size_t index) const {
    if (index >= roots_.size()) {
        throw std::out_of_range("Root index " + std::to_string(index) + " is out of range [0, " +
                                std::to_string(roots_.size()) + ")");
    }
    return roots_[index];
}

bool PolynomialEquation::checkInvariants() const noexcept {
    if (coeffs_.size() < 2) return false;                                        // I1
    for (double c : coeffs_) if (!std::isfinite(c)) return false;                // I2
    if (std::fabs(coeffs_.back()) <= kZeroCoeff) return false;
    if (!std::isfinite(tol_) || tol_ <= 0.0) return false;                       // I3
    if (maxIter_ < 1 || maxIter_ > kMaxIterLimit) return false;
    if (roots_.size() > degree()) return false;                                  // I4
    for (std::size_t i = 0; i < roots_.size(); ++i) {
        if (!std::isfinite(roots_[i])) return false;
        if (i > 0 && !(roots_[i - 1] < roots_[i])) return false;
        double acc = coeffs_.back();
        for (std::size_t k = coeffs_.size() - 1; k > 0; --k) acc = acc * roots_[i] + coeffs_[k - 1];
        if (!(std::fabs(acc) <= kRootResidual)) return false;
    }
    return true;
}

double PolynomialEquation::evaluate(double x) const {
    return poly::evaluate(coeffs_.data(), coeffs_.size(), x);
}

double PolynomialEquation::derivativeAt(double x) const {
    return poly::derivative(coeffs_.data(), coeffs_.size(), x);
}

double PolynomialEquation::newton(double x0) const {
    return newtonRoot(coeffs_.data(), coeffs_.size(), x0, tol_, maxIter_);
}

std::vector<double> PolynomialEquation::prepareRoots(std::vector<double> raw) const {
    for (double r : raw) {
        if (!(std::fabs(evaluate(r)) <= kRootResidual)) {
            throw ConvergenceException(r, maxIter_, r, std::fabs(evaluate(r)));
        }
    }
    std::sort(raw.begin(), raw.end());
    std::vector<double> unique;
    unique.reserve(raw.size());
    for (double r : raw) {
        if (unique.empty() || std::fabs(r - unique.back()) >= std::max(tol_ * 10.0, 1e-7)) {
            unique.push_back(r);
        }
    }
    if (unique.size() > degree()) {
        throw std::logic_error("More distinct roots than the polynomial degree");
    }
    return unique;
}

std::size_t PolynomialEquation::solveFromGuesses(const std::vector<double>& guesses) {
    if (guesses.empty()) throw std::invalid_argument("List of initial guesses is empty");
#ifdef POLY_INJECT_FAULT
    // НАВМИСНА ПОМИЛКА (негативний самоконтроль): старі корені стираються,
    // а нові записуються по одному ДО завершення всіх обчислень.
    roots_.clear();
    for (double g : guesses) roots_.push_back(newton(g));
    roots_ = prepareRoots(roots_);
    return roots_.size();
#else
    // Prepare: усі обчислення - у тимчасових змінних, roots_ не змінюється.
    std::vector<double> raw;
    raw.reserve(guesses.size());
    for (double g : guesses) raw.push_back(newton(g));
    std::vector<double> prepared = prepareRoots(std::move(raw));
    // Commit: обмін вмістом - noexcept.
    roots_.swap(prepared);
    return roots_.size();
#endif
}

std::size_t PolynomialEquation::solveInRange(double xMin, double xMax, double step) {
    std::vector<double> buffer(degree());
    const std::size_t count = findRoots(coeffs_.data(), coeffs_.size(), xMin, xMax, step, tol_,
                                        maxIter_, buffer.data(), buffer.size());
    buffer.resize(count);
    std::vector<double> prepared = prepareRoots(std::move(buffer));
    roots_.swap(prepared);
    return roots_.size();
}

void PolynomialEquation::setCoefficients(const std::vector<double>& coeffs) {
    PolynomialEquation temp(coeffs, tol_, maxIter_);  // усі перевірки; *this не змінюється
    swap(temp);                                       // нові коефіцієнти, порожні корені
}

void PolynomialEquation::setCoefficient(std::size_t index, double value) {
    if (index >= coeffs_.size()) {
        throw std::out_of_range("Coefficient index " + std::to_string(index) +
                                " is out of range [0, " + std::to_string(coeffs_.size()) + ")");
    }
    std::vector<double> next(coeffs_);
    next[index] = value;
    if (!std::isfinite(value)) throw InvalidCoefficientException(index, value);
    const std::size_t m = normalizedSize(next.data(), next.size());
    if (m < 2) throw DegeneratePolynomialException(next.size(), m, 1);
    next.resize(m);
    coeffs_.swap(next);   // noexcept
    roots_.clear();       // noexcept: старі корені не відповідають новому рівнянню
}

void PolynomialEquation::setTolerance(double tol) {
    validateSolverParams(tol, maxIter_);
    tol_ = tol;
}

void PolynomialEquation::setMaxIterations(int maxIter) {
    validateSolverParams(tol_, maxIter);
    maxIter_ = maxIter;
}

void PolynomialEquation::clearRoots() noexcept { roots_.clear(); }

void PolynomialEquation::swap(PolynomialEquation& other) noexcept {
    coeffs_.swap(other.coeffs_);
    std::swap(tol_, other.tol_);
    std::swap(maxIter_, other.maxIter_);
    roots_.swap(other.roots_);
}

} // namespace poly
