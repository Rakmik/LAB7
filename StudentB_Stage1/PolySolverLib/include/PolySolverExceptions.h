#pragma once
// Власна ієрархія винятків бібліотеки PolySolver (ЛР №7, варіант 22).
//
//   std::runtime_error
//     └── PolynomialException                 базовий клас усіх винятків бібліотеки
//           ├── InvalidCoefficientException    NaN/Inf у коефіцієнті
//           ├── DegeneratePolynomialException  нульовий старший коефіцієнт після нормалізації степеня
//           ├── ZeroDerivativeException        P'(x) = 0 у методі Ньютона
//           └── ConvergenceException           метод Ньютона не збігся за maxIter ітерацій
//
// Стандартні винятки:
//   std::invalid_argument - nullptr / порожній набір, недопустима точність tol, maxIter,
//                           некоректний відрізок пошуку або крок;
//   std::domain_error     - точка x (або початкове наближення) є NaN/Inf;
//   std::overflow_error   - значення полінома/похідної не є скінченним (переповнення);
//   std::out_of_range     - некоректний індекс коефіцієнта або кореня;
//   std::length_error     - вихідний буфер замалий для знайдених коренів.

#include <cstddef>
#include <stdexcept>
#include <string>

namespace poly {

class PolynomialException : public std::runtime_error {
public:
    explicit PolynomialException(const std::string& message) : std::runtime_error(message) {}
};

// Коефіцієнт coeffs[index] не є скінченним числом.
class InvalidCoefficientException : public PolynomialException {
public:
    InvalidCoefficientException(std::size_t index, double value)
        : PolynomialException("Invalid coefficient: coeffs[" + std::to_string(index) + "] = " +
                              std::to_string(value) + " (must be finite)"),
          index_(index), value_(value) {}

    std::size_t index() const noexcept { return index_; }
    double value() const noexcept { return value_; }

private:
    std::size_t index_;
    double value_;
};

// Після відкидання нульових старших коефіцієнтів степінь менший за потрібний.
class DegeneratePolynomialException : public PolynomialException {
public:
    DegeneratePolynomialException(std::size_t originalSize, std::size_t effectiveSize,
                                  std::size_t requiredDegree)
        : PolynomialException("Degenerate polynomial: leading coefficient is zero after degree "
                              "normalization (" + std::to_string(originalSize) +
                              " coefficients -> " + std::to_string(effectiveSize) +
                              ", required degree >= " + std::to_string(requiredDegree) + ")"),
          originalSize_(originalSize), effectiveSize_(effectiveSize),
          requiredDegree_(requiredDegree) {}

    std::size_t originalSize() const noexcept { return originalSize_; }
    std::size_t effectiveSize() const noexcept { return effectiveSize_; }
    std::size_t requiredDegree() const noexcept { return requiredDegree_; }

private:
    std::size_t originalSize_;
    std::size_t effectiveSize_;
    std::size_t requiredDegree_;
};

// Похідна в поточній точці методу Ньютона дорівнює нулю.
class ZeroDerivativeException : public PolynomialException {
public:
    ZeroDerivativeException(double x, int iteration, double derivative)
        : PolynomialException("Zero derivative in Newton method at x = " + std::to_string(x) +
                              " (iteration " + std::to_string(iteration) + ")"),
          x_(x), iteration_(iteration), derivative_(derivative) {}

    double x() const noexcept { return x_; }
    int iteration() const noexcept { return iteration_; }
    double derivative() const noexcept { return derivative_; }

private:
    double x_;
    int iteration_;
    double derivative_;
};

// Метод Ньютона не досяг заданої точності.
class ConvergenceException : public PolynomialException {
public:
    ConvergenceException(double x0, int iterations, double lastX, double residual)
        : PolynomialException("Newton method did not converge from x0 = " + std::to_string(x0) +
                              " in " + std::to_string(iterations) + " iterations (last x = " +
                              std::to_string(lastX) + ", |P(x)| = " + std::to_string(residual) +
                              ")"),
          x0_(x0), iterations_(iterations), lastX_(lastX), residual_(residual) {}

    double x0() const noexcept { return x0_; }
    int iterations() const noexcept { return iterations_; }
    double lastX() const noexcept { return lastX_; }
    double residual() const noexcept { return residual_; }

private:
    double x0_;
    int iterations_;
    double lastX_;
    double residual_;
};

} // namespace poly
