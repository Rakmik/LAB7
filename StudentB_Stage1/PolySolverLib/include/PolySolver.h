#pragma once
// Бібліотека PolySolver (ЛР №4), модернізована в ЛР №7:
// замість повернення NaN / кодів -1, -2 функції генерують винятки
// (див. PolySolverExceptions.h).
//
// Поліном: P(x) = coeffs[0] + coeffs[1]*x + ... + coeffs[n-1]*x^(n-1)

#include <cstddef>

#include "PolySolverExceptions.h"

namespace poly {

// Обмеження та пороги.
inline constexpr double kZeroCoeff = 1e-14;       // |c| <= kZeroCoeff вважається нулем при нормалізації
inline constexpr double kZeroDerivative = 1e-14;  // |P'(x)| < kZeroDerivative - нульова похідна
inline constexpr int kMaxIterLimit = 100000;      // верхня межа кількості ітерацій
inline constexpr std::size_t kMaxScanPoints = 1000000; // обмеження кількості стартових точок

// Перевіряє коефіцієнти (нижній рівень ланцюжка викликів):
//   nullptr або n == 0          -> std::invalid_argument;
//   coeffs[i] = NaN/Inf          -> InvalidCoefficientException.
void validateCoefficients(const double* coeffs, std::size_t n);

// Перевіряє параметри методу Ньютона:
//   tol <= 0 або не скінченне    -> std::invalid_argument;
//   maxIter <= 0 або > kMaxIterLimit -> std::invalid_argument.
void validateSolverParams(double tol, int maxIter);

// Нормалізація степеня: кількість коефіцієнтів без нульових старших (може бути 0 - нульовий поліном).
std::size_t normalizedSize(const double* coeffs, std::size_t n);

// Значення полінома P(x) (схема Горнера).
// x = NaN/Inf -> std::domain_error; нескінченний результат -> std::overflow_error.
double evaluate(const double* coeffs, std::size_t n, double x);

// Значення похідної P'(x). Ті самі винятки, що й evaluate().
double derivative(const double* coeffs, std::size_t n, double x);

// Один корінь методом Ньютона зі стартового наближення x0.
// Додатково: степінь < 1 після нормалізації -> DegeneratePolynomialException;
//            P'(x) = 0 -> ZeroDerivativeException; немає збіжності -> ConvergenceException.
double newtonRoot(const double* coeffs, std::size_t n, double x0, double tol, int maxIter);

// Дійсні корені на [x_min, x_max] зі стартовими точками з кроком step.
// Невдалий старт (нульова похідна / немає збіжності) не є помилкою - точку пропускаємо.
// Некоректний відрізок або крок -> std::invalid_argument; out_cap < кількості коренів -> std::length_error.
// Гарантія: STRONG щодо out_roots (запис лише після успішного завершення всіх обчислень).
// Повертає кількість знайдених коренів (за зростанням).
std::size_t findRoots(const double* coeffs, std::size_t n,
                      double x_min, double x_max, double step,
                      double tol, int maxIter,
                      double* out_roots, std::size_t out_cap);

} // namespace poly
