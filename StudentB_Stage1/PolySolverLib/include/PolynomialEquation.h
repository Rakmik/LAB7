#pragma once
// Клас PolynomialEquation - поліноміальне рівняння P(x) = 0 з коефіцієнтами,
// параметрами методу Ньютона та збереженим набором коренів (ЛР №7, варіант 22).
//
// ІНВАРІАНТИ (виконуються для кожного об'єкта, доступного через публічний інтерфейс):
//   I1. степінь >= 1: coeffs_.size() >= 2;
//   I2. усі коефіцієнти скінченні, старший |coeffs_.back()| > kZeroCoeff (степінь нормалізовано);
//   I3. tol_ > 0 і скінченне; 1 <= maxIter_ <= kMaxIterLimit;
//   I4. roots_ - скінченні, строго зростають, їх не більше за степінь,
//       і кожен задовольняє |P(r)| <= kRootResidual (тобто відповідає поточним коефіцієнтам).
//
// Конструктор за замовчуванням відсутній; переміщення виконується як копіювання.

#include <cstddef>
#include <vector>

#include "PolySolver.h"
#include "PolySolverExceptions.h"

namespace poly {

class PolynomialEquation {
public:
    static constexpr double kRootResidual = 1e-6;

    // Нормалізує степінь, перевіряє коефіцієнти та параметри. Набір коренів - порожній.
    explicit PolynomialEquation(const std::vector<double>& coeffs, double tol = 1e-9,
                                int maxIter = 100);

    PolynomialEquation(const PolynomialEquation&) = default;
    // Гарантія: STRONG (copy-and-swap).
    PolynomialEquation& operator=(const PolynomialEquation& other);
    // Операції переміщення свідомо не оголошуються: об'єкт після std::move мав би
    // порожній вектор коефіцієнтів (порушення I1).
    ~PolynomialEquation() = default;

    // ---- Спостерігачі ----
    std::size_t degree() const noexcept;
    const std::vector<double>& coefficients() const noexcept;
    double tolerance() const noexcept;
    int maxIterations() const noexcept;
    const std::vector<double>& roots() const noexcept;
    double root(std::size_t index) const;  // std::out_of_range
    bool checkInvariants() const noexcept;

    // ---- Обчислення (const) ----
    double evaluate(double x) const;              // std::domain_error, std::overflow_error
    double derivativeAt(double x) const;          // те саме
    double newton(double x0) const;               // + ZeroDerivativeException, ConvergenceException

    // ---- Модифікатори ----
    // Гарантія: STRONG. Багатокрокова операція: Ньютон з кожного наближення ->
    // перевірка нев'язки -> усунення дублікатів -> сортування -> перевірка кількості ->
    // фіксація через swap() noexcept. Якщо хоч одне наближення не дало кореня,
    // попередній набір коренів не змінюється. Повертає кількість коренів.
    std::size_t solveFromGuesses(const std::vector<double>& guesses);

    // Гарантія: STRONG. Пошук на відрізку (функція findRoots з ЛР №4) у тимчасовий буфер,
    // заміна roots_ лише після успіху.
    std::size_t solveInRange(double xMin, double xMax, double step);

    // Гарантія: STRONG. Нові коефіцієнти перевіряються у тимчасовому об'єкті;
    // збережені корені скидаються, бо більше не відповідають рівнянню.
    void setCoefficients(const std::vector<double>& coeffs);

    // Гарантія: STRONG. index -> std::out_of_range, NaN/Inf -> InvalidCoefficientException,
    // нульовий старший коефіцієнт -> DegeneratePolynomialException.
    void setCoefficient(std::size_t index, double value);

    // Гарантія: STRONG. Перевірка до присвоєння (std::invalid_argument).
    void setTolerance(double tol);
    void setMaxIterations(int maxIter);

    // Гарантія: NO-THROW.
    void clearRoots() noexcept;
    void swap(PolynomialEquation& other) noexcept;

private:
    std::vector<double> coeffs_;
    double tol_;
    int maxIter_;
    std::vector<double> roots_;

    // Перетворює сирі корені в набір, що задовольняє I4 (на тимчасових даних).
    std::vector<double> prepareRoots(std::vector<double> raw) const;
};

inline void swap(PolynomialEquation& a, PolynomialEquation& b) noexcept { a.swap(b); }

} // namespace poly
