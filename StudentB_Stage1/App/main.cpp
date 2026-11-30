// Демонстраційна програма ЛР №7 (варіант 22 - поліноміальні рівняння).
// Вивід англійською, щоб уникнути проблем із кодуванням консолі Windows.

#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

#include "PolySolver.h"
#include "PolySolverExceptions.h"
#include "PolynomialEquation.h"
#include "ScopeLogger.h"

using namespace poly;

namespace {

const double kInf = std::numeric_limits<double>::infinity();
const double kNaN = std::numeric_limits<double>::quiet_NaN();

void printRoots(const PolynomialEquation& eq) {
    std::cout << "  roots (" << eq.roots().size() << "):";
    for (double r : eq.roots()) std::cout << ' ' << r;
    std::cout << '\n';
}

// Обробники: від найбільш спеціалізованого типу до загального.
template <typename Action>
void runScenario(const char* title, Action action) {
    std::cout << "\n--- " << title << " ---\n";
    try {
        action();
        std::cout << "  OK (no exception)\n";
    } catch (const InvalidCoefficientException& e) {
        std::cout << "  [InvalidCoefficientException] " << e.what() << "\n"
                  << "    index=" << e.index() << " value=" << e.value() << '\n';
    } catch (const DegeneratePolynomialException& e) {
        std::cout << "  [DegeneratePolynomialException] " << e.what() << "\n"
                  << "    original=" << e.originalSize() << " effective=" << e.effectiveSize() << '\n';
    } catch (const ZeroDerivativeException& e) {
        std::cout << "  [ZeroDerivativeException] " << e.what() << "\n"
                  << "    x=" << e.x() << " iteration=" << e.iteration() << '\n';
    } catch (const ConvergenceException& e) {
        std::cout << "  [ConvergenceException] " << e.what() << "\n"
                  << "    x0=" << e.x0() << " iterations=" << e.iterations()
                  << " residual=" << e.residual() << '\n';
    } catch (const PolynomialException& e) {
        std::cout << "  [PolynomialException] " << e.what() << '\n';
    } catch (const std::out_of_range& e) {
        std::cout << "  [std::out_of_range] " << e.what() << '\n';
    } catch (const std::invalid_argument& e) {
        std::cout << "  [std::invalid_argument] " << e.what() << '\n';
    } catch (const std::domain_error& e) {
        std::cout << "  [std::domain_error] " << e.what() << '\n';
    } catch (const std::overflow_error& e) {
        std::cout << "  [std::overflow_error] " << e.what() << '\n';
    } catch (const std::exception& e) {
        std::cout << "  [std::exception] " << e.what() << '\n';
    }
}

// ---------- Ланцюжок із трьох функцій для дослідження розкручування стека ----------

// Рівень 3: виникнення винятку (метод Ньютона стартує в точці з P'(x) = 0).
double level3_newton(const PolynomialEquation& eq, double x0) {
    ScopeLogger logger("level3_newton");
    std::cout << "  level3: Newton method from x0 = " << x0 << '\n';
    double r = eq.newton(x0); // кидає ZeroDerivativeException
    std::cout << "  level3: this line is never reached\n";
    return r;
}

// Рівень 2: перехоплення, діагностика та повторне генерування через throw;
double level2_solve(const PolynomialEquation& eq, double x0) {
    ScopeLogger logger("level2_solve");
    try {
        ScopeLogger inner("level2_try_block");
        return level3_newton(eq, x0);
    } catch (const std::exception& e) {
        std::cout << "  [LOG level2] caught: " << e.what() << '\n'
                  << "  [LOG level2] degree = " << eq.degree() << ", tol = " << eq.tolerance()
                  << ", rethrowing...\n";
        throw; // той самий об'єкт винятку (без slicing)
    }
}

// Рівень 1: проміжна функція без обробника.
double level1_report(const PolynomialEquation& eq, double x0) {
    ScopeLogger logger("level1_report");
    double r = level2_solve(eq, x0);
    std::cout << "  level1: root = " << r << '\n';
    return r;
}

} // namespace

int main() {
    std::cout << std::setprecision(10);
    std::cout << "=== 1. Normal operation ===\n";
    // P(x) = -(x - 1)(x - 3)(x + 2) = -6 + 5x + 2x^2 - x^3, корені -2, 1, 3
    PolynomialEquation eq({-6.0, 5.0, 2.0, -1.0});
    std::cout << "  degree = " << eq.degree() << '\n'
              << "  P(1) = " << eq.evaluate(1.0) << ", P'(1) = " << eq.derivativeAt(1.0) << '\n'
              << "  Newton from 1.2: " << eq.newton(1.2) << '\n';
    eq.solveInRange(-5.0, 5.0, 0.5);
    std::cout << "  solveInRange([-5, 5], step 0.5):\n";
    printRoots(eq);

    std::cout << "\n=== 2. Error scenarios ===\n";
    runScenario("1) zero leading coefficient after degree normalization",
                [] { PolynomialEquation p({5.0, 0.0, 0.0}); });
    runScenario("2) invalid tolerance (tol = 0)", [] { PolynomialEquation p({-1.0, 1.0}, 0.0); });
    runScenario("3) zero derivative in Newton method", [] {
        PolynomialEquation p({-4.0, 0.0, 1.0}); // x^2 - 4, P'(0) = 0
        (void)p.newton(0.0);
    });
    runScenario("4) no convergence (x^2 + 1 has no real roots)", [] {
        PolynomialEquation p({1.0, 0.0, 1.0});
        (void)p.newton(0.5);
    });
    runScenario("5) NaN in coefficients", [] { PolynomialEquation p({1.0, kNaN, 1.0}); });
    runScenario("5b) Inf initial guess", [&eq] { (void)eq.newton(kInf); });
    runScenario("6) overflow while evaluating", [] {
        PolynomialEquation p({0.0, 1e308});
        (void)p.evaluate(10.0);
    });
    runScenario("7) root index out of range", [&eq] { (void)eq.root(7); });
    runScenario("8) invalid search interval", [&eq] { eq.solveInRange(5.0, -5.0, 0.5); });
    runScenario("9) empty coefficient set", [] { PolynomialEquation p({}); });

    std::cout << "\n=== 3. Stack unwinding (3-level call chain) ===\n";
    PolynomialEquation sq({-4.0, 0.0, 1.0}); // x^2 - 4
    try {
        ScopeLogger mainLogger("main_try_block");
        level1_report(sq, 0.0);
    } catch (const ZeroDerivativeException& e) {
        std::cout << "  [MAIN] caught ZeroDerivativeException: " << e.what() << '\n';
    } catch (const std::exception& e) {
        std::cout << "  [MAIN] caught std::exception: " << e.what() << '\n';
    }
    std::cout << "  Program continues normally.\n";

    std::cout << "\n=== 4. Strong guarantee: solveFromGuesses ===\n";
    sq.solveFromGuesses({-1.0, 3.0});
    std::cout << "Before:\n";
    printRoots(sq);
    try {
        // перше наближення дає корінь 2, друге (x0 = 0) - нульову похідну
        sq.solveFromGuesses({3.0, 0.0});
    } catch (const ZeroDerivativeException& e) {
        std::cout << "  [ZeroDerivativeException] " << e.what() << '\n';
    }
    std::cout << "After failed solveFromGuesses:\n";
    printRoots(sq);
    std::cout << "  invariants hold: " << std::boolalpha << sq.checkInvariants() << '\n';
    return 0;
}
