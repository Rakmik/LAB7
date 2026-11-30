// Модульні тести Google Test для бібліотеки PolySolver (ЛР №7, варіант 22).

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "PolySolver.h"
#include "PolySolverExceptions.h"
#include "PolynomialEquation.h"
#include "ScopeLogger.h"

using namespace poly;

namespace {

const double kInf = std::numeric_limits<double>::infinity();
const double kNaN = std::numeric_limits<double>::quiet_NaN();

// P(x) = -(x - 1)(x - 3)(x + 2) = -6 + 5x + 2x^2 - x^3, корені -2, 1, 3
const std::vector<double> kCubic = {-6.0, 5.0, 2.0, -1.0};
// Q(x) = x^2 - 4, Q'(0) = 0
const std::vector<double> kSquare = {-4.0, 0.0, 1.0};

PolynomialEquation makeSolvedSquare() {
    PolynomialEquation eq(kSquare);
    eq.solveFromGuesses({-1.0, 3.0}); // корені -2, 2
    return eq;
}

struct Snapshot {
    std::vector<double> coeffs, roots;
    double tol;
    int maxIter;
    explicit Snapshot(const PolynomialEquation& e)
        : coeffs(e.coefficients()), roots(e.roots()), tol(e.tolerance()), maxIter(e.maxIterations()) {}
};

void expectUnchanged(const PolynomialEquation& e, const Snapshot& s) {
    ASSERT_EQ(e.coefficients().size(), s.coeffs.size());
    for (std::size_t i = 0; i < s.coeffs.size(); ++i) EXPECT_DOUBLE_EQ(e.coefficients()[i], s.coeffs[i]);
    ASSERT_EQ(e.roots().size(), s.roots.size());
    for (std::size_t i = 0; i < s.roots.size(); ++i) EXPECT_DOUBLE_EQ(e.roots()[i], s.roots[i]) << "root " << i;
    EXPECT_DOUBLE_EQ(e.tolerance(), s.tol);
    EXPECT_EQ(e.maxIterations(), s.maxIter);
    EXPECT_TRUE(e.checkInvariants());
}

} // namespace

// =====================================================================
// 1. Коректне виконання основних операцій
// =====================================================================

TEST(LibraryFunctions, EvaluateUsesHorner) {
    EXPECT_NEAR(evaluate(kCubic.data(), kCubic.size(), 0.0), -6.0, 1e-12);
    EXPECT_NEAR(evaluate(kCubic.data(), kCubic.size(), 1.0), 0.0, 1e-12);
    EXPECT_NEAR(evaluate(kCubic.data(), kCubic.size(), 2.0), 4.0, 1e-12);
    EXPECT_NEAR(evaluate(kCubic.data(), kCubic.size(), 3.0), 0.0, 1e-12);
}

TEST(LibraryFunctions, DerivativeIsCorrect) {
    // P'(x) = 5 + 4x - 3x^2
    EXPECT_NEAR(derivative(kCubic.data(), kCubic.size(), 1.0), 6.0, 1e-12);
    EXPECT_NEAR(derivative(kCubic.data(), kCubic.size(), 2.0), 1.0, 1e-12);
    const double c[] = {7.0};
    EXPECT_DOUBLE_EQ(derivative(c, 1, 5.0), 0.0);
}

TEST(LibraryFunctions, NewtonFindsRoots) {
    EXPECT_NEAR(newtonRoot(kCubic.data(), kCubic.size(), 1.2, 1e-10, 100), 1.0, 1e-8);
    EXPECT_NEAR(newtonRoot(kCubic.data(), kCubic.size(), -4.0, 1e-10, 100), -2.0, 1e-8);
    const double sqrt2[] = {-2.0, 0.0, 1.0};
    EXPECT_NEAR(newtonRoot(sqrt2, 3, 1.0, 1e-12, 100), std::sqrt(2.0), 1e-10);
}

TEST(LibraryFunctions, FindRootsReturnsSortedRoots) {
    double out[3] = {};
    const std::size_t n = findRoots(kCubic.data(), kCubic.size(), -5.0, 5.0, 0.5, 1e-10, 100, out, 3);
    ASSERT_EQ(n, 3u);
    EXPECT_NEAR(out[0], -2.0, 1e-8);
    EXPECT_NEAR(out[1], 1.0, 1e-8);
    EXPECT_NEAR(out[2], 3.0, 1e-8);
}

TEST(LibraryFunctions, NormalizedSizeDropsZeroLeadingCoefficients) {
    const double c[] = {1.0, 2.0, 0.0, 0.0};
    EXPECT_EQ(normalizedSize(c, 4), 2u);
    const double z[] = {0.0, 0.0};
    EXPECT_EQ(normalizedSize(z, 2), 0u);
}

TEST(PolynomialEquationTest, ConstructorNormalizesDegree) {
    PolynomialEquation eq({-1.0, 1.0, 0.0, 0.0});
    EXPECT_EQ(eq.degree(), 1u);
    EXPECT_EQ(eq.coefficients(), (std::vector<double>{-1.0, 1.0}));
    EXPECT_TRUE(eq.roots().empty());
    EXPECT_DOUBLE_EQ(eq.tolerance(), 1e-9);
    EXPECT_EQ(eq.maxIterations(), 100);
}

TEST(PolynomialEquationTest, SolveInRangeAndFromGuesses) {
    PolynomialEquation eq(kCubic);
    EXPECT_EQ(eq.solveInRange(-5.0, 5.0, 0.5), 3u);
    EXPECT_NEAR(eq.root(0), -2.0, 1e-8);
    EXPECT_NEAR(eq.root(2), 3.0, 1e-8);

    EXPECT_EQ(eq.solveFromGuesses({1.1, 0.9, 1.2}), 1u); // дублікати зливаються
    EXPECT_NEAR(eq.root(0), 1.0, 1e-8);
}

TEST(PolynomialEquationTest, ModifiersWorkOnSuccess) {
    auto eq = makeSolvedSquare();
    eq.setTolerance(1e-6);
    eq.setMaxIterations(50);
    EXPECT_DOUBLE_EQ(eq.tolerance(), 1e-6);
    EXPECT_EQ(eq.maxIterations(), 50);
    EXPECT_EQ(eq.roots().size(), 2u); // параметри не скидають корені

    eq.setCoefficient(0, -9.0); // x^2 - 9
    EXPECT_TRUE(eq.roots().empty());
    eq.solveFromGuesses({-2.0, 2.0});
    EXPECT_NEAR(eq.root(1), 3.0, 1e-6);

    eq.setCoefficients({-5.0, 1.0});
    EXPECT_EQ(eq.degree(), 1u);
    EXPECT_NEAR(eq.newton(0.0), 5.0, 1e-9);
}

// =====================================================================
// 2. Сценарії помилок: тип винятку
// =====================================================================

// Сценарій 1: нульовий старший коефіцієнт після нормалізації -> DegeneratePolynomialException
TEST(ErrorScenarios, ZeroLeadingCoefficientAfterNormalization) {
    EXPECT_THROW(PolynomialEquation({5.0, 0.0, 0.0}), DegeneratePolynomialException);
    EXPECT_THROW(PolynomialEquation({0.0, 0.0, 0.0}), DegeneratePolynomialException);
    const double c[] = {3.0, 0.0};
    EXPECT_THROW(newtonRoot(c, 2, 1.0, 1e-9, 10), DegeneratePolynomialException);
    EXPECT_THROW(newtonRoot(c, 2, 1.0, 1e-9, 10), PolynomialException);
    EXPECT_THROW(newtonRoot(c, 2, 1.0, 1e-9, 10), std::runtime_error);
}

// Сценарій 2: недопустима точність / кількість ітерацій -> std::invalid_argument
TEST(ErrorScenarios, InvalidTolerance) {
    EXPECT_THROW(PolynomialEquation(kCubic, 0.0), std::invalid_argument);
    EXPECT_THROW(PolynomialEquation(kCubic, -1e-6), std::invalid_argument);
    EXPECT_THROW(PolynomialEquation(kCubic, kNaN), std::invalid_argument);
    EXPECT_THROW(PolynomialEquation(kCubic, 1e-9, 0), std::invalid_argument);
}

// Сценарій 3: нульова похідна в методі Ньютона -> ZeroDerivativeException
TEST(ErrorScenarios, ZeroDerivativeInNewton) {
    PolynomialEquation eq(kSquare);
    EXPECT_THROW((void)eq.newton(0.0), ZeroDerivativeException);
}

// Сценарій 4: відсутність збіжності -> ConvergenceException
TEST(ErrorScenarios, NoConvergence) {
    PolynomialEquation noReal({1.0, 0.0, 1.0}); // x^2 + 1
    EXPECT_THROW((void)noReal.newton(0.5), ConvergenceException);
    PolynomialEquation slow(kCubic, 1e-12, 2); // замало ітерацій
    EXPECT_THROW((void)slow.newton(10.0), ConvergenceException);
}

// Сценарій 5: NaN/Inf -> InvalidCoefficientException (коефіцієнти) або std::domain_error (x)
TEST(ErrorScenarios, NonFiniteValues) {
    EXPECT_THROW(PolynomialEquation({1.0, kNaN}), InvalidCoefficientException);
    EXPECT_THROW(PolynomialEquation({kInf, 1.0}), InvalidCoefficientException);
    PolynomialEquation eq(kCubic);
    EXPECT_THROW((void)eq.newton(kNaN), std::domain_error);
    EXPECT_THROW((void)eq.evaluate(kInf), std::domain_error);
}

// Сценарій 6: переповнення -> std::overflow_error
TEST(ErrorScenarios, Overflow) {
    PolynomialEquation eq({0.0, 1e308});
    EXPECT_THROW((void)eq.evaluate(10.0), std::overflow_error);
    PolynomialEquation big({1.0, 0.0, 1e300});
    EXPECT_THROW((void)big.derivativeAt(1e10), std::overflow_error);
}

// Сценарій 7: некоректний індекс -> std::out_of_range
TEST(ErrorScenarios, IndexOutOfRange) {
    auto eq = makeSolvedSquare();
    EXPECT_THROW((void)eq.root(2), std::out_of_range);
    EXPECT_THROW(eq.setCoefficient(3, 1.0), std::out_of_range);
}

// Сценарій 8: некоректні параметри пошуку / порожній набір -> std::invalid_argument
TEST(ErrorScenarios, InvalidSearchParameters) {
    PolynomialEquation eq(kCubic);
    EXPECT_THROW(eq.solveInRange(5.0, -5.0, 0.5), std::invalid_argument);
    EXPECT_THROW(eq.solveInRange(-5.0, 5.0, 0.0), std::invalid_argument);
    EXPECT_THROW(eq.solveFromGuesses({}), std::invalid_argument);
    EXPECT_THROW(PolynomialEquation(std::vector<double>{}), std::invalid_argument);
    EXPECT_THROW(evaluate(nullptr, 3, 1.0), std::invalid_argument);
}

// Сценарій 9: замалий вихідний буфер -> std::length_error
TEST(ErrorScenarios, OutputBufferTooSmall) {
    double out[2] = {};
    EXPECT_THROW(findRoots(kCubic.data(), kCubic.size(), -5.0, 5.0, 0.5, 1e-10, 100, out, 2),
                 std::length_error);
}

// =====================================================================
// 3. Діагностичні дані користувацьких винятків
// =====================================================================

TEST(ExceptionDiagnostics, InvalidCoefficientCarriesIndexAndValue) {
    try {
        PolynomialEquation eq({1.0, 2.0, kInf});
        FAIL() << "exception expected";
    } catch (const InvalidCoefficientException& e) {
        EXPECT_EQ(e.index(), 2u);
        EXPECT_TRUE(std::isinf(e.value()));
        EXPECT_NE(std::string(e.what()).find("coeffs[2]"), std::string::npos);
    }
}

TEST(ExceptionDiagnostics, DegenerateCarriesSizes) {
    try {
        PolynomialEquation eq({5.0, 0.0, 0.0});
        FAIL() << "exception expected";
    } catch (const DegeneratePolynomialException& e) {
        EXPECT_EQ(e.originalSize(), 3u);
        EXPECT_EQ(e.effectiveSize(), 1u);
        EXPECT_EQ(e.requiredDegree(), 1u);
    }
}

TEST(ExceptionDiagnostics, ZeroDerivativeAndConvergenceCarryState) {
    PolynomialEquation sq(kSquare);
    try {
        (void)sq.newton(0.0);
        FAIL() << "exception expected";
    } catch (const ZeroDerivativeException& e) {
        EXPECT_DOUBLE_EQ(e.x(), 0.0);
        EXPECT_EQ(e.iteration(), 0);
    }
    PolynomialEquation slow(kCubic, 1e-12, 3);
    try {
        (void)slow.newton(10.0);
        FAIL() << "exception expected";
    } catch (const ConvergenceException& e) {
        EXPECT_DOUBLE_EQ(e.x0(), 10.0);
        EXPECT_EQ(e.iterations(), 3);
        EXPECT_GT(e.residual(), 0.0);
    }
}

// =====================================================================
// 4. Граничні значення
// =====================================================================

TEST(BoundaryValues, ZeroCoefficientThreshold) {
    EXPECT_EQ(PolynomialEquation({1.0, 2.0, 1e-15}).degree(), 1u); // відкинуто
    EXPECT_EQ(PolynomialEquation({1.0, 2.0, 1e-13}).degree(), 2u); // залишено
}

TEST(BoundaryValues, MinimalDegreeIsLinear) {
    PolynomialEquation eq({-3.0, 2.0});
    EXPECT_EQ(eq.degree(), 1u);
    EXPECT_NEAR(eq.newton(100.0), 1.5, 1e-9);
}

TEST(BoundaryValues, IterationLimits) {
    EXPECT_NO_THROW(PolynomialEquation(kCubic, 1e-9, 1));
    EXPECT_NO_THROW(PolynomialEquation(kCubic, 1e-9, kMaxIterLimit));
    EXPECT_THROW(PolynomialEquation(kCubic, 1e-9, kMaxIterLimit + 1), std::invalid_argument);
}

TEST(BoundaryValues, RootAtSearchIntervalEdge) {
    PolynomialEquation eq({-1.0, 1.0}); // корінь x = 1
    EXPECT_EQ(eq.solveInRange(1.0, 1.0, 0.5), 1u); // відрізок з однієї точки
    EXPECT_NEAR(eq.root(0), 1.0, 1e-12);
}

TEST(BoundaryValues, StartingExactlyAtRoot) {
    PolynomialEquation eq(kCubic);
    EXPECT_DOUBLE_EQ(eq.newton(3.0), 3.0);
}

TEST(BoundaryValues, ScanSkipsBadStartingPoints) {
    // старт у x = 0 дає P'(0) = 0, але findRoots пропускає цю точку
    PolynomialEquation eq(kSquare);
    EXPECT_EQ(eq.solveInRange(-1.0, 1.0, 1.0), 2u);
}

// =====================================================================
// 5. Інваріанти
// =====================================================================

TEST(Invariants, HoldAfterEveryOperation) {
    PolynomialEquation eq(kCubic);
    EXPECT_TRUE(eq.checkInvariants());
    eq.solveInRange(-5.0, 5.0, 0.5);
    EXPECT_TRUE(eq.checkInvariants());
    eq.setTolerance(1e-7);
    EXPECT_TRUE(eq.checkInvariants());
    eq.setCoefficient(3, -2.0);
    EXPECT_TRUE(eq.checkInvariants());
    eq.setCoefficients({1.0, 0.0, -1.0});
    eq.solveFromGuesses({-0.5, 0.5});
    EXPECT_TRUE(eq.checkInvariants());
}

TEST(Invariants, RootsAreSortedAndUnique) {
    PolynomialEquation eq(kCubic);
    eq.solveFromGuesses({3.2, -2.5, 0.9, 1.1, 3.1});
    ASSERT_EQ(eq.roots().size(), 3u);
    EXPECT_LT(eq.root(0), eq.root(1));
    EXPECT_LT(eq.root(1), eq.root(2));
}

TEST(Invariants, ChangingCoefficientsInvalidatesRoots) {
    auto eq = makeSolvedSquare();
    eq.setCoefficients({-9.0, 0.0, 1.0});
    EXPECT_TRUE(eq.roots().empty());
    EXPECT_TRUE(eq.checkInvariants());
}

TEST(Invariants, CannotZeroTheLeadingCoefficient) {
    PolynomialEquation eq({-1.0, 1.0});
    EXPECT_THROW(eq.setCoefficient(1, 0.0), DegeneratePolynomialException);
    EXPECT_EQ(eq.degree(), 1u);
    EXPECT_TRUE(eq.checkInvariants());
}

TEST(Invariants, CopyAndMoveKeepValidState) {
    auto a = makeSolvedSquare();
    PolynomialEquation b = a;
    b.setCoefficient(0, -1.0);
    EXPECT_EQ(a.roots().size(), 2u);
    a = b;
    EXPECT_TRUE(a.roots().empty());
    PolynomialEquation c = std::move(a);  // переміщення виконується як копіювання
    EXPECT_TRUE(a.checkInvariants());     // NOLINT(bugprone-use-after-move)
    EXPECT_TRUE(c.checkInvariants());
}

TEST(Invariants, NoexceptSpecifications) {
    PolynomialEquation eq(kCubic);
    static_assert(noexcept(eq.degree()));
    static_assert(noexcept(eq.roots()));
    static_assert(noexcept(eq.swap(eq)));
    static_assert(noexcept(eq.clearRoots()));
    static_assert(noexcept(eq.checkInvariants()));
    static_assert(std::is_nothrow_destructible_v<PolynomialEquation>);
    static_assert(std::is_nothrow_destructible_v<ScopeLogger>);
    SUCCEED();
}

// =====================================================================
// 6. Сильна гарантія безпеки
// =====================================================================

TEST(StrongGuarantee, SolveFromGuessesZeroDerivativeKeepsRoots) {
    auto eq = makeSolvedSquare();
    const Snapshot before(eq);
    EXPECT_THROW(eq.solveFromGuesses({3.0, 0.0}), ZeroDerivativeException);
    expectUnchanged(eq, before);
}

TEST(StrongGuarantee, SolveFromGuessesNoConvergenceKeepsRoots) {
    PolynomialEquation eq(kCubic, 1e-12, 4);
    eq.solveFromGuesses({1.0, 3.0});
    const Snapshot before(eq);
    EXPECT_THROW(eq.solveFromGuesses({-2.0, 100.0}), ConvergenceException);
    expectUnchanged(eq, before);
}

TEST(StrongGuarantee, SolveFromGuessesInvalidGuessKeepsRoots) {
    auto eq = makeSolvedSquare();
    const Snapshot before(eq);
    EXPECT_THROW(eq.solveFromGuesses({3.0, -3.0, kNaN}), std::domain_error);
    expectUnchanged(eq, before);
}

TEST(StrongGuarantee, SolveInRangeFailureKeepsRoots) {
    auto eq = makeSolvedSquare();
    const Snapshot before(eq);
    EXPECT_THROW(eq.solveInRange(1.0, -1.0, 0.1), std::invalid_argument);
    expectUnchanged(eq, before);
}

TEST(StrongGuarantee, SetCoefficientsFailureKeepsState) {
    auto eq = makeSolvedSquare();
    const Snapshot before(eq);
    EXPECT_THROW(eq.setCoefficients({1.0, kNaN}), InvalidCoefficientException);
    expectUnchanged(eq, before);
    EXPECT_THROW(eq.setCoefficients({4.0, 0.0}), DegeneratePolynomialException);
    expectUnchanged(eq, before);
    EXPECT_THROW(eq.setCoefficient(1, kInf), InvalidCoefficientException);
    expectUnchanged(eq, before);
}

TEST(StrongGuarantee, SetParametersFailureKeepsState) {
    auto eq = makeSolvedSquare();
    const Snapshot before(eq);
    EXPECT_THROW(eq.setTolerance(-1.0), std::invalid_argument);
    EXPECT_THROW(eq.setMaxIterations(0), std::invalid_argument);
    expectUnchanged(eq, before);
}

TEST(StrongGuarantee, FindRootsKeepsOutputBufferOnFailure) {
    double out[2] = {-7.0, -7.0};
    EXPECT_THROW(findRoots(kCubic.data(), kCubic.size(), -5.0, 5.0, 0.5, 1e-10, 100, out, 2),
                 std::length_error);
    EXPECT_DOUBLE_EQ(out[0], -7.0);
    EXPECT_DOUBLE_EQ(out[1], -7.0);
}

// =====================================================================
// 7. Розкручування стека
// =====================================================================

namespace {
void unwindLevel3(std::ostream& log, const PolynomialEquation& eq) {
    ScopeLogger l("L3", log);
    (void)eq.newton(0.0);
}
void unwindLevel2(std::ostream& log, const PolynomialEquation& eq) {
    ScopeLogger l("L2", log);
    try {
        unwindLevel3(log, eq);
    } catch (const std::exception&) {
        log << "[RETHROW] L2\n";
        throw;
    }
}
void unwindLevel1(std::ostream& log, const PolynomialEquation& eq) {
    ScopeLogger l("L1", log);
    unwindLevel2(log, eq);
}
} // namespace

TEST(StackUnwinding, DestructorsRunInReverseOrderAndTypeIsPreserved) {
    std::ostringstream log;
    PolynomialEquation eq(kSquare);
    EXPECT_THROW(unwindLevel1(log, eq), ZeroDerivativeException);
    EXPECT_EQ(log.str(),
              "[ENTER] L1\n"
              "[ENTER] L2\n"
              "[ENTER] L3\n"
              "[EXIT ] L3\n"
              "[RETHROW] L2\n"
              "[EXIT ] L2\n"
              "[EXIT ] L1\n");
}
