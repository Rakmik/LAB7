# LAB7
Загинайко Павло ФІТ 3-17 Варіант 6

# ЛР №7 — Обробка винятків. Тестування програми (варіант 22, поліноміальні рівняння)

Бібліотека `PolySolverStatic` з ЛР №4 (схема Горнера, похідна, метод Ньютона, пошук коренів на відрізку),
доповнена винятками, класом `PolynomialEquation`, RAII (`ScopeLogger`) і тестами Google Test.
Цілі: `AppStudentB` (демо), `AntipatternDemo`, `PolySolverTests`.

## Збирання

Visual Studio: пресет `x64 Debug (vcpkg)` → *Build All* → *Test Explorer → Run All*
(gtest встановлюється через `vcpkg.json`). Або:
```
cmake --preset x64-debug && cmake --build --preset x64-debug && ctest --preset x64-debug
```

## Інваріанти `PolynomialEquation`

Степінь ≥ 1; коефіцієнти скінченні, старший ненульовий (степінь нормалізовано); `tol > 0`,
`1 ≤ maxIter ≤ 100000`; корені скінченні, строго зростають, їх не більше за степінь і |P(r)| ≤ 1e-6.
Перевіряються до зміни стану; конструктора за замовчуванням і переміщення немає.

## Винятки

`std::runtime_error` → `PolynomialException` → `InvalidCoefficientException`, `DegeneratePolynomialException`,
`ZeroDerivativeException`, `ConvergenceException`.

| Помилка | Виняток |
|---|---|
| нульовий старший коефіцієнт після нормалізації степеня | `DegeneratePolynomialException` |
| недопустима точність / maxIter, порожній набір, поганий відрізок чи крок | `std::invalid_argument` |
| нульова похідна в методі Ньютона | `ZeroDerivativeException` |
| відсутність збіжності | `ConvergenceException` |
| NaN/Inf у коефіцієнтах / у точці x | `InvalidCoefficientException` / `std::domain_error` |
| переповнення P(x) чи P'(x) | `std::overflow_error` |
| некоректний індекс кореня чи коефіцієнта | `std::out_of_range` |
| замалий буфер у `findRoots` | `std::length_error` |

## Гарантії

`solveFromGuesses`, `solveInRange`, `setCoefficients`, `setCoefficient`, `setTolerance`, `setMaxIterations`,
`operator=` — **strong**: корені обчислюються й перевіряються в тимчасовому векторі, набір замінюється
через `swap() noexcept` лише після успіху всіх обчислень. `swap`, `clearRoots`, гетери, деструктори — **no-throw**.

## Розкручування стека

Ланцюжок `level1_report` → `level2_solve` (catch + `throw;`) → `level3_newton` (`ZeroDerivativeException`, x0 = 0 для x² − 4).
Очікувано: `[ENTER]` main_try_block → level1 → level2 → level2_try_block → level3; після винятку `[EXIT ]`
level3 і level2_try_block, потім лог level2 і `throw;`, далі `[EXIT ]` level2, level1, main_try_block;
`main` перехоплює саме `ZeroDerivativeException`. Фактичний вивід збігся (`docs/demo_output.txt`).

## Антипатерни

`throw 42` і `throw std::string` не ловляться `catch (const std::exception&)`, лише `catch (...)`;
`throw ex;` зрізає тип, `throw;` — ні. Висновок: кидати лише класи, похідні від `std::exception`.

## Тести

40 тестів, усі проходять. Негативний самоконтроль (пресет `x64-debug-fault`, помилка в `solveFromGuesses`):
3 тести сильної гарантії падають, після вимкнення — знову 40/40. Журнали в `docs/`.
