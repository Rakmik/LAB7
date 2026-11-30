cmake_minimum_required(VERSION 3.21)
project(StudentB_Stage1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Негативний самоконтроль: -DPOLY_INJECT_FAULT=ON вмикає навмисну помилку
# у PolynomialEquation::solveFromGuesses (див. README.md, розділ 7).
option(POLY_INJECT_FAULT "Inject a deliberate bug to check that tests detect it" OFF)

if(MSVC)
    add_compile_options(/utf-8 /W4 /EHsc)
else()
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

add_subdirectory(PolySolverLib)      # статична бібліотека PolySolverStatic
add_subdirectory(App)                # демонстраційна програма AppStudentB
add_subdirectory(Antipattern)        # демонстрація антипатернів AntipatternDemo

# Google Test (через vcpkg manifest: vcpkg.json)
find_package(GTest CONFIG REQUIRED)
enable_testing()
add_subdirectory(Tests)              # PolySolverTests
