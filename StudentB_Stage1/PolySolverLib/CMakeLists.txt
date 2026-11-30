add_library(PolySolverStatic STATIC
    src/PolySolver.cpp
    src/PolynomialEquation.cpp
    include/PolySolver.h
    include/PolySolverExceptions.h
    include/PolynomialEquation.h
    include/ScopeLogger.h
)

target_include_directories(PolySolverStatic PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

target_compile_features(PolySolverStatic PUBLIC cxx_std_20)

if(POLY_INJECT_FAULT)
    target_compile_definitions(PolySolverStatic PUBLIC POLY_INJECT_FAULT)
endif()
