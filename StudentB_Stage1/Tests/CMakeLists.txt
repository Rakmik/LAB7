add_executable(PolySolverTests PolySolverTests.cpp)
target_link_libraries(PolySolverTests PRIVATE PolySolverStatic GTest::gtest_main)

include(GoogleTest)
gtest_discover_tests(PolySolverTests)
