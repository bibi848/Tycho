cmake_minimum_required(VERSION 3.10)
project (Tycho LANGUAGES CXX)

# Dependencies
find_package(Eigen3 REQUIRED NO_MODULE)

# Core library
add_library(tycho
    src/mesh/mesh1d.cpp
)

target_include_directories(tycho PUBLIC src)
target_compile_features(tycho PUBLIC cxx_std_17)
target_link_libraries(tycho PUBLIC Eigen3::Eigen)
target_compile_options(tycho PRIVATE -Wall -Wextra -Wpedantic)

# Executables
add_executable(tycho_main apps/main.cpp)
target_link_libraries(tycho_main PRIVATE tycho)

# Tests
enable_testing()
add_executable(test_mesh1d tests/test_mesh1d.cpp)
target_link_libraries(test_mesh1d PRIVATE tycho)
add_test(NAME mesh1d COMMAND test_mesh1d)