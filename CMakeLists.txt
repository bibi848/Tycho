cmake_minimum_required(VERSION 3.10)
project (Tycho LANGUAGES CXX)

# Dependencies
find_package(Eigen3 REQUIRED NO_MODULE)
find_program(GMSH_EXE gmsh REQUIRED)

# Core library
add_library(tycho
    src/mesh/gmsh_reader.cpp
    src/thermal/conduction.cpp
    src/io/vtu_writer.cpp
    src/structural/thermal_stress.cpp
)

target_include_directories(tycho PUBLIC src)
target_compile_features(tycho PUBLIC cxx_std_17)
target_link_libraries(tycho PUBLIC Eigen3::Eigen)
target_compile_options(tycho PRIVATE -Wall -Wextra -Wpedantic)

# Meshes
set(MESH_DIR ${CMAKE_BINARY_DIR}/meshes)
file(MAKE_DIRECTORY ${MESH_DIR})
foreach(name plate channel cross_section)
    add_custom_command(
        OUTPUT  ${MESH_DIR}/${name}.msh
        COMMAND ${GMSH_EXE} -2 ${CMAKE_SOURCE_DIR}/meshes/${name}.geo
                -o ${MESH_DIR}/${name}.msh -v 1
        DEPENDS ${CMAKE_SOURCE_DIR}/meshes/${name}.geo
        COMMENT "Meshing ${name}.geo")
    list(APPEND MESH_FILES ${MESH_DIR}/${name}.msh)
endforeach()
add_custom_target(meshes ALL DEPENDS ${MESH_FILES})

# Executables
add_executable(tycho_main apps/main.cpp)
target_link_libraries(tycho_main PRIVATE tycho)

# Tests
enable_testing()
add_executable(test_conduction tests/test_conduction.cpp)
target_link_libraries(test_conduction PRIVATE tycho)
add_test(NAME conduction_patch COMMAND test_conduction ${MESH_DIR}/plate.msh)

add_executable(test_thermal_stress tests/test_thermal_stress.cpp)
target_link_libraries(test_thermal_stress PRIVATE tycho)
add_test(NAME thermal_stress_patch COMMAND test_thermal_stress ${MESH_DIR}/plate.msh)
