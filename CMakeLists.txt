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
    src/io/csv_reader.cpp
    src/structural/thermal_stress.cpp
)

target_include_directories(tycho PUBLIC src)
target_compile_features(tycho PUBLIC cxx_std_17)
target_link_libraries(tycho PUBLIC Eigen3::Eigen)
target_compile_options(tycho PRIVATE -Wall -Wextra -Wpedantic)

# Meshes
set(MESH_DIR ${CMAKE_BINARY_DIR}/meshes)
file(MAKE_DIRECTORY ${MESH_DIR})
foreach(name plate channel)
    add_custom_command(
        OUTPUT  ${MESH_DIR}/${name}.msh
        COMMAND ${GMSH_EXE} -2 ${CMAKE_SOURCE_DIR}/meshes/${name}.geo
                -o ${MESH_DIR}/${name}.msh -v 1
        DEPENDS ${CMAKE_SOURCE_DIR}/meshes/${name}.geo
        COMMENT "Meshing ${name}.geo")
    list(APPEND MESH_FILES ${MESH_DIR}/${name}.msh)
endforeach()

# One cross-section per station, inner radius from stations.csv
set(STATIONS_CSV ${CMAKE_SOURCE_DIR}/Data_Analysis/stations.csv)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${STATIONS_CSV})
file(STRINGS ${STATIONS_CSV} STATION_ROWS REGEX "^[^#]")
list(REMOVE_AT STATION_ROWS 0) # header
foreach(row ${STATION_ROWS})
    string(REPLACE "," ";" row "${row}")
    list(GET row 0 name)
    list(GET row 2 r_i)
    add_custom_command(
        OUTPUT  ${MESH_DIR}/${name}.msh
        COMMAND ${GMSH_EXE} -2 ${CMAKE_SOURCE_DIR}/meshes/cross_section.geo
                -setnumber r_i ${r_i} -o ${MESH_DIR}/${name}.msh -v 1
        DEPENDS ${CMAKE_SOURCE_DIR}/meshes/cross_section.geo ${STATIONS_CSV}
        COMMENT "Meshing ${name}, r_i = ${r_i} mm")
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
