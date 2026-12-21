#pragma once
#include <map>
#include <string>
#include <Eigen/Dense>
#include "mesh/gmsh_reader.hpp"

using Fields = std::map<std::string, Eigen::VectorXd>;

// Write the mesh with nodal and per-triangle scalar fields to an ASCII VTK .vtu file
void write_vtu(const std::string& path, const Mesh& mesh, const Fields& point_fields, const Fields& cell_fields = {});

// Write the mesh and one nodal scalar field
void write_vtu(const std::string& path, const Mesh& mesh, const std::string& field_name, const Eigen::VectorXd& field);
