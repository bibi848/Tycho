#pragma once
#include <string>
#include <Eigen/Dense>
#include "mesh/gmsh_reader.hpp"

// Write the mesh and one nodal scalar field to an ASCII VTK .vtu file (open in ParaView).
void write_vtu(const std::string& path, const Mesh& mesh,
               const std::string& field_name, const Eigen::VectorXd& field);
