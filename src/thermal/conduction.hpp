#pragma once
#include <map>
#include <string>
#include <Eigen/Dense>
#include "mesh/gmsh_reader.hpp"

// Steady 2D heat conduction with constant conductivity, -div(k grad T) = 0.

Eigen::VectorXd solve_steady_conduction(const Mesh& mesh, const std::map<std::string, double>& dirichlet);
