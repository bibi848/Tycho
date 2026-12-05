#pragma once
#include <map>
#include <string>
#include <Eigen/Dense>
#include "mesh/gmsh_reader.hpp"

// Steady 2D heat conduction with constant conductivity:  -div(k grad T) = 0.
//
// `dirichlet` maps a physical curve name to the fixed temperature on it.
// Every boundary not listed is insulated (dT/dn = 0), which needs no extra terms.
// With only Dirichlet and insulated boundaries k cancels out, so it is not an input.
//
// Returns the temperature at every node.
Eigen::VectorXd solve_steady_conduction(const Mesh& mesh,
                                        const std::map<std::string, double>& dirichlet);
