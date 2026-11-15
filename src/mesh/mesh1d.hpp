#pragma once
#include <Eigen/Dense>

// Node x-coordinates of a uniform 1D mesh on [0, L] with n_elements elements.
Eigen::VectorXd uniform_mesh_1d(double L, int n_elements);