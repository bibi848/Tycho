#include "mesh/mesh1d.hpp"

Eigen::VectorXd uniform_mesh_1d(double L, int n_elements) {
    return Eigen::VectorXd::LinSpaced(n_elements + 1, 0.0, L);
}