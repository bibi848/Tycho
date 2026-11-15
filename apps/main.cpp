#include <iostream>
#include "mesh/mesh1d.hpp"

int main() {
    Eigen::VectorXd x = uniform_mesh_1d(1.0, 4);
    std::cout << "Hello! Node coordinates:\n" << x << '\n';
    return 0;
}
