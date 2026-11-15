#include <cmath>
#include <iostream>
#include "mesh/mesh1d.hpp"

int main() {
    Eigen::VectorXd x = uniform_mesh_1d(2.0, 4);   // [0, 2] with 4 elements

    bool ok = true;
    if (x.size() != 5)                { std::cerr << "wrong number of nodes\n"; ok = false; }
    if (std::abs(x(0) - 0.0) > 1e-14) { std::cerr << "first node not at 0\n";   ok = false; }
    if (std::abs(x(4) - 2.0) > 1e-14) { std::cerr << "last node not at L\n";    ok = false; }
    if (std::abs(x(1) - 0.5) > 1e-14) { std::cerr << "spacing not L/n\n";       ok = false; }

    return ok ? 0 : 1;   // 0 = pass, anything else = fail
}