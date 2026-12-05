#include "thermal/conduction.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
#include <Eigen/Sparse>

// P1 finite elements.
//
// On a triangle with vertices (x_i, y_i) the linear shape functions have constant
// gradients  grad N_i = (b_i, c_i) / (2A), with
//     b_1 = y_2 - y_3,  b_2 = y_3 - y_1,  b_3 = y_1 - y_2
//     c_1 = x_3 - x_2,  c_2 = x_1 - x_3,  c_3 = x_2 - x_1
// so the element stiffness matrix is  K_ij = A * grad N_i . grad N_j.
//
// Dirichlet nodes are eliminated: only free nodes are unknowns, and the known
// values are moved to the right-hand side,  K_ff T_f = -K_fd T_d.

Eigen::VectorXd solve_steady_conduction(const Mesh& mesh,
                                        const std::map<std::string, double>& dirichlet) {
    const int n_nodes = static_cast<int>(mesh.nodes.rows());
    const double unset = std::numeric_limits<double>::quiet_NaN();

    // Fixed temperature of each node (NaN = free).
    Eigen::VectorXd T = Eigen::VectorXd::Constant(n_nodes, unset);
    for (const auto& [name, value] : dirichlet) {
        for (int n : mesh.nodes_on(name)) {
            if (!std::isnan(T(n)) && T(n) != value)
                throw std::runtime_error("node on two Dirichlet groups with different "
                                         "temperatures (check '" + name + "')");
            T(n) = value;
        }
    }

    // Number the free nodes 0..n_free-1. Nodes not used by any triangle
    // (e.g. a geometry centre point) are left out of the system.
    std::vector<bool> used(n_nodes, false);
    for (const auto& tri : mesh.triangles)
        for (int n : tri) used[n] = true;

    std::vector<int> free_index(n_nodes, -1);
    int n_free = 0;
    for (int n = 0; n < n_nodes; ++n)
        if (used[n] && std::isnan(T(n))) free_index[n] = n_free++;

    if (n_free == static_cast<int>(std::count(used.begin(), used.end(), true)))
        throw std::runtime_error("no Dirichlet nodes: the temperature is not determined");

    // Assemble.
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(9 * mesh.triangles.size());
    Eigen::VectorXd rhs = Eigen::VectorXd::Zero(n_free);

    for (const auto& tri : mesh.triangles) {
        double x[3], y[3];
        for (int i = 0; i < 3; ++i) {
            x[i] = mesh.nodes(tri[i], 0);
            y[i] = mesh.nodes(tri[i], 1);
        }
        const double twoA = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]);
        const double area = 0.5 * std::abs(twoA);
        if (area <= 0.0) throw std::runtime_error("degenerate triangle in mesh");

        const double b[3] = {y[1] - y[2], y[2] - y[0], y[0] - y[1]};
        const double c[3] = {x[2] - x[1], x[0] - x[2], x[1] - x[0]};

        for (int i = 0; i < 3; ++i) {
            const int fi = free_index[tri[i]];
            if (fi < 0) continue; // Dirichlet row: not an unknown
            for (int j = 0; j < 3; ++j) {
                const double Kij = area * (b[i] * b[j] + c[i] * c[j]) / (twoA * twoA);
                const int fj = free_index[tri[j]];
                if (fj >= 0) triplets.emplace_back(fi, fj, Kij);
                else         rhs(fi) -= Kij * T(tri[j]);
            }
        }
    }

    Eigen::SparseMatrix<double> K(n_free, n_free);
    K.setFromTriplets(triplets.begin(), triplets.end()); // duplicates are summed

    // K is symmetric positive definite once Dirichlet nodes are removed.
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver(K);
    if (solver.info() != Eigen::Success)
        throw std::runtime_error("factorisation failed (is every region connected "
                                 "to a Dirichlet boundary?)");
    const Eigen::VectorXd Tf = solver.solve(rhs);

    for (int n = 0; n < n_nodes; ++n) {
        if (free_index[n] >= 0) T(n) = Tf(free_index[n]);
        else if (!used[n])      T(n) = 0.0; // unused node, value irrelevant
    }
    return T;
}
