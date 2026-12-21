#include "structural/thermal_stress.hpp"

#include <cmath>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include <Eigen/Sparse>

// P1 generalised plane strain elasticity with a thermal initial strain.
// Same shape function gradients as conduction.cpp, grad N_i = (b_i, c_i) / (2A).
//
// Unknowns: the nodal displacements (u_x, u_y) and one axial strain eps_zz shared by the whole section.
// Strain of a triangle from its 6 displacements and eps_zz:
//     eps = (eps_xx, eps_yy, gamma_xy, eps_zz) = B u_e,   u_e = (u1x, u1y, u2x, u2y, u3x, u3y, eps_zz)
// Thermal strain:
//     eps0 = alpha dT (1, 1, 0, 1)
// Stress, with the 3D isotropic D (lambda, mu) restricted to these four components:
//     sigma = D (eps - eps0)
// Element stiffness and thermal load:
//     K_e = A B^T D B,   f_e = A B^T D eps0
// The eps_zz equation is the axial force balance, sum of A sigma_zz = axial force.
// A pressure p on a boundary edge of length L with outward normal n puts -p n L / 2 on each of its nodes.

namespace {

using Mat4  = Eigen::Matrix4d;
using Mat47 = Eigen::Matrix<double, 4, 7>;
using Vec4  = Eigen::Vector4d;

Mat4 elasticity_D(double E, double nu)
{
    const double lam{ E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)) };
    const double mu{ E / (2.0 * (1.0 + nu)) };

    Mat4 D;
    D << lam + 2 * mu, lam,          0.0, lam,
         lam,          lam + 2 * mu, 0.0, lam,
         0.0,          0.0,          mu,  0.0,
         lam,          lam,          0.0, lam + 2 * mu;
    return D;
}

// Strain-displacement matrix and area of a triangle
Mat47 strain_matrix(const Mesh& mesh, const std::array<int, 3>& tri, double& area)
{
    double x[3], y[3];
    for (int i = 0; i < 3; ++i)
    {
        x[i] = mesh.nodes(tri[i], 0);
        y[i] = mesh.nodes(tri[i], 1);
    }

    const double twoA{ (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]) };
    area = 0.5 * std::abs(twoA);

    if (area <= 0.0)
        throw std::runtime_error("area under 0.0");

    const double b[3] = {y[1] - y[2], y[2] - y[0], y[0] - y[1]};
    const double c[3] = {x[2] - x[1], x[0] - x[2], x[1] - x[0]};

    Mat47 B = Mat47::Zero();
    for (int i = 0; i < 3; ++i)
    {
        B(0, 2 * i)     = b[i] / twoA;
        B(1, 2 * i + 1) = c[i] / twoA;
        B(2, 2 * i)     = c[i] / twoA;
        B(2, 2 * i + 1) = b[i] / twoA;
    }
    B(3, 6) = 1.0;
    return B;
}

Vec4 thermal_strain(double T, const Material& mat)
{
    return mat.alpha * (T - mat.T_ref) * Vec4(1.0, 1.0, 0.0, 1.0);
}

// Third node of the triangle owning each edge, keyed by the sorted node pair
std::unordered_map<long long, int> edge_opposite_node(const Mesh& mesh)
{
    std::unordered_map<long long, int> out;
    const long long n{ mesh.nodes.rows() };

    for (const auto& tri : mesh.triangles)
    {
        for (int i = 0; i < 3; ++i)
        {
            const int a = tri[i], b = tri[(i + 1) % 3];
            out[std::min(a, b) * n + std::max(a, b)] = tri[(i + 2) % 3];
        }
    }
    return out;
}

} // namespace

Eigen::VectorXd element_temperature(const Mesh& mesh, const Eigen::VectorXd& T)
{
    Eigen::VectorXd Te(mesh.triangles.size());
    for (std::size_t e = 0; e < mesh.triangles.size(); ++e)
    {
        const auto& tri = mesh.triangles[e];
        Te(e) = (T(tri[0]) + T(tri[1]) + T(tri[2])) / 3.0;
    }
    return Te;
}

Displacement solve_displacement(const Mesh& mesh, const Eigen::VectorXd& T, const Material& mat, const Loads& loads)
{
    const int n_nodes = static_cast<int>(mesh.nodes.rows());
    const Eigen::VectorXd Te = element_temperature(mesh, T);

    std::vector<bool> used(n_nodes, false);
    for (const auto& tri : mesh.triangles)
    {
        for (int n : tri)
        {
            used[n] = true;
        }
    }

    const int a = mesh.triangles.front()[0];
    int b = a;
    for (int n = 0; n < n_nodes; ++n)
    {
        if (used[n] && std::abs(mesh.nodes(n, 0) - mesh.nodes(a, 0)) > std::abs(mesh.nodes(b, 0) - mesh.nodes(a, 0)))
            b = n;
    }

    if (b == a)
        throw std::runtime_error("cannot place supports, mesh has no extent in x");

    // Number the free dofs, dof 2n is u_x and 2n + 1 is u_y of node n, the last one is eps_zz
    std::vector<int> free_index(2 * n_nodes + 1, -1);
    int n_free = 0;

    for (int d = 0; d < 2 * n_nodes; ++d)
    {
        const bool pinned = d == 2 * a || d == 2 * a + 1 || d == 2 * b + 1;
        if (used[d / 2] && !pinned)
            free_index[d] = n_free++;
    }
    const int ez = n_free++;
    free_index[2 * n_nodes] = ez;

    // Assemble
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(49 * mesh.triangles.size());
    Eigen::VectorXd rhs = Eigen::VectorXd::Zero(n_free);

    for (std::size_t e = 0; e < mesh.triangles.size(); ++e)
    {
        const auto& tri = mesh.triangles[e];

        double area;
        const Mat47 B = strain_matrix(mesh, tri, area);
        const Mat4 D = elasticity_D(mat.E, mat.nu);

        const Eigen::Matrix<double, 7, 7> Ke = area * B.transpose() * D * B;
        const Eigen::Matrix<double, 7, 1> fe = area * B.transpose() * D * thermal_strain(Te(e), mat);

        int dof[7];
        for (int i = 0; i < 6; ++i)
            dof[i] = free_index[2 * tri[i / 2] + i % 2];
        dof[6] = ez;

        for (int i = 0; i < 7; ++i)
        {
            if (dof[i] < 0)
                continue; // pinned row

            rhs(dof[i]) += fe(i);
            for (int j = 0; j < 7; ++j)
            {
                if (dof[j] >= 0)
                    triplets.emplace_back(dof[i], dof[j], Ke(i, j)); // pinned dofs are zero, nothing moves to rhs
            }
        }
    }

    // Axial force
    rhs(ez) += loads.axial_force;

    // Pressures
    const auto opposite = edge_opposite_node(mesh);
    const long long n{ n_nodes };

    for (const auto& [name, p] : loads.pressure)
    {
        const int tag = mesh.physical_names.at(name);
        for (std::size_t e = 0; e < mesh.lines.size(); ++e)
        {
            if (mesh.line_tags[e] != tag)
                continue;

            const int n0 = mesh.lines[e][0], n1 = mesh.lines[e][1];
            const int c = opposite.at(std::min(n0, n1) * n + std::max(n0, n1));

            // Normal scaled by the edge length, flipped to point out of the solid
            Eigen::Vector2d nL(mesh.nodes(n1, 1) - mesh.nodes(n0, 1), mesh.nodes(n0, 0) - mesh.nodes(n1, 0));
            const Eigen::Vector2d mid = 0.5 * (mesh.nodes.row(n0) + mesh.nodes.row(n1)).transpose();
            if (nL.dot(mid - mesh.nodes.row(c).transpose()) < 0.0)
                nL = -nL;

            for (int node : {n0, n1})
            {
                for (int k = 0; k < 2; ++k)
                {
                    const int fi = free_index[2 * node + k];
                    if (fi >= 0)
                        rhs(fi) -= 0.5 * p * nL(k);
                }
            }
        }
    }

    Eigen::SparseMatrix<double> K(n_free, n_free);
    K.setFromTriplets(triplets.begin(), triplets.end());

    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver(K);

    if (solver.info() != Eigen::Success)
        throw std::runtime_error("factorisation failed");

    const Eigen::VectorXd uf = solver.solve(rhs);

    Displacement out{Eigen::MatrixX2d::Zero(n_nodes, 2), uf(ez)};
    for (int d = 0; d < 2 * n_nodes; ++d)
    {
        if (free_index[d] >= 0)
            out.u(d / 2, d % 2) = uf(free_index[d]);
    }
    return out;
}

Stress compute_stress(const Mesh& mesh, const Eigen::VectorXd& T, const Displacement& disp, const Material& mat)
{
    const auto n_cells = static_cast<Eigen::Index>(mesh.triangles.size());
    const Eigen::VectorXd Te = element_temperature(mesh, T);

    Stress s{Eigen::VectorXd(n_cells), Eigen::VectorXd(n_cells), Eigen::VectorXd(n_cells), Eigen::VectorXd(n_cells)};

    for (Eigen::Index e = 0; e < n_cells; ++e)
    {
        const auto& tri = mesh.triangles[e];

        double area;
        const Mat47 B = strain_matrix(mesh, tri, area);

        Eigen::Matrix<double, 7, 1> ue;
        for (int i = 0; i < 3; ++i)
        {
            ue(2 * i)     = disp.u(tri[i], 0);
            ue(2 * i + 1) = disp.u(tri[i], 1);
        }
        ue(6) = disp.eps_zz;

        const Vec4 sigma = elasticity_D(mat.E, mat.nu) * (B * ue - thermal_strain(Te(e), mat));

        s.xx(e) = sigma(0);
        s.yy(e) = sigma(1);
        s.xy(e) = sigma(2);
        s.zz(e) = sigma(3);
    }
    return s;
}

Eigen::VectorXd von_mises(const Stress& s)
{
    const Eigen::ArrayXd d1 = s.xx - s.yy, d2 = s.yy - s.zz, d3 = s.zz - s.xx;
    return (0.5 * (d1.square() + d2.square() + d3.square()) + 3.0 * s.xy.array().square()).sqrt();
}

Eigen::VectorXd hoop_stress(const Mesh& mesh, const Stress& s)
{
    Eigen::VectorXd out(s.xx.size());
    for (Eigen::Index e = 0; e < out.size(); ++e)
    {
        const auto& tri = mesh.triangles[e];
        const double x{ (mesh.nodes(tri[0], 0) + mesh.nodes(tri[1], 0) + mesh.nodes(tri[2], 0)) / 3.0 };
        const double y{ (mesh.nodes(tri[0], 1) + mesh.nodes(tri[1], 1) + mesh.nodes(tri[2], 1)) / 3.0 };
        const double th{ std::atan2(y, x) };
        const double c{ std::cos(th) }, sn{ std::sin(th) };

        out(e) = s.xx(e) * sn * sn + s.yy(e) * c * c - 2.0 * s.xy(e) * sn * c;
    }
    return out;
}
