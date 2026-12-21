// Patch tests on unit square, generalised plane strain.
// 1. A uniform temperature rise on a free body expands freely: no stress, eps_zz = alpha dT.
// 2. An axial force F alone gives a uniform sigma_zz = F / area.
// 3. A pressure p on all four sides gives sigma_xx = sigma_yy = -p, and sigma_zz = 0 with no axial force.

#include <cmath>
#include <iostream>
#include "mesh/gmsh_reader.hpp"
#include "structural/thermal_stress.hpp"

namespace {

double max_error(const Stress& s, double xx, double yy, double zz)
{
    double err = 0.0;
    for (Eigen::Index e = 0; e < s.xx.size(); ++e)
    {
        err = std::max({err, std::abs(s.xx(e) - xx), std::abs(s.yy(e) - yy), std::abs(s.xy(e)),
                        std::abs(s.zz(e) - zz)});
    }
    return err;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2)
    {
        std::cerr << "usage: test_thermal_stress plate.msh\n"; return 1;
    }

    const Mesh mesh = read_gmsh(argv[1]);
    const Material mat{70.0e3, 0.33, 23.0e-6, 293.0};
    const double dT = 100.0;

    const Eigen::VectorXd T_hot  = Eigen::VectorXd::Constant(mesh.nodes.rows(), mat.T_ref + dT);
    const Eigen::VectorXd T_cold = Eigen::VectorXd::Constant(mesh.nodes.rows(), mat.T_ref);

    // 1. Free thermal expansion
    const Displacement d1 = solve_displacement(mesh, T_hot, mat, {{}, 0.0});
    const double err1 = std::max(max_error(compute_stress(mesh, T_hot, d1, mat), 0.0, 0.0, 0.0),
                                 mat.E * std::abs(d1.eps_zz - mat.alpha * dT));

    // 2. Axial force on the unit square
    const double F = 50.0;
    const Displacement d2 = solve_displacement(mesh, T_cold, mat, {{}, F});
    const double err2 = max_error(compute_stress(mesh, T_cold, d2, mat), 0.0, 0.0, F);

    // 3. Uniform pressure on all sides
    const double p = 3.0;
    const Displacement d3 = solve_displacement(mesh, T_cold, mat, {{{"Left", p}, {"Right", p}, {"Top", p}, {"Bottom", p}}, 0.0});
    const double err3 = max_error(compute_stress(mesh, T_cold, d3, mat), -p, -p, 0.0);

    std::cout << mesh.triangles.size() << " triangles, max stress error: free expansion = " << err1 << ", axial force = " << err2
              << ", pressure = " << err3 << '\n';
    return std::max({err1, err2, err3}) < 1e-8 ? 0 : 1;
}
