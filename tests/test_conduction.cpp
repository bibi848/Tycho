// Patch test on the unit square (meshes/plate.geo):
//   T = 100 on Left (x = 0), T = 300 on Right (x = 1), Top/Bottom insulated.
// The exact solution T = 100 + 200 x is linear, so P1 elements must reproduce it
// to round-off on any mesh, including the graded one in plate.geo.

#include <cmath>
#include <iostream>
#include "mesh/gmsh_reader.hpp"
#include "thermal/conduction.hpp"

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "usage: test_conduction plate.msh\n"; return 1; }

    const Mesh mesh = read_gmsh(argv[1]);
    const Eigen::VectorXd T =
        solve_steady_conduction(mesh, {{"Left", 100.0}, {"Right", 300.0}});

    double max_err = 0.0;
    for (Eigen::Index i = 0; i < T.size(); ++i) {
        const double exact = 100.0 + 200.0 * mesh.nodes(i, 0);
        max_err = std::max(max_err, std::abs(T(i) - exact));
    }

    std::cout << mesh.nodes.rows() << " nodes, max error = " << max_err << '\n';
    return max_err < 1e-9 ? 0 : 1;
}
