// Steady thermal distribution and thermal + pressure stress
#include <iostream>
#include <map>
#include <string>

#include "io/vtu_writer.hpp"
#include "mesh/gmsh_reader.hpp"
#include "structural/thermal_stress.hpp"
#include "thermal/conduction.hpp"

int main(int argc, char** argv) {
    const std::string mesh_path = argc > 1 ? argv[1] : "build/meshes/cross_section.msh";
    const std::string out_path  = argc > 2 ? argv[2] : "build/cross_section.vtu";

    // Units: mm, N, MPa, K
    const std::map<std::string, double> bcs = {
        {"Hot Gas",      553.48}, // T_wg
        {"Coolant Wall", 497.73}, // T_wc
    };

    // LPBF AlSi10Mg
    const Material mat{
        63.2e3, // E, MPa
        0.33,   // nu
        27.0e-6,// alpha, 1/K
        293.0,  // T_ref, K
    };
    const double yield{ 94.4 }; // MPa

    const Loads loads{
        {
            {"Hot Gas",      2.2728}, // p_g, MPa, gas pressure
            {"Coolant Wall", 4.769},  // p_l, MPa, coolant pressure
        },
        8.0e3, // thrust, N
    };

    const Mesh mesh = read_gmsh(mesh_path);
    std::cout << "Read " << mesh.nodes.rows() << " nodes, "
                  << mesh.triangles.size() << " triangles from " << mesh_path << '\n';

    const Eigen::VectorXd T = solve_steady_conduction(mesh, bcs);
    std::cout << "T min = " << T.minCoeff() << " K, max = " << T.maxCoeff() << " K\n";

    const Displacement disp = solve_displacement(mesh, T, mat, loads);
    const Stress s = compute_stress(mesh, T, disp, mat);
    const Eigen::VectorXd vm = von_mises(s);
    const Eigen::VectorXd hoop = hoop_stress(mesh, s);
    const Eigen::VectorXd sf = yield / vm.array();

    std::cout << "eps_zz = " << disp.eps_zz << '\n'
              << "hoop min = " << hoop.minCoeff() << " MPa, max = " << hoop.maxCoeff() << " MPa\n"
              << "axial min = " << s.zz.minCoeff() << " MPa, max = " << s.zz.maxCoeff() << " MPa\n"
              << "von Mises max = " << vm.maxCoeff() << " MPa, min safety factor = " << sf.minCoeff() << '\n';

    write_vtu(out_path, mesh,
              {{"Temperature", T}, {"u_x", disp.u.col(0)}, {"u_y", disp.u.col(1)}},
              {{"sigma_xx", s.xx}, {"sigma_yy", s.yy}, {"sigma_xy", s.xy}, {"sigma_zz", s.zz},
               {"sigma_hoop", hoop}, {"von_Mises", vm}, {"safety_factor", sf}});
    std::cout << "Wrote " << out_path << '\n';

    return 0;
}
