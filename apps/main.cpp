// Steady thermal distribution in a regen channel unit cell (meshes/channel.geo).
//
// Usage (from the repo root): ./build/tycho_main [mesh.msh] [output.vtu]

#include <iostream>
#include <map>
#include <string>

#include "io/vtu_writer.hpp"
#include "mesh/gmsh_reader.hpp"
#include "thermal/conduction.hpp"

int main(int argc, char** argv) {
    const std::string mesh_path = argc > 1 ? argv[1] : "build/meshes/channel.msh";
    const std::string out_path  = argc > 2 ? argv[2] : "build/channel_T.vtu";

    // Wall temperatures, K
    const std::map<std::string, double> bcs = {
        {"Hot Gas",      651.0}, // T_wg, hot-gas side wall
        {"Coolant Wall", 625.0}, // T_wc, channel wall
        // {"Outer",        260.0}, // T_out, outer jacket surface
    };

    const Mesh mesh = read_gmsh(mesh_path);
    std::cout << "Read " << mesh.nodes.rows() << " nodes, "
                  << mesh.triangles.size() << " triangles from " << mesh_path << '\n';

    const Eigen::VectorXd T = solve_steady_conduction(mesh, bcs);
    std::cout << "T min = " << T.minCoeff() << " K, max = " << T.maxCoeff() << " K\n";

    write_vtu(out_path, mesh, "Temperature", T);
    std::cout << "Wrote " << out_path << '\n';

    return 0;
}
