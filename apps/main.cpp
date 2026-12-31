// Steady thermal distribution and thermal + pressure + thrust stress at each station along the nozzle.
#include <algorithm>
#include <exception>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "io/csv_reader.hpp"
#include "io/vtu_writer.hpp"
#include "mesh/gmsh_reader.hpp"
#include "structural/thermal_stress.hpp"
#include "thermal/conduction.hpp"

namespace {

// Units: mm, N, MPa, K
constexpr double THRUST = 8.0e3; // N, compressive

void run_station(const CsvTable& stations, std::size_t row, const CsvTable& alloy)
{
    const std::string name = stations.text(row, "name");
    const double T_wg = stations.number(row, "T_wg_K");
    const double T_wc = stations.number(row, "T_wc_K");

    const std::map<std::string, double> bcs = {
        {"Hot Gas",      T_wg},
        {"Coolant Wall", T_wc},
    };

    // LPBF AlSi10Mg
    const std::vector<double> T_test = alloy.numbers("test_temperature_celsius");
    const double E     = 1e3 * interpolate(T_test, alloy.numbers("elastic_modulus_gpa"), 0.5 * (T_wg + T_wc) - 273.15);
    const double yield = interpolate(T_test, alloy.numbers("yieldstress_mpa"), T_wg - 273.15);
    const Material mat{
        E,      // MPa
        0.33,   // nu
        27.0e-6,// alpha, 1/K
        293.0,  // T_ref, K
    };

    const Loads loads{
        {
            {"Hot Gas",      stations.number(row, "p_gas_MPa")},
            {"Coolant Wall", stations.number(row, "p_coolant_MPa")},
        },
        -THRUST,
    };

    const Mesh mesh = read_gmsh("build/meshes/" + name + ".msh");
    std::cout << "== " << name << ", x = " << stations.text(row, "x_mm") << " mm ==\n"
              << mesh.nodes.rows() << " nodes, " << mesh.triangles.size() << " triangles\n"
              << "E = " << E << " MPa, yield = " << yield << " MPa\n";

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

    const std::string out_path = "build/" + name + ".vtu";
    write_vtu(out_path, mesh,
              {{"Temperature", T}, {"u_x", disp.u.col(0)}, {"u_y", disp.u.col(1)}},
              {{"sigma_xx", s.xx}, {"sigma_yy", s.yy}, {"sigma_xy", s.xy}, {"sigma_zz", s.zz},
               {"sigma_hoop", hoop}, {"von_Mises", vm}, {"safety_factor", sf}});
    std::cout << "Wrote " << out_path << "\n\n";
}

} // namespace

int main(int argc, char** argv) {
    try
    {
        const CsvTable stations = read_csv("Data_Analysis/stations.csv");
        const CsvTable alloy = read_csv("Data_Analysis/AlSi10Mg_properties.csv");

        std::vector<std::string> wanted(argv + 1, argv + argc);
        std::vector<std::string> known;
        for (std::size_t r = 0; r < stations.rows.size(); ++r)
            known.push_back(stations.text(r, "name"));
        if (wanted.empty())
            wanted = known;

        for (const auto& name : wanted)
        {
            const auto it = std::find(known.begin(), known.end(), name);
            if (it == known.end())
                throw std::runtime_error("no station named '" + name + "' in stations.csv");
            run_station(stations, it - known.begin(), alloy);
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "error: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
