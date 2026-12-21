#pragma once
#include <map>
#include <string>
#include <Eigen/Dense>
#include "mesh/gmsh_reader.hpp"

// Linear thermoelastic stress in a 2D cross-section under generalised plane strain:
// the section may stretch uniformly along the axis (eps_zz constant) and carries a net axial force.
// Units must be consistent, e.g. mm, N, MPa.

struct Material {
    double E;     // Young's modulus
    double nu;    // Poisson's ratio
    double alpha; // coefficient of thermal expansion, 1/K
    double T_ref; // stress-free temperature, K
};

struct Loads {
    std::map<std::string, double> pressure; // pressure pushing on that wall
    double axial_force;                     // net force along the axis, positive in tension
};

struct Displacement {
    Eigen::MatrixX2d u; // nodal (u_x, u_y)
    double eps_zz;      // uniform axial strain
};

// Constant stress per triangle (P1 elements give constant strain).
struct Stress {
    Eigen::VectorXd xx, yy, xy, zz;
};

Displacement solve_displacement(const Mesh& mesh, const Eigen::VectorXd& T, const Material& mat, const Loads& loads);

Stress compute_stress(const Mesh& mesh, const Eigen::VectorXd& T, const Displacement& disp, const Material& mat);

Eigen::VectorXd von_mises(const Stress& s);

// Tangential stress about the origin, sigma_tt
Eigen::VectorXd hoop_stress(const Mesh& mesh, const Stress& s);

// Mean nodal temperature of each triangle.
Eigen::VectorXd element_temperature(const Mesh& mesh, const Eigen::VectorXd& T);
