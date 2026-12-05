#pragma once
#include <array>
#include <map>
#include <string>
#include <vector>
#include <Eigen/Dense>

// A 2D linear triangle mesh read from a gmsh ASCII .msh (format 2.2) file.
struct Mesh {
    // Node coordinates, one row per node: (x, y). z is ignored.
    Eigen::MatrixX2d nodes;

    // Triangles as zero-based node indices.
    std::vector<std::array<int, 3>> triangles;

    // Boundary line elements as zero-based node indices, plus the physical tag of each.
    std::vector<std::array<int, 2>> lines;
    std::vector<int> line_tags;

    // Physical group name -> physical tag (e.g. "Hot Gas" -> 4).
    std::map<std::string, int> physical_names;

    // Zero-based indices of all nodes lying on the named physical curve.
    std::vector<int> nodes_on(const std::string& name) const;
};

// Read a gmsh .msh file in ASCII format 2.2.
// Only point, 2-node line and 3-node triangle elements are accepted.
Mesh read_gmsh(const std::string& path);
