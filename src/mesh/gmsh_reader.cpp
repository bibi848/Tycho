#include "mesh/gmsh_reader.hpp"

#include <algorithm>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace {

// gmsh element type codes we understand.
constexpr int GMSH_LINE     = 1;
constexpr int GMSH_TRIANGLE = 2;
constexpr int GMSH_POINT    = 15;

void expect(std::istream& in, const std::string& token) {
    std::string s;
    in >> s;
    if (s != token)
        throw std::runtime_error("msh: expected '" + token + "', got '" + s + "'");
}

} // namespace

std::vector<int> Mesh::nodes_on(const std::string& name) const {
    auto it = physical_names.find(name);
    if (it == physical_names.end())
        throw std::runtime_error("mesh has no physical group named '" + name + "'");

    std::vector<int> out;
    for (std::size_t e = 0; e < lines.size(); ++e)
        if (line_tags[e] == it->second)
            out.insert(out.end(), lines[e].begin(), lines[e].end());

    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

Mesh read_gmsh(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open mesh file: " + path);

    Mesh mesh;
    std::unordered_map<long, int> id_to_index; // gmsh node ids need not be contiguous

    std::string section;
    while (in >> section) {
        if (section == "$MeshFormat") {
            double version; int file_type, data_size;
            in >> version >> file_type >> data_size;
            if (version < 2.0 || version >= 3.0 || file_type != 0)
                throw std::runtime_error("msh: only ASCII format 2.x is supported "
                                         "(set Mesh.MshFileVersion = 2.2 in the .geo)");
            expect(in, "$EndMeshFormat");
        }
        else if (section == "$PhysicalNames") {
            int n; in >> n;
            for (int i = 0; i < n; ++i) {
                int dim, tag; in >> dim >> tag;
                std::string rest;
                std::getline(in, rest);
                auto a = rest.find('"'), b = rest.rfind('"');
                if (a == std::string::npos || b == a)
                    throw std::runtime_error("msh: bad physical name line");
                mesh.physical_names[rest.substr(a + 1, b - a - 1)] = tag;
            }
            expect(in, "$EndPhysicalNames");
        }
        else if (section == "$Nodes") {
            int n; in >> n;
            mesh.nodes.resize(n, 2);
            for (int i = 0; i < n; ++i) {
                long id; double x, y, z;
                in >> id >> x >> y >> z;
                mesh.nodes(i, 0) = x;
                mesh.nodes(i, 1) = y;
                id_to_index[id] = i;
            }
            expect(in, "$EndNodes");
        }
        else if (section == "$Elements") {
            int n; in >> n;
            for (int i = 0; i < n; ++i) {
                long id; int type, ntags;
                in >> id >> type >> ntags;
                std::vector<int> tags(ntags);
                for (auto& t : tags) in >> t;
                int phys = ntags > 0 ? tags[0] : 0;

                auto node = [&]() {
                    long nid; in >> nid;
                    return id_to_index.at(nid);
                };

                if (type == GMSH_POINT) {
                    node();
                } else if (type == GMSH_LINE) {
                    mesh.lines.push_back({node(), node()});
                    mesh.line_tags.push_back(phys);
                } else if (type == GMSH_TRIANGLE) {
                    int a = node(), b = node(), c = node();
                    mesh.triangles.push_back({a, b, c});
                } else {
                    throw std::runtime_error("msh: unsupported element type " +
                                             std::to_string(type) +
                                             " (only linear triangles are supported)");
                }
            }
            expect(in, "$EndElements");
        }
        else if (!section.empty() && section[0] == '$' &&
                 section.rfind("$End", 0) != 0) {
            // Unknown section (e.g. $NodeData): skip to its end marker.
            std::string end = "$End" + section.substr(1), s;
            while (in >> s && s != end) {}
        }
    }

    if (mesh.nodes.rows() == 0 || mesh.triangles.empty())
        throw std::runtime_error("msh: no nodes or triangles found in " + path);
    return mesh;
}
