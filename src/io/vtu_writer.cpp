#include "io/vtu_writer.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace {

void write_fields(std::ofstream& out, const std::string& tag, const Fields& fields)
{
    out << "<" << tag << ">\n";

    for (const auto& [name, field] : fields)
    {
        out << "<DataArray type=\"Float64\" Name=\"" << name << "\" format=\"ascii\">\n";

        for (Eigen::Index i = 0; i < field.size(); ++i)
            out << field(i) << '\n';

        out << "</DataArray>\n";
    }

    out << "</" << tag << ">\n";
}

} // namespace

void write_vtu(const std::string& path, const Mesh& mesh, const std::string& field_name, const Eigen::VectorXd& field) {
    write_vtu(path, mesh, Fields{{field_name, field}});
}

void write_vtu(const std::string& path, const Mesh& mesh, const Fields& point_fields, const Fields& cell_fields) {
    std::ofstream out(path);

    if (!out)
        throw std::runtime_error("cannot write " + path);

    const auto n_points{ mesh.nodes.rows() };
    const auto n_cells{ mesh.triangles.size() };
    constexpr int VTK_TRIANGLE = 5;

    out << std::setprecision(10);
    out << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
        << "<UnstructuredGrid>\n"
        << "<Piece NumberOfPoints=\"" << n_points << "\" NumberOfCells=\"" << n_cells << "\">\n";

    write_fields(out, "PointData", point_fields);
    write_fields(out, "CellData", cell_fields);

    out << "<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";

    for (Eigen::Index i = 0; i < n_points; ++i)
        out << mesh.nodes(i, 0) << ' ' << mesh.nodes(i, 1) << " 0\n";

    out << "</DataArray>\n</Points>\n";

    out << "<Cells>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";

    for (const auto& t : mesh.triangles)
        out << t[0] << ' ' << t[1] << ' ' << t[2] << '\n';

    out << "</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";

    for (std::size_t e = 1; e <= n_cells; ++e)
        out << 3 * e << '\n';

    out << "</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";

    for (std::size_t e = 0; e < n_cells; ++e)
        out << VTK_TRIANGLE << '\n';

    out << "</DataArray>\n</Cells>\n";

    out << "</Piece>\n</UnstructuredGrid>\n</VTKFile>\n";
}
