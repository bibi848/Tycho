#include "io/csv_reader.hpp"

#include <algorithm>
#include <fstream>
#include <sstream>
#include <stdexcept>

const std::string& CsvTable::text(std::size_t row, const std::string& column) const
{
    const auto it = std::find(header.begin(), header.end(), column);
    if (it == header.end())
        throw std::runtime_error("csv has no column '" + column + "'");
    return rows.at(row).at(it - header.begin());
}

double CsvTable::number(std::size_t row, const std::string& column) const
{
    return std::stod(text(row, column));
}

std::vector<double> CsvTable::numbers(const std::string& column) const
{
    std::vector<double> out;
    for (std::size_t r = 0; r < rows.size(); ++r)
        out.push_back(number(r, column));
    return out;
}

CsvTable read_csv(const std::string& path)
{
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("cannot read " + path);

    CsvTable table;
    std::string line;
    while (std::getline(in, line))
    {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.empty() || line[0] == '#')
            continue;

        std::vector<std::string> cells;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ','))
            cells.push_back(cell);

        if (table.header.empty())
            table.header = cells;
        else if (cells.size() == table.header.size())
            table.rows.push_back(cells);
        else
            throw std::runtime_error("wrong number of columns in " + path + ": " + line);
    }
    return table;
}

double interpolate(const std::vector<double>& x, const std::vector<double>& y, double at)
{
    for (std::size_t i = 1; i < x.size(); ++i)
    {
        if (at >= x[i - 1] && at <= x[i])
            return y[i - 1] + (y[i] - y[i - 1]) * (at - x[i - 1]) / (x[i] - x[i - 1]);
    }
    throw std::runtime_error("interpolation outside the data range");
}
