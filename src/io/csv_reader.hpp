#pragma once
#include <string>
#include <vector>

// A comma separated table with one header row. Blank lines and lines starting with # are skipped.
struct CsvTable {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;

    const std::string& text(std::size_t row, const std::string& column) const;
    double number(std::size_t row, const std::string& column) const;
    std::vector<double> numbers(const std::string& column) const;
};

CsvTable read_csv(const std::string& path);

// Linear interpolation of y(x), x ascending. Throws outside the range of x.
double interpolate(const std::vector<double>& x, const std::vector<double>& y, double at);
