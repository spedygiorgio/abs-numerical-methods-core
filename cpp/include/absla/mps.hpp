// mps.hpp - read linear programs from MPS files and convert them to the standard form of
// linear_programming.hpp.
//
// MPS is the format of the classical test collections (Netlib).  The file lists, in this order:
//   ROWS      name and type of each row: N = objective, E: =, L: <=, G: >=
//   COLUMNS   the non-zero coefficients, column by column
//   RHS       right-hand sides (on the objective row: MINUS the constant of the objective)
//   RANGES    turns a row into a double inequality  lo <= a^T x <= hi
//   BOUNDS    bounds of the variables (default 0 <= x < infinity)
//
// LIMITS: names must not contain spaces; integer variables and quadratic terms are not supported.
#pragma once
#include <istream>
#include <limits>
#include <sstream>
#include <unordered_map>
#include <utility>

#include "linear_programming.hpp"

namespace absla {

// Read an MPS file (minimisation) and return the equivalent  min c^T x, A x = b, 0 <= x <= u.
//   * a variable with a finite lower bound is shifted, x = lo + x';
//   * one with only an upper bound is reflected, x = up - x';
//   * a free variable becomes the difference of two non-negative ones;
//   * a fixed variable is replaced by its value;
//   * each inequality row gets a slack variable.
// The optimal value of the result equals that of the file (StandardLp::offset takes care of the constants).
inline StandardLp read_mps(std::istream& in) {
    const double inf = std::numeric_limits<double>::infinity();
    struct Column { std::vector<std::pair<std::size_t, double>> entries; double cost = 0, lo = 0, up = 0; };
    std::vector<char> type;                      // E, L or G, one per constraint
    Vector rhs, range;                           // range[i] = NaN when the row has none
    std::vector<Column> cols;
    std::unordered_map<std::string, std::size_t> row_of, col_of;
    std::unordered_map<std::string, bool> other_objective;   // extra N rows are ignored
    std::string objective, section, line;
    double constant = 0;

    auto fail = [&](const std::string& why) { throw std::runtime_error("read_mps: " + why + " in line: " + line); };
    // One (row name, value) pair of the sections COLUMNS, RHS and RANGES.
    auto each_pair = [&](const std::vector<std::string>& f, std::size_t first, auto&& use) {
        for (std::size_t k = first; k + 1 < f.size(); k += 2) {
            if (other_objective.count(f[k])) continue;
            const bool obj = f[k] == objective;
            if (!obj && !row_of.count(f[k])) fail("unknown row " + f[k]);
            use(obj, obj ? 0 : row_of[f[k]], std::stod(f[k + 1]));
        }
    };
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '*') continue;
        std::istringstream words(line);
        std::vector<std::string> f;
        for (std::string s; words >> s;) f.push_back(s);
        if (f.empty()) continue;
        if (line[0] != ' ' && line[0] != '\t') {              // a section header starts in column 1
            section = f[0];
            if (section == "ENDATA") break;
            if (section != "NAME" && section != "ROWS" && section != "COLUMNS" && section != "RHS" &&
                section != "RANGES" && section != "BOUNDS")
                fail("unsupported section " + section);
            continue;
        }
        if (section == "ROWS") {
            if (f.size() < 2) fail("bad row");
            if (f[0] == "N") {
                if (objective.empty()) objective = f[1];
                else other_objective[f[1]] = true;
            } else {
                row_of[f[1]] = type.size();
                type.push_back(f[0][0]);
                rhs.push_back(0);
                range.push_back(std::nan(""));
            }
        } else if (section == "COLUMNS") {
            if (f.size() >= 3 && f[1] == "'MARKER'") fail("integer variables are not supported");
            if (!col_of.count(f[0])) {
                col_of[f[0]] = cols.size();
                cols.emplace_back();
                cols.back().up = inf;
            }
            Column& col = cols[col_of[f[0]]];
            each_pair(f, 1, [&](bool obj, std::size_t i, double v) {
                if (obj) col.cost += v;
                else col.entries.push_back({i, v});
            });
        } else if (section == "RHS") {                       // the name of the vector may be missing
            each_pair(f, f.size() % 2, [&](bool obj, std::size_t i, double v) { (obj ? constant : rhs[i]) = obj ? -v : v; });
        } else if (section == "RANGES") {
            each_pair(f, f.size() % 2, [&](bool obj, std::size_t i, double v) { if (!obj) range[i] = v; });
        } else if (section == "BOUNDS") {                    // fields: type [vector name] column [value]
            const bool has_value = f[0] != "FR" && f[0] != "MI" && f[0] != "PL";
            // Without a value the column name is the last field, unless an (ignored) value follows it.
            std::size_t at = has_value ? f.size() - 2 : f.size() - 1;
            if (!has_value && f.size() == 4) at = 2;
            if (at < 1 || at >= f.size() || !col_of.count(f[at])) fail("unknown column");
            Column& col = cols[col_of[f[at]]];
            const double v = has_value ? std::stod(f[at + 1]) : 0;
            if (f[0] == "UP") {
                col.up = v;
                if (v < 0 && col.lo == 0) col.lo = -inf;     // traditional convention
            } else if (f[0] == "LO") col.lo = v;
            else if (f[0] == "FX") col.lo = col.up = v;
            else if (f[0] == "FR") col.lo = -inf, col.up = inf;
            else if (f[0] == "MI") col.lo = -inf;
            else if (f[0] == "PL") col.up = inf;
            else fail("unsupported bound " + f[0]);
        }
    }
    if (section != "ENDATA") throw std::runtime_error("read_mps: ENDATA not found");

    // ---- conversion ------------------------------------------------------------------------------------
    const std::size_t m = type.size();
    struct Entry { std::size_t i, j; double v; };
    std::vector<Entry> entries;
    StandardLp lp;
    lp.offset = constant;
    // Add a standard variable  x' in [0, up]  with x = base + sign * x'.
    auto add = [&](const Column& col, double sign, double up) {
        for (auto [i, v] : col.entries) entries.push_back({i, lp.c.size(), sign * v});
        lp.c.push_back(sign * col.cost);
        lp.u.push_back(up);
    };
    for (const Column& col : cols) {
        if (col.lo > col.up) throw std::runtime_error("read_mps: contradictory bounds");
        const double base = std::isfinite(col.lo) ? col.lo : std::isfinite(col.up) ? col.up : 0.0;
        for (auto [i, v] : col.entries) rhs[i] -= v * base;
        lp.offset += col.cost * base;
        if (col.lo == col.up) continue;                      // fixed: only its value matters
        if (std::isfinite(col.lo)) add(col, 1, col.up - col.lo);
        else if (std::isfinite(col.up)) add(col, -1, inf);
        else add(col, 1, inf), add(col, -1, inf);
    }
    for (std::size_t i = 0; i < m; ++i) {
        // Row activity in [rhs - below, rhs + above].
        double below = type[i] == 'L' ? inf : 0, above = type[i] == 'G' ? inf : 0;
        if (!std::isnan(range[i])) {
            const double r = std::fabs(range[i]);
            if (type[i] == 'L') below = r;
            else if (type[i] == 'G') above = r;
            else (range[i] < 0 ? below : above) = r;
        }
        if (below == 0 && above == 0) continue;              // an equation: no slack
        Column slack;
        slack.entries.push_back({i, above == 0 ? 1.0 : -1.0});
        add(slack, 1, above == 0 ? below : above);
    }
    lp.b = rhs;
    lp.A = Matrix(m, lp.c.size(), 0.0);
    for (const Entry& e : entries) lp.A(e.i, e.j) += e.v;
    return lp;
}

}  // namespace absla
