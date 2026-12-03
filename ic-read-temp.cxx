#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <fstream>
#include <vector>
#include "array2d.hpp"

#include "parameters.hpp"
#include "ic-read-temp.hpp"
#include "barycentric-fn.hpp"
#include "brc-interpolation.hpp"
#include "geometry.hpp"
#include "utils.hpp"

// A line with nothing to read: empty, only blanks, or a comment starting with '#'.
static bool skip_line(const std::string &line)
{
    const std::size_t first = line.find_first_not_of(" \t");
    return first == std::string::npos || line[first] == '#';
}

// Reads the n numbers of line into v; false if it has fewer or more, or one is not a number.
template <typename T>
static bool read_row(const std::string &line, int n, T *v)
{
    std::istringstream iss(line);
    for (int i=0; i<n; ++i)
        if (! (iss >> v[i])) return false;
    iss >> std::ws;
    return iss.eof();
}

// Calls row(line, lineno) on each line of the file that option names, without the '\r' that
// ends a line of a CRLF file, skipping those with nothing to read; exit 20 if it does not open.
template <typename F>
static void for_each_row(const std::string &filename, const char *option, F row)
{
    std::ifstream file(filename);
    if (! file)
        die_error(EXIT_IO_OPEN, "cannot open ", option, " '", filename, "'.");
    std::string line;
    for (int lineno = 1; std::getline(file, line); ++lineno) {
        if (! line.empty() && line.back() == '\r') line.pop_back();
        if (! skip_line(line)) row(line, lineno);
    }
}

// ic.temperature_option = 91: interpolates to the nodes a temperature given at the nodes of
// another mesh. ic.Nodes_filename holds NDIMS coordinates per line, ic.Connectivity_filename
// NODES_PER_ELEM node numbers per line (counted from 0 in the node file's order, either
// orientation), and ic.Temp_filename one temperature per line, in the node file's order.
void read_external_temperature(const Param &param,
                               const Variables &var,
                               double_vec &temperature)
{
    const std::string &nodes_file = param.ic.Nodes_filename, &temp_file = param.ic.Temp_filename,
        &conn_file = param.ic.Connectivity_filename;

    double_vec xs;
    for_each_row(nodes_file, "ic.Nodes_filename", [&](const std::string &line, int lineno) {
        double x[NDIMS];
        if (! read_row(line, NDIMS, x))
            die_error(EXIT_CONFIG_DATA, "line ", lineno, " of '", nodes_file, "' is not ", NDIMS,
                      " coordinates: \"", line, "\"");
        xs.insert(xs.end(), x, x + NDIMS);
    });
    const int nnodes = xs.size() / NDIMS;
    if (nnodes == 0)
        die_error(EXIT_CONFIG_DATA, "'", nodes_file, "' has no nodes.");
    array_t input_coord(nnodes);	// coord[node#][dim#];
    for (int n=0; n<nnodes; ++n)
        for (int d=0; d<NDIMS; ++d)
            input_coord[n][d] = xs[n * NDIMS + d];

    double_vec inputtemperature;
    for_each_row(temp_file, "ic.Temp_filename", [&](const std::string &line, int lineno) {
        double t;
        if (! read_row(line, 1, &t))
            die_error(EXIT_CONFIG_DATA, "line ", lineno, " of '", temp_file,
                      "' is not one temperature: \"", line, "\"");
        inputtemperature.push_back(t);
    });
    if (inputtemperature.size() != static_cast<std::size_t>(nnodes))
        die_error(EXIT_CONFIG_DATA, "'", temp_file, "' has ", inputtemperature.size(),
                  " temperatures for the ", nnodes, " nodes of '", nodes_file,
                  "': it needs one per node, in their order.");

    // The node numbers index the node list and the support arrays below, counting from 0.
    int_vec ns;
    for_each_row(conn_file, "ic.Connectivity_filename", [&](const std::string &line, int) {
        int n[NODES_PER_ELEM];
        bool is_bad = ! read_row(line, NODES_PER_ELEM, n);
        for (int l=0; l<NODES_PER_ELEM && ! is_bad; ++l)
            if (n[l] < 0 || n[l] >= nnodes) is_bad = true;
        if (is_bad)
            die_error(EXIT_CONFIG_DATA, "element ", ns.size() / NODES_PER_ELEM, " of '", conn_file,
                      "' is not ", NODES_PER_ELEM, " node numbers in [0, ", nnodes - 1,
                      "], the nodes of '", nodes_file, "' counted from 0: \"", line, "\"");
        ns.insert(ns.end(), n, n + NODES_PER_ELEM);
    });
    if (ns.empty())
        die_error(EXIT_CONFIG_DATA, "'", conn_file, "' has no elements.");

    /* Write nodes to conn_t connectivity(nelem).*/
    int nelem = ns.size() / NODES_PER_ELEM;
    conn_t input_connectivity(nelem);	// connectivity[elem#][0-NODES_PER_ELEM-1]
    int_vec input_sup_idx(nnodes + 1, 0);   // CSR row-pointers for the input mesh
    for (int m=0; m<nelem; ++m) {
        for (int l=0; l<NODES_PER_ELEM; ++l) {
            input_connectivity[m][l] = ns[m * NODES_PER_ELEM + l];
            input_sup_idx[input_connectivity[m][l] + 1]++;
        }
    }
    // prefix-sum the counts into start offsets, then fill
    for (int n=1; n<=nnodes; ++n) input_sup_idx[n] += input_sup_idx[n-1];
    // The interpolation looks a node up by its nearest input node, which must be in an element.
    for (int n=0; n<nnodes; ++n)
        if (input_sup_idx[n+1] == input_sup_idx[n]) {
            std::cerr << "Error: node " << n << " of ic.Nodes_filename is in no element of "
                      << "ic.Connectivity_filename\n";
            die(EXIT_CONFIG_DATA);
        }
    int_vec input_sup_arr(input_sup_idx[nnodes]);
    {
        int_vec cursor(input_sup_idx.begin(), input_sup_idx.end() - 1);
        for (int m=0; m<nelem; ++m) {
            ConstConnAccessor conn = input_connectivity[m];
            for (size_t l=0; l<NODES_PER_ELEM; ++l)
                input_sup_arr[cursor[conn[l]]++] = m;
        }
    }
    // lidx left empty: prepare_interpolation reads element ids only.
    Support input_support;
    input_support.arr_data.swap(input_sup_arr);
    input_support.idx_data.swap(input_sup_idx);
    input_support.rebind();
    double_vec volume(nelem);
    int_vec origin_node(nelem, 0);
    compute_volume(input_coord, input_connectivity, volume);
    #pragma acc wait
    // Signed volumes (2D areas signed by their nodes' turn); one within its rounding (Shewchuk's
    // orient bounds) is retaken from the node leaving the least, and refused if still within it.
    const double eps = std::numeric_limits<double>::epsilon();
    for (int m=0; m<nelem; ++m) {
        ConstConnAccessor conn = input_connectivity[m];
        double e[NDIMS][NDIMS];
#ifdef THREED
        const double bound = 8 * eps, scale = 6;
        auto orient = [&](double &det, double &terms) {
            const double t0 = e[1][1]*e[2][2], t1 = e[1][2]*e[2][1];
            const double t2 = e[1][2]*e[2][0], t3 = e[1][0]*e[2][2];
            const double t4 = e[1][0]*e[2][1], t5 = e[1][1]*e[2][0];
            det = e[0][0] * (t0 - t1) + e[0][1] * (t2 - t3) + e[0][2] * (t4 - t5);
            terms = std::fabs(e[0][0]) * (std::fabs(t0) + std::fabs(t1)) +
                    std::fabs(e[0][1]) * (std::fabs(t2) + std::fabs(t3)) +
                    std::fabs(e[0][2]) * (std::fabs(t4) + std::fabs(t5));
        };
        double det, terms;
        // compute_volume's differences 0-1, 1-2 and 2-3
        for (int i=0; i<3; ++i)
            for (int d=0; d<NDIMS; ++d)
                e[i][d] = input_coord[conn[i]][d] - input_coord[conn[i+1]][d];
        orient(det, terms);
        if (std::fabs(scale * volume[m]) > bound * terms && volume[m] != 0) continue;
#else
        const double bound = 4 * eps, scale = 2;
        auto orient = [&](double &det, double &terms) {
            const double t0 = e[0][0]*e[1][1], t1 = e[0][1]*e[1][0];
            det = t0 - t1;
            terms = std::fabs(t0) + std::fabs(t1);
        };
        double det, terms;
        // compute_volume's edges from node 0
        for (int i=0; i<2; ++i)
            for (int d=0; d<NDIMS; ++d)
                e[i][d] = input_coord[conn[i+1]][d] - input_coord[conn[0]][d];
        orient(det, terms);
        if (std::fabs(scale * volume[m]) > bound * terms && volume[m] != 0) {
            volume[m] = std::copysign(volume[m], det);
            continue;
        }
#endif
        // the edges from each node in turn: the determinant from an even node has the sign of
        // the order, that from an odd node the opposite
        double best = std::numeric_limits<double>::max(), signed_det = 0;
        for (int b=0; b<NODES_PER_ELEM; ++b) {
            for (int i=0, k=0; i<NODES_PER_ELEM; ++i) {
                if (i == b) continue;
                for (int d=0; d<NDIMS; ++d)
                    e[k][d] = input_coord[conn[i]][d] - input_coord[conn[b]][d];
                ++k;
            }
            orient(det, terms);
            if (terms < best) {
                best = terms;
                signed_det = (b % 2 == 0) ? det : -det;
                origin_node[m] = b;
            }
        }
        if (std::fabs(signed_det) <= bound * best) {
            std::cerr << "Error: element " << m << " of ic.Connectivity_filename has no "
                      << (NDIMS == 3 ? "volume: its nodes lie on a plane" :
                                       "area: its nodes lie on a line")
                      << " to the rounding of its coordinates\n";
            die(EXIT_CONFIG_DATA);
        }
        volume[m] = signed_det / scale;
    }

    Barycentric_transformation bary(input_coord, input_connectivity, volume, origin_node);
    barycentric_node_interpolation_forT(var, bary, input_coord, input_connectivity, input_support, inputtemperature, temperature);

    return;
}
