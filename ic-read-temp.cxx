#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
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

// A line with nothing to read: empty, only blanks (a blank line of a CRLF file keeps its '\r'),
// or a comment starting with `comment`.
static bool skip_line(const std::string &line, char comment)
{
    const std::size_t first = line.find_first_not_of(" \t\r");
    return first == std::string::npos || line[first] == comment;
}

void read_external_temperature_from_comsol(const Param &param,
                                           const Variables &var,
                                           double_vec &temperature)
{

    /* Read the thermal file (x-coord y-coord z-coord temperature). The order of nodes in this file != the order of nodes_per_elem in Coord file.*/
    double_vec xs, ys, zs, Ts;
    {
        std::ifstream inputFile(param.ic.Temp_filename.c_str());
        if (! inputFile) {
            std::cerr << "Error: Cannot open ic.Temp_filename '" << param.ic.Temp_filename << "'\n";
            die(EXIT_IO_OPEN);
        }
        std::string line;
        int lineno = 0;

        while(std::getline(inputFile, line)) {
            ++lineno;
            if (skip_line(line, '%'))
                continue;
            std::istringstream iss(line);

            double x = 0., y = 0., z = 0., T = 0.;
            if (NDIMS ==3)
                iss>>x>>y>>z>>T;
            else
                iss>>x>>y>>T;
            // A row short of a value would keep its default, 0 K at a node that matches.
            if (iss.fail()) {
                std::cerr << "Error: line " << lineno << " of '" << param.ic.Temp_filename << "' is not "
                          << NDIMS + 1 << " numbers (coordinates, then temperature): \"" << line << "\"\n";
                die(EXIT_CONFIG_DATA);
            }

            xs.push_back(x);
            ys.push_back(y);
            zs.push_back(z);
            Ts.push_back(T);
        }
    }

    // Limit each match to the rows close in x.
    std::vector<std::size_t> order(xs.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&xs](std::size_t a, std::size_t b) { return xs[a] < xs[b]; });
    std::vector<bool> assigned(xs.size(), false);

    /* Read the Coord file(x-coord y-coord z-coord). The order of nodes in this file != the order of nodes in thermal file.*/
    double_vec nxs, nys, nzs, nTs;
    {
        std::ifstream ninputFile(param.ic.Nodes_filename.c_str());
        if (! ninputFile) {
            std::cerr << "Error: Cannot open ic.Nodes_filename '" << param.ic.Nodes_filename << "'\n";
            die(EXIT_IO_OPEN);
        }
        std::string nline;
        int lineno = 0;

        while(std::getline(ninputFile, nline)) {
            ++lineno;
            if (skip_line(nline, '#'))
                continue;
            std::istringstream iss(nline);

            double x = 0., y = 0., z = 0.;
            if (NDIMS == 3)
                iss>>x>>y>>z;
            else
                iss>>x>>y;
            if (iss.fail()) {
                std::cerr << "Error: line " << lineno << " of '" << param.ic.Nodes_filename << "' is not "
                          << NDIMS << " coordinates: \"" << nline << "\"\n";
                die(EXIT_CONFIG_DATA);
            }

            // Exact coordinates distinguish vertices of thin elements inside the 1 mm tolerance.
            constexpr double tolerance = 0.001;
            auto row = std::lower_bound(order.begin(), order.end(), x - tolerance,
                                        [&xs](std::size_t j, double start) { return xs[j] < start; });
            std::size_t match = 0;
            bool has_exact = false;
            int nmatch = 0;
            for (; row != order.end(); ++row) {
                const std::size_t j = *row;
                const double dx = xs[j] - x, dy = ys[j] - y, dz = zs[j] - z;
                if (dx >= tolerance) break;
                const bool exact = dx == 0 && dy == 0 && dz == 0;
                if (exact && !has_exact) {
                    nmatch = 0;
                    has_exact = true;
                }
                if (!exact && (has_exact || std::abs(dx) >= tolerance ||
                               std::abs(dy) >= tolerance || std::abs(dz) >= tolerance))
                    continue;
                match = j;
                ++nmatch;
            }
            if (nmatch != 1) {
                std::cerr << "Error: node " << nxs.size() << " (" << x << ", " << y;
#ifdef THREED
                std::cerr << ", " << z;
#endif
                std::cerr << ") of '" << param.ic.Nodes_filename << "' matches " << nmatch
                          << " temperatures in '" << param.ic.Temp_filename << "' "
                          << (has_exact ? "at its exact coordinates" : "within 1 mm")
                          << "; it needs exactly 1.\n";
                die(EXIT_CONFIG_DATA);
            }
            if (assigned[match]) {
                std::cerr << "Error: node " << nxs.size() << " of '" << param.ic.Nodes_filename
                          << "' matches a temperature row in '" << param.ic.Temp_filename
                          << "' already assigned to another node.\n";
                die(EXIT_CONFIG_DATA);
            }
            assigned[match] = true;
            nxs.push_back(x);
            nys.push_back(y);
            nzs.push_back(z);
            nTs.push_back(Ts[match]);
        }
    }

    /* Write x&y-coord to array_t coord(nnodes). Write temperature to double_vec temperature(nnodes).*/
    int nnodes = nxs.size();
    array_t input_coord(nnodes);	// coord[node#][dim#];
    double_vec inputtemperature(nnodes);

    for (int n=0; n<nnodes; ++n) {
        input_coord[n][0] = nxs[n];
        input_coord[n][1] = nys[n];
#ifdef THREED
    	input_coord[n][2] = nzs[n];
#endif
   	    inputtemperature[n] = nTs[n];
    }

    /* Read the Connectivity file(n0 n1 n2).*/
    int_vec es, n0s, n1s, n2s, n3s;
    {
        std::ifstream einputFile(param.ic.Connectivity_filename.c_str());
        if (! einputFile) {
            std::cerr << "Error: Cannot open ic.Connectivity_filename '" << param.ic.Connectivity_filename << "'\n";
            die(EXIT_IO_OPEN);
        }
        std::string eline;
        int e = 0;

        while(std::getline(einputFile, eline)) {
            if (skip_line(eline, '#'))
                continue;
            std::istringstream iss(eline);

            int n0 = 0, n1 = 0, n2 = 0, n3 = 0;
            if (NDIMS == 3)
                iss>>n0>>n1>>n2>>n3;
            else
                iss>>n0>>n1>>n2;
            // The node numbers index the node list and the support arrays below, counting from 0.
            const int nodes[4] = {n0, n1, n2, n3};
            bool is_bad = iss.fail();
            for (int l=0; l<NODES_PER_ELEM; ++l)
                if (nodes[l] < 0 || nodes[l] >= nnodes) is_bad = true;
            if (is_bad) {
                std::cerr << "Error: element " << e << " of '" << param.ic.Connectivity_filename
                          << "' is not " << NODES_PER_ELEM << " node numbers in [0, " << nnodes - 1
                          << "], the nodes of '" << param.ic.Nodes_filename << "' counted from 0: \""
                          << eline << "\"\n";
                die(EXIT_CONFIG_DATA);
            }
            n0s.push_back(n0);
            n1s.push_back(n1);
            n2s.push_back(n2);
            n3s.push_back(n3);
            es.push_back(e);

            ++e;
        }
    }
    if (es.empty()) {
        std::cerr << "Error: ic.Connectivity_filename '" << param.ic.Connectivity_filename
                  << "' has no elements\n";
        die(EXIT_CONFIG_DATA);
    }

    /* Write nodes to conn_t connectivity(nelem).*/
    int nelem = es.size();
    conn_t input_connectivity(nelem);	// connectivity[elem#][0-NODES_PER_ELEM-1]
    int_vec input_sup_idx(nnodes + 1, 0);   // CSR row-pointers for the input mesh
    for (size_t m=0; m<es.size(); ++m) {
  	input_connectivity[m][0] = n0s[m];
   	input_connectivity[m][1] = n1s[m];
   	input_connectivity[m][2] = n2s[m];
#ifdef THREED
	input_connectivity[m][3] = n3s[m];
#endif
	ConstConnAccessor conn = input_connectivity[m];
	for (size_t l=0; l<NODES_PER_ELEM; ++l) {
	    input_sup_idx[conn[l] + 1]++;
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
        for (size_t m=0; m<es.size(); ++m) {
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
    double_vec volume(es.size());
    compute_volume(input_coord, input_connectivity, volume);
    //print(std::cout, volume);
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

    Barycentric_transformation bary(input_coord, input_connectivity, volume);
    barycentric_node_interpolation_forT(param, var, bary, input_coord, input_connectivity, input_support, inputtemperature, temperature);

    return;
}
