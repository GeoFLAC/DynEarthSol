#include <cmath>
#include <iostream>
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

    /* Read the Coord file(x-coord y-coord z-coord). The order of nodes in this file != the order of nodes in thermal file.*/
    double_vec nxs, nys, nzs, nTs;
    int_vec nis;
    {
        std::ifstream ninputFile(param.ic.Nodes_filename.c_str());
        std::string nline;
        int ni = 0;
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

            nis.push_back(ni);
            nxs.push_back(x);
            nys.push_back(y);
            nzs.push_back(z);

            /* Assign temperature to the nodes according to the order in node-coord profile.*/
            int nmatch = 0;
            for (size_t j=0; j<xs.size();++j) {
                if (std::abs(nxs[ni]-xs[j])<0.001 && std::abs(nys[ni]-ys[j])<0.001 && std::abs(nzs[ni]-zs[j])<0.001) {
                    nTs.push_back(Ts[j]);
                    ++nmatch;
                }
            }
            // Below, nTs[n] is the temperature of node n: one match per node keeps the two aligned.
            if (nmatch != 1) {
                std::cerr << "Error: node " << ni << " (" << nxs[ni] << ", " << nys[ni]
#ifdef THREED
                          << ", " << nzs[ni]
#endif
                          << ") of '" << param.ic.Nodes_filename << "' matches " << nmatch
                          << " temperatures in '" << param.ic.Temp_filename
                          << "' within 1 mm; it needs exactly 1.\n";
                die(EXIT_CONFIG_DATA);
            }
            ++ni;
        }
    }

    /* Write x&y-coord to array_t coord(nnodes). Write temperature to double_vec temperature(nnodes).*/
    int nnodes = nis.size();
    array_t input_coord(nnodes);	// coord[node#][dim#];
    double_vec inputtemperature(nnodes);

    for (size_t n=0; n<nis.size(); ++n) {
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

    Barycentric_transformation bary(input_coord, input_connectivity, volume);
    barycentric_node_interpolation_forT(param ,var, bary, input_coord, input_connectivity, input_support, inputtemperature, temperature);

    return;
}
