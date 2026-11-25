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
            if (line.find_first_not_of(" \t\r") == std::string::npos || line[0] == '%')
                continue;
            std::istringstream iss(line);

            double x = 0., y = 0., z = 0., T = 0.;
            if (NDIMS ==3)
                iss>>x>>y>>z>>T;
            else
                iss>>x>>y>>T;
            if (! iss) {
                std::cerr << "Error: line " << lineno << " of ic.Temp_filename is not "
                          << (NDIMS == 3 ? "x y z" : "x y") << " temperature: '" << line << "'\n";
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
        if (! ninputFile) {
            std::cerr << "Error: Cannot open ic.Nodes_filename '" << param.ic.Nodes_filename << "'\n";
            die(EXIT_IO_OPEN);
        }
        std::string nline;
        int ni = 0, lineno = 0;

        while(std::getline(ninputFile, nline)) {
            ++lineno;
            if (nline.find_first_not_of(" \t\r") == std::string::npos || nline[0] == '#')
                continue;
            std::istringstream iss(nline);

            double x = 0., y = 0., z = 0.;
            if (NDIMS == 3)
                iss>>x>>y>>z;
            else
                iss>>x>>y;
            if (! iss) {
                std::cerr << "Error: line " << lineno << " of ic.Nodes_filename is not "
                          << (NDIMS == 3 ? "x y z" : "x y") << ": '" << nline << "'\n";
                die(EXIT_CONFIG_DATA);
            }

            nis.push_back(ni);
            nxs.push_back(x);
            nys.push_back(y);
            nzs.push_back(z);

            /* Assign temperature to the nodes according to the order in node-coord profile.*/
            size_t j = 0;
            for (; j<xs.size(); ++j) {
                if (abs(nxs[ni]-xs[j])<0.001 && abs(nys[ni]-ys[j])<0.001 && abs(nzs[ni]-zs[j])<0.001) {
                    nTs.push_back(Ts[j]);
                    break;
                }
            }
            if (j == xs.size()) {
                std::cerr << "Error: node " << ni << " of ic.Nodes_filename (" << x << ", " << y;
                if (NDIMS == 3) std::cerr << ", " << z;
                std::cerr << ") has no temperature in ic.Temp_filename\n";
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
        if (! einputFile) {
            std::cerr << "Error: Cannot open ic.Connectivity_filename '" << param.ic.Connectivity_filename << "'\n";
            die(EXIT_IO_OPEN);
        }
        std::string eline;
        int e = 0;

        while(std::getline(einputFile, eline)) {
            if (eline.find_first_not_of(" \t\r") == std::string::npos || eline[0] == '#')
                continue;
            std::istringstream iss(eline);

            int n0 = -1, n1 = -1, n2 = -1, n3 = 0;
            if (NDIMS == 3)
                iss>>n0>>n1>>n2>>n3;
            else
                iss>>n0>>n1>>n2;
            const int ns[4] = {n0, n1, n2, n3};
            for (int l=0; l<NODES_PER_ELEM; ++l)
                if (! iss || ns[l] < 0 || ns[l] >= nnodes) {
                    std::cerr << "Error: element " << e << " of ic.Connectivity_filename has a node "
                              << "outside 0 to " << nnodes - 1 << " (the nodes of ic.Nodes_filename)\n";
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
    // The barycentric weights divide by each element's volume as its nodes run, which
    // compute_volume gives in 3D; its 2D area is unsigned and takes the sign of its nodes' turn
    // here. Where that volume is no more than the rounding its own terms leave (Shewchuk's
    // orient3d and orient2d bounds), it is taken again from the node whose edges leave the least
    // rounding, the same node for any order of the element's nodes, with the sign of that order.
    // An element whose volume is within even that rounding has none to divide by, its nodes on
    // a plane (a line in 2D), and is refused; a thin element with one is kept.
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
    barycentric_node_interpolation_forT(param ,var, bary, input_coord, input_connectivity, input_support, inputtemperature, temperature);

    return;
}
