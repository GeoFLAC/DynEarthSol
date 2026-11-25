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

    Barycentric_transformation bary(input_coord, input_connectivity, volume);
    barycentric_node_interpolation_forT(param ,var, bary, input_coord, input_connectivity, input_support, inputtemperature, temperature);

    return;
}
