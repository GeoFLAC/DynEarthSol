#include <cstdio>
#include <string_view>
#include "parameters.hpp"
#include "geometry.hpp"
#include "barycentric-fn.hpp"

// Split the donor at the midpoint of edge 0-1. Queries on the shared
// face belong to both cells, so a repeatable search must choose cell 0.
static void check_owners(const array_t &donor, const array_t &points)
{
    conn_t cells(2);
    array_t coord(NODES_PER_ELEM+1);
    for (int j=0; j<NODES_PER_ELEM; ++j) {
        cells[0][j] = cells[1][j] = j;
        for (int d=0; d<NDIMS; ++d) coord[j][d] = donor[j][d];
    }
    for (int d=0; d<NDIMS; ++d)
        coord[NODES_PER_ELEM][d] = .5*(donor[0][d]+donor[1][d]);
    cells[0][1] = cells[1][0] = NODES_PER_ELEM;
    double_vec volumes(2);
    compute_volume(coord,cells,volumes);
    Barycentric_transformation bary(coord,cells,volumes);
    const auto owners = bary.find_containing_elements(points,coord,cells);
    array_t single(1);
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        for (int d=0; d<NDIMS; ++d) single[0][d] = points[i][d];
        const int e = owners[i];
        std::printf(" %d %d", e, bary.find_containing_elements(single,coord,cells)[0]);
        // Coordinate reproduction tests all affine fields at once.
        double weights[NDIMS];
        if (e >= 0) bary.transform(points[i], e, weights);
        for (int d=0; d<NDIMS; ++d) {
            double x = 0;
            if (e >= 0) {
                const double origin = coord[cells[e][NDIMS]][d];
                x = origin;
                for (int j=0; j<NDIMS; ++j)
                    x += weights[j]*(coord[cells[e][j]][d] - origin);
            }
            std::printf(" %.17g", x);
        }
    }
    std::puts("");
}

int main(int argc, char **argv)
{
    const std::string_view mode = argc > 1 ? argv[1] : "";
    const bool hint = mode == "--hint";
    const bool first_moments = hint || mode == "--first-moments" || mode == "--both" || mode == "--visit";
    const bool products = !hint && mode != "--first-moments";
    array_t old(NODES_PER_ELEM), current(NODES_PER_ELEM);
    int nodes[NODES_PER_ELEM];
    for (int j = 0; j < NODES_PER_ELEM; ++j) nodes[j] = j;
    double first;
    while (std::scanf("%lf",&first) == 1) {
        old[0][0] = first;
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            for (int d = 0; d < NDIMS; ++d) {
                if (!j && !d) continue;
                if (std::scanf("%lf",&first) != 1) return 1;
                old[j][d] = first;
            }
        for (int j = 0; j < NODES_PER_ELEM; ++j)
            for (int d = 0; d < NDIMS; ++d) {
                if (std::scanf("%lf",&first) != 1) return 1;
                current[j][d] = first;
            }
        if (mode == "--owners") {
            check_owners(old,current);
            continue;
        }
        if (mode == "--corners") {
            double volume[NODES_PER_ELEM][NODES_PER_ELEM];
            corner_overlaps(old.view_const(nodes),current.view_const(nodes),volume);
            for (const auto &row : volume)
                for (double v : row) std::printf(" %.17g",v);
            std::puts("");
            continue;
        }
        if (mode == "--clipped-donor-moments") {
            HalfSpace cut{};
            cut.normal[0] = 1.;
            cut.offset = -.5;
            double moments[NODES_PER_ELEM];
            const double volume = clipped_simplex_volume(old.view_const(nodes), current.view_const(nodes),
                                                         &cut, 1, moments);
            std::printf("%.17g", volume);
            for (double value : moments) std::printf(" %.17g", value);
            std::puts("");
            continue;
        }
        SimplexOverlap result;
        if (mode == "--duplicate" || mode == "--split") {
            conn_t cell(1), donors(2);
            array_t source(NODES_PER_ELEM+1);
            for (int j=0; j<NODES_PER_ELEM; ++j) {
                cell[0][j] = donors[0][j] = donors[1][j] = j;
                for (int d=0; d<NDIMS; ++d) source[j][d] = old[j][d];
            }
            if (mode == "--split") {
                for (int d=0; d<NDIMS; ++d)
                    source[NODES_PER_ELEM][d] = .5*(old[0][d]+old[1][d]);
                donors[0][1] = donors[1][0] = NODES_PER_ELEM;
            }
            visit_cell_overlaps(source,donors,current,cell,true,true,
                [](int, const std::vector<CellOverlap> &rows, double covered) {
                    std::printf("%zu %.17g\n",rows.size(),covered);
                });
            continue;
        }
        if (mode == "--visit" || mode == "--partition" || hint) {
            const int_vec nearest = {0};
            conn_t cell(1);
            array_t mesh(NODES_PER_ELEM+1);
            for (int j=0; j<NODES_PER_ELEM; ++j) {
                cell[0][j] = j;
                for (int d=0; d<NDIMS; ++d) mesh[j][d] = old[j][d];
            }
            // A node of no cell sets the extent of the old mesh.
            for (int d=0; d<NDIMS; ++d) mesh[NODES_PER_ELEM][d] = argc > 2 ? std::atof(argv[2]) : old[0][d];
            visit_cell_overlaps(mesh,cell,current,cell,products,first_moments,
                [&](int, const std::vector<CellOverlap> &rows, double) {
                    if (rows.empty()) return;
                    result = rows.front().intersection;
                    if (!result.pad_faces || mode == "--partition") {
                        HalfSpace cut = {};
                        cut.origin[0] = .5*(current[0][0]+current[1][0]);
                        double sum = 0;
                        for (int sign : {-1, 1}) {
                            cut.normal[0] = sign;
                            sum += clipped_simplex_volume(old.view_const(nodes), current.view_const(nodes),
                                                          &cut, 1, nullptr, result.pad_faces);
                        }
                        if (mode == "--partition") {
                            cut.origin[0] = current[0][0];
                            cut.normal[0] = -1;
                            const double left = clipped_simplex_volume(old.view_const(nodes), current.view_const(nodes),
                                                                       &cut, 1, nullptr, result.pad_faces);
                            std::printf("%d %.17g %.17g %.17g\n", int(result.pad_faces), result.volume, sum, left);
                        } else if (std::abs(sum-result.volume) > 2e-11*result.volume) {
                            std::fprintf(stderr,"Cut sum %.17g, overlap %.17g\n",sum,result.volume);
                            std::exit(1);
                        }
                    }
                }, hint ? &nearest : nullptr);
            if (mode == "--partition") continue;
        } else {
            result = simplex_overlap(old.view_const(nodes),current.view_const(nodes),products,first_moments);
        }
        std::printf("%.17g",result.volume);
        if (products)
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                for (int j = 0; j < NODES_PER_ELEM; ++j)
                    std::printf(" %.17g",result.product[i][j]);
        if (first_moments) {
            for (double value : result.donor_moment) std::printf(" %.17g", value);
            for (double value : result.target_moment) std::printf(" %.17g", value);
        }
        std::puts("");
    }
}
