#include <cstdio>
#include <string_view>
#include "parameters.hpp"
#include "geometry.hpp"

int main(int argc, char **argv)
{
    const std::string_view mode = argc > 1 ? argv[1] : "";
    const bool first_moments = mode == "--first-moments" || mode == "--both";
    const bool products = mode != "--first-moments";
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
        const SimplexOverlap result = simplex_overlap(old.view_const(nodes), current.view_const(nodes),
                                                      products, first_moments);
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
