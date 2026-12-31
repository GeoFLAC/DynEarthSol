// Regression for a query inside a thin triangle above a much finer patch.
#include "brc-interpolation.cxx"
#include "markerset.cxx"

struct OneMarker {
    void read_scalar(int &value, const std::string &) { value = 1; }
    template<class T> void read_array(T &v, const char *, int) { v[0] = 0; }
    void read_array(shapefn &eta, const char *, int) {
        eta[0][0] = .8;
        eta[0][1] = eta[0][2] = .1;
    }
};

static_assert(NDIMS == 2);

int main()
{
    // Refine the lower triangle in concentric rings around (10,-0.5).
    // The nearest node and all 20 nearest centroids lie below the shared edge.
    constexpr int rings = 8;
    array_t x(4+3*rings);
    conn_t cells(2+6*rings);
    const double corners[][2] = {{0,1},{0,0},{100,0},{10,-2}};
    for (int i=0; i<4; ++i)
        for (int d=0; d<2; ++d) x[i][d] = corners[i][d];
    auto triangle = [&](int e, int a, int b, int c) {
        cells[e][0] = a;
        cells[e][1] = b;
        cells[e][2] = c;
    };
    triangle(0,1,2,0);
    for (int k=0; k<rings; ++k) {
        int first = 1+3*k;
        for (int j=0; j<3; ++j) {
            int a = first+j, b = first+(j+1)%3;
            x[a+3][0] = .5*(x[a][0]+10);
            x[a+3][1] = .5*(x[a][1]-.5);
            triangle(1+6*k+2*j,a,b+3,b);
            triangle(2+6*k+2*j,a,a+3,b+3);
        }
    }
    triangle(1+6*rings,1+3*rings,3+3*rings,2+3*rings);
    Variables var{};
    var.nelem = cells.size();
    double_vec volume(var.nelem);
    compute_volume(x,cells,volume);
    Barycentric_transformation bary(x,cells,volume);
    Support &support = var.support;
    support.idx_data.push_back(0);
    for (int i=0; i<x.size(); ++i) {
        for (int e=0; e<var.nelem; ++e)
            for (int j=0; j<3; ++j)
                if (cells[e][j] == i) support.arr_data.push_back(e);
        support.idx_data.push_back(support.arr_data.size());
    }
    support.rebind();

    // The same point can be an interior or boundary node on the new mesh.
    // Only the third point is outside the old mesh.
    uint_vec flags{0, BOUNDZ0, BOUNDZ0};
    var.nnode = flags.size();
    array_t query(var.nnode);
    for (int i=0; i<var.nnode; ++i) {
        query[i][0] = 10;
        query[i][1] = i == 2 ? -3. : .1;
    }
    var.coord = &query;
    var.bcflag = &flags;
    brc_t weights(var.nnode);
    int_vec owner(var.nnode), outside(var.nnode);
    prepare_interpolation(var,bary,x,cells,support,weights,owner,nullptr,
                          [&](int i, int, int) { outside[i] = 1; });
    double_vec field(x.size()), value(var.nnode);
    for (int i=0; i<x.size(); ++i) field[i] = x[i][1];
    interpolate_field(weights,owner,cells,field,value,var.nnode);
#ifdef _OPENACC
    #pragma acc wait
#endif
    for (int i=0; i<var.nnode; ++i) {
        std::printf("node=%d outside=%d owner=%d value=%.12g\n", i,outside[i],owner[i],value[i]);
        const double expected = i == 2 ? -2. : .1;
        if (outside[i] != (i == 2) || (i != 2 && owner[i] != 0) ||
            !(std::abs(value[i]-expected) < 1.e-12)) return 1;
    }

    Param param{};
    param.mat.nmat = 1;
    var.coord = &x;
    var.nnode = x.size();
    var.connectivity = &cells;
    int_vec2D counts(var.nelem,int_vec(1)), lists(var.nelem);
    var.elemmarkers = &counts;
    var.markers_in_elem = &lists;
    OneMarker seed;
    MarkerSet markers(param,var,seed,"markerset");
    counts[0][0] = 0;
    lists[0].clear();
    array_t centers(var.nelem);
    for (int e=0; e<var.nelem; ++e)
        for (int d=0; d<NDIMS; ++d)
            centers[e][d] = (x[cells[e][0]][d]+x[cells[e][1]][d]+x[cells[e][2]][d])/3;
    PointCloud cloud(centers);
    NANOKDTree tree(NDIMS,cloud);
    KNN knn(centers,tree);
    find_markers_in_element(param,var,markers,counts,lists,knn,bary,centers,x,cells);
    return markers.get_nmarkers()!=1 || markers.get_elem(0)!=0 || counts[0][0]!=1 ||
           lists[0]!=int_vec{0} || std::abs(markers.get_eta(0)[2]-.1)>1.e-12;
}
