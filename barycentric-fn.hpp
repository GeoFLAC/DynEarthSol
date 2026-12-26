#ifndef DYNEARTHSOL3D_BARYCENTRIC_FN_HPP
#define DYNEARTHSOL3D_BARYCENTRIC_FN_HPP

#include "array2d.hpp"
#include "constants.hpp"
#include "parameters.hpp"

class Barycentric_transformation {

    /* Performing barycentric transformation to a point.
     *
     * The derivation of the formula can be found in
     * http://en.wikipedia.org/wiki/Barycentric_coordinate_system_(mathematics)
     *
     * The element-loop constructors fill coeff_ in an async ACC kernel
     * (default queue): callers need an '#pragma acc wait' (or same-queue
     * ordering) before any host read, any non-async device consumer, and
     * destruction of the object or its input arrays.
     */
    using coeff_t = Array2D<double,NODES_PER_ELEM*NDIMS>;
    using CoeffAccessor = coeff_t::Accessor;
    using ConstCoeffAccessor = coeff_t::ConstAccessor;
    coeff_t coeff_;
    array_t element_origin_;   // populated for element-local interpolation
    int nelem_;
    int elem_dim_;

public:

    Barycentric_transformation(const array_t &coord,
                               const conn_t &connectivity,
                               const double_vec &volume);
    Barycentric_transformation(const array_t &coord,
                               const conn_t &connectivity,
                               const double_vec &volume,
                               const int_vec &origin_node);
    Barycentric_transformation(const int_vec &elem,
                               const array_t &coord,
                               const conn_t &connectivity,
                               const double_vec &volume);
    Barycentric_transformation(const array_t &coord,
                               const conn_t&conn_surface,
                               const double_vec &volume,
                               const bool is_surface);
    Barycentric_transformation(ConstArrayIndirectAccessor coord,
                               const double volume);
    ~Barycentric_transformation();

    #pragma acc routine seq
    template <typename T>
    void transform(T point, int e, double *result) const;
    bool is_inside_elem(ConstArrayAccessor point, int elem) const;
    int_vec find_containing_elements(const array_t &points, const array_t &coord,
                                     const conn_t &conn, const array_t *centers = nullptr) const;
    #pragma acc routine seq
    bool is_inside(const double *result) const;

private:

    inline int index1d(int node, int dim) const;
    inline int index2d(int node, int dim) const;
    inline int index3d(int node, int dim) const;

    template <typename Point>
    void compute_coeff2d(Point a, Point b, Point c,
                         double area,
                         coeff_t::Accessor coeff_e);

#ifdef THREED
    template <typename Point>
    void compute_coeff3d(Point a, Point b, Point c, Point d,
                         double volume,
                         CoeffAccessor coeff_e);
#else
    void compute_coeff1d(ConstArrayAccessor a,
                         ConstArrayAccessor b,
                         double length,
                         CoeffAccessor coeff_e);
#endif

};

#endif
