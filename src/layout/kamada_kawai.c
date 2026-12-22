/*
   igraph library.
   Copyright (C) 2003-2025  The igraph development team <igraph@igraph.org>

   This program is free software; you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation; either version 2 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program.  If not, see <https://www.gnu.org/licenses/>.
*/

#include "igraph_layout.h"

#include "igraph_interface.h"
#include "igraph_paths.h"

#include "core/interruption.h"
#include "layout/layout_internal.h"

/* Energy gradient values below this threshold are considered to be zero,
 * for the 2D and 3D cases, respectively. */
#define KK_EPS 1e-13
#define KK3D_EPS 1e-8

#if defined(_MSC_VER) && _MSC_VER < 1927
    /* MSVC does not understand restrict before version 19.27 */
    #define restrict __restrict
#endif

/* Updates the energy gradient (d1, d2) of all vertices i in [lo, hi) after
 * vertex m moved from (old_x, old_y) to (new_x, new_y), and adds the
 * contributions to the gradient of m to acc[0], acc[1].
 * xs, ys: current coordinates; dm: column m of the distance matrix.
 * The caller excludes i == m from [lo, hi). d1 and d2 are separate
 * allocations that overlap neither each other nor the read-only inputs;
 * restrict lets the compiler vectorize without run-time overlap checks. */
static void kk_update_gradient_2d(
        igraph_real_t *restrict d1, igraph_real_t *restrict d2,
        const igraph_real_t *restrict xs, const igraph_real_t *restrict ys,
        const igraph_real_t *restrict dm, igraph_int_t lo, igraph_int_t hi,
        igraph_real_t old_x, igraph_real_t old_y,
        igraph_real_t new_x, igraph_real_t new_y,
        igraph_real_t kkconst, igraph_real_t L, igraph_real_t acc[2]) {

    igraph_real_t acc1 = acc[0], acc2 = acc[1];
    for (igraph_int_t i = lo; i < hi; i++) {
        const igraph_real_t d_mi = dm[i];
        const igraph_real_t k_mi = kkconst / (d_mi * d_mi);
        const igraph_real_t l_mi = L * d_mi;
        const igraph_real_t old_dx = old_x - xs[i];
        const igraph_real_t old_dy = old_y - ys[i];
        const igraph_real_t old_mi_dist = sqrt(old_dx*old_dx + old_dy*old_dy);
        const igraph_real_t new_dx = new_x - xs[i];
        const igraph_real_t new_dy = new_y - ys[i];
        const igraph_real_t new_mi_dist = sqrt(new_dx*new_dx + new_dy*new_dy);

        d1[i] -= k_mi * (-old_dx + l_mi * old_dx / old_mi_dist);
        d2[i] -= k_mi * (-old_dy + l_mi * old_dy / old_mi_dist);
        d1[i] += k_mi * (-new_dx + l_mi * new_dx / new_mi_dist);
        d2[i] += k_mi * (-new_dy + l_mi * new_dy / new_mi_dist);

        acc1 += k_mi * (new_dx - l_mi * new_dx / new_mi_dist);
        acc2 += k_mi * (new_dy - l_mi * new_dy / new_mi_dist);
    }
    acc[0] = acc1; acc[1] = acc2;
}

/* 3D version of kk_update_gradient_2d(). Here restrict is required for
 * vectorization: the 3 written and 4 read arrays need more run-time overlap
 * checks than GCC is willing to emit (--param vect-max-version-for-alias-checks). */
static void kk_update_gradient_3d(
        igraph_real_t *restrict d1, igraph_real_t *restrict d2, igraph_real_t *restrict d3,
        const igraph_real_t *restrict xs, const igraph_real_t *restrict ys,
        const igraph_real_t *restrict zs,
        const igraph_real_t *restrict dm, igraph_int_t lo, igraph_int_t hi,
        const igraph_real_t old_pos[3], const igraph_real_t new_pos[3],
        igraph_real_t kkconst, igraph_real_t L, igraph_real_t acc[3]) {

    const igraph_real_t old_x = old_pos[0], old_y = old_pos[1], old_z = old_pos[2];
    const igraph_real_t new_x = new_pos[0], new_y = new_pos[1], new_z = new_pos[2];
    igraph_real_t acc1 = acc[0], acc2 = acc[1], acc3 = acc[2];
    for (igraph_int_t i = lo; i < hi; i++) {
        const igraph_real_t d_mi = dm[i];
        const igraph_real_t k_mi = kkconst / (d_mi * d_mi);
        const igraph_real_t l_mi = L * d_mi;
        const igraph_real_t old_dx = old_x - xs[i];
        const igraph_real_t old_dy = old_y - ys[i];
        const igraph_real_t old_dz = old_z - zs[i];
        const igraph_real_t old_mi_dist = sqrt(old_dx * old_dx + old_dy * old_dy +
                                               old_dz * old_dz);
        const igraph_real_t new_dx = new_x - xs[i];
        const igraph_real_t new_dy = new_y - ys[i];
        const igraph_real_t new_dz = new_z - zs[i];
        const igraph_real_t new_mi_dist = sqrt(new_dx * new_dx + new_dy * new_dy +
                                               new_dz * new_dz);

        d1[i] -= k_mi * (-old_dx + l_mi * old_dx / old_mi_dist);
        d2[i] -= k_mi * (-old_dy + l_mi * old_dy / old_mi_dist);
        d3[i] -= k_mi * (-old_dz + l_mi * old_dz / old_mi_dist);

        d1[i] += k_mi * (-new_dx + l_mi * new_dx / new_mi_dist);
        d2[i] += k_mi * (-new_dy + l_mi * new_dy / new_mi_dist);
        d3[i] += k_mi * (-new_dz + l_mi * new_dz / new_mi_dist);

        acc1 += k_mi * (new_dx - l_mi * new_dx / new_mi_dist);
        acc2 += k_mi * (new_dy - l_mi * new_dy / new_mi_dist);
        acc3 += k_mi * (new_dz - l_mi * new_dz / new_mi_dist);
    }
    acc[0] = acc1; acc[1] = acc2; acc[2] = acc3;
}

/* Computes the matrix of graph distances used by the Kamada-Kawai layouts,
 * and returns the largest finite distance in 'max_dij'. Infinite distances
 * are replaced by the largest finite one, effectively making the graph
 * connected.
 *
 * The result is made exactly symmetric by copying the lower triangle to the
 * upper one: with weights, the distances computed from the two endpoints of
 * a path may differ in the last bits. Symmetry ensures that a vertex pair
 * acts the same way on both vertices, and lets the main loops read column
 * 'm' instead of row 'm', which is contiguous in memory.
 *
 * 'weights' may be NULL. */
static igraph_error_t igraph_i_layout_kamada_kawai_distances(
        const igraph_t *graph, const igraph_vector_t *weights,
        igraph_matrix_t *dij, igraph_real_t *max_dij) {

    const igraph_int_t vcount = igraph_vcount(graph);
    igraph_real_t max = 0.0;

    IGRAPH_CHECK(igraph_distances_dijkstra(graph, dij, igraph_vss_all(),
                 igraph_vss_all(), weights, IGRAPH_ALL));

    for (igraph_int_t j = 0; j < vcount; j++) {
        for (igraph_int_t i = j + 1; i < vcount; i++) {
            const igraph_real_t d = MATRIX(*dij, i, j);
            if (isfinite(d) && d > max) {
                max = d;
            }
        }
    }

    for (igraph_int_t j = 0; j < vcount; j++) {
        for (igraph_int_t i = j + 1; i < vcount; i++) {
            igraph_real_t d = MATRIX(*dij, i, j);
            if (d > max) {
                d = max;
            }
            MATRIX(*dij, i, j) = d;
            MATRIX(*dij, j, i) = d;
        }
    }

    *max_dij = max;

    return IGRAPH_SUCCESS;
}

/**
 * \ingroup layout
 * \function igraph_layout_kamada_kawai
 * \brief Places the vertices on a plane according to the Kamada-Kawai algorithm.
 *
 * This is a force-directed layout. A spring is inserted between all pairs
 * of vertices, both those which are directly connected and those that are not.
 * The unstretched length of springs is chosen based on the undirected graph distance
 * between the corresponding pair of vertices. Thus, in a weighted graph, increasing
 * the weight between two vertices pushes them apart. The Young modulus of springs
 * is inversely proportional to the graph distance, ensuring that springs between
 * far-apart vertices will have a smaller effect on the layout.
 *
 * </para><para>
 * Disconnected graphs are handled by assuming that the graph distance between
 * vertices in different components is the same as the graph diameter.
 *
 * </para><para>
 * This layout works particularly well for locally connected spatial networks
 * such as lattices.
 *
 * </para><para>
 * This layout algorithm is not suitable for large graphs. The memory
 * requirements are of the order O(|V|^2).
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * Kamada, T. and Kawai, S.:
 * An Algorithm for Drawing General Undirected Graphs.
 * Information Processing Letters, 31/1, 7--15, 1989.
 * https://doi.org/10.1016/0020-0190(89)90102-6
 *
 * \param graph A graph object.
 * \param res Pointer to an initialized matrix object. This will
 *        contain the result (x-positions in column zero and
 *        y-positions in column one) and will be resized if needed.
 * \param use_seed Boolean, whether to use the values supplied in the
 *        \p res argument as the initial configuration. If \c false and there
 *        are any limits on the X or Y coordinates, then a random initial
 *        configuration is used. Otherwise the vertices are placed on a
 *        circle of radius 1 as the initial configuration.
 * \param maxiter The maximum number of iterations to perform. A reasonable
 *        default value is at least ten (or more) times the number of
 *        vertices.
 * \param epsilon Stop the iteration, if the maximum delta value of the
 *        algorithm is smaller than this. It is safe to leave it at zero,
 *        and then \p maxiter iterations are performed.
 * \param kkconst The Kamada-Kawai vertex attraction constant.
 *        Typical value: number of vertices.
 * \param weights A vector of edge weights. Weights are interpreted as edge
 *        \em lengths in the shortest path calculation used by the
 *        Kamada-Kawai algorithm. Therefore, vertices connected by high-weight
 *        edges will be placed further apart. Pass \c NULL to assume unit weights
 *        for all edges.
 * \param minx Pointer to a vector, or a \c NULL pointer. If not a
 *        \c NULL pointer then the vector gives the minimum
 *        \quote x \endquote coordinate for every vertex.
 * \param maxx Same as \p minx, but the maximum \quote x \endquote
 *        coordinates.
 * \param miny Pointer to a vector, or a \c NULL pointer. If not a
 *        \c NULL pointer then the vector gives the minimum
 *        \quote y \endquote coordinate for every vertex.
 * \param maxy Same as \p miny, but the maximum \quote y \endquote
 *        coordinates.
 * \return Error code.
 *
 * Time complexity: O(|V|) for each iteration, after an O(|V|^2
 * log|V|) initialization step. |V| is the number of vertices in the
 * graph.
 */

igraph_error_t igraph_layout_kamada_kawai(const igraph_t *graph, igraph_matrix_t *res,
                               igraph_bool_t use_seed, igraph_int_t maxiter,
                               igraph_real_t epsilon, igraph_real_t kkconst,
                               const igraph_vector_t *weights,
                               const igraph_vector_t *minx, const igraph_vector_t *maxx,
                               const igraph_vector_t *miny, const igraph_vector_t *maxy) {

    igraph_int_t vcount = igraph_vcount(graph);
    igraph_int_t ecount = igraph_ecount(graph);
    igraph_real_t L, L0 = sqrt(vcount);
    igraph_matrix_t dij;
    igraph_real_t max_dij;
    igraph_vector_t D1, D2;
    igraph_int_t m;

    if (maxiter < 0) {
        IGRAPH_ERROR("Number of iterations must be non-negative in "
                     "Kamada-Kawai layout.", IGRAPH_EINVAL);
    }
    if (kkconst <= 0) {
        IGRAPH_ERROR("`K' constant must be positive in Kamada-Kawai layout.",
                     IGRAPH_EINVAL);
    }

    if (use_seed && (igraph_matrix_nrow(res) != vcount ||
                     igraph_matrix_ncol(res) != 2)) {
        IGRAPH_ERROR("Invalid start position matrix size in "
                     "Kamada-Kawai layout.", IGRAPH_EINVAL);
    }
    if (weights && igraph_vector_size(weights) != ecount) {
        IGRAPH_ERROR("Invalid weight vector length.", IGRAPH_EINVAL);
    }
    if (weights && ecount > 0 && igraph_vector_min(weights) <= 0) {
        IGRAPH_ERROR("Weights must be positive for Kamada-Kawai layout.", IGRAPH_EINVAL);
    }

    if (minx && igraph_vector_size(minx) != vcount) {
        IGRAPH_ERROR("Invalid minx vector length.", IGRAPH_EINVAL);
    }
    if (maxx && igraph_vector_size(maxx) != vcount) {
        IGRAPH_ERROR("Invalid maxx vector length.", IGRAPH_EINVAL);
    }
    if (minx && maxx && !igraph_vector_all_le(minx, maxx)) {
        IGRAPH_ERROR("minx must not be greater than maxx.", IGRAPH_EINVAL);
    }
    if (miny && igraph_vector_size(miny) != vcount) {
        IGRAPH_ERROR("Invalid miny vector length.", IGRAPH_EINVAL);
    }
    if (maxy && igraph_vector_size(maxy) != vcount) {
        IGRAPH_ERROR("Invalid maxy vector length.", IGRAPH_EINVAL);
    }
    if (miny && maxy && !igraph_vector_all_le(miny, maxy)) {
        IGRAPH_ERROR("miny must not be greater than maxy.", IGRAPH_EINVAL);
    }

    if (!use_seed) {
        if (minx || maxx || miny || maxy) {
            IGRAPH_CHECK(igraph_i_layout_random_bounded(graph, res, minx, maxx, miny, maxy));
        } else {
            IGRAPH_CHECK(igraph_layout_circle(graph, res, /* order= */ igraph_vss_all()));
            /* The original paper recommends using a radius of 0.5*L0 here.
             * The coefficient of 0.36 was chosen empirically so that this initial
             * layout would be as close as possible to the equilibrium layout
             * when the graph is a cycle graph. */
            igraph_matrix_scale(res, 0.36 * L0);
        }
    }

    if (vcount <= 1) {
        return IGRAPH_SUCCESS;
    }

    IGRAPH_MATRIX_INIT_FINALLY(&dij, vcount, vcount);
    IGRAPH_CHECK(igraph_i_layout_kamada_kawai_distances(graph, weights, &dij, &max_dij));
    L = L0 / max_dij;

    /* The spring constants and lengths, kkconst / d_mi^2 and L * d_mi, are
     * computed on the fly from d_mi instead of being stored in matrices.
     * This needs less memory and memory bandwidth. */

    /* Initialize delta */
    IGRAPH_VECTOR_INIT_FINALLY(&D1, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&D2, vcount);
    for (igraph_int_t i = 0; i < vcount; i++) {
        for (m = 0; m < vcount; m++) {
            igraph_real_t dx, dy, mi_dist;
            if (i == m) {
                continue;
            }
            /* m is the inner loop variable, so read column i */
            const igraph_real_t d_mi = MATRIX(dij, m, i);
            const igraph_real_t k_mi = kkconst / (d_mi * d_mi);
            const igraph_real_t l_mi = L * d_mi;
            dx = MATRIX(*res, m, 0) - MATRIX(*res, i, 0);
            dy = MATRIX(*res, m, 1) - MATRIX(*res, i, 1);
            mi_dist = sqrt(dx*dx + dy*dy);
            VECTOR(D1)[m] += k_mi * (dx - l_mi * dx / mi_dist);
            VECTOR(D2)[m] += k_mi * (dy - l_mi * dy / mi_dist);
        }
    }

    for (igraph_int_t j = 0; j < maxiter; j++) {
        igraph_real_t myD1, myD2, A, B, C, k_sum;
        igraph_real_t max_delta, delta_x, delta_y;
        igraph_real_t old_x, old_y, new_x, new_y;

        IGRAPH_ALLOW_INTERRUPTION();

        myD1 = 0.0, myD2 = 0.0, A = 0.0, B = 0.0, C = 0.0, k_sum = 0.0;

        /* Select maximal delta */
        m = 0; max_delta = -1;
        for (igraph_int_t i = 0; i < vcount; i++) {
            igraph_real_t delta = (VECTOR(D1)[i] * VECTOR(D1)[i] +
                                   VECTOR(D2)[i] * VECTOR(D2)[i]);
            if (delta > max_delta) {
                m = i; max_delta = delta;
            }
        }
        if (max_delta < epsilon) {
            break;
        }
        old_x = MATRIX(*res, m, 0);
        old_y = MATRIX(*res, m, 1);

        /* Calculate D1 and D2, A, B, C */
        for (igraph_int_t i = 0; i < vcount; i++) {
            igraph_real_t dx, dy, dist, den;
            if (i == m) {
                continue;
            }
            const igraph_real_t d_mi = MATRIX(dij, i, m);
            const igraph_real_t k_mi = kkconst / (d_mi * d_mi);
            const igraph_real_t l_mi = L * d_mi;
            dx = old_x - MATRIX(*res, i, 0);
            dy = old_y - MATRIX(*res, i, 1);
            dist = sqrt(dx*dx + dy*dy);
            den = dist * (dx * dx + dy * dy);
            A += k_mi * (1 - l_mi * dy * dy / den);
            B += k_mi * l_mi * dx * dy / den;
            C += k_mi * (1 - l_mi * dx * dx / den);
            k_sum += k_mi;
        }
        myD1 = VECTOR(D1)[m];
        myD2 = VECTOR(D2)[m];

        /* We need to solve the following linear equations, corresponding to
         * eqs. (11) and (12) in the paper.
         *
         * A * delta_x + B * delta_y == -myD1
         * B * delta_x + C * delta_y == -myD2
         *
         * We special-case the equilibrium case, i.e. when the energy gradient
         * is zero and no displacement is necessary. This is important for the
         * case of path graphs, where the determinant of the LHS will be
         * zero in equilibrium, causing numerical problems.
         *
         * This Newton-Raphson step moves towards a minimum of the energy
         * only when the LHS matrix (the Hessian of the energy with respect to
         * the position of vertex m) is positive definite. Otherwise it moves
         * towards a saddle point or a maximum, possibly very far away. Such
         * steps can make the iteration cycle forever with the same vertex,
         * leaving the rest of the layout unconverged. In this case we use the
         * step of localized stress majorization instead, which never
         * increases the energy:
         *
         * delta == -gradient / sum_i k_mi
         *
         * See Gansner, Koren and North: Graph Drawing by Stress Majorization,
         * Graph Drawing 2004, LNCS 3383, 239--250,
         * https://doi.org/10.1007/978-3-540-31843-9_25
         */
        if (myD1*myD1 + myD2*myD2 < KK_EPS*KK_EPS) {
            delta_x = 0;
            delta_y = 0;
        } else {
            const igraph_real_t det = C * A - B * B;
            if (A > 0 && det > 0) {
                delta_y = (B * myD1 - A * myD2) / det;
                delta_x = (B * myD2 - C * myD1) / det;
            } else {
                delta_x = -myD1 / k_sum;
                delta_y = -myD2 / k_sum;
            }
        }

        new_x = old_x + delta_x;
        new_y = old_y + delta_y;

        /* Limits, if given */
        if (minx && new_x < VECTOR(*minx)[m]) {
            new_x = VECTOR(*minx)[m];
        }
        if (maxx && new_x > VECTOR(*maxx)[m]) {
            new_x = VECTOR(*maxx)[m];
        }
        if (miny && new_y < VECTOR(*miny)[m]) {
            new_y = VECTOR(*miny)[m];
        }
        if (maxy && new_y > VECTOR(*maxy)[m]) {
            new_y = VECTOR(*maxy)[m];
        }

        /* Update delta, only with/for the affected node */
        {
            igraph_real_t acc[2] = { 0.0, 0.0 };
            igraph_real_t *d1 = VECTOR(D1), *d2 = VECTOR(D2);
            const igraph_real_t *xs = &MATRIX(*res, 0, 0), *ys = &MATRIX(*res, 0, 1);
            const igraph_real_t *dm = &MATRIX(dij, 0, m);
            /* Skip i == m by splitting the range, so that the loop has no branch. */
            kk_update_gradient_2d(d1, d2, xs, ys, dm, 0, m,
                                  old_x, old_y, new_x, new_y, kkconst, L, acc);
            kk_update_gradient_2d(d1, d2, xs, ys, dm, m + 1, vcount,
                                  old_x, old_y, new_x, new_y, kkconst, L, acc);
            d1[m] = acc[0];
            d2[m] = acc[1];
        }

        /* Update coordinates*/
        MATRIX(*res, m, 0) = new_x;
        MATRIX(*res, m, 1) = new_y;
    }

    igraph_vector_destroy(&D2);
    igraph_vector_destroy(&D1);
    igraph_matrix_destroy(&dij);
    IGRAPH_FINALLY_CLEAN(3);

    return IGRAPH_SUCCESS;
}

/**
 * \ingroup layout
 * \function igraph_layout_kamada_kawai_3d
 * \brief 3D version of the Kamada-Kawai layout generator.
 *
 * This is the 3D version of \ref igraph_layout_kamada_kawai().
 * See the documentation of that function for more information.
 *
 * </para><para>
 * This layout algorithm is not suitable for large graphs. The memory
 * requirements are of the order O(|V|^2).
 *
 * \param graph A graph object.
 * \param res Pointer to an initialized matrix object. This will
 *        contain the result (x-, y- and z-positions in columns one
 *        through three) and will be resized if needed.
 * \param use_seed Boolean, whether to use the values supplied in the
 *        \p res argument as the initial configuration. If \c false and there
 *        are any limits on the x, y or z coordinates, then a random initial
 *        configuration is used. Otherwise the vertices are placed uniformly
 *        on a sphere of radius 1 as the initial configuration.
 * \param maxiter The maximum number of iterations to perform. A reasonable
 *        default value is at least ten (or more) times the number of
 *        vertices.
 * \param epsilon Stop the iteration, if the maximum delta value of the
 *        algorithm is smaller than this. It is safe to leave it at zero,
 *        and then \p maxiter iterations are performed.
 * \param kkconst The Kamada-Kawai vertex attraction constant.
 *        Typical value: number of vertices.
 * \param weights A vector of edge weights. Weights are interpreted as edge
 *        \em lengths in the shortest path calculation used by the
 *        Kamada-Kawai algorithm. Therefore, vertices connected by high-weight
 *        edges will be placed further apart. Pass \c NULL to assume unit weights
 *        for all edges.
 * \param minx Pointer to a vector, or a \c NULL pointer. If not a
 *        \c NULL pointer then the vector gives the minimum
 *        \quote x \endquote coordinate for every vertex.
 * \param maxx Same as \p minx, but the maximum \quote x \endquote
 *        coordinates.
 * \param miny Pointer to a vector, or a \c NULL pointer. If not a
 *        \c NULL pointer then the vector gives the minimum
 *        \quote y \endquote coordinate for every vertex.
 * \param maxy Same as \p miny, but the maximum \quote y \endquote
 *        coordinates.
 * \param minz Pointer to a vector, or a \c NULL pointer. If not a
 *        \c NULL pointer then the vector gives the minimum
 *        \quote z \endquote coordinate for every vertex.
 * \param maxz Same as \p minz, but the maximum \quote z \endquote
 *        coordinates.
 * \return Error code.
 *
 * Time complexity: O(|V|) for each iteration, after an O(|V|^2
 * log|V|) initialization step. |V| is the number of vertices in the
 * graph.
 */

igraph_error_t igraph_layout_kamada_kawai_3d(const igraph_t *graph, igraph_matrix_t *res,
                                  igraph_bool_t use_seed, igraph_int_t maxiter,
                                  igraph_real_t epsilon, igraph_real_t kkconst,
                                  const igraph_vector_t *weights,
                                  const igraph_vector_t *minx, const igraph_vector_t *maxx,
                                  const igraph_vector_t *miny, const igraph_vector_t *maxy,
                                  const igraph_vector_t *minz, const igraph_vector_t *maxz) {

    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);
    igraph_real_t L, L0 = sqrt(vcount);
    igraph_matrix_t dij;
    igraph_real_t max_dij;
    igraph_vector_t D1, D2, D3;
    igraph_int_t m;

    if (maxiter < 0) {
        IGRAPH_ERROR("Number of iterations must be non-negative in "
                     "3D Kamada-Kawai layout.", IGRAPH_EINVAL);
    }
    if (kkconst <= 0) {
        IGRAPH_ERROR("`K' constant must be positive in Kamada-Kawai layout.",
                     IGRAPH_EINVAL);
    }

    if (use_seed && (igraph_matrix_nrow(res) != vcount ||
                     igraph_matrix_ncol(res) != 3)) {
        IGRAPH_ERROR("Invalid start position matrix size in "
                     "3D Kamada-Kawai layout.", IGRAPH_EINVAL);
    }
    if (weights && igraph_vector_size(weights) != ecount) {
        IGRAPH_ERROR("Invalid weight vector length.", IGRAPH_EINVAL);
    }
    if (weights && ecount > 0 && igraph_vector_min(weights) <= 0) {
        IGRAPH_ERROR("Weights must be positive for 3D Kamada-Kawai layout.", IGRAPH_EINVAL);
    }

    if (minx && igraph_vector_size(minx) != vcount) {
        IGRAPH_ERROR("Invalid minx vector length.", IGRAPH_EINVAL);
    }
    if (maxx && igraph_vector_size(maxx) != vcount) {
        IGRAPH_ERROR("Invalid maxx vector length.", IGRAPH_EINVAL);
    }
    if (minx && maxx && !igraph_vector_all_le(minx, maxx)) {
        IGRAPH_ERROR("minx must not be greater than maxx.", IGRAPH_EINVAL);
    }
    if (miny && igraph_vector_size(miny) != vcount) {
        IGRAPH_ERROR("Invalid miny vector length.", IGRAPH_EINVAL);
    }
    if (maxy && igraph_vector_size(maxy) != vcount) {
        IGRAPH_ERROR("Invalid maxy vector length.", IGRAPH_EINVAL);
    }
    if (miny && maxy && !igraph_vector_all_le(miny, maxy)) {
        IGRAPH_ERROR("miny must not be greater than maxy.", IGRAPH_EINVAL);
    }
    if (minz && igraph_vector_size(minz) != vcount) {
        IGRAPH_ERROR("Invalid minz vector length.", IGRAPH_EINVAL);
    }
    if (maxz && igraph_vector_size(maxz) != vcount) {
        IGRAPH_ERROR("Invalid maxz vector length.", IGRAPH_EINVAL);
    }
    if (minz && maxz && !igraph_vector_all_le(minz, maxz)) {
        IGRAPH_ERROR("minz must not be greater than maxz.", IGRAPH_EINVAL);
    }

    if (!use_seed) {
        if (minx || maxx || miny || maxy || minz || maxz) {
            IGRAPH_CHECK(igraph_i_layout_random_bounded_3d(graph, res, minx, maxx, miny, maxy, minz, maxz));
        } else {
            IGRAPH_CHECK(igraph_layout_sphere(graph, res));
            /* The coefficient of 0.36 was chosen empirically so that this initial layout
             * would be as close as possible to the equilibrium layout when the graph is
             * a Goldberg polyhedron, i.e. having a naturally spherical layout. */
            igraph_matrix_scale(res, 0.36*L0);
        }
    }

    if (vcount <= 1) {
        return IGRAPH_SUCCESS;
    }

    IGRAPH_MATRIX_INIT_FINALLY(&dij, vcount, vcount);
    IGRAPH_CHECK(igraph_i_layout_kamada_kawai_distances(graph, weights, &dij, &max_dij));
    L = L0 / max_dij;

    /* See igraph_layout_kamada_kawai() for why kkconst / d_mi^2 and L * d_mi
     * are not stored in matrices. */

    /* Initialize delta */
    IGRAPH_VECTOR_INIT_FINALLY(&D1, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&D2, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&D3, vcount);
    for (m = 0; m < vcount; m++) {
        igraph_real_t dx, dy, dz, mi_dist;
        igraph_real_t myD1 = 0.0, myD2 = 0.0, myD3 = 0.0;
        for (igraph_int_t i = 0; i < vcount; i++) {
            if (i == m) {
                continue;
            }
            const igraph_real_t d_mi = MATRIX(dij, i, m);
            const igraph_real_t k_mi = kkconst / (d_mi * d_mi);
            const igraph_real_t l_mi = L * d_mi;
            dx = MATRIX(*res, m, 0) - MATRIX(*res, i, 0);
            dy = MATRIX(*res, m, 1) - MATRIX(*res, i, 1);
            dz = MATRIX(*res, m, 2) - MATRIX(*res, i, 2);
            mi_dist = sqrt(dx * dx + dy * dy + dz * dz);
            myD1 += k_mi * (dx - l_mi * dx / mi_dist);
            myD2 += k_mi * (dy - l_mi * dy / mi_dist);
            myD3 += k_mi * (dz - l_mi * dz / mi_dist);
        }
        VECTOR(D1)[m] = myD1;
        VECTOR(D2)[m] = myD2;
        VECTOR(D3)[m] = myD3;
    }

    for (igraph_int_t j = 0; j < maxiter; j++) {

        igraph_real_t Ax = 0.0, Ay = 0.0, Az = 0.0;
        igraph_real_t Axx = 0.0, Axy = 0.0, Axz = 0.0, Ayy = 0.0, Ayz = 0.0, Azz = 0.0;
        igraph_real_t k_sum = 0.0;
        igraph_real_t max_delta, delta_x, delta_y, delta_z;
        igraph_real_t old_x, old_y, old_z, new_x, new_y, new_z;

        IGRAPH_ALLOW_INTERRUPTION();

        /* Select maximal delta */
        m = 0; max_delta = -1;
        for (igraph_int_t i = 0; i < vcount; i++) {
            igraph_real_t delta = (VECTOR(D1)[i] * VECTOR(D1)[i] +
                                   VECTOR(D2)[i] * VECTOR(D2)[i] +
                                   VECTOR(D3)[i] * VECTOR(D3)[i]);
            if (delta > max_delta) {
                m = i; max_delta = delta;
            }
        }
        if (max_delta < epsilon) {
            break;
        }
        old_x = MATRIX(*res, m, 0);
        old_y = MATRIX(*res, m, 1);
        old_z = MATRIX(*res, m, 2);

        /* Calculate D1, D2 and D3, and other coefficients */
        for (igraph_int_t i = 0; i < vcount; i++) {
            igraph_real_t dx, dy, dz, dist, den;
            if (i == m) {
                continue;
            }
            const igraph_real_t d_mi = MATRIX(dij, i, m);
            const igraph_real_t k_mi = kkconst / (d_mi * d_mi);
            const igraph_real_t l_mi = L * d_mi;
            dx = old_x - MATRIX(*res, i, 0);
            dy = old_y - MATRIX(*res, i, 1);
            dz = old_z - MATRIX(*res, i, 2);
            dist = sqrt(dx * dx + dy * dy + dz * dz);
            den = dist * (dx * dx + dy * dy + dz * dz);

            Axx += k_mi * (1 - l_mi * (dy * dy + dz * dz) / den);
            Ayy += k_mi * (1 - l_mi * (dx * dx + dz * dz) / den);
            Azz += k_mi * (1 - l_mi * (dx * dx + dy * dy) / den);
            Axy += k_mi * l_mi * dx * dy / den;
            Axz += k_mi * l_mi * dx * dz / den;
            Ayz += k_mi * l_mi * dy * dz / den;
            k_sum += k_mi;
        }
        Ax = -VECTOR(D1)[m];
        Ay = -VECTOR(D2)[m];
        Az = -VECTOR(D3)[m];

        /* Need to solve some linear equations, we just use Cramer's rule */
#define DET(a,b,c,d,e,f,g,h,i) ((a*e*i+b*f*g+c*d*h)-(c*e*g+b*d*i+a*f*h))

        /* See comments in 2D version for the reason for this check.
         * In the 3D case, a different threshold is needed (KK3D_EPS vs KK_EPS).
         * See https://github.com/igraph/igraph/issues/2782 */
        if (Ax*Ax + Ay*Ay + Az*Az < KK3D_EPS*KK3D_EPS) {
            delta_x = delta_y = delta_z = 0;
        } else {
            const igraph_real_t detnum = DET(Axx, Axy, Axz, Axy, Ayy, Ayz, Axz, Ayz, Azz);
            /* As in the 2D version, take the Newton-Raphson step only when
             * the Hessian is positive definite, which we check with Sylvester's
             * criterion. Otherwise use the step of localized stress
             * majorization. Note that Ax, Ay and Az are the negated gradient. */
            if (Axx > 0 && Axx * Ayy - Axy * Axy > 0 && detnum > 0) {
                delta_x = DET(Ax, Ay, Az, Axy, Ayy, Ayz, Axz, Ayz, Azz) / detnum;
                delta_y = DET(Axx, Axy, Axz, Ax, Ay, Az, Axz, Ayz, Azz) / detnum;
                delta_z = DET(Axx, Axy, Axz, Axy, Ayy, Ayz, Ax, Ay, Az ) / detnum;
            } else {
                delta_x = Ax / k_sum;
                delta_y = Ay / k_sum;
                delta_z = Az / k_sum;
            }
        }

        new_x = old_x + delta_x;
        new_y = old_y + delta_y;
        new_z = old_z + delta_z;

        /* Limits, if given */
        if (minx && new_x < VECTOR(*minx)[m]) {
            new_x = VECTOR(*minx)[m];
        }
        if (maxx && new_x > VECTOR(*maxx)[m]) {
            new_x = VECTOR(*maxx)[m];
        }
        if (miny && new_y < VECTOR(*miny)[m]) {
            new_y = VECTOR(*miny)[m];
        }
        if (maxy && new_y > VECTOR(*maxy)[m]) {
            new_y = VECTOR(*maxy)[m];
        }
        if (minz && new_z < VECTOR(*minz)[m]) {
            new_z = VECTOR(*minz)[m];
        }
        if (maxz && new_z > VECTOR(*maxz)[m]) {
            new_z = VECTOR(*maxz)[m];
        }

        /* Update delta, only with/for the affected node */
        {
            igraph_real_t acc[3] = { 0.0, 0.0, 0.0 };
            const igraph_real_t old_pos[3] = { old_x, old_y, old_z };
            const igraph_real_t new_pos[3] = { new_x, new_y, new_z };
            igraph_real_t *d1 = VECTOR(D1), *d2 = VECTOR(D2), *d3 = VECTOR(D3);
            const igraph_real_t *xs = &MATRIX(*res, 0, 0), *ys = &MATRIX(*res, 0, 1),
                                *zs = &MATRIX(*res, 0, 2);
            const igraph_real_t *dm = &MATRIX(dij, 0, m);
            kk_update_gradient_3d(d1, d2, d3, xs, ys, zs, dm, 0, m,
                                  old_pos, new_pos, kkconst, L, acc);
            kk_update_gradient_3d(d1, d2, d3, xs, ys, zs, dm, m + 1, vcount,
                                  old_pos, new_pos, kkconst, L, acc);
            d1[m] = acc[0];
            d2[m] = acc[1];
            d3[m] = acc[2];
        }

        /* Update coordinates*/
        MATRIX(*res, m, 0) = new_x;
        MATRIX(*res, m, 1) = new_y;
        MATRIX(*res, m, 2) = new_z;
    }

    igraph_vector_destroy(&D3);
    igraph_vector_destroy(&D2);
    igraph_vector_destroy(&D1);
    igraph_matrix_destroy(&dij);
    IGRAPH_FINALLY_CLEAN(4);

    return IGRAPH_SUCCESS;
}
