/*
   igraph library.
   Copyright (C) 2003-2024  The igraph development team <igraph@igraph.org>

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

#include "igraph_random.h"
#include "igraph_interface.h"
#include "igraph_components.h"

#include "core/interruption.h"
#include "layout/layout_internal.h"

static igraph_error_t igraph_layout_i_fr(const igraph_t *graph,
                              igraph_matrix_t *res,
                              igraph_bool_t use_seed,
                              igraph_int_t niter,
                              igraph_real_t start_temp,
                              const igraph_vector_t *weight,
                              const igraph_vector_t *minx,
                              const igraph_vector_t *maxx,
                              const igraph_vector_t *miny,
                              const igraph_vector_t *maxy) {

    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);
    igraph_vector_t dispx, dispy;
    igraph_real_t temp = start_temp;
    igraph_real_t difftemp = start_temp / niter;
    igraph_bool_t conn = true;
    igraph_real_t C = 0;

    IGRAPH_CHECK(igraph_is_connected(graph, &conn, IGRAPH_WEAK));
    if (!conn) {
        C = vcount * sqrt(vcount);
    }

    if (!use_seed) {
        IGRAPH_CHECK(igraph_i_layout_random_bounded(graph, res, minx, maxx, miny, maxy));
    }

    IGRAPH_VECTOR_INIT_FINALLY(&dispx, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&dispy, vcount);

    for (igraph_int_t i = 0; i < niter; i++) {
        IGRAPH_ALLOW_INTERRUPTION();

        /* calculate repulsive forces, we have a special version
           for unconnected graphs */
        igraph_vector_null(&dispx);
        igraph_vector_null(&dispy);
        if (conn) {
            for (igraph_int_t v = 0; v < vcount; v++) {
                for (igraph_int_t u = v + 1; u < vcount; u++) {
                    igraph_real_t dx = MATRIX(*res, v, 0) - MATRIX(*res, u, 0);
                    igraph_real_t dy = MATRIX(*res, v, 1) - MATRIX(*res, u, 1);
                    igraph_real_t dlen = dx * dx + dy * dy;

                    while (dlen == 0) {
                        dx = RNG_UNIF(-1e-9, 1e-9);
                        dy = RNG_UNIF(-1e-9, 1e-9);
                        dlen = dx * dx + dy * dy;
                    }

                    VECTOR(dispx)[v] += dx / dlen;
                    VECTOR(dispy)[v] += dy / dlen;
                    VECTOR(dispx)[u] -= dx / dlen;
                    VECTOR(dispy)[u] -= dy / dlen;
                }
            }
        } else {
            for (igraph_int_t v = 0; v < vcount; v++) {
                for (igraph_int_t u = v + 1; u < vcount; u++) {
                    igraph_real_t dx = MATRIX(*res, v, 0) - MATRIX(*res, u, 0);
                    igraph_real_t dy = MATRIX(*res, v, 1) - MATRIX(*res, u, 1);
                    igraph_real_t dlen, rdlen;

                    dlen = dx * dx + dy * dy;
                    while (dlen == 0) {
                        dx = RNG_UNIF(-1e-9, 1e-9);
                        dy = RNG_UNIF(-1e-9, 1e-9);
                        dlen = dx * dx + dy * dy;
                    }

                    rdlen = sqrt(dlen);

                    VECTOR(dispx)[v] += dx * (C - dlen * rdlen) / (dlen * C);
                    VECTOR(dispy)[v] += dy * (C - dlen * rdlen) / (dlen * C);
                    VECTOR(dispx)[u] -= dx * (C - dlen * rdlen) / (dlen * C);
                    VECTOR(dispy)[u] -= dy * (C - dlen * rdlen) / (dlen * C);
                }
            }
        }

        /* calculate attractive forces */
        for (igraph_int_t e = 0; e < ecount; e++) {
            /* each edge is an ordered pair of vertices v and u */
            igraph_int_t v = IGRAPH_FROM(graph, e);
            igraph_int_t u = IGRAPH_TO(graph, e);
            igraph_real_t dx = MATRIX(*res, v, 0) - MATRIX(*res, u, 0);
            igraph_real_t dy = MATRIX(*res, v, 1) - MATRIX(*res, u, 1);
            igraph_real_t w = weight ? VECTOR(*weight)[e] : 1.0;
            igraph_real_t dlen = sqrt(dx*dx + dy*dy) * w;
            VECTOR(dispx)[v] -= (dx * dlen);
            VECTOR(dispy)[v] -= (dy * dlen);
            VECTOR(dispx)[u] += (dx * dlen);
            VECTOR(dispy)[u] += (dy * dlen);
        }

        /* limit max displacement to temperature t and prevent from
           displacement outside frame */
        for (igraph_int_t v = 0; v < vcount; v++) {
            igraph_real_t dx = VECTOR(dispx)[v] + RNG_UNIF(-1e-9, 1e-9);
            igraph_real_t dy = VECTOR(dispy)[v] + RNG_UNIF(-1e-9, 1e-9);
            igraph_real_t displen = sqrt(dx * dx + dy * dy);

            if (displen > temp) {
                dx *= temp/displen;
                dy *= temp/displen;
            }

            if (displen > 0) {
                MATRIX(*res, v, 0) += dx;
                MATRIX(*res, v, 1) += dy;
            }
            if (minx && MATRIX(*res, v, 0) < VECTOR(*minx)[v]) {
                MATRIX(*res, v, 0) = VECTOR(*minx)[v];
            }
            if (maxx && MATRIX(*res, v, 0) > VECTOR(*maxx)[v]) {
                MATRIX(*res, v, 0) = VECTOR(*maxx)[v];
            }
            if (miny && MATRIX(*res, v, 1) < VECTOR(*miny)[v]) {
                MATRIX(*res, v, 1) = VECTOR(*miny)[v];
            }
            if (maxy && MATRIX(*res, v, 1) > VECTOR(*maxy)[v]) {
                MATRIX(*res, v, 1) = VECTOR(*maxy)[v];
            }
        }

        temp -= difftemp;
    }

    igraph_vector_destroy(&dispx);
    igraph_vector_destroy(&dispy);
    IGRAPH_FINALLY_CLEAN(2);

    return IGRAPH_SUCCESS;
}

/* The grid variant of the layout neglects repulsion beyond this distance. */
#define REPULSION_CUTOFF 2.0

/* Cells are smaller than the cutoff by this factor. With smaller cells, fewer of
 * the examined vertex pairs are farther than the cutoff. */
#define CELLS_PER_CUTOFF 3

/* Vertices sorted by grid cell. Coordinates and forces are stored in this order,
 * so that those of nearby vertices are contiguous in memory. */
typedef struct {
    igraph_int_t steps;           /* number of cells along each axis */
    igraph_vector_int_t start;    /* index of the first vertex of each cell */
    igraph_vector_int_t cell;     /* the cell of each vertex ID */
    igraph_vector_int_t order;    /* vertex IDs, sorted by cell */
    igraph_vector_t x, y, fx, fy; /* coordinates and forces, sorted by cell */
} fr_cells_t;

static igraph_error_t fr_cells_init(fr_cells_t *cells, igraph_int_t vcount) {
    cells->steps = floor(sqrt(vcount) * CELLS_PER_CUTOFF / REPULSION_CUTOFF) + 1;
    IGRAPH_VECTOR_INT_INIT_FINALLY(&cells->start, cells->steps * cells->steps + 1);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&cells->cell, vcount);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&cells->order, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&cells->x, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&cells->y, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&cells->fx, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&cells->fy, vcount);
    IGRAPH_FINALLY_CLEAN(7);
    return IGRAPH_SUCCESS;
}

static void fr_cells_destroy(fr_cells_t *cells) {
    igraph_vector_int_destroy(&cells->start);
    igraph_vector_int_destroy(&cells->cell);
    igraph_vector_int_destroy(&cells->order);
    igraph_vector_destroy(&cells->x);
    igraph_vector_destroy(&cells->y);
    igraph_vector_destroy(&cells->fx);
    igraph_vector_destroy(&cells->fy);
}

/* Row or column of a coordinate. The grid is centered on zero.
 * Coordinates outside of it are assigned to the outermost cells. */
static igraph_int_t fr_cells_which(const fr_cells_t *cells, igraph_real_t coord) {
    const igraph_real_t c = coord * CELLS_PER_CUTOFF / REPULSION_CUTOFF + cells->steps / 2.0;
    /* The negated comparison ensures that NaN is assigned to a valid cell. */
    if (!(c > 0)) {
        return 0;
    }
    return c >= cells->steps ? cells->steps - 1 : (igraph_int_t) c;
}

/* Sorts the vertices by cell, using counting sort. */
static void fr_cells_update(fr_cells_t *cells, const igraph_matrix_t *pos) {
    const igraph_int_t vcount = igraph_matrix_nrow(pos);
    const igraph_int_t cell_count = cells->steps * cells->steps;
    igraph_int_t *start = VECTOR(cells->start);

    igraph_vector_int_null(&cells->start);
    for (igraph_int_t v = 0; v < vcount; v++) {
        const igraph_int_t cell = fr_cells_which(cells, MATRIX(*pos, v, 1)) * cells->steps +
                                  fr_cells_which(cells, MATRIX(*pos, v, 0));
        VECTOR(cells->cell)[v] = cell;
        start[cell]++;
    }
    for (igraph_int_t c = 1; c <= cell_count; c++) {
        start[c] += start[c - 1];
    }
    for (igraph_int_t v = vcount - 1; v >= 0; v--) {
        const igraph_int_t i = --start[ VECTOR(cells->cell)[v] ];
        VECTOR(cells->order)[i] = v;
        VECTOR(cells->x)[i] = MATRIX(*pos, v, 0);
        VECTOR(cells->y)[i] = MATRIX(*pos, v, 1);
    }
}

/* Repulsion between the vertex at index i and those at indices from..to-1. */
static void fr_cells_repulse(fr_cells_t *cells, igraph_int_t i, igraph_int_t from, igraph_int_t to) {
    const igraph_real_t *x = VECTOR(cells->x), *y = VECTOR(cells->y);
    igraph_real_t *fx = VECTOR(cells->fx), *fy = VECTOR(cells->fy);
    const igraph_real_t xi = x[i], yi = y[i];
    igraph_real_t fxi = 0, fyi = 0;

    for (igraph_int_t j = from; j < to; j++) {
        igraph_real_t dx = xi - x[j];
        igraph_real_t dy = yi - y[j];
        igraph_real_t dlen = dx * dx + dy * dy;
        while (dlen == 0) {
            dx = RNG_UNIF(-1e-9, 1e-9);
            dy = RNG_UNIF(-1e-9, 1e-9);
            dlen = dx * dx + dy * dy;
        }
        /* Multiplying by zero beyond the cutoff is faster than a conditional jump,
         * which would often be mispredicted. */
        const igraph_real_t w = (dlen < REPULSION_CUTOFF * REPULSION_CUTOFF) / dlen;
        dx *= w;
        dy *= w;
        fxi += dx;
        fyi += dy;
        fx[j] -= dx;
        fy[j] -= dy;
    }
    fx[i] += fxi;
    fy[i] += fyi;
}

/* Adds the repulsion between all vertex pairs closer than the cutoff to dispx and dispy. */
static void fr_cells_repulsion(fr_cells_t *cells, const igraph_matrix_t *pos,
                               igraph_vector_t *dispx, igraph_vector_t *dispy) {
    const igraph_int_t vcount = igraph_matrix_nrow(pos);
    const igraph_int_t steps = cells->steps;
    const igraph_int_t *start = VECTOR(cells->start);

    fr_cells_update(cells, pos);
    igraph_vector_null(&cells->fx);
    igraph_vector_null(&cells->fy);

    /* Consider each pair of cells once: look only at the rest of the current row and
     * at the next CELLS_PER_CUTOFF rows. Within a row, the vertices are contiguous. */
    for (igraph_int_t y = 0; y < steps; y++) {
        const igraph_int_t last_row = y + CELLS_PER_CUTOFF < steps ? y + CELLS_PER_CUTOFF : steps - 1;
        for (igraph_int_t x = 0; x < steps; x++) {
            const igraph_int_t cell = y * steps + x;
            const igraph_int_t left = x > CELLS_PER_CUTOFF ? x - CELLS_PER_CUTOFF : 0;
            const igraph_int_t right = x + CELLS_PER_CUTOFF < steps ? x + CELLS_PER_CUTOFF : steps - 1;
            for (igraph_int_t i = start[cell]; i < start[cell + 1]; i++) {
                fr_cells_repulse(cells, i, i + 1, start[y * steps + right + 1]);
                for (igraph_int_t row = y + 1; row <= last_row; row++) {
                    fr_cells_repulse(cells, i, start[row * steps + left], start[row * steps + right + 1]);
                }
            }
        }
    }

    for (igraph_int_t i = 0; i < vcount; i++) {
        const igraph_int_t v = VECTOR(cells->order)[i];
        VECTOR(*dispx)[v] += VECTOR(cells->fx)[i];
        VECTOR(*dispy)[v] += VECTOR(cells->fy)[i];
    }
}

static igraph_error_t igraph_layout_i_grid_fr(
        const igraph_t *graph,
        igraph_matrix_t *res, igraph_bool_t use_seed,
        igraph_int_t niter, igraph_real_t start_temp,
        const igraph_vector_t *weight, const igraph_vector_t *minx,
        const igraph_vector_t *maxx, const igraph_vector_t *miny,
        const igraph_vector_t *maxy) {

    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);
    fr_cells_t cells;
    igraph_vector_t dispx, dispy;
    igraph_real_t temp = start_temp;
    igraph_real_t difftemp = start_temp / niter;

    if (!use_seed) {
        IGRAPH_CHECK(igraph_i_layout_random_bounded(graph, res, minx, maxx, miny, maxy));
    }

    IGRAPH_CHECK(fr_cells_init(&cells, vcount));
    IGRAPH_FINALLY(fr_cells_destroy, &cells);

    IGRAPH_VECTOR_INIT_FINALLY(&dispx, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&dispy, vcount);

    for (igraph_int_t i = 0; i < niter; i++) {
        IGRAPH_ALLOW_INTERRUPTION();

        igraph_vector_null(&dispx);
        igraph_vector_null(&dispy);

        /* repulsion */
        fr_cells_repulsion(&cells, res, &dispx, &dispy);

        /* attraction */
        for (igraph_int_t e = 0; e < ecount; e++) {
            igraph_int_t v = IGRAPH_FROM(graph, e);
            igraph_int_t u = IGRAPH_TO(graph, e);
            igraph_real_t dx = MATRIX(*res, v, 0) - MATRIX(*res, u, 0);
            igraph_real_t dy = MATRIX(*res, v, 1) - MATRIX(*res, u, 1);
            igraph_real_t w = weight ? VECTOR(*weight)[e] : 1.0;
            igraph_real_t dlen = sqrt(dx*dx + dy*dy) * w;
            VECTOR(dispx)[v] -= (dx * dlen);
            VECTOR(dispy)[v] -= (dy * dlen);
            VECTOR(dispx)[u] += (dx * dlen);
            VECTOR(dispy)[u] += (dy * dlen);
        }

        /* update */
        for (igraph_int_t v = 0; v < vcount; v++) {
            igraph_real_t dx = VECTOR(dispx)[v] + RNG_UNIF(-1e-9, 1e-9);
            igraph_real_t dy = VECTOR(dispy)[v] + RNG_UNIF(-1e-9, 1e-9);
            igraph_real_t displen = sqrt(dx * dx + dy * dy);

            if (displen > temp) {
                dx *= temp/displen;
                dy *= temp/displen;
            }

            if (displen > 0) {
                MATRIX(*res, v, 0) += dx;
                MATRIX(*res, v, 1) += dy;
            }
            if (minx && MATRIX(*res, v, 0) < VECTOR(*minx)[v]) {
                MATRIX(*res, v, 0) = VECTOR(*minx)[v];
            }
            if (maxx && MATRIX(*res, v, 0) > VECTOR(*maxx)[v]) {
                MATRIX(*res, v, 0) = VECTOR(*maxx)[v];
            }
            if (miny && MATRIX(*res, v, 1) < VECTOR(*miny)[v]) {
                MATRIX(*res, v, 1) = VECTOR(*miny)[v];
            }
            if (maxy && MATRIX(*res, v, 1) > VECTOR(*maxy)[v]) {
                MATRIX(*res, v, 1) = VECTOR(*maxy)[v];
            }
        }

        temp -= difftemp;
    }

    igraph_vector_destroy(&dispx);
    igraph_vector_destroy(&dispy);
    fr_cells_destroy(&cells);
    IGRAPH_FINALLY_CLEAN(3);
    return IGRAPH_SUCCESS;
}

/**
 * \ingroup layout
 * \function igraph_layout_fruchterman_reingold
 * \brief Places the vertices on a plane according to the Fruchterman-Reingold algorithm.
 *
 * </para><para>
 * This is a force-directed layout that simulates an attractive force \c f_a between
 * connected vertex pairs and a repulsive force \c f_r between all vertex pairs.
 * The forces are computed as a function of the distance \c d between the two vertices as
 *
 * </para><para>
 * <code>f_a(d) = -w * d^2</code> and <code>f_r(d) = 1/d</code>,
 *
 * </para><para>
 * where \c w represents the edge weight. The equilibrium distance of two connected
 * vertices is thus <code>w^(-1/3)</code>, assuming no other forces acting on them.
 *
 * </para><para>
 * In disconnected graphs, igraph effectively inserts a weak connection of weight
 * <code>n^(-3/2)</code> between all pairs of vertices, where \c n is the vertex count.
 * This ensures that components are kept near each other.
 *
 * </para><para>
 * The grid-based variant of the algorithm, controlled by the \p grid parameter,
 * is faster on large graphs, but neglects the repulsion between distant vertices.
 * Its layouts are typically more compact, and may differ considerably from those
 * of the exact variant.
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * Fruchterman, T.M.J. and Reingold, E.M.:
 * Graph Drawing by Force-directed Placement.
 * Software -- Practice and Experience, 21/11, 1129--1164,
 * 1991. https://doi.org/10.1002/spe.4380211102
 *
 * \param graph Pointer to an initialized graph object.
 * \param res Pointer to an initialized matrix object. This will
 *        contain the result and will be resized as needed.
 * \param use_seed If true the supplied values in the
 *        \p res argument are used as an initial layout, if
 *        false a random initial layout is used.
 * \param niter The number of iterations to do. A reasonable
 *        default value is 500.
 * \param start_temp Start temperature. This is the maximum amount
 *        of movement allowed along one axis, within one step, for a
 *        vertex. Currently it is decreased linearly to zero during
 *        the iteration.
 * \param grid Whether to use the faster, approximate grid-based
 *        variant of the algorithm. Possible values: \c
 *        IGRAPH_LAYOUT_GRID, \c IGRAPH_LAYOUT_NOGRID, \c
 *        IGRAPH_LAYOUT_AUTOGRID. The last one uses the grid-based
 *        version only for large graphs, currently the ones with
 *        more than 1000 vertices.
 * \param weights Pointer to a vector containing edge weights. Weights must
 *        be positive. If \c NULL, all edges are assumed to have weight 1.
 *        The attraction along the edges will be multiplied by the weights,
 *        resulting in vertices connected by a high-weight edge being placed
 *        closer together.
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
 * Time complexity: O(|V|^2) in each
 * iteration, |V| is the number of
 * vertices in the graph.
 */

igraph_error_t igraph_layout_fruchterman_reingold(const igraph_t *graph,
                                       igraph_matrix_t *res,
                                       igraph_bool_t use_seed,
                                       igraph_int_t niter,
                                       igraph_real_t start_temp,
                                       igraph_layout_grid_t grid,
                                       const igraph_vector_t *weights,
                                       const igraph_vector_t *minx,
                                       const igraph_vector_t *maxx,
                                       const igraph_vector_t *miny,
                                       const igraph_vector_t *maxy) {

    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);

    if (niter < 0) {
        IGRAPH_ERROR("Number of iterations must be non-negative in "
                     "Fruchterman-Reingold layout.", IGRAPH_EINVAL);
    }

    if (use_seed && (igraph_matrix_nrow(res) != vcount ||
                     igraph_matrix_ncol(res) != 2)) {
        IGRAPH_ERROR("Invalid start position matrix size in "
                     "Fruchterman-Reingold layout.", IGRAPH_EINVAL);
    }

    if (weights && igraph_vector_size(weights) != ecount) {
        IGRAPH_ERROR("Invalid weight vector length.", IGRAPH_EINVAL);
    }
    if (weights && ecount > 0 && !(igraph_vector_min(weights) > 0)) {
        IGRAPH_ERROR("Weights must be positive for Fruchterman-Reingold layout.", IGRAPH_EINVAL);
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

    if (grid == IGRAPH_LAYOUT_AUTOGRID) {
        if (vcount > 1000) {
            grid = IGRAPH_LAYOUT_GRID;
        } else {
            grid = IGRAPH_LAYOUT_NOGRID;
        }
    }

    if (grid == IGRAPH_LAYOUT_GRID) {
        return igraph_layout_i_grid_fr(graph, res, use_seed, niter, start_temp,
                                       weights, minx, maxx, miny, maxy);
    } else {
        return igraph_layout_i_fr(graph, res, use_seed, niter, start_temp,
                                  weights, minx, maxx, miny, maxy);
    }
}

/**
 * \function igraph_layout_fruchterman_reingold_3d
 * \brief 3D Fruchterman-Reingold algorithm.
 *
 * This is the 3D version of the force-based Fruchterman-Reingold layout.
 * See \ref igraph_layout_fruchterman_reingold() for the 2D version.
 *
 * \param graph Pointer to an initialized graph object.
 * \param res Pointer to an initialized matrix object. This will
 *        contain the result and will be resized as needed.
 * \param use_seed If true the supplied values in the
 *        \p res argument are used as an initial layout, if
 *        false a random initial layout is used.
 * \param niter The number of iterations to do. A reasonable
 *        default value is 500.
 * \param start_temp Start temperature. This is the maximum amount
 *        of movement allowed along one axis, within one step, for a
 *        vertex. Currently it is decreased linearly to zero during
 *        the iteration.
 * \param weights Pointer to a vector containing edge weights. Weights must
 *        be positive. If \c NULL, all edges are assumed to have weight 1.
 *        The attraction along the edges will be multiplied by the weights,
 *        resulting in vertices connected by a high-weight edge being placed
 *        closer together.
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
 * Added in version 0.2.</para><para>
 *
 * Time complexity: O(|V|^2) in each
 * iteration, |V| is the number of
 * vertices in the graph.
 *
 */

igraph_error_t igraph_layout_fruchterman_reingold_3d(const igraph_t *graph,
        igraph_matrix_t *res,
        igraph_bool_t use_seed,
        igraph_int_t niter,
        igraph_real_t start_temp,
        const igraph_vector_t *weights,
        const igraph_vector_t *minx,
        const igraph_vector_t *maxx,
        const igraph_vector_t *miny,
        const igraph_vector_t *maxy,
        const igraph_vector_t *minz,
        const igraph_vector_t *maxz) {

    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);
    igraph_vector_t dispx, dispy, dispz;
    igraph_real_t temp = start_temp;
    igraph_real_t difftemp = start_temp / niter;
    igraph_bool_t conn = true;
    igraph_real_t C = 0;

    if (niter < 0) {
        IGRAPH_ERROR("Number of iterations must be non-negative in "
                     "Fruchterman-Reingold layout.", IGRAPH_EINVAL);
    }

    if (use_seed && (igraph_matrix_nrow(res) != vcount ||
                     igraph_matrix_ncol(res) != 3)) {
        IGRAPH_ERROR("Invalid start position matrix size in "
                     "Fruchterman-Reingold layout.", IGRAPH_EINVAL);
    }

    if (weights && igraph_vector_size(weights) != igraph_ecount(graph)) {
        IGRAPH_ERROR("Invalid weight vector length.", IGRAPH_EINVAL);
    }
    if (weights && ecount > 0 && !(igraph_vector_min(weights) > 0)) {
        IGRAPH_ERROR("Weights must be positive for Fruchterman-Reingold layout.", IGRAPH_EINVAL);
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

    IGRAPH_CHECK(igraph_is_connected(graph, &conn, IGRAPH_WEAK));
    if (!conn) {
        C = vcount * sqrt(vcount);
    }

    if (!use_seed) {
        IGRAPH_CHECK(igraph_i_layout_random_bounded_3d(graph, res, minx, maxx, miny, maxy, minz, maxz));
    }

    IGRAPH_VECTOR_INIT_FINALLY(&dispx, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&dispy, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&dispz, vcount);

    for (igraph_int_t i = 0; i < niter; i++) {
        IGRAPH_ALLOW_INTERRUPTION();

        /* calculate repulsive forces, we have a special version
           for unconnected graphs */
        igraph_vector_null(&dispx);
        igraph_vector_null(&dispy);
        igraph_vector_null(&dispz);
        if (conn) {
            for (igraph_int_t v = 0; v < vcount; v++) {
                for (igraph_int_t u = v + 1; u < vcount; u++) {
                    igraph_real_t dx = MATRIX(*res, v, 0) - MATRIX(*res, u, 0);
                    igraph_real_t dy = MATRIX(*res, v, 1) - MATRIX(*res, u, 1);
                    igraph_real_t dz = MATRIX(*res, v, 2) - MATRIX(*res, u, 2);
                    igraph_real_t dlen = dx * dx + dy * dy + dz * dz;

                    while (dlen == 0) {
                        dx = RNG_UNIF(-1e-9, 1e-9);
                        dy = RNG_UNIF(-1e-9, 1e-9);
                        dz = RNG_UNIF(-1e-9, 1e-9);
                        dlen = dx * dx + dy * dy + dz * dz;
                    }

                    VECTOR(dispx)[v] += dx / dlen;
                    VECTOR(dispy)[v] += dy / dlen;
                    VECTOR(dispz)[v] += dz / dlen;
                    VECTOR(dispx)[u] -= dx / dlen;
                    VECTOR(dispy)[u] -= dy / dlen;
                    VECTOR(dispz)[u] -= dz / dlen;
                }
            }
        } else {
            for (igraph_int_t v = 0; v < vcount; v++) {
                for (igraph_int_t u = v + 1; u < vcount; u++) {
                    igraph_real_t dx = MATRIX(*res, v, 0) - MATRIX(*res, u, 0);
                    igraph_real_t dy = MATRIX(*res, v, 1) - MATRIX(*res, u, 1);
                    igraph_real_t dz = MATRIX(*res, v, 2) - MATRIX(*res, u, 2);
                    igraph_real_t dlen, rdlen;

                    dlen = dx * dx + dy * dy + dz * dz;
                    while (dlen == 0) {
                        dx = RNG_UNIF(-1e-9, 1e-9);
                        dy = RNG_UNIF(-1e-9, 1e-9);
                        dz = RNG_UNIF(-1e-9, 1e-9);
                        dlen = dx * dx + dy * dy + dz * dz;
                    }

                    rdlen = sqrt(dlen);

                    VECTOR(dispx)[v] += dx * (C - dlen * rdlen) / (dlen * C);
                    VECTOR(dispy)[v] += dy * (C - dlen * rdlen) / (dlen * C);
                    VECTOR(dispz)[v] += dz * (C - dlen * rdlen) / (dlen * C);
                    VECTOR(dispx)[u] -= dx * (C - dlen * rdlen) / (dlen * C);
                    VECTOR(dispy)[u] -= dy * (C - dlen * rdlen) / (dlen * C);
                    VECTOR(dispz)[u] -= dz * (C - dlen * rdlen) / (dlen * C);
                }
            }
        }

        /* calculate attractive forces */
        for (igraph_int_t e = 0; e < ecount; e++) {
            /* each edges is an ordered pair of vertices v and u */
            igraph_int_t v = IGRAPH_FROM(graph, e);
            igraph_int_t u = IGRAPH_TO(graph, e);
            igraph_real_t dx = MATRIX(*res, v, 0) - MATRIX(*res, u, 0);
            igraph_real_t dy = MATRIX(*res, v, 1) - MATRIX(*res, u, 1);
            igraph_real_t dz = MATRIX(*res, v, 2) - MATRIX(*res, u, 2);
            igraph_real_t w = weights ? VECTOR(*weights)[e] : 1.0;
            igraph_real_t dlen = sqrt(dx * dx + dy * dy + dz * dz) * w;
            VECTOR(dispx)[v] -= (dx * dlen);
            VECTOR(dispy)[v] -= (dy * dlen);
            VECTOR(dispz)[v] -= (dz * dlen);
            VECTOR(dispx)[u] += (dx * dlen);
            VECTOR(dispy)[u] += (dy * dlen);
            VECTOR(dispz)[u] += (dz * dlen);
        }

        /* limit max displacement to temperature t and prevent from
           displacement outside frame */
        for (igraph_int_t v = 0; v < vcount; v++) {
            igraph_real_t dx = VECTOR(dispx)[v] + RNG_UNIF(-1e-9, 1e-9);
            igraph_real_t dy = VECTOR(dispy)[v] + RNG_UNIF(-1e-9, 1e-9);
            igraph_real_t dz = VECTOR(dispz)[v] + RNG_UNIF(-1e-9, 1e-9);
            igraph_real_t displen = sqrt(dx * dx + dy * dy + dz * dz);

            if (displen > temp) {
                dx *= temp/displen;
                dy *= temp/displen;
                dz *= temp/displen;
            }

            if (displen > 0) {
                MATRIX(*res, v, 0) += dx;
                MATRIX(*res, v, 1) += dy;
                MATRIX(*res, v, 2) += dz;
            }
            if (minx && MATRIX(*res, v, 0) < VECTOR(*minx)[v]) {
                MATRIX(*res, v, 0) = VECTOR(*minx)[v];
            }
            if (maxx && MATRIX(*res, v, 0) > VECTOR(*maxx)[v]) {
                MATRIX(*res, v, 0) = VECTOR(*maxx)[v];
            }
            if (miny && MATRIX(*res, v, 1) < VECTOR(*miny)[v]) {
                MATRIX(*res, v, 1) = VECTOR(*miny)[v];
            }
            if (maxy && MATRIX(*res, v, 1) > VECTOR(*maxy)[v]) {
                MATRIX(*res, v, 1) = VECTOR(*maxy)[v];
            }
            if (minz && MATRIX(*res, v, 2) < VECTOR(*minz)[v]) {
                MATRIX(*res, v, 2) = VECTOR(*minz)[v];
            }
            if (maxz && MATRIX(*res, v, 2) > VECTOR(*maxz)[v]) {
                MATRIX(*res, v, 2) = VECTOR(*maxz)[v];
            }
        }

        temp -= difftemp;
    }

    igraph_vector_destroy(&dispx);
    igraph_vector_destroy(&dispy);
    igraph_vector_destroy(&dispz);
    IGRAPH_FINALLY_CLEAN(3);

    return IGRAPH_SUCCESS;
}
