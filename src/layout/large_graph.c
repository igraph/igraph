/*
   igraph library.
   Copyright (C) 2003-2026  The igraph development team <igraph@igraph.org>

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

#include "igraph_bitset.h"
#include "igraph_interface.h"
#include "igraph_progress.h"
#include "igraph_random.h"
#include "igraph_visitor.h"

#include "core/grid.h"
#include "core/interruption.h"
#include "core/math.h" /* M_PI */

/* Scales the vector (x, y) to unit length. Zero vectors are left unchanged. */
static void igraph_i_norm2d(igraph_real_t *x, igraph_real_t *y) {
    const igraph_real_t len = sqrt(*x * *x + *y * *y);
    if (len != 0) {
        *x /= len;
        *y /= len;
    }
}

/**
 * \function igraph_layout_lgl
 * \brief Force-based layout algorithm for large graphs.
 *
 * </para><para>
 * This is a layout generator similar to the Large Graph Layout
 * algorithm and program (https://lgl.sourceforge.net/). It is a force-directed
 * algorithm, but uses the forces of the Fruchterman-Reingold algorithm instead
 * of those of LGL. To make it fast on large graphs, vertices are placed on a
 * grid, and repulsion is calculated only between vertices that are close to each
 * other.
 *
 * </para><para>
 * The layout is built in steps. The root vertex is placed first, its neighbors
 * are added in the first step, its second neighbors in the second step, and so
 * on. In each step, the positions of all vertices placed so far are refined in
 * up to \p maxiter iterations.
 *
 * </para><para>
 * The order in which vertices are added is determined by a spanning tree of the
 * graph. The original LGL algorithm uses a minimum spanning tree, computed from
 * edge weights. This function does not use weights, and uses a breadth-first
 * search tree starting from the root vertex instead.
 *
 * </para><para>
 * The equilibrium edge length, i.e. the distance of two connected vertices when no
 * other forces are acting on them, is about <code>sqrt(area / |V|)</code>, where
 * |V| is the number of vertices. With the recommended \p area, this is
 * <code>sqrt(|V|)</code>.
 *
 * </para><para>
 * This layout works best for large sparse graphs with a tree-like or spatial
 * structure, such as trees, meshes, road networks and power grids. For dense
 * graphs, and for graphs with many high-degree vertices,
 * \ref igraph_layout_fruchterman_reingold() or \ref igraph_layout_drl() may give
 * better results.
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * A. T. Adai, S. V. Date, S. Wieland, and E. M. Marcotte:
 * LGL: Creating a Map of Protein Function with an Algorithm for Visualizing
 * Very Large Biological Networks.
 * Journal of Molecular Biology 340(1), 179--190 (2004).
 * https://doi.org/10.1016/j.jmb.2004.04.047
 *
 * \param graph The (initialized) graph object to place. It must be connected;
 *   disconnected graphs are not handled by the algorithm.
 * \param res Pointer to an initialized matrix object to hold the
 *   result. It will be resized if needed.
 * \param maxiter The maximum number of iterations in each step. A reasonable
 *   default is 150. The running time is roughly proportional to this value.
 * \param maxdelta The maximum distance a vertex may move in the first iteration
 *   of each step. The limit then decreases towards zero over successive
 *   iterations, at a rate set by \p coolexp. A reasonable default is
 *   <code>2 * sqrt(area / |V|)</code>, twice the equilibrium edge length.
 *   Much larger values tend to produce tangled layouts.
 * \param area The nominal area of the layout, which sets its scale. Vertices may
 *   be placed outside of this area. A reasonable default is
 *   <code>|V|^2</code>. When changing it, adjust \p maxdelta, \p repulserad and
 *   \p cellsize as recommended, otherwise the layout may be poor or slow to
 *   compute.
 * \param coolexp The cooling exponent. In iteration \c i of each step, counting
 *   from zero, vertices may move at most a distance of
 *   <code>maxdelta * (1 - i / maxiter)^coolexp</code>. Must be positive.
 *   A reasonable default is 1.5.
 * \param repulserad The repulsion between two vertices drops to zero at a
 *   distance equal to the cube root of this value. A reasonable default is
 *   <code>area * |V|</code>. This parameter usually has little effect, as
 *   \p cellsize limits the repulsion to much shorter distances.
 * \param cellsize The side length of the square grid cells. Vertices repel each
 *   other only if they are closer than this. A reasonable default is
 *   <code>1.5 * sqrt(area / |V|)</code>, 1.5 times the equilibrium edge
 *   length. Values up to about twice as large can improve the layout of trees,
 *   but increase the running time.
 * \param root The root vertex, from which the layout is built up. If negative,
 *   a random vertex is chosen.
 * \return Error code.
 *
 * Added in version 0.2.</para><para>
 *
 * Time complexity: ideally O(dia*maxiter*(|V|+|E|)), where |V| is the number
 * of vertices, |E| is the number of edges and dia is the diameter of the graph.
 * The worst case is O(dia*maxiter*(|V|^2+|E|)), when all vertices happen to be
 * in the same grid cell.
 */
igraph_error_t igraph_layout_lgl(const igraph_t *graph, igraph_matrix_t *res,
                      igraph_int_t maxiter, igraph_real_t maxdelta,
                      igraph_real_t area, igraph_real_t coolexp,
                      igraph_real_t repulserad, igraph_real_t cellsize,
                      igraph_int_t root) {

    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);
    const igraph_real_t epsilon = 1e-5;
    igraph_vector_int_t vids;
    igraph_vector_int_t layers;
    igraph_vector_int_t parents;
    igraph_vector_int_t edges;
    igraph_2dgrid_t grid;
    igraph_vector_int_t eids;
    igraph_bitset_t processed; /* have the edges of this vertex been considered? */
    igraph_vector_t forcex;
    igraph_vector_t forcey;

    if (vcount == 0) {
        /* We skip parameter checks for the null graph, as following the recommendations
         * for parameter choices in the documentation would lead to zero values that are
         * considered invalid in general, but don't cause problems for the null graph. */
        IGRAPH_CHECK(igraph_matrix_resize(res, 0, 2));
        return IGRAPH_SUCCESS;
    }

    if (maxiter < 0) {
        IGRAPH_ERRORF("Maximum number of iterations must not be negative, got %" IGRAPH_PRId ".", IGRAPH_EINVAL, maxiter);
    }

    if (!(maxdelta > 0)) {
        IGRAPH_ERRORF("Maximum delta must be positive, got %g.", IGRAPH_EINVAL, maxdelta);
    }

    if (!(area > 0)) {
        IGRAPH_ERRORF("Placement area size must be positive, got %g.", IGRAPH_EINVAL, area);
    }

    if (!(coolexp > 0)) {
        IGRAPH_ERRORF("Cooling exponent must be positive, got %g.", IGRAPH_EINVAL, coolexp);
    }

    if (!(repulserad > 0)) {
        IGRAPH_ERRORF("Repulsion cutoff radius must be positive, got %g.", IGRAPH_EINVAL, repulserad);
    }

    if (!(cellsize > 0)) {
        IGRAPH_ERRORF("Cell size must be positive, got %g.", IGRAPH_EINVAL, cellsize);
    }

    const igraph_real_t frk = sqrt(area / vcount);
    const igraph_real_t radius = sqrt(area / M_PI); /* radius of a disk with the given area */

    IGRAPH_CHECK(igraph_matrix_resize(res, vcount, 2));

    /* Note: The LGL paper describes an algorithm that uses weights, and
     * determines the layers by traversing the minimum spanning tree (MST)
     * of the weighted graph starting from a chosen root. This function
     * does not currently use weights, so all spanning trees are of the
     * same weight. Therefore, we currently use a BFS traversal of the
     * original graph from the root.
     *
     * TODO: If this function is updated to handle weights, it should
     * construct the MST and traverse that instead. */

    if (root < 0) {
        root = RNG_INTEGER(0, vcount - 1);
    }

    /* Assign the layers */
    IGRAPH_VECTOR_INT_INIT_FINALLY(&vids, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&layers, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&parents, 0);
    IGRAPH_CHECK(igraph_bfs_simple(graph, root, IGRAPH_ALL, &vids, &layers, &parents));
    const igraph_int_t layer_count = igraph_vector_int_size(&layers) - 1;

    /* Check whether we have reached all the vertices -- if not, the graph is
     * disconnected */
    if (igraph_vector_int_min(&parents) <= -2) {
        IGRAPH_WARNING("LGL layout does not support disconnected graphs yet.");
    }

    IGRAPH_VECTOR_INT_INIT_FINALLY(&edges, 0);
    IGRAPH_CHECK(igraph_vector_int_reserve(&edges, ecount));
    IGRAPH_VECTOR_INT_INIT_FINALLY(&eids, 0);
    IGRAPH_BITSET_INIT_FINALLY(&processed, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&forcex, vcount);
    IGRAPH_VECTOR_INIT_FINALLY(&forcey, vcount);

    /* Place the vertices randomly */
    IGRAPH_CHECK(igraph_layout_random(graph, res));
    igraph_matrix_scale(res, radius);

    /* This is the grid for calculating the vertices near to a given vertex */
    IGRAPH_CHECK(igraph_2dgrid_init(&grid, res,
                                    -radius, radius, cellsize,
                                    -radius, radius, cellsize));
    IGRAPH_FINALLY(igraph_2dgrid_destroy, &grid);

    /* Place the root vertex */
    igraph_2dgrid_add(&grid, root, 0, 0);
    IGRAPH_BIT_SET(processed, root);

    igraph_real_t H_n = 0; /* harmonic number */
    for (igraph_int_t actlayer = 1; actlayer < layer_count; actlayer++) {
        H_n += 1.0 / actlayer;
    }

    for (igraph_int_t actlayer = 1; actlayer < layer_count; actlayer++) {
        const igraph_real_t sconst = radius / H_n;

        /*-----------------------------------------*/
        /* Step 1: place the next layer on spheres */
        /*-----------------------------------------*/

        igraph_int_t j = VECTOR(layers)[actlayer];
        for (igraph_int_t i = VECTOR(layers)[actlayer - 1];
             i < VECTOR(layers)[actlayer]; i++) {

            igraph_real_t massx, massy;
            igraph_real_t px, py;
            igraph_real_t sx, sy;
            const igraph_int_t vid = VECTOR(vids)[i];
            igraph_int_t par = VECTOR(parents)[vid];

            if (par < 0) {
                /* This is the root, the only vertex in 'vids' without a parent.
                 * Its neighbors are placed around it. */
                par = vid;
            }

            IGRAPH_ALLOW_INTERRUPTION();
            igraph_2dgrid_getcenter(&grid, &massx, &massy);
            igraph_i_norm2d(&massx, &massy);
            px = MATRIX(*res, vid, 0) - MATRIX(*res, par, 0);
            py = MATRIX(*res, vid, 1) - MATRIX(*res, par, 1);
            igraph_i_norm2d(&px, &py);
            sx = massx + px + MATRIX(*res, vid, 0);
            sy = massy + py + MATRIX(*res, vid, 1);

            /* The neighbors of 'vid' */
            while (j < VECTOR(layers)[actlayer + 1] && VECTOR(parents)[VECTOR(vids)[j]] == vid) {
                igraph_real_t rx, ry;
                if (actlayer == 1) {
                    igraph_real_t phi = 2 * M_PI / (VECTOR(layers)[2] - 1) * (j - 1);
                    rx = cos(phi);
                    ry = sin(phi);
                } else {
                    rx = RNG_UNIF(-1, 1);
                    ry = RNG_UNIF(-1, 1);
                }
                igraph_i_norm2d(&rx, &ry);
                rx = rx / actlayer * sconst;
                ry = ry / actlayer * sconst;
                igraph_2dgrid_add(&grid, VECTOR(vids)[j], sx + rx, sy + ry);
                j++;
            }
        }

        /*-----------------------------------------*/
        /* Step 2: add the edges of the next layer */
        /*-----------------------------------------*/

        for (igraph_int_t i = VECTOR(layers)[actlayer];
             i < VECTOR(layers)[actlayer + 1]; i++) {
            const igraph_int_t vid = VECTOR(vids)[i];
            IGRAPH_ALLOW_INTERRUPTION();
            IGRAPH_CHECK(igraph_incident(graph, &eids, vid, IGRAPH_ALL, IGRAPH_LOOPS));
            const igraph_int_t incident_count = igraph_vector_int_size(&eids);
            for (igraph_int_t k = 0; k < incident_count; k++) {
                const igraph_int_t eid = VECTOR(eids)[k];
                /* Add each edge only once, when considering its second endpoint. */
                if (IGRAPH_BIT_TEST(processed, IGRAPH_OTHER(graph, eid, vid))) {
                    igraph_vector_int_push_back(&edges, eid); /* reserved */
                }
            }
            IGRAPH_BIT_SET(processed, vid);
        }

        /*-----------------------------------------*/
        /* Step 3: let the springs spring          */
        /*-----------------------------------------*/

        const igraph_int_t active_edge_count = igraph_vector_int_size(&edges);
        igraph_real_t maxchange = IGRAPH_INFINITY;
        for (igraph_int_t it = 0; it < maxiter && maxchange > epsilon; it++) {
            /* The maximum allowed movement in this iteration */
            const igraph_real_t t = maxdelta * pow((maxiter - it) / (igraph_real_t) maxiter, coolexp);
            igraph_2dgrid_iterator_t vidit;
            igraph_int_t vid, nei;

            IGRAPH_PROGRESS("Large graph layout",
                            100.0 * ((actlayer - 1.0) / (layer_count - 1.0) + it / (maxiter * (layer_count - 1.0))),
                            NULL);

            igraph_vector_null(&forcex);
            igraph_vector_null(&forcey);
            maxchange = 0;

            /* attractive "forces" along the edges */
            for (igraph_int_t i = 0; i < active_edge_count; i++) {
                const igraph_int_t from = IGRAPH_FROM(graph, VECTOR(edges)[i]);
                const igraph_int_t to = IGRAPH_TO(graph, VECTOR(edges)[i]);
                igraph_real_t xd, yd, dist, force;
                IGRAPH_ALLOW_INTERRUPTION();
                xd = MATRIX(*res, from, 0) - MATRIX(*res, to, 0);
                yd = MATRIX(*res, from, 1) - MATRIX(*res, to, 1);
                dist = sqrt(xd*xd + yd*yd);
                if (dist != 0) {
                    xd /= dist;
                    yd /= dist;
                }
                force = dist * dist / frk;
                VECTOR(forcex)[from] -= xd * force;
                VECTOR(forcex)[to]   += xd * force;
                VECTOR(forcey)[from] -= yd * force;
                VECTOR(forcey)[to]   += yd * force;
            }

            /* repulsive "forces" of the vertices nearby */
            igraph_2dgrid_reset(&grid, &vidit);
            while ( (vid = igraph_2dgrid_next(&grid, &vidit) - 1) != -1) {
                while ( (nei = igraph_2dgrid_next_nei(&grid, &vidit) - 1) != -1) {
                    igraph_real_t xd = MATRIX(*res, vid, 0) - MATRIX(*res, nei, 0);
                    igraph_real_t yd = MATRIX(*res, vid, 1) - MATRIX(*res, nei, 1);
                    igraph_real_t dist = sqrt(xd*xd + yd*yd);
                    igraph_real_t force;
                    if (dist < cellsize) {
                        if (dist == 0) {
                            dist = epsilon;
                        }
                        xd /= dist;
                        yd /= dist;
                        force = frk * frk * (1.0 / dist - dist * dist / repulserad);
                        VECTOR(forcex)[vid] += xd * force;
                        VECTOR(forcex)[nei] -= xd * force;
                        VECTOR(forcey)[vid] += yd * force;
                        VECTOR(forcey)[nei] -= yd * force;
                    }
                }
            }

            /* apply the changes */
            for (igraph_int_t i = 0; i < VECTOR(layers)[actlayer + 1]; i++) {
                const igraph_int_t vvid = VECTOR(vids)[i];
                igraph_real_t fx = VECTOR(forcex)[vvid];
                igraph_real_t fy = VECTOR(forcey)[vvid];
                igraph_real_t ded = sqrt(fx*fx + fy*fy);
                if (ded > t) {
                    ded = t / ded;
                    fx *= ded;
                    fy *= ded;
                }
                igraph_2dgrid_move(&grid, vvid, fx, fy);
                if (fx > maxchange) {
                    maxchange = fx;
                }
                if (fy > maxchange) {
                    maxchange = fy;
                }
            }
        }
    }

    IGRAPH_PROGRESS("Large graph layout", 100.0, NULL);

    igraph_vector_int_destroy(&vids);
    igraph_vector_int_destroy(&layers);
    igraph_vector_int_destroy(&parents);
    igraph_vector_int_destroy(&edges);
    igraph_2dgrid_destroy(&grid);
    igraph_vector_int_destroy(&eids);
    igraph_bitset_destroy(&processed);
    igraph_vector_destroy(&forcex);
    igraph_vector_destroy(&forcey);
    IGRAPH_FINALLY_CLEAN(9);

    return IGRAPH_SUCCESS;
}
