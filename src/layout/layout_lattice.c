/*
   igraph library.
   Copyright (C) 2026  The igraph development team

   This program is free software; you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation; either version 2 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program; if not, write to the Free Software
   Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
   02110-1301 USA

*/

#include "igraph_layout.h"

#include "igraph_interface.h"

#include "constructors/lattices.h"
#include "core/interruption.h"
#include "math/safe_intop.h"

#include <math.h>

static igraph_error_t lattice_coordinates(igraph_matrix_t *res,
                                          const igraph_vector_int_t *lengths,
                                          const igraph_vector_int_t *starts,
                                          igraph_bool_t hexagonal) {
    igraph_real_t dx, first_column;
    igraph_int_t id, row_count;
    int iter;

    row_count = igraph_vector_int_size(lengths);
    if (row_count == 0) {
        return IGRAPH_SUCCESS;
    }

    dx = sqrt(3.0) / 2;
    first_column = VECTOR(*starts)[0];
    id = 0;
    iter = 0;

    for (igraph_int_t j = 0; j < row_count; ++j) {
        for (igraph_int_t i = 0; i < VECTOR(*lengths)[j]; ++i, ++id) {
            igraph_int_t k;

            IGRAPH_ALLOW_INTERRUPTION_LIMITED(iter, 1024);
            k = VECTOR(*starts)[j] + i;
            if (hexagonal) {
                /* Odd columns sit half a unit above even ones. */
                MATRIX(*res, id, 0) = dx * ((igraph_real_t) k - first_column + j - 1);
                MATRIX(*res, id, 1) = 1.5 * j + 0.5 * (k % 2) - 1;
            } else {
                /* Multiplying these coordinates by sqrt(3) gives hexagon centers. */
                MATRIX(*res, id, 0) = k - first_column + 0.5 * j;
                MATRIX(*res, id, 1) = dx * j;
            }
        }
    }

    return IGRAPH_SUCCESS;
}

static igraph_error_t layout_lattice(const igraph_t *graph, igraph_matrix_t *res,
                                     const igraph_vector_int_t *dims, igraph_bool_t hexagonal) {
    igraph_vector_int_t lengths, starts;
    igraph_int_t n;
    igraph_bool_t empty;

    IGRAPH_CHECK(igraph_i_lattice_dims_validate(dims, &empty));
    if (empty) {
        if (graph && igraph_vcount(graph) != 0) {
            IGRAPH_ERROR("Vertex count does not match the lattice dimensions.", IGRAPH_EINVAL);
        }
        return igraph_matrix_resize(res, 0, 2);
    }

    IGRAPH_VECTOR_INT_INIT_FINALLY(&lengths, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&starts, 0);
    if (hexagonal) {
        IGRAPH_CHECK(igraph_i_hexagonal_lattice_rows(dims, &lengths, &starts));
    } else {
        IGRAPH_CHECK(igraph_i_triangular_lattice_rows(dims, &lengths, &starts));
    }
    IGRAPH_CHECK(igraph_i_safe_vector_int_sum(&lengths, &n));
    if (graph && igraph_vcount(graph) != n) {
        IGRAPH_ERROR("Vertex count does not match the lattice dimensions.", IGRAPH_EINVAL);
    }
    IGRAPH_CHECK(igraph_matrix_resize(res, n, 2));
    IGRAPH_CHECK(lattice_coordinates(res, &lengths, &starts, hexagonal));

    igraph_vector_int_destroy(&starts);
    igraph_vector_int_destroy(&lengths);
    IGRAPH_FINALLY_CLEAN(2);

    return IGRAPH_SUCCESS;
}

/**
 * \ingroup layout
 * \function igraph_layout_hexagonal
 * \brief Places the vertices of a hexagonal lattice in the plane.
 *
 * \experimental
 *
 * The rows of the result follow the vertex order of \ref igraph_hexagonal_lattice().
 * Neighboring vertices are one unit apart for all three lattice shapes.
 * The center of the first hexagon is at the origin.
 * For the same dimensions, the coordinates from \ref igraph_layout_triangular()
 * multiplied by <code>sqrt(3)</code> give the centers of the hexagons.
 *
 * \param graph A graph with the vertex count implied by \p dims, or \c NULL.
 *        Only the vertex count is used.
 * \param res An initialized matrix, resized to one row per vertex and two columns.
 * \param dims The one, two or three non-negative dimensions passed to
 *        \ref igraph_hexagonal_lattice(). A zero dimension gives an empty layout.
 * \return Error code. \c IGRAPH_EINVAL for invalid dimensions or a vertex count mismatch.
 *
 * Time complexity: O(|V|), where |V| is the number of vertices.
 */
igraph_error_t igraph_layout_hexagonal(const igraph_t *graph, igraph_matrix_t *res,
                                       const igraph_vector_int_t *dims) {
    return layout_lattice(graph, res, dims, true);
}

/**
 * \ingroup layout
 * \function igraph_layout_triangular
 * \brief Places the vertices of a triangular lattice in the plane.
 *
 * \experimental
 *
 * The rows of the result follow the vertex order of \ref igraph_triangular_lattice().
 * Neighboring vertices are one unit apart for all three lattice shapes.
 * The first vertex is at the origin.
 * Multiplying these coordinates by <code>sqrt(3)</code> gives the centers of the hexagons
 * drawn by \ref igraph_layout_hexagonal() with the same dimensions.
 *
 * \param graph A graph with the vertex count implied by \p dims, or \c NULL.
 *        Only the vertex count is used.
 * \param res An initialized matrix, resized to one row per vertex and two columns.
 * \param dims The one, two or three non-negative dimensions passed to
 *        \ref igraph_triangular_lattice(). A zero dimension gives an empty layout.
 * \return Error code. \c IGRAPH_EINVAL for invalid dimensions or a vertex count mismatch.
 *
 * Time complexity: O(|V|), where |V| is the number of vertices.
 */
igraph_error_t igraph_layout_triangular(const igraph_t *graph, igraph_matrix_t *res,
                                        const igraph_vector_int_t *dims) {
    return layout_lattice(graph, res, dims, false);
}
