/*
   igraph library.
   Copyright (C) 2003-2020  The igraph development team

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

/**
 * \ingroup layout
 * \function igraph_layout_grid
 * \brief Places the vertices on a regular grid on the plane.
 *
 * \param graph Pointer to an initialized graph object.
 * \param res Pointer to an initialized matrix object. This will
 *        contain the result and will be resized as needed.
 * \param width The number of vertices in a single row of the grid.
 *        When zero or negative, the width of the grid will be the
 *        square root of the number of vertices, rounded up if needed.
 * \return Error code. The current implementation always returns with
 *         success.
 *
 * Time complexity: O(|V|), the number of vertices.
 */
igraph_error_t igraph_layout_grid(const igraph_t *graph, igraph_matrix_t *res, igraph_int_t width) {
    igraph_int_t i, no_of_nodes = igraph_vcount(graph);
    igraph_real_t x, y;

    IGRAPH_CHECK(igraph_matrix_resize(res, no_of_nodes, 2));

    if (width <= 0) {
        width = ceil(sqrt(no_of_nodes));
    }

    x = y = 0;
    for (i = 0; i < no_of_nodes; i++) {
        MATRIX(*res, i, 0) = x++;
        MATRIX(*res, i, 1) = y;
        if (x == width) {
            x = 0; y++;
        }
    }

    return IGRAPH_SUCCESS;
}

/**
 * \ingroup layout
 * \function igraph_layout_grid_3d
 * \brief Places the vertices on a regular grid in the 3D space.
 *
 * \param graph Pointer to an initialized graph object.
 * \param res Pointer to an initialized matrix object. This will
 *        contain the result and will be resized as needed.
 * \param width  The number of vertices in a single row of the grid. When
 *               zero or negative, the width is determined automatically.
 * \param height The number of vertices in a single column of the grid. When
 *               zero or negative, the height is determined automatically.
 *
 * \return Error code. The current implementation always returns with
 *         success.
 *
 * Time complexity: O(|V|), the number of vertices.
 */
igraph_error_t igraph_layout_grid_3d(const igraph_t *graph, igraph_matrix_t *res,
                          igraph_int_t width, igraph_int_t height) {
    igraph_int_t i, no_of_nodes = igraph_vcount(graph);
    igraph_real_t x, y, z;

    IGRAPH_CHECK(igraph_matrix_resize(res, no_of_nodes, 3));

    if (width <= 0 && height <= 0) {
        width = height = ceil(pow(no_of_nodes, 1.0 / 3));
    } else if (width <= 0) {
        width = ceil(sqrt(no_of_nodes / (double)height));
    } else if (height <= 0) {
        height = ceil(sqrt(no_of_nodes / (double)width));
    }

    x = y = z = 0;
    for (i = 0; i < no_of_nodes; i++) {
        MATRIX(*res, i, 0) = x++;
        MATRIX(*res, i, 1) = y;
        MATRIX(*res, i, 2) = z;
        if (x == width) {
            x = 0; y++;
            if (y == height) {
                y = 0; z++;
            }
        }
    }

    return IGRAPH_SUCCESS;
}

static igraph_error_t hexagonal_layout_coordinates(igraph_matrix_t *res,
                                                  const igraph_vector_int_t *lengths,
                                                  const igraph_vector_int_t *starts) {
    const igraph_real_t dx = sqrt(3.0) / 2;
    igraph_int_t id = 0;
    int iter = 0;
    const igraph_int_t row_count = igraph_vector_int_size(lengths);
    for (igraph_int_t j = 0; j < row_count; ++j) {
        for (igraph_int_t i = 0; i < VECTOR(*lengths)[j]; ++i, ++id) {
            IGRAPH_ALLOW_INTERRUPTION_LIMITED(iter, 1024);
            igraph_int_t k = VECTOR(*starts)[j] + i;
            /* Odd columns sit half a unit above even ones. The translation
             * places the centre of a single hexagon at the origin. */
            MATRIX(*res, id, 0) = dx * ((igraph_real_t) k + j - 2);
            MATRIX(*res, id, 1) = 1.5 * j + 0.5 * (k % 2) - 1;
        }
    }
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
 * \param graph A graph with the vertex count implied by \p dims, or \c NULL.
 *        Only the vertex count is used.
 * \param res An initialized matrix, resized to one row per vertex and two columns.
 * \param dims The one, two or three non-negative dimensions passed to
 *        \ref igraph_hexagonal_lattice(). A zero dimension gives an empty layout.
 * \return Error code. \c IGRAPH_EINVAL for invalid dimensions or a vertex count mismatch.
 *
 * Time complexity: O(|V|+1), where |V| is the number of vertices.
 */
igraph_error_t igraph_layout_hexagonal(const igraph_t *graph, igraph_matrix_t *res,
                                       const igraph_vector_int_t *dims) {
    igraph_vector_int_t lengths, starts;
    igraph_int_t n;

    if (igraph_vector_int_size(dims) < 1 || igraph_vector_int_size(dims) > 3) {
        IGRAPH_ERROR("Expected one, two or three lattice dimensions.", IGRAPH_EINVAL);
    }
    IGRAPH_VECTOR_INT_INIT_FINALLY(&lengths, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&starts, 0);
    IGRAPH_CHECK(igraph_i_hexagonal_lattice_rows(dims, &lengths, &starts));
    IGRAPH_CHECK(igraph_i_safe_vector_int_sum(&lengths, &n));
    if (graph && igraph_vcount(graph) != n) {
        IGRAPH_ERROR("Vertex count does not match the lattice dimensions.", IGRAPH_EINVAL);
    }
    IGRAPH_CHECK(igraph_matrix_resize(res, n, 2));

    IGRAPH_CHECK(hexagonal_layout_coordinates(res, &lengths, &starts));

    igraph_vector_int_destroy(&starts);
    igraph_vector_int_destroy(&lengths);
    IGRAPH_FINALLY_CLEAN(2);
    return IGRAPH_SUCCESS;
}
