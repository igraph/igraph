/*
   igraph library.
   Copyright (C) 2026  The igraph development team <igraph@igraph.org>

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

#include <igraph.h>
#include "test_utilities.h"

#include <math.h>

static void check_unit_edges(const igraph_t *graph, const igraph_matrix_t *coords) {
    const igraph_int_t edge_count = igraph_ecount(graph);

    for (igraph_int_t e = 0; e < edge_count; ++e) {
        igraph_int_t from, to;
        igraph_real_t dx, dy;

        igraph_edge(graph, e, &from, &to);
        dx = MATRIX(*coords, from, 0) - MATRIX(*coords, to, 0);
        dy = MATRIX(*coords, from, 1) - MATRIX(*coords, to, 1);
        IGRAPH_ASSERT(igraph_almost_equals(hypot(dx, dy), 1, 1e-10));
    }
}

static void check_layouts(const igraph_vector_int_t *dims) {
    igraph_t hex, tri;
    igraph_matrix_t hex_coords, tri_coords, without_graph;
    igraph_int_t hex_count, tri_count;

    igraph_hexagonal_lattice(&hex, dims, false, false);
    igraph_triangular_lattice(&tri, dims, false, false);
    igraph_matrix_init(&hex_coords, 0, 0);
    igraph_matrix_init(&tri_coords, 0, 0);
    igraph_matrix_init(&without_graph, 0, 0);
    hex_count = igraph_vcount(&hex);
    tri_count = igraph_vcount(&tri);

    igraph_layout_hexagonal(&hex, &hex_coords, dims);
    igraph_layout_hexagonal(NULL, &without_graph, dims);
    IGRAPH_ASSERT(igraph_matrix_nrow(&hex_coords) == hex_count);
    IGRAPH_ASSERT(igraph_matrix_ncol(&hex_coords) == 2);
    IGRAPH_ASSERT(igraph_matrix_all_e(&hex_coords, &without_graph));
    check_unit_edges(&hex, &hex_coords);

    igraph_layout_triangular(&tri, &tri_coords, dims);
    igraph_layout_triangular(NULL, &without_graph, dims);
    IGRAPH_ASSERT(igraph_matrix_nrow(&tri_coords) == tri_count);
    IGRAPH_ASSERT(igraph_matrix_ncol(&tri_coords) == 2);
    IGRAPH_ASSERT(igraph_matrix_all_e(&tri_coords, &without_graph));
    check_unit_edges(&tri, &tri_coords);

    /* The triangular vertices correspond to the bounded hexagonal faces. */
    if (hex_count > 0) {
        IGRAPH_ASSERT(tri_count == igraph_ecount(&hex) - hex_count + 1);
        IGRAPH_ASSERT(MATRIX(tri_coords, 0, 0) == 0 && MATRIX(tri_coords, 0, 1) == 0);
    }

    /* Check the first two dual vertices against the surrounding hexagon vertices. */
    for (igraph_int_t v = 0; v < tri_count && v < 2; ++v) {
        const igraph_real_t x = sqrt(3.0) * MATRIX(tri_coords, v, 0);
        const igraph_real_t y = sqrt(3.0) * MATRIX(tri_coords, v, 1);
        igraph_int_t neighbors = 0;

        for (igraph_int_t u = 0; u < hex_count; ++u) {
            const igraph_real_t dx = x - MATRIX(hex_coords, u, 0);
            const igraph_real_t dy = y - MATRIX(hex_coords, u, 1);

            neighbors += igraph_almost_equals(hypot(dx, dy), 1, 1e-10);
        }
        IGRAPH_ASSERT(neighbors == 6);
    }

    /* Check vertex order across the first row boundary of an asymmetric shape. */
    if (igraph_vector_int_size(dims) == 3 &&
        VECTOR(*dims)[0] == 2 && VECTOR(*dims)[1] == 3 && VECTOR(*dims)[2] == 4) {
        igraph_real_t dx, dy;

        IGRAPH_ASSERT(hex_count == 52);
        dx = MATRIX(hex_coords, 5, 0) - MATRIX(hex_coords, 4, 0);
        dy = MATRIX(hex_coords, 5, 1) - MATRIX(hex_coords, 4, 1);
        IGRAPH_ASSERT(igraph_almost_equals(dx, -5 * sqrt(3.0) / 2, 1e-10));
        IGRAPH_ASSERT(dy == 1.5);
    }

    igraph_matrix_destroy(&without_graph);
    igraph_matrix_destroy(&tri_coords);
    igraph_matrix_destroy(&hex_coords);
    igraph_destroy(&tri);
    igraph_destroy(&hex);
}

int main(void) {
    const struct {
        igraph_int_t size;
        igraph_int_t values[3];
    } shapes[] = {
        {1, {1}}, {1, {3}},
        {2, {2, 3}}, {2, {3, 2}},
        {3, {2, 3, 4}}, {3, {4, 3, 2}},
        {1, {0}}, {2, {0, 2}}, {2, {2, 0}},
        {3, {0, 2, 2}}, {3, {2, 0, 2}}, {3, {2, 2, 0}},
    };
    igraph_int_t values[4] = {0};
    igraph_vector_int_t dims;
    igraph_matrix_t coords;
    igraph_t graph;

    /* Check coordinates for each lattice shape, including empty lattices. */
    for (size_t i = 0; i < sizeof(shapes) / sizeof(shapes[0]); ++i) {
        dims = igraph_vector_int_view(shapes[i].values, shapes[i].size);
        check_layouts(&dims);
    }

    /* Only the vertex count matters when the caller supplies a graph. */
    igraph_matrix_init(&coords, 0, 0);
    igraph_empty(&graph, 6, true);
    values[0] = 1;
    dims = igraph_vector_int_view(values, 1);
    igraph_layout_hexagonal(&graph, &coords, &dims);
    values[0] = 0;
    CHECK_ERROR(igraph_layout_hexagonal(&graph, &coords, &dims), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_layout_triangular(&graph, &coords, &dims), IGRAPH_EINVAL);
    values[0] = 2;
    CHECK_ERROR(igraph_layout_hexagonal(&graph, &coords, &dims), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_layout_triangular(&graph, &coords, &dims), IGRAPH_EINVAL);
    igraph_destroy(&graph);

    /* Check invalid lengths, negative dimensions, and overflow. */
    dims = igraph_vector_int_view(values, 0);
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &coords, &dims), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_layout_triangular(NULL, &coords, &dims), IGRAPH_EINVAL);
    dims = igraph_vector_int_view(values, 4);
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &coords, &dims), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_layout_triangular(NULL, &coords, &dims), IGRAPH_EINVAL);
    values[0] = -1;
    dims = igraph_vector_int_view(values, 2);
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &coords, &dims), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_layout_triangular(NULL, &coords, &dims), IGRAPH_EINVAL);
    values[0] = IGRAPH_INTEGER_MAX / 2 + 1;
    dims = igraph_vector_int_view(values, 1);
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &coords, &dims), IGRAPH_EOVERFLOW);
    values[0] = IGRAPH_INTEGER_MAX / 2;
    values[1] = values[2] = 2;
    dims = igraph_vector_int_view(values, 3);
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &coords, &dims), IGRAPH_EOVERFLOW);

    igraph_matrix_destroy(&coords);
    VERIFY_FINALLY_STACK();

    return 0;
}
