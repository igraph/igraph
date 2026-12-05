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

static igraph_real_t distance(const igraph_matrix_t *a, igraph_int_t i,
                              const igraph_matrix_t *b, igraph_int_t j) {
    return hypot(MATRIX(*a, i, 0) - MATRIX(*b, j, 0),
                 MATRIX(*a, i, 1) - MATRIX(*b, j, 1));
}

/* The six boundary vertices of each internal hexagon surround its dual vertex. */
static igraph_error_t check_dual(const igraph_vector_int_t *dims) {
    igraph_t tri, hex;
    igraph_matrix_t t, h, centers, no_graph;
    IGRAPH_CHECK(igraph_triangular_lattice(&tri, dims, false, false));
    IGRAPH_CHECK(igraph_hexagonal_lattice(&hex, dims, false, false));
    IGRAPH_CHECK(igraph_matrix_init(&t, 0, 0));
    IGRAPH_CHECK(igraph_matrix_init(&h, 0, 0));
    IGRAPH_CHECK(igraph_matrix_init(&no_graph, 0, 0));
    IGRAPH_CHECK(igraph_layout_triangular(&tri, &t, dims));
    IGRAPH_CHECK(igraph_layout_hexagonal(&hex, &h, dims));
    IGRAPH_CHECK(igraph_layout_triangular(NULL, &no_graph, dims));
    IGRAPH_ASSERT(igraph_matrix_all_e(&t, &no_graph));
    IGRAPH_ASSERT(igraph_matrix_nrow(&t) == igraph_vcount(&tri));
    IGRAPH_ASSERT(igraph_matrix_ncol(&t) == 2);
    IGRAPH_CHECK(igraph_matrix_init_copy(&centers, &t));
    igraph_matrix_scale(&centers, sqrt(3.0));
    if (igraph_vcount(&tri) > 0) {
        IGRAPH_ASSERT(MATRIX(t, 0, 0) == 0 && MATRIX(t, 0, 1) == 0);
    }

    for (igraph_int_t i = 0; i < igraph_vcount(&tri); ++i) {
        igraph_int_t vertices[6], n = 0, boundary_edges = 0;
        for (igraph_int_t j = 0; j < igraph_vcount(&hex); ++j) {
            if (fabs(distance(&centers, i, &h, j) - 1) < 1e-10) {
                IGRAPH_ASSERT(n < 6);
                vertices[n++] = j;
            }
        }
        IGRAPH_ASSERT(n == 6);
        for (igraph_int_t j = 0; j < n; ++j) {
            igraph_int_t degree = 0;
            for (igraph_int_t k = 0; k < n; ++k) {
                igraph_bool_t adjacent;
                IGRAPH_CHECK(igraph_are_adjacent(&hex, vertices[j], vertices[k], &adjacent));
                degree += adjacent;
            }
            IGRAPH_ASSERT(degree == 2);
            boundary_edges += degree;
        }
        IGRAPH_ASSERT(boundary_edges == 12);
        for (igraph_int_t j = 0; j < i; ++j) {
            igraph_bool_t adjacent;
            IGRAPH_CHECK(igraph_are_adjacent(&tri, i, j, &adjacent));
            igraph_real_t d = distance(&t, i, &t, j);
            IGRAPH_ASSERT(isfinite(d) && d > 1e-10);
            IGRAPH_ASSERT(adjacent == (fabs(d - 1) < 1e-10));
            igraph_int_t shared = 0;
            for (igraph_int_t k = 0; k < n; ++k) {
                shared += fabs(distance(&centers, j, &h, vertices[k]) - 1) < 1e-10;
            }
            IGRAPH_ASSERT(shared == (adjacent ? 2 : 0));
        }
    }
    if (igraph_vcount(&hex) > 0) {
        IGRAPH_ASSERT(igraph_vcount(&tri) == igraph_ecount(&hex) - igraph_vcount(&hex) + 1);
    }
    igraph_matrix_destroy(&centers);
    igraph_matrix_destroy(&no_graph);
    igraph_matrix_destroy(&h);
    igraph_matrix_destroy(&t);
    igraph_destroy(&hex);
    igraph_destroy(&tri);
    return IGRAPH_SUCCESS;
}

int main(void) {
    igraph_vector_int_t dims;
    igraph_matrix_t res;
    igraph_t graph;
    IGRAPH_CHECK(igraph_vector_int_init(&dims, 0));
    IGRAPH_CHECK(igraph_matrix_init(&res, 0, 0));
    for (igraph_int_t x = 1; x <= 4; ++x) {
        IGRAPH_CHECK(igraph_vector_int_resize(&dims, 1));
        VECTOR(dims)[0] = x;
        IGRAPH_CHECK(check_dual(&dims));
        for (igraph_int_t y = 1; y <= 4; ++y) {
            IGRAPH_CHECK(igraph_vector_int_resize(&dims, 2));
            VECTOR(dims)[1] = y;
            IGRAPH_CHECK(check_dual(&dims));
            IGRAPH_CHECK(igraph_vector_int_resize(&dims, 3));
            for (igraph_int_t z = 1; z <= 4; ++z) {
                VECTOR(dims)[2] = z;
                IGRAPH_CHECK(check_dual(&dims));
            }
        }
    }
    for (igraph_int_t n = 1; n <= 3; ++n) {
        IGRAPH_CHECK(igraph_vector_int_resize(&dims, n));
        for (igraph_int_t i = 0; i < n; ++i) {
            igraph_vector_int_fill(&dims, 2);
            VECTOR(dims)[i] = 0;
            IGRAPH_CHECK(check_dual(&dims));
        }
    }
    IGRAPH_CHECK(igraph_empty(&graph, 1, false));
    IGRAPH_CHECK(igraph_vector_int_resize(&dims, 1));
    VECTOR(dims)[0] = 1;
    IGRAPH_CHECK(igraph_layout_triangular(&graph, &res, &dims));
    IGRAPH_ASSERT(MATRIX(res, 0, 0) == 0 && MATRIX(res, 0, 1) == 0);
    VECTOR(dims)[0] = 2;
    CHECK_ERROR(igraph_layout_triangular(&graph, &res, &dims), IGRAPH_EINVAL);
    VECTOR(dims)[0] = -1;
    CHECK_ERROR(igraph_layout_triangular(NULL, &res, &dims), IGRAPH_EINVAL);
    igraph_vector_int_clear(&dims);
    CHECK_ERROR(igraph_layout_triangular(NULL, &res, &dims), IGRAPH_EINVAL);
    IGRAPH_CHECK(igraph_vector_int_resize(&dims, 4));
    igraph_vector_int_null(&dims);
    CHECK_ERROR(igraph_layout_triangular(NULL, &res, &dims), IGRAPH_EINVAL);
    igraph_destroy(&graph);
    igraph_matrix_destroy(&res);
    igraph_vector_int_destroy(&dims);
    VERIFY_FINALLY_STACK();
    return 0;
}
