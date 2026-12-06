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

/* In a honeycomb two distinct sites are neighbors exactly at unit distance. */
static igraph_bool_t matches_edges(const igraph_t *graph, const igraph_matrix_t *xy) {
    for (igraph_int_t v = 0; v < igraph_vcount(graph); ++v) {
        for (igraph_int_t u = 0; u < v; ++u) {
            igraph_real_t dx = MATRIX(*xy, v, 0) - MATRIX(*xy, u, 0);
            igraph_real_t dy = MATRIX(*xy, v, 1) - MATRIX(*xy, u, 1);
            igraph_real_t d2 = dx * dx + dy * dy;
            igraph_bool_t adjacent;
            IGRAPH_ASSERT(igraph_are_adjacent(graph, u, v, &adjacent) == IGRAPH_SUCCESS);
            if (!isfinite(d2) || d2 < 1e-10 || adjacent != (fabs(d2 - 1) < 1e-10)) {
                return false;
            }
        }
    }
    return true;
}

static igraph_error_t check_shape(const igraph_vector_int_t *dims) {
    igraph_t graph;
    igraph_matrix_t xy, without_graph;

    IGRAPH_CHECK(igraph_hexagonal_lattice(&graph, dims, false, false));
    IGRAPH_CHECK(igraph_matrix_init(&xy, 0, 0));
    IGRAPH_CHECK(igraph_matrix_init(&without_graph, 0, 0));
    IGRAPH_CHECK(igraph_layout_hexagonal(&graph, &xy, dims));
    IGRAPH_CHECK(igraph_layout_hexagonal(NULL, &without_graph, dims));

    IGRAPH_ASSERT(igraph_matrix_nrow(&xy) == igraph_vcount(&graph));
    IGRAPH_ASSERT(igraph_matrix_ncol(&xy) == 2);
    IGRAPH_ASSERT(igraph_matrix_all_e(&xy, &without_graph));
    IGRAPH_ASSERT(matches_edges(&graph, &xy));
    /* IDs advance from left to right in each row, then upwards to the next. */
    for (igraph_int_t v = 1; v < igraph_vcount(&graph); ++v) {
        igraph_real_t dx = MATRIX(xy, v, 0) - MATRIX(xy, v - 1, 0);
        igraph_real_t dy = MATRIX(xy, v, 1) - MATRIX(xy, v - 1, 1);
        if (fabs(dy) == 0.5) {
            IGRAPH_ASSERT(fabs(dx - sqrt(3.0) / 2) < 1e-10);
        } else {
            IGRAPH_ASSERT(dy >= 1 && dy <= 2);
        }
    }

    if (igraph_vector_int_size(dims) == 3 &&
        VECTOR(*dims)[0] == 2 && VECTOR(*dims)[1] == 3 && VECTOR(*dims)[2] == 4) {
        /* Vertices 4 and 5 straddle the first row boundary of this asymmetric patch. */
        IGRAPH_ASSERT(igraph_vcount(&graph) == 52);
        igraph_real_t dx = MATRIX(xy, 5, 0) - MATRIX(xy, 4, 0);
        IGRAPH_ASSERT(fabs(dx + 5 * sqrt(3.0) / 2) < 1e-10);
        IGRAPH_ASSERT(MATRIX(xy, 5, 1) - MATRIX(xy, 4, 1) == 1.5);
        IGRAPH_CHECK(igraph_matrix_swap_rows(&xy, 1, 2));
        IGRAPH_ASSERT(!matches_edges(&graph, &xy));
    }

    igraph_matrix_destroy(&without_graph);
    igraph_matrix_destroy(&xy);
    igraph_destroy(&graph);
    return IGRAPH_SUCCESS;
}

static igraph_bool_t interrupt_now(void) {
    return true;
}

int main(void) {
    igraph_vector_int_t dims;
    igraph_matrix_t xy;
    igraph_t graph;
    IGRAPH_CHECK(igraph_vector_int_init(&dims, 0));

    for (igraph_int_t x = 1; x <= 4; ++x) {
        IGRAPH_CHECK(igraph_vector_int_resize(&dims, 1));
        VECTOR(dims)[0] = x;
        IGRAPH_CHECK(check_shape(&dims));
        for (igraph_int_t y = 1; y <= 4; ++y) {
            IGRAPH_CHECK(igraph_vector_int_resize(&dims, 2));
            VECTOR(dims)[1] = y;
            IGRAPH_CHECK(check_shape(&dims));
            IGRAPH_CHECK(igraph_vector_int_resize(&dims, 3));
            for (igraph_int_t z = 1; z <= 4; ++z) {
                VECTOR(dims)[2] = z;
                IGRAPH_CHECK(check_shape(&dims));
            }
        }
    }

    for (igraph_int_t n = 1; n <= 3; ++n) {
        IGRAPH_CHECK(igraph_vector_int_resize(&dims, n));
        for (igraph_int_t i = 0; i < n; ++i) {
            igraph_vector_int_fill(&dims, 2);
            VECTOR(dims)[i] = 0;
            IGRAPH_CHECK(check_shape(&dims));
        }
    }
    IGRAPH_CHECK(igraph_matrix_init(&xy, 0, 0));
    IGRAPH_CHECK(igraph_empty(&graph, 6, true));
    CHECK_ERROR(igraph_layout_hexagonal(&graph, &xy, &dims), IGRAPH_EINVAL);
    VECTOR(dims)[0] = -1; /* Negative input takes precedence over a zero entry. */
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &xy, &dims), IGRAPH_EINVAL);
    igraph_vector_int_fill(&dims, 2);
    VECTOR(dims)[0] = IGRAPH_INTEGER_MAX / 2;
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &xy, &dims), IGRAPH_EOVERFLOW);
    IGRAPH_CHECK(igraph_vector_int_resize(&dims, 1));
    VECTOR(dims)[0] = 2;
    CHECK_ERROR(igraph_layout_hexagonal(&graph, &xy, &dims), IGRAPH_EINVAL);
    VECTOR(dims)[0] = 1;
    IGRAPH_CHECK(igraph_layout_hexagonal(&graph, &xy, &dims));
    VECTOR(dims)[0] = 40;
    igraph_interruption_handler_t *previous = igraph_set_interruption_handler(interrupt_now);
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &xy, &dims), IGRAPH_INTERRUPTED);
    igraph_set_interruption_handler(previous);
    VERIFY_FINALLY_STACK();
    VECTOR(dims)[0] = IGRAPH_INTEGER_MAX / 2 + 1;
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &xy, &dims), IGRAPH_EOVERFLOW);
    VECTOR(dims)[0] = -1;
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &xy, &dims), IGRAPH_EINVAL);
    igraph_vector_int_clear(&dims);
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &xy, &dims), IGRAPH_EINVAL);
    IGRAPH_CHECK(igraph_vector_int_resize(&dims, 4));
    igraph_vector_int_null(&dims);
    CHECK_ERROR(igraph_layout_hexagonal(NULL, &xy, &dims), IGRAPH_EINVAL);

    igraph_destroy(&graph);
    igraph_matrix_destroy(&xy);
    igraph_vector_int_destroy(&dims);
    VERIFY_FINALLY_STACK();
    return 0;
}
