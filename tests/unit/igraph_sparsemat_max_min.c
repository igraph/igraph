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

/* Builds a column-compressed 1x3 matrix with entries a, b, c stored in this order. */
static void make_row(igraph_sparsemat_t *res, igraph_real_t a, igraph_real_t b, igraph_real_t c) {
    igraph_sparsemat_t t;
    igraph_sparsemat_init(&t, 1, 3, 3);
    igraph_sparsemat_entry(&t, 0, 0, a);
    igraph_sparsemat_entry(&t, 0, 1, b);
    igraph_sparsemat_entry(&t, 0, 2, c);
    igraph_sparsemat_compress(&t, res);
    igraph_sparsemat_destroy(&t);
}

static void check(igraph_real_t a, igraph_real_t b, igraph_real_t c,
                  igraph_real_t expected_min, igraph_real_t expected_max) {
    igraph_sparsemat_t A;
    igraph_real_t min, max;

    make_row(&A, a, b, c);

    IGRAPH_ASSERT(igraph_sparsemat_min(&A) == expected_min);
    IGRAPH_ASSERT(igraph_sparsemat_max(&A) == expected_max);
    igraph_sparsemat_minmax(&A, &min, &max);
    IGRAPH_ASSERT(min == expected_min);
    IGRAPH_ASSERT(max == expected_max);

    igraph_sparsemat_destroy(&A);
}

int main(void) {
    /* Extremum stored first, in the middle, and last. */
    check(-7, 1, 2, -7, 2);
    check(1, -7, 2, -7, 2);
    check(1, 2, -7, -7, 2);
    check(7, 1, 2, 1, 7);
    check(1, 7, 2, 1, 7);
    check(1, 2, 7, 1, 7);

    /* Single stored entry. */
    {
        igraph_sparsemat_t t, A;
        igraph_real_t min, max;
        igraph_sparsemat_init(&t, 2, 2, 1);
        igraph_sparsemat_entry(&t, 1, 0, 3);
        igraph_sparsemat_compress(&t, &A);
        IGRAPH_ASSERT(igraph_sparsemat_min(&A) == 3);
        IGRAPH_ASSERT(igraph_sparsemat_max(&A) == 3);
        igraph_sparsemat_minmax(&A, &min, &max);
        IGRAPH_ASSERT(min == 3 && max == 3);
        igraph_sparsemat_destroy(&A);
        igraph_sparsemat_destroy(&t);
    }

    /* igraph_sparse_adjacency() relies on igraph_sparsemat_min() to reject
     * negative entries, including one that is stored last. */
    {
        igraph_sparsemat_t t, A;
        igraph_t g;
        igraph_sparsemat_init(&t, 2, 2, 2);
        igraph_sparsemat_entry(&t, 0, 0, 1);
        igraph_sparsemat_entry(&t, 0, 1, -1);
        igraph_sparsemat_compress(&t, &A);
        CHECK_ERROR(igraph_sparse_adjacency(&g, &A, IGRAPH_ADJ_DIRECTED, IGRAPH_LOOPS_ONCE), IGRAPH_EINVAL);
        igraph_sparsemat_destroy(&A);
        igraph_sparsemat_destroy(&t);
    }

    /* Both sparse adjacency constructors must reject triplet input with an
     * error, not reach the assertion in igraph_sparsemat_count_nonzero(). */
    {
        igraph_sparsemat_t t;
        igraph_t g;
        igraph_vector_t weights;
        igraph_vector_init(&weights, 0);
        igraph_sparsemat_init(&t, 2, 2, 1);
        igraph_sparsemat_entry(&t, 0, 1, 1);
        CHECK_ERROR(igraph_sparse_adjacency(&g, &t, IGRAPH_ADJ_DIRECTED, IGRAPH_LOOPS_ONCE), IGRAPH_EINVAL);
        CHECK_ERROR(igraph_sparse_weighted_adjacency(&g, &t, IGRAPH_ADJ_DIRECTED, &weights, IGRAPH_LOOPS_ONCE), IGRAPH_EINVAL);
        igraph_sparsemat_destroy(&t);
        igraph_vector_destroy(&weights);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
