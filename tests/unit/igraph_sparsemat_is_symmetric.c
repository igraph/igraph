/*
   igraph library.
   Copyright (C) 2011-2012  Gabor Csardi <csardi.gabor@gmail.com>
   334 Harvard st, Cambridge MA, 02139 USA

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

#include <igraph.h>

#include "test_utilities.h"

#define DIM 10

#define INT(a) (igraph_rng_get_integer(igraph_rng_default(), 0, (a)))

/* Checks igraph_sparsemat_is_symmetric() on a 2x2 matrix, both in triplet and
 * in column-compressed format. The off-diagonal entries are stored only if
 * the corresponding 'store' flag is set. */
void check_2x2(igraph_real_t a01, igraph_bool_t store01, igraph_real_t a10, igraph_bool_t store10,
               igraph_bool_t expected) {
    igraph_sparsemat_t A, cc;
    igraph_bool_t result;

    igraph_sparsemat_init(&A, 2, 2, 3);
    igraph_sparsemat_entry(&A, 0, 0, 1);
    if (store01) {
        igraph_sparsemat_entry(&A, 0, 1, a01);
    }
    if (store10) {
        igraph_sparsemat_entry(&A, 1, 0, a10);
    }
    igraph_sparsemat_compress(&A, &cc);

    igraph_sparsemat_is_symmetric(&A, &result);
    IGRAPH_ASSERT(result == expected);
    igraph_sparsemat_is_symmetric(&cc, &result);
    IGRAPH_ASSERT(result == expected);

    igraph_sparsemat_destroy(&A);
    igraph_sparsemat_destroy(&cc);
}

int main(void) {
    int runs = 100;
    const int noelements = 20;
    igraph_sparsemat_t A;
    igraph_bool_t result;
    int i;

    igraph_rng_seed(igraph_rng_default(), 42);

    for (; runs > 0; runs--) {

        igraph_sparsemat_init(&A, DIM, DIM, noelements * 2);
        for (i = 0; i < noelements; i++) {
            int row = INT(DIM - 1);
            int col = INT(DIM - 1);
            int val = INT(100);
            igraph_sparsemat_entry(&A, row, col, val);
            igraph_sparsemat_entry(&A, col, row, val);
        }
        igraph_sparsemat_is_symmetric(&A, &result);
        if (!result) {
            return 1;
        }
        igraph_sparsemat_destroy(&A);

        igraph_sparsemat_init(&A, DIM, DIM, noelements);
        for (i = 0; i < noelements; i++) {
            const igraph_int_t row = INT(DIM - 1);
            const igraph_int_t col = INT(DIM - 1);
            const igraph_real_t value = INT(100);
            igraph_sparsemat_entry(&A, row, col, value);
        }
        igraph_sparsemat_is_symmetric(&A, &result);
        if (result) {
            return 2;
        }
        igraph_sparsemat_destroy(&A);

    }

    /* Values are compared, not their representation. */
    check_2x2(2, true, 2, true, true);
    check_2x2(2, true, 3, true, false);
    check_2x2(0, true, 0, false, true);        /* explicit zero, transpose not stored */
    check_2x2(0, true, 0, true, true);
    check_2x2(0.0, true, -0.0, true, true);
    check_2x2(2, true, 0, false, false);
    check_2x2(IGRAPH_NAN, true, IGRAPH_NAN, true, true);
    check_2x2(IGRAPH_NAN, true, -IGRAPH_NAN, true, true);
    check_2x2(IGRAPH_NAN, true, 1, true, false);
    check_2x2(IGRAPH_NAN, true, 0, false, false);

    {
        /* Duplicate entries are summed up, and the input is not modified. */
        igraph_sparsemat_t B;
        igraph_bool_t result;

        igraph_sparsemat_init(&B, 2, 2, 3);
        igraph_sparsemat_entry(&B, 0, 1, 1);
        igraph_sparsemat_entry(&B, 0, 1, 1);
        igraph_sparsemat_entry(&B, 1, 0, 2);
        igraph_sparsemat_compress(&B, &A);
        igraph_sparsemat_is_symmetric(&A, &result);
        IGRAPH_ASSERT(result);
        IGRAPH_ASSERT(igraph_sparsemat_nonzero_storage(&A) == 3);
        igraph_sparsemat_destroy(&A);
        igraph_sparsemat_destroy(&B);
    }

    {
        /* A matrix of zeros only */
        igraph_sparsemat_t B;
        igraph_bool_t result;

        igraph_sparsemat_init(&B, 3, 3, 1);
        igraph_sparsemat_entry(&B, 0, 2, 0);
        igraph_sparsemat_compress(&B, &A);
        igraph_sparsemat_is_symmetric(&A, &result);
        IGRAPH_ASSERT(result);
        igraph_sparsemat_destroy(&A);
        igraph_sparsemat_destroy(&B);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
