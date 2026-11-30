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

int main(void) {
    igraph_matrix_t m;

    /* Sizes up to 40 cover full and partial blocks (block size 16). */
    for (igraph_int_t n = 0; n <= 40; n++) {
        igraph_matrix_init(&m, n, n);
        for (igraph_int_t i = 0; i < n; i++) {
            for (igraph_int_t j = 0; j <= i; j++) {
                MATRIX(m, i, j) = MATRIX(m, j, i) = i * n + j;
            }
        }
        IGRAPH_ASSERT(igraph_matrix_is_symmetric(&m));

        /* Every single off-diagonal mismatch must be found. */
        for (igraph_int_t i = 0; i < n; i++) {
            for (igraph_int_t j = 0; j < n; j++) {
                const igraph_real_t saved = MATRIX(m, i, j);
                MATRIX(m, i, j) = -1;
                IGRAPH_ASSERT(igraph_matrix_is_symmetric(&m) == (i == j));
                MATRIX(m, i, j) = saved;
            }
        }
        igraph_matrix_destroy(&m);
    }

    /* Non-square matrices are not symmetric. */
    igraph_matrix_init(&m, 3, 4);
    IGRAPH_ASSERT(! igraph_matrix_is_symmetric(&m));
    igraph_matrix_resize(&m, 4, 3);
    IGRAPH_ASSERT(! igraph_matrix_is_symmetric(&m));
    igraph_matrix_resize(&m, 0, 3);
    IGRAPH_ASSERT(! igraph_matrix_is_symmetric(&m));

    /* NaN compares unequal to itself, so a matrix with an off-diagonal NaN
     * is not symmetric. */
    igraph_matrix_resize(&m, 20, 20);
    igraph_matrix_null(&m);
    MATRIX(m, 17, 2) = MATRIX(m, 2, 17) = IGRAPH_NAN;
    IGRAPH_ASSERT(! igraph_matrix_is_symmetric(&m));
    igraph_matrix_destroy(&m);

    /* Other element types, with a mismatch in an off-diagonal block. */
    {
        igraph_matrix_int_t mi;
        igraph_matrix_int_init(&mi, 20, 20);
        IGRAPH_ASSERT(igraph_matrix_int_is_symmetric(&mi));
        MATRIX(mi, 18, 3) = 1;
        IGRAPH_ASSERT(! igraph_matrix_int_is_symmetric(&mi));
        igraph_matrix_int_destroy(&mi);
    }
    {
        igraph_matrix_bool_t mb;
        igraph_matrix_bool_init(&mb, 20, 20);
        IGRAPH_ASSERT(igraph_matrix_bool_is_symmetric(&mb));
        MATRIX(mb, 3, 18) = true;
        IGRAPH_ASSERT(! igraph_matrix_bool_is_symmetric(&mb));
        igraph_matrix_bool_destroy(&mb);
    }
    {
        igraph_matrix_complex_t mc;
        igraph_matrix_complex_init(&mc, 20, 20);
        MATRIX(mc, 18, 3) = MATRIX(mc, 3, 18) = igraph_complex(1, 2);
        IGRAPH_ASSERT(igraph_matrix_complex_is_symmetric(&mc));
        /* Only the imaginary part differs. */
        MATRIX(mc, 18, 3) = igraph_complex(1, 3);
        IGRAPH_ASSERT(! igraph_matrix_complex_is_symmetric(&mc));
        igraph_matrix_complex_destroy(&mc);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
