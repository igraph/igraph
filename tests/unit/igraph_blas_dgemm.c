/*
   igraph library.
   Copyright (C) 2021  The igraph development team <igraph@igraph.org>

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
    igraph_matrix_t a, b, c, d, e;

    igraph_matrix_init(&c, 0, 0);

    igraph_real_t elemA[] = {1, 2, 3, 4};
    igraph_real_t elemB[] = {5, 6, 7, 8};
    igraph_real_t elemD[] = {5, 6, 7, 8, 9, 10};
    matrix_init_real_row_major(&a, 2, 2, elemA);
    matrix_init_real_row_major(&b, 2, 2, elemB);
    matrix_init_real_row_major(&d, 2, 3, elemD);
    matrix_init_real_row_major(&e, 3, 2, elemD);

    printf("matrix multiplication, A={{1,2},{3,4}} B ={{5,6},{7,8}}\n");
    igraph_blas_dgemm(0, 0, 1, &a, &b, 0, &c);
    igraph_matrix_print(&c);

    printf("transpose a first\n");
    igraph_blas_dgemm(1, 0, 1, &a, &b, 0, &c);
    igraph_matrix_print(&c);

    printf("transpose b first\n");
    igraph_blas_dgemm(0, 1, 1, &a, &b, 0, &c);
    igraph_matrix_print(&c);

    printf("transpose both matrices first\n");
    igraph_blas_dgemm(1, 1, 1, &a, &b, 0, &c);
    igraph_matrix_print(&c);

    printf("multiply by 0.5\n");
    igraph_blas_dgemm(0, 0, 0.5, &a, &b, 0, &c);
    igraph_matrix_print(&c);

    printf("multiply by 1.5 by using previous result\n");
    igraph_blas_dgemm(0, 0, 1, &a, &b, 1, &c);
    igraph_matrix_print(&c);

    printf("matrix multiplication, A={{1,2},{3,4}} B={{5,6,7},{8,9,10}}\n");
    igraph_blas_dgemm(0, 0, 1, &a, &d, 0, &c);
    igraph_matrix_print(&c);

    printf("matrix multiplication, A={{5,8},{6,9},{7,10}} B={{1,2},{3,4}}\n");
    igraph_blas_dgemm(1, 0, 1, &d, &a, 0, &c);
    igraph_matrix_print(&c);

    printf("check error when matrix sizes don't match\n");
    CHECK_ERROR(igraph_blas_dgemm(0, 0, 1, &d, &a, 0, &c), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_blas_dgemm(0, 1, 1, &a, &d, 0, &c), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_blas_dgemm(0, 0, 1, &a, &b, 1, &d), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_blas_dgemm(0, 0, 1, &a, &b, 1, &e), IGRAPH_EINVAL);

    /* With nonzero beta, C must be nrow(op(A)) x ncol(op(B)). The column
     * count used to be compared against ncol(op(A)) instead. */
    {
        igraph_matrix_t f, g, h;

        /* Valid: 2x2 times 2x3, added to a 2x3 matrix. Used to be rejected. */
        igraph_matrix_init(&f, 0, 0);
        igraph_matrix_init(&g, 0, 0);
        igraph_blas_dgemm(0, 0, 1, &a, &d, 0, &f);
        igraph_blas_dgemm(0, 0, 2, &a, &d, 0, &g);
        igraph_blas_dgemm(0, 0, 1, &a, &d, 1, &f);
        IGRAPH_ASSERT(igraph_matrix_all_e(&f, &g));

        /* Invalid: the 2x3 result cannot be added to a 2x2 matrix. Used to
         * be accepted, and BLAS wrote past the end of the matrix. */
        igraph_matrix_init(&h, 2, 2);
        CHECK_ERROR(igraph_blas_dgemm(0, 0, 1, &a, &d, 1, &h), IGRAPH_EINVAL);

        igraph_matrix_destroy(&h);
        igraph_matrix_destroy(&g);
        igraph_matrix_destroy(&f);
    }

    /* Products with an empty dimension. BLAS requires leading dimensions of
     * at least 1, which used to be violated for matrices with no rows. */
    {
        igraph_matrix_t p, q, r, s;

        /* 2x0 times 0x3: the product is zero, so C = beta * C. */
        igraph_matrix_init(&p, 2, 0);
        igraph_matrix_init(&q, 0, 3);
        igraph_matrix_init(&r, 2, 3);
        igraph_matrix_fill(&r, 3);
        igraph_blas_dgemm(0, 0, 1, &p, &q, 2, &r);
        igraph_matrix_init(&s, 2, 3);
        igraph_matrix_fill(&s, 6);
        IGRAPH_ASSERT(igraph_matrix_all_e(&r, &s));

        igraph_blas_dgemm(0, 0, 1, &p, &q, 0, &r);
        igraph_matrix_null(&s);
        IGRAPH_ASSERT(igraph_matrix_all_e(&r, &s));

        /* Same with transposed factors: (0x2)^T times (3x0)^T. */
        igraph_matrix_resize(&p, 0, 2);
        igraph_matrix_resize(&q, 3, 0);
        igraph_matrix_fill(&r, 3);
        igraph_blas_dgemm(1, 1, 1, &p, &q, 2, &r);
        igraph_matrix_fill(&s, 6);
        IGRAPH_ASSERT(igraph_matrix_all_e(&r, &s));

        /* 0x2 times 2x0 gives a 0x0 result. */
        igraph_matrix_resize(&q, 2, 0);
        igraph_blas_dgemm(0, 0, 1, &p, &q, 0, &r);
        IGRAPH_ASSERT(igraph_matrix_nrow(&r) == 0 && igraph_matrix_ncol(&r) == 0);

        igraph_matrix_destroy(&s);
        igraph_matrix_destroy(&r);
        igraph_matrix_destroy(&q);
        igraph_matrix_destroy(&p);
    }

    igraph_matrix_destroy(&a);
    igraph_matrix_destroy(&b);
    igraph_matrix_destroy(&c);
    igraph_matrix_destroy(&d);
    igraph_matrix_destroy(&e);

    VERIFY_FINALLY_STACK();
    return 0;
}
