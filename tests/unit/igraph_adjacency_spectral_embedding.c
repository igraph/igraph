/*
   igraph library.
   Copyright (C) 2013  Gabor Csardi <csardi.gabor@gmail.com>
   334 Harvard street, Cambridge, MA 02139 USA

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
   Foundation, Inc.,  51 Franklin Street, Fifth Floor, Boston, MA
   02110-1301 USA

*/

#include <igraph.h>

#include "test_utilities.h"

#include <math.h> /* fabs */

/*

    R
    library(igraph)
    g <- graph.tree(10, 3, mode="out")
    A <- get.adjacency(g)
    svd(A + .5 * degree(g) * diag(vcount(g)))

*/

int main(void) {

    igraph_t graph;
    igraph_matrix_t U, V;
    igraph_vector_t cvec;

    igraph_rng_seed(igraph_rng_default(), 42);

    igraph_kary_tree(&graph, /*n=*/ 14, /*children=*/ 4, IGRAPH_TREE_OUT);

    igraph_matrix_init(&U, 0, 0);
    igraph_matrix_init(&V, 0, 0);

    igraph_vector_init(&cvec, 0);
    igraph_strength(&graph, &cvec, igraph_vss_all(), IGRAPH_ALL, IGRAPH_LOOPS, 0);
    igraph_vector_scale(&cvec, .5);

    igraph_adjacency_spectral_embedding(&graph, 4, /*weights=*/ 0,
                                        IGRAPH_EIGEN_LA,
                                        /*scaled=*/ 0, &U, &V, /*D=*/ 0,
                                        &cvec, /*options=*/ 0);

    /* eigenvectors are in the columns of U and V; make sure that the
     * first row contains positive values */
    print_matrix_first_row_positive(&U, "%8.4f");
    printf("--\n");
    print_matrix_first_row_positive(&V, "%8.4f");

    /* The second half of the directed embedding is optional. */
    igraph_adjacency_spectral_embedding(&graph, 4, /*weights=*/ 0,
                                        IGRAPH_EIGEN_LA, /*scaled=*/ 0, &U, /*Y=*/ 0, /*D=*/ 0,
                                        &cvec, /*options=*/ 0);

    igraph_destroy(&graph);

    /* Undirected star with a self-loop on its centre. The self-loop counts
     * twice on the diagonal of the adjacency matrix. */
    {
        igraph_vector_t D, weights;

        igraph_small(&graph, 4, IGRAPH_UNDIRECTED,
                     0, 0, 0, 1, 0, 2, 0, 3,
                     -1);
        igraph_vector_init(&D, 0);
        igraph_vector_init_real(&weights, 4, 1.0, 4.0, 4.0, 4.0);
        igraph_vector_resize(&cvec, 4);
        igraph_vector_null(&cvec);

        /* The eigenvalues are 3, 0, 0, -1. */
        igraph_adjacency_spectral_embedding(&graph, 2, /*weights=*/ NULL,
                                            IGRAPH_EIGEN_LM, /*scaled=*/ false,
                                            &U, /*Y=*/ NULL, &D,
                                            &cvec, /*options=*/ NULL);
        IGRAPH_ASSERT(igraph_vector_size(&D) == 2);
        IGRAPH_ASSERT(fabs(VECTOR(D)[0] - 3) < 1e-8);
        IGRAPH_ASSERT(fabs(VECTOR(D)[1] + 1) < 1e-8);

        /* The eigenvalues are 8, 0, 0, -6. */
        igraph_adjacency_spectral_embedding(&graph, 2, &weights,
                                            IGRAPH_EIGEN_LM, /*scaled=*/ false,
                                            &U, /*Y=*/ NULL, &D,
                                            &cvec, /*options=*/ NULL);
        IGRAPH_ASSERT(fabs(VECTOR(D)[0] - 8) < 1e-8);
        IGRAPH_ASSERT(fabs(VECTOR(D)[1] + 6) < 1e-8);

        igraph_vector_destroy(&weights);
        igraph_vector_destroy(&D);
        igraph_destroy(&graph);
    }

    igraph_vector_destroy(&cvec);
    igraph_matrix_destroy(&V);
    igraph_matrix_destroy(&U);

    VERIFY_FINALLY_STACK();

    return 0;
}
