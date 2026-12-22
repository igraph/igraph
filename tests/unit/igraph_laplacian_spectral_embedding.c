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

#include <math.h> /* fabs */

int main(void) {
    igraph_t graph;
    igraph_matrix_t X;

    /* Every vertex has positive in- and out-degree, as required by OAP. */
    igraph_small(&graph, 8, IGRAPH_DIRECTED,
                 0, 1, 1, 2, 2, 3, 3, 4,
                 4, 5, 5, 6, 6, 7, 7, 0,
                 0, 2, 1, 4, 3, 6, 5, 7, 7, 3,
                 -1);
    igraph_matrix_init(&X, 0, 0);
    igraph_rng_seed(igraph_rng_default(), 42);

    /* The second half of the directed embedding is optional. */
    igraph_laplacian_spectral_embedding(&graph, 2, NULL,
                                        IGRAPH_EIGEN_LA, IGRAPH_EMBEDDING_OAP,
                                        /*scaled=*/ false, &X, /*Y=*/ NULL,
                                        /*D=*/ NULL, /*options=*/ NULL);
    IGRAPH_ASSERT(igraph_matrix_nrow(&X) == 8);
    IGRAPH_ASSERT(igraph_matrix_ncol(&X) == 2);

    igraph_destroy(&graph);

    /* Undirected star with a self-loop on its centre. Self-loops count twice
     * both in the degrees and on the diagonal of the adjacency matrix. */
    {
        igraph_vector_t D, weights;

        igraph_small(&graph, 4, IGRAPH_UNDIRECTED,
                     0, 0, 0, 1, 0, 2, 0, 3,
                     -1);
        igraph_vector_init(&D, 0);
        igraph_vector_init_real(&weights, 4, 1.0, 4.0, 4.0, 4.0);

        /* D - A does not depend on self-loops: the eigenvalues are 4, 1, 1, 0. */
        igraph_laplacian_spectral_embedding(&graph, 2, NULL,
                                            IGRAPH_EIGEN_LA, IGRAPH_EMBEDDING_D_A,
                                            /*scaled=*/ false, &X, /*Y=*/ NULL,
                                            &D, /*options=*/ NULL);
        IGRAPH_ASSERT(igraph_vector_size(&D) == 2);
        IGRAPH_ASSERT(fabs(VECTOR(D)[0] - 4) < 1e-8);
        IGRAPH_ASSERT(fabs(VECTOR(D)[1] - 1) < 1e-8);

        igraph_laplacian_spectral_embedding(&graph, 2, &weights,
                                            IGRAPH_EIGEN_LA, IGRAPH_EMBEDDING_D_A,
                                            /*scaled=*/ false, &X, /*Y=*/ NULL,
                                            &D, /*options=*/ NULL);
        IGRAPH_ASSERT(fabs(VECTOR(D)[0] - 16) < 1e-8);
        IGRAPH_ASSERT(fabs(VECTOR(D)[1] - 4) < 1e-8);

        /* The eigenvalues of D^-1/2 A D^-1/2 are 1, 0, 0, -0.6. */
        igraph_laplacian_spectral_embedding(&graph, 2, NULL,
                                            IGRAPH_EIGEN_LM, IGRAPH_EMBEDDING_DAD,
                                            /*scaled=*/ false, &X, /*Y=*/ NULL,
                                            &D, /*options=*/ NULL);
        IGRAPH_ASSERT(fabs(VECTOR(D)[0] - 1) < 1e-8);
        IGRAPH_ASSERT(fabs(VECTOR(D)[1] + 0.6) < 1e-8);

        /* The eigenvalues of I - D^-1/2 A D^-1/2 are 1.6, 1, 1, 0. */
        igraph_laplacian_spectral_embedding(&graph, 2, NULL,
                                            IGRAPH_EIGEN_LA, IGRAPH_EMBEDDING_I_DAD,
                                            /*scaled=*/ false, &X, /*Y=*/ NULL,
                                            &D, /*options=*/ NULL);
        IGRAPH_ASSERT(fabs(VECTOR(D)[0] - 1.6) < 1e-8);
        IGRAPH_ASSERT(fabs(VECTOR(D)[1] - 1) < 1e-8);

        igraph_vector_destroy(&weights);
        igraph_vector_destroy(&D);
        igraph_destroy(&graph);
    }

    igraph_matrix_destroy(&X);
    VERIFY_FINALLY_STACK();

    return 0;
}
