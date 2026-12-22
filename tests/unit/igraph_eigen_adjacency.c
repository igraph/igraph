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
    igraph_vector_t values;
    igraph_eigen_which_t which;

    igraph_rng_seed(igraph_rng_default(), 42);
    igraph_vector_init(&values, 0);

    /* Star graph: the eigenvalues are 2, 0, 0, 0, -2. */
    igraph_star(&graph, 5, IGRAPH_STAR_UNDIRECTED, 0);

    which.pos = IGRAPH_EIGEN_LA;
    which.howmany = 1;
    igraph_eigen_adjacency(&graph, IGRAPH_EIGEN_ARPACK, &which, /*options=*/ NULL,
                           /*storage=*/ NULL, &values, /*vectors=*/ NULL,
                           /*cmplxvalues=*/ NULL, /*cmplxvectors=*/ NULL);
    IGRAPH_ASSERT(igraph_vector_size(&values) == 1);
    IGRAPH_ASSERT(fabs(VECTOR(values)[0] - 2) < 1e-8);

    which.pos = IGRAPH_EIGEN_SA;
    which.howmany = 1;
    igraph_eigen_adjacency(&graph, IGRAPH_EIGEN_ARPACK, &which, /*options=*/ NULL,
                           /*storage=*/ NULL, &values, /*vectors=*/ NULL,
                           /*cmplxvalues=*/ NULL, /*cmplxvectors=*/ NULL);
    IGRAPH_ASSERT(igraph_vector_size(&values) == 1);
    IGRAPH_ASSERT(fabs(VECTOR(values)[0] + 2) < 1e-8);

    igraph_destroy(&graph);

    /* Star with a self-loop on its centre. The self-loop counts twice on the
     * diagonal of the adjacency matrix: the eigenvalues are 3, 0, 0, -1. */
    igraph_small(&graph, 4, IGRAPH_UNDIRECTED,
                 0, 0, 0, 1, 0, 2, 0, 3,
                 -1);

    which.pos = IGRAPH_EIGEN_LM;
    which.howmany = 2;
    igraph_eigen_adjacency(&graph, IGRAPH_EIGEN_ARPACK, &which, /*options=*/ NULL,
                           /*storage=*/ NULL, &values, /*vectors=*/ NULL,
                           /*cmplxvalues=*/ NULL, /*cmplxvectors=*/ NULL);
    IGRAPH_ASSERT(igraph_vector_size(&values) == 2);
    IGRAPH_ASSERT(fabs(VECTOR(values)[0] - 3) < 1e-8);
    IGRAPH_ASSERT(fabs(VECTOR(values)[1] + 1) < 1e-8);

    igraph_destroy(&graph);

    igraph_vector_destroy(&values);
    VERIFY_FINALLY_STACK();

    return 0;
}
