/*
   igraph library.
   Copyright (C) 2022  The igraph development team <igraph@igraph.org>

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
    igraph_t g;
    igraph_real_t cent;
    igraph_arpack_options_t arpack_options;

    igraph_rng_seed(igraph_rng_default(), 42);

    igraph_star(&g, 10, IGRAPH_STAR_IN, /*center=*/ 0);
    igraph_centralization_degree(&g,
                                 /*res=*/ NULL,
                                 /*mode=*/ IGRAPH_IN, IGRAPH_NO_LOOPS,
                                 &cent, /*theoretical_max=*/ NULL,
                                 /*normalized=*/ true);
    printf("in-star, degree: %g\n", cent);

    igraph_centralization_betweenness(&g, /*res=*/ NULL,
                                      IGRAPH_UNDIRECTED, &cent,
                                      /*theoretical_max=*/ NULL,
                                      /*normalized=*/ true);
    printf("in-star, betweenness: %g\n", cent);
    igraph_destroy(&g);


    igraph_star(&g, 10, IGRAPH_STAR_OUT, /*center=*/ 0);
    igraph_centralization_degree(&g, /*res=*/ NULL,
                                 /*mode=*/ IGRAPH_OUT, IGRAPH_NO_LOOPS,
                                 &cent, /*theoretical_max=*/ NULL,
                                 /*normalized=*/ true);
    printf("out-star, degree: %g\n", cent);

    igraph_centralization_betweenness(&g, /*res=*/ NULL,
                                      IGRAPH_UNDIRECTED, &cent,
                                      /*theoretical_max=*/ NULL,
                                      /*normalized=*/ true);
    printf("out-star, betweenness: %g\n", cent);
    igraph_destroy(&g);

    /* The most centralized directed graph for total degree with self-loops:
     * mutual edges between the centre and all other vertices, and a
     * self-loop on the centre. */
    igraph_small(&g, 4, IGRAPH_DIRECTED,
                 0,1, 1,0, 0,2, 2,0, 0,3, 3,0, 0,0,
                 -1);
    igraph_centralization_degree(&g, /*res=*/ NULL,
                                 /*mode=*/ IGRAPH_ALL, IGRAPH_LOOPS_ONCE,
                                 &cent, /*theoretical_max=*/ NULL,
                                 /*normalized=*/ true);
    IGRAPH_ASSERT(cent == 1);
    igraph_centralization_degree(&g, /*res=*/ NULL,
                                 /*mode=*/ IGRAPH_ALL, IGRAPH_LOOPS_TWICE,
                                 &cent, /*theoretical_max=*/ NULL,
                                 /*normalized=*/ true);
    IGRAPH_ASSERT(cent == 1);
    igraph_destroy(&g);

    igraph_small(&g, /*n=*/ 10, /*directed=*/ 0, 0, 1, -1);
    igraph_arpack_options_init(&arpack_options);
    igraph_centralization_eigenvector_centrality(
                &g,
                /*vector=*/ NULL,
                /*value=*/ NULL,
                /*mode=*/ IGRAPH_OUT,
                &arpack_options, &cent,
                /*theoretical_max=*/ NULL,
                /*normalized=*/ true);

    printf("dyad, eigenvector centrality, not scaled: %g\n", cent);

    igraph_destroy(&g);
    VERIFY_FINALLY_STACK();
    return 0;
}
