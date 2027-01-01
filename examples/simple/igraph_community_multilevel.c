/*
   igraph library.
   Copyright (C) 2006-2027  The igraph development team <igraph@igraph.org>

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

int main(void) {
    igraph_t graph;
    igraph_vector_t group_fractions;
    igraph_matrix_t pref_matrix;
    igraph_vector_int_t membership;

    /* Initialize the library. */
    igraph_setup();

    /* Both the graph generator and the community detection algorithm are
     * randomized. Set a seed to get reproducible results. */
    igraph_rng_seed(igraph_rng_default(), 42);

    /* Generate a graph with a hierarchical community structure: there are
     * 4 blocks of 30 vertices, each consisting of 3 groups of 10 vertices.
     * Vertices are connected with probability 0.9 within the same group, 0.2
     * between groups of the same block, and 0.01 between different blocks. */
    igraph_vector_init(&group_fractions, 3);
    igraph_vector_fill(&group_fractions, 1.0 / 3);
    igraph_matrix_init(&pref_matrix, 3, 3);
    igraph_matrix_fill(&pref_matrix, 0.2);
    for (igraph_int_t i = 0; i < 3; i++) {
        MATRIX(pref_matrix, i, i) = 0.9;
    }
    igraph_hsbm_game(&graph, /* n= */ 120, /* m= */ 30, &group_fractions, &pref_matrix, /* p= */ 0.01);

    igraph_vector_int_init(&membership, 0);

    /* With a resolution of 1, which corresponds to the classical definition of
     * modularity, we find the blocks. */
    igraph_community_multilevel(&graph, /* weights= */ NULL, /* resolution= */ 1,
                                &membership, /* memberships= */ NULL, /* modularity= */ NULL);
    printf("Resolution 1, %" IGRAPH_PRId " communities:\n", igraph_vector_int_max(&membership) + 1);
    igraph_vector_int_print(&membership);

    /* Higher resolutions yield smaller communities. Here we find the groups
     * within the blocks. */
    igraph_community_multilevel(&graph, /* weights= */ NULL, /* resolution= */ 4,
                                &membership, /* memberships= */ NULL, /* modularity= */ NULL);
    printf("\nResolution 4, %" IGRAPH_PRId " communities:\n", igraph_vector_int_max(&membership) + 1);
    igraph_vector_int_print(&membership);

    igraph_vector_int_destroy(&membership);
    igraph_destroy(&graph);
    igraph_matrix_destroy(&pref_matrix);
    igraph_vector_destroy(&group_fractions);

    return 0;
}
