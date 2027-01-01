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

#include "test_utilities.h"

int main(void) {
    igraph_t graph;
    igraph_bool_t has_mutual;

    /* undirected null graph */
    igraph_empty(&graph, 0, IGRAPH_UNDIRECTED);
    igraph_has_mutual(&graph, &has_mutual, IGRAPH_LOOPS);
    IGRAPH_ASSERT(! has_mutual);
    igraph_destroy(&graph);

    /* undirected edgeless graph */
    igraph_empty(&graph, 3, IGRAPH_UNDIRECTED);
    igraph_has_mutual(&graph, &has_mutual, IGRAPH_LOOPS);
    IGRAPH_ASSERT(! has_mutual);
    igraph_destroy(&graph);

    /* directed null graph */
    igraph_empty(&graph, 0, IGRAPH_DIRECTED);
    igraph_has_mutual(&graph, &has_mutual, IGRAPH_LOOPS);
    IGRAPH_ASSERT(! has_mutual);
    igraph_destroy(&graph);

    /* directed edgeless graph */
    igraph_empty(&graph, 3, IGRAPH_DIRECTED);
    igraph_has_mutual(&graph, &has_mutual, IGRAPH_LOOPS);
    IGRAPH_ASSERT(! has_mutual);
    igraph_destroy(&graph);

    /* undirected with edges */
    igraph_small(&graph, 1, IGRAPH_UNDIRECTED, 0,1, -1);
    igraph_has_mutual(&graph, &has_mutual, IGRAPH_LOOPS);
    IGRAPH_ASSERT(has_mutual);
    igraph_destroy(&graph);

    /* directed with no mutual */
    igraph_small(&graph, 0, IGRAPH_DIRECTED, 0,1, 1,2, -1);
    igraph_has_mutual(&graph, &has_mutual, IGRAPH_LOOPS);
    IGRAPH_ASSERT(! has_mutual);
    igraph_destroy(&graph);

    /* directed with mutual */
    igraph_small(&graph, 0, IGRAPH_DIRECTED, 0,1, 1,0, -1);
    igraph_has_mutual(&graph, &has_mutual, IGRAPH_LOOPS);
    IGRAPH_ASSERT(has_mutual);
    igraph_destroy(&graph);

    /* directed with loops, loops considered mutual */
    igraph_small(&graph, 0, IGRAPH_DIRECTED, 0,1, 0,1, 1,1, 1,2, -1);
    igraph_has_mutual(&graph, &has_mutual, IGRAPH_LOOPS);
    IGRAPH_ASSERT(has_mutual);
    igraph_destroy(&graph);

    /* directed with loops, loops not considered mutual */
    igraph_small(&graph, 0, IGRAPH_DIRECTED, 0,1, 0,1, 1,1, 1,2, -1);
    igraph_has_mutual(&graph, &has_mutual, IGRAPH_NO_LOOPS);
    IGRAPH_ASSERT(!has_mutual);
    igraph_destroy(&graph);

    /* Random multigraphs with self-loops, compared with igraph_is_mutual().
     * igraph_is_mutual() uses a different method when all edges are selected with
     * igraph_ess_all() than with other selectors. Both are tested here. */
    igraph_vector_bool_t mutual, mutual_all;
    igraph_vector_bool_init(&mutual, 0);
    igraph_vector_bool_init(&mutual_all, 0);
    igraph_rng_seed(igraph_rng_default(), 42);
    for (igraph_int_t i = 0; i < 200; i++) {
        const igraph_int_t vcount = RNG_INTEGER(1, 8);
        const igraph_int_t ecount = RNG_INTEGER(0, 8);
        igraph_erdos_renyi_game_gnm(&graph, vcount, ecount, IGRAPH_DIRECTED,
                                    IGRAPH_LOOPS_SW | IGRAPH_MULTI_SW, IGRAPH_EDGE_UNLABELED);
        for (igraph_int_t j = 0; j < 4; j++) {
            /* Try each value of 'loops' first, so that both cases are tested
             * with and without the result being cached for the other value. */
            const igraph_bool_t loops = (j == 1 || j == 2);
            if (j % 2 == 0) {
                igraph_invalidate_cache(&graph);
            }
            igraph_is_mutual(&graph, &mutual, igraph_ess_range(0, igraph_ecount(&graph)), loops);
            igraph_is_mutual(&graph, &mutual_all, igraph_ess_all(IGRAPH_EDGEORDER_ID), loops);
            IGRAPH_ASSERT(igraph_vector_bool_all_e(&mutual, &mutual_all));
            igraph_has_mutual(&graph, &has_mutual, loops);
            IGRAPH_ASSERT(has_mutual == igraph_vector_bool_contains(&mutual, true));
        }
        igraph_destroy(&graph);
    }
    igraph_vector_bool_destroy(&mutual_all);
    igraph_vector_bool_destroy(&mutual);

    VERIFY_FINALLY_STACK();

    return 0;
}
