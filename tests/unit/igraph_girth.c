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

#include "test_utilities.h"

static void check_girth(const igraph_t *graph, igraph_real_t expected) {
    igraph_real_t girth;
    igraph_vector_int_t cycle;

    igraph_vector_int_init(&cycle, 0);
    igraph_girth(graph, &girth, &cycle);
    IGRAPH_ASSERT(girth == expected);

    const igraph_int_t n = igraph_vector_int_size(&cycle);
    IGRAPH_ASSERT(n == (expected == IGRAPH_INFINITY ? 0 : expected));
    for (igraph_int_t i = 0; i < n; i++) {
        igraph_bool_t adjacent;
        igraph_are_adjacent(graph, VECTOR(cycle)[i], VECTOR(cycle)[(i + 1) % n], &adjacent);
        IGRAPH_ASSERT(adjacent);
    }

    igraph_vector_int_destroy(&cycle);
}

int main(void) {
    igraph_t graph;

    /* Disconnected forest */
    igraph_small(&graph, 7, IGRAPH_UNDIRECTED,
                 1,2, 2,3, 4,5, 4,6, -1);
    check_girth(&graph, IGRAPH_INFINITY);
    igraph_destroy(&graph);

    /* Components without cycles, a 5-cycle and a 4-cycle, with interleaved vertex IDs */
    igraph_small(&graph, 15, IGRAPH_UNDIRECTED,
                 1,4, 4,7, 7,10,
                 2,5, 5,8, 8,11, 11,13, 13,2,
                 3,6, 6,9, 9,12, 12,3, 12,14, -1);
    check_girth(&graph, 4);
    igraph_destroy(&graph);

    /* The Petersen graph has girth 5 */
    igraph_famous(&graph, "Petersen");
    check_girth(&graph, 5);
    igraph_destroy(&graph);

    VERIFY_FINALLY_STACK();

    return 0;
}
