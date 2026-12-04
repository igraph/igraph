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

/* Brute-force reference: compares all pairs of edges. */
static igraph_bool_t has_multiple_ref(const igraph_t *graph) {
    const igraph_int_t ecount = igraph_ecount(graph);
    const igraph_bool_t directed = igraph_is_directed(graph);

    for (igraph_int_t i = 0; i < ecount; i++) {
        const igraph_int_t from1 = IGRAPH_FROM(graph, i), to1 = IGRAPH_TO(graph, i);
        for (igraph_int_t j = i + 1; j < ecount; j++) {
            const igraph_int_t from2 = IGRAPH_FROM(graph, j), to2 = IGRAPH_TO(graph, j);
            if ((from1 == from2 && to1 == to2) ||
                (!directed && from1 == to2 && to1 == from2)) {
                return true;
            }
        }
    }
    return false;
}

static void check(const igraph_t *graph) {
    igraph_bool_t res;

    igraph_invalidate_cache(graph);
    igraph_has_multiple(graph, &res);
    IGRAPH_ASSERT(res == has_multiple_ref(graph));
}

int main(void) {
    igraph_t graph;
    igraph_vector_int_t edges;

    igraph_rng_seed(igraph_rng_default(), 42);

    /* Random multigraphs with self-loops. The graphs are small and dense
     * enough that both outcomes occur often. Edges are added one by one and
     * deleted afterwards, as both update the edge index. */
    igraph_vector_int_init(&edges, 2);
    for (igraph_int_t directed = 0; directed <= 1; directed++) {
        for (igraph_int_t rep = 0; rep < 100; rep++) {
            const igraph_int_t vcount = RNG_INTEGER(1, 8);
            const igraph_int_t ecount = RNG_INTEGER(0, 6);

            igraph_empty(&graph, vcount, directed);
            check(&graph);
            for (igraph_int_t i = 0; i < ecount; i++) {
                VECTOR(edges)[0] = RNG_INTEGER(0, vcount - 1);
                VECTOR(edges)[1] = RNG_INTEGER(0, vcount - 1);
                igraph_add_edges(&graph, &edges, NULL);
                check(&graph);
            }
            while (igraph_ecount(&graph) > 0) {
                igraph_delete_edges(&graph, igraph_ess_1(RNG_INTEGER(0, igraph_ecount(&graph) - 1)));
                check(&graph);
            }
            igraph_destroy(&graph);
        }
    }
    igraph_vector_int_destroy(&edges);

    /* Mutual directed edges are not multi-edges, but become multi-edges
     * when converting to undirected. */
    {
        igraph_bool_t res;

        igraph_small(&graph, 3, IGRAPH_DIRECTED, 0, 1, 1, 0, 1, 2, -1);
        igraph_has_multiple(&graph, &res);
        IGRAPH_ASSERT(!res);
        igraph_to_undirected(&graph, IGRAPH_TO_UNDIRECTED_EACH, NULL);
        igraph_has_multiple(&graph, &res);
        IGRAPH_ASSERT(res);
        igraph_destroy(&graph);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
