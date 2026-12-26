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

igraph_bool_t is_reciprocal(const igraph_t *graph) {
    igraph_bool_t res;
    igraph_is_reciprocal(graph, &res);
    return res;
}

/* Reference result based on igraph_reciprocity(). */
igraph_bool_t is_reciprocal_ref(const igraph_t *graph) {
    igraph_real_t rec;
    if (igraph_ecount(graph) == 0) {
        return true;
    }
    igraph_reciprocity(graph, &rec, /* ignore_loops */ false, IGRAPH_RECIPROCITY_DEFAULT);
    return rec == 1.0;
}

/* Checks that no incorrect values were written to the property cache,
 * by comparing with values computed for a copy that has an empty cache. */
void check_cached_properties(const igraph_t *graph) {
    igraph_t copy;
    igraph_bool_t res, expected;

    igraph_copy(&copy, graph);

#define CHECK_PROPERTY(call_graph, call_copy) \
    igraph_invalidate_cache(&copy); \
    call_graph; \
    call_copy; \
    IGRAPH_ASSERT(res == expected)

    CHECK_PROPERTY(igraph_has_loop(graph, &res),
                   igraph_has_loop(&copy, &expected));
    CHECK_PROPERTY(igraph_has_mutual(graph, &res, IGRAPH_NO_LOOPS),
                   igraph_has_mutual(&copy, &expected, IGRAPH_NO_LOOPS));
    CHECK_PROPERTY(igraph_is_dag(graph, &res),
                   igraph_is_dag(&copy, &expected));
    CHECK_PROPERTY(igraph_is_forest(graph, &res, NULL, IGRAPH_ALL),
                   igraph_is_forest(&copy, &expected, NULL, IGRAPH_ALL));
    CHECK_PROPERTY(igraph_is_connected(graph, &res, IGRAPH_WEAK),
                   igraph_is_connected(&copy, &expected, IGRAPH_WEAK));
    CHECK_PROPERTY(igraph_is_connected(graph, &res, IGRAPH_STRONG),
                   igraph_is_connected(&copy, &expected, IGRAPH_STRONG));

#undef CHECK_PROPERTY

    igraph_destroy(&copy);
}

int main(void) {
    igraph_t g;
    igraph_bool_t res;

    igraph_rng_seed(igraph_rng_default(), 42);

    /* Null graph, singleton and edgeless graphs */
    igraph_empty(&g, 0, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_reciprocal(&g));
    igraph_destroy(&g);

    igraph_empty(&g, 1, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_reciprocal(&g));
    igraph_destroy(&g);

    igraph_empty(&g, 3, IGRAPH_DIRECTED);
    igraph_is_dag(&g, &res);
    IGRAPH_ASSERT(is_reciprocal(&g));
    igraph_destroy(&g);

    /* Undirected graphs are reciprocal, even when cached as forests */
    igraph_small(&g, 3, IGRAPH_UNDIRECTED, 0,1, 1,2, -1);
    igraph_is_forest(&g, &res, NULL, IGRAPH_ALL);
    IGRAPH_ASSERT(res);
    IGRAPH_ASSERT(is_reciprocal(&g));
    igraph_destroy(&g);

    /* Self-loops are reciprocated */
    igraph_small(&g, 2, IGRAPH_DIRECTED, 0,0, 1,1, 1,1, -1);
    igraph_has_mutual(&g, &res, IGRAPH_NO_LOOPS);
    IGRAPH_ASSERT(!res);
    IGRAPH_ASSERT(is_reciprocal(&g));
    check_cached_properties(&g);
    igraph_destroy(&g);

    /* Single edge, 2-cycle */
    igraph_small(&g, 2, IGRAPH_DIRECTED, 0,1, -1);
    IGRAPH_ASSERT(!is_reciprocal(&g));
    igraph_destroy(&g);

    igraph_small(&g, 2, IGRAPH_DIRECTED, 0,1, 1,0, -1);
    IGRAPH_ASSERT(is_reciprocal(&g));
    check_cached_properties(&g);
    igraph_destroy(&g);

    /* Multiplicities must match */
    igraph_small(&g, 2, IGRAPH_DIRECTED, 0,1, 1,0, 0,1, 1,0, -1);
    IGRAPH_ASSERT(is_reciprocal(&g));
    igraph_destroy(&g);

    igraph_small(&g, 2, IGRAPH_DIRECTED, 0,1, 1,0, 0,1, -1);
    IGRAPH_ASSERT(!is_reciprocal(&g));
    igraph_destroy(&g);

    /* Multiplicities do not match, even though each edge has a reverse, and the in- and
     * out-degree of each vertex are the same. */
    igraph_small(&g, 3, IGRAPH_DIRECTED, 0,1, 0,1, 1,2, 1,2, 2,0, 2,0, 1,0, 2,1, 0,2, -1);
    IGRAPH_ASSERT(!is_reciprocal(&g));
    check_cached_properties(&g);
    igraph_destroy(&g);

    /* The only unreciprocated edge is the last one in the edge order */
    igraph_small(&g, 4, IGRAPH_DIRECTED, 0,1, 1,0, 1,2, 2,1, 2,2, 3,2, -1);
    IGRAPH_ASSERT(!is_reciprocal(&g));
    igraph_destroy(&g);

    /* Results must not change when various properties are already cached */
    igraph_small(&g, 3, IGRAPH_DIRECTED, 0,1, 1,2, -1);
    igraph_is_dag(&g, &res);
    IGRAPH_ASSERT(res);
    IGRAPH_ASSERT(!is_reciprocal(&g));
    igraph_destroy(&g);

    igraph_small(&g, 3, IGRAPH_DIRECTED, 0,1, 1,0, 1,2, 2,2, -1);
    igraph_is_connected(&g, &res, IGRAPH_WEAK);
    IGRAPH_ASSERT(res);
    igraph_is_connected(&g, &res, IGRAPH_STRONG);
    IGRAPH_ASSERT(!res);
    IGRAPH_ASSERT(!is_reciprocal(&g));
    igraph_destroy(&g);

    igraph_small(&g, 3, IGRAPH_DIRECTED, 0,1, 1,0, 1,2, -1);
    igraph_has_loop(&g, &res);
    IGRAPH_ASSERT(!res);
    IGRAPH_ASSERT(!is_reciprocal(&g));
    igraph_destroy(&g);

    igraph_small(&g, 4, IGRAPH_DIRECTED, 0,1, 2,3, -1);
    igraph_has_loop(&g, &res);
    igraph_has_mutual(&g, &res, IGRAPH_NO_LOOPS);
    IGRAPH_ASSERT(!res);
    IGRAPH_ASSERT(!is_reciprocal(&g));
    igraph_destroy(&g);

    /* Properties written to the cache must be consistent */
    igraph_ring(&g, 5, IGRAPH_DIRECTED, /* mutual */ true, /* circular */ true);
    igraph_is_connected(&g, &res, IGRAPH_WEAK);
    IGRAPH_ASSERT(is_reciprocal(&g));
    check_cached_properties(&g);
    igraph_destroy(&g);

    igraph_small(&g, 4, IGRAPH_DIRECTED, 0,1, 1,0, 2,3, 3,2, -1);
    igraph_is_connected(&g, &res, IGRAPH_WEAK);
    IGRAPH_ASSERT(!res);
    IGRAPH_ASSERT(is_reciprocal(&g));
    check_cached_properties(&g);
    igraph_destroy(&g);

    /* Random multigraphs with self-loops */
    for (igraph_int_t i = 0; i < 200; i++) {
        const igraph_int_t m = RNG_INTEGER(0, 12);

        igraph_erdos_renyi_game_gnm(&g, 5, m, IGRAPH_DIRECTED,
                                    IGRAPH_LOOPS_SW | IGRAPH_MULTI_SW, IGRAPH_EDGE_UNLABELED);
        IGRAPH_ASSERT(is_reciprocal(&g) == is_reciprocal_ref(&g));
        check_cached_properties(&g);
        /* again, now with cached properties */
        IGRAPH_ASSERT(is_reciprocal(&g) == is_reciprocal_ref(&g));
        igraph_destroy(&g);

        igraph_erdos_renyi_game_gnm(&g, 5, m, IGRAPH_UNDIRECTED,
                                    IGRAPH_LOOPS_SW | IGRAPH_MULTI_SW, IGRAPH_EDGE_UNLABELED);
        igraph_to_directed(&g, IGRAPH_TO_DIRECTED_MUTUAL);
        IGRAPH_ASSERT(is_reciprocal(&g));
        IGRAPH_ASSERT(is_reciprocal_ref(&g));
        check_cached_properties(&g);
        igraph_destroy(&g);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
