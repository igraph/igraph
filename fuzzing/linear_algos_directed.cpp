/*
   igraph library.
   Copyright (C) 2024  The igraph development team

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
   Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
   02110-1301 USA
*/

#include <igraph.h>
#include <cstdlib>

#include "fuzz_utilities.h"

// Checks that 'edges' and 'vertices', as returned by igraph_find_cycle() in
// IGRAPH_OUT mode, describe a directed cycle without repeated vertices.
// Both vectors are empty if no cycle was found. The check accepts either
// alignment of the two vectors: 'vertices[i]' may be the tail or the head
// of 'edges[i]'.
static void check_directed_cycle(const igraph_t *graph,
                                 const igraph_vector_int_t *vertices,
                                 const igraph_vector_int_t *edges) {
    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t len = igraph_vector_int_size(edges);
    bool tail_aligned = true, head_aligned = true;
    igraph_vector_bool_t seen;

    IGRAPH_ASSERT(igraph_vector_int_size(vertices) == len);

    igraph_vector_bool_init(&seen, vcount);
    for (igraph_int_t i=0; i < len; i++) {
        const igraph_int_t e = VECTOR(*edges)[i];
        const igraph_int_t v = VECTOR(*vertices)[i];
        IGRAPH_ASSERT(! VECTOR(seen)[v]);
        VECTOR(seen)[v] = true;
        // Consecutive edges must form a closed walk.
        IGRAPH_ASSERT(IGRAPH_TO(graph, e) == IGRAPH_FROM(graph, VECTOR(*edges)[(i+1) % len]));
        tail_aligned = tail_aligned && IGRAPH_FROM(graph, e) == v;
        head_aligned = head_aligned && IGRAPH_TO(graph, e) == v;
    }
    IGRAPH_ASSERT(tail_aligned || head_aligned);
    igraph_vector_bool_destroy(&seen);
}

// Checks that 'edges' and 'vertices' describe a directed walk that traverses
// every edge of the graph exactly once. If 'closed' is true, the walk must
// also end where it started.
static void check_eulerian_walk(const igraph_t *graph,
                                const igraph_vector_int_t *edges,
                                const igraph_vector_int_t *vertices,
                                bool closed) {
    const igraph_int_t ecount = igraph_ecount(graph);
    igraph_vector_bool_t seen;

    IGRAPH_ASSERT(igraph_vector_int_size(edges) == ecount);
    if (ecount == 0) {
        return;
    }
    IGRAPH_ASSERT(igraph_vector_int_size(vertices) == ecount + 1);

    igraph_vector_bool_init(&seen, ecount);
    for (igraph_int_t i=0; i < ecount; i++) {
        const igraph_int_t e = VECTOR(*edges)[i];
        IGRAPH_ASSERT(! VECTOR(seen)[e]);
        VECTOR(seen)[e] = true;
        IGRAPH_ASSERT(IGRAPH_FROM(graph, e) == VECTOR(*vertices)[i]);
        IGRAPH_ASSERT(IGRAPH_TO(graph, e) == VECTOR(*vertices)[i+1]);
    }
    igraph_vector_bool_destroy(&seen);

    if (closed) {
        IGRAPH_ASSERT(VECTOR(*vertices)[0] == VECTOR(*vertices)[ecount]);
    }
}

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *Data, size_t Size) {
    igraph_t graph;
    igraph_vector_int_t edges;

    igraph_set_warning_handler(igraph_warning_handler_ignore);

    if (Size % 2 == 0 || Size > 512+1 || Size < 1) {
        return 0;
    }

    igraph_vector_int_init(&edges, Size-1);
    for (size_t i=0; i < Size-1; ++i) {
        VECTOR(edges)[i] = Data[i+1];
    }

    igraph_rng_seed(igraph_rng_default(), 42);

    /* Directed */
    if (igraph_create(&graph, &edges, Data[0], IGRAPH_DIRECTED) == IGRAPH_SUCCESS) {
        const igraph_int_t ecount = igraph_ecount(&graph);
        igraph_vector_int_list_t ivl1, ivl2;
        igraph_vector_int_t iv1, iv2, iv3, iv4, iv5;
        igraph_graph_list_t gl;
        igraph_vector_bool_t bv;
        igraph_matrix_t m;
        igraph_int_t i, i2;
        igraph_bool_t b, b2;
        igraph_bool_t loop, multi;
        igraph_bool_t graphical;
        igraph_bool_t weakly_connected, strongly_connected;
        igraph_bool_t potentially_weakly_connected, potentially_strongly_connected;
        igraph_real_t r;
        igraph_t g;

        igraph_vector_int_list_init(&ivl1, 0);
        igraph_vector_int_list_init(&ivl2, 0);
        igraph_vector_int_init(&iv1, 0);
        igraph_vector_int_init(&iv2, 0);
        igraph_vector_int_init(&iv3, 0);
        igraph_vector_int_init(&iv4, 0);
        igraph_vector_int_init(&iv5, 0);
        igraph_vector_bool_init(&bv, 0);
        igraph_matrix_init(&m, 0, 0);

        igraph_find_cycle(&graph, &iv1, &iv2, IGRAPH_IN);
        igraph_connected_components(&graph, &iv1, &iv2, &i, IGRAPH_STRONG);
        // Strongly connected components are indexed in topological order:
        // if 'to' is reachable from 'from', its component ID is not smaller.
        for (igraph_int_t e=0; e < ecount; e++) {
            IGRAPH_ASSERT(VECTOR(iv1)[IGRAPH_FROM(&graph, e)] <= VECTOR(iv1)[IGRAPH_TO(&graph, e)]);
        }
        igraph_coreness(&graph, &iv1, IGRAPH_OUT);
        igraph_assortativity_degree(&graph, &r, IGRAPH_DIRECTED);
        igraph_count_multiple(&graph, &iv1, igraph_ess_all(IGRAPH_EDGEORDER_ID));
        igraph_is_loop(&graph, &bv, igraph_ess_all(IGRAPH_EDGEORDER_FROM));
        igraph_is_multiple(&graph, &bv, igraph_ess_all(IGRAPH_EDGEORDER_TO));
        igraph_is_mutual(&graph, &bv, igraph_ess_all(IGRAPH_EDGEORDER_TO), false);
        igraph_maxdegree(&graph, &i, igraph_vss_all(), IGRAPH_IN, IGRAPH_LOOPS);
        igraph_mean_degree(&graph, &r, IGRAPH_NO_LOOPS);
        igraph_reciprocity(&graph, &r, true, IGRAPH_RECIPROCITY_DEFAULT);

        /* Graphicality and graph realization based on the degrees of 'graph'. */
        igraph_is_connected(&graph, &weakly_connected, IGRAPH_WEAK);
        igraph_is_connected(&graph, &strongly_connected, IGRAPH_STRONG);
        igraph_has_loop(&graph, &loop);
        igraph_has_multiple(&graph, &multi);
        igraph_degree(&graph, &iv1, igraph_vss_all(), IGRAPH_OUT, IGRAPH_LOOPS);
        igraph_degree(&graph, &iv2, igraph_vss_all(), IGRAPH_IN, IGRAPH_LOOPS);
        igraph_is_graphical(&iv1, &iv2, IGRAPH_SIMPLE_SW, &graphical);
        igraph_is_potentially_connected(&iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_WEAK, &potentially_weakly_connected);
        igraph_is_potentially_connected(&iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_STRONG, &potentially_strongly_connected);
        if (!loop && !multi) {
            IGRAPH_ASSERT(graphical);
            if (weakly_connected) IGRAPH_ASSERT(potentially_weakly_connected);
            if (strongly_connected) IGRAPH_ASSERT(potentially_strongly_connected);
        }
        if (graphical) {
            igraph_realize_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_SMALLEST);
            igraph_destroy(&g);
            igraph_realize_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_LARGEST);
            igraph_destroy(&g);
            igraph_realize_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_INDEX);
            igraph_destroy(&g);
        } else {
            CHECK_ERROR(
                igraph_realize_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_SMALLEST),
                IGRAPH_EINVAL);
            CHECK_ERROR(
                igraph_realize_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_LARGEST),
                IGRAPH_EINVAL);
            CHECK_ERROR(
                igraph_realize_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_INDEX),
                IGRAPH_EINVAL);
        }
        igraph_is_graphical(&iv1, &iv2, IGRAPH_LOOPS_SW, &graphical);
        igraph_is_potentially_connected(&iv1, &iv2, IGRAPH_LOOPS_SW, IGRAPH_WEAK, &potentially_weakly_connected);
        // Unimplemented:
        // igraph_is_potentially_connected(&iv1, &iv2, IGRAPH_LOOPS_SW, IGRAPH_STRONG, &potentially_strongly_connected);
        if (!multi) {
            IGRAPH_ASSERT(graphical);
            if (weakly_connected) IGRAPH_ASSERT(potentially_weakly_connected);
            // Unimplemented:
            // if (strongly_connected) IGRAPH_ASSERT(potentially_strongly_connected);
        }
        if (graphical) {
            /* Directed realization with loops but no multi-edges is not yet implemented. */
            /* Realize as bipartite (equivalent). */
            igraph_realize_bipartite_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_SMALLEST);
            igraph_destroy(&g);
            igraph_realize_bipartite_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_LARGEST);
            igraph_destroy(&g);
            igraph_realize_bipartite_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_INDEX);
            igraph_destroy(&g);
        } else {
            CHECK_ERROR(
                igraph_realize_bipartite_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_SMALLEST),
                IGRAPH_EINVAL);
            CHECK_ERROR(
                igraph_realize_bipartite_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_LARGEST),
                IGRAPH_EINVAL);
            CHECK_ERROR(
                igraph_realize_bipartite_degree_sequence(&g, &iv1, &iv2, IGRAPH_SIMPLE_SW, IGRAPH_REALIZE_DEGSEQ_INDEX),
                IGRAPH_EINVAL);
        }
        igraph_is_graphical(&iv1, &iv2, IGRAPH_MULTI_SW, &graphical);
        igraph_is_potentially_connected(&iv1, &iv2, IGRAPH_MULTI_SW, IGRAPH_WEAK, &potentially_weakly_connected);
        igraph_is_potentially_connected(&iv1, &iv2, IGRAPH_MULTI_SW, IGRAPH_STRONG, &potentially_strongly_connected);
        if (!loop) {
            IGRAPH_ASSERT(graphical);
            if (weakly_connected) IGRAPH_ASSERT(potentially_weakly_connected);
            if (strongly_connected) IGRAPH_ASSERT(potentially_strongly_connected);
            /* Directed realization with multi-edges but no loops is not yet implemented. */
        }
        igraph_is_graphical(&iv1, &iv2, IGRAPH_LOOPS_SW | IGRAPH_MULTI_SW, &graphical);
        igraph_is_potentially_connected(&iv1, &iv2, IGRAPH_LOOPS_SW | IGRAPH_MULTI_SW, IGRAPH_WEAK, &potentially_weakly_connected);
        igraph_is_potentially_connected(&iv1, &iv2, IGRAPH_LOOPS_SW | IGRAPH_MULTI_SW, IGRAPH_STRONG, &potentially_strongly_connected);
        IGRAPH_ASSERT(graphical);
        if (weakly_connected) IGRAPH_ASSERT(potentially_weakly_connected);
        if (strongly_connected) IGRAPH_ASSERT(potentially_strongly_connected);
        /* Directed realization with loops and multi-edges is not yet implemented. */
        /* Realize as bipartite (equivalent). */
        igraph_realize_bipartite_degree_sequence(&g, &iv1, &iv2, IGRAPH_MULTI_SW, IGRAPH_REALIZE_DEGSEQ_SMALLEST);
        igraph_destroy(&g);
        igraph_realize_bipartite_degree_sequence(&g, &iv1, &iv2, IGRAPH_MULTI_SW, IGRAPH_REALIZE_DEGSEQ_LARGEST);
        igraph_destroy(&g);
        igraph_realize_bipartite_degree_sequence(&g, &iv1, &iv2, IGRAPH_MULTI_SW, IGRAPH_REALIZE_DEGSEQ_INDEX);
        igraph_destroy(&g);

        // These algorithms require a starting vertex,
        // so we require the graph to have at least one vertex.
        if (igraph_vcount(&graph) >= 1) {
            igraph_distances(&graph, NULL, &m, igraph_vss_1(0), igraph_vss_all(), IGRAPH_OUT);
            igraph_get_shortest_paths(&graph, NULL, &ivl1, &ivl2, 0, igraph_vss_all(), IGRAPH_OUT, &iv1, &iv2);
            igraph_pseudo_diameter(&graph, NULL, &r, 0, &i, &i2, IGRAPH_DIRECTED, true);
            igraph_bfs(&graph, 0, NULL, IGRAPH_OUT, true, NULL, &iv1, &iv2, &iv3, &iv4, NULL, &iv5, NULL, NULL);

            igraph_reverse_edges(&graph, igraph_ess_all(IGRAPH_EDGEORDER_ID));

            igraph_dfs(&graph, 0, IGRAPH_OUT, true, &iv1, &iv2, &iv3, &iv4, NULL, NULL, NULL);
            igraph_bfs_simple(&graph, 0, IGRAPH_OUT, &iv1, &iv2, &iv3);
            igraph_dominator_tree(&graph, 0, &iv1, NULL, &iv2, IGRAPH_OUT);
            igraph_subcomponent(&graph, &iv1, 0, IGRAPH_OUT);
            igraph_degree_1(&graph, &i, 0, IGRAPH_OUT, IGRAPH_LOOPS);
            igraph_degree_1(&graph, &i, 0, IGRAPH_OUT, IGRAPH_NO_LOOPS);

            igraph_vector_int_resize(&iv1, 1);
            VECTOR(iv1)[0] = 0;
            igraph_unfold_tree(&graph, &g, IGRAPH_IN, &iv1, &iv2);
            igraph_destroy(&g);
        }

        // Cross-check acyclicity with independent algorithms: Kahn's algorithm
        // (igraph_is_dag()), a DFS-based cycle search, strongly connected
        // components, topological sorting and a feedback arc set. The cache is
        // cleared so that each function computes its result from scratch.
        {
            const igraph_int_t vcount = igraph_vcount(&graph);
            igraph_int_t scc_count;

            igraph_invalidate_cache(&graph);
            igraph_is_dag(&graph, &b);

            igraph_invalidate_cache(&graph);
            igraph_find_cycle(&graph, &iv1, &iv2, IGRAPH_OUT);
            IGRAPH_ASSERT(igraph_vector_int_empty(&iv2) == b);
            check_directed_cycle(&graph, &iv1, &iv2);

            igraph_invalidate_cache(&graph);
            igraph_connected_components(&graph, NULL, NULL, &scc_count, IGRAPH_STRONG);
            IGRAPH_ASSERT((scc_count == vcount && !loop) == b);

            if (b) {
                // Every edge must point forward in the topological order.
                igraph_topological_sorting(&graph, &iv1, IGRAPH_OUT);
                IGRAPH_ASSERT(igraph_vector_int_size(&iv1) == vcount);
                igraph_vector_int_resize(&iv2, vcount);
                igraph_vector_int_fill(&iv2, -1);
                for (igraph_int_t j=0; j < vcount; j++) {
                    IGRAPH_ASSERT(VECTOR(iv2)[VECTOR(iv1)[j]] == -1);
                    VECTOR(iv2)[VECTOR(iv1)[j]] = j;
                }
                for (igraph_int_t e=0; e < ecount; e++) {
                    IGRAPH_ASSERT(VECTOR(iv2)[IGRAPH_FROM(&graph, e)] < VECTOR(iv2)[IGRAPH_TO(&graph, e)]);
                }
            }

            // Removing a feedback arc set must leave a DAG. On a DAG, the
            // Eades heuristic finds the empty set.
            igraph_feedback_arc_set(&graph, &iv1, NULL, IGRAPH_FAS_APPROX_EADES);
            if (b) {
                IGRAPH_ASSERT(igraph_vector_int_empty(&iv1));
            }
            igraph_copy(&g, &graph);
            igraph_delete_edges(&g, igraph_ess_vector(&iv1));
            igraph_is_dag(&g, &b2);
            IGRAPH_ASSERT(b2);
            igraph_destroy(&g);
        }

        igraph_is_eulerian(&graph, &b, &b2);
        if (b) {
            igraph_eulerian_path(&graph, &iv1, &iv2);
            check_eulerian_walk(&graph, &iv1, &iv2, false);
        }
        if (b2) {
            igraph_eulerian_cycle(&graph, &iv1, &iv2);
            check_eulerian_walk(&graph, &iv1, &iv2, true);
        }

        igraph_graph_list_init(&gl, 0);
        igraph_decompose(&graph, &gl, IGRAPH_STRONG, 10, 5);
        igraph_graph_list_destroy(&gl);

        if (igraph_vcount(&graph) >= 2) {
            igraph_get_all_eids_between(&graph, &iv2, 0, 1, IGRAPH_DIRECTED);
            igraph_get_all_eids_between(&graph, &iv2, 1, 0, IGRAPH_UNDIRECTED);
            igraph_get_all_eids_between(&graph, &iv2, 0, 0, IGRAPH_UNDIRECTED);

            igraph_edges(&graph, igraph_ess_all(IGRAPH_EDGEORDER_FROM), &iv1, 0);
            igraph_vector_int_push_back(&iv1, 0);
            igraph_vector_int_push_back(&iv1, 1);
            igraph_vector_int_push_back(&iv1, 1);
            igraph_vector_int_push_back(&iv1, 0);
            igraph_vector_int_push_back(&iv1, 1);
            igraph_vector_int_push_back(&iv1, 1);
            igraph_get_eids(&graph, &iv2, &iv1, IGRAPH_DIRECTED, false);
        }

        igraph_simplify(&graph, true, true, NULL);

        if (igraph_vcount(&graph) >=1) {
            // Run only on the simplified graph to avoid a very large number of
            // shortest paths due to multi-edges.
            igraph_get_all_shortest_paths(&graph, NULL, &ivl1, &ivl2, &iv1, 0, igraph_vss_all(), IGRAPH_ALL);
        }

        /* Basic graph modification */
        igraph_add_vertices(&graph, 3, NULL);
        igraph_degree_1(&graph, &i, 0, IGRAPH_IN, IGRAPH_NO_LOOPS);
        igraph_delete_vertices(&graph, igraph_vss_1(0));
        igraph_add_edge(&graph, 0, 1);
        igraph_count_multiple_1(&graph, &i, 0);
        igraph_delete_edges(&graph, igraph_ess_1(0));

        if (igraph_vcount(&graph) >= 4) {
            igraph_rewire(&graph, igraph_ecount(&graph) + 1, IGRAPH_SIMPLE_SW, NULL);
        }

        igraph_matrix_destroy(&m);
        igraph_vector_bool_destroy(&bv);
        igraph_vector_int_destroy(&iv5);
        igraph_vector_int_destroy(&iv4);
        igraph_vector_int_destroy(&iv3);
        igraph_vector_int_destroy(&iv2);
        igraph_vector_int_destroy(&iv1);
        igraph_vector_int_list_destroy(&ivl2);
        igraph_vector_int_list_destroy(&ivl1);

        igraph_destroy(&graph);
    }

    igraph_vector_int_destroy(&edges);

    IGRAPH_ASSERT(IGRAPH_FINALLY_STACK_EMPTY);

    return 0;  // Non-zero return values are reserved for future use.
}
