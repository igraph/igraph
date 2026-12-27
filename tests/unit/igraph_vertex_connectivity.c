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

/* Compares the vertex connectivity with the smallest connectivity over all vertex pairs. */
void check(const igraph_t *graph) {
    const igraph_int_t vcount = igraph_vcount(graph);
    igraph_int_t expected = vcount > 0 ? vcount - 1 : 0;
    igraph_int_t conn;

    for (igraph_int_t i = 0; i < vcount; i++) {
        for (igraph_int_t j = 0; j < vcount; j++) {
            if (i != j) {
                igraph_st_vertex_connectivity(graph, &conn, i, j, IGRAPH_VCONN_NEI_NUMBER_OF_NODES);
                if (conn < expected) {
                    expected = conn;
                }
            }
        }
    }

    igraph_vertex_connectivity(graph, &conn, /* checks= */ false);
    IGRAPH_ASSERT(conn == expected);
    igraph_vertex_connectivity(graph, &conn, /* checks= */ true);
    IGRAPH_ASSERT(conn == expected);
}

int main(void) {
    igraph_t graph;

    igraph_rng_seed(igraph_rng_default(), 137);

    /* Complete graphs, with and without self-loops */
    for (igraph_int_t n = 0; n <= 4; n++) {
        igraph_full(&graph, n, IGRAPH_UNDIRECTED, IGRAPH_NO_LOOPS);
        check(&graph);
        igraph_destroy(&graph);

        igraph_full(&graph, n, IGRAPH_UNDIRECTED, IGRAPH_LOOPS);
        check(&graph);
        igraph_destroy(&graph);
    }

    /* Two six-vertex cliques, connected through 'cut_size' other vertices, each of which is
     * adjacent to two vertices in each clique. These vertices are the only minimum cut,
     * even though they have the fewest neighbors. */
    for (igraph_int_t cut_size = 1; cut_size <= 3; cut_size++) {
        igraph_int_t conn;

        igraph_empty(&graph, 12 + cut_size, IGRAPH_UNDIRECTED);
        for (igraph_int_t i = 0; i < 6; i++) {
            for (igraph_int_t j = 0; j < i; j++) {
                igraph_add_edge(&graph, i, j);
                igraph_add_edge(&graph, 6 + i, 6 + j);
            }
        }
        for (igraph_int_t i = 0; i < cut_size; i++) {
            igraph_add_edge(&graph, 12 + i, 2*i);
            igraph_add_edge(&graph, 12 + i, 2*i + 1);
            igraph_add_edge(&graph, 12 + i, 6 + 2*i);
            igraph_add_edge(&graph, 12 + i, 6 + 2*i + 1);
        }
        check(&graph);
        igraph_vertex_connectivity(&graph, &conn, /* checks= */ true);
        IGRAPH_ASSERT(conn == cut_size);

        igraph_to_directed(&graph, IGRAPH_TO_DIRECTED_MUTUAL);
        check(&graph);
        igraph_destroy(&graph);
    }

    /* Directed graph with connectivity 1 and no smaller in- or out-degree than 2. Vertex 2 lies
     * on all paths from {3, 4} to {0, 1}, but not in the other direction. */
    igraph_small(&graph, 5, IGRAPH_DIRECTED,
                 0,1, 1,0, 0,2, 2,0, 1,2, 2,1,
                 3,4, 4,3, 3,2, 2,3, 4,2, 2,4,
                 0,3, 1,4,
                 -1);
    check(&graph);
    igraph_reverse_edges(&graph, igraph_ess_all(IGRAPH_EDGEORDER_ID));
    check(&graph);
    igraph_destroy(&graph);

    /* Similar, but here vertex 0 lies on all paths from {3, 4} to {1, 2}. There is an edge
     * from each vertex in {1, 2} to each vertex in {3, 4}. */
    igraph_small(&graph, 5, IGRAPH_DIRECTED,
                 1,2, 2,1, 3,4, 4,3,
                 1,3, 1,4, 2,3, 2,4,
                 3,0, 4,0, 0,1, 0,2,
                 -1);
    check(&graph);
    igraph_destroy(&graph);

    /* Random graphs, from disconnected to nearly complete */
    for (igraph_int_t i = 0; i < 20; i++) {
        const igraph_int_t n = 8;

        igraph_erdos_renyi_game_gnm(&graph, n, RNG_INTEGER(n, n * (n - 1) / 2),
                                    IGRAPH_UNDIRECTED, IGRAPH_SIMPLE_SW, IGRAPH_EDGE_UNLABELED);
        check(&graph);
        igraph_destroy(&graph);

        /* With multi-edges and self-loops */
        igraph_erdos_renyi_game_gnm(&graph, n, RNG_INTEGER(n, 6 * n),
                                    IGRAPH_UNDIRECTED, IGRAPH_MULTI_SW | IGRAPH_LOOPS_SW,
                                    IGRAPH_EDGE_UNLABELED);
        check(&graph);
        igraph_destroy(&graph);

        /* Directed */
        igraph_erdos_renyi_game_gnm(&graph, n, RNG_INTEGER(2 * n, n * (n - 1)),
                                    IGRAPH_DIRECTED, IGRAPH_SIMPLE_SW, IGRAPH_EDGE_UNLABELED);
        check(&graph);
        igraph_destroy(&graph);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
