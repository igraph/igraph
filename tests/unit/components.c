/*
   igraph library.
   Copyright (C) 2023  The igraph development team <igraph@igraph.org>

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

void compute_and_print(const igraph_t *g, igraph_connectedness_t mode) {
    igraph_vector_int_t membership, csize;
    igraph_int_t no;

    igraph_vector_int_init(&membership, 1);
    igraph_vector_int_init(&csize, 1);

    igraph_connected_components(g, &membership, &csize, &no, mode);

    /* Canonicalize membership representation */
    igraph_reindex_membership(&membership, NULL, NULL);

    printf("Mode: %s\n", mode == IGRAPH_STRONG ? "strong" : "weak");
    print_vector_int(&membership);
    print_vector_int(&csize);
    printf("No. of components: %" IGRAPH_PRId "\n", no);

    igraph_vector_int_destroy(&csize);
    igraph_vector_int_destroy(&membership);
}

/* Checks that strongly connected components are indexed in topological order,
 * i.e. that for every edge, the component ID of its head is not smaller than
 * that of its tail. */
void check_scc_topological_order(const igraph_t *g) {
    igraph_vector_int_t membership;
    const igraph_int_t ecount = igraph_ecount(g);

    igraph_vector_int_init(&membership, 0);
    igraph_connected_components(g, &membership, NULL, NULL, IGRAPH_STRONG);
    for (igraph_int_t e = 0; e < ecount; e++) {
        IGRAPH_ASSERT(VECTOR(membership)[IGRAPH_FROM(g, e)] <= VECTOR(membership)[IGRAPH_TO(g, e)]);
    }
    igraph_vector_int_destroy(&membership);
}

int main(void) {
    igraph_t g;
    igraph_int_t component_count;

    /* Component calculations are run twice to exercise the cache */

    printf("\nNull graph (not connected)\n");
    igraph_empty(&g, 0, IGRAPH_DIRECTED);
    compute_and_print(&g, IGRAPH_STRONG);
    compute_and_print(&g, IGRAPH_STRONG);
    igraph_invalidate_cache(&g);
    compute_and_print(&g, IGRAPH_WEAK);
    compute_and_print(&g, IGRAPH_WEAK);
    igraph_destroy(&g);

    printf("\nSingleton graph (connected)\n");
    igraph_empty(&g, 1, IGRAPH_DIRECTED);
    compute_and_print(&g, IGRAPH_STRONG);
    compute_and_print(&g, IGRAPH_STRONG);
    igraph_invalidate_cache(&g);
    compute_and_print(&g, IGRAPH_WEAK);
    compute_and_print(&g, IGRAPH_WEAK);
    igraph_destroy(&g);

    printf("\nKautz graph (connected)\n");
    igraph_kautz(&g, 2, 2);
    compute_and_print(&g, IGRAPH_STRONG);
    compute_and_print(&g, IGRAPH_STRONG);
    igraph_invalidate_cache(&g);
    compute_and_print(&g, IGRAPH_WEAK);
    compute_and_print(&g, IGRAPH_WEAK);
    igraph_destroy(&g);

    printf("\nDirected 2-path\n");
    igraph_small(&g, 2, IGRAPH_DIRECTED, 0,1, -1);
    compute_and_print(&g, IGRAPH_STRONG);
    compute_and_print(&g, IGRAPH_STRONG);
    igraph_invalidate_cache(&g);
    compute_and_print(&g, IGRAPH_WEAK);
    compute_and_print(&g, IGRAPH_WEAK);
    igraph_destroy(&g);

    printf("\nTwo disjoint 3-cycles\n");
    igraph_small(&g, 6, IGRAPH_DIRECTED, 0,1, 1,2, 2,0, 3,4, 4,5, 5,3, -1);
    compute_and_print(&g, IGRAPH_STRONG);
    compute_and_print(&g, IGRAPH_STRONG);
    igraph_invalidate_cache(&g);
    compute_and_print(&g, IGRAPH_WEAK);
    compute_and_print(&g, IGRAPH_WEAK);
    igraph_destroy(&g);

    /* Topological ordering of strongly connected components. The labelling
     * is chosen so that neither index order nor reverse index order is a
     * topological order, also when components are ordered by their smallest
     * or largest vertex ID, and edges between components point both towards
     * larger and towards smaller IDs. The graph is not weakly connected.
     * Components:
     *   A = {2,6,9,11,14}: two 3-cycles sharing vertex 9,
     *   B = {0,4,8,13}: a 4-cycle with a backward chord and a multi-edge,
     *   C = {5,12}: a 2-cycle with a self-loop,
     *   D = {3}: a single vertex on no cycle,
     *   E = {10}: a single vertex with a self-loop,
     *   F = {7}: a single vertex with an out-edge only,
     *   G = {1}: an isolated vertex.
     * The condensation is A -> B -> C -> D -> E, A -> D, F -> C,
     * with a multi-edge from B to C. */
    igraph_small(&g, 15, IGRAPH_DIRECTED,
                 9,2, 2,14, 14,9, 9,6, 6,11, 11,9,
                 0,8, 8,4, 8,4, 4,13, 13,0, 4,0,
                 5,12, 12,5, 12,12,
                 10,10,
                 2,13, 11,3,
                 13,5, 13,5,
                 12,3, 3,10,
                 7,12,
                 -1);
    igraph_connected_components(&g, NULL, NULL, &component_count, IGRAPH_STRONG);
    IGRAPH_ASSERT(component_count == 7);
    check_scc_topological_order(&g);
    igraph_destroy(&g);

    /* Indexing and sizes of weakly connected components. Components are
     * indexed by their smallest vertex ID, which appears late in the edge list:
     * {0,5,7,8}, {1,3,9}, {2}, {4,6} with a multi-edge and a self-loop. */
    printf("\nIndexing of weakly connected components\n");
    {
        igraph_vector_int_t membership, csize;

        igraph_vector_int_init(&membership, 0);
        igraph_vector_int_init(&csize, 0);

        igraph_small(&g, 10, IGRAPH_DIRECTED,
                     9,3, 8,7, 6,4, 4,6, 6,6, 5,8, 3,1, 7,5, 0,5,
                     -1);

        igraph_connected_components(&g, &membership, NULL, NULL, IGRAPH_WEAK);
        print_vector_int(&membership);

        igraph_connected_components(&g, NULL, &csize, NULL, IGRAPH_WEAK);
        print_vector_int(&csize);

        igraph_connected_components(&g, NULL, NULL, &component_count, IGRAPH_WEAK);
        IGRAPH_ASSERT(component_count == 4);

        igraph_destroy(&g);

        /* Undirected graph in which an edge joins two components that both
         * have several vertices already: {1,3} and {5,6}. */
        igraph_small(&g, 8, IGRAPH_UNDIRECTED,
                     5,6, 1,3, 0,7, 3,6,
                     -1);

        igraph_connected_components(&g, &membership, &csize, &component_count, IGRAPH_WEAK);
        print_vector_int(&membership);
        print_vector_int(&csize);
        IGRAPH_ASSERT(component_count == 4);

        igraph_destroy(&g);
        igraph_vector_int_destroy(&csize);
        igraph_vector_int_destroy(&membership);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
