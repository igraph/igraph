/*
   igraph library.
   Copyright (C) 2007-2026  The igraph development team <igraph@igraph.org>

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

#include <stdio.h>

/* Prints the minimum cut. To illustrate what the results mean, it also
 * prints the total capacity of the cut edges, which equals the value of the
 * minimum cut, and whether the graph is still connected after removing them. */
static void print_mincut(
        const igraph_t *graph, const igraph_vector_t *capacity,
        igraph_real_t value, const igraph_vector_int_t *partition,
        const igraph_vector_int_t *partition2, const igraph_vector_int_t *cut) {

    const igraph_int_t cut_edge_count = igraph_vector_int_size(cut);
    igraph_real_t cut_size = 0;
    igraph_t copy;
    igraph_bool_t connected;

    printf("Minimum cut value: %g\n", value);
    printf("First partition:  ");
    igraph_vector_int_print(partition);
    printf("Second partition: ");
    igraph_vector_int_print(partition2);

    /* The size of a cut is the total capacity of its edges. */
    printf("Edges in the cut:");
    for (igraph_int_t i = 0; i < cut_edge_count; i++) {
        const igraph_int_t edge = VECTOR(*cut)[i];
        igraph_int_t from = IGRAPH_FROM(graph, edge);
        igraph_int_t to = IGRAPH_TO(graph, edge);
        if (!igraph_is_directed(graph) && from > to) {
            const igraph_int_t tmp = from;
            from = to;
            to = tmp;
        }
        printf(" %" IGRAPH_PRId "-%" IGRAPH_PRId " (%g)", from, to, VECTOR(*capacity)[edge]);
        cut_size += VECTOR(*capacity)[edge];
    }
    printf("\n");
    printf("Size of the cut:  %g\n", cut_size);

    /* After removing the edges of the cut, the graph is no longer
     * connected (strongly connected, in the directed case). */
    igraph_copy(&copy, graph);
    igraph_delete_edges(&copy, igraph_ess_vector(cut));
    igraph_is_connected(&copy, &connected, IGRAPH_STRONG);
    printf("Connected after removing the cut: %s\n\n", connected ? "yes" : "no");
    igraph_destroy(&copy);
}

int main(void) {

    igraph_t graph;
    igraph_vector_int_t partition, partition2, cut;
    igraph_vector_t capacity;
    igraph_real_t value;

    /* Initialize the library. */
    igraph_setup();

    igraph_vector_int_init(&partition, 0);
    igraph_vector_int_init(&partition2, 0);
    igraph_vector_int_init(&cut, 0);

    /* A minimum cut of an undirected graph is a set of edges of smallest
     * total capacity whose removal disconnects the graph. The edges of the
     * cut are exactly the edges between the two partitions of the vertices.
     *
     * This is the example graph from the paper describing the Stoer-Wagner
     * algorithm, which igraph uses for undirected graphs (with vertex IDs
     * starting from 0 instead of 1):
     *
     * M. Stoer and F. Wagner: A simple min-cut algorithm,
     * Journal of the ACM 44(4):585-591, 1997.
     * https://doi.org/10.1145/263867.263872 */
    igraph_small(&graph, 8, IGRAPH_UNDIRECTED,
                 0, 1, 0, 4, 1, 2, 1, 4, 1, 5, 2, 3, 2, 6, 3, 6, 3, 7, 4, 5, 5, 6, 6, 7,
                 -1);
    igraph_vector_init_int(&capacity, 12, 2, 3, 3, 2, 2, 4, 2, 2, 2, 3, 1, 3);

    igraph_mincut(&graph, &value, &partition, &partition2, &cut, &capacity);
    print_mincut(&graph, &capacity, value, &partition, &partition2, &cut);

    igraph_vector_destroy(&capacity);
    igraph_destroy(&graph);

    /* In a directed graph, a cut is a set of edges whose removal leaves
     * some vertex unreachable from another one. The edges of the cut are
     * those that point from the first partition to the second one; edges
     * pointing in the opposite direction do not belong to the cut.
     * In this directed cycle, the cheapest way to break all paths from
     * some vertex to another is to remove the edge 1 -> 2. */
    igraph_small(&graph, 3, IGRAPH_DIRECTED,
                 0, 1, 1, 2, 2, 0,
                 -1);
    igraph_vector_init_int(&capacity, 3, 5, 1, 5);

    igraph_mincut(&graph, &value, &partition, &partition2, &cut, &capacity);
    print_mincut(&graph, &capacity, value, &partition, &partition2, &cut);

    igraph_vector_destroy(&capacity);
    igraph_destroy(&graph);

    /* When all capacities are positive, a directed graph has a minimum cut
     * of value zero exactly when it is not strongly connected. This directed
     * path is weakly connected, but no other vertex can be reached from
     * vertex 0, so its minimum cut is empty. */
    igraph_small(&graph, 5, IGRAPH_DIRECTED,
                 4, 3, 3, 2, 2, 1, 1, 0,
                 -1);
    igraph_vector_init_int(&capacity, 4, 1, 1, 1, 1);

    igraph_mincut(&graph, &value, &partition, &partition2, &cut, &capacity);
    print_mincut(&graph, &capacity, value, &partition, &partition2, &cut);

    igraph_vector_destroy(&capacity);
    igraph_destroy(&graph);

    igraph_vector_int_destroy(&cut);
    igraph_vector_int_destroy(&partition2);
    igraph_vector_int_destroy(&partition);

    return 0;
}
