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

/* Computes the minimum cut both with and without the partitions and the cut,
 * and checks that the results are consistent: the partitions split the vertex
 * set, the cut consists of exactly the edges going from the first partition to
 * the second one (in either direction for undirected graphs), and its total
 * capacity is the value. Only the value and the cut are printed, because the
 * test cases are chosen so that these are unique, while the partitions are
 * not always unique. */
void test_mincut(const igraph_t *graph, const igraph_vector_t *capacity) {
    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);
    const igraph_bool_t directed = igraph_is_directed(graph);
    igraph_vector_int_t partition, partition2, cut, crossing, side;
    igraph_real_t value, value_only, cut_size = 0;

    igraph_vector_int_init(&partition, 0);
    igraph_vector_int_init(&partition2, 0);
    igraph_vector_int_init(&cut, 0);
    igraph_vector_int_init(&crossing, 0);
    igraph_vector_int_init(&side, vcount);

    igraph_mincut(graph, &value, &partition, &partition2, &cut, capacity);
    igraph_mincut(graph, &value_only, NULL, NULL, NULL, capacity);
    IGRAPH_ASSERT(value == value_only);
    /* 'value' is optional. The checks below use the outputs of this call. */
    igraph_vector_int_clear(&partition);
    igraph_vector_int_clear(&partition2);
    igraph_vector_int_clear(&cut);
    igraph_mincut(graph, NULL, &partition, &partition2, &cut, capacity);

    const igraph_int_t size1 = igraph_vector_int_size(&partition);
    const igraph_int_t size2 = igraph_vector_int_size(&partition2);

    /* Each vertex is in exactly one partition: side 1 or side 2. */
    for (igraph_int_t i = 0; i < size1; i++) {
        IGRAPH_ASSERT(VECTOR(side)[VECTOR(partition)[i]] == 0);
        VECTOR(side)[VECTOR(partition)[i]] = 1;
    }
    for (igraph_int_t i = 0; i < size2; i++) {
        IGRAPH_ASSERT(VECTOR(side)[VECTOR(partition2)[i]] == 0);
        VECTOR(side)[VECTOR(partition2)[i]] = 2;
    }
    IGRAPH_ASSERT(size1 > 0 && size2 > 0 && size1 + size2 == vcount);

    for (igraph_int_t e = 0; e < ecount; e++) {
        const igraph_int_t from_side = VECTOR(side)[IGRAPH_FROM(graph, e)];
        const igraph_int_t to_side = VECTOR(side)[IGRAPH_TO(graph, e)];
        if ((from_side == 1 && to_side == 2) || (!directed && from_side == 2 && to_side == 1)) {
            igraph_vector_int_push_back(&crossing, e);
            cut_size += capacity ? VECTOR(*capacity)[e] : 1;
        }
    }
    igraph_vector_int_sort(&cut);
    IGRAPH_ASSERT(igraph_vector_int_all_e(&cut, &crossing));
    IGRAPH_ASSERT(cut_size == value);

    printf("value: %g\n", value);
    printf("cut:   "); print_vector_int(&cut);
    printf("\n");

    igraph_vector_int_destroy(&side);
    igraph_vector_int_destroy(&crossing);
    igraph_vector_int_destroy(&cut);
    igraph_vector_int_destroy(&partition2);
    igraph_vector_int_destroy(&partition);
}

/* TODO: The minimum cut of graphs with fewer than two vertices is a
 * convention that is subject to future revision, and is not documented.
 *
 * Graphs with fewer than two vertices: the null graph has minimum cut 0,
 * the singleton graph has no cut, so its minimum cut is infinite and its
 * vertex is in the first partition. Self-loops do not change this. */
void test_small(const igraph_t *graph) {
    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_real_t expected = vcount == 0 ? 0 : IGRAPH_INFINITY;
    igraph_vector_int_t partition, partition2, cut;
    igraph_real_t value;

    /* Fill the outputs, to check that they are overwritten. */
    igraph_vector_int_init_int(&partition, 2, 5, 6);
    igraph_vector_int_init_int(&partition2, 2, 5, 6);
    igraph_vector_int_init_int(&cut, 2, 5, 6);

    value = -1;
    igraph_mincut(graph, &value, &partition, &partition2, &cut, NULL);
    IGRAPH_ASSERT(value == expected);
    IGRAPH_ASSERT(igraph_vector_int_size(&partition) == vcount);
    if (vcount == 1) {
        IGRAPH_ASSERT(VECTOR(partition)[0] == 0);
    }
    IGRAPH_ASSERT(igraph_vector_int_empty(&partition2));
    IGRAPH_ASSERT(igraph_vector_int_empty(&cut));

    value = -1;
    igraph_mincut(graph, &value, NULL, NULL, NULL, NULL);
    IGRAPH_ASSERT(value == expected);
    value = -1;
    igraph_mincut_value(graph, &value, NULL);
    IGRAPH_ASSERT(value == expected);

    igraph_vector_int_destroy(&cut);
    igraph_vector_int_destroy(&partition2);
    igraph_vector_int_destroy(&partition);
}

int main(void) {
    igraph_t g;
    igraph_vector_t capacity;
    igraph_vector_int_t partition, partition2, cut;
    igraph_real_t value;

    printf("Undirected, two triangles joined by an edge:\n");
    igraph_small(&g, 6, IGRAPH_UNDIRECTED,
                 0,1, 1,2, 2,0, 3,4, 4,5, 5,3, 2,3,
                 -1);
    igraph_vector_init_real(&capacity, 7, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 1.5);
    test_mincut(&g, &capacity);
    igraph_vector_destroy(&capacity);
    igraph_destroy(&g);

    /* A zero-capacity cut ends the Stoer-Wagner algorithm early. */
    printf("Undirected path with a zero-capacity edge:\n");
    igraph_small(&g, 4, IGRAPH_UNDIRECTED, 0,1, 1,2, 2,3, -1);
    igraph_vector_init_real(&capacity, 3, 1.0, 0.0, 1.0);
    test_mincut(&g, &capacity);
    igraph_vector_destroy(&capacity);
    igraph_destroy(&g);

    /* Parallel edges add up, self-loops never contribute to a cut. */
    printf("Undirected multigraph with self-loops:\n");
    igraph_small(&g, 4, IGRAPH_UNDIRECTED,
                 0,1, 1,0, 1,2, 2,0, 0,2, 2,2, 2,3, 3,2, 3,3,
                 -1);
    igraph_vector_init_real(&capacity, 9, 1.0, 1.0, 1.0, 1.0, 1.0, 10.0, 1.0, 0.5, 10.0);
    test_mincut(&g, &capacity);
    igraph_destroy(&g);

    printf("Directed multigraph with self-loops:\n");
    igraph_small(&g, 4, IGRAPH_DIRECTED,
                 0,1, 1,0, 1,2, 2,0, 0,2, 2,2, 2,3, 3,2, 3,3,
                 -1);
    test_mincut(&g, &capacity);
    igraph_vector_destroy(&capacity);
    igraph_destroy(&g);

    printf("Directed, two cycles sharing vertices 0 and 3:\n");
    igraph_small(&g, 6, IGRAPH_DIRECTED,
                 0,1, 1,2, 2,3, 0,5, 5,4, 4,3, 3,0,
                 -1);
    igraph_vector_init_real(&capacity, 7, 3.0, 1.0, 2.0, 10.0, 2.0, 3.0, 2.0);
    test_mincut(&g, &capacity);
    igraph_vector_destroy(&capacity);
    igraph_destroy(&g);

    printf("Directed cycle:\n");
    igraph_small(&g, 3, IGRAPH_DIRECTED, 0,1, 1,2, 2,0, -1);
    igraph_vector_init_real(&capacity, 3, 5.0, 1.0, 5.0);
    test_mincut(&g, &capacity);

    igraph_destroy(&g);

    printf("Directed, unit capacities:\n");
    igraph_small(&g, 3, IGRAPH_DIRECTED,
                 0,1, 0,1, 1,0, 1,0, 1,2, 2,1, 2,1,
                 -1);
    test_mincut(&g, NULL);

    /* Invalid capacities must be reported in all code paths, including the
     * one for directed graphs that computes the partitions or the cut. */
    printf("Directed, capacity vector of wrong length.\n");
    igraph_vector_resize(&capacity, 2);

    igraph_vector_int_init(&partition, 0);
    igraph_vector_int_init(&partition2, 0);
    igraph_vector_int_init(&cut, 0);

    CHECK_ERROR(igraph_mincut(&g, &value, NULL, NULL, NULL, &capacity), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_mincut(&g, &value, &partition, &partition2, &cut, &capacity), IGRAPH_EINVAL);
    igraph_destroy(&g);

    printf("Undirected, capacity vector of wrong length.\n");
    igraph_small(&g, 3, IGRAPH_UNDIRECTED, 0,1, 1,2, 2,0, -1);
    CHECK_ERROR(igraph_mincut(&g, &value, NULL, NULL, NULL, &capacity), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_mincut(&g, &value, &partition, &partition2, &cut, &capacity), IGRAPH_EINVAL);
    igraph_destroy(&g);

    igraph_vector_int_destroy(&cut);
    igraph_vector_int_destroy(&partition2);
    igraph_vector_int_destroy(&partition);
    igraph_vector_destroy(&capacity);

    for (igraph_int_t directed = 0; directed < 2; directed++) {
        igraph_small(&g, 0, directed ? IGRAPH_DIRECTED : IGRAPH_UNDIRECTED, -1);
        test_small(&g);
        igraph_destroy(&g);

        igraph_small(&g, 1, directed ? IGRAPH_DIRECTED : IGRAPH_UNDIRECTED, -1);
        test_small(&g);
        igraph_destroy(&g);

        igraph_small(&g, 1, directed ? IGRAPH_DIRECTED : IGRAPH_UNDIRECTED, 0,0, -1);
        test_small(&g);
        igraph_destroy(&g);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
