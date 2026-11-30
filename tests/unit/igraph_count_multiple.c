
#include <igraph.h>

#include "test_utilities.h"

/* Checks that igraph_count_multiple_1() agrees with igraph_count_multiple(). */
static void check_count_multiple_1(const igraph_t *graph, const igraph_vector_int_t *counts) {
    const igraph_int_t ecount = igraph_ecount(graph);
    for (igraph_int_t eid = 0; eid < ecount; eid++) {
        igraph_int_t count;
        igraph_count_multiple_1(graph, &count, eid);
        IGRAPH_ASSERT(count == VECTOR(*counts)[eid]);
    }
}

int main(void) {
    igraph_t graph;
    igraph_vector_int_t counts;
    igraph_int_t count;

    igraph_vector_int_init(&counts, 0);

    /* undirected case */
    igraph_small(&graph, 2, IGRAPH_UNDIRECTED,
                 0,1, 0,1, 0,1, 0,0, 1,1, 1,1,
                 -1);

    igraph_count_multiple(&graph, &counts, igraph_ess_all(IGRAPH_EDGEORDER_ID));
    print_vector_int(&counts);
    check_count_multiple_1(&graph, &counts);

    igraph_destroy(&graph);

    /* directed case */
    igraph_small(&graph, 2, IGRAPH_DIRECTED,
                 0,1, 0,1, 0,1, 0,0, 1,1, 1,1,
                 -1);

    igraph_count_multiple(&graph, &counts, igraph_ess_all(IGRAPH_EDGEORDER_ID));
    print_vector_int(&counts);
    check_count_multiple_1(&graph, &counts);

    /* invalid edge ID */
    CHECK_ERROR(igraph_count_multiple_1(&graph, &count, -1), IGRAPH_EINVEID);
    CHECK_ERROR(igraph_count_multiple_1(&graph, &count, 6), IGRAPH_EINVEID);

    igraph_destroy(&graph);

    igraph_vector_int_destroy(&counts);

    VERIFY_FINALLY_STACK();

    return 0;
}
