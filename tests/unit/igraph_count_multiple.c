
#include <igraph.h>

#include "test_utilities.h"

/* Checks that igraph_count_multiple_1() agrees with igraph_count_multiple(). */
void check_count_multiple_1(const igraph_t *graph, const igraph_vector_int_t *counts) {
    const igraph_int_t ecount = igraph_ecount(graph);
    for (igraph_int_t eid = 0; eid < ecount; eid++) {
        igraph_int_t count;
        igraph_count_multiple_1(graph, &count, eid);
        IGRAPH_ASSERT(count == VECTOR(*counts)[eid]);
    }
}

/* Checks the result of functions dealing with edge multiplicities against
 * a brute-force computation. */
void check_brute_force(const igraph_t *graph, igraph_es_t es) {
    const igraph_int_t ecount = igraph_ecount(graph);
    const igraph_bool_t directed = igraph_is_directed(graph);
    igraph_vector_int_t eids, counts;
    igraph_vector_bool_t multiple;

    igraph_vector_int_init(&eids, 0);
    igraph_vector_int_init(&counts, 0);
    igraph_vector_bool_init(&multiple, 0);

    igraph_es_as_vector(graph, es, &eids);
    igraph_count_multiple(graph, &counts, es);
    igraph_is_multiple(graph, &multiple, es);

    const igraph_int_t n = igraph_vector_int_size(&eids);
    IGRAPH_ASSERT(igraph_vector_int_size(&counts) == n);
    IGRAPH_ASSERT(igraph_vector_bool_size(&multiple) == n);

    for (igraph_int_t i = 0; i < n; i++) {
        const igraph_int_t eid = VECTOR(eids)[i];
        const igraph_int_t from = IGRAPH_FROM(graph, eid), to = IGRAPH_TO(graph, eid);
        igraph_int_t count = 0, count1;
        igraph_bool_t has_lower = false; /* is there a parallel edge with a lower ID? */
        for (igraph_int_t e = 0; e < ecount; e++) {
            const igraph_int_t from2 = IGRAPH_FROM(graph, e), to2 = IGRAPH_TO(graph, e);
            if ((from == from2 && to == to2) || (!directed && from == to2 && to == from2)) {
                count++;
                if (e < eid) {
                    has_lower = true;
                }
            }
        }
        igraph_count_multiple_1(graph, &count1, eid);
        IGRAPH_ASSERT(count1 == count);
        IGRAPH_ASSERT(VECTOR(counts)[i] == count);
        IGRAPH_ASSERT(VECTOR(multiple)[i] == has_lower);
    }

    igraph_vector_bool_destroy(&multiple);
    igraph_vector_int_destroy(&counts);
    igraph_vector_int_destroy(&eids);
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

    /* Random multigraphs with self-loops. Selecting all edges in ID order is handled
     * separately from other selectors. */
    igraph_rng_seed(igraph_rng_default(), 42);
    for (igraph_int_t i = 0; i < 100; i++) {
        const igraph_int_t vcount = RNG_INTEGER(1, 5);
        const igraph_int_t ecount = RNG_INTEGER(0, 12);
        igraph_erdos_renyi_game_gnm(&graph, vcount, ecount,
                                    /* directed */ i % 2 == 0,
                                    IGRAPH_LOOPS_SW | IGRAPH_MULTI_SW, IGRAPH_EDGE_UNLABELED);
        check_brute_force(&graph, igraph_ess_all(IGRAPH_EDGEORDER_ID));
        check_brute_force(&graph, igraph_ess_all(IGRAPH_EDGEORDER_TO));
        check_brute_force(&graph, igraph_ess_none());
        igraph_destroy(&graph);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
