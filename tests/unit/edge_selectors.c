/*
   igraph library.
   Copyright (C) 2021  The igraph development team <igraph@igraph.org>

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

void check(igraph_t *graph, igraph_es_t *es) {
    igraph_eit_t eit;
    igraph_int_t edge;
    IGRAPH_ASSERT(igraph_eit_create(graph, *es, &eit) == IGRAPH_SUCCESS);
    for (; !IGRAPH_EIT_END(eit); IGRAPH_EIT_NEXT(eit)) {
        edge = IGRAPH_EIT_GET(eit);
        printf("%" IGRAPH_PRId " %" IGRAPH_PRId "\n", IGRAPH_FROM(graph, edge), IGRAPH_TO(graph, edge));
    }
    igraph_eit_destroy(&eit);
}

/* Checks that the FROM and TO edge orders list each edge once, ordered by source or
 * target vertex, or by the smaller endpoint in undirected graphs. */
void check_edge_order(const igraph_t *graph, igraph_edgeorder_type_t order) {
    const igraph_int_t ecount = igraph_ecount(graph);
    igraph_int_t prev_vid = -1;
    igraph_vector_bool_t seen;
    igraph_eit_t eit;

    igraph_vector_bool_init(&seen, ecount);
    igraph_eit_create(graph, igraph_ess_all(order), &eit);
    IGRAPH_ASSERT(IGRAPH_EIT_SIZE(eit) == ecount);
    for (; !IGRAPH_EIT_END(eit); IGRAPH_EIT_NEXT(eit)) {
        const igraph_int_t eid = IGRAPH_EIT_GET(eit);
        const igraph_int_t from = IGRAPH_FROM(graph, eid), to = IGRAPH_TO(graph, eid);
        igraph_int_t vid;
        if (igraph_is_directed(graph)) {
            vid = order == IGRAPH_EDGEORDER_FROM ? from : to;
        } else {
            vid = from < to ? from : to;
        }
        IGRAPH_ASSERT(vid >= prev_vid);
        IGRAPH_ASSERT(!VECTOR(seen)[eid]);
        VECTOR(seen)[eid] = true;
        prev_vid = vid;
    }
    igraph_eit_destroy(&eit);
    igraph_vector_bool_destroy(&seen);
}

/* igraph_simplify() and igraph_simplify_and_colorize() rely on parallel edges being
 * consecutive in the FROM edge order. Check that they work when parallel edges are
 * not consecutive in the ID order. */
void check_simplify(igraph_bool_t directed) {
    igraph_t graph, simple;
    igraph_vector_int_t vertex_color, edge_color;

    igraph_vector_int_init(&vertex_color, 0);
    igraph_vector_int_init(&edge_color, 0);
    igraph_small(&graph, 3, directed, 0,1, 0,2, 0,1, -1);

    igraph_simplify_and_colorize(&graph, &simple, &vertex_color, &edge_color);
    IGRAPH_ASSERT(igraph_ecount(&simple) == 2);
    igraph_destroy(&simple);

    igraph_simplify(&graph, /* remove_multiple */ true, /* remove_loops */ true, NULL);
    IGRAPH_ASSERT(igraph_ecount(&graph) == 2);
    igraph_destroy(&graph);

    igraph_vector_int_destroy(&edge_color);
    igraph_vector_int_destroy(&vertex_color);
}

/* Functions that have a separate code path for igraph_es_is_all() must return their
 * results in the order of the selector. Compare with an explicit list of edge IDs. */
void check_all_edges_result_order(igraph_edgeorder_type_t order) {
    const igraph_es_t es = igraph_ess_all(order);
    igraph_t graph;
    igraph_vector_int_t eids;
    igraph_vector_t res, expected;
    igraph_strvector_t str;
    igraph_vector_bool_t boolean;

    IGRAPH_ASSERT(igraph_es_is_all(&es) == (order == IGRAPH_EDGEORDER_ID));

    igraph_small(&graph, 5, IGRAPH_DIRECTED, 3,4, 0,1, 2,3, 1,2, 4,2, -1);
    igraph_vector_int_init(&eids, 0);
    igraph_vector_init(&res, 0);
    igraph_vector_init(&expected, 0);
    igraph_strvector_init(&str, 0);
    igraph_vector_bool_init(&boolean, 0);

    igraph_es_as_vector(&graph, es, &eids);

    igraph_edge_betweenness(&graph, NULL, &res, es, IGRAPH_DIRECTED, false);
    igraph_edge_betweenness(&graph, NULL, &expected, igraph_ess_vector(&eids), IGRAPH_DIRECTED, false);
    IGRAPH_ASSERT(igraph_vector_all_almost_e(&res, &expected, 1e-10));

    igraph_edge_betweenness_subset(&graph, NULL, &res, igraph_vss_all(), igraph_vss_all(), es,
                                   IGRAPH_DIRECTED, false);
    IGRAPH_ASSERT(igraph_vector_all_almost_e(&res, &expected, 1e-10));

    /* The attribute values identify the edges. */
    for (igraph_int_t eid = 0; eid < igraph_ecount(&graph); eid++) {
        const char name[] = { (char) ('0' + eid), '\0' };
        SETEAN(&graph, "num", eid, eid);
        SETEAS(&graph, "str", eid, name);
        SETEAB(&graph, "bool", eid, eid < 2);
    }
    igraph_cattribute_EANV(&graph, "num", es, &res);
    igraph_cattribute_EASV(&graph, "str", es, &str);
    igraph_cattribute_EABV(&graph, "bool", es, &boolean);
    for (igraph_int_t i = 0; i < igraph_ecount(&graph); i++) {
        const igraph_int_t eid = VECTOR(eids)[i];
        IGRAPH_ASSERT(VECTOR(res)[i] == eid);
        IGRAPH_ASSERT(igraph_strvector_get(&str, i)[0] == '0' + eid);
        IGRAPH_ASSERT(VECTOR(boolean)[i] == (eid < 2));
    }

    igraph_vector_bool_destroy(&boolean);
    igraph_strvector_destroy(&str);
    igraph_vector_destroy(&expected);
    igraph_vector_destroy(&res);
    igraph_vector_int_destroy(&eids);
    igraph_destroy(&graph);
}

int main(void) {
    igraph_t g, g_no_vertices, g_no_edges;
    igraph_es_t es, es_copy;
    igraph_vector_int_t v, check_as_vector;
    igraph_eit_t eit;

    igraph_small(&g, 5, IGRAPH_DIRECTED, 0,1, 0,2, 1,1, 1,3, 2,0, 2,3, 3,4, -1);
    igraph_small(&g_no_vertices, 0, IGRAPH_UNDIRECTED, -1);
    igraph_small(&g_no_edges, 5, IGRAPH_UNDIRECTED, -1);

    printf("Checking es_vector:\n");
    igraph_vector_int_init_int(&v, 3, 2, 3, 4);
    igraph_es_vector(&es, &v);
    check(&g, &es);
    CHECK_ERROR(igraph_eit_create(&g_no_edges, es, &eit), IGRAPH_EINVEID);
    CHECK_ERROR(igraph_eit_create(&g_no_vertices, es, &eit), IGRAPH_EINVEID);

    printf("es_vector_copy\n");
    igraph_es_vector_copy(&es, &v);
    check(&g, &es);

    printf("es_copy\n");
    igraph_es_copy(&es_copy, &es);
    check(&g, &es);
    igraph_es_destroy(&es_copy);

    printf("es_as_vector\n");
    igraph_vector_int_clear(&v);
    igraph_es_as_vector(&g, es, &v);
    igraph_vector_int_print(&v);
    igraph_es_destroy(&es);
    igraph_vector_int_destroy(&v);

    printf("es_vector with negative entry should fail.\n");
    igraph_vector_int_init_int(&v, 3, -2, 3, 4);
    igraph_es_vector(&es, &v);
    CHECK_ERROR(igraph_eit_create(&g, es, &eit), IGRAPH_EINVEID);
    igraph_vector_int_destroy(&v);

    printf("Checking es_range:\n");
    igraph_es_range(&es, 2, 5);
    check(&g, &es);
    CHECK_ERROR(igraph_eit_create(&g_no_edges, es, &eit), IGRAPH_EINVEID);
    CHECK_ERROR(igraph_eit_create(&g_no_vertices, es, &eit), IGRAPH_EINVEID);

    printf("Checking eit_as_vector using seq:\n");
    igraph_eit_create(&g, es, &eit);
    igraph_vector_int_init_int(&check_as_vector, 0);
    igraph_eit_as_vector(&eit, &check_as_vector);
    igraph_vector_int_print(&check_as_vector);
    igraph_vector_int_destroy(&check_as_vector);

    printf("Checking ess_range using es_range parameters:\n");
    es = igraph_ess_range(2, 5);
    check(&g, &es);
    CHECK_ERROR(igraph_eit_create(&g_no_edges, es, &eit), IGRAPH_EINVEID);
    CHECK_ERROR(igraph_eit_create(&g_no_vertices, es, &eit), IGRAPH_EINVEID);

    printf("Checking whether ess_range accepts an empty range.\n");
    es = igraph_ess_range(2, 2);
    check(&g, &es);
    CHECK_ERROR(igraph_eit_create(&g_no_edges, es, &eit), IGRAPH_EINVEID);
    CHECK_ERROR(igraph_eit_create(&g_no_vertices, es, &eit), IGRAPH_EINVEID);

    printf("Checking es_path:\n");
    igraph_vector_int_init_int(&v, 3, 4, 3, 2);
    igraph_es_path(&es, &v, /*directed*/0);
    check(&g, &es);
    CHECK_ERROR(igraph_eit_create(&g_no_vertices, es, &eit), IGRAPH_EINVVID);
    CHECK_ERROR(igraph_eit_create(&g_no_edges, es, &eit), IGRAPH_EINVAL);
    igraph_es_destroy(&es);

    igraph_es_path(&es, &v, /*directed*/1);
    CHECK_ERROR(igraph_eit_create(&g, es, &eit), IGRAPH_EINVAL);
    igraph_vector_int_destroy(&v);
    igraph_es_destroy(&es);

    printf("es_path with negative entry should fail.\n");
    igraph_vector_int_init_int(&v, 3, -4, 3, 2);
    igraph_es_path(&es, &v, /*directed*/0);
    CHECK_ERROR(igraph_eit_create(&g, es, &eit), IGRAPH_EINVVID);

    printf("Checking es_type.\n");
    IGRAPH_ASSERT(igraph_es_type(&es) == IGRAPH_ES_PATH);
    igraph_es_destroy(&es);

    printf("Checking es_none.\n");
    igraph_es_none(&es);
    check(&g, &es);

    printf("es_pairs:\n");
    igraph_vector_int_destroy(&v);
    igraph_vector_int_init_int(&v, 4, 1,1, 2,0);
    igraph_es_pairs(&es, &v, IGRAPH_DIRECTED);
    check(&g, &es);
    igraph_es_destroy(&es);

    printf("es_pairs for nonexistent pair should fail.\n");
    igraph_vector_int_destroy(&v);
    igraph_vector_int_init_int(&v, 4, 6,1, 2,0);
    igraph_es_pairs(&es, &v, IGRAPH_DIRECTED);
    CHECK_ERROR(igraph_eit_create(&g, es, &eit), IGRAPH_EINVVID);
    igraph_es_destroy(&es);

    /* Single-edge selector with out-of-range edge ID should fail. */
    CHECK_ERROR(igraph_eit_create(&g, igraph_ess_1(-1), &eit), IGRAPH_EINVEID);
    CHECK_ERROR(igraph_eit_create(&g, igraph_ess_1(igraph_ecount(&g)), &eit), IGRAPH_EINVEID);
    CHECK_ERROR(igraph_eit_create(&g, igraph_ess_1(IGRAPH_INTEGER_MAX), &eit), IGRAPH_EINVEID);

    igraph_vector_int_destroy(&v);
    igraph_destroy(&g);
    igraph_destroy(&g_no_vertices);
    igraph_destroy(&g_no_edges);

    /* FROM and TO edge orders in random multigraphs with self-loops */
    igraph_rng_seed(igraph_rng_default(), 42);
    for (igraph_int_t i = 0; i < 100; i++) {
        const igraph_int_t vcount = RNG_INTEGER(1, 6);
        const igraph_int_t ecount = RNG_INTEGER(0, 12);
        igraph_erdos_renyi_game_gnm(&g, vcount, ecount,
                                    /* directed */ i % 2 == 0,
                                    IGRAPH_LOOPS_SW | IGRAPH_MULTI_SW, IGRAPH_EDGE_UNLABELED);
        check_edge_order(&g, IGRAPH_EDGEORDER_FROM);
        check_edge_order(&g, IGRAPH_EDGEORDER_TO);
        igraph_destroy(&g);
    }

    check_simplify(IGRAPH_DIRECTED);
    check_simplify(IGRAPH_UNDIRECTED);

    igraph_set_attribute_table(&igraph_cattribute_table);
    check_all_edges_result_order(IGRAPH_EDGEORDER_ID);
    check_all_edges_result_order(IGRAPH_EDGEORDER_FROM);
    check_all_edges_result_order(IGRAPH_EDGEORDER_TO);

    VERIFY_FINALLY_STACK();
    return 0;
}
