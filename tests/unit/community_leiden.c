/*
   igraph library.
   Copyright (C) 2020-2025  The igraph development team <igraph@igraph.org>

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

#define TOL (1e-15)

void run_leiden_CPM(const igraph_t *graph, const igraph_vector_t *edge_weights, const igraph_real_t resolution) {

    igraph_vector_int_t membership;
    igraph_int_t nb_clusters = igraph_vcount(graph);
    igraph_real_t quality, quality2;

    /* Initialize with singleton partition. */
    igraph_vector_int_init(&membership, igraph_vcount(graph));

    /* Use same seed as for the simplified interface below, to ensure the same result. */
    igraph_rng_seed(igraph_rng_default(), 123);
    igraph_community_leiden(graph,
                            edge_weights, NULL, NULL,
                            resolution, 0.01, false, 2, &membership,
                            &nb_clusters,
                            &quality);

    /* Handle negative zeros. */
    if (fabs(quality) < TOL) quality = 0.0;

    printf("Leiden found %" IGRAPH_PRId " clusters using CPM (resolution parameter=%.2f), quality is %.5f.\n", nb_clusters, resolution, quality);

    printf("Membership: ");
    igraph_vector_int_print(&membership);
    printf("\n");

    quality2 = quality;

    /* Use same seed as for the generic interface above, to ensure the same result. */
    igraph_rng_seed(igraph_rng_default(), 123);
    igraph_community_leiden_simple(graph,
                                   edge_weights,
                                   IGRAPH_LEIDEN_OBJECTIVE_CPM,
                                   resolution, 0.01, false, 2, &membership,
                                   NULL,
                                   &quality);
    if (fabs(quality) < TOL) quality = 0.0;
    IGRAPH_ASSERT((isnan(quality) && isnan(quality2)) ||
                  igraph_almost_equals(quality, quality2, TOL));

    igraph_vector_int_destroy(&membership);
}

void run_leiden_modularity(igraph_t *graph, igraph_vector_t *edge_weights) {

    const igraph_bool_t directed = igraph_is_directed(graph);
    igraph_vector_int_t membership;
    igraph_vector_t out_strength, in_strength;
    igraph_int_t nb_clusters = igraph_vcount(graph);
    igraph_real_t quality, quality2;
    const igraph_real_t directed_multiplier = directed ? 1.0 : 2.0;
    igraph_real_t m;

    igraph_vector_init(&out_strength, igraph_vcount(graph));
    igraph_strength(graph, &out_strength, igraph_vss_all(), IGRAPH_OUT, IGRAPH_LOOPS, edge_weights);

    if (directed) {
        igraph_vector_init(&in_strength, igraph_vcount(graph));
        igraph_strength(graph, &in_strength, igraph_vss_all(), IGRAPH_IN, IGRAPH_LOOPS, edge_weights);
    }

    m = edge_weights ? igraph_vector_sum(edge_weights) : igraph_ecount(graph);

    /* Initialize with singleton partition. */
    igraph_vector_int_init(&membership, igraph_vcount(graph));

    /* Use same seed as for the simplified interface below, to ensure the same result. */
    igraph_rng_seed(igraph_rng_default(), 123);
    igraph_community_leiden(graph,
                            edge_weights, &out_strength, directed ? &in_strength : NULL,
                            1.0 / (directed_multiplier * m), 0.01, false, 2, &membership, &nb_clusters,
                            &quality);

    igraph_modularity(graph, &membership, edge_weights, 1.0, IGRAPH_DIRECTED, &quality2);
    if (isnan(quality)) {
        printf("Leiden found %" IGRAPH_PRId " clusters using modularity, %s, quality is nan.\n", nb_clusters, directed ? "directed" : "undirected");
        IGRAPH_ASSERT(isnan(quality2));
    } else {
        /* It is necessary to not only use igraph_almost_equals(), but also check
         * if the values are both very close to zero due to roundoff errors. */

        if (fabs(quality) < TOL) quality = 0.0;
        if (fabs(quality2) < TOL) quality2 = 0.0;

        printf("Leiden found %" IGRAPH_PRId " clusters using modularity, %s, quality is %.5f.\n", nb_clusters, directed ? "directed" : "undirected", quality);
        IGRAPH_ASSERT(igraph_almost_equals(quality, quality2, TOL));
    }

    printf("Membership: ");
    igraph_vector_int_print(&membership);
    printf("\n");

    /* Use same seed as for the generic interface above, to ensure the same result. */
    igraph_rng_seed(igraph_rng_default(), 123);
    igraph_community_leiden_simple(graph,
                                   edge_weights,
                                   IGRAPH_LEIDEN_OBJECTIVE_MODULARITY,
                                   1.0, 0.01, false, 2, &membership, NULL, &quality);
    if (fabs(quality) < TOL) quality = 0.0;
    IGRAPH_ASSERT((isnan(quality) && isnan(quality2)) ||
                  igraph_almost_equals(quality, quality2, TOL));

    igraph_vector_int_destroy(&membership);
    if (directed) igraph_vector_destroy(&in_strength);
    igraph_vector_destroy(&out_strength);
}

/* Every cluster found by Leiden must be connected. */
static void check_clusters_connected(const igraph_t *graph, const igraph_vector_int_t *membership,
                                     igraph_int_t nb_clusters) {
    igraph_vector_int_t members;
    const igraph_int_t vcount = igraph_vcount(graph);
    igraph_vector_int_init(&members, 0);
    for (igraph_int_t c = 0; c < nb_clusters; c++) {
        igraph_t cluster;
        igraph_bool_t connected;
        igraph_vector_int_clear(&members);
        for (igraph_int_t v = 0; v < vcount; v++) {
            if (VECTOR(*membership)[v] == c) {
                igraph_vector_int_push_back(&members, v);
            }
        }
        igraph_induced_subgraph(graph, &cluster, igraph_vss_vector(&members), IGRAPH_SUBGRAPH_AUTO);
        igraph_is_connected(&cluster, &connected, IGRAPH_WEAK);
        IGRAPH_ASSERT(connected);
        igraph_destroy(&cluster);
    }
    igraph_vector_int_destroy(&members);
}

/* On this instance, local moving on the last aggregation level of an
 * iteration moves vertices. Those moves used to be lost: the result then put
 * the unconnected pairs {1, 9} and {2, 3} into one cluster for any number of
 * iterations, and n_iterations = -1 never returned. */
static void test_last_level_moves_are_kept(void) {
    const igraph_int_t edges_array[] = { 9, 1, 3, 2, 8, 6 };
    const igraph_real_t weights_array[] = { 1.7255847013682128, 1.2353514434357051, 0.7294595456799059 };
    const igraph_int_t start[] = { 9, 0, 0, 9, 0, 8, 8, 4, 10, 1, 10 };
    const igraph_vector_int_t edges = igraph_vector_int_view(edges_array, 6);
    const igraph_vector_t weights = igraph_vector_view(weights_array, 3);
    const igraph_int_t budgets[] = { 1, -1 };
    igraph_t graph;
    igraph_vector_int_t membership;
    igraph_int_t nb_clusters;

    igraph_create(&graph, &edges, 11, IGRAPH_UNDIRECTED);
    for (int i = 0; i < 2; i++) {
        igraph_vector_int_init_array(&membership, start, 11);
        igraph_rng_seed(igraph_rng_default(), 1556328619);
        igraph_community_leiden_simple(&graph, &weights, IGRAPH_LEIDEN_OBJECTIVE_ER,
                                       1.1080495237576375, 0.01, true, budgets[i],
                                       &membership, &nb_clusters, NULL);
        check_clusters_connected(&graph, &membership, nb_clusters);
        igraph_vector_int_destroy(&membership);
    }
    igraph_destroy(&graph);
}

/* Refinement must not count a vertex's self-loop as an edge to the rest of
 * its cluster when the vertex joins a refined cluster: the singleton start
 * excludes loops, and counting them on a join made the well-connectedness
 * test too permissive. With the loop counted, vertex 4 ended in the cluster
 * of 2 and 5 (quality 0.279); without it, 1 and 4 form a cluster (0.296). */
static void test_refinement_ignores_self_loops(void) {
    const igraph_int_t edges_array[] = { 3,0, 5,0, 4,1, 5,1, 3,2, 4,2, 5,2, 5,5 };
    const igraph_real_t weights_array[] = { 1.398878, 0.822456, 1.153986, 0.262828,
                                            1.156521, 1.496157, 1.238841, 2.039798 };
    const igraph_int_t expected[] = { 0, 1, 2, 0, 1, 2 };
    const igraph_vector_int_t edges = igraph_vector_int_view(edges_array, 16);
    const igraph_vector_t weights = igraph_vector_view(weights_array, 8);
    igraph_t graph;
    igraph_vector_int_t membership;
    igraph_int_t nb_clusters;

    igraph_create(&graph, &edges, 6, IGRAPH_UNDIRECTED);
    igraph_vector_int_init(&membership, 6);
    igraph_rng_seed(igraph_rng_default(), 12671);
    igraph_community_leiden(&graph, &weights, NULL, NULL, 0.5, 0.01, false, 1,
                            &membership, &nb_clusters, NULL);
    IGRAPH_ASSERT(nb_clusters == 3);
    for (igraph_int_t i = 0; i < 6; i++) {
        IGRAPH_ASSERT(VECTOR(membership)[i] == expected[i]);
    }
    igraph_vector_int_destroy(&membership);
    igraph_destroy(&graph);
}

/* Refinement must not count the external edge weight of a singleton twice
 * when its vertex is considered for a move but stays. Vertex 1 stays, after
 * which 0 joins it; the recorded weight from {0, 1} to the rest of the cluster
 * was then 3.49 instead of 1.98, allowing vertex 2 to join although
 * 1.98 < 2.0 fails the well-connectedness test. With the weight counted
 * twice, all vertices ended in one cluster; without it, {0, 1} and {2, 3}
 * form separate clusters. */
static void test_refinement_singleton_stays(void) {
    const igraph_int_t edges_array[] = { 0,1, 0,2, 1,2, 0,3, 1,3, 2,3 };
    const igraph_real_t weights_array[] = { 0.52, 0.51, 0.51, 0.48, 0.48, 0.55 };
    const igraph_int_t expected[] = { 0, 0, 1, 1 };
    const igraph_vector_int_t edges = igraph_vector_int_view(edges_array, 12);
    const igraph_vector_t weights = igraph_vector_view(weights_array, 6);
    igraph_t graph;
    igraph_vector_int_t membership;
    igraph_int_t nb_clusters;

    igraph_create(&graph, &edges, 4, IGRAPH_UNDIRECTED);
    igraph_vector_int_init(&membership, 4);
    igraph_rng_seed(igraph_rng_default(), 891);
    igraph_community_leiden(&graph, &weights, NULL, NULL, 0.5, 0.01, true, 1,
                            &membership, &nb_clusters, NULL);
    IGRAPH_ASSERT(nb_clusters == 2);
    for (igraph_int_t i = 0; i < 4; i++) {
        IGRAPH_ASSERT(VECTOR(membership)[i] == expected[i]);
    }
    igraph_vector_int_destroy(&membership);
    igraph_destroy(&graph);
}

/* The ER objective must work without weights, treating every edge as having
 * weight 1. Running with unit weights and with NULL weights from the same seed
 * must give the same result. */
static void test_er_unweighted(void) {
    igraph_t graph;
    igraph_vector_t weights;
    igraph_vector_int_t membership, membership_weighted;
    igraph_real_t quality, quality_weighted;

    igraph_small(&graph, 6, IGRAPH_UNDIRECTED,
                 0, 1, 1, 2, 2, 0, 3, 4, 4, 5, 5, 3, 0, 3, -1);
    igraph_vector_init(&weights, igraph_ecount(&graph));
    igraph_vector_fill(&weights, 1);
    igraph_vector_int_init(&membership, 0);
    igraph_vector_int_init(&membership_weighted, 0);

    igraph_rng_seed(igraph_rng_default(), 42);
    igraph_community_leiden_simple(&graph, NULL, IGRAPH_LEIDEN_OBJECTIVE_ER,
                                   1.0, 0.01, false, -1, &membership, NULL, &quality);
    igraph_rng_seed(igraph_rng_default(), 42);
    igraph_community_leiden_simple(&graph, &weights, IGRAPH_LEIDEN_OBJECTIVE_ER,
                                   1.0, 0.01, false, -1, &membership_weighted, NULL, &quality_weighted);

    IGRAPH_ASSERT(igraph_vector_int_all_e(&membership, &membership_weighted));
    IGRAPH_ASSERT(quality == quality_weighted);

    igraph_vector_int_destroy(&membership_weighted);
    igraph_vector_int_destroy(&membership);
    igraph_vector_destroy(&weights);
    igraph_destroy(&graph);
}

/* Two 5-cliques sharing vertex 4, with weight w on the edges incident to the
 * shared vertex. Moving vertex 4 to either clique is exactly tied, but rounding
 * errors made one move look better. With n_iterations < 0, this could make
 * vertex 4 move back and forth between the two cliques forever. */
static void test_tied_moves_converge(void) {
    igraph_t graph;
    igraph_vector_t weights;
    igraph_vector_int_t membership;
    const igraph_real_t shared_weights[] = { 0.4, 1.3 };

    igraph_small(&graph, 9, IGRAPH_UNDIRECTED,
                 0, 1, 0, 2, 0, 3, 0, 4, 1, 2, 1, 3, 1, 4, 2, 3, 2, 4, 3, 4,
                 4, 5, 4, 6, 4, 7, 4, 8, 5, 6, 5, 7, 5, 8, 6, 7, 6, 8, 7, 8, -1);
    const igraph_int_t ecount = igraph_ecount(&graph);
    igraph_vector_init(&weights, ecount);
    igraph_vector_int_init(&membership, 0);

    for (size_t k = 0; k < sizeof(shared_weights) / sizeof(shared_weights[0]); k++) {
        for (igraph_int_t e = 0; e < ecount; e++) {
            const igraph_bool_t incident = IGRAPH_FROM(&graph, e) == 4 || IGRAPH_TO(&graph, e) == 4;
            VECTOR(weights)[e] = incident ? shared_weights[k] : 1.0;
        }
        for (igraph_int_t seed = 0; seed < 10; seed++) {
            igraph_int_t cluster_count;
            igraph_rng_seed(igraph_rng_default(), seed);
            igraph_community_leiden_simple(&graph, &weights, IGRAPH_LEIDEN_OBJECTIVE_MODULARITY,
                                           1.0, 0.01, false, -1, &membership, &cluster_count, NULL);
            IGRAPH_ASSERT(cluster_count == 2);
            IGRAPH_ASSERT(VECTOR(membership)[0] != VECTOR(membership)[8]);
            for (igraph_int_t v = 1; v < 4; v++) {
                IGRAPH_ASSERT(VECTOR(membership)[v] == VECTOR(membership)[0]);
                IGRAPH_ASSERT(VECTOR(membership)[8 - v] == VECTOR(membership)[8]);
            }
        }
    }

    igraph_vector_int_destroy(&membership);
    igraph_vector_destroy(&weights);
    igraph_destroy(&graph);
}

int main(void) {
    igraph_t graph;
    igraph_vector_t weights;

    igraph_vector_init(&weights, 0);

    /* Set default seed to get reproducible results */
    igraph_rng_seed(igraph_rng_default(), 0);

    /* Simple unweighted graph */
    igraph_small(&graph, 10, IGRAPH_UNDIRECTED,
                 0, 1, 0, 2, 0, 3, 0, 4, 1, 2, 1, 3, 1, 4, 2, 3, 2, 4, 3, 4,
                 5, 6, 5, 7, 5, 8, 5, 9, 6, 7, 6, 8, 6, 9, 7, 8, 7, 9, 8, 9,
                 0, 5, -1);
    run_leiden_modularity(&graph, NULL);

    /* Same simple graph, with uniform edge weights */
    igraph_vector_resize(&weights, igraph_ecount(&graph));
    igraph_vector_fill(&weights, 2);
    run_leiden_modularity(&graph, &weights);

    /* Same simple graph, but directed with reciprocal edges */
    igraph_to_directed(&graph, IGRAPH_TO_DIRECTED_MUTUAL);
    run_leiden_modularity(&graph, NULL);

    igraph_destroy(&graph);

    /* Tiny directed graph; optimal community structure is different if
     * ignoring edge directions. */
    igraph_small(&graph, 4, IGRAPH_DIRECTED, 0, 2, 0, 3, 1, 2, 3, 1, 3, 2, -1);
    run_leiden_modularity(&graph, NULL);
    igraph_to_undirected(&graph, IGRAPH_TO_UNDIRECTED_EACH, NULL);
    run_leiden_modularity(&graph, NULL);
    igraph_destroy(&graph);

    /* Larger directed graph; optimal community structure is different if
     * ignoring edge directions. */
    igraph_small(
        &graph, 10, IGRAPH_DIRECTED,
        0, 3, 0, 4, 1, 0, 1, 4, 2, 1, 3, 0, 3, 2, 4, 0, 4, 3, 4, 7, 5, 0, 5,
        1, 5, 3, 5, 6, 5, 8, 5, 9, 7, 0, 8, 2, 8, 3, 9, 1, 9, 3, 9, 8,
        -1);
    run_leiden_modularity(&graph, NULL);
    igraph_to_undirected(&graph, IGRAPH_TO_UNDIRECTED_EACH, NULL);
    run_leiden_modularity(&graph, NULL);
    igraph_destroy(&graph);

    /* Simple nonuniform weighted graph, with and without weights */
    igraph_small(&graph, 6, IGRAPH_UNDIRECTED,
                 0, 1, 1, 2, 2, 3, 2, 4, 2, 5, 3, 4, 3, 5, 4, 5, -1);
    igraph_vector_resize(&weights, 8);
    igraph_vector_fill(&weights, 1);
    VECTOR(weights)[0] = 10;
    VECTOR(weights)[1] = 10;
    run_leiden_modularity(&graph, NULL);
    run_leiden_modularity(&graph, &weights);
    igraph_destroy(&graph);

    /* Zachary Karate club */
    igraph_small(&graph, 0, IGRAPH_UNDIRECTED,
                 0,  1,  0,  2,  0,  3,  0,  4,  0,  5,
                 0,  6,  0,  7,  0,  8,  0, 10,  0, 11,
                 0, 12,  0, 13,  0, 17,  0, 19,  0, 21,
                 0, 31,  1,  2,  1,  3,  1,  7,  1, 13,
                 1, 17,  1, 19,  1, 21,  1, 30,  2,  3,
                 2,  7,  2,  8,  2,  9,  2, 13,  2, 27,
                 2, 28,  2, 32,  3,  7,  3, 12,  3, 13,
                 4,  6,  4, 10,  5,  6,  5, 10,  5, 16,
                 6, 16,  8, 30,  8, 32,  8, 33,  9, 33,
                 13, 33, 14, 32, 14, 33, 15, 32, 15, 33,
                 18, 32, 18, 33, 19, 33, 20, 32, 20, 33,
                 22, 32, 22, 33, 23, 25, 23, 27, 23, 29,
                 23, 32, 23, 33, 24, 25, 24, 27, 24, 31,
                 25, 31, 26, 29, 26, 33, 27, 33, 28, 31,
                 28, 33, 29, 32, 29, 33, 30, 32, 30, 33,
                 31, 32, 31, 33, 32, 33,
                 -1);
    run_leiden_modularity(&graph, NULL);
    run_leiden_CPM(&graph, NULL, 0.06);
    igraph_destroy(&graph);

    /* Simple disconnected graph with isolates */
    igraph_small(&graph, 9, IGRAPH_UNDIRECTED,
                 0,  1,  0,  2,  0,  3,  1,  2,  1,  3,  2,  3,
                 4,  5,  4,  6,  4,  7,  5,  6,  5,  7,  6,  7,
                 -1);
    run_leiden_modularity(&graph, NULL);
    igraph_destroy(&graph);

    /* Disjoint union of two rings */
    igraph_small(&graph, 20, IGRAPH_UNDIRECTED,
                 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 0, 9,
                 10, 11, 11, 12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 10, 19, -1);
    run_leiden_modularity(&graph, NULL);
    run_leiden_CPM(&graph, NULL, 0.05);
    igraph_destroy(&graph);

    /* Completely empty graph */
    igraph_small(&graph, 10, IGRAPH_UNDIRECTED, -1);
    run_leiden_modularity(&graph, NULL);
    igraph_destroy(&graph);


    /* Set default seed to get reproducible results */
    igraph_rng_seed(igraph_rng_default(), 0);

    /* Ring graph without loop edges */
    igraph_small(&graph, 6, IGRAPH_UNDIRECTED,
                 0,1, 1,2, 2,3, 3,4, 4,5, 5,0, -1);
    run_leiden_CPM(&graph, NULL, 0.4);
    igraph_destroy(&graph);

    /* Set default seed to get reproducible results */
    igraph_rng_seed(igraph_rng_default(), 0);

    /* Ring graph with loop edges */
    igraph_small(&graph, 6, IGRAPH_UNDIRECTED,
                 0,1, 1,2, 2,3, 3,4, 4,5, 5,0,
                 0,0, 1,1, 2,2, 3,3, 4,4, 5,5,
                 -1);
    run_leiden_CPM(&graph, NULL, 0.4);
    igraph_destroy(&graph);

    /* Regression test -- graph with two vertices and two edges */
    igraph_small(&graph, 2, IGRAPH_UNDIRECTED, 0, 0, 1, 1, -1);
    run_leiden_modularity(&graph, NULL);
    igraph_destroy(&graph);

    /* The next two tests need an empty weight vector. */
    igraph_vector_clear(&weights);

    /* Null graph */
    igraph_empty(&graph, 0, IGRAPH_UNDIRECTED);
    run_leiden_modularity(&graph, &weights);
    igraph_destroy(&graph);

    /* Edgeless graph */
    igraph_empty(&graph, 5, IGRAPH_UNDIRECTED);
    run_leiden_modularity(&graph, &weights);
    igraph_destroy(&graph);

    /* Check that the input is validated properly. */

    /* Small test graph. */
    igraph_small(&graph, 4, IGRAPH_UNDIRECTED,
                 0,1, 1,2, 2,0, 0,3, 3,3,
                 -1);
    igraph_vector_range(&weights, 1, igraph_ecount(&graph) + 1);

    /* Omitting membership should raise no error. */
    igraph_community_leiden_simple(&graph, &weights, IGRAPH_LEIDEN_OBJECTIVE_MODULARITY,
                                   1.0, 0.01, false, 1, NULL, NULL, NULL);

    /* Negative weight. */
    VECTOR(weights)[0] = -1;
    CHECK_ERROR(igraph_community_leiden_simple(&graph, &weights, IGRAPH_LEIDEN_OBJECTIVE_MODULARITY,
                                               1.0, 0.01, false, 1, NULL, NULL, NULL), IGRAPH_EINVAL);
    CHECK_ERROR(igraph_community_leiden_simple(&graph, &weights, IGRAPH_LEIDEN_OBJECTIVE_ER,
                                               1.0, 0.01, false, 1, NULL, NULL, NULL), IGRAPH_EINVAL);

    /* NaN weight. */
    VECTOR(weights)[0] = IGRAPH_NAN;
    CHECK_ERROR(igraph_community_leiden_simple(&graph, &weights, IGRAPH_LEIDEN_OBJECTIVE_CPM,
                                               1.0, 0.01, false, 1, NULL, NULL, NULL), IGRAPH_EINVAL);

    /* Invalid weight vector length. */
    igraph_vector_range(&weights, 1, igraph_ecount(&graph) + 2);
    CHECK_ERROR(igraph_community_leiden_simple(&graph, &weights, IGRAPH_LEIDEN_OBJECTIVE_MODULARITY,
                                               1.0, 0.01, false, 1, NULL, NULL, NULL), IGRAPH_EINVAL);

    igraph_destroy(&graph);

    igraph_vector_destroy(&weights);

    test_last_level_moves_are_kept();
    test_refinement_ignores_self_loops();
    test_refinement_singleton_stays();
    test_er_unweighted();
    test_tied_moves_converge();

    VERIFY_FINALLY_STACK();

    return 0;
}
