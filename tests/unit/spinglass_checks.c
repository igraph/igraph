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

/* Brute-force computation of the objective function maximized by spinglass,
 * normalized by the total edge weight, from dense adjacency matrices. */
igraph_real_t objective(const igraph_t *graph, const igraph_vector_t *weights,
                               const igraph_vector_int_t *membership,
                               igraph_bool_t simple,
                               igraph_real_t gamma, igraph_real_t gamma_minus) {
    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);
    igraph_vector_t wpos, wneg;
    igraph_matrix_t A[2];
    igraph_real_t term[2], total[2];

    igraph_vector_init(&wpos, ecount);
    igraph_vector_init(&wneg, ecount);
    for (igraph_int_t i = 0; i < ecount; i++) {
        const igraph_real_t w = weights ? VECTOR(*weights)[i] : 1;
        if (w > 0) {
            VECTOR(wpos)[i] = w;
        } else {
            VECTOR(wneg)[i] = -w;
        }
    }

    for (igraph_int_t s = 0; s < 2; s++) {
        const igraph_real_t res = s == 0 ? gamma : gamma_minus;
        igraph_matrix_init(&A[s], 0, 0);
        igraph_get_adjacency(graph, &A[s], IGRAPH_GET_ADJACENCY_BOTH,
                             s == 0 ? &wpos : &wneg, IGRAPH_LOOPS_ONCE);
        total[s] = igraph_matrix_sum(&A[s]);
        term[s] = 0;
        for (igraph_int_t i = 0; i < vcount; i++) {
            for (igraph_int_t j = 0; j < vcount; j++) {
                if (VECTOR(*membership)[i] != VECTOR(*membership)[j]) {
                    continue;
                }
                if (simple) {
                    if (i != j) {
                        term[s] += MATRIX(A[s], i, j) - res * total[s] / vcount / (vcount - 1);
                    }
                } else {
                    igraph_real_t kout = 0, kin = 0;
                    for (igraph_int_t k = 0; k < vcount; k++) {
                        kout += MATRIX(A[s], i, k);
                        kin += MATRIX(A[s], k, j);
                    }
                    term[s] += MATRIX(A[s], i, j) - (total[s] > 0 ? res * kout * kin / total[s] : 0);
                }
            }
        }
        igraph_matrix_destroy(&A[s]);
    }

    igraph_vector_destroy(&wpos);
    igraph_vector_destroy(&wneg);

    return (term[0] - term[1]) / (total[0] + total[1]);
}

void run(const igraph_t *graph, const igraph_vector_t *weights,
                igraph_spincomm_update_t update_rule, igraph_spinglass_implementation_t implementation,
                igraph_real_t gamma, igraph_real_t gamma_minus,
                igraph_vector_int_t *membership, igraph_real_t *modularity) {
    igraph_rng_seed(igraph_rng_default(), 42);
    igraph_community_spinglass(graph, weights, modularity, NULL, membership, NULL,
                               10, false, 1.0, 0.05, 0.9,
                               update_rule, gamma, implementation, gamma_minus);
}

/* Checks that the reported value is the objective function for the returned
 * membership, and that it is also returned when membership is NULL. */
void check_objective(const igraph_t *graph, const igraph_vector_t *weights,
                            igraph_spincomm_update_t update_rule,
                            igraph_spinglass_implementation_t implementation,
                            igraph_real_t gamma, igraph_real_t gamma_minus) {
    igraph_vector_int_t membership;
    igraph_real_t q, q2;

    igraph_vector_int_init(&membership, 0);
    run(graph, weights, update_rule, implementation, gamma, gamma_minus, &membership, &q);
    IGRAPH_ASSERT(igraph_almost_equals(
                      q, objective(graph, weights, &membership,
                                   update_rule == IGRAPH_SPINCOMM_UPDATE_SIMPLE, gamma, gamma_minus),
                      1e-12));
    run(graph, weights, update_rule, implementation, gamma, gamma_minus, NULL, &q2);
    IGRAPH_ASSERT(q == q2);
    igraph_vector_int_destroy(&membership);
}

/* Maximum of the objective function over all partitions, enumerated as
 * restricted growth strings. Feasible only for very small graphs. */
igraph_real_t max_objective(const igraph_t *graph, const igraph_vector_t *weights,
                                   igraph_real_t gamma, igraph_real_t gamma_minus) {
    const igraph_int_t vcount = igraph_vcount(graph);
    igraph_vector_int_t membership, maxlabel;
    igraph_real_t best = -IGRAPH_INFINITY;

    igraph_vector_int_init(&membership, vcount);
    igraph_vector_int_init(&maxlabel, vcount); /* maxlabel[i] = max(membership[0..i]) */
    while (true) {
        const igraph_real_t q = objective(graph, weights, &membership, false, gamma, gamma_minus);
        if (q > best) {
            best = q;
        }
        /* Advance to the next restricted growth string. */
        igraph_int_t i = vcount - 1;
        while (i > 0 && VECTOR(membership)[i] > VECTOR(maxlabel)[i - 1]) {
            i--;
        }
        if (i == 0) {
            break;
        }
        VECTOR(membership)[i]++;
        VECTOR(maxlabel)[i] = VECTOR(maxlabel)[i - 1] > VECTOR(membership)[i] ?
                              VECTOR(maxlabel)[i - 1] : VECTOR(membership)[i];
        for (igraph_int_t j = i + 1; j < vcount; j++) {
            VECTOR(membership)[j] = 0;
            VECTOR(maxlabel)[j] = VECTOR(maxlabel)[i];
        }
    }

    igraph_vector_int_destroy(&maxlabel);
    igraph_vector_int_destroy(&membership);
    return best;
}

int main(void) {
    igraph_t graph, multigraph, digraph;
    igraph_vector_t weights, signed_weights, multiweights;
    igraph_vector_int_t edges, membership, membership2;
    igraph_real_t q, q2;
    igraph_real_t cohesion, adhesion, inner_links, outer_links;

    igraph_vector_int_init(&membership, 0);
    igraph_vector_int_init(&membership2, 0);

    igraph_famous(&graph, "Zachary");
    const igraph_int_t ecount = igraph_ecount(&graph);
    igraph_vector_init(&weights, ecount);
    igraph_vector_init(&signed_weights, ecount);
    for (igraph_int_t i = 0; i < ecount; i++) {
        VECTOR(weights)[i] = 1 + (i % 5) * 0.75;
        VECTOR(signed_weights)[i] = i % 7 == 3 ? -1.5 : VECTOR(weights)[i];
    }

    /* Reported value equals the objective function. */
    check_objective(&graph, NULL, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_IMP_ORIG, 1.0, 1.0);
    check_objective(&graph, &weights, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_IMP_ORIG, 0.8, 1.0);
    check_objective(&graph, &weights, IGRAPH_SPINCOMM_UPDATE_SIMPLE, IGRAPH_SPINCOMM_IMP_ORIG, 1.3, 1.0);
    check_objective(&graph, &weights, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_IMP_NEG, 0.8, 1.0);
    check_objective(&graph, &signed_weights, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_IMP_NEG, 1.2, 0.7);

    /* Directed graph with some reciprocal edges, and parallel edges of opposite sign. */
    igraph_vector_int_init(&edges, 0);
    igraph_get_edgelist(&graph, &edges, false);
    for (igraph_int_t i = 0; i < ecount; i += 2) {
        igraph_int_t tmp = VECTOR(edges)[2 * i];
        VECTOR(edges)[2 * i] = VECTOR(edges)[2 * i + 1];
        VECTOR(edges)[2 * i + 1] = tmp;
    }
    igraph_vector_t diweights;
    igraph_vector_init_copy(&diweights, &signed_weights);
    for (igraph_int_t i = 0; i < ecount; i += 3) {
        igraph_vector_int_push_back(&edges, VECTOR(edges)[2 * i + 1]);
        igraph_vector_int_push_back(&edges, VECTOR(edges)[2 * i]);
        igraph_vector_push_back(&diweights, 0.5);
    }
    igraph_vector_int_push_back(&edges, VECTOR(edges)[0]);
    igraph_vector_int_push_back(&edges, VECTOR(edges)[1]);
    igraph_vector_push_back(&diweights, -2.0);
    igraph_create(&digraph, &edges, igraph_vcount(&graph), IGRAPH_DIRECTED);
    check_objective(&digraph, NULL, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_IMP_NEG, 1.0, 1.0);
    check_objective(&digraph, &diweights, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_IMP_NEG, 1.1, 0.9);
    igraph_vector_destroy(&diweights);
    igraph_destroy(&digraph);

    /* Results do not depend on the scale of weights if temperatures are scaled the
     * same way. Scaling by a power of 2 is exact in floating point. */
    {
        const igraph_real_t scale = 1.0 / (1 << 20);
        igraph_vector_t scaled_weights;
        igraph_vector_init_copy(&scaled_weights, &signed_weights);
        igraph_vector_scale(&scaled_weights, scale);
        igraph_rng_seed(igraph_rng_default(), 42);
        igraph_community_spinglass(&graph, &signed_weights, &q, NULL, &membership, NULL,
                                   10, false, 1.0, 0.05, 0.9,
                                   IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, 1.0);
        igraph_rng_seed(igraph_rng_default(), 42);
        igraph_community_spinglass(&graph, &scaled_weights, &q2, NULL, &membership2, NULL,
                                   10, false, scale, 0.05 * scale, 0.9,
                                   IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, 1.0);
        IGRAPH_ASSERT(igraph_vector_int_all_e(&membership, &membership2));
        IGRAPH_ASSERT(igraph_almost_equals(q, q2, 1e-12));
        igraph_vector_destroy(&scaled_weights);
    }

    /* The starting temperature is raised as needed when weights are large. The maximum
     * modularity is 0.4198. When starting at a too low temperature, the result is often
     * much worse. */
    {
        igraph_vector_t large_weights;
        igraph_vector_init(&large_weights, ecount);
        igraph_vector_fill(&large_weights, 10000);
        igraph_rng_seed(igraph_rng_default(), 42);
        for (igraph_int_t i = 0; i < 5; i++) {
            igraph_community_spinglass(&graph, &large_weights, &q, NULL, NULL, NULL,
                                       10, false, 1.0, 0.01, 0.9,
                                       IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_ORIG, 1.0);
            IGRAPH_ASSERT(q > 0.4);
        }
        igraph_vector_destroy(&large_weights);
    }

    /* Finding the starting temperature used to run forever for a single edge with two spins. */
    {
        igraph_t g;
        igraph_small(&g, 2, IGRAPH_UNDIRECTED, 0, 1, -1);
        igraph_community_spinglass(&g, NULL, &q, NULL, &membership, NULL,
                                   2, false, 1.0, 0.01, 0.9,
                                   IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_ORIG, 1.0);
        IGRAPH_ASSERT(q == 0);
        IGRAPH_ASSERT(VECTOR(membership)[0] == VECTOR(membership)[1]);
        igraph_destroy(&g);
    }

    /* Parallel edges act as a single edge with the total weight. */
    /* Append copies of every third edge. Merged links are created at the position of
     * the first edge, so the result must be identical to that of the simple graph
     * with summed weights. */
    igraph_get_edgelist(&graph, &edges, false);
    igraph_vector_init_copy(&multiweights, &weights);
    igraph_vector_t summed_weights;
    igraph_vector_init_copy(&summed_weights, &weights);
    for (igraph_int_t i = 0; i < ecount; i += 3) {
        igraph_vector_int_push_back(&edges, VECTOR(edges)[2 * i + 1]);
        igraph_vector_int_push_back(&edges, VECTOR(edges)[2 * i]);
        igraph_vector_push_back(&multiweights, 2.0);
        VECTOR(summed_weights)[i] += 2.0;
    }
    igraph_create(&multigraph, &edges, igraph_vcount(&graph), IGRAPH_UNDIRECTED);
    {
        const igraph_spincomm_update_t rules[] = { IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_UPDATE_SIMPLE, IGRAPH_SPINCOMM_UPDATE_CONFIG };
        const igraph_spinglass_implementation_t impls[] = { IGRAPH_SPINCOMM_IMP_ORIG, IGRAPH_SPINCOMM_IMP_ORIG, IGRAPH_SPINCOMM_IMP_NEG };
        for (int i = 0; i < 3; i++) {
            run(&graph, &summed_weights, rules[i], impls[i], 1.0, 1.0, &membership, &q);
            run(&multigraph, &multiweights, rules[i], impls[i], 1.0, 1.0, &membership2, &q2);
            IGRAPH_ASSERT(igraph_vector_int_all_e(&membership, &membership2));
            IGRAPH_ASSERT(igraph_almost_equals(q, q2, 1e-12));
        }
    }

    /* Single-vertex community: merged links give the same result as summed weights. */
    {
        igraph_real_t coh2, adh2, in2, out2;
        igraph_community_spinglass_single(&graph, &summed_weights, 0, &membership,
                                          &cohesion, &adhesion, &inner_links, &outer_links,
                                          10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0);
        igraph_community_spinglass_single(&multigraph, &multiweights, 0, &membership2,
                                          &coh2, &adh2, &in2, &out2,
                                          10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0);
        igraph_vector_int_sort(&membership);
        igraph_vector_int_sort(&membership2);
        IGRAPH_ASSERT(igraph_vector_int_all_e(&membership, &membership2));
        IGRAPH_ASSERT(igraph_almost_equals(cohesion, coh2, 1e-12));
        IGRAPH_ASSERT(igraph_almost_equals(adhesion, adh2, 1e-12));
        IGRAPH_ASSERT(igraph_almost_equals(inner_links, in2, 1e-12));
        IGRAPH_ASSERT(igraph_almost_equals(outer_links, out2, 1e-12));
    }
    igraph_vector_destroy(&summed_weights);
    igraph_vector_destroy(&multiweights);
    igraph_destroy(&multigraph);

    /* Reciprocal edges are not dropped. */
    /* Two 5-cliques connected by a single edge, with all edges reciprocated. The
     * directed modularity equals the undirected modularity of the underlying graph. */
    {
        igraph_t g, dg;
        igraph_small(&g, 10, IGRAPH_UNDIRECTED,
                     0, 1, 0, 2, 0, 3, 0, 4, 1, 2, 1, 3, 1, 4, 2, 3, 2, 4, 3, 4,
                     5, 6, 5, 7, 5, 8, 5, 9, 6, 7, 6, 8, 6, 9, 7, 8, 7, 9, 8, 9, 0, 5, -1);
        igraph_copy(&dg, &g);
        igraph_to_directed(&dg, IGRAPH_TO_DIRECTED_MUTUAL);
        IGRAPH_ASSERT(igraph_ecount(&dg) == 2 * igraph_ecount(&g));
        run(&dg, NULL, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_IMP_NEG, 1.0, 1.0, &membership, &q);
        IGRAPH_ASSERT(igraph_vector_int_max(&membership) == 1);
        igraph_modularity(&g, &membership, NULL, 1.0, IGRAPH_UNDIRECTED, &q2);
        IGRAPH_ASSERT(igraph_almost_equals(q, q2, 1e-12));
        igraph_destroy(&dg);
        igraph_destroy(&g);
    }

    /* Single-vertex community: absolute values, and the vertex is always included. */
    {
        igraph_t g;
        igraph_small(&g, 10, IGRAPH_UNDIRECTED,
                     0, 1, 0, 2, 0, 3, 0, 4, 1, 2, 1, 3, 1, 4, 2, 3, 2, 4, 3, 4,
                     5, 6, 5, 7, 5, 8, 5, 9, 6, 7, 6, 8, 6, 9, 7, 8, 7, 9, 8, 9, 0, 5, -1);
        igraph_community_spinglass_single(&g, NULL, 2, &membership,
                                          &cohesion, &adhesion, &inner_links, &outer_links,
                                          10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0);
        igraph_vector_int_sort(&membership);
        IGRAPH_ASSERT(igraph_vector_int_size(&membership) == 5);
        for (igraph_int_t i = 0; i < 5; i++) {
            IGRAPH_ASSERT(VECTOR(membership)[i] == i);
        }
        /* K = 21, 2m = 42: cohesion = 10 - 21^2 / 84, adhesion = 1 - 21 * 21 / 42 */
        IGRAPH_ASSERT(inner_links == 10 && outer_links == 1);
        IGRAPH_ASSERT(cohesion == 4.75 && adhesion == -9.5);
        igraph_destroy(&g);

        /* The leaf of a star used to get an empty community. */
        igraph_star(&g, 6, IGRAPH_STAR_UNDIRECTED, 0);
        igraph_community_spinglass_single(&g, NULL, 3, &membership, NULL, NULL, NULL, NULL,
                                          10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0);
        IGRAPH_ASSERT(igraph_vector_int_contains(&membership, 3));
        igraph_destroy(&g);

        for (igraph_int_t v = 0; v < igraph_vcount(&graph); v++) {
            igraph_community_spinglass_single(&graph, NULL, v, &membership, NULL, NULL, NULL, NULL,
                                              10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 0.7);
            IGRAPH_ASSERT(igraph_vector_int_contains(&membership, v));
        }
    }

    /* Unsupported inputs are rejected. */
    {
        igraph_t g;

        /* Self-loops */
        igraph_copy(&g, &graph);
        igraph_add_edge(&g, 3, 3);
        CHECK_ERROR(igraph_community_spinglass(&g, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_ORIG, 1.0),
                    IGRAPH_EINVAL);
        CHECK_ERROR(igraph_community_spinglass(&g, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, 1.0),
                    IGRAPH_EINVAL);
        CHECK_ERROR(igraph_community_spinglass_single(&g, NULL, 0, &membership, NULL, NULL, NULL, NULL,
                                                      10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0),
                    IGRAPH_EINVAL);
        igraph_destroy(&g);

        /* Self-loop on a singleton graph, handled as a trivial case */
        igraph_small(&g, 1, IGRAPH_UNDIRECTED, 0, 0, -1);
        CHECK_ERROR(igraph_community_spinglass(&g, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_ORIG, 1.0),
                    IGRAPH_EINVAL);
        igraph_destroy(&g);

        /* Directed graphs with the original implementation and the single-vertex function */
        igraph_small(&g, 3, IGRAPH_DIRECTED, 0, 1, 1, 2, 2, 0, -1);
        CHECK_ERROR(igraph_community_spinglass(&g, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_ORIG, 1.0),
                    IGRAPH_UNIMPLEMENTED);
        CHECK_ERROR(igraph_community_spinglass_single(&g, NULL, 0, &membership, NULL, NULL, NULL, NULL,
                                                      10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0),
                    IGRAPH_UNIMPLEMENTED);
        igraph_destroy(&g);

        /* Simple update rule with the implementation for negative weights and the single-vertex function */
        CHECK_ERROR(igraph_community_spinglass(&graph, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_SIMPLE, 1.0, IGRAPH_SPINCOMM_IMP_NEG, 1.0),
                    IGRAPH_UNIMPLEMENTED);
        CHECK_ERROR(igraph_community_spinglass_single(&graph, NULL, 0, &membership, NULL, NULL, NULL, NULL,
                                                      10, IGRAPH_SPINCOMM_UPDATE_SIMPLE, 1.0),
                    IGRAPH_UNIMPLEMENTED);

        /* Negative weights with the single-vertex function */
        CHECK_ERROR(igraph_community_spinglass_single(&graph, &signed_weights, 0, &membership, NULL, NULL, NULL, NULL,
                                                      10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0),
                    IGRAPH_EINVAL);

        /* Zero temperature with the implementation for negative weights */
        CHECK_ERROR(igraph_community_spinglass(&graph, NULL, &q, NULL, NULL, NULL, 10, false, 0.0, 0.0, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, 1.0),
                    IGRAPH_UNIMPLEMENTED);

        /* Zero cooling factor, which is accepted only in zero temperature mode */
        CHECK_ERROR(igraph_community_spinglass(&graph, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.0,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_ORIG, 1.0),
                    IGRAPH_EINVAL);
        CHECK_ERROR(igraph_community_spinglass(&graph, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.0,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, 1.0),
                    IGRAPH_EINVAL);

        /* Infinite temperature */
        CHECK_ERROR(igraph_community_spinglass(&graph, NULL, &q, NULL, NULL, NULL, 10, false, IGRAPH_INFINITY, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_ORIG, 1.0),
                    IGRAPH_EINVAL);
        CHECK_ERROR(igraph_community_spinglass(&graph, NULL, &q, NULL, NULL, NULL, 10, false, IGRAPH_INFINITY, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, 1.0),
                    IGRAPH_EINVAL);

        /* Invalid resolution parameters */
        CHECK_ERROR(igraph_community_spinglass(&graph, &signed_weights, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, -1.0),
                    IGRAPH_EINVAL);
        CHECK_ERROR(igraph_community_spinglass(&graph, &signed_weights, NULL, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, IGRAPH_NAN),
                    IGRAPH_EINVAL);
        CHECK_ERROR(igraph_community_spinglass(&graph, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                               IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_INFINITY, IGRAPH_SPINCOMM_IMP_ORIG, 1.0),
                    IGRAPH_EINVAL);
        CHECK_ERROR(igraph_community_spinglass_single(&graph, NULL, 0, &membership, NULL, NULL, NULL, NULL,
                                                      10, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_INFINITY),
                    IGRAPH_EINVAL);

        /* Non-finite and all-zero weights */
        {
            igraph_vector_t w;
            igraph_vector_init(&w, ecount);
            for (int imp = 0; imp < 2; imp++) {
                const igraph_spinglass_implementation_t impl = imp ? IGRAPH_SPINCOMM_IMP_NEG : IGRAPH_SPINCOMM_IMP_ORIG;
                CHECK_ERROR(igraph_community_spinglass(&graph, &w, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                                       IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, impl, 1.0),
                            IGRAPH_EINVAL);
            }
            CHECK_ERROR(igraph_community_spinglass_single(&graph, &w, 0, &membership, NULL, NULL, NULL, NULL,
                                                          10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0),
                        IGRAPH_EINVAL);
            igraph_vector_fill(&w, 1);
            VECTOR(w)[5] = IGRAPH_NAN;
            for (int imp = 0; imp < 2; imp++) {
                const igraph_spinglass_implementation_t impl = imp ? IGRAPH_SPINCOMM_IMP_NEG : IGRAPH_SPINCOMM_IMP_ORIG;
                CHECK_ERROR(igraph_community_spinglass(&graph, &w, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                                       IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, impl, 1.0),
                            IGRAPH_EINVAL);
            }
            VECTOR(w)[5] = IGRAPH_INFINITY;
            CHECK_ERROR(igraph_community_spinglass_single(&graph, &w, 0, &membership, NULL, NULL, NULL, NULL,
                                                          10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0),
                        IGRAPH_EINVAL);
            igraph_vector_destroy(&w);
        }
    }

    /* The implementation for negative weights finds the optimum of a small
     * directed signed multigraph, with reciprocal edges and parallel edges of
     * the same and of opposite signs. The weights are chosen so that summing
     * the weights of parallel edges of opposite signs would give a different
     * optimal partition. */
    {
        igraph_t g;
        igraph_vector_t w;
        igraph_vector_int_t memb;
        igraph_real_t qmax;
        igraph_small(&g, 7, IGRAPH_DIRECTED,
                     0,1, 1,0, 1,2, 2,0, 0,2, 0,2,
                     3,4, 4,5, 5,6, 6,3, 3,5, 5,3, 4,6,
                     2,3, 2,3, 1,4, 6,0, 0,6,
                     -1);
        igraph_vector_init_real(&w, igraph_ecount(&g),
                                0.5, 1.0, 1.3, 1.0, 0.5, -1.4,
                                0.8, 0.4, 0.9, -0.1, -0.8, -0.6, 1.9,
                                2.0, -1.8, -0.2, 1.5, 1.4);
        igraph_vector_int_init(&memb, 0);

        qmax = max_objective(&g, &w, 1.0, 1.0);
        igraph_rng_seed(igraph_rng_default(), 42);
        igraph_community_spinglass(&g, &w, &q, NULL, &memb, NULL, 7, false, 1.0, 0.01, 0.99,
                                   IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, 1.0);
        IGRAPH_ASSERT(igraph_almost_equals(q, qmax, 1e-12));
        IGRAPH_ASSERT(igraph_almost_equals(q, objective(&g, &w, &memb, false, 1.0, 1.0), 1e-12));

        igraph_vector_int_destroy(&memb);
        igraph_vector_destroy(&w);
        igraph_destroy(&g);
    }

    /* Disconnected graphs: two copies of the karate club graph and an isolated vertex. */
    {
        igraph_t g;
        igraph_vector_t w, sw;
        const igraph_int_t iso = 2 * igraph_vcount(&graph);

        igraph_disjoint_union(&g, &graph, &graph);
        igraph_add_vertices(&g, 1, NULL);
        igraph_vector_init_copy(&w, &weights);
        igraph_vector_append(&w, &weights);
        igraph_vector_init_copy(&sw, &signed_weights);
        igraph_vector_append(&sw, &signed_weights);

        check_objective(&g, NULL, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_IMP_ORIG, 1.0, 1.0);
        check_objective(&g, &w, IGRAPH_SPINCOMM_UPDATE_SIMPLE, IGRAPH_SPINCOMM_IMP_ORIG, 1.3, 1.0);
        check_objective(&g, &sw, IGRAPH_SPINCOMM_UPDATE_CONFIG, IGRAPH_SPINCOMM_IMP_NEG, 1.2, 0.7);

        /* The community of a vertex does not extend beyond its connected component. */
        igraph_community_spinglass_single(&g, &w, 0, &membership, NULL, NULL, NULL, NULL,
                                          10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0);
        for (igraph_int_t i = 0; i < igraph_vector_int_size(&membership); i++) {
            IGRAPH_ASSERT(VECTOR(membership)[i] < igraph_vcount(&graph));
        }
        igraph_community_spinglass_single(&g, &w, iso, &membership, NULL, NULL, NULL, NULL,
                                          10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0);
        IGRAPH_ASSERT(igraph_vector_int_size(&membership) == 1 && VECTOR(membership)[0] == iso);

        igraph_vector_destroy(&sw);
        igraph_vector_destroy(&w);
        igraph_destroy(&g);
    }

    /* Graphs with at least two vertices but no edges are rejected. */
    {
        igraph_t g;
        igraph_empty(&g, 3, IGRAPH_UNDIRECTED);
        for (int imp = 0; imp < 2; imp++) {
            const igraph_spinglass_implementation_t impl = imp ? IGRAPH_SPINCOMM_IMP_NEG : IGRAPH_SPINCOMM_IMP_ORIG;
            CHECK_ERROR(igraph_community_spinglass(&g, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                                   IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, impl, 1.0),
                        IGRAPH_EINVAL);
        }
        CHECK_ERROR(igraph_community_spinglass_single(&g, NULL, 0, &membership, NULL, NULL, NULL, NULL,
                                                      10, IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0),
                    IGRAPH_EINVAL);
        igraph_destroy(&g);
    }

    /* Trivial cases, with membership = NULL. */
    for (igraph_int_t n = 0; n < 2; n++) {
        igraph_t g;
        igraph_empty(&g, n, IGRAPH_UNDIRECTED);
        igraph_community_spinglass(&g, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                   IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_ORIG, 1.0);
        IGRAPH_ASSERT(isnan(q));
        igraph_community_spinglass(&g, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                   IGRAPH_SPINCOMM_UPDATE_SIMPLE, 1.0, IGRAPH_SPINCOMM_IMP_ORIG, 1.0);
        IGRAPH_ASSERT(isnan(q));
        igraph_community_spinglass(&g, NULL, &q, NULL, NULL, NULL, 10, false, 1.0, 0.01, 0.99,
                                   IGRAPH_SPINCOMM_UPDATE_CONFIG, 1.0, IGRAPH_SPINCOMM_IMP_NEG, 1.0);
        IGRAPH_ASSERT(isnan(q));
        igraph_destroy(&g);
    }

    igraph_vector_int_destroy(&edges);
    igraph_vector_destroy(&signed_weights);
    igraph_vector_destroy(&weights);
    igraph_vector_int_destroy(&membership2);
    igraph_vector_int_destroy(&membership);
    igraph_destroy(&graph);

    VERIFY_FINALLY_STACK();
    return 0;
}
