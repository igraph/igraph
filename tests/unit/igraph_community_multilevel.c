/*
   igraph library.
   Copyright (C) 2027  The igraph development team <igraph@igraph.org>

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

/* Eight 4-cliques, connected into four pairs, with the pairs arranged in a ring.
 * The weights are chosen so that there are no ties between possible moves that
 * could affect the result. It is the same for any random seed: the cliques on the
 * first level and the pairs of cliques on the second one. */
void test_two_levels(void) {
    const igraph_int_t clique_count = 8, clique_size = 4;
    igraph_t graph;
    igraph_vector_int_t edges, membership;
    igraph_matrix_int_t memberships;
    igraph_vector_t weights, modularity;

    igraph_vector_int_init(&edges, 0);
    igraph_vector_init(&weights, 0);

    for (igraph_int_t c = 0; c < clique_count; c++) {
        const igraph_int_t first = c * clique_size;
        for (igraph_int_t i = 0; i < clique_size; i++) {
            for (igraph_int_t j = i + 1; j < clique_size; j++) {
                igraph_vector_int_push_back(&edges, first + i);
                igraph_vector_int_push_back(&edges, first + j);
                igraph_vector_push_back(&weights, 2);
            }
        }
        if (c % 2 == 0) {
            /* Connect each vertex to its counterpart in the other clique of the pair. */
            for (igraph_int_t i = 0; i < clique_size; i++) {
                igraph_vector_int_push_back(&edges, first + i);
                igraph_vector_int_push_back(&edges, first + clique_size + i);
                igraph_vector_push_back(&weights, 1);
            }
        } else {
            /* Connect to the next pair with a single edge. */
            igraph_vector_int_push_back(&edges, first);
            igraph_vector_int_push_back(&edges, (first + clique_size) % (clique_count * clique_size));
            igraph_vector_push_back(&weights, 1);
        }
    }

    igraph_create(&graph, &edges, clique_count * clique_size, IGRAPH_UNDIRECTED);
    igraph_vector_int_init(&membership, 0);
    igraph_matrix_int_init(&memberships, 0, 0);
    igraph_vector_init(&modularity, 0);

    /* The algorithm is randomized, so run it several times. */
    for (igraph_int_t run = 0; run < 10; run++) {
        igraph_community_multilevel(&graph, &weights, 1, &membership, &memberships, &modularity);

        IGRAPH_ASSERT(igraph_vector_size(&modularity) == 2);
        IGRAPH_ASSERT(igraph_matrix_int_nrow(&memberships) == 2);
        for (igraph_int_t v = 0; v < igraph_vcount(&graph); v++) {
            IGRAPH_ASSERT(MATRIX(memberships, 0, v) == v / clique_size);
            IGRAPH_ASSERT(MATRIX(memberships, 1, v) == v / (2 * clique_size));
            IGRAPH_ASSERT(VECTOR(membership)[v] == v / (2 * clique_size));
        }
    }

    /* With zero resolution, merging connected communities always increases the modularity. */
    igraph_community_multilevel(&graph, &weights, 0, &membership, NULL, NULL);
    IGRAPH_ASSERT(igraph_vector_int_min(&membership) == igraph_vector_int_max(&membership));

    igraph_vector_destroy(&modularity);
    igraph_matrix_int_destroy(&memberships);
    igraph_vector_int_destroy(&membership);
    igraph_destroy(&graph);
    igraph_vector_destroy(&weights);
    igraph_vector_int_destroy(&edges);
}

/* Checks that the outputs are consistent with each other and with igraph_modularity().
 * This must hold for any result, so it does not depend on the random seed. */
void check_consistency(const igraph_t *graph, const igraph_vector_t *weights, igraph_real_t resolution) {
    igraph_vector_int_t membership, level_membership;
    igraph_matrix_int_t memberships;
    igraph_vector_t modularity;

    igraph_vector_int_init(&membership, 0);
    igraph_vector_int_init(&level_membership, 0);
    igraph_matrix_int_init(&memberships, 0, 0);
    igraph_vector_init(&modularity, 0);

    igraph_community_multilevel(graph, weights, resolution, &membership, &memberships, &modularity);

    const igraph_int_t level_count = igraph_matrix_int_nrow(&memberships);
    IGRAPH_ASSERT(level_count > 0);
    IGRAPH_ASSERT(igraph_vector_size(&modularity) == level_count);

    for (igraph_int_t level = 0; level < level_count; level++) {
        igraph_real_t expected;
        igraph_matrix_int_get_row(&memberships, &level_membership, level);
        igraph_modularity(graph, &level_membership, weights, resolution, IGRAPH_UNDIRECTED, &expected);
        IGRAPH_ASSERT(igraph_almost_equals(VECTOR(modularity)[level], expected, 1e-10));
        if (level > 0) {
            IGRAPH_ASSERT(VECTOR(modularity)[level] >= VECTOR(modularity)[level - 1]);
        }
    }

    /* The final result is that of the last level. */
    IGRAPH_ASSERT(igraph_vector_int_all_e(&membership, &level_membership));

    igraph_vector_destroy(&modularity);
    igraph_matrix_int_destroy(&memberships);
    igraph_vector_int_destroy(&level_membership);
    igraph_vector_int_destroy(&membership);
}

void test_consistency(void) {
    igraph_t graph;
    igraph_vector_t weights;

    /* Random multigraph with self-loops */
    igraph_erdos_renyi_game_gnm(&graph, 50, 150, IGRAPH_UNDIRECTED,
                                IGRAPH_LOOPS_SW | IGRAPH_MULTI_SW, IGRAPH_EDGE_UNLABELED);

    const igraph_int_t ecount = igraph_ecount(&graph);
    igraph_vector_init(&weights, ecount);
    for (igraph_int_t i = 0; i < ecount; i++) {
        VECTOR(weights)[i] = RNG_UNIF(0, 10);
    }

    check_consistency(&graph, NULL, 1);
    check_consistency(&graph, NULL, 0.5);
    check_consistency(&graph, &weights, 1);
    check_consistency(&graph, &weights, 1.5);

    igraph_vector_destroy(&weights);
    igraph_destroy(&graph);
}

void test_errors(void) {
    igraph_t graph;
    igraph_vector_t weights;
    igraph_vector_int_t membership;

    igraph_vector_int_init(&membership, 0);

    igraph_ring(&graph, 4, IGRAPH_DIRECTED, /* mutual= */ false, /* circular= */ true);
    CHECK_ERROR(igraph_community_multilevel(&graph, NULL, 1, &membership, NULL, NULL), IGRAPH_UNIMPLEMENTED);
    igraph_destroy(&graph);

    igraph_ring(&graph, 4, IGRAPH_UNDIRECTED, /* mutual= */ false, /* circular= */ true);

    /* Negative resolution */
    CHECK_ERROR(igraph_community_multilevel(&graph, NULL, -1, &membership, NULL, NULL), IGRAPH_EINVAL);

    /* Wrong weight vector length */
    igraph_vector_init(&weights, 3);
    igraph_vector_fill(&weights, 1);
    CHECK_ERROR(igraph_community_multilevel(&graph, &weights, 1, &membership, NULL, NULL), IGRAPH_EINVAL);

    /* Negative weight */
    igraph_vector_push_back(&weights, -1);
    CHECK_ERROR(igraph_community_multilevel(&graph, &weights, 1, &membership, NULL, NULL), IGRAPH_EINVAL);

    /* NaN weight */
    VECTOR(weights)[3] = IGRAPH_NAN;
    CHECK_ERROR(igraph_community_multilevel(&graph, &weights, 1, &membership, NULL, NULL), IGRAPH_EINVAL);

    igraph_vector_destroy(&weights);
    igraph_destroy(&graph);
    igraph_vector_int_destroy(&membership);
}

int main(void) {
    igraph_setup();

    /* The algorithm is randomized. Set a seed to get reproducible results. */
    igraph_rng_seed(igraph_rng_default(), 137);

    test_two_levels();
    test_consistency();
    test_errors();

    VERIFY_FINALLY_STACK();

    return 0;
}
