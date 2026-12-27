/*
   igraph library.
   Copyright (C) 2022  The igraph development team <igraph@igraph.org>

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
#include <math.h>
#include "test_utilities.h"

void check_and_destroy(igraph_matrix_t *result, igraph_real_t half_size) {
    igraph_real_t min, max;
    igraph_matrix_minmax(result, &min, &max);
    IGRAPH_ASSERT(min >= -half_size);
    IGRAPH_ASSERT(max <= half_size);
    igraph_matrix_destroy(result);
}

igraph_real_t distance(const igraph_matrix_t *coords, igraph_int_t u, igraph_int_t v) {
    return hypot(hypot(MATRIX(*coords, u, 0) - MATRIX(*coords, v, 0),
                       MATRIX(*coords, u, 1) - MATRIX(*coords, v, 1)),
                 MATRIX(*coords, u, 2) - MATRIX(*coords, v, 2));
}

igraph_real_t mean_vertex_distance(const igraph_matrix_t *coords) {
    const igraph_int_t vcount = igraph_matrix_nrow(coords);
    igraph_real_t sum = 0;
    for (igraph_int_t u = 0; u < vcount; u++) {
        for (igraph_int_t v = 0; v < u; v++) {
            sum += distance(coords, u, v);
        }
    }
    return sum / (vcount * (vcount - 1) / 2.0);
}

igraph_real_t mean_edge_length(const igraph_t *graph, const igraph_matrix_t *coords) {
    const igraph_int_t ecount = igraph_ecount(graph);
    igraph_real_t sum = 0;
    for (igraph_int_t e = 0; e < ecount; e++) {
        sum += distance(coords, IGRAPH_FROM(graph, e), IGRAPH_TO(graph, e));
    }
    return sum / ecount;
}

int main(void) {
    igraph_t g, g2;
    igraph_matrix_t result;
    igraph_layout_drl_options_t options;
    int i;
    igraph_real_t *damping_muls[6] = {&options.init_damping_mult, &options.liquid_damping_mult, &options.expansion_damping_mult, &options.cooldown_damping_mult, &options.crunch_damping_mult, &options.simmer_damping_mult};

    igraph_rng_seed(igraph_rng_default(), 42);

    igraph_layout_drl_options_init(&options, IGRAPH_LAYOUT_DRL_REFINE);

    printf("The Zachary karate club.\n");
    igraph_famous(&g, "zachary");
    igraph_matrix_init(&result, 0, 0);
    igraph_layout_drl_3d(&g, &result, /*use_seed*/ 0, &options,
                  /*weights*/ NULL);
    check_and_destroy(&result, 50);

    VERIFY_FINALLY_STACK();

    printf("Path with an isolated vertex.\n");
    /* Isolated vertices used to get uninitialized coordinates. */
    igraph_small(&g2, 4, IGRAPH_UNDIRECTED, 0,1, 1,2, -1);
    igraph_matrix_init(&result, 0, 0);
    igraph_layout_drl_3d(&g2, &result, /*use_seed*/ false, &options,
                  /*weights*/ NULL);
    IGRAPH_ASSERT(igraph_matrix_nrow(&result) == 4);
    IGRAPH_ASSERT(igraph_matrix_ncol(&result) == 3);
    const igraph_int_t element_count = igraph_matrix_size(&result);
    for (igraph_int_t j = 0; j < element_count; j++) {
        IGRAPH_ASSERT(isfinite(VECTOR(result.data)[j]));
    }
    check_and_destroy(&result, 50);
    igraph_destroy(&g2);

    VERIFY_FINALLY_STACK();

    igraph_layout_drl_options_init(&options, IGRAPH_LAYOUT_DRL_FINAL);
    printf("Negative damping.\n");
    igraph_matrix_init(&result, 0, 0);
    for (i = 0; i < 6; i++) {
        *damping_muls[i] = -1.0;
        CHECK_ERROR(igraph_layout_drl_3d(&g, &result, /*use_seed*/ 0, &options,
                    /*weights*/ NULL), IGRAPH_EINVAL);
        *damping_muls[i] = 1.0;
    }
    igraph_matrix_destroy(&result);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();

    printf("Ring graph.\n");
    /* A ring must be laid out as an open loop, not as a tangled ball,
     * so the typical distance must be much larger than the edge length. */
    igraph_layout_drl_options_init(&options, IGRAPH_LAYOUT_DRL_DEFAULT);
    /* Use few iterations to keep the test fast. */
    options.liquid_iterations = options.expansion_iterations = options.cooldown_iterations = 20;
    options.crunch_iterations = options.simmer_iterations = 10;
    igraph_ring(&g, 20, IGRAPH_UNDIRECTED, /*mutual*/ false, /*circular*/ true);
    igraph_matrix_init(&result, 0, 0);
    igraph_layout_drl_3d(&g, &result, /*use_seed*/ false, &options, /*weights*/ NULL);
    IGRAPH_ASSERT(mean_vertex_distance(&result) > 2.5 * mean_edge_length(&g, &result));
    igraph_matrix_destroy(&result);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();

    printf("Starting position outside the layout area.\n");
    igraph_empty(&g, 1, IGRAPH_UNDIRECTED);
    igraph_matrix_init(&result, 1, 3);
    MATRIX(result, 0, 0) = 110;
    MATRIX(result, 0, 1) = 110;
    MATRIX(result, 0, 2) = 110;
    CHECK_ERROR(igraph_layout_drl_3d(&g, &result, /*use_seed*/ true, &options, /*weights*/ NULL), IGRAPH_EINVAL);

    /* Wrong matrix size */
    igraph_matrix_resize(&result, 3, 1);
    igraph_matrix_null(&result);
    CHECK_ERROR(igraph_layout_drl_3d(&g, &result, /*use_seed*/ true, &options, /*weights*/ NULL), IGRAPH_EINVAL);
    igraph_matrix_destroy(&result);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();
    return 0;
}
