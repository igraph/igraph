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
#include <math.h>
#include "test_utilities.h"

void set_options_fast(igraph_layout_drl_options_t *options) {
    options->edge_cut = 4.0/5.0;

    options->init_iterations   = 10;
    options->init_temperature  = 2000;
    options->init_attraction   = 10;
    options->init_damping_mult = 1.0;

    options->liquid_iterations   = 10;
    options->liquid_temperature  = 2000;
    options->liquid_attraction   = 10;
    options->liquid_damping_mult = 1.0;

    options->expansion_iterations   = 10;
    options->expansion_temperature  = 2000;
    options->expansion_attraction   = 2;
    options->expansion_damping_mult = 1.0;

    options->cooldown_iterations   = 10;
    options->cooldown_temperature  = 2000;
    options->cooldown_attraction   = 1;
    options->cooldown_damping_mult = .1;

    options->crunch_iterations   = 10;
    options->crunch_temperature  = 250;
    options->crunch_attraction   = 1;
    options->crunch_damping_mult = 0.25;

    options->simmer_iterations   = 10;
    options->simmer_temperature  = 250;
    options->simmer_attraction   = .5;
    options->simmer_damping_mult = 1;
}

void check_and_destroy(igraph_matrix_t *result, igraph_real_t half_size) {
    igraph_real_t min, max;
    igraph_matrix_minmax(result, &min, &max);
    IGRAPH_ASSERT(min >= -half_size);
    IGRAPH_ASSERT(max <= half_size);
    igraph_matrix_destroy(result);
}

igraph_real_t distance(const igraph_matrix_t *coords, igraph_int_t u, igraph_int_t v) {
    return hypot(MATRIX(*coords, u, 0) - MATRIX(*coords, v, 0),
                 MATRIX(*coords, u, 1) - MATRIX(*coords, v, 1));
}

igraph_real_t min_vertex_distance(const igraph_matrix_t *coords) {
    const igraph_int_t vcount = igraph_matrix_nrow(coords);
    igraph_real_t min = IGRAPH_INFINITY;
    for (igraph_int_t u = 0; u < vcount; u++) {
        for (igraph_int_t v = 0; v < u; v++) {
            min = fmin(min, distance(coords, u, v));
        }
    }
    return min;
}

igraph_real_t max_edge_length(const igraph_t *graph, const igraph_matrix_t *coords) {
    const igraph_int_t ecount = igraph_ecount(graph);
    igraph_real_t max = 0;
    for (igraph_int_t e = 0; e < ecount; e++) {
        max = fmax(max, distance(coords, IGRAPH_FROM(graph, e), IGRAPH_TO(graph, e)));
    }
    return max;
}

int main(void) {
    igraph_t g;
    igraph_matrix_t result;
    igraph_vector_int_t dims;
    igraph_layout_drl_options_t options;
    int i;
    igraph_real_t *damping_muls[6] = {&options.init_damping_mult, &options.liquid_damping_mult, &options.expansion_damping_mult, &options.cooldown_damping_mult, &options.crunch_damping_mult, &options.simmer_damping_mult};

    igraph_rng_seed(igraph_rng_default(), 42);

    igraph_layout_drl_options_init(&options, IGRAPH_LAYOUT_DRL_DEFAULT);

    printf("The Zachary karate club.\n");
    igraph_famous(&g, "zachary");
    igraph_matrix_init(&result, 0, 0);
    IGRAPH_ASSERT(igraph_layout_drl(&g, &result, /*use_seed*/ 0, &options,
                  /*weights*/ NULL) == IGRAPH_SUCCESS);
    check_and_destroy(&result, 50);

    VERIFY_FINALLY_STACK();

    set_options_fast(&options);
    printf("Negative damping.\n");
    igraph_matrix_init(&result, 0, 0);
    for (i = 0; i < 6; i++) {
        *damping_muls[i] *= -1.0;
        CHECK_ERROR(igraph_layout_drl(&g, &result, /*use_seed*/ 0, &options,
                    /*weights*/ NULL), IGRAPH_EINVAL);
        *damping_muls[i] *= -1.0;
    }
    igraph_matrix_destroy(&result);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();

    printf("Square lattice.\n");
    /* The layout must be regular, without vertices that are very close to each other. */
    igraph_layout_drl_options_init(&options, IGRAPH_LAYOUT_DRL_DEFAULT);
    igraph_vector_int_init_int(&dims, 2, 6, 6);
    igraph_square_lattice(&g, &dims, 1, IGRAPH_UNDIRECTED, /*mutual*/ false, /*circular*/ NULL);
    igraph_matrix_init(&result, 0, 0);
    igraph_layout_drl(&g, &result, /*use_seed*/ false, &options, /*weights*/ NULL);
    IGRAPH_ASSERT(max_edge_length(&g, &result) < 2.7 * min_vertex_distance(&result));
    igraph_matrix_destroy(&result);
    igraph_vector_int_destroy(&dims);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();

    printf("Starting position outside the layout area.\n");
    igraph_empty(&g, 1, IGRAPH_UNDIRECTED);
    igraph_matrix_init(&result, 1, 2);
    MATRIX(result, 0, 0) = 2010;
    MATRIX(result, 0, 1) = 2010;
    CHECK_ERROR(igraph_layout_drl(&g, &result, /*use_seed*/ true, &options, /*weights*/ NULL), IGRAPH_EINVAL);

    /* Wrong matrix size */
    igraph_matrix_resize(&result, 2, 1);
    igraph_matrix_null(&result);
    CHECK_ERROR(igraph_layout_drl(&g, &result, /*use_seed*/ true, &options, /*weights*/ NULL), IGRAPH_EINVAL);
    igraph_matrix_destroy(&result);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();
    return 0;
}
