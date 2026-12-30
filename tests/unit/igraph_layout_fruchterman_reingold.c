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

void make_box(int vertices, float half_size, igraph_vector_t *bounds) {
    for (int i = 0; i < 4; i++) {
        igraph_vector_init(&bounds[i], vertices);
    }
    igraph_vector_fill(&bounds[0], -half_size);
    igraph_vector_fill(&bounds[1], half_size);
    igraph_vector_fill(&bounds[2], -half_size);
    igraph_vector_fill(&bounds[3], half_size);
}

void destroy_bounds(igraph_vector_t *bounds) {
    for (int i = 0; i < 4; i++) {
        igraph_vector_destroy(&bounds[i]);
    }
}

void check_and_destroy(igraph_matrix_t *result, igraph_real_t half_size) {
    igraph_real_t min, max;
    igraph_matrix_minmax(result, &min, &max);
    IGRAPH_ASSERT(min >= -half_size);
    IGRAPH_ASSERT(max <= half_size);
    igraph_matrix_destroy(result);
}

int main(void) {
    igraph_t g;
    igraph_matrix_t result;
    igraph_vector_t bounds[4];
    igraph_vector_t weights;
    igraph_real_t seed[20] = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, -0.1, -0.2, -0.3, -0.4, -0.5, -0.6, -0.7, -0.8, -0.9, -1.0};

    igraph_rng_seed(igraph_rng_default(), 42);

    printf("Null graph.\n");
    igraph_small(&g, 0, 0, -1);
    igraph_matrix_init(&result, 0, 0);
    IGRAPH_ASSERT(igraph_layout_fruchterman_reingold(&g, &result, /*use_seed*/ 0,
                  /*niter*/ 100, /*start_temp*/ 1.0, IGRAPH_LAYOUT_NOGRID,
                  /*weight*/ NULL, /*minx*/ NULL, /*maxx*/ NULL, /*miny*/ NULL,
                  /*maxy*/ NULL) == IGRAPH_SUCCESS);
    print_matrix(&result);
    igraph_matrix_destroy(&result);
    igraph_destroy(&g);

    printf("Singleton graph in a box.\n");
    igraph_small(&g, 1, 0, -1);
    igraph_matrix_init(&result, 0, 0);
    make_box(1, 1.0, bounds);
    IGRAPH_ASSERT(igraph_layout_fruchterman_reingold(&g, &result, /*use_seed*/ 0,
                  /*niter*/ 100, /*start_temp*/ 1.0, IGRAPH_LAYOUT_NOGRID,
                  /*weights*/ NULL, &bounds[0], &bounds[1], &bounds[2], &bounds[3]) == IGRAPH_SUCCESS);
    check_and_destroy(&result, 1.0);
    igraph_destroy(&g);
    destroy_bounds(bounds);

    printf("A few tests with a disconnected graph of 10 vertices with loops in a box from -1 to 1.\n");
    igraph_small(&g, 10, 0, 0,1, 1,2, 2,0, 5,6, 6,7, 7,6, 7,7, 8,8, -1);
    igraph_vector_init(&weights, 8);
    igraph_vector_fill(&weights, 100);
    make_box(10, 1.0, bounds);
    printf("Without weights, grid or bounds.\n");
    igraph_matrix_init(&result, 0, 0);
    IGRAPH_ASSERT(igraph_layout_fruchterman_reingold(&g, &result, /*use_seed*/ 0,
                  /*niter*/ 100, /*start_temp*/ 10.0, IGRAPH_LAYOUT_NOGRID,
                  /*weight*/ NULL, /*minx*/ NULL, /*maxx*/ NULL, /*miny*/ NULL,
                  /*maxy*/ NULL) == IGRAPH_SUCCESS);
    check_and_destroy(&result, 50.0);

    printf("With weights and no grid.\n");
    igraph_matrix_init(&result, 0, 0);
    IGRAPH_ASSERT(igraph_layout_fruchterman_reingold(&g, &result, /*use_seed*/ 0,
                  /*niter*/ 100, /*start_temp*/ 1.0, IGRAPH_LAYOUT_NOGRID,
                  /*weight*/ NULL, /*minx*/ NULL, /*maxx*/ NULL, /*miny*/ NULL,
                  /*maxy*/ NULL) == IGRAPH_SUCCESS);
    check_and_destroy(&result, 50.0);

    printf("With weights and grid and high temperature.\n");
    igraph_matrix_init(&result, 0, 0);
    IGRAPH_ASSERT(igraph_layout_fruchterman_reingold(&g, &result, /*use_seed*/ 0,
                  /*niter*/ 10, /*start_temp*/ 1e10, IGRAPH_LAYOUT_GRID,
                  &weights, &bounds[0], &bounds[1], &bounds[2], &bounds[3]) == IGRAPH_SUCCESS);
    check_and_destroy(&result, 1.0);

    printf("With weights and grid and high temperature and seed.\n");
    matrix_init_real_row_major(&result, 10, 2, seed);
    IGRAPH_ASSERT(igraph_layout_fruchterman_reingold(&g, &result, /*use_seed*/ 1,
                  /*niter*/ 10, /*start_temp*/ 1e10, IGRAPH_LAYOUT_GRID,
                  &weights, &bounds[0], &bounds[1], &bounds[2], &bounds[3]) == IGRAPH_SUCCESS);
    check_and_destroy(&result, 1.0);
    igraph_destroy(&g);

    printf("Full graph of 5 vertices, seed and no iterations:\n");
    igraph_full(&g, 5, 0, 0);
    matrix_init_real_row_major(&result, 5, 2, seed);
    IGRAPH_ASSERT(igraph_layout_fruchterman_reingold(&g, &result, /*use_seed*/ 1,
                  /*niter*/ 0, /*start_temp*/ 100, IGRAPH_LAYOUT_GRID,
                  /*weight*/ NULL, /*minx*/ NULL, /*maxx*/ NULL, /*miny*/ NULL,
                  /*maxy*/ NULL) == IGRAPH_SUCCESS);
    print_matrix(&result);
    igraph_matrix_destroy(&result);
    igraph_destroy(&g);
    destroy_bounds(bounds);
    igraph_vector_destroy(&weights);

    /* With the grid variant, no two vertices should end up in almost the same position. */
    igraph_vector_int_t dimvector;
    igraph_vector_int_init_int(&dimvector, 2, 20, 20);
    igraph_square_lattice(&g, &dimvector, 1, IGRAPH_UNDIRECTED, /*mutual*/ false, /*periodic*/ NULL);
    igraph_matrix_init(&result, 0, 0);
    igraph_layout_fruchterman_reingold(&g, &result, /*use_seed*/ false,
                  /*niter*/ 200, /*start_temp*/ 2, IGRAPH_LAYOUT_GRID,
                  /*weight*/ NULL, /*minx*/ NULL, /*maxx*/ NULL, /*miny*/ NULL,
                  /*maxy*/ NULL);
    const igraph_int_t vcount = igraph_vcount(&g);
    for (igraph_int_t i = 0; i < vcount; i++) {
        for (igraph_int_t j = i + 1; j < vcount; j++) {
            IGRAPH_ASSERT(hypot(MATRIX(result, i, 0) - MATRIX(result, j, 0),
                                MATRIX(result, i, 1) - MATRIX(result, j, 1)) > 0.1);
        }
    }
    igraph_matrix_destroy(&result);
    igraph_destroy(&g);
    igraph_vector_int_destroy(&dimvector);

    /* The grid variant must apply the repulsion between all pairs of vertices closer than 2.
     * After a single iteration without edges and with a high temperature, the displacement
     * of each vertex is the total force acting on it, up to a perturbation below 1e-9.
     * Some of the vertices are outside of the grid, which is sqrt(vcount) wide. */
    const igraph_int_t n = 300;
    igraph_matrix_t start;
    igraph_empty(&g, n, IGRAPH_UNDIRECTED);
    igraph_matrix_init(&start, n, 2);
    for (igraph_int_t i = 0; i < n; i++) {
        MATRIX(start, i, 0) = RNG_UNIF(-12, 12);
        MATRIX(start, i, 1) = RNG_UNIF(-12, 12);
    }
    igraph_matrix_init_copy(&result, &start);
    igraph_layout_fruchterman_reingold(&g, &result, /*use_seed*/ true,
                  /*niter*/ 1, /*start_temp*/ 1e10, IGRAPH_LAYOUT_GRID,
                  /*weight*/ NULL, /*minx*/ NULL, /*maxx*/ NULL, /*miny*/ NULL,
                  /*maxy*/ NULL);
    for (igraph_int_t i = 0; i < n; i++) {
        igraph_real_t fx = 0, fy = 0;
        for (igraph_int_t j = 0; j < n; j++) {
            const igraph_real_t dx = MATRIX(start, i, 0) - MATRIX(start, j, 0);
            const igraph_real_t dy = MATRIX(start, i, 1) - MATRIX(start, j, 1);
            const igraph_real_t dlen = dx * dx + dy * dy;
            if (i != j && dlen < 4) {
                fx += dx / dlen;
                fy += dy / dlen;
            }
        }
        IGRAPH_ASSERT(fabs(MATRIX(result, i, 0) - MATRIX(start, i, 0) - fx) < 1e-6);
        IGRAPH_ASSERT(fabs(MATRIX(result, i, 1) - MATRIX(start, i, 1) - fy) < 1e-6);
    }
    igraph_matrix_destroy(&start);
    igraph_matrix_destroy(&result);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();
    return 0;
}
