/*
   igraph library.
   Copyright (C) 2024  The igraph development team <igraph@igraph.org>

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

#include "bench.h"

int main(void) {
    igraph_t g;
    igraph_vector_int_list_t res;
    igraph_vector_t vertex_weights;
    igraph_int_t res_int;

    igraph_rng_seed(igraph_rng_default(), 42);
    BENCH_INIT();

    igraph_vector_int_list_init(&res, 0);
    igraph_vector_init(&vertex_weights, 0);

    /* Graph with 100 vertices and 3000 edges (dense enough for cliques) */
    igraph_erdos_renyi_game_gnm(&g, 100, 3000, IGRAPH_UNDIRECTED, IGRAPH_SIMPLE_SW, IGRAPH_EDGE_UNLABELED);

    /* Set vertex weights to 1.0 for all vertices (unweighted case) */
    igraph_vector_reserve(&vertex_weights, 100);
    igraph_vector_fill(&vertex_weights, 1.0);

    BENCH(" 1 Weighted cliques in random graph with 100 vertices and 3000 edges",
          igraph_weighted_cliques(&g, &vertex_weights, &res, /* maximal= */ 0,
                                  /* min_weight= */ 0, /* max_weight= */ 0, -1);
         );
    igraph_vector_int_list_clear(&res);

    /* Graph with 200 vertices and 10000 edges */
    igraph_erdos_renyi_game_gnm(&g, 200, 10000, IGRAPH_UNDIRECTED, IGRAPH_SIMPLE_SW, IGRAPH_EDGE_UNLABELED);
    igraph_vector_fill(&vertex_weights, 1.0);

    BENCH(" 2 Weighted cliques in random graph with 200 vertices and 10000 edges, up to max weight",
          igraph_weighted_cliques(&g, &vertex_weights, &res, /* maximal= */ 0,
                                  /* min_weight= */ 0, /* max_weight= */ 0, -1);
         );
    igraph_vector_int_list_clear(&res);

    BENCH(" 3 Largest weighted cliques in random graph with 200 vertices and 10000 edges",
          igraph_largest_weighted_cliques(&g, &vertex_weights, &res);
         );
    igraph_vector_int_list_clear(&res);

    BENCH(" 4 Weighted clique number of the same graph with 200 vertices and 10000 edges",
          igraph_weighted_clique_number(&g, &vertex_weights, &res_int);
         );
    igraph_vector_int_list_clear(&res);

    igraph_destroy(&g);
    igraph_vector_destroy(&vertex_weights);
    igraph_vector_int_list_destroy(&res);

    return 0;
}
