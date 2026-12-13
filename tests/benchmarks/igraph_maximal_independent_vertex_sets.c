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

    igraph_rng_seed(igraph_rng_default(), 42);
    BENCH_INIT();

    igraph_vector_int_list_init(&res, 0);

    /* Graph with 100 vertices and 3000 edges (dense enough for independent sets) */
    igraph_erdos_renyi_game_gnm(&g, 100, 3000, IGRAPH_UNDIRECTED, IGRAPH_SIMPLE_SW, IGRAPH_EDGE_UNLABELED);

    BENCH(" 1 Maximal independent sets in random graph with 100 vertices and 3000 edges",
          igraph_maximal_independent_vertex_sets(&g, &res,
                                                 /* min_size= */ IGRAPH_UNLIMITED, /* max_size= */ IGRAPH_UNLIMITED,
                                                 /* max_results= */ IGRAPH_UNLIMITED);
         );
    igraph_vector_int_list_clear(&res);

    /* Graph with 200 vertices and 10000 edges */
    igraph_erdos_renyi_game_gnm(&g, 200, 10000, IGRAPH_UNDIRECTED, IGRAPH_SIMPLE_SW, IGRAPH_EDGE_UNLABELED);

    BENCH(" 2 Maximal independent sets in random graph with 200 vertices and 10000 edges",
          igraph_maximal_independent_vertex_sets(&g, &res,
                                                 /* min_size= */ IGRAPH_UNLIMITED, /* max_size= */ IGRAPH_UNLIMITED,
                                                 /* max_results= */ IGRAPH_UNLIMITED);
         );
    igraph_vector_int_list_clear(&res);

    igraph_destroy(&g);
    igraph_vector_int_list_destroy(&res);

    return 0;
}
