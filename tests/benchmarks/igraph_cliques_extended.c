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

/*
   Expanded clique finder benchmarks.

   This file complements igraph_cliques.c and igraph_maximal_cliques.c by
   exercising the clique and independent-set functions that were previously
   not covered by any benchmark, on both sparse and dense graphs:

     - all cliques (igraph_cliques)
     - maximal cliques (igraph_maximal_cliques)
     - largest cliques (igraph_largest_cliques)
     - clique number (igraph_clique_number)
     - weighted cliques (igraph_weighted_cliques)
     - largest weighted cliques (igraph_largest_weighted_cliques)
     - weighted clique number (igraph_weighted_clique_number)
     - all independent vertex sets (igraph_independent_vertex_sets)
     - maximal independent vertex sets (igraph_maximal_independent_vertex_sets)
     - largest independent vertex sets (igraph_largest_independent_vertex_sets)
     - independence number (igraph_independence_number)

   See issue #2723.
*/

#include <igraph.h>

#include "bench.h"

/* Build a vertex weight vector of the requested length with deterministic
 * pseudo-random integer weights in [1, 10]. */
static void make_weights(igraph_vector_t *w, igraph_int_t n) {
    igraph_vector_init(w, n);
    for (igraph_int_t i = 0; i < n; i++) {
        VECTOR(*w)[i] = 1 + (i * 7 + 3) % 10;
    }
}

int main(void) {

    igraph_t g;
    igraph_vector_int_list_t res;
    igraph_vector_t weights;
    igraph_vector_t hist;
    igraph_int_t res_int;
    igraph_real_t res_real;

    igraph_rng_seed(igraph_rng_default(), 42);
    BENCH_INIT();

    igraph_vector_int_list_init(&res, 0);
    igraph_vector_init(&hist, 0);

    /* ---- Sparse graph: 80 vertices, 800 edges (avg degree ~20) ---- */
    igraph_erdos_renyi_game_gnm(&g, 80, 800, IGRAPH_UNDIRECTED, IGRAPH_SIMPLE_SW, IGRAPH_EDGE_UNLABELED);
    make_weights(&weights, 80);

    BENCH(" 1 [sparse] All cliques, size 3..5",
          igraph_cliques(&g, &res, /* min_size= */ 3, /* max_size= */ 5, /* max_results= */ -1);
         );
    igraph_vector_int_list_clear(&res);

    BENCH(" 2 [sparse] Maximal cliques",
          igraph_maximal_cliques(&g, &res, /* min_size= */ 0, /* max_size= */ 0, /* max_results= */ -1);
         );
    igraph_vector_int_list_clear(&res);

    BENCH(" 3 [sparse] Largest cliques",
          igraph_largest_cliques(&g, &res);
         );
    igraph_vector_int_list_clear(&res);

    BENCH(" 4 [sparse] Clique number",
          igraph_clique_number(&g, &res_int);
         );

    BENCH(" 5 [sparse] Clique size histogram",
          igraph_clique_size_hist(&g, &hist, /* min_size= */ 0, /* max_size= */ 0);
         );
    igraph_vector_clear(&hist);

    BENCH(" 6 [sparse] All weighted cliques (min weight 10)",
          igraph_weighted_cliques(&g, &weights, &res, /* maximal= */ 0, /* min_weight= */ 10, /* max_weight= */ 0, /* max_results= */ -1);
         );
    igraph_vector_int_list_clear(&res);

    BENCH(" 7 [sparse] Largest weighted cliques",
          igraph_largest_weighted_cliques(&g, &weights, &res);
         );
    igraph_vector_int_list_clear(&res);

    BENCH(" 8 [sparse] Weighted clique number",
          igraph_weighted_clique_number(&g, &weights, &res_real);
         );

    BENCH(" 9 [sparse] All independent vertex sets, size 2..4 (cap 100000)",
          igraph_independent_vertex_sets(&g, &res, /* min_size= */ 2, /* max_size= */ 4, /* max_results= */ 100000);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("10 [sparse] Maximal independent vertex sets (cap 100000)",
          igraph_maximal_independent_vertex_sets(&g, &res, /* min_size= */ 0, /* max_size= */ 0, /* max_results= */ 100000);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("11 [sparse] Largest independent vertex sets",
          igraph_largest_independent_vertex_sets(&g, &res);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("12 [sparse] Independence number",
          igraph_independence_number(&g, &res_int);
         );

    igraph_vector_destroy(&weights);
    igraph_destroy(&g);

    /* ---- Dense graph: 70 vertices, 1500 edges (avg degree ~43) ---- */
    igraph_erdos_renyi_game_gnm(&g, 70, 1500, IGRAPH_UNDIRECTED, IGRAPH_SIMPLE_SW, IGRAPH_EDGE_UNLABELED);
    make_weights(&weights, 70);

    BENCH("13 [dense] All cliques, size 3..6 (cap 100000)",
          igraph_cliques(&g, &res, /* min_size= */ 3, /* max_size= */ 6, /* max_results= */ 100000);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("14 [dense] Maximal cliques",
          igraph_maximal_cliques(&g, &res, /* min_size= */ 0, /* max_size= */ 0, /* max_results= */ -1);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("15 [dense] Largest cliques",
          igraph_largest_cliques(&g, &res);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("16 [dense] Clique number",
          igraph_clique_number(&g, &res_int);
         );

    BENCH("17 [dense] All weighted cliques (min weight 12, cap 100000)",
          igraph_weighted_cliques(&g, &weights, &res, /* maximal= */ 0, /* min_weight= */ 12, /* max_weight= */ 0, /* max_results= */ 100000);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("18 [dense] Largest weighted cliques",
          igraph_largest_weighted_cliques(&g, &weights, &res);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("19 [dense] Weighted clique number",
          igraph_weighted_clique_number(&g, &weights, &res_real);
         );

    BENCH("20 [dense] Maximal independent vertex sets (cap 100000)",
          igraph_maximal_independent_vertex_sets(&g, &res, /* min_size= */ 0, /* max_size= */ 0, /* max_results= */ 100000);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("21 [dense] Largest independent vertex sets",
          igraph_largest_independent_vertex_sets(&g, &res);
         );
    igraph_vector_int_list_clear(&res);

    BENCH("22 [dense] Independence number",
          igraph_independence_number(&g, &res_int);
         );

    igraph_vector_destroy(&weights);
    igraph_vector_destroy(&hist);
    igraph_vector_int_list_destroy(&res);
    igraph_destroy(&g);

    return 0;
}