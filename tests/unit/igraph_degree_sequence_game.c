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

igraph_bool_t compare_degrees(const igraph_vector_int_t* expected, const igraph_vector_int_t *observed) {
    const igraph_int_t n = igraph_vector_int_size(expected);

    if (igraph_vector_int_size(observed) != n) {
        return false;
    }

    for (igraph_int_t i = 0; i < n; i++) {
        if (VECTOR(*expected)[i] != VECTOR(*observed)[i]) {
            return false;
        }
    }

    return true;
}

static int vl_edge_mask(const igraph_t *g) {
    int mask = 0;
    const igraph_int_t m = igraph_ecount(g);
    for (igraph_int_t i = 0; i < m; i++) {
        igraph_int_t u = IGRAPH_FROM(g, i), v = IGRAPH_TO(g, i);
        if (u > v) { igraph_int_t t = u; u = v; v = t; }
        mask |= (1 << (int)(u * 5 + v));
    }
    return mask;
}

int main(void) {
    igraph_t g, rg;
    igraph_bool_t is_simple, is_connected;

    const igraph_int_t outarr[] = {2, 3, 2, 3, 3, 3, 3, 1, 4, 4};
    const igraph_int_t inarr[]  = {3, 6, 2, 0, 2, 2, 4, 3, 3, 3};

    const igraph_int_t n = sizeof(outarr) / sizeof(outarr[0]);

    const igraph_vector_int_t outdeg = igraph_vector_int_view(outarr, n);
    const igraph_vector_int_t indeg = igraph_vector_int_view(inarr,  n);

    igraph_vector_int_t empty;
    igraph_vector_int_t degrees, rg_degrees;

    igraph_rng_seed(igraph_rng_default(), 333);

    igraph_vector_int_init(&empty, 0);

    /* This vector is used to check that the degrees of the result
     * match the requested degrees. */
    igraph_vector_int_init(&degrees, 0);
    igraph_vector_int_init(&rg_degrees, 0);


    /* Configuration model, undirected non-simple graphs */

    igraph_degree_sequence_game(&g, &outdeg, NULL, IGRAPH_DEGSEQ_CONFIGURATION);

    IGRAPH_ASSERT(! igraph_is_directed(&g));
    IGRAPH_ASSERT(igraph_vcount(&g) == n);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_ALL, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&outdeg, &degrees));

    igraph_destroy(&g);

    igraph_degree_sequence_game(&g, &empty, NULL, IGRAPH_DEGSEQ_CONFIGURATION);
    IGRAPH_ASSERT(igraph_vcount(&g) == 0);
    igraph_destroy(&g);


    /* Configuration model, directed non-simple graphs */

    igraph_degree_sequence_game(&g, &outdeg, &indeg, IGRAPH_DEGSEQ_CONFIGURATION);

    IGRAPH_ASSERT(igraph_is_directed(&g));
    IGRAPH_ASSERT(igraph_vcount(&g) == n);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_OUT, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&outdeg, &degrees));

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_IN, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&indeg, &degrees));

    igraph_destroy(&g);

    igraph_degree_sequence_game(&g, &empty, &empty, IGRAPH_DEGSEQ_CONFIGURATION);
    IGRAPH_ASSERT(igraph_vcount(&g) == 0);
    igraph_destroy(&g);


    /* Configuration model, undirected simple graphs */

    igraph_degree_sequence_game(&g, &outdeg, NULL, IGRAPH_DEGSEQ_CONFIGURATION_SIMPLE);

    IGRAPH_ASSERT(! igraph_is_directed(&g));
    IGRAPH_ASSERT(igraph_vcount(&g) == n);

    igraph_is_simple(&g, &is_simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_simple);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_ALL, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&outdeg, &degrees));

    igraph_destroy(&g);

    igraph_degree_sequence_game(&g, &empty, NULL, IGRAPH_DEGSEQ_CONFIGURATION_SIMPLE);
    IGRAPH_ASSERT(igraph_vcount(&g) == 0);
    igraph_destroy(&g);

    igraph_erdos_renyi_game_gnm(&rg, 2000, 2000, IGRAPH_UNDIRECTED, IGRAPH_SIMPLE_SW, IGRAPH_EDGE_UNLABELED);
    igraph_degree(&rg, &rg_degrees, igraph_vss_all(), IGRAPH_ALL, IGRAPH_LOOPS);

    igraph_degree_sequence_game(&g, &rg_degrees, NULL, IGRAPH_DEGSEQ_CONFIGURATION_SIMPLE);

    igraph_is_simple(&g, &is_simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_simple);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_ALL, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&rg_degrees, &degrees));

    igraph_destroy(&g);
    igraph_destroy(&rg);


    /* Configuration model, directed simple graphs */

    igraph_degree_sequence_game(&g, &outdeg, &indeg, IGRAPH_DEGSEQ_CONFIGURATION_SIMPLE);

    IGRAPH_ASSERT(igraph_is_directed(&g));
    IGRAPH_ASSERT(igraph_vcount(&g) == n);

    igraph_is_simple(&g, &is_simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_simple);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_OUT, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&outdeg, &degrees));

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_IN, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&indeg, &degrees));

    igraph_destroy(&g);

    igraph_degree_sequence_game(&g, &empty, &empty, IGRAPH_DEGSEQ_CONFIGURATION_SIMPLE);
    IGRAPH_ASSERT(igraph_vcount(&g) == 0);
    igraph_destroy(&g);


    /* Fast heuristic method, undirected simple graphs */

    igraph_degree_sequence_game(&g, &outdeg, NULL, IGRAPH_DEGSEQ_FAST_HEUR_SIMPLE);

    IGRAPH_ASSERT(! igraph_is_directed(&g));
    IGRAPH_ASSERT(igraph_vcount(&g) == n);

    igraph_is_simple(&g, &is_simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_simple);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_ALL, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&outdeg, &degrees));

    igraph_destroy(&g);

    igraph_degree_sequence_game(&g, &empty, NULL, IGRAPH_DEGSEQ_FAST_HEUR_SIMPLE);
    IGRAPH_ASSERT(igraph_vcount(&g) == 0);
    igraph_destroy(&g);


    /* Fast heuristic method, directed simple graphs */

    igraph_degree_sequence_game(&g, &outdeg, &indeg, IGRAPH_DEGSEQ_FAST_HEUR_SIMPLE);

    IGRAPH_ASSERT(igraph_is_directed(&g));
    IGRAPH_ASSERT(igraph_vcount(&g) == n);

    igraph_is_simple(&g, &is_simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_simple);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_OUT, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&outdeg, &degrees));

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_IN, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&indeg, &degrees));

    igraph_destroy(&g);

    igraph_degree_sequence_game(&g, &empty, &empty, IGRAPH_DEGSEQ_FAST_HEUR_SIMPLE);
    IGRAPH_ASSERT(igraph_vcount(&g) == 0);
    igraph_destroy(&g);


    /* Edge-swithching MCMC, undirected, simple graphs */

    igraph_degree_sequence_game(&g, &outdeg, NULL, IGRAPH_DEGSEQ_EDGE_SWITCHING_SIMPLE);

    igraph_is_simple(&g, &is_simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_simple);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_OUT, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&outdeg, &degrees));

    igraph_destroy(&g);


    /* Edge-swithching MCMC, directed, simple graphs */

    igraph_degree_sequence_game(&g, &outdeg, &indeg, IGRAPH_DEGSEQ_EDGE_SWITCHING_SIMPLE);

    igraph_is_simple(&g, &is_simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_simple);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_OUT, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&outdeg, &degrees));

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_IN, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&indeg, &degrees));

    igraph_destroy(&g);


    /* Viger-Latapy method, undirected connected simple graphs */

    igraph_degree_sequence_game(&g, &outdeg, NULL, IGRAPH_DEGSEQ_VL);

    IGRAPH_ASSERT(! igraph_is_directed(&g));
    IGRAPH_ASSERT(igraph_vcount(&g) == n);

    igraph_is_simple(&g, &is_simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(is_simple);

    igraph_is_connected(&g, &is_connected, IGRAPH_WEAK);
    IGRAPH_ASSERT(is_connected);

    igraph_degree(&g, &degrees, igraph_vss_all(), IGRAPH_ALL, IGRAPH_LOOPS);
    IGRAPH_ASSERT(compare_degrees(&outdeg, &degrees));

    igraph_destroy(&g);

    igraph_degree_sequence_game(&g, &empty, NULL, IGRAPH_DEGSEQ_VL);
    IGRAPH_ASSERT(! igraph_is_directed(&g));
    IGRAPH_ASSERT(igraph_vcount(&g) == 0);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();

    /* This degree sequence contains a zero degree, so it cannot be realized by a connected graph. */
    CHECK_ERROR(igraph_degree_sequence_game(&g, &indeg, NULL, IGRAPH_DEGSEQ_VL), IGRAPH_EINVAL);

    /* Cannot be realized as a connected graph (sum of degrees < 2*(n-1)) */
    {
        const igraph_int_t disc_arr[] = {1, 1, 1, 1};
        const igraph_vector_int_t disc_deg = igraph_vector_int_view(disc_arr, 4);
        CHECK_ERROR(igraph_degree_sequence_game(&g, &disc_deg, NULL, IGRAPH_DEGSEQ_VL), IGRAPH_EINVAL);
    }

    /* Issue #1071: {1, 2, 2, 1} must produce both distinct labeled realizations */
    {
        const igraph_int_t arr[] = {1, 2, 2, 1};
        const igraph_vector_int_t deg = igraph_vector_int_view(arr, 4);
        int seen[4] = {0};
        int nseen = 0;
        for (int t = 0; t < 200; t++) {
            igraph_degree_sequence_game(&g, &deg, NULL, IGRAPH_DEGSEQ_VL);
            int m = vl_edge_mask(&g);
            int found = 0;
            for (int k = 0; k < nseen; k++) {
                if (seen[k] == m) { found = 1; break; }
            }
            if (!found) {
                IGRAPH_ASSERT(nseen < 4);
                seen[nseen++] = m;
            }
            igraph_destroy(&g);
        }
        IGRAPH_ASSERT(nseen == 2);
    }

    /* Issue #1073: {3, 2, 2, 2, 3} must sample all 7 labeled realizations uniformly */
    {
        const igraph_int_t arr[] = {3, 2, 2, 2, 3};
        const igraph_vector_int_t deg = igraph_vector_int_view(arr, 5);
        int seen[16] = {0}, counts[16] = {0};
        int nseen = 0;
        const int trials = 3500;
        for (int t = 0; t < trials; t++) {
            igraph_degree_sequence_game(&g, &deg, NULL, IGRAPH_DEGSEQ_VL);
            int m = vl_edge_mask(&g);
            int found = -1;
            for (int k = 0; k < nseen; k++) {
                if (seen[k] == m) { found = k; break; }
            }
            if (found < 0) {
                IGRAPH_ASSERT(nseen < 16);
                found = nseen;
                seen[nseen++] = m;
            }
            counts[found]++;
            igraph_destroy(&g);
        }
        IGRAPH_ASSERT(nseen == 7);
        for (int k = 0; k < nseen; k++) {
            IGRAPH_ASSERT(counts[k] > 350 && counts[k] < 650);
        }
    }

    igraph_vector_int_destroy(&rg_degrees);
    igraph_vector_int_destroy(&degrees);
    igraph_vector_int_destroy(&empty);

    VERIFY_FINALLY_STACK();

    return 0;
}
