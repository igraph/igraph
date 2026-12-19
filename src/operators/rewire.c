/*
   igraph library.
   Copyright (C) 2005-2021 The igraph development team

   This program is free software; you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation; either version 2 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program; if not, write to the Free Software
   Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
   02110-1301 USA

*/

#include "igraph_operators.h"

#include "igraph_adjlist.h"
#include "igraph_conversion.h"
#include "igraph_interface.h"
#include "igraph_iterators.h"
#include "igraph_progress.h"
#include "igraph_random.h"
#include "igraph_components.h"
#include "igraph_structural.h"

#include "core/interruption.h"
#include "misc/graphicality.h"
#include "operators/rewire_internal.h"

#include <string.h> /* memset */

/* Threshold that defines when to switch over to using adjacency lists during
 * rewiring */
#define REWIRE_ADJLIST_THRESHOLD 10

static igraph_error_t rewire_adjlist_try_swap(
        igraph_adjlist_t *al,
        igraph_vector_int_t *alledges,
        igraph_int_t no_of_edges,
        igraph_bool_t directed,
        igraph_bool_t loops,
        igraph_bool_t *swapped,
        igraph_int_t *out_eid0,
        igraph_int_t *out_a,
        igraph_int_t *out_b,
        igraph_int_t *out_eid1,
        igraph_int_t *out_c,
        igraph_int_t *out_d) {

    igraph_int_t eid0, eid1, a, b, c, d, dummy;
    igraph_bool_t ok = true;

    eid0 = RNG_INTEGER(0, no_of_edges - 1);
    do {
        eid1 = RNG_INTEGER(0, no_of_edges - 1);
    } while (eid0 == eid1);

    a = VECTOR(*alledges)[eid0 * 2];
    b = VECTOR(*alledges)[eid0 * 2 + 1];
    c = VECTOR(*alledges)[eid1 * 2];
    d = VECTOR(*alledges)[eid1 * 2 + 1];

    if (!directed && RNG_BOOL()) {
        dummy = c; c = d; d = dummy;
        VECTOR(*alledges)[eid1 * 2] = c;
        VECTOR(*alledges)[eid1 * 2 + 1] = d;
    }

    if (!loops && (a == b || c == d)) {
        ok = false;
    } else if (a == c || b == d) {
        ok = false;
    } else {
        ok = loops || (a != d && b != c);
        ok = ok && (directed || a != b || c != d);
    }

    if (ok && igraph_adjlist_has_edge(al, a, d, directed)) {
        ok = false;
    }
    if (ok && igraph_adjlist_has_edge(al, c, b, directed)) {
        ok = false;
    }

    if (ok) {
        IGRAPH_CHECK(igraph_adjlist_replace_edge(al, a, b, d, directed));
        IGRAPH_CHECK(igraph_adjlist_replace_edge(al, c, d, b, directed));
        VECTOR(*alledges)[eid0 * 2 + 1] = d;
        VECTOR(*alledges)[eid1 * 2 + 1] = b;
    }

    *swapped = ok;
    if (out_eid0) *out_eid0 = eid0;
    if (out_a) *out_a = a;
    if (out_b) *out_b = b;
    if (out_eid1) *out_eid1 = eid1;
    if (out_c) *out_c = c;
    if (out_d) *out_d = d;
    return IGRAPH_SUCCESS;
}

static igraph_bool_t is_edgelist_connected(
        const igraph_vector_int_t *alledges,
        igraph_int_t no_of_nodes,
        igraph_vector_int_t *parent) {

    const igraph_int_t no_of_edges = igraph_vector_int_size(alledges) / 2;
    igraph_int_t comps = no_of_nodes;
    igraph_int_t *p = VECTOR(*parent);

    if (no_of_nodes <= 1) {
        return true;
    }

    igraph_vector_int_fill(parent, -1);

    for (igraph_int_t i = 0; i < no_of_edges; i++) {
        igraph_int_t u = VECTOR(*alledges)[i * 2];
        igraph_int_t v = VECTOR(*alledges)[i * 2 + 1];

        while (p[u] >= 0) {
            if (p[p[u]] >= 0) {
                p[u] = p[p[u]];
            }
            u = p[u];
        }
        while (p[v] >= 0) {
            if (p[p[v]] >= 0) {
                p[v] = p[p[v]];
            }
            v = p[v];
        }
        if (u != v) {
            if (p[u] > p[v]) {
                igraph_int_t tmp = u; u = v; v = tmp;
            }
            p[u] += p[v];
            p[v] = u;
            comps--;
            if (comps == 1) {
                return true;
            }
        }
    }

    return comps == 1;
}

/* Not declared static so that the testsuite can use it, but not part of the public API. */
igraph_error_t igraph_i_rewire(igraph_t *graph, igraph_int_t n, igraph_bool_t loops, igraph_bool_t use_adjlist, igraph_rewiring_stats_t *stats) {
    const igraph_int_t no_of_edges = igraph_ecount(graph);
    char message[256];
    igraph_int_t a, b, c, d, dummy, num_swaps, num_successful_swaps;
    igraph_vector_int_t eids;
    igraph_vector_int_t edgevec, alledges;
    const igraph_bool_t directed = igraph_is_directed(graph);
    igraph_bool_t ok;
    igraph_es_t es;
    igraph_adjlist_t al;

    if (no_of_edges < 2) {
        /* There are no possible rewirings, return with the same graph. */
        return IGRAPH_SUCCESS;
    }

    IGRAPH_VECTOR_INT_INIT_FINALLY(&eids, 2);

    if (use_adjlist) {
        /* As well as the sorted adjacency list, we maintain an unordered
         * list of edges for picking a random edge in constant time.
         */
        IGRAPH_CHECK(igraph_adjlist_init(graph, &al, IGRAPH_OUT, IGRAPH_LOOPS_ONCE, IGRAPH_MULTIPLE));
        IGRAPH_FINALLY(igraph_adjlist_destroy, &al);
        IGRAPH_VECTOR_INT_INIT_FINALLY(&alledges, no_of_edges * 2);
        IGRAPH_CHECK(igraph_get_edgelist(graph, &alledges, /*bycol=*/ false));
    } else {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&edgevec, 4);
        es = igraph_ess_vector(&eids);
    }

    /* We count both successful and unsuccessful rewiring trials.
     * This is necessary for uniform sampling. */

    num_swaps = num_successful_swaps = 0;
    while (num_swaps < n) {

        IGRAPH_ALLOW_INTERRUPTION();

        if (num_swaps % 1000 == 0) {
            snprintf(message, sizeof(message),
                     "Random rewiring (%.2f%% of the trials were successful)",
                     num_swaps > 0 ? ((100.0 * num_successful_swaps) / num_swaps) : 0.0);
            IGRAPH_PROGRESS(message, (100.0 * num_swaps) / n, 0);
        }

        ok = true;

        /* Choose two edges randomly */
        VECTOR(eids)[0] = RNG_INTEGER(0, no_of_edges - 1);
        do {
            VECTOR(eids)[1] = RNG_INTEGER(0, no_of_edges - 1);
        } while (VECTOR(eids)[0] == VECTOR(eids)[1]);

        /* Get the endpoints */
        if (use_adjlist) {
            a = VECTOR(alledges)[VECTOR(eids)[0] * 2];
            b = VECTOR(alledges)[VECTOR(eids)[0] * 2 + 1];
            c = VECTOR(alledges)[VECTOR(eids)[1] * 2];
            d = VECTOR(alledges)[VECTOR(eids)[1] * 2 + 1];
        } else {
            IGRAPH_CHECK(igraph_edge(graph, VECTOR(eids)[0], &a, &b));
            IGRAPH_CHECK(igraph_edge(graph, VECTOR(eids)[1], &c, &d));
        }

        /* For an undirected graph, we have two "variants" of each edge, i.e.
         * a -- b and b -- a. Since some rewirings can be performed only when we
         * "swap" the endpoints, we do it now with probability 0.5 */
        if (!directed && RNG_BOOL()) {
            dummy = c; c = d; d = dummy;
            if (use_adjlist) {
                /* Flip the edge in the unordered edge-list, so the update later on
                 * hits the correct end. */
                VECTOR(alledges)[VECTOR(eids)[1] * 2] = c;
                VECTOR(alledges)[VECTOR(eids)[1] * 2 + 1] = d;
            }
        }

        /* If we do not touch loops, check whether a == b or c == d and disallow
         * the swap if needed */
        if (!loops && (a == b || c == d)) {
            ok = false;
        } else {
            /* Check whether they are suitable for rewiring */
            if (a == c || b == d) {
                /* Swapping would have no effect */
                ok = false;
            } else {
                /* a != c && b != d */
                /* If a == d or b == c, the swap would generate at least one loop, so
                 * we disallow them unless we want to have loops */
                ok = loops || (a != d && b != c);
                /* Also, if a == b and c == d and we allow loops, doing the swap
                 * would result in a multiple edge if the graph is undirected */
                ok = ok && (directed || a != b || c != d);
            }
        }

        /* All good so far. Now check for the existence of a --> d and c --> b to
         * disallow the creation of multiple edges */
        if (ok) {
            if (use_adjlist) {
                if (igraph_adjlist_has_edge(&al, a, d, directed)) {
                    ok = false;
                }
            } else {
                IGRAPH_CHECK(igraph_are_adjacent(graph, a, d, &ok));
                ok = !ok;
            }
        }
        if (ok) {
            if (use_adjlist) {
                if (igraph_adjlist_has_edge(&al, c, b, directed)) {
                    ok = false;
                }
            } else {
                IGRAPH_CHECK(igraph_are_adjacent(graph, c, b, &ok));
                ok = !ok;
            }
        }

        /* If we are still okay, we can perform the rewiring */
        if (ok) {
            /* printf("Deleting: %" IGRAPH_PRId " -> %" IGRAPH_PRId ", %" IGRAPH_PRId " -> %" IGRAPH_PRId "\n",
                          a, b, c, d); */
            if (use_adjlist) {
                /* Replace entry in sorted adjlist: */
                IGRAPH_CHECK(igraph_adjlist_replace_edge(&al, a, b, d, directed));
                IGRAPH_CHECK(igraph_adjlist_replace_edge(&al, c, d, b, directed));
                /* Also replace in unsorted edgelist: */
                VECTOR(alledges)[VECTOR(eids)[0] * 2 + 1] = d;
                VECTOR(alledges)[VECTOR(eids)[1] * 2 + 1] = b;
            } else {
                IGRAPH_CHECK(igraph_delete_edges(graph, es));
                VECTOR(edgevec)[0] = a; VECTOR(edgevec)[1] = d;
                VECTOR(edgevec)[2] = c; VECTOR(edgevec)[3] = b;
                /* printf("Adding: %" IGRAPH_PRId " -> %" IGRAPH_PRId ", %" IGRAPH_PRId " -> %" IGRAPH_PRId "\n",
                            a, d, c, b); */
                IGRAPH_CHECK(igraph_add_edges(graph, &edgevec, 0));
            }
            num_successful_swaps++;
        }

        num_swaps++;
    }

    if (use_adjlist) {
        /* Replace graph edges with the adjlist current state */
        IGRAPH_CHECK(igraph_delete_edges(graph, igraph_ess_all(IGRAPH_EDGEORDER_ID)));
        IGRAPH_CHECK(igraph_add_edges(graph, &alledges, 0));
    }

    IGRAPH_PROGRESS("Random rewiring: ", 100.0, 0);

    if (use_adjlist) {
        igraph_vector_int_destroy(&alledges);
        igraph_adjlist_destroy(&al);
    } else {
        igraph_vector_int_destroy(&edgevec);
    }

    igraph_vector_int_destroy(&eids);
    IGRAPH_FINALLY_CLEAN(use_adjlist ? 3 : 2);

    if (stats) {
        memset(stats, 0, sizeof(igraph_rewiring_stats_t));
        stats->successful_swaps = num_successful_swaps;
    }

    return IGRAPH_SUCCESS;
}

/**
 * \ingroup structural
 * \function igraph_rewire
 * \brief Randomly rewires a graph while preserving its degree sequence.
 *
 * This function generates a new graph based on the original one by randomly
 * "rewriting" edges while preserving the original graph's degree sequence.
 * The rewiring is done "in place", so no new graph will be allocated. If you
 * would like to keep the original graph intact, use \ref igraph_copy()
 * beforehand. All graph attributes will be lost.
 *
 * </para><para>
 * The rewiring is performed with degree-preserving edge switches:
 * Two arbitrary edges are picked uniformly at random, namely
 * <code>(a, b)</code> and <code>(c, d)</code>, then they are replaced
 * by <code>(a, d)</code> and <code>(b, c)</code> if this preserves the
 * constraints specified by \p allowed_edge_types.
 *
 * \param graph The graph object to be rewired.
 * \param n Number of rewiring trials to perform.
 * \param allowed_edge_types The types of edges that rewiring may create in the graph.
 *    See \ref igraph_edge_type_sw_t for details.
 *    Currently, the following are implemented:
 *    \clist
 *      \cli IGRAPH_SIMPLE_SW
 *      simple graphs (i.e. no self-loops or multi-edges allowed).
 *      \cli IGRAPH_LOOPS_SW
 *      single self-loops are allowed, but not multi-edges.
 *    \endclist
 *    Multigraphs are not yet supported.
 * \param stats Counts of the number of different operations
 *        performed by the algorithm are stored here.
 *
 * \return Error code:
 *         \clist
 *           \cli IGRAPH_EINVMODE
 *                Invalid rewiring mode.
 *           \cli IGRAPH_ENOMEM
 *                Not enough memory for temporary data.
 *         \endclist
 *
 * Time complexity: TODO.
 */
igraph_error_t igraph_rewire(igraph_t *graph, igraph_int_t n, igraph_edge_type_sw_t allowed_edge_types, igraph_rewiring_stats_t *stats) {
    igraph_bool_t use_adjlist = n >= REWIRE_ADJLIST_THRESHOLD;

    if ((allowed_edge_types & IGRAPH_I_MULTI_EDGES_SW) ||
        (allowed_edge_types & IGRAPH_I_MULTI_LOOPS_SW)) {
        IGRAPH_ERROR("Rewiring multigraphs is not yet implemented.", IGRAPH_UNIMPLEMENTED);
    }

    return igraph_i_rewire(graph, n, allowed_edge_types & IGRAPH_LOOPS_SW, use_adjlist, stats);
}


igraph_error_t igraph_i_rewire_connected(
        igraph_t *graph, igraph_int_t n,
        igraph_edge_type_sw_t allowed_edge_types,
        igraph_rewiring_stats_t *stats) {

    const igraph_int_t no_of_nodes = igraph_vcount(graph);
    const igraph_int_t no_of_edges = igraph_ecount(graph);
    const igraph_bool_t loops = (allowed_edge_types & IGRAPH_LOOPS_SW) != 0;
    igraph_bool_t is_connected;
    igraph_adjlist_t al;
    igraph_vector_int_t alledges, uf_parent, history;
    igraph_int_t num_swaps = 0, num_successful_swaps = 0;
    igraph_int_t window = 1;
    const igraph_int_t max_window = (no_of_edges > 4) ? (no_of_edges / 4) : 1;

    if ((allowed_edge_types & IGRAPH_I_MULTI_EDGES_SW) ||
        (allowed_edge_types & IGRAPH_I_MULTI_LOOPS_SW)) {
        IGRAPH_ERROR("Rewiring multigraphs is not yet implemented.", IGRAPH_UNIMPLEMENTED);
    }
    if (igraph_is_directed(graph)) {
        IGRAPH_ERROR("Connectivity-preserving rewiring supports only undirected graphs.", IGRAPH_UNIMPLEMENTED);
    }

    if (no_of_nodes > 1) {
        IGRAPH_CHECK(igraph_is_connected(graph, &is_connected, IGRAPH_WEAK));
        if (!is_connected) {
            IGRAPH_ERROR("Input graph must be connected.", IGRAPH_EINVAL);
        }
    }

    if (stats) {
        memset(stats, 0, sizeof(igraph_rewiring_stats_t));
    }

    if (no_of_edges < 2 || n <= 0) {
        return IGRAPH_SUCCESS;
    }

    IGRAPH_CHECK(igraph_adjlist_init(graph, &al, IGRAPH_OUT, IGRAPH_LOOPS_ONCE, IGRAPH_MULTIPLE));
    IGRAPH_FINALLY(igraph_adjlist_destroy, &al);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&alledges, no_of_edges * 2);
    IGRAPH_CHECK(igraph_get_edgelist(graph, &alledges, /*bycol=*/ false));
    IGRAPH_VECTOR_INT_INIT_FINALLY(&uf_parent, no_of_nodes);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&history, 0);

    while (num_swaps < n) {
        igraph_int_t win_trials = (n - num_swaps < window) ? (n - num_swaps) : window;
        igraph_int_t win_successes = 0;

        IGRAPH_ALLOW_INTERRUPTION();
        igraph_vector_int_clear(&history);

        for (igraph_int_t i = 0; i < win_trials; i++) {
            igraph_bool_t swapped = false;
            igraph_int_t eid0, a, b, eid1, c, d;
            IGRAPH_CHECK(rewire_adjlist_try_swap(
                &al, &alledges, no_of_edges, /*directed=*/ false, loops,
                &swapped, &eid0, &a, &b, &eid1, &c, &d));
            if (swapped) {
                IGRAPH_CHECK(igraph_vector_int_push_back(&history, eid0));
                IGRAPH_CHECK(igraph_vector_int_push_back(&history, a));
                IGRAPH_CHECK(igraph_vector_int_push_back(&history, b));
                IGRAPH_CHECK(igraph_vector_int_push_back(&history, eid1));
                IGRAPH_CHECK(igraph_vector_int_push_back(&history, c));
                IGRAPH_CHECK(igraph_vector_int_push_back(&history, d));
                win_successes++;
            }
        }

        if (win_successes == 0 || is_edgelist_connected(&alledges, no_of_nodes, &uf_parent)) {
            num_swaps += win_trials;
            num_successful_swaps += win_successes;
            if (window < max_window) {
                window = (window * 2 <= max_window) ? (window * 2) : max_window;
            }
        } else {
            for (igraph_int_t k = igraph_vector_int_size(&history) - 6; k >= 0; k -= 6) {
                igraph_int_t eid0 = VECTOR(history)[k];
                igraph_int_t a    = VECTOR(history)[k + 1];
                igraph_int_t b    = VECTOR(history)[k + 2];
                igraph_int_t eid1 = VECTOR(history)[k + 3];
                igraph_int_t c    = VECTOR(history)[k + 4];
                igraph_int_t d    = VECTOR(history)[k + 5];
                IGRAPH_CHECK(igraph_adjlist_replace_edge(&al, a, d, b, false));
                IGRAPH_CHECK(igraph_adjlist_replace_edge(&al, c, b, d, false));
                VECTOR(alledges)[eid0 * 2] = a;
                VECTOR(alledges)[eid0 * 2 + 1] = b;
                VECTOR(alledges)[eid1 * 2] = c;
                VECTOR(alledges)[eid1 * 2 + 1] = d;
            }
            if (win_trials == 1) {
                /* Single disconnecting trial counts as a rejected MCMC self-step. */
                num_swaps += 1;
            } else {
                window = (window / 2 >= 1) ? (window / 2) : 1;
            }
        }
    }

    IGRAPH_CHECK(igraph_delete_edges(graph, igraph_ess_all(IGRAPH_EDGEORDER_ID)));
    IGRAPH_CHECK(igraph_add_edges(graph, &alledges, 0));

    igraph_vector_int_destroy(&history);
    igraph_vector_int_destroy(&uf_parent);
    igraph_vector_int_destroy(&alledges);
    igraph_adjlist_destroy(&al);
    IGRAPH_FINALLY_CLEAN(4);

    if (stats) {
        stats->successful_swaps = num_successful_swaps;
    }

    return IGRAPH_SUCCESS;
}
