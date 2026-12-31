/*
   igraph library.
   Copyright (C) 2005-2026 The igraph development team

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

#include "igraph_cycles.h"

#include "igraph_adjlist.h"
#include "igraph_interface.h"

#include "core/interruption.h"

/**
 * \function igraph_girth
 * \brief The girth of a graph is the length of the shortest cycle in it.
 *
 * Edge directions are ignored, i.e. directed graphs are treated as
 * undirected. Self-loops and multi-edges are also ignored: only cycles
 * of length at least 3 are considered. In particular, a pair of mutual
 * directed edges is not considered to be a cycle.
 *
 * </para><para>
 * If the graph has no cycles of length at least 3, the girth is infinity
 * and the returned cycle is empty.
 *
 * </para><para>
 * The first implementation of this function was done by Keith Briggs,
 * thanks Keith.
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * Alon Itai and Michael Rodeh:
 * Finding a minimum circuit in a graph
 * \emb Proceedings of the ninth annual ACM symposium on Theory of
 * computing \eme, 1-10, 1977.
 * https://doi.org/10.1145/800105.803390
 *
 * \param graph The input graph. Edge directions will be ignored.
 * \param girth Pointer to an \c igraph_real_t, if not \c NULL then the result
 *     will be stored here.
 * \param cycle Pointer to an initialized vector, the vertex IDs of
 *     a shortest cycle of length at least 3 will be stored here, in the
 *     order they appear along the cycle. If there is no such cycle, the
 *     vector will be empty. If \c NULL then it is ignored.
 * \return Error code.
 *
 * Time complexity: O(|V| (|V|+|E|)), |V| is the number of vertices, |E|
 * is the number of edges in the general case. If the graph has no
 * cycles at all then the function needs O(|V|+|E|) time to realize
 * this and then it stops.
 *
 * \example examples/simple/igraph_girth.c
 */
igraph_error_t igraph_girth(const igraph_t *graph,
                            igraph_real_t *girth,
                            igraph_vector_int_t *cycle) {

    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_lazy_adjlist_t adjlist;
    igraph_int_t mincycle = IGRAPH_INTEGER_MAX, minvertex = 0;
    igraph_int_t node;
    igraph_bool_t triangle = false;
    igraph_vector_int_t *neis;
    igraph_vector_int_t level;
    igraph_vector_int_t bfs_queue;
    igraph_int_t stoplevel = no_of_nodes + 1;
    igraph_int_t t1 = 0, t2 = 0;

    IGRAPH_CHECK(igraph_lazy_adjlist_init(graph, &adjlist, IGRAPH_ALL, IGRAPH_NO_LOOPS, IGRAPH_NO_MULTIPLE));
    IGRAPH_FINALLY(igraph_lazy_adjlist_destroy, &adjlist);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&level, no_of_nodes);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&bfs_queue, 0);

    /* We run a breadth-first search from each vertex. The first edge that leads
     * to an already reached vertex other than the parent closes a cycle. If the
     * search starts from a vertex of a shortest cycle, this cycle is a shortest one.
     *
     * 'stoplevel' is shared by all searches. It limits their depth so that they
     * can only find cycles which are not longer than the shortest one so far.
     *
     * Vertices are not removed from 'bfs_queue' when they are processed. Thus it
     * contains all vertices reached by the current search, and only the 'level' of
     * these needs to be reset afterwards. This matters because most searches reach
     * only a few vertices when the graph has short cycles.
     *
     * If a search explores an entire component without finding a cycle, 'level' is
     * not reset, and the remaining vertices of this component are skipped.
     *
     * After searching from a vertex, no shorter cycle can pass through it. Later
     * searches ignore such vertices, which are marked with a 'level' of -1. This
     * effectively removes them from the graph, and may leave components without
     * cycles behind.
     */
    for (node = 0; !triangle && node < no_of_nodes; node++) {

        if (VECTOR(level)[node] != 0) {
            /* This vertex is in a component that is known to have no cycles. */
            continue;
        }

        igraph_bool_t anycycle = false;
        igraph_int_t queue_head = 0;

        IGRAPH_CHECK(igraph_vector_int_push_back(&bfs_queue, node));
        VECTOR(level)[node] = 1;

        IGRAPH_ALLOW_INTERRUPTION();

        while (queue_head < igraph_vector_int_size(&bfs_queue)) {
            igraph_int_t actnode = VECTOR(bfs_queue)[queue_head];
            igraph_int_t actlevel = VECTOR(level)[actnode];
            igraph_int_t i, n;

            if (actlevel >= stoplevel) {
                break;
            }
            queue_head++;

            neis = igraph_lazy_adjlist_get(&adjlist, actnode);
            IGRAPH_CHECK_OOM(neis, "Failed to query neighbors.");

            n = igraph_vector_int_size(neis);
            for (i = 0; i < n; i++) {
                igraph_int_t nei = VECTOR(*neis)[i];
                igraph_int_t neilevel = VECTOR(level)[nei];
                if (neilevel != 0) {
                    if (neilevel == actlevel - 1 || neilevel == -1) {
                        continue;
                    } else {
                        /* found cycle */
                        stoplevel = neilevel;
                        anycycle = true;
                        if (actlevel < mincycle) {
                            /* Is it a minimum cycle? */
                            mincycle = actlevel + neilevel - 1;
                            minvertex = node;
                            t1 = actnode; t2 = nei;
                            if (neilevel == 2) {
                                /* Is it a triangle? */
                                triangle = 1;
                            }
                        }
                        if (neilevel == actlevel) {
                            break;
                        }
                    }
                } else {
                    IGRAPH_CHECK(igraph_vector_int_push_back(&bfs_queue, nei));
                    VECTOR(level)[nei] = actlevel + 1;
                }
            }

        } /* while bfs_queue not exhausted */

        const igraph_int_t queue_size = igraph_vector_int_size(&bfs_queue);
        if (anycycle || queue_head < queue_size) {
            for (igraph_int_t i = 0; i < queue_size; i++) {
                VECTOR(level)[VECTOR(bfs_queue)[i]] = 0;
            }
        }
        VECTOR(level)[node] = -1;
        igraph_vector_int_clear(&bfs_queue);
    } /* node */

    if (girth) {
        if (mincycle == IGRAPH_INTEGER_MAX) {
            *girth = IGRAPH_INFINITY;
        } else {
            *girth = mincycle;
        }
    }

    if (mincycle == IGRAPH_INTEGER_MAX) {
        mincycle = 0;
    }

    /* Store the actual cycle, if needed */
    if (cycle) {
        IGRAPH_CHECK(igraph_vector_int_resize(cycle, mincycle));
        if (mincycle != 0) {
            igraph_int_t i, n, idx = 0, queue_head = 0;
            igraph_vector_int_clear(&bfs_queue);
            igraph_vector_int_null(&level); /* used for parent pointers */
#define PARENT(x) (VECTOR(level)[(x)])
            IGRAPH_CHECK(igraph_vector_int_push_back(&bfs_queue, minvertex));
            PARENT(minvertex) = minvertex;
            while (PARENT(t1) == 0 || PARENT(t2) == 0) {
                igraph_int_t actnode = VECTOR(bfs_queue)[queue_head++];
                neis = igraph_lazy_adjlist_get(&adjlist, actnode);
                IGRAPH_CHECK_OOM(neis, "Failed to query neighbors.");
                n = igraph_vector_int_size(neis);
                for (i = 0; i < n; i++) {
                    igraph_int_t nei = VECTOR(*neis)[i];
                    if (PARENT(nei) == 0) {
                        PARENT(nei) = actnode + 1;
                        IGRAPH_CHECK(igraph_vector_int_push_back(&bfs_queue, nei));
                    }
                }
            }  /* while t1 or t2 has no parent */
            /* Ok, now use PARENT to create the path */
            while (t1 != minvertex) {
                VECTOR(*cycle)[idx++] = t1;
                t1 = PARENT(t1) - 1;
            }
            VECTOR(*cycle)[idx] = minvertex;
            idx = mincycle - 1;
            while (t2 != minvertex) {
                VECTOR(*cycle)[idx--] = t2;
                t2 = PARENT(t2) - 1;
            }
        } /* anycycle */
    } /* cycle */
#undef PARENT

    igraph_vector_int_destroy(&bfs_queue);
    igraph_vector_int_destroy(&level);
    igraph_lazy_adjlist_destroy(&adjlist);
    IGRAPH_FINALLY_CLEAN(3);

    return IGRAPH_SUCCESS;
}
