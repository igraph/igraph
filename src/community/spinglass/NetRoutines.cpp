/*
   igraph library.
   Copyright (C) 2006-2012  Gabor Csardi <csardi.gabor@gmail.com>
   334 Harvard street, Cambridge, MA 02139 USA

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

/* The original version of this file was written by Jörg Reichardt
   The original copyright notice follows here */

/***************************************************************************
                          NetRoutines.cpp  -  description
                             -------------------
    begin                : Tue Oct 28 2003
    copyright            : (C) 2003 by Joerg Reichardt
    email                : reichardt@mitte
 ***************************************************************************/

/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/

#include "NetRoutines.h"
#include "NetDataTypes.h"

#include "igraph_types.h"
#include "igraph_adjlist.h"
#include "igraph_bitset.h"
#include "igraph_interface.h"

#include "core/exceptions.h"

/* Converts an igraph graph to the network representation used by the spinglass code.
 * That representation supports at most one link between any two vertices, and ignores
 * self-loops. Therefore, parallel edges, and in directed graphs also reciprocal edges, are
 * merged into a single link, whose weight is the sum of their weights. The link is created
 * at the position of the lowest-ID edge of the group, so for graphs without parallel or
 * reciprocal edges, the network is the same as without merging. Self-loops must have been
 * rejected by the caller. 'weights' may be NULL if 'use_weights' is false. */
igraph_error_t igraph_i_read_network_spinglass(
    const igraph_t *graph, const igraph_vector_t *weights,
    network *net, igraph_bool_t use_weights) {

    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);
    double sum_weight;
    igraph_inclist_t inclist;
    igraph_vector_int_t first_edge;
    igraph_vector_t link_weights;
    igraph_bitset_t is_first;

    /* For each edge that is the lowest-ID edge of its group, mark it in 'is_first' and
     * store the total weight of the group in 'link_weights'. */

    IGRAPH_VECTOR_INIT_FINALLY(&link_weights, ecount);
    IGRAPH_BITSET_INIT_FINALLY(&is_first, ecount);
    IGRAPH_CHECK(igraph_inclist_init(graph, &inclist, IGRAPH_ALL, IGRAPH_LOOPS_ONCE));
    IGRAPH_FINALLY(igraph_inclist_destroy, &inclist);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&first_edge, vcount);

    for (igraph_int_t v = 0; v < vcount; v++) {
        const igraph_vector_int_t *incs = igraph_inclist_get(&inclist, v);
        const igraph_int_t n = igraph_vector_int_size(incs);

        /* Only edges towards higher-ID neighbours are considered, so that each edge
         * is processed once. */
        for (igraph_int_t i = 0; i < n; i++) {
            const igraph_int_t e = VECTOR(*incs)[i];
            const igraph_int_t u = IGRAPH_OTHER(graph, e, v);
            if (u > v) {
                VECTOR(first_edge)[u] = e;
            }
        }
        for (igraph_int_t i = 0; i < n; i++) {
            const igraph_int_t e = VECTOR(*incs)[i];
            const igraph_int_t u = IGRAPH_OTHER(graph, e, v);
            if (u > v && e < VECTOR(first_edge)[u]) {
                VECTOR(first_edge)[u] = e;
            }
        }
        for (igraph_int_t i = 0; i < n; i++) {
            const igraph_int_t e = VECTOR(*incs)[i];
            const igraph_int_t u = IGRAPH_OTHER(graph, e, v);
            if (u > v) {
                const igraph_int_t f = VECTOR(first_edge)[u];
                IGRAPH_BIT_SET(is_first, f);
                VECTOR(link_weights)[f] += use_weights ? VECTOR(*weights)[e] : 1.0;
            }
        }
    }

    igraph_vector_int_destroy(&first_edge);
    igraph_inclist_destroy(&inclist);
    IGRAPH_FINALLY_CLEAN(2);

    /* Exceptions must be handled here, while link_weights and is_first are
       still alive. */
    IGRAPH_HANDLE_EXCEPTIONS_BEGIN;

    for (igraph_int_t vid = 0; vid < vcount; vid++) {
        char name[SPINGLASS_MAX_NAME_LEN];
        snprintf(name, sizeof(name) / sizeof(name[0]), "%" IGRAPH_PRId "", vid+1);
        net->node_list.Push(new NNode(vid, 0, &net->link_list, name));
    }

    sum_weight = 0.0;
    for (igraph_int_t eid = 0; eid < ecount; eid++) {
        if (IGRAPH_BIT_TEST(is_first, eid)) {
            NNode *node1 = net->node_list.Get(IGRAPH_FROM(graph, eid));
            NNode *node2 = net->node_list.Get(IGRAPH_TO(graph, eid));
            node1->Connect_To(node2, VECTOR(link_weights)[eid]);
        }
        sum_weight += use_weights ? VECTOR(*weights)[eid] : 1.0;
    }

    IGRAPH_HANDLE_EXCEPTIONS_END;

    net->sum_weights = sum_weight;

    igraph_bitset_destroy(&is_first);
    igraph_vector_destroy(&link_weights);
    IGRAPH_FINALLY_CLEAN(2);

    return IGRAPH_SUCCESS;
}
