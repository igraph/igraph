/*
   igraph library.
   Copyright (C) 2005-2012  Gabor Csardi <csardi.gabor@gmail.com>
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

#include "igraph_structural.h"

#include "igraph_interface.h"

/**
 * \function igraph_is_simple
 * \brief Decides whether the input graph is a simple graph.
 *
 * A graph is a simple graph if it does not contain loop edges and
 * multiple edges.
 *
 * \param graph The input graph.
 * \param res Pointer to a boolean constant, the result
 *     is stored here.
 * \param directed Whether to consider the directions of edges. \c IGRAPH_UNDIRECTED
 *     means that edge directions will be ignored and a directed graph with at
 *     least one mutual edge pair will be considered non-simple. \c IGRAPH_DIRECTED
 *     means that edge directions will be considered. Ignored for
 *     undirected graphs.
 * \return Error code.
 *
 * \sa \ref igraph_is_loop() and \ref igraph_is_multiple() to
 * find the loops and multiple edges, \ref igraph_simplify() to
 * get rid of them, or \ref igraph_has_multiple() to decide whether
 * there is at least one multiple edge.
 *
 * Time complexity: O(|V|+|E|).
 */
igraph_error_t igraph_is_simple(const igraph_t *graph, igraph_bool_t *res, igraph_bool_t directed) {
    igraph_bool_t found;

    *res = false;

    /* The functions called below return immediately when their result is cached.
     * If the graph is already known to have multi-edges, do not look for self-loops. */
    if (igraph_i_property_cache_has(graph, IGRAPH_PROP_HAS_MULTI) &&
        igraph_i_property_cache_get_bool(graph, IGRAPH_PROP_HAS_MULTI)) {
        return IGRAPH_SUCCESS;
    }

    IGRAPH_CHECK(igraph_has_loop(graph, &found));
    if (found) {
        return IGRAPH_SUCCESS;
    }

    IGRAPH_CHECK(igraph_has_multiple(graph, &found));
    if (found) {
        return IGRAPH_SUCCESS;
    }

    /* When ignoring the directions of directed edges, mutual edges become multi-edges. */
    if (!directed && igraph_is_directed(graph)) {
        IGRAPH_CHECK(igraph_has_mutual(graph, &found, IGRAPH_NO_LOOPS));
        if (found) {
            return IGRAPH_SUCCESS;
        }
    }

    *res = true;

    return IGRAPH_SUCCESS;
}
