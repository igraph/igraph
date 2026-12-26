/*
   igraph library.
   Copyright (C) 2010-2012  Gabor Csardi <csardi.gabor@gmail.com>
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

#include "igraph_cohesive_blocks.h"

#include "igraph_centrality.h"
#include "igraph_components.h"
#include "igraph_constructors.h"
#include "igraph_dqueue.h"
#include "igraph_interface.h"
#include "igraph_structural.h"

#include "core/interruption.h"
#include "flow/flow_internal.h"
#include "operators/subgraph.h"

/* This is kind of a BFS to find the components of the graph, after
 * deleting the vertices marked in 'excluded'.
 * These vertices are not put in the BFS queue, but they are added to
 * all neighboring components.
 */

static igraph_error_t igraph_i_cb_components(const igraph_t *graph,
                                  const igraph_vector_bool_t *excluded,
                                  igraph_vector_int_t *components,
                                  igraph_int_t *no,
                                  /* working area follows */
                                  igraph_vector_int_t *compid,
                                  igraph_dqueue_int_t *Q,
                                  igraph_vector_int_t *neis) {

    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_int_t i;
    igraph_int_t cno = 0;

    igraph_vector_int_clear(components);
    igraph_dqueue_int_clear(Q);
    IGRAPH_CHECK(igraph_vector_int_resize(compid, no_of_nodes));
    igraph_vector_int_null(compid);

    for (i = 0; i < no_of_nodes; i++) {

        if (VECTOR(*compid)[i])   {
            continue;
        }
        if (VECTOR(*excluded)[i]) {
            continue;
        }

        IGRAPH_CHECK(igraph_dqueue_int_push(Q, i));
        IGRAPH_CHECK(igraph_vector_int_push_back(components, i));
        VECTOR(*compid)[i] = ++cno;

        while (!igraph_dqueue_int_empty(Q)) {
            igraph_int_t node = igraph_dqueue_int_pop(Q);
            igraph_int_t j, n;
            IGRAPH_CHECK(igraph_neighbors(
                graph, neis, node, IGRAPH_ALL, IGRAPH_LOOPS, IGRAPH_MULTIPLE
            ));
            n = igraph_vector_int_size(neis);
            for (j = 0; j < n; j++) {
                igraph_int_t v = VECTOR(*neis)[j];
                if (VECTOR(*excluded)[v]) {
                    if (VECTOR(*compid)[v] != cno) {
                        VECTOR(*compid)[v] = cno;
                        IGRAPH_CHECK(igraph_vector_int_push_back(components, v));
                    }
                } else {
                    if (VECTOR(*compid)[v] == 0) {
                        VECTOR(*compid)[v] = cno; /* could be anything positive */
                        IGRAPH_CHECK(igraph_vector_int_push_back(components, v));
                        IGRAPH_CHECK(igraph_dqueue_int_push(Q, v));
                    }
                }
            }
        } /* while !igraph_dqueue_int_empty */

        IGRAPH_CHECK(igraph_vector_int_push_back(components, -1));

    } /* for i<no_of_nodes */

    *no = cno;

    return IGRAPH_SUCCESS;
}

/* Computes the vertex connectivity of a connected simple graph. */
static igraph_error_t igraph_i_cb_connectivity(const igraph_t *graph, igraph_int_t *conn) {
    igraph_bool_t is_biconnected;

    IGRAPH_CHECK(igraph_is_biconnected(graph, &is_biconnected));
    if (is_biconnected) {
        /* The connectivity is at least 2, unless there are only two vertices. Thus a
         * cut of size 2 is certain to be a minimum cut. Allowing this size avoids
         * most maximum flow computations. */
        igraph_vector_int_t cut;
        IGRAPH_VECTOR_INT_INIT_FINALLY(&cut, 0);
        IGRAPH_CHECK(igraph_i_small_vertex_cut(graph, /* k= */ 2, conn, &cut));
        igraph_vector_int_destroy(&cut);
        IGRAPH_FINALLY_CLEAN(1);
    } else {
        *conn = igraph_vcount(graph) > 1 ? 1 : 0;
    }

    return IGRAPH_SUCCESS;
}

/* Finds the maximal subsets of 'block' that induce a subgraph with a vertex
 * connectivity greater than 'k'. These sets are appended to 'blocks', and their
 * connectivities to 'cohesion'.
 *
 * 'block' must induce a subgraph with vertex connectivity 'k'.
 *
 * 'map' is a work area. It must have one element for each vertex of 'graph', all
 * of them -1. The same holds when the function returns successfully.
 *
 * We break up 'block' into smaller and smaller pieces, until no piece can be
 * separated by removing at most k vertices. When separating a piece by such a cut,
 * the vertices of the cut are kept in the resulting smaller pieces.
 *
 *  - No set is missed: removing at most k vertices does not disconnect a
 *    (k+1)-connected set, thus such a set is always fully contained in a piece.
 *  - All sets that we find are maximal and distinct: pieces that were separated by
 *    a cut have at most k vertices in common, but a (k+1)-connected set has at
 *    least k+2 vertices.
 *
 * A single cut in each step is sufficient. We must not use several cuts at the same
 * time: together, they may have more than k vertices, and may thus break up a
 * (k+1)-connected set.
 */
static igraph_error_t igraph_i_cb_split(const igraph_t *graph,
                                        const igraph_vector_int_t *block,
                                        igraph_int_t k,
                                        igraph_vector_int_list_t *blocks,
                                        igraph_vector_int_t *cohesion,
                                        igraph_vector_int_t *map) {

    igraph_vector_int_list_t pieces; /* pieces to process, in terms of the vertices of 'graph' */
    igraph_vector_int_list_t bicomponents;
    igraph_vector_int_t piece;       /* the current piece */
    igraph_vector_int_t invmap;      /* from the vertices of 'subgraph' to those of 'graph' */
    igraph_vector_int_t coreness, cut, components;
    igraph_vector_bool_t in_cut;
    /* work areas for igraph_i_cb_components() */
    igraph_vector_int_t compid, neis;
    igraph_dqueue_int_t bfs_queue;

    /* A (k+1)-connected set has at least k+2 vertices. */
    if (igraph_vector_int_size(block) < k + 2) {
        return IGRAPH_SUCCESS;
    }

    IGRAPH_VECTOR_INT_LIST_INIT_FINALLY(&pieces, 0);
    IGRAPH_VECTOR_INT_LIST_INIT_FINALLY(&bicomponents, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&piece, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&invmap, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&coreness, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&cut, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&components, 0);
    IGRAPH_VECTOR_BOOL_INIT_FINALLY(&in_cut, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&compid, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&neis, 0);
    IGRAPH_DQUEUE_INT_INIT_FINALLY(&bfs_queue, 0);

    IGRAPH_CHECK(igraph_vector_int_list_push_back_copy(&pieces, block));

    /* 'pieces' grows during the iteration */
    for (igraph_int_t i = 0; i < igraph_vector_int_list_size(&pieces); i++) {
        igraph_t subgraph;
        igraph_int_t vcount, component_count;

        IGRAPH_ALLOW_INTERRUPTION();

        /* Take the piece out of the list, as it is not needed there anymore. Free the
         * memory of the previous piece, as it would be kept in the list otherwise. */
        igraph_vector_int_clear(&piece);
        igraph_vector_int_resize_min(&piece);
        igraph_vector_int_swap(&piece, igraph_vector_int_list_get_ptr(&pieces, i));

        /* Reduce the piece to its (k+1)-core. All degrees are larger than k in the
         * sets that we are looking for. This takes at most two iterations. */
        while (true) {
            IGRAPH_CHECK(igraph_i_induced_subgraph_map(
                graph, &subgraph, igraph_vss_vector(&piece), IGRAPH_SUBGRAPH_AUTO,
                map, &invmap, /* map_is_prepared= */ true));
            IGRAPH_FINALLY(igraph_destroy, &subgraph);

            vcount = igraph_vcount(&subgraph);
            for (igraph_int_t j = 0; j < vcount; j++) {
                VECTOR(*map)[ VECTOR(invmap)[j] ] = -1;
            }

            IGRAPH_CHECK(igraph_coreness(&subgraph, &coreness, IGRAPH_ALL));
            igraph_vector_int_clear(&piece);
            for (igraph_int_t j = 0; j < vcount; j++) {
                if (VECTOR(coreness)[j] > k) {
                    IGRAPH_CHECK(igraph_vector_int_push_back(&piece, VECTOR(invmap)[j]));
                }
            }
            if (igraph_vector_int_size(&piece) == vcount) {
                break;
            }

            igraph_destroy(&subgraph);
            IGRAPH_FINALLY_CLEAN(1);
        }

        if (vcount < k + 2) {
            igraph_destroy(&subgraph);
            IGRAPH_FINALLY_CLEAN(1);
            continue;
        }

        /* First try to separate the piece without computing maximum flows, by
         * looking for connected components or cut vertices. */
        IGRAPH_CHECK(igraph_vector_bool_resize(&in_cut, vcount));
        igraph_vector_bool_null(&in_cut);
        igraph_vector_int_clear(&components);
        if (k == 0) {
            IGRAPH_CHECK(igraph_i_cb_components(&subgraph, &in_cut, &components, &component_count,
                                                &compid, &bfs_queue, &neis));
        } else {
            IGRAPH_CHECK(igraph_biconnected_components(&subgraph, &component_count, NULL, NULL,
                                                       &bicomponents, NULL));
            for (igraph_int_t j = 0; j < component_count; j++) {
                IGRAPH_CHECK(igraph_vector_int_append(
                    &components, igraph_vector_int_list_get_ptr(&bicomponents, j)));
                IGRAPH_CHECK(igraph_vector_int_push_back(&components, -1));
            }
        }

        if (component_count == 1) {
            igraph_int_t conn;

            if (k == 0) {
                IGRAPH_CHECK(igraph_i_cb_connectivity(&subgraph, &conn));
            } else {
                /* When k=1, the piece is biconnected, thus a cut of size 2 is certain to be
                 * a minimum cut. Allowing this size avoids most maximum flow computations. */
                IGRAPH_CHECK(igraph_i_small_vertex_cut(&subgraph, k == 1 ? 2 : k, &conn, &cut));
            }

            if (conn > k) {
                /* The piece cannot be separated, we found a block. */
                IGRAPH_CHECK(igraph_vector_int_list_push_back_copy(blocks, &piece));
                IGRAPH_CHECK(igraph_vector_int_push_back(cohesion, conn));
                igraph_vector_int_clear(&components);
            } else {
                for (igraph_int_t j = 0; j < conn; j++) {
                    VECTOR(in_cut)[ VECTOR(cut)[j] ] = true;
                }
                IGRAPH_CHECK(igraph_i_cb_components(&subgraph, &in_cut, &components, &component_count,
                                                    &compid, &bfs_queue, &neis));
            }
        }

        /* Add the newly created pieces to the list, unless they are too small. */
        const igraph_int_t components_size = igraph_vector_int_size(&components);
        igraph_vector_int_clear(&piece);
        for (igraph_int_t j = 0; j < components_size; j++) {
            const igraph_int_t vertex = VECTOR(components)[j];
            if (vertex >= 0) {
                IGRAPH_CHECK(igraph_vector_int_push_back(&piece, VECTOR(invmap)[vertex]));
            } else {
                if (igraph_vector_int_size(&piece) >= k + 2) {
                    IGRAPH_CHECK(igraph_vector_int_list_push_back_copy(&pieces, &piece));
                }
                igraph_vector_int_clear(&piece);
            }
        }

        igraph_destroy(&subgraph);
        IGRAPH_FINALLY_CLEAN(1);
    }

    igraph_dqueue_int_destroy(&bfs_queue);
    igraph_vector_int_destroy(&neis);
    igraph_vector_int_destroy(&compid);
    igraph_vector_bool_destroy(&in_cut);
    igraph_vector_int_destroy(&components);
    igraph_vector_int_destroy(&cut);
    igraph_vector_int_destroy(&coreness);
    igraph_vector_int_destroy(&invmap);
    igraph_vector_int_destroy(&piece);
    igraph_vector_int_list_destroy(&bicomponents);
    igraph_vector_int_list_destroy(&pieces);
    IGRAPH_FINALLY_CLEAN(11);

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_cohesive_blocks
 * \brief Identifies the hierarchical cohesive block structure of a graph.
 *
 * Cohesive blocking is a method of determining hierarchical subsets of
 * graph vertices based on their structural cohesion (or vertex
 * connectivity). For a given graph \c G, a subset of its vertices
 * \c S is said to be maximally <code>k</code>-cohesive if the subgraph induced
 * by \c S has vertex connectivity \c k, and there is no proper superset of \c S
 * with vertex connectivity greater than or equal to \c k.
 * Cohesive blocking is a process through which, given a
 * <code>k</code>-cohesive set of vertices, maximally <code>l</code>-cohesive subsets are
 * recursively identified with \c l &gt; \c k. Thus a hierarchy of vertex subsets
 * is found, with the entire graph \c G at its root.
 *
 * </para><para>
 * This function implements cohesive blocking and
 * calculates the complete cohesive block hierarchy of a graph.
 *
 * </para><para>
 * See the following reference for details:
 *
 * </para><para>
 * J. Moody and D. R. White. Structural
 * cohesion and embeddedness: A hierarchical concept of social
 * groups. American Sociological Review, 68(1):103–127, Feb 2003.
 * https://doi.org/10.2307/3088904
 *
 * \param graph The input graph. It must be undirected and simple. See
 *    \ref igraph_is_simple().
 * \param blocks If not a null pointer, then it must be an initialized
 *    list of integer vectors; the cohesive blocks will be stored here.
 *    Each block is encoded with a vector of type \ref igraph_vector_int_t that
 *    contains the vertex IDs of the block. The first block is always the
 *    entire graph, and each block appears after its parent. Otherwise, the
 *    order of blocks is not specified.
 * \param cohesion If not a null pointer, then it must be an initialized
 *    vector and the cohesion of the blocks is stored here, in the same
 *    order as the blocks in the \p blocks vector list.
 * \param parent If not a null pointer, then it must be an initialized
 *    vector and the block hierarchy is stored here. For each block, the
 *    ID (i.e. the position in the \p blocks vector list) of its
 *    parent block is stored. For the top block in the hierarchy,
 *    <code>-1</code> is stored.
 * \param block_tree If not a null pointer, then it must be a pointer
 *    to an uninitialized graph, and the block hierarchy is stored
 *    here as an igraph graph. The vertex IDs correspond to the order
 *    of the blocks in the \p blocks vector.
 * \return Error code.
 *
 * Time complexity: at most O(d |V| (|V| + d^2) F), where |V| is the number of
 * vertices, d is the degeneracy of the graph, i.e. its largest coreness, and F is
 * the time needed for one maximum flow computation, see \ref igraph_maxflow_value().
 *
 * \sa \ref igraph_vertex_connectivity(), \ref igraph_biconnected_components(),
 * \ref igraph_coreness().
 *
 * \example examples/simple/cohesive_blocks.c
 */

igraph_error_t igraph_cohesive_blocks(const igraph_t *graph,
                           igraph_vector_int_list_t *blocks,
                           igraph_vector_int_t *cohesion,
                           igraph_vector_int_t *parent,
                           igraph_t *block_tree) {

    const igraph_int_t vcount = igraph_vcount(graph);
    igraph_vector_int_list_t my_blocks;
    igraph_vector_int_t my_cohesion, my_parent;
    igraph_vector_int_t block, map;
    igraph_int_t conn = 0;
    igraph_bool_t is_simple, is_connected;

    if (igraph_is_directed(graph)) {
        IGRAPH_ERROR("Cohesive blocking only works on undirected graphs.",
                     IGRAPH_EINVAL);
    }

    IGRAPH_CHECK(igraph_is_simple(graph, &is_simple, IGRAPH_DIRECTED));
    if (!is_simple) {
        IGRAPH_ERROR("Cohesive blocking only works on simple graphs.",
                     IGRAPH_EINVAL);
    }

    IGRAPH_VECTOR_INT_LIST_INIT_FINALLY(&my_blocks, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&my_cohesion, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&my_parent, 0);
    IGRAPH_CHECK(igraph_vector_int_init_range(&block, 0, vcount));
    IGRAPH_FINALLY(igraph_vector_int_destroy, &block);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&map, vcount);
    igraph_vector_int_fill(&map, -1);

    /* The first block is the entire graph. */
    IGRAPH_CHECK(igraph_is_connected(graph, &is_connected, IGRAPH_WEAK));
    if (is_connected) {
        IGRAPH_CHECK(igraph_i_cb_connectivity(graph, &conn));
    }
    IGRAPH_CHECK(igraph_vector_int_list_push_back_copy(&my_blocks, &block));
    IGRAPH_CHECK(igraph_vector_int_push_back(&my_cohesion, conn));
    IGRAPH_CHECK(igraph_vector_int_push_back(&my_parent, -1));

    /* Find the children of each block. These are added to the end of 'my_blocks',
     * thus parents always precede their children. */
    for (igraph_int_t i = 0; i < igraph_vector_int_list_size(&my_blocks); i++) {
        /* Work with a copy, as pointers into the list become invalid when it grows. */
        IGRAPH_CHECK(igraph_vector_int_update(&block, igraph_vector_int_list_get_ptr(&my_blocks, i)));
        IGRAPH_CHECK(igraph_i_cb_split(graph, &block, VECTOR(my_cohesion)[i],
                                       &my_blocks, &my_cohesion, &map));

        const igraph_int_t block_count = igraph_vector_int_list_size(&my_blocks);
        while (igraph_vector_int_size(&my_parent) < block_count) {
            IGRAPH_CHECK(igraph_vector_int_push_back(&my_parent, i));
        }
    }

    igraph_vector_int_destroy(&map);
    igraph_vector_int_destroy(&block);
    IGRAPH_FINALLY_CLEAN(2);

    /* Return the results. The block tree comes last so that
     * nothing can fail after it was created. */
    if (cohesion) {
        IGRAPH_CHECK(igraph_vector_int_update(cohesion, &my_cohesion));
    }
    if (parent) {
        IGRAPH_CHECK(igraph_vector_int_update(parent, &my_parent));
    }
    if (block_tree) {
        const igraph_int_t block_count = igraph_vector_int_list_size(&my_blocks);
        igraph_vector_int_t edges;

        IGRAPH_VECTOR_INT_INIT_FINALLY(&edges, 2 * (block_count - 1));
        for (igraph_int_t i = 1; i < block_count; i++) {
            VECTOR(edges)[2 * i - 2] = VECTOR(my_parent)[i];
            VECTOR(edges)[2 * i - 1] = i;
        }
        IGRAPH_CHECK(igraph_create(block_tree, &edges, block_count, IGRAPH_DIRECTED));
        igraph_vector_int_destroy(&edges);
        IGRAPH_FINALLY_CLEAN(1);
    }
    if (blocks) {
        igraph_vector_int_list_swap(blocks, &my_blocks);
    }

    igraph_vector_int_destroy(&my_parent);
    igraph_vector_int_destroy(&my_cohesion);
    igraph_vector_int_list_destroy(&my_blocks);
    IGRAPH_FINALLY_CLEAN(3);

    return IGRAPH_SUCCESS;
}
