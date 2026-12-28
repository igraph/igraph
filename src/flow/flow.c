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

#include "igraph_flow.h"

#include "igraph_adjlist.h"
#include "igraph_components.h"
#include "igraph_conversion.h"
#include "igraph_constants.h"
#include "igraph_constructors.h"
#include "igraph_cycles.h"
#include "igraph_dqueue.h"
#include "igraph_error.h"
#include "igraph_interface.h"
#include "igraph_progress.h"
#include "igraph_operators.h"
#include "igraph_structural.h"

#include "core/buckets.h"
#include "core/cutheap.h"
#include "core/interruption.h"
#include "flow/flow_internal.h"
#include "graph/internal.h"
#include "math/safe_intop.h"

#include <math.h>

/*
 * Some general remarks about the functions in this file.
 *
 * The following measures can be calculated:
 * ( 1) s-t maximum flow value, directed graph
 * ( 2) s-t maximum flow value, undirected graph
 * ( 3) s-t maximum flow, directed graph
 * ( 4) s-t maximum flow, undirected graph
 * ( 5) s-t minimum cut value, directed graph
 * ( 6) s-t minimum cut value, undirected graph
 * ( 7) minimum cut value, directed graph
 * ( 8) minimum cut value, undirected graph
 * ( 9) s-t minimum cut, directed graph
 * (10) s-t minimum cut, undirected graph
 * (11) minimum cut, directed graph
 * (12) minimum cut, undirected graph
 * (13) s-t edge connectivity, directed graph
 * (14) s-t edge connectivity, undirected graph
 * (15) edge connectivity, directed graph
 * (16) edge connectivity, undirected graph
 * (17) s-t vertex connectivity, directed graph
 * (18) s-t vertex connectivity, undirected graph
 * (19) vertex connectivity, directed graph
 * (20) vertex connectivity, undirected graph
 * (21) s-t number of edge disjoint paths, directed graph
 * (22) s-t number of edge disjoint paths, undirected graph
 * (23) s-t number of vertex disjoint paths, directed graph
 * (24) s-t number of vertex disjoint paths, undirected graph
 * (25) graph adhesion, directed graph
 * (26) graph adhesion, undirected graph
 * (27) graph cohesion, directed graph
 * (28) graph cohesion, undirected graph
 *
 * This is how they are calculated:
 * ( 1) igraph_maxflow_value, calls igraph_maxflow.
 * ( 2) igraph_maxflow_value, calls igraph_maxflow, this calls
 *      igraph_i_maxflow_undirected. This transforms the graph into a
 *      directed graph, including two mutual edges instead of every
 *      undirected edge, then igraph_maxflow is called again with the
 *      directed graph.
 * ( 3) igraph_maxflow, does the push-relabel algorithm, optionally
 *      calculates the cut, the partitions and the flow itself.
 * ( 4) igraph_maxflow calls igraph_i_maxflow_undirected, this converts
 *      the undirected graph into a directed one, adding two mutual edges
 *      for each undirected edge, then igraph_maxflow is called again,
 *      with the directed graph. After igraph_maxflow returns, we need
 *      to edit the flow (and the cut) to make it sense for the
 *      original graph.
 * ( 5) igraph_st_mincut_value, we just call igraph_maxflow_value
 * ( 6) igraph_st_mincut_value, we just call igraph_maxflow_value
 * ( 7) igraph_mincut_value, we call igraph_maxflow_value (|V|-1)*2
 *      times, from vertex 0 to all other vertices and from all other
 *      vertices to vertex 0
 * ( 8) We call igraph_i_mincut_value_undirected, that calls
 *      igraph_i_mincut_undirected with partition=partition2=cut=NULL
 *      The Stoer-Wagner algorithm is used.
 * ( 9) igraph_st_mincut, just calls igraph_maxflow.
 * (10) igraph_st_mincut, just calls igraph_maxflow.
 * (11) igraph_mincut, calls igraph_i_mincut_directed, which runs
 *      the maximum flow algorithm 2(|V|-1) times, from vertex zero to
 *      and from all other vertices and stores the smallest cut.
 * (12) igraph_mincut, igraph_i_mincut_undirected is called,
 *      this is the Stoer-Wagner algorithm
 * (13) We just call igraph_maxflow_value, back to (1)
 * (14) We just call igraph_maxflow_value, back to (2)
 * (15) We just call igraph_mincut_value (possibly after some basic
 *      checks). Back to (7)
 * (16) We just call igraph_mincut_value (possibly after some basic
 *      checks). Back to (8).
 * (17) We call igraph_i_st_vertex_connectivity_directed.
 *      That creates a new graph with 2*|V| vertices and smartly chosen
 *      edges, so that the s-t edge connectivity of this graph is the
 *      same as the s-t vertex connectivity of the original graph.
 *      So finally it calls igraph_maxflow_value, go to (1)
 * (18) We call igraph_i_st_vertex_connectivity_undirected.
 *      We convert the graph to a directed one,
 *      IGRAPH_TO_DIRECTED_MUTUAL method. Then we call
 *      igraph_i_st_vertex_connectivity_directed, see (17).
 * (19) We call igraph_i_vertex_connectivity_directed.
 *      That creates a new graph similarly to (17), and runs the
 *      maximum flow algorithm for some of the vertex pairs.
 * (20) We call igraph_i_small_vertex_cut. That creates a new graph
 *      similarly to (17), and runs the maximum flow algorithm for
 *      some of the vertex pairs.
 * (21) igraph_edge_disjoint_paths, we just call igraph_maxflow_value, (1).
 * (22) igraph_edge_disjoint_paths, we just call igraph_maxflow_value, (2).
 * (23) igraph_vertex_disjoint_paths, if there is a connection between
 *      the two vertices, then we remove that (or all of them if there
 *      are many), as this could mess up vertex connectivity
 *      calculation. The we call
 *      igraph_i_st_vertex_connectivity_directed, see (19).
 * (24) igraph_vertex_disjoint_paths, if there is a connection between
 *      the two vertices, then we remove that (or all of them if there
 *      are many), as this could mess up vertex connectivity
 *      calculation. The we call
 *      igraph_i_st_vertex_connectivity_undirected, see (20).
 * (25) We just call igraph_edge_connectivity, see (15).
 * (26) We just call igraph_edge_connectivity, see (16).
 * (27) We just call igraph_vertex_connectivity, see (19).
 * (28) We just call igraph_vertex_connectivity, see (20).
 */

/*
 * This is an internal function that calculates the maximum flow value
 * on undirected graphs, either for an s-t vertex pair or for the
 * graph (i.e. all vertex pairs).
 *
 * It does it by converting the undirected graph to a corresponding
 * directed graph, including reciprocal directed edges instead of each
 * undirected edge.
 */

static igraph_error_t igraph_i_maxflow(
        const igraph_t *graph, igraph_real_t *value,
        igraph_vector_t *flow, igraph_vector_int_t *cut,
        igraph_vector_int_t *partition, igraph_vector_int_t *partition2,
        igraph_int_t source, igraph_int_t target,
        const igraph_vector_t *capacity,
        igraph_maxflow_stats_t *stats);

/*
 * Checks that 'capacity' has one entry per edge of 'graph', and that
 * no entry is NaN or negative. 'capacity' may be NULL, which stands for
 * unit capacities and is always valid.
 */
static igraph_error_t igraph_i_check_capacity(
        const igraph_t *graph, const igraph_vector_t *capacity) {

    if (capacity == NULL) {
        return IGRAPH_SUCCESS;
    }

    const igraph_int_t ecount = igraph_ecount(graph);

    if (igraph_vector_size(capacity) != ecount) {
        IGRAPH_ERRORF("Capacity vector length (%" IGRAPH_PRId ") does not match the number of edges (%" IGRAPH_PRId ").",
                      IGRAPH_EINVAL, igraph_vector_size(capacity), ecount);
    }
    if (ecount > 0) {
        const igraph_real_t min = igraph_vector_min(capacity);
        if (min < 0) {
            IGRAPH_ERRORF("Capacities must not be negative, got %g.", IGRAPH_EINVAL, min);
        } else if (isnan(min)) {
            IGRAPH_ERROR("Capacities must not be NaN.", IGRAPH_EINVAL);
        }
    }

    return IGRAPH_SUCCESS;
}

static igraph_error_t igraph_i_maxflow_undirected(
        const igraph_t *graph,
        igraph_real_t *value,
        igraph_vector_t *flow,
        igraph_vector_int_t *cut,
        igraph_vector_int_t *partition,
        igraph_vector_int_t *partition2,
        igraph_int_t source,
        igraph_int_t target,
        const igraph_vector_t *capacity,
        igraph_maxflow_stats_t *stats) {

    const igraph_int_t no_of_edges = igraph_ecount(graph);
    const igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_vector_int_t edges;
    igraph_vector_t newcapacity;
    igraph_t newgraph;
    igraph_int_t size;

    /* We need to convert this to directed by hand, since we need to be
       sure that the edge IDs will be handled properly to build the new
       capacity vector. */

    IGRAPH_VECTOR_INT_INIT_FINALLY(&edges, 0);
    IGRAPH_VECTOR_INIT_FINALLY(&newcapacity, no_of_edges * 2);
    IGRAPH_SAFE_MULT(no_of_edges, 4, &size);
    IGRAPH_CHECK(igraph_vector_int_reserve(&edges, size));
    IGRAPH_CHECK(igraph_get_edgelist(graph, &edges, 0));
    IGRAPH_CHECK(igraph_vector_int_resize(&edges, size));
    for (igraph_int_t i = 0; i < no_of_edges; i++) {
        VECTOR(edges)[no_of_edges * 2 + i * 2] = VECTOR(edges)[i * 2 + 1];
        VECTOR(edges)[no_of_edges * 2 + i * 2 + 1] = VECTOR(edges)[i * 2];
        VECTOR(newcapacity)[i] = VECTOR(newcapacity)[no_of_edges + i] =
                                     capacity ? VECTOR(*capacity)[i] : 1.0;
    }

    IGRAPH_CHECK(igraph_create(&newgraph, &edges, no_of_nodes, IGRAPH_DIRECTED));
    IGRAPH_FINALLY(igraph_destroy, &newgraph);

    IGRAPH_CHECK(igraph_i_maxflow(&newgraph, value, flow, cut, partition,
                                  partition2, source, target, &newcapacity, stats));

    if (cut) {
        igraph_int_t cs = igraph_vector_int_size(cut);
        for (igraph_int_t i = 0; i < cs; i++) {
            if (VECTOR(*cut)[i] >= no_of_edges) {
                VECTOR(*cut)[i] -= no_of_edges;
            }
        }
    }

    /* The flow has one non-zero value for each real-nonreal edge pair,
       by definition, we convert it to a positive-negative vector. If
       for an edge the flow is negative that means that it is going
       from the bigger vertex ID to the smaller one. For positive
       values the direction is the opposite. */
    if (flow) {
        for (igraph_int_t i = 0; i < no_of_edges; i++) {
            VECTOR(*flow)[i] -= VECTOR(*flow)[i + no_of_edges];
        }
        IGRAPH_CHECK(igraph_vector_resize(flow, no_of_edges));
    }

    igraph_destroy(&newgraph);
    igraph_vector_int_destroy(&edges);
    igraph_vector_destroy(&newcapacity);
    IGRAPH_FINALLY_CLEAN(3);

    return IGRAPH_SUCCESS;
}

#define FIRST(i)       (VECTOR(*first)[(i)])
#define LAST(i)        (VECTOR(*first)[(i)+1])
#define CURRENT(i)     (VECTOR(*current)[(i)])
#define RESCAP(i)      (VECTOR(*rescap)[(i)])
#define REV(i)         (VECTOR(*rev)[(i)])
#define HEAD(i)        (VECTOR(*to)[(i)])
#define EXCESS(i)      (VECTOR(*excess)[(i)])
#define DIST(i)        (VECTOR(*distance)[(i)])
#define DISCHARGE(v)   (igraph_i_mf_discharge((v), &current, &first, &rescap, \
                        &to, &distance, &excess,        \
                        no_of_nodes, source, target,    \
                        &buckets, &ibuckets,        \
                        &rev, stats, &npushsince,       \
                        &nrelabelsince))
#define PUSH(v,e,n)    (igraph_i_mf_push((v), (e), (n), current, rescap,      \
                        excess, target, source, buckets,     \
                        ibuckets, distance, rev, stats,      \
                        npushsince))
#define RELABEL(v)     (igraph_i_mf_relabel((v), no_of_nodes, distance,       \
                        first, rescap, to, current,       \
                        stats, nrelabelsince))
#define GAP(b)         (igraph_i_mf_gap((b), stats, buckets, ibuckets,        \
                                        no_of_nodes, distance))
#define BFS()          (igraph_i_mf_bfs(&bfsq, source, target, no_of_nodes,   \
                                        &buckets, &ibuckets, &distance,       \
                                        &first, &current, &to, &excess,       \
                                        &rescap, &rev))

static void igraph_i_mf_gap(igraph_int_t b, igraph_maxflow_stats_t *stats,
                            igraph_buckets_t *buckets, igraph_dbuckets_t *ibuckets,
                            igraph_int_t no_of_nodes,
                            igraph_vector_int_t *distance) {

    IGRAPH_UNUSED(buckets);

    igraph_int_t bo;
    (stats->nogap)++;
    for (bo = b + 1; bo <= no_of_nodes; bo++) {
        while (!igraph_dbuckets_empty_bucket(ibuckets, bo)) {
            igraph_int_t n = igraph_dbuckets_pop(ibuckets, bo);
            (stats->nogapnodes)++;
            DIST(n) = no_of_nodes;
        }
    }
}

static void igraph_i_mf_relabel(igraph_int_t v, igraph_int_t no_of_nodes,
                                igraph_vector_int_t *distance,
                                igraph_vector_int_t *first,
                                igraph_vector_t *rescap, igraph_vector_int_t *to,
                                igraph_vector_int_t *current,
                                igraph_maxflow_stats_t *stats, igraph_int_t *nrelabelsince) {

    igraph_int_t min = no_of_nodes;
    igraph_int_t k, l, min_edge = 0;
    (stats->norelabel)++; (*nrelabelsince)++;
    DIST(v) = no_of_nodes;
    for (k = FIRST(v), l = LAST(v); k < l; k++) {
        if (RESCAP(k) > 0 && DIST(HEAD(k)) < min) {
            min = DIST(HEAD(k));
            min_edge = k;
        }
    }
    min++;
    if (min < no_of_nodes) {
        DIST(v) = min;
        CURRENT(v) = min_edge;
    }
}

static void igraph_i_mf_push(igraph_int_t v, igraph_int_t e, igraph_int_t n,
                             igraph_vector_int_t *current,
                             igraph_vector_t *rescap, igraph_vector_t *excess,
                             igraph_int_t target, igraph_int_t source,
                             igraph_buckets_t *buckets, igraph_dbuckets_t *ibuckets,
                             igraph_vector_int_t *distance,
                             igraph_vector_int_t *rev, igraph_maxflow_stats_t *stats,
                             igraph_int_t *npushsince) {

    IGRAPH_UNUSED(current);
    IGRAPH_UNUSED(source);

    igraph_real_t delta =
        RESCAP(e) < EXCESS(v) ? RESCAP(e) : EXCESS(v);
    (stats->nopush)++; (*npushsince)++;
    if (EXCESS(n) == 0 && n != target) {
        igraph_dbuckets_delete(ibuckets, DIST(n), n);
        igraph_buckets_add(buckets, DIST(n), n);
    }
    RESCAP(e) -= delta;
    RESCAP(REV(e)) += delta;
    EXCESS(n) += delta;
    EXCESS(v) -= delta;
}

static void igraph_i_mf_discharge(igraph_int_t v,
                                  igraph_vector_int_t *current,
                                  igraph_vector_int_t *first,
                                  igraph_vector_t *rescap,
                                  igraph_vector_int_t *to,
                                  igraph_vector_int_t *distance,
                                  igraph_vector_t *excess,
                                  igraph_int_t no_of_nodes, igraph_int_t source,
                                  igraph_int_t target, igraph_buckets_t *buckets,
                                  igraph_dbuckets_t *ibuckets,
                                  igraph_vector_int_t *rev,
                                  igraph_maxflow_stats_t *stats,
                                  igraph_int_t *npushsince, igraph_int_t *nrelabelsince) {

    do {
        igraph_int_t i;
        igraph_int_t start = CURRENT(v);
        igraph_int_t stop = LAST(v);
        for (i = start; i < stop; i++) {
            if (RESCAP(i) > 0) {
                igraph_int_t nei = HEAD(i);
                if (DIST(v) == DIST(nei) + 1) {
                    PUSH((v), i, nei);
                    if (EXCESS(v) == 0) {
                        break;
                    }
                }
            }
        }
        if (i == stop) {
            igraph_int_t origdist = DIST(v);
            RELABEL(v);
            if (igraph_buckets_empty_bucket(buckets, origdist) &&
                igraph_dbuckets_empty_bucket(ibuckets, origdist)) {
                GAP(origdist);
            }
            if (DIST(v) == no_of_nodes) {
                break;
            }
        } else {
            CURRENT(v) = i;
            igraph_dbuckets_add(ibuckets, DIST(v), v);
            break;
        }
    } while (1);
}

static igraph_error_t igraph_i_mf_bfs(igraph_dqueue_int_t *bfsq,
                                      igraph_int_t source, igraph_int_t target,
                                      igraph_int_t no_of_nodes, igraph_buckets_t *buckets,
                                      igraph_dbuckets_t *ibuckets,
                                      igraph_vector_int_t *distance,
                                      igraph_vector_int_t *first, igraph_vector_int_t *current,
                                      igraph_vector_int_t *to, igraph_vector_t *excess,
                                      igraph_vector_t *rescap, igraph_vector_int_t *rev) {

    igraph_int_t k, l;

    IGRAPH_UNUSED(source);

    igraph_buckets_clear(buckets);
    igraph_dbuckets_clear(ibuckets);
    igraph_vector_int_fill(distance, no_of_nodes);
    DIST(target) = 0;

    IGRAPH_CHECK(igraph_dqueue_int_push(bfsq, target));
    while (!igraph_dqueue_int_empty(bfsq)) {
        igraph_int_t node = igraph_dqueue_int_pop(bfsq);
        igraph_int_t ndist = DIST(node) + 1;
        for (k = FIRST(node), l = LAST(node); k < l; k++) {
            if (RESCAP(REV(k)) > 0) {
                igraph_int_t nei = HEAD(k);
                if (DIST(nei) == no_of_nodes) {
                    DIST(nei) = ndist;
                    CURRENT(nei) = FIRST(nei);
                    if (EXCESS(nei) > 0) {
                        igraph_buckets_add(buckets, ndist, nei);
                    } else {
                        igraph_dbuckets_add(ibuckets, ndist, nei);
                    }
                    IGRAPH_CHECK(igraph_dqueue_int_push(bfsq, nei));
                }
            }
        }
    }

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_maxflow
 * \brief Maximum network flow between a pair of vertices.
 *
 * This function implements the Goldberg-Tarjan algorithm for
 * calculating the value of the maximum flow in a directed or undirected
 * graph. The algorithm was given in Andrew V. Goldberg, Robert
 * E. Tarjan: A New Approach to the Maximum-Flow Problem, Journal of
 * the ACM, 35(4), 921-940, 1988
 * https://doi.org/10.1145/48014.61051.
 *
 * </para><para>
 * The input of the function is a graph, a vector
 * of real numbers giving the capacity of the edges and two vertices
 * of the graph, the source and the target. A flow is a function
 * assigning positive real numbers to the edges and satisfying two
 * requirements: (1) the flow value is less than the capacity of the
 * edge and (2) at each vertex except the source and the target, the
 * incoming flow (i.e. the sum of the flow on the incoming edges) is
 * the same as the outgoing flow (i.e. the sum of the flow on the
 * outgoing edges). The value of the flow is the incoming flow at the
 * target vertex. The maximum flow is the flow with the maximum
 * value.
 *
 * \param graph The input graph, either directed or undirected.
 * \param value Pointer to a real number, the value of the maximum
 *        will be placed here, unless it is a null pointer.
 * \param flow If not a null pointer, then it must be a pointer to an
 *        initialized vector. The vector will be resized, and the flow
 *        on each edge will be placed in it, in the order of the edge
 *        IDs. For undirected graphs this argument is a bit trickier,
 *        since for these the flow direction is not predetermined by
 *        the edge direction. For these graphs the elements of the
 *        \p flow vector can be negative, this means that the flow
 *        goes from the bigger vertex ID to the smaller one. Positive
 *        values mean that the flow goes from the smaller vertex ID to
 *        the bigger one.
 * \param cut A null pointer or a pointer to an initialized vector.
 *        If not a null pointer, then the minimum cut corresponding to
 *        the maximum flow is stored here, i.e. all edge IDs that are
 *        part of the minimum cut are stored in the vector.
 * \param partition A null pointer or a pointer to an initialized
 *        vector. If not a null pointer, then the first partition of
 *        the minimum cut that corresponds to the maximum flow will be
 *        placed here. The first partition is always the one that
 *        contains the source vertex.
 * \param partition2 A null pointer or a pointer to an initialized
 *        vector. If not a null pointer, then the second partition of
 *        the minimum cut that corresponds to the maximum flow will be
 *        placed here. The second partition is always the one that
 *        contains the target vertex.
 * \param source The ID of the source vertex.
 * \param target The ID of the target vertex.
 * \param capacity Vector containing the capacity of the edges. Capacities
 *        must be non-negative. If \c NULL, then every edge is considered
 *        to have capacity 1.
 * \param stats Counts of the number of different operations
 *        performed by the algorithm are stored here.
 * \return Error code.
 *
 * Time complexity: O(|V|^3). In practice it is much faster, but I
 * cannot prove a better lower bound for the data structure I've
 * used. In fact, this implementation runs much faster than the
 * \c hi_pr implementation discussed in
 * B. V. Cherkassky and A. V. Goldberg: On implementing the
 * push-relabel method for the maximum flow problem, (Algorithmica,
 * 19:390--410, 1997) on all the graph classes I've tried.
 * https://doi.org/10.1007/PL00009180
 *
 * \sa \ref igraph_mincut_value(), \ref igraph_edge_connectivity(),
 * \ref igraph_vertex_connectivity() for
 * properties based on the maximum flow.
 *
 * \example examples/simple/flow.c
 * \example examples/simple/flow2.c
 */

igraph_error_t igraph_maxflow(const igraph_t *graph, igraph_real_t *value,
                              igraph_vector_t *flow, igraph_vector_int_t *cut,
                              igraph_vector_int_t *partition, igraph_vector_int_t *partition2,
                              igraph_int_t source, igraph_int_t target,
                              const igraph_vector_t *capacity,
                              igraph_maxflow_stats_t *stats) {

    const igraph_int_t vcount = igraph_vcount(graph);

    if (source < 0 || source >= vcount || target < 0 || target >= vcount) {
        IGRAPH_ERROR("Invalid source or target vertex.", IGRAPH_EINVVID);
    }
    if (source == target) {
        IGRAPH_ERROR("Source and target vertices are the same.", IGRAPH_EINVAL);
    }
    IGRAPH_CHECK(igraph_i_check_capacity(graph, capacity));

    return igraph_i_maxflow(graph, value, flow, cut, partition, partition2,
                            source, target, capacity, stats);
}

/*
 * Implementation of igraph_maxflow() without input validation. Callers
 * must ensure that 'source' and 'target' are valid and distinct, and that
 * 'capacity' passes igraph_i_check_capacity(). This lets functions that
 * compute many flows with the same capacities validate them only once.
 * 'value', 'flow', 'cut', 'partition', 'partition2', 'capacity' and
 * 'stats' may be NULL.
 */
static igraph_error_t igraph_i_maxflow(
        const igraph_t *graph, igraph_real_t *value,
        igraph_vector_t *flow, igraph_vector_int_t *cut,
        igraph_vector_int_t *partition, igraph_vector_int_t *partition2,
        igraph_int_t source, igraph_int_t target,
        const igraph_vector_t *capacity,
        igraph_maxflow_stats_t *stats) {

    const igraph_int_t no_of_nodes = igraph_vcount(graph);
    const igraph_int_t no_of_orig_edges = igraph_ecount(graph);
    const igraph_int_t no_of_edges = 2 * no_of_orig_edges;

    igraph_vector_t rescap, excess;
    igraph_vector_int_t from, to, rev, distance;
    igraph_vector_int_t edges, rank;
    igraph_vector_int_t current, first;
    igraph_buckets_t buckets;
    igraph_dbuckets_t ibuckets;

    igraph_dqueue_int_t bfsq;

    igraph_int_t idx;
    igraph_int_t npushsince = 0, nrelabelsince = 0;

    igraph_maxflow_stats_t local_stats;   /* used if the user passed a null pointer for stats */

    if (stats == NULL) {
        stats = &local_stats;
    }

    if (!igraph_is_directed(graph)) {
        IGRAPH_CHECK(igraph_i_maxflow_undirected(graph, value, flow, cut,
                     partition, partition2, source,
                     target, capacity, stats));
        return IGRAPH_SUCCESS;
    }

    stats->nopush = stats->norelabel = stats->nogap = stats->nogapnodes =
                                           stats->nobfs = 0;

    /*
     * The data structure:
     * - First of all, we consider every edge twice, first the edge
     *   itself, but also its opposite.
     * - (from, to) contain all edges (original + opposite), ordered by
     *   the id of the source vertex. During the algorithm we just need
     *   'to', so from is destroyed soon. We only need it in the
     *   beginning, to create the 'first' pointers.
     * - 'first' is a pointer vector for 'to', first[i] points to the
     *   first neighbor of vertex i and first[i+1]-1 is the last
     *   neighbor of vertex i. (Unless vertex i is isolate, in which
     *   case first[i]==first[i+1]).
     * - 'rev' contains a mapping from an edge to its opposite pair
     * - 'rescap' contains the residual capacities of the edges, this is
     *   initially equal to the capacity of the edges for the original
     *   edges and it is zero for the opposite edges.
     * - 'excess' contains the excess flow for the vertices. I.e. the flow
     *   that is coming in, but it is not going out.
     * - 'current' stores the next neighboring vertex to check, for every
     *   vertex, when excess flow is being pushed to neighbors.
     * - 'distance' stores the distance of the vertices from the source.
     * - 'rank' and 'edges' are only needed temporarily, for ordering and
     *   storing the edges.
     * - we use an igraph_buckets_t data structure ('buckets') to find
     *   the vertices with the highest 'distance' values quickly.
     *   This always contains the vertices that have a positive excess
     *   flow.
     */
#undef FIRST
#undef LAST
#undef CURRENT
#undef RESCAP
#undef REV
#undef HEAD
#undef EXCESS
#undef DIST
#define FIRST(i)       (VECTOR(first)[(i)])
#define LAST(i)        (VECTOR(first)[(i)+1])
#define CURRENT(i)     (VECTOR(current)[(i)])
#define RESCAP(i)      (VECTOR(rescap)[(i)])
#define REV(i)         (VECTOR(rev)[(i)])
#define HEAD(i)        (VECTOR(to)[(i)])
#define EXCESS(i)      (VECTOR(excess)[(i)])
#define DIST(i)        (VECTOR(distance)[(i)])

    IGRAPH_CHECK(igraph_dqueue_int_init(&bfsq, no_of_nodes));
    IGRAPH_FINALLY(igraph_dqueue_int_destroy, &bfsq);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&to,       no_of_edges);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&rev,      no_of_edges);
    IGRAPH_VECTOR_INIT_FINALLY(&rescap,       no_of_edges);
    IGRAPH_VECTOR_INIT_FINALLY(&excess,       no_of_nodes);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&distance, no_of_nodes);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&first,    no_of_nodes + 1);

    IGRAPH_VECTOR_INT_INIT_FINALLY(&rank,         no_of_edges);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&from,     no_of_edges);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&edges,        no_of_edges);

    /* Create the basic data structure */
    IGRAPH_CHECK(igraph_get_edgelist(graph, &edges, 0));
    IGRAPH_CHECK(igraph_i_vector_int_rank(&edges, &rank, no_of_nodes));

    for (igraph_int_t i = 0; i < no_of_edges; i += 2) {
        const igraph_int_t pos = VECTOR(rank)[i];
        const igraph_int_t pos2 = VECTOR(rank)[i + 1];
        VECTOR(from)[pos] = VECTOR(edges)[i];
        VECTOR(to)[pos]   = VECTOR(edges)[i + 1];
        VECTOR(from)[pos2] = VECTOR(edges)[i + 1];
        VECTOR(to)[pos2]   = VECTOR(edges)[i];
        VECTOR(rev)[pos] = pos2;
        VECTOR(rev)[pos2] = pos;
        VECTOR(rescap)[pos] = capacity ? VECTOR(*capacity)[i / 2] : 1.0;
        VECTOR(rescap)[pos2] = 0.0;
    }

    /* The first pointers. This is a but trickier, than one would
       think, because of the possible isolate vertices. */

    idx = -1;
    for (igraph_int_t i = 0; i <= VECTOR(from)[0]; i++) {
        idx++; VECTOR(first)[idx] = 0;
    }
    for (igraph_int_t i = 1; i < no_of_edges; i++) {
        const igraph_int_t n = (VECTOR(from)[i] -
                                    VECTOR(from)[ VECTOR(first)[idx] ]);
        for (igraph_int_t j = 0; j < n; j++) {
            idx++; VECTOR(first)[idx] = i;
        }
    }
    idx++;
    while (idx < no_of_nodes + 1) {
        VECTOR(first)[idx++] = no_of_edges;
    }

    igraph_vector_int_destroy(&from);
    igraph_vector_int_destroy(&edges);
    IGRAPH_FINALLY_CLEAN(2);

    if (!flow) {
        igraph_vector_int_destroy(&rank);
        IGRAPH_FINALLY_CLEAN(1);
    }

    /* And the current pointers, initially the same as the first */
    IGRAPH_VECTOR_INT_INIT_FINALLY(&current, no_of_nodes);
    for (igraph_int_t i = 0; i < no_of_nodes; i++) {
        VECTOR(current)[i] = VECTOR(first)[i];
    }

    /* OK, the graph is set up, initialization */

    IGRAPH_CHECK(igraph_buckets_init(&buckets, no_of_nodes + 1, no_of_nodes));
    IGRAPH_FINALLY(igraph_buckets_destroy, &buckets);
    IGRAPH_CHECK(igraph_dbuckets_init(&ibuckets, no_of_nodes + 1, no_of_nodes));
    IGRAPH_FINALLY(igraph_dbuckets_destroy, &ibuckets);

    /* Send as much flow as possible from the source to its neighbors */
    for (igraph_int_t i = FIRST(source), j = LAST(source); i < j; i++) {
        if (HEAD(i) != source) {
            const igraph_real_t delta = RESCAP(i);
            RESCAP(i) = 0;
            RESCAP(REV(i)) += delta;
            EXCESS(HEAD(i)) += delta;
        }
    }

    IGRAPH_CHECK(BFS());
    (stats->nobfs)++;

    while (!igraph_buckets_empty(&buckets)) {
        const igraph_int_t vertex = igraph_buckets_popmax(&buckets);
        DISCHARGE(vertex);
        if (npushsince > no_of_nodes / 2 && nrelabelsince > no_of_nodes) {
            (stats->nobfs)++;
            BFS();
            npushsince = nrelabelsince = 0;
        }
    }

    /* Store the result */
    if (value) {
        *value = EXCESS(target);
    }

    /* If we also need the minimum cut */
    if (cut || partition || partition2) {
        /* We need to find all vertices from which the target is reachable
           in the residual graph. We do a breadth-first search, going
           backwards. */
        igraph_dqueue_int_t Q;
        igraph_vector_bool_t added;
        igraph_int_t marked = 0;

        IGRAPH_CHECK(igraph_vector_bool_init(&added, no_of_nodes));
        IGRAPH_FINALLY(igraph_vector_bool_destroy, &added);

        IGRAPH_CHECK(igraph_dqueue_int_init(&Q, 100));
        IGRAPH_FINALLY(igraph_dqueue_int_destroy, &Q);

        IGRAPH_CHECK(igraph_dqueue_int_push(&Q, target));
        VECTOR(added)[target] = true;
        marked++;
        while (!igraph_dqueue_int_empty(&Q)) {
            const igraph_int_t actnode = igraph_dqueue_int_pop(&Q);
            for (igraph_int_t i = FIRST(actnode), j = LAST(actnode); i < j; i++) {
                igraph_int_t nei = HEAD(i);
                if (!VECTOR(added)[nei] && RESCAP(REV(i)) > 0.0) {
                    VECTOR(added)[nei] = true;
                    marked++;
                    IGRAPH_CHECK(igraph_dqueue_int_push(&Q, nei));
                }
            }
        }
        igraph_dqueue_int_destroy(&Q);
        IGRAPH_FINALLY_CLEAN(1);

        /* Now we marked each vertex that is on one side of the cut,
           check the crossing edges */

        if (cut) {
            igraph_vector_int_clear(cut);
            for (igraph_int_t i = 0; i < no_of_orig_edges; i++) {
                igraph_int_t f = IGRAPH_FROM(graph, i);
                igraph_int_t t = IGRAPH_TO(graph, i);
                if (!VECTOR(added)[f] && VECTOR(added)[t]) {
                    IGRAPH_CHECK(igraph_vector_int_push_back(cut, i));
                }
            }
        }

        if (partition2) {
            igraph_int_t x = 0;
            IGRAPH_CHECK(igraph_vector_int_resize(partition2, marked));
            for (igraph_int_t i = 0; i < no_of_nodes; i++) {
                if (VECTOR(added)[i]) {
                    VECTOR(*partition2)[x++] = i;
                }
            }
        }

        if (partition) {
            igraph_int_t x = 0;
            IGRAPH_CHECK(igraph_vector_int_resize(partition,
                                                  no_of_nodes - marked));
            for (igraph_int_t i = 0; i < no_of_nodes; i++) {
                if (!VECTOR(added)[i]) {
                    VECTOR(*partition)[x++] = i;
                }
            }
        }

        igraph_vector_bool_destroy(&added);
        IGRAPH_FINALLY_CLEAN(1);
    }

    if (flow) {
        /* Initialize the backward distances, with a breadth-first search
           from the source */
        igraph_dqueue_int_t Q;
        igraph_vector_int_t added; /* uses more than two values, cannot be bool */
        igraph_t flow_graph;
        igraph_vector_int_t flow_edges;
        igraph_bool_t dag;

        IGRAPH_CHECK(igraph_vector_int_init(&added, no_of_nodes));
        IGRAPH_FINALLY(igraph_vector_int_destroy, &added);
        IGRAPH_CHECK(igraph_dqueue_int_init(&Q, 100));
        IGRAPH_FINALLY(igraph_dqueue_int_destroy, &Q);

        IGRAPH_CHECK(igraph_dqueue_int_push(&Q, source));
        IGRAPH_CHECK(igraph_dqueue_int_push(&Q, 0));
        VECTOR(added)[source] = 1;
        while (!igraph_dqueue_int_empty(&Q)) {
            const igraph_int_t actnode = igraph_dqueue_int_pop(&Q);
            const igraph_int_t actdist = igraph_dqueue_int_pop(&Q);
            DIST(actnode) = actdist;

            for (igraph_int_t i = FIRST(actnode), j = LAST(actnode); i < j; i++) {
                const igraph_int_t nei = HEAD(i);
                if (!VECTOR(added)[nei] && RESCAP(REV(i)) > 0.0) {
                    VECTOR(added)[nei] = 1;
                    IGRAPH_CHECK(igraph_dqueue_int_push(&Q, nei));
                    IGRAPH_CHECK(igraph_dqueue_int_push(&Q, actdist + 1));
                }
            }
        } /* !igraph_dqueue_int_empty(&Q) */

        igraph_vector_int_destroy(&added);
        igraph_dqueue_int_destroy(&Q);
        IGRAPH_FINALLY_CLEAN(2);

        /* Reinitialize the buckets */
        igraph_buckets_clear(&buckets);
        for (igraph_int_t i = 0; i < no_of_nodes; i++) {
            if (EXCESS(i) > 0.0 && i != source && i != target) {
                igraph_buckets_add(&buckets, DIST(i), i);
            }
        }

        /* Now we return the flow to the source */
        while (!igraph_buckets_empty(&buckets)) {
            const igraph_int_t vertex = igraph_buckets_popmax(&buckets);

            /* DISCHARGE(vertex) comes here */
            do {
                igraph_int_t i, j;
                for (i = CURRENT(vertex), j = LAST(vertex); i < j; i++) {
                    if (RESCAP(i) > 0) {
                        igraph_int_t nei = HEAD(i);

                        if (DIST(vertex) == DIST(nei) + 1) {
                            igraph_real_t delta =
                                RESCAP(i) < EXCESS(vertex) ? RESCAP(i) : EXCESS(vertex);
                            RESCAP(i) -= delta;
                            RESCAP(REV(i)) += delta;

                            if (nei != source && EXCESS(nei) == 0.0 &&
                                DIST(nei) != no_of_nodes) {
                                igraph_buckets_add(&buckets, DIST(nei), nei);
                            }

                            EXCESS(nei) += delta;
                            EXCESS(vertex) -= delta;

                            if (EXCESS(vertex) == 0) {
                                break;
                            }

                        }
                    }
                }

                if (i == j) {

                    /* RELABEL(vertex) comes here */
                    igraph_int_t min;
                    igraph_int_t min_edge = 0;
                    DIST(vertex) = min = no_of_nodes;
                    for (igraph_int_t k = FIRST(vertex), l = LAST(vertex); k < l; k++) {
                        if (RESCAP(k) > 0) {
                            if (DIST(HEAD(k)) < min) {
                                min = DIST(HEAD(k));
                                min_edge = k;
                            }
                        }
                    }

                    min++;

                    if (min < no_of_nodes) {
                        DIST(vertex) = min;
                        CURRENT(vertex) = min_edge;
                        /* Vertex is still active */
                        igraph_buckets_add(&buckets, DIST(vertex), vertex);
                    }

                    /* TODO: gap heuristics here ??? */

                } else {
                    CURRENT(vertex) = FIRST(vertex);
                }

                break;

            } while (true);
        }

        /* We need to eliminate flow cycles now. Before that we check that
           there is a cycle in the flow graph.

           First we do a couple of DFSes from the source vertex to the
           target and factor out the paths we find. If there is no more
           path to the target, then all remaining flow must be in flow
           cycles, so we don't need it at all.

           Some details. 'stack' contains the whole path of the DFS, both
           the vertices and the edges, they are alternating in the stack.
           'current' helps finding the next outgoing edge of a vertex
           quickly, the next edge of 'v' is FIRST(v)+CURRENT(v). If this
           is LAST(v), then there are no more edges to try.

           The 'added' vector contains 0 if the vertex was not visited
           before, 1 if it is currently in 'stack', and 2 if it is not in
           'stack', but it was visited before. */

        IGRAPH_VECTOR_INT_INIT_FINALLY(&flow_edges, 0);
        for (igraph_int_t i = 0, j = 0; i < no_of_edges; i += 2, j++) {
            const igraph_int_t pos = VECTOR(rank)[i];
            if ((capacity ? VECTOR(*capacity)[j] : 1.0) > RESCAP(pos)) {
                IGRAPH_CHECK(igraph_vector_int_push_back(&flow_edges,
                             IGRAPH_FROM(graph, j)));
                IGRAPH_CHECK(igraph_vector_int_push_back(&flow_edges,
                             IGRAPH_TO(graph, j)));
            }
        }
        IGRAPH_CHECK(igraph_create(&flow_graph, &flow_edges, no_of_nodes,
                                   IGRAPH_DIRECTED));
        igraph_vector_int_destroy(&flow_edges);
        IGRAPH_FINALLY_CLEAN(1);
        IGRAPH_FINALLY(igraph_destroy, &flow_graph);
        IGRAPH_CHECK(igraph_is_dag(&flow_graph, &dag));
        igraph_destroy(&flow_graph);
        IGRAPH_FINALLY_CLEAN(1);

        if (!dag) {
            igraph_vector_int_t stack;
            igraph_vector_t mycap;

            IGRAPH_CHECK(igraph_vector_int_init(&stack, 0));
            IGRAPH_FINALLY(igraph_vector_int_destroy, &stack);
            IGRAPH_CHECK(igraph_vector_int_init(&added, no_of_nodes));
            IGRAPH_FINALLY(igraph_vector_int_destroy, &added);
            IGRAPH_VECTOR_INIT_FINALLY(&mycap, no_of_edges);

#define MYCAP(i)      (VECTOR(mycap)[(i)])

            for (igraph_int_t i = 0; i < no_of_edges; i += 2) {
                const igraph_int_t pos = VECTOR(rank)[i];
                const igraph_int_t pos2 = VECTOR(rank)[i + 1];
                MYCAP(pos) = (capacity ? VECTOR(*capacity)[i / 2] : 1.0) - RESCAP(pos);
                MYCAP(pos2) = 0.0;
            }

            do {
                igraph_vector_int_null(&current);
                igraph_vector_int_clear(&stack);
                igraph_vector_int_null(&added);

                IGRAPH_CHECK(igraph_vector_int_push_back(&stack, -1));
                IGRAPH_CHECK(igraph_vector_int_push_back(&stack, source));
                VECTOR(added)[source] = 1;
                while (!igraph_vector_int_empty(&stack) &&
                       igraph_vector_int_tail(&stack) != target) {
                    const igraph_int_t actnode = igraph_vector_int_tail(&stack);
                    igraph_int_t edge = FIRST(actnode) + CURRENT(actnode);
                    igraph_int_t nei;
                    while (edge < LAST(actnode) && MYCAP(edge) == 0.0) {
                        edge++;
                    }
                    nei = edge < LAST(actnode) ? HEAD(edge) : -1;

                    if (edge < LAST(actnode) && !VECTOR(added)[nei]) {
                        /* Go forward along next edge, if the vertex was not
                           visited before */
                        IGRAPH_CHECK(igraph_vector_int_push_back(&stack, edge));
                        IGRAPH_CHECK(igraph_vector_int_push_back(&stack, nei));
                        VECTOR(added)[nei] = 1;
                        CURRENT(actnode) += 1;
                    } else if (edge < LAST(actnode) && VECTOR(added)[nei] == 1) {
                        /* We found a flow cycle, factor it out. Go back in stack
                           until we find 'nei' again, determine the flow along the
                           cycle. */
                        igraph_real_t thisflow = MYCAP(edge);
                        for (igraph_int_t idx = igraph_vector_int_size(&stack) - 2;
                             idx >= 0 && VECTOR(stack)[idx + 1] != nei; idx -= 2) {
                            const igraph_int_t e = VECTOR(stack)[idx];
                            const igraph_real_t rcap = e >= 0 ? MYCAP(e) : MYCAP(edge);
                            if (rcap < thisflow) {
                                thisflow = rcap;
                            }
                        }
                        MYCAP(edge) -= thisflow; RESCAP(edge) += thisflow;
                        for (igraph_int_t idx = igraph_vector_int_size(&stack) - 2;
                             idx >= 0 && VECTOR(stack)[idx + 1] != nei; idx -= 2) {
                            const igraph_int_t e = VECTOR(stack)[idx];
                            if (e >= 0) {
                                MYCAP(e) -= thisflow;
                                RESCAP(e) += thisflow;
                            }
                        }
                        CURRENT(actnode) += 1;
                    } else if (edge < LAST(actnode)) { /* && VECTOR(added)[nei]==2 */
                        /* The next edge leads to a vertex that was visited before,
                           but it is currently not in 'stack' */
                        CURRENT(actnode) += 1;
                    } else {
                        /* Go backward, take out the node and the edge that leads to it */
                        igraph_vector_int_pop_back(&stack);
                        igraph_vector_int_pop_back(&stack);
                        VECTOR(added)[actnode] = 2;
                    }
                }

                /* If non-empty, then it contains a path from source to target
                   in the residual graph. We factor out this path from the flow. */
                if (!igraph_vector_int_empty(&stack)) {
                    const igraph_int_t pl = igraph_vector_int_size(&stack);
                    igraph_real_t thisflow = EXCESS(target);
                    for (igraph_int_t i = 2; i < pl; i += 2) {
                        const igraph_int_t edge = VECTOR(stack)[i];
                        const igraph_real_t rcap = MYCAP(edge);
                        if (rcap < thisflow) {
                            thisflow = rcap;
                        }
                    }
                    for (igraph_int_t i = 2; i < pl; i += 2) {
                        const igraph_int_t edge = VECTOR(stack)[i];
                        MYCAP(edge) -= thisflow;
                    }
                }

            } while (!igraph_vector_int_empty(&stack));

            igraph_vector_destroy(&mycap);
            igraph_vector_int_destroy(&added);
            igraph_vector_int_destroy(&stack);
            IGRAPH_FINALLY_CLEAN(3);
        }

        /* ----------------------------------------------------------- */

        IGRAPH_CHECK(igraph_vector_resize(flow, no_of_orig_edges));
        for (igraph_int_t i = 0, j = 0; i < no_of_edges; i += 2, j++) {
            const igraph_int_t pos = VECTOR(rank)[i];
            VECTOR(*flow)[j] = (capacity ? VECTOR(*capacity)[j] : 1.0) -
                               RESCAP(pos);
        }

        igraph_vector_int_destroy(&rank);
        IGRAPH_FINALLY_CLEAN(1);
    }

    igraph_dbuckets_destroy(&ibuckets);
    igraph_buckets_destroy(&buckets);
    igraph_vector_int_destroy(&current);
    igraph_vector_int_destroy(&first);
    igraph_vector_int_destroy(&distance);
    igraph_vector_destroy(&excess);
    igraph_vector_destroy(&rescap);
    igraph_vector_int_destroy(&rev);
    igraph_vector_int_destroy(&to);
    igraph_dqueue_int_destroy(&bfsq);
    IGRAPH_FINALLY_CLEAN(10);

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_maxflow_value
 * \brief Maximum flow in a network with the push/relabel algorithm.
 *
 * This function implements the Goldberg-Tarjan algorithm for
 * calculating the value of the maximum flow in a directed or undirected
 * graph. The algorithm was given in Andrew V. Goldberg, Robert
 * E. Tarjan: A New Approach to the Maximum-Flow Problem, Journal of
 * the ACM, 35(4), 921-940, 1988
 * https://doi.org/10.1145/48014.61051.
 *
 * </para><para>
 * The input of the function is a graph, a vector
 * of real numbers giving the capacity of the edges and two vertices
 * of the graph, the source and the target. A flow is a function
 * assigning positive real numbers to the edges and satisfying two
 * requirements: (1) the flow value is less than the capacity of the
 * edge and (2) at each vertex except the source and the target, the
 * incoming flow (i.e. the sum of the flow on the incoming edges) is
 * the same as the outgoing flow (i.e. the sum of the flow on the
 * outgoing edges). The value of the flow is the incoming flow at the
 * target vertex. The maximum flow is the flow with the maximum
 * value.
 *
 * </para><para>
 * According to a theorem by Ford and Fulkerson
 * (L. R. Ford Jr. and D. R. Fulkerson. Maximal flow through a
 * network. Canadian J. Math., 8:399-404, 1956.) the maximum flow
 * between two vertices is the same as the
 * minimum cut between them (also called the minimum s-t cut). So \ref
 * igraph_st_mincut_value() gives the same result in all cases as \ref
 * igraph_maxflow_value().
 * https://doi.org/10.4153/CJM-1956-045-5
 *
 * </para><para>
 * Note that the value of the maximum flow is the same as the
 * minimum cut in the graph.
 *
 * \param graph The input graph, either directed or undirected.
 * \param value Pointer to a real number, the result will be placed here.
 * \param source The ID of the source vertex.
 * \param target The ID of the target vertex.
 * \param capacity Vector containing the capacity of the edges. Capacities
 *        must be non-negative. If \c NULL, then every edge is considered
 *        to have capacity 1.
 * \param stats Counts of the number of different operations
 *        performed by the algorithm are stored here.
 * \return Error code.
 *
 * Time complexity: O(|V|^3).
 *
 * \sa \ref igraph_maxflow() to calculate the actual flow.
 * \ref igraph_mincut_value(), \ref igraph_edge_connectivity(),
 * \ref igraph_vertex_connectivity() for
 * properties based on the maximum flow.
 */

igraph_error_t igraph_maxflow_value(const igraph_t *graph, igraph_real_t *value,
                                    igraph_int_t source, igraph_int_t target,
                                    const igraph_vector_t *capacity,
                                    igraph_maxflow_stats_t *stats) {

    return igraph_maxflow(graph, value, /*flow=*/ NULL, /*cut=*/ NULL,
                          /*partition=*/ NULL, /*partition1=*/ NULL,
                          source, target, capacity, stats);
}

/**
 * \function igraph_st_mincut_value
 * \brief The minimum s-t cut in a graph.
 *
 * </para><para> The minimum s-t cut in a weighted (=valued) graph is the
 * total minimum edge weight needed to remove from the graph to
 * eliminate all paths from a given vertex (\p source) to
 * another vertex (\p target). Directed paths are considered in
 * directed graphs, and undirected paths in undirected graphs.  </para>
 *
 * <para> The minimum s-t cut between two vertices is known to be the same
 * as the maximum flow between these two vertices. So this function
 * calls \ref igraph_maxflow_value() to do the calculation.
 *
 * \param graph The input graph.
 * \param value Pointer to a real variable, the result will be stored
 *        here.
 * \param source The ID of the source vertex.
 * \param target The ID of the target vertex.
 * \param capacity Pointer to the capacity vector, it should contain
 *        non-negative numbers and its length should be the same as
 *        the number of edges in the graph. It can be a null pointer, then
 *        every edge has unit capacity.
 * \return Error code.
 *
 * Time complexity: O(|V|^3), see also the discussion for \ref
 * igraph_maxflow_value(), |V| is the number of vertices.
 */

igraph_error_t igraph_st_mincut_value(const igraph_t *graph, igraph_real_t *value,
                                      igraph_int_t source, igraph_int_t target,
                                      const igraph_vector_t *capacity) {

    /* igraph_maxflow_value() validates source and target
     * and checks that source != target. */

    IGRAPH_CHECK(igraph_maxflow_value(graph, value, source, target, capacity, NULL));

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_st_mincut
 * \brief Minimum cut between a source and a target vertex.
 *
 * Finds the edge set that has the smallest total capacity among all
 * edge sets that disconnect the source and target vertices.
 *
 * </para><para>The calculation is performed using maximum flow
 * techniques, by calling \ref igraph_maxflow().
 *
 * \param graph The input graph.
 * \param value Pointer to a real variable, the value of the cut is
 *        stored here.
 * \param cut Pointer to an initialized vector, the edge IDs that are included
 *        in the cut are stored here. This argument is ignored if it
 *        is a null pointer.
 * \param partition Pointer to an initialized vector, the vertex IDs of the
 *        vertices in the first partition of the cut are stored
 *        here. The first partition is always the one that contains the
 *        source vertex. This argument is ignored if it is a null pointer.
 * \param partition2 Pointer to an initialized vector, the vertex IDs of the
 *        vertices in the second partition of the cut are stored here.
 *        The second partition is always the one that contains the
 *        target vertex. This argument is ignored if it is a null pointer.
 * \param source Integer, the ID of the source vertex.
 * \param target Integer, the ID of the target vertex.
 * \param capacity Vector containing the capacity of the edges. Capacities
 *        must be non-negative. If a null pointer, then every edge is
 *        considered to have capacity 1.
 * \return Error code.
 *
 * \sa \ref igraph_maxflow().
 *
 * Time complexity: see \ref igraph_maxflow().
 */

igraph_error_t igraph_st_mincut(const igraph_t *graph, igraph_real_t *value,
                                igraph_vector_int_t *cut, igraph_vector_int_t *partition,
                                igraph_vector_int_t *partition2,
                                igraph_int_t source, igraph_int_t target,
                                const igraph_vector_t *capacity) {

    return igraph_maxflow(graph, value, /*flow=*/ NULL,
                          cut, partition, partition2,
                          source, target, capacity, NULL);
}

/*
 * This is the Stoer-Wagner algorithm, it works for calculating the
 * minimum cut for undirected graphs, for the whole graph.
 * I.e. this is basically the edge-connectivity of the graph.
 * It can also calculate the cut itself, not just the cut value.
 */

static igraph_error_t igraph_i_mincut_undirected(
        const igraph_t *graph,
        igraph_real_t *res,
        igraph_vector_int_t *partition,
        igraph_vector_int_t *partition2,
        igraph_vector_int_t *cut,
        const igraph_vector_t *capacity) {

    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_int_t no_of_edges = igraph_ecount(graph);

    igraph_i_cutheap_t heap;
    igraph_real_t mincut = IGRAPH_INFINITY; /* infinity */
    igraph_int_t i;

    igraph_adjlist_t adjlist;
    igraph_inclist_t inclist;

    igraph_vector_int_t mergehist;
    igraph_bool_t calc_cut = partition || partition2 || cut;
    igraph_int_t act_step = 0, mincut_step = 0;

    /* Check if the graph is connected at all */
    {
        igraph_vector_int_t memb;
        igraph_vector_int_t csize;
        igraph_int_t no;
        IGRAPH_VECTOR_INT_INIT_FINALLY(&memb, 0);
        IGRAPH_VECTOR_INT_INIT_FINALLY(&csize, 0);
        IGRAPH_CHECK(igraph_connected_components(graph, &memb, &csize, &no, IGRAPH_WEAK));
        if (no != 1) {
            if (res) {
                *res = 0;
            }
            if (cut) {
                igraph_vector_int_clear(cut);
            }
            if (partition) {
                igraph_int_t j = 0;
                IGRAPH_CHECK(igraph_vector_int_resize(partition,
                                                      VECTOR(csize)[0]));
                for (i = 0; i < no_of_nodes; i++) {
                    if (VECTOR(memb)[i] == 0) {
                        VECTOR(*partition)[j++] = i;
                    }
                }
            }
            if (partition2) {
                igraph_int_t j = 0;
                IGRAPH_CHECK(igraph_vector_int_resize(partition2, no_of_nodes -
                                                      VECTOR(csize)[0]));
                for (i = 0; i < no_of_nodes; i++) {
                    if (VECTOR(memb)[i] != 0) {
                        VECTOR(*partition2)[j++] = i;
                    }
                }
            }
        }
        igraph_vector_int_destroy(&csize);
        igraph_vector_int_destroy(&memb);
        IGRAPH_FINALLY_CLEAN(2);

        if (no != 1) {
            return IGRAPH_SUCCESS;
        }
    }

    if (calc_cut) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&mergehist, 0);
        IGRAPH_CHECK(igraph_vector_int_reserve(&mergehist, no_of_nodes * 2));
    }

    IGRAPH_CHECK(igraph_i_cutheap_init(&heap, no_of_nodes));
    IGRAPH_FINALLY(igraph_i_cutheap_destroy, &heap);

    IGRAPH_CHECK(igraph_inclist_init(graph, &inclist, IGRAPH_OUT, IGRAPH_LOOPS_ONCE));
    IGRAPH_FINALLY(igraph_inclist_destroy, &inclist);

    IGRAPH_CHECK(igraph_adjlist_init(graph, &adjlist, IGRAPH_OUT, IGRAPH_LOOPS_ONCE, IGRAPH_MULTIPLE));
    IGRAPH_FINALLY(igraph_adjlist_destroy, &adjlist);

    while (igraph_i_cutheap_size(&heap) >= 2) {

        igraph_int_t last;
        igraph_real_t acut;
        igraph_int_t a, n;

        igraph_vector_int_t *edges, *edges2;
        igraph_vector_int_t *neis, *neis2;

        do {
            a = igraph_i_cutheap_popmax(&heap);

            /* update the weights of the active vertices connected to a */
            edges = igraph_inclist_get(&inclist, a);
            neis = igraph_adjlist_get(&adjlist, a);
            n = igraph_vector_int_size(edges);
            for (i = 0; i < n; i++) {
                igraph_int_t edge = VECTOR(*edges)[i];
                igraph_int_t to = VECTOR(*neis)[i];
                igraph_real_t weight = capacity ? VECTOR(*capacity)[edge] : 1.0;
                igraph_i_cutheap_update(&heap, to, weight);
            }

        } while (igraph_i_cutheap_active_size(&heap) > 1);

        /* Now, there is only one active vertex left,
           calculate the cut of the phase */
        acut = igraph_i_cutheap_maxvalue(&heap);
        last = igraph_i_cutheap_popmax(&heap);

        if (acut < mincut) {
            mincut = acut;
            mincut_step = act_step;
        }

        /* And contract the last and the remaining vertex (a and last) */
        /* Before actually doing that, make some notes */
        act_step++;
        if (calc_cut) {
            IGRAPH_CHECK(igraph_vector_int_push_back(&mergehist, a));
            IGRAPH_CHECK(igraph_vector_int_push_back(&mergehist, last));
        }

        /* A zero cut cannot be improved. Stop only after recording the
           merge above, since the partition is reconstructed from it. */
        if (mincut == 0) {
            break;
        }
        /* First remove the a--last edge if there is one, a is still the
           last deactivated vertex */
        edges = igraph_inclist_get(&inclist, a);
        neis = igraph_adjlist_get(&adjlist, a);
        n = igraph_vector_int_size(edges);
        for (i = 0; i < n; ) {
            if (VECTOR(*neis)[i] == last) {
                VECTOR(*neis)[i] = VECTOR(*neis)[n - 1];
                VECTOR(*edges)[i] = VECTOR(*edges)[n - 1];
                igraph_vector_int_pop_back(neis);
                igraph_vector_int_pop_back(edges);
                n--;
            } else {
                i++;
            }
        }

        edges = igraph_inclist_get(&inclist, last);
        neis = igraph_adjlist_get(&adjlist, last);
        n = igraph_vector_int_size(edges);
        for (i = 0; i < n; ) {
            if (VECTOR(*neis)[i] == a) {
                VECTOR(*neis)[i] = VECTOR(*neis)[n - 1];
                VECTOR(*edges)[i] = VECTOR(*edges)[n - 1];
                igraph_vector_int_pop_back(neis);
                igraph_vector_int_pop_back(edges);
                n--;
            } else {
                i++;
            }
        }

        /* Now rewrite the edge lists of last's neighbors */
        neis = igraph_adjlist_get(&adjlist, last);
        n = igraph_vector_int_size(neis);
        for (i = 0; i < n; i++) {
            igraph_int_t nei = VECTOR(*neis)[i];
            igraph_int_t n2, j;
            neis2 = igraph_adjlist_get(&adjlist, nei);
            n2 = igraph_vector_int_size(neis2);
            for (j = 0; j < n2; j++) {
                if (VECTOR(*neis2)[j] == last) {
                    VECTOR(*neis2)[j] = a;
                }
            }
        }

        /* And append the lists of last to the lists of a */
        edges = igraph_inclist_get(&inclist, a);
        neis = igraph_adjlist_get(&adjlist, a);
        edges2 = igraph_inclist_get(&inclist, last);
        neis2 = igraph_adjlist_get(&adjlist, last);
        IGRAPH_CHECK(igraph_vector_int_append(edges, edges2));
        IGRAPH_CHECK(igraph_vector_int_append(neis, neis2));
        igraph_vector_int_clear(edges2); /* TODO: free it */
        igraph_vector_int_clear(neis2);  /* TODO: free it */

        /* Remove the deleted vertex from the heap entirely */
        IGRAPH_CHECK(igraph_i_cutheap_reset_undefine(&heap, last));
    }

    if (res) {
        *res = mincut;
    }

    igraph_inclist_destroy(&inclist);
    igraph_adjlist_destroy(&adjlist);
    igraph_i_cutheap_destroy(&heap);
    IGRAPH_FINALLY_CLEAN(3);

    if (calc_cut) {
        igraph_int_t bignode = VECTOR(mergehist)[2 * mincut_step + 1];
        igraph_int_t i, idx;
        igraph_int_t size = 1;
        igraph_bitset_t mark;

        IGRAPH_BITSET_INIT_FINALLY(&mark, no_of_nodes);

        /* first count the vertices in the partition */
        IGRAPH_BIT_SET(mark, bignode);
        for (i = mincut_step - 1; i >= 0; i--) {
            if ( IGRAPH_BIT_TEST(mark, VECTOR(mergehist)[2 * i]) ) {
                size++;
                IGRAPH_BIT_SET(mark, VECTOR(mergehist)[2 * i + 1]);
            }
        }

        /* now store them, if requested */
        if (partition) {
            IGRAPH_CHECK(igraph_vector_int_resize(partition, size));
            idx = 0;
            VECTOR(*partition)[idx++] = bignode;
            for (i = mincut_step - 1; i >= 0; i--) {
                if (IGRAPH_BIT_TEST(mark, VECTOR(mergehist)[2 * i])) {
                    VECTOR(*partition)[idx++] = VECTOR(mergehist)[2 * i + 1];
                }
            }
        }

        /* The other partition too? */
        if (partition2) {
            IGRAPH_CHECK(igraph_vector_int_resize(partition2, no_of_nodes - size));
            idx = 0;
            for (i = 0; i < no_of_nodes; i++) {
                if (!IGRAPH_BIT_TEST(mark, i)) {
                    VECTOR(*partition2)[idx++] = i;
                }
            }
        }

        /* The edges in the cut are also requested? */
        /* We want as few memory allocated for 'cut' as possible,
           so we first collect the edges in mergehist, we don't
           need that anymore. Then we copy it to 'cut';  */
        if (cut) {
            igraph_vector_int_clear(&mergehist);
            for (i = 0; i < no_of_edges; i++) {
                igraph_int_t from = IGRAPH_FROM(graph, i);
                igraph_int_t to = IGRAPH_TO(graph, i);

                if ((IGRAPH_BIT_TEST(mark, from) && !IGRAPH_BIT_TEST(mark, to)) ||
                    (IGRAPH_BIT_TEST(mark, to) && !IGRAPH_BIT_TEST(mark, from))) {
                    IGRAPH_CHECK(igraph_vector_int_push_back(&mergehist, i));
                }
            }
            igraph_vector_int_clear(cut);
            IGRAPH_CHECK(igraph_vector_int_append(cut, &mergehist));
        }

        igraph_bitset_destroy(&mark);
        igraph_vector_int_destroy(&mergehist);
        IGRAPH_FINALLY_CLEAN(2);
    }

    return IGRAPH_SUCCESS;
}

static igraph_error_t igraph_i_mincut_value(
        const igraph_t *graph, igraph_real_t *res,
        const igraph_vector_t *capacity);

static igraph_error_t igraph_i_mincut_directed(
        const igraph_t *graph,
        igraph_real_t *value,
        igraph_vector_int_t *partition,
        igraph_vector_int_t *partition2,
        igraph_vector_int_t *cut,
        const igraph_vector_t *capacity) {

    igraph_int_t i;
    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_real_t flow;
    igraph_real_t minmaxflow = IGRAPH_INFINITY;
    igraph_vector_int_t mypartition, mypartition2, mycut;
    igraph_vector_int_t *ppartition = NULL, *ppartition2 = NULL, *pcut = NULL;
    igraph_vector_int_t bestpartition, bestpartition2, bestcut;

    if (partition) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&bestpartition, 0);
    }
    if (partition2) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&bestpartition2, 0);
    }
    if (cut) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&bestcut, 0);
    }

    if (partition) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&mypartition, 0);
        ppartition = &mypartition;
    }
    if (partition2) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&mypartition2, 0);
        ppartition2 = &mypartition2;
    }
    if (cut) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&mycut, 0);
        pcut = &mycut;
    }

    for (i = 1; i < no_of_nodes; i++) {
        IGRAPH_CHECK(igraph_i_maxflow(graph, /*value=*/ &flow, /*flow=*/ NULL,
                                      pcut, ppartition, ppartition2, /*source=*/ 0,
                                      /*target=*/ i, capacity, NULL));
        if (flow < minmaxflow) {
            minmaxflow = flow;
            if (cut) {
                IGRAPH_CHECK(igraph_vector_int_update(&bestcut, &mycut));
            }
            if (partition) {
                IGRAPH_CHECK(igraph_vector_int_update(&bestpartition, &mypartition));
            }
            if (partition2) {
                IGRAPH_CHECK(igraph_vector_int_update(&bestpartition2, &mypartition2));
            }

            if (minmaxflow == 0) {
                break;
            }
        }
        IGRAPH_CHECK(igraph_i_maxflow(graph, /*value=*/ &flow, /*flow=*/ NULL,
                                      pcut, ppartition, ppartition2,
                                      /*source=*/ i,
                                      /*target=*/ 0, capacity, NULL));
        if (flow < minmaxflow) {
            minmaxflow = flow;
            if (cut) {
                IGRAPH_CHECK(igraph_vector_int_update(&bestcut, &mycut));
            }
            if (partition) {
                IGRAPH_CHECK(igraph_vector_int_update(&bestpartition, &mypartition));
            }
            if (partition2) {
                IGRAPH_CHECK(igraph_vector_int_update(&bestpartition2, &mypartition2));
            }

            if (minmaxflow == 0) {
                break;
            }
        }
    }

    if (value) {
        *value = minmaxflow;
    }

    if (cut) {
        igraph_vector_int_destroy(&mycut);
        IGRAPH_FINALLY_CLEAN(1);
    }
    if (partition) {
        igraph_vector_int_destroy(&mypartition);
        IGRAPH_FINALLY_CLEAN(1);
    }
    if (partition2) {
        igraph_vector_int_destroy(&mypartition2);
        IGRAPH_FINALLY_CLEAN(1);
    }
    if (cut) {
        IGRAPH_CHECK(igraph_vector_int_update(cut, &bestcut));
        igraph_vector_int_destroy(&bestcut);
        IGRAPH_FINALLY_CLEAN(1);
    }
    if (partition2) {
        IGRAPH_CHECK(igraph_vector_int_update(partition2, &bestpartition2));
        igraph_vector_int_destroy(&bestpartition2);
        IGRAPH_FINALLY_CLEAN(1);
    }
    if (partition) {
        IGRAPH_CHECK(igraph_vector_int_update(partition, &bestpartition));
        igraph_vector_int_destroy(&bestpartition);
        IGRAPH_FINALLY_CLEAN(1);
    }

    return IGRAPH_SUCCESS;
}

/*
 * Handles the minimum cut of graphs with fewer than two vertices, which
 * have no partition into two non-empty sets. The null graph is not
 * connected, so its minimum cut is 0. The singleton graph has no cut at
 * all, so its minimum cut is infinite; it is placed in 'partition'. This
 * does not depend on self-loops, which never cross a cut. Sets 'done' to
 * true if the graph was handled here. 'value', 'partition', 'partition2'
 * and 'cut' may be NULL.
 */
static igraph_error_t igraph_i_mincut_small(
        const igraph_t *graph,
        igraph_real_t *value,
        igraph_vector_int_t *partition,
        igraph_vector_int_t *partition2,
        igraph_vector_int_t *cut,
        igraph_bool_t *done) {

    const igraph_int_t vcount = igraph_vcount(graph);

    *done = vcount < 2;
    if (! *done) {
        return IGRAPH_SUCCESS;
    }

    if (value) {
        *value = vcount == 0 ? 0 : IGRAPH_INFINITY;
    }
    if (partition) {
        IGRAPH_CHECK(igraph_vector_int_range(partition, 0, vcount));
    }
    if (partition2) {
        igraph_vector_int_clear(partition2);
    }
    if (cut) {
        igraph_vector_int_clear(cut);
    }

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_mincut
 * \brief Calculates the minimum cut in a graph.
 *
 * This function calculates the minimum cut in a graph.
 * The minimum cut is the minimum set of edges which needs to be
 * removed to disconnect the graph. The minimum is calculated using
 * the weights (\p capacity) of the edges, so the cut with the minimum
 * total capacity is calculated.
 *
 * </para><para> For directed graphs an implementation based on
 * calculating 2|V|-2 maximum flows is used.
 * For undirected graphs we use the Stoer-Wagner
 * algorithm, as described in M. Stoer and F. Wagner: A simple min-cut
 * algorithm, Journal of the ACM, 44 585-591, 1997.
 * https://doi.org/10.1145/263867.263872
 *
 * </para><para>
 * The first implementation of the actual cut calculation for
 * undirected graphs was made by Gregory Benison, thanks Greg.
 *
 * \param graph The input graph.
 * \param value Pointer to a real number, the value of the cut will be
 *    stored here. It may be a null pointer, then it is ignored.
 * \param partition Pointer to an initialized vector, the IDs
 *    of the vertices in the first partition after separating the
 *    graph will be stored here. The vector will be resized as
 *    needed. This argument is ignored if it is a NULL pointer.
 * \param partition2 Pointer to an initialized vector the IDs
 *    of the vertices in the second partition will be stored here.
 *    The vector will be resized as needed. This argument is ignored
 *    if it is a NULL pointer.
 * \param cut Pointer to an initialized vector, the IDs of the edges
 *    in the cut will be stored here. This argument is ignored if it
 *    is a NULL pointer.
 * \param capacity A numeric vector giving the capacities of the
 *    edges. Capacities must be non-negative. If a null pointer then all
 *    edges have unit capacity.
 * \return Error code.
 *
 * \sa \ref igraph_mincut_value(), a simpler interface for calculating
 * the value of the cut only.
 *
 * Time complexity: for directed graphs it is O(|V|^4), but see the
 * remarks at \ref igraph_maxflow(). For undirected graphs it is
 * O(|V||E|+|V|^2 log|V|). |V| and |E| are the number of vertices and
 * edges respectively.
 *
 * \example examples/simple/igraph_mincut.c
 */

igraph_error_t igraph_mincut(const igraph_t *graph,
                             igraph_real_t *value,
                             igraph_vector_int_t *partition,
                             igraph_vector_int_t *partition2,
                             igraph_vector_int_t *cut,
                             const igraph_vector_t *capacity) {

    igraph_bool_t done;

    IGRAPH_CHECK(igraph_i_check_capacity(graph, capacity));

    IGRAPH_CHECK(igraph_i_mincut_small(graph, value, partition, partition2, cut, &done));
    if (done) {
        return IGRAPH_SUCCESS;
    }

    if (igraph_is_directed(graph)) {
        if (partition || partition2 || cut) {
            IGRAPH_CHECK(igraph_i_mincut_directed(graph, value, partition, partition2, cut,
                                                  capacity));
        } else {
            return igraph_i_mincut_value(graph, value, capacity);
        }
    } else {
        IGRAPH_CHECK(igraph_i_mincut_undirected(graph, value, partition,
                                                partition2, cut, capacity));
        return IGRAPH_SUCCESS;
    }

    return IGRAPH_SUCCESS;
}


static igraph_error_t igraph_i_mincut_value_undirected(
        const igraph_t *graph,
        igraph_real_t *res,
        const igraph_vector_t *capacity) {
    return igraph_i_mincut_undirected(graph, res, 0, 0, 0, capacity);
}

/**
 * \function igraph_mincut_value
 * \brief The minimum edge cut in a graph.
 *
 * </para><para> The minimum edge cut in a graph is the total minimum
 * weight of the edges needed to remove from the graph to make the
 * graph \em not strongly connected. (If the original graph is not
 * strongly connected then this is zero.) Note that in undirected
 * graphs strong connectedness is the same as weak connectedness. </para>
 *
 * <para> The minimum cut can be calculated with maximum flow
 * techniques, although the current implementation does this only for
 * directed graphs and a separate non-flow based implementation is
 * used for undirected graphs. See Mechthild Stoer and Frank Wagner: A
 * simple min-cut algorithm, Journal of the ACM 44 585--591, 1997.
 * https://doi.org/10.1145/263867.263872
 * For directed graphs
 * the maximum flow is calculated between a fixed vertex and all the
 * other vertices in the graph and this is done in both
 * directions. Then the minimum is taken to get the minimum cut.
 *
 * \param graph The input graph.
 * \param res Pointer to a real variable, the result will be stored
 *    here.
 * \param capacity Pointer to the capacity vector, it should contain
 *    the same number of non-negative numbers as the number of edges in
 *    the graph. If a null pointer then all edges will have unit capacity.
 * \return Error code.
 *
 * \sa \ref igraph_mincut(), \ref igraph_maxflow_value(), \ref
 * igraph_st_mincut_value().
 *
 * Time complexity: O(log(|V|)*|V|^2) for undirected graphs and
 * O(|V|^4) for directed graphs, but see also the discussion at the
 * documentation of \ref igraph_maxflow_value().
 */

igraph_error_t igraph_mincut_value(const igraph_t *graph, igraph_real_t *res,
                                   const igraph_vector_t *capacity) {

    igraph_bool_t done;

    IGRAPH_CHECK(igraph_i_check_capacity(graph, capacity));

    IGRAPH_CHECK(igraph_i_mincut_small(graph, res, NULL, NULL, NULL, &done));
    if (done) {
        return IGRAPH_SUCCESS;
    }

    return igraph_i_mincut_value(graph, res, capacity);
}

/* igraph_mincut_value() without validating 'capacity', which may be NULL. */
static igraph_error_t igraph_i_mincut_value(
        const igraph_t *graph, igraph_real_t *res,
        const igraph_vector_t *capacity) {

    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_real_t minmaxflow, flow;
    igraph_int_t i;

    minmaxflow = IGRAPH_INFINITY;

    if (!igraph_is_directed(graph)) {
        IGRAPH_CHECK(igraph_i_mincut_value_undirected(graph, res, capacity));
        return IGRAPH_SUCCESS;
    }

    for (i = 1; i < no_of_nodes; i++) {
        IGRAPH_CHECK(igraph_i_maxflow(graph, &flow, NULL, NULL, NULL, NULL,
                                      0, i, capacity, NULL));
        if (flow < minmaxflow) {
            minmaxflow = flow;
            if (flow == 0) {
                break;
            }
        }
        IGRAPH_CHECK(igraph_i_maxflow(graph, &flow, NULL, NULL, NULL, NULL,
                                      i, 0, capacity, NULL));
        if (flow < minmaxflow) {
            minmaxflow = flow;
            if (flow == 0) {
                break;
            }
        }
    }

    if (res) {
        *res = minmaxflow;
    }

    return IGRAPH_SUCCESS;
}

static igraph_error_t igraph_i_st_vertex_connectivity_check_errors(
        const igraph_t *graph,
        igraph_int_t *res,
        igraph_int_t source,
        igraph_int_t target,
        igraph_vconn_nei_t neighbors,
        igraph_bool_t *done,
        igraph_int_t *no_conn) {

    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_int_t eid;
    igraph_bool_t conn;
    *done = true;
    *no_conn = 0;

    if (source < 0 || source >= no_of_nodes || target < 0 || target >= no_of_nodes) {
        IGRAPH_ERROR("Invalid source or target vertex.", IGRAPH_EINVVID);
    }

    if (source == target) {
        IGRAPH_ERROR("Source and target vertices are the same.", IGRAPH_EINVAL);
    }

    switch (neighbors) {
    case IGRAPH_VCONN_NEI_ERROR:
        IGRAPH_CHECK(igraph_are_adjacent(graph, source, target, &conn));
        if (conn) {
            IGRAPH_ERROR("Source and target vertices connected.", IGRAPH_EINVAL);
        }
        break;
    case IGRAPH_VCONN_NEI_NEGATIVE:
        IGRAPH_CHECK(igraph_are_adjacent(graph, source, target, &conn));
        if (conn) {
            *res = -1;
            return IGRAPH_SUCCESS;
        }
        break;
    case IGRAPH_VCONN_NEI_NUMBER_OF_NODES:
        IGRAPH_CHECK(igraph_are_adjacent(graph, source, target, &conn));
        if (conn) {
            *res = no_of_nodes;
            return IGRAPH_SUCCESS;
        }
        break;
    case IGRAPH_VCONN_NEI_IGNORE:
        IGRAPH_CHECK(igraph_get_eid(graph, &eid, source, target, IGRAPH_DIRECTED, /*error=*/ false));
        if (eid >= 0) {
            IGRAPH_CHECK(igraph_count_multiple_1(graph, no_conn, eid));
        }
        break;
    default:
        IGRAPH_ERROR("Unknown `igraph_vconn_nei_t'.", IGRAPH_EINVAL);
        break;
    }
    *done = false;
    return IGRAPH_SUCCESS;
}

static igraph_error_t igraph_i_st_vertex_connectivity_directed(
        const igraph_t *graph,
        igraph_int_t *res,
        igraph_int_t source,
        igraph_int_t target,
        igraph_vconn_nei_t neighbors) {

    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_int_t no_of_edges;
    igraph_real_t real_res;
    igraph_t newgraph;
    igraph_int_t i, len;
    igraph_bool_t done;
    igraph_int_t no_conn;
    igraph_vector_int_t incs;
    igraph_vector_t capacity;

    IGRAPH_CHECK(igraph_i_st_vertex_connectivity_check_errors(graph, res, source, target, neighbors, &done, &no_conn));
    if (done) {
        return IGRAPH_SUCCESS;
    }

    /* Create the new graph */
    IGRAPH_CHECK(igraph_i_split_vertices(graph, &newgraph));
    IGRAPH_FINALLY(igraph_destroy, &newgraph);

    /* Create the capacity vector, fill it with ones */
    no_of_edges = igraph_ecount(&newgraph);
    IGRAPH_VECTOR_INIT_FINALLY(&capacity, no_of_edges);
    igraph_vector_fill(&capacity, 1);

    /* "Disable" the edges incident on the input half of the source vertex
     * and the output half of the target vertex */
    IGRAPH_VECTOR_INT_INIT_FINALLY(&incs, 0);
    IGRAPH_CHECK(igraph_incident(&newgraph, &incs, source + no_of_nodes, IGRAPH_ALL, IGRAPH_LOOPS));
    len = igraph_vector_int_size(&incs);
    for (i = 0; i < len; i++) {
        VECTOR(capacity)[VECTOR(incs)[i]] = 0;
    }
    IGRAPH_CHECK(igraph_incident(&newgraph, &incs, target, IGRAPH_ALL, IGRAPH_LOOPS));
    len = igraph_vector_int_size(&incs);
    for (i = 0; i < len; i++) {
        VECTOR(capacity)[VECTOR(incs)[i]] = 0;
    }
    igraph_vector_int_destroy(&incs);
    IGRAPH_FINALLY_CLEAN(1);

    /* Do the maximum flow */
    IGRAPH_CHECK(igraph_i_maxflow(&newgraph, &real_res, NULL, NULL, NULL, NULL,
                                  source, target + no_of_nodes, &capacity, NULL));
    *res = (igraph_int_t) real_res;

    *res -= no_conn;

    igraph_vector_destroy(&capacity);
    igraph_destroy(&newgraph);
    IGRAPH_FINALLY_CLEAN(2);

    return IGRAPH_SUCCESS;
}

static igraph_error_t igraph_i_st_vertex_connectivity_undirected(
        const igraph_t *graph,
        igraph_int_t *res,
        igraph_int_t source,
        igraph_int_t target,
        igraph_vconn_nei_t neighbors) {

    igraph_t newgraph;
    igraph_bool_t done;
    igraph_int_t no_conn;

    IGRAPH_CHECK(igraph_i_st_vertex_connectivity_check_errors(graph, res, source, target, neighbors, &done, &no_conn));
    if (done) {
        return IGRAPH_SUCCESS;
    }

    IGRAPH_CHECK(igraph_i_copy_no_attributes(&newgraph, graph));
    IGRAPH_FINALLY(igraph_destroy, &newgraph);
    IGRAPH_CHECK(igraph_to_directed(&newgraph, IGRAPH_TO_DIRECTED_MUTUAL));

    IGRAPH_CHECK(igraph_i_st_vertex_connectivity_directed(&newgraph, res,
                 source, target,
                 IGRAPH_VCONN_NEI_IGNORE));

    igraph_destroy(&newgraph);
    IGRAPH_FINALLY_CLEAN(1);

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_st_vertex_connectivity
 * \brief The vertex connectivity of a pair of vertices.
 *
 * The vertex connectivity of two vertices (\p source and
 * \p target) is the minimum number of vertices that must be
 * deleted to eliminate all paths from \p source to \p
 * target. Directed paths are considered in directed graphs.
 *
 * </para><para>
 * The vertex connectivity of a pair is the same as the number
 * of different (i.e. node-independent) paths from source to
 * target, assuming no direct edges between them.
 *
 * </para><para>
 * The current implementation uses maximum flow calculations to
 * obtain the result.
 *
 * \param graph The input graph.
 * \param res Pointer to an integer, the result will be stored here.
 * \param source The ID of the source vertex.
 * \param target The ID of the target vertex.
 * \param neighbors A constant giving what to do if the two vertices
 *     are connected. Possible values:
 *     \c IGRAPH_VCONN_NEI_ERROR, stop with an error message,
 *     \c IGRAPH_VCONN_NEI_NEGATIVE, return -1.
 *     \c IGRAPH_VCONN_NEI_NUMBER_OF_NODES, return the number of nodes.
 *     \c IGRAPH_VCONN_NEI_IGNORE, ignore the fact that the two vertices
 *        are connected and calculate the number of vertices needed
 *        to eliminate all paths except for the trivial (direct) paths
 *        between \p source and \p target.
 * \return Error code.
 *
 * Time complexity: O(|V|^3), but see the discussion at \ref
 * igraph_maxflow_value().
 *
 * \sa \ref igraph_vertex_connectivity(),
 * \ref igraph_edge_connectivity(),
 * \ref igraph_maxflow_value().
 */

igraph_error_t igraph_st_vertex_connectivity(
        const igraph_t *graph,
        igraph_int_t *res,
        igraph_int_t source,
        igraph_int_t target,
        igraph_vconn_nei_t neighbors) {

    if (igraph_is_directed(graph)) {
        IGRAPH_CHECK(igraph_i_st_vertex_connectivity_directed(graph, res,
                     source, target,
                     neighbors));
    } else {
        IGRAPH_CHECK(igraph_i_st_vertex_connectivity_undirected(graph, res,
                     source, target,
                     neighbors));
    }

    return IGRAPH_SUCCESS;
}

/* If 'source' and 'target' are distinct and there is no edge from 'source' to 'target',
 * reduces 'conn' to their vertex connectivity, unless it is already smaller. 'split_graph'
 * is the result of igraph_i_split_vertices(). */
static igraph_error_t igraph_i_reduce_to_st_vertex_connectivity(
        const igraph_t *graph, const igraph_t *split_graph,
        igraph_int_t source, igraph_int_t target,
        igraph_int_t *conn) {

    igraph_bool_t adjacent;
    igraph_real_t flow_value;

    IGRAPH_ALLOW_INTERRUPTION();

    if (source == target) {
        return IGRAPH_SUCCESS;
    }
    IGRAPH_CHECK(igraph_are_adjacent(graph, source, target, &adjacent));
    if (adjacent) {
        return IGRAPH_SUCCESS;
    }

    /* The flow goes from the output half of 'source' to the input half of 'target'.
     * All capacities are 1. */
    IGRAPH_CHECK(igraph_i_maxflow(
        split_graph, &flow_value, /* flow= */ NULL, /* cut= */ NULL,
        /* partition= */ NULL, /* partition2= */ NULL,
        source, target + igraph_vcount(graph), /* capacity= */ NULL, /* stats= */ NULL));

    if (flow_value < *conn) {
        *conn = (igraph_int_t) flow_value;
    }

    return IGRAPH_SUCCESS;
}

/* Computes the vertex connectivity of a directed graph with at least one vertex.
 *
 * 'lower_bound' is a known lower bound for the connectivity. The calculation stops
 * when it is reached. It may be 0.
 *
 * This is the directed version of the method used in igraph_i_small_vertex_cut().
 * Let v be any vertex and C a minimum cut, i.e. a smallest vertex set whose removal
 * leaves a graph that is not strongly connected. If v is not in C, then for some other
 * vertex u, C separates v from u or u from v. If v is in C, then putting back only v
 * would make the graph strongly connected, as C is minimum. Thus v lies on all paths
 * from some vertex a to some vertex b. The neighbors of v on such a path show that C
 * separates an in-neighbor of v from an out-neighbor of v. We choose v so that there
 * are the fewest such neighbor pairs.
 */
static igraph_error_t igraph_i_vertex_connectivity_directed(
        const igraph_t *graph,
        igraph_int_t lower_bound,
        igraph_int_t *res) {

    const igraph_int_t vcount = igraph_vcount(graph);
    igraph_int_t v = 0;
    igraph_real_t min_pair_count = IGRAPH_INFINITY;
    igraph_int_t conn = vcount - 1;
    igraph_vector_int_t in_neis, out_neis;

    IGRAPH_VECTOR_INT_INIT_FINALLY(&in_neis, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&out_neis, 0);

    /* The connectivity is at most the smallest number of in- or out-neighbors. */
    for (igraph_int_t i = 0; i < vcount; i++) {
        IGRAPH_CHECK(igraph_neighbors(graph, &in_neis, i, IGRAPH_IN, IGRAPH_NO_LOOPS, IGRAPH_NO_MULTIPLE));
        IGRAPH_CHECK(igraph_neighbors(graph, &out_neis, i, IGRAPH_OUT, IGRAPH_NO_LOOPS, IGRAPH_NO_MULTIPLE));

        const igraph_int_t in_count = igraph_vector_int_size(&in_neis);
        const igraph_int_t out_count = igraph_vector_int_size(&out_neis);
        const igraph_real_t pair_count = (igraph_real_t) in_count * out_count;

        if (in_count < conn) {
            conn = in_count;
        }
        if (out_count < conn) {
            conn = out_count;
        }
        if (pair_count < min_pair_count) {
            v = i;
            min_pair_count = pair_count;
        }
    }

    if (conn > lower_bound) {
        igraph_t split_graph;

        IGRAPH_CHECK(igraph_neighbors(graph, &in_neis, v, IGRAPH_IN, IGRAPH_NO_LOOPS, IGRAPH_NO_MULTIPLE));
        IGRAPH_CHECK(igraph_neighbors(graph, &out_neis, v, IGRAPH_OUT, IGRAPH_NO_LOOPS, IGRAPH_NO_MULTIPLE));

        IGRAPH_CHECK(igraph_i_split_vertices(graph, &split_graph));
        IGRAPH_FINALLY(igraph_destroy, &split_graph);

        /* Separate 'v' from all other vertices, and all other vertices from 'v'. */
        for (igraph_int_t i = 0; i < vcount && conn > lower_bound; i++) {
            IGRAPH_CHECK(igraph_i_reduce_to_st_vertex_connectivity(graph, &split_graph, v, i, &conn));
            IGRAPH_CHECK(igraph_i_reduce_to_st_vertex_connectivity(graph, &split_graph, i, v, &conn));
        }

        /* Separate the in-neighbors of 'v' from its out-neighbors. */
        const igraph_int_t in_count = igraph_vector_int_size(&in_neis);
        const igraph_int_t out_count = igraph_vector_int_size(&out_neis);
        for (igraph_int_t i = 0; i < in_count && conn > lower_bound; i++) {
            for (igraph_int_t j = 0; j < out_count && conn > lower_bound; j++) {
                IGRAPH_CHECK(igraph_i_reduce_to_st_vertex_connectivity(
                    graph, &split_graph, VECTOR(in_neis)[i], VECTOR(out_neis)[j], &conn));
            }
        }

        igraph_destroy(&split_graph);
        IGRAPH_FINALLY_CLEAN(1);
    }

    *res = conn;

    igraph_vector_int_destroy(&out_neis);
    igraph_vector_int_destroy(&in_neis);
    IGRAPH_FINALLY_CLEAN(2);

    return IGRAPH_SUCCESS;
}

/* Checks if a strongly connected graph has a strong articulation point, i.e. a vertex
 * whose removal leaves a graph that is not strongly connected. The graph must have
 * at least two vertices.
 *
 * Let r be any vertex. Another vertex is a strong articulation point precisely if it lies
 * on all paths from r to some third vertex, or on all paths from some third vertex to r.
 * In other words, if it is an inner vertex of one of the two dominator trees rooted in r.
 * This does not tell if r itself is a strong articulation point, thus we use two roots.
 *
 * Reference:
 *
 * G. F. Italiano, L. Laura and F. Santaroni,
 * Finding strong bridges and strong articulation points in linear time,
 * Theoretical Computer Science 447, 74-84 (2012).
 * https://doi.org/10.1016/j.tcs.2011.11.011
 */
static igraph_error_t igraph_i_has_strong_articulation_point(
        const igraph_t *graph, igraph_bool_t *res) {

    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_neimode_t modes[] = { IGRAPH_OUT, IGRAPH_IN };
    igraph_vector_int_t dom;

    *res = false;

    IGRAPH_VECTOR_INT_INIT_FINALLY(&dom, 0);
    for (igraph_int_t root = 0; root < 2 && ! *res; root++) {
        for (igraph_int_t i = 0; i < 2 && ! *res; i++) {
            IGRAPH_CHECK(igraph_dominator_tree(graph, root, &dom, /* domtree= */ NULL, /* leftout= */ NULL, modes[i]));
            for (igraph_int_t j = 0; j < vcount; j++) {
                if (j != root && VECTOR(dom)[j] != root) {
                    *res = true;
                    break;
                }
            }
        }
    }
    igraph_vector_int_destroy(&dom);
    IGRAPH_FINALLY_CLEAN(1);

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_i_small_vertex_cut
 * \brief Finds a vertex cut of limited size, or the vertex connectivity.
 *
 * This function looks for a set of at most \p k vertices whose removal disconnects
 * the graph. It stops as soon as it finds one, which is not necessarily a minimum
 * cut. If there is no such set, it computes the vertex connectivity of the graph.
 *
 * Complete graphs have no vertex cut. Their connectivity is |V| - 1 by definition,
 * or 0 for the null graph.
 *
 * Instead of looking at all vertex pairs, we use the method of Esfahanian and Hakimi.
 * Let v be any vertex and C a minimum cut. If v is not in C, then C separates v from
 * some other vertex. If v is in C, then v has neighbors in every component left after
 * removing C, thus C separates two neighbors of v. We choose v to have the fewest
 * neighbors.
 *
 * Reference:
 *
 * A. H. Esfahanian and S. L. Hakimi,
 * On computing the connectivities of graphs and digraphs,
 * Networks 14, 355-366 (1984).
 * https://doi.org/10.1002/net.3230140211
 *
 * \param graph The input graph. It must be undirected. This is not checked.
 *    Multi-edges and self-loops are ignored.
 * \param k The largest cut size to look for. If zero, the vertex connectivity
 *    is always computed.
 * \param conn Pointer to an integer, must not be \c NULL. If a cut of size at most
 *    \p k exists, the size of the cut that was found is stored here. Otherwise, the
 *    vertex connectivity is stored here.
 * \param cut Pointer to an initialized vector, or \c NULL if the cut is not needed.
 *    The vertex IDs of the cut are stored here. If there is no cut of size at most
 *    \p k, this will be a minimum cut, or empty if the graph is complete. The cut of
 *    a disconnected graph may be empty.
 * \return Error code.
 *
 * Time complexity: O((|V| + d^2) F), where |V| is the number of vertices, d is the
 * minimum degree, and F is the time needed for one maximum flow computation.
 */
igraph_error_t igraph_i_small_vertex_cut(
        const igraph_t *graph, igraph_int_t k,
        igraph_int_t *conn, igraph_vector_int_t *cut) {

    const igraph_int_t vcount = igraph_vcount(graph);
    igraph_t split_graph;
    igraph_vector_t capacity;
    igraph_vector_int_t neis, flow_cut;
    igraph_bool_t complete;

    if (cut) {
        igraph_vector_int_clear(cut);
    }

    if (vcount == 0) {
        *conn = 0;
        return IGRAPH_SUCCESS;
    }

    IGRAPH_CHECK(igraph_is_complete(graph, &complete));
    if (complete) {
        *conn = vcount - 1;
        return IGRAPH_SUCCESS;
    }

    IGRAPH_VECTOR_INT_INIT_FINALLY(&neis, 0);

    /* Find the vertex 'v' with the fewest neighbors. We cannot use
     * igraph_degree(), as it would count multi-edges several times. */
    igraph_int_t v = 0, min_degree = vcount;
    for (igraph_int_t i = 0; i < vcount; i++) {
        IGRAPH_CHECK(igraph_neighbors(graph, &neis, i, IGRAPH_ALL, IGRAPH_NO_LOOPS, IGRAPH_NO_MULTIPLE));
        if (igraph_vector_int_size(&neis) < min_degree) {
            v = i;
            min_degree = igraph_vector_int_size(&neis);
        }
    }

    /* The graph is not complete, therefore 'v' has a non-neighbor,
     * and its neighbors form a cut. */
    IGRAPH_CHECK(igraph_neighbors(graph, &neis, v, IGRAPH_ALL, IGRAPH_NO_LOOPS, IGRAPH_NO_MULTIPLE));
    if (cut) {
        IGRAPH_CHECK(igraph_vector_int_update(cut, &neis));
    }
    *conn = min_degree;

    if (*conn > k) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&flow_cut, 0);
        IGRAPH_VECTOR_INIT_FINALLY(&capacity, 0);

        /* Vertex i becomes an edge i -> i + vcount with ID i and unit capacity.
         * All other edges have a capacity of 'vcount', thus they are never in a
         * minimum cut, and edge IDs in cuts are the same as vertex IDs in 'graph'. */
        IGRAPH_CHECK(igraph_even_tarjan_reduction(graph, &split_graph, &capacity));
        IGRAPH_FINALLY(igraph_destroy, &split_graph);

        /* With i == -1, we separate 'v' from all other vertices. With i >= 0,
         * we separate the ith neighbor of 'v' from the subsequent neighbors. */
        for (igraph_int_t i = -1; i < min_degree && *conn > k; i++) {
            const igraph_int_t source = i < 0 ? v : VECTOR(neis)[i];
            const igraph_int_t target_count = i < 0 ? vcount : min_degree;

            for (igraph_int_t j = i < 0 ? 0 : i + 1; j < target_count && *conn > k; j++) {
                const igraph_int_t target = i < 0 ? j : VECTOR(neis)[j];
                igraph_bool_t adjacent;
                igraph_real_t flow_value;

                IGRAPH_ALLOW_INTERRUPTION();

                if (source == target) {
                    continue;
                }
                IGRAPH_CHECK(igraph_are_adjacent(graph, source, target, &adjacent));
                if (adjacent) {
                    continue;
                }

                IGRAPH_CHECK(igraph_i_maxflow(
                    &split_graph, &flow_value, /* flow= */ NULL, cut ? &flow_cut : NULL,
                    /* partition= */ NULL, /* partition2= */ NULL,
                    source + vcount, target, &capacity, /* stats= */ NULL));

                if (flow_value < *conn) {
                    *conn = (igraph_int_t) flow_value;
                    if (cut) {
                        IGRAPH_CHECK(igraph_vector_int_update(cut, &flow_cut));
                    }
                }
            }
        }

        igraph_destroy(&split_graph);
        igraph_vector_destroy(&capacity);
        igraph_vector_int_destroy(&flow_cut);
        IGRAPH_FINALLY_CLEAN(3);
    }

    igraph_vector_int_destroy(&neis);
    IGRAPH_FINALLY_CLEAN(1);

    return IGRAPH_SUCCESS;
}

/* Use that vertex.connectivity(G) <= edge.connectivity(G) <= min(degree(G))
 *
 * Check if the graph is connected, and if its minimum degree is 1.
 * This is sufficient to determine both the vertex and edge connectivity,
 * which are returned in 'res'. 'found' will indicate if the connectivity
 * could be determined.
 *
 * The graph must have at least two vertices. On the singleton graph, the
 * minimum degree check would be misled by a self-loop.
 */
static igraph_error_t igraph_i_connectivity_checks(
        const igraph_t *graph,
        igraph_int_t *res,
        igraph_bool_t *found) {

    igraph_bool_t conn;
    *found = false;

    IGRAPH_CHECK(igraph_is_connected(graph, &conn, IGRAPH_STRONG));
    if (!conn) {
        *res = 0;
        *found = true;
    } else {
        igraph_vector_int_t degree;
        IGRAPH_VECTOR_INT_INIT_FINALLY(&degree, 0);
        if (!igraph_is_directed(graph)) {
            IGRAPH_CHECK(igraph_degree(graph, &degree, igraph_vss_all(),
                                       IGRAPH_OUT, IGRAPH_LOOPS));
            if (igraph_vector_int_min(&degree) == 1) {
                *res = 1;
                *found = true;
            }
        } else {
            /* directed, check both in- & out-degree */
            IGRAPH_CHECK(igraph_degree(graph, &degree, igraph_vss_all(),
                                       IGRAPH_OUT, IGRAPH_LOOPS));
            if (igraph_vector_int_min(&degree) == 1) {
                *res = 1;
                *found = true;
            } else {
                IGRAPH_CHECK(igraph_degree(graph, &degree, igraph_vss_all(),
                                           IGRAPH_IN, IGRAPH_LOOPS));
                if (igraph_vector_int_min(&degree) == 1) {
                    *res = 1;
                    *found = true;
                }
            }
        }
        igraph_vector_int_destroy(&degree);
        IGRAPH_FINALLY_CLEAN(1);
    }
    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_vertex_connectivity
 * \brief The vertex connectivity of a graph.
 *
 * </para><para> The vertex connectivity of a graph is the minimum
 * vertex connectivity over all pairs of vertices in the graph.
 * </para>
 *
 * <para> The vertex connectivity of a graph is the same as group
 * cohesion as defined by White and Harary.
 *
 * </para><para>
 * Complete graphs have no vertex separators. Their vertex connectivity
 * is taken to be the vertex count minus one.
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * Douglas R. White and Frank Harary: The cohesiveness of blocks in social
 * networks: node connectivity and conditional density.
 * Sociological Methodology 31:305--359, 2001.
 * https://doi.org/10.1111/0081-1750.00098
 *
 * \param graph The input graph.
 * \param res Pointer to an integer, the result will be stored here.
 * \param checks Boolean constant. Whether to check if the graph is
 *    connected or complete and also the degree of the vertices. If the graph is
 *    not (strongly) connected then the connectivity is obviously zero. Otherwise
 *    if the minimum degree is 1 then the vertex connectivity is also
 *    1. If the graph is complete, the connectivity is the vertex count
 *    minus one. If a (strongly) connected graph can be disconnected by
 *    removing a single vertex, the connectivity is 1. It is a good idea to
 *    perform these checks, as they can be done quickly compared to the
 *    connectivity calculation itself. They were suggested by Peter McMahan,
 *    thanks Peter.
 * \return Error code.
 *
 * Time complexity: O((|V| + p) F), where |V| is the number of vertices and F is the
 * time needed for one maximum flow computation, see \ref igraph_maxflow_value().
 * For undirected graphs, p is the square of the minimum degree. For directed graphs,
 * it is the smallest product of the in- and out-degree of a vertex.
 *
 * \sa \ref igraph_st_vertex_connectivity(), \ref igraph_maxflow_value(),
 * and \ref igraph_edge_connectivity().
 */

igraph_error_t igraph_vertex_connectivity(
        const igraph_t *graph, igraph_int_t *res,
        igraph_bool_t checks) {

    igraph_bool_t ret = false;

    /* The vertex connectivity of the null graph and of the singleton graph
     * is zero. This must not depend on 'checks' or on the presence of
     * self-loops, and the code below does not ensure that. */
    if (igraph_vcount(graph) <= 1) {
        *res = 0;
        return IGRAPH_SUCCESS;
    }

    if (checks) {
        IGRAPH_CHECK(igraph_i_connectivity_checks(graph, res, &ret));
    }

    if (checks && !ret) {
        /* The vertex connectivity of a complete graph is vcount-1 by definition.
         * This check cannot be performed within igraph_i_connectivity_checks(),
         * as that function is used both for vertex and edge connectivities.
         * Checking if the graph is complete does not suffice to determine the
         * edge connectivity of a complete multigraph. */
        igraph_bool_t complete;
        IGRAPH_CHECK(igraph_is_complete(graph, &complete));
        if (complete) {
            *res = igraph_vcount(graph) - 1;
            ret = true;
        } else {
            /* The graph is connected and not complete. If removing a single vertex
             * can disconnect it, the connectivity is 1, otherwise it is at least 2. */
            igraph_bool_t has_cut_vertex;
            if (igraph_is_directed(graph)) {
                IGRAPH_CHECK(igraph_i_has_strong_articulation_point(graph, &has_cut_vertex));
            } else {
                igraph_bool_t is_biconnected;
                IGRAPH_CHECK(igraph_is_biconnected(graph, &is_biconnected));
                has_cut_vertex = !is_biconnected;
            }
            if (has_cut_vertex) {
                *res = 1;
                ret = true;
            }
        }
    }

    /* Are we done yet? */
    if (!ret) {
        /* If the above checks were performed, a cut of size 2 is certain to be a minimum
         * cut. Stopping at this size avoids most maximum flow computations. */
        const igraph_int_t lower_bound = checks ? 2 : 0;
        if (igraph_is_directed(graph)) {
            IGRAPH_CHECK(igraph_i_vertex_connectivity_directed(graph, lower_bound, res));
        } else {
            IGRAPH_CHECK(igraph_i_small_vertex_cut(graph, lower_bound, res, /* cut= */ NULL));
        }
    }

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_st_edge_connectivity
 * \brief Edge connectivity of a pair of vertices.
 *
 * The edge connectivity of two vertices (\p source and \p target) is the
 * minimum number of edges that have to be deleted from the graph to eliminate
 * all paths from \p source to \p target.
 *
 * </para><para>This function uses the maximum flow algorithm to calculate
 * the edge connectivity.
 *
 * \param graph The input graph, it has to be directed.
 * \param res Pointer to an integer, the result will be stored here.
 * \param source The ID of the source vertex.
 * \param target The ID of the target vertex.
 * \return Error code.
 *
 * Time complexity: O(|V|^3).
 *
 * \sa \ref igraph_maxflow_value(), \ref igraph_edge_disjoint_paths(),
 * \ref igraph_edge_connectivity(),
 * \ref igraph_st_vertex_connectivity(), \ref
 * igraph_vertex_connectivity().
 */

igraph_error_t igraph_st_edge_connectivity(const igraph_t *graph,
                                           igraph_int_t *res,
                                           igraph_int_t source,
                                           igraph_int_t target) {

    igraph_real_t flow;

    /* igraph_maxflow_value() validates source and target
     * and checks that source != target. */

    IGRAPH_CHECK(igraph_maxflow_value(graph, &flow, source, target, NULL, NULL));
    *res = (igraph_int_t) flow;

    return IGRAPH_SUCCESS;
}


/**
 * \function igraph_edge_connectivity
 * \brief The minimum edge connectivity in a graph.
 *
 * </para><para> This is the minimum of the edge connectivity over all
 * pairs of vertices in the graph. </para>
 *
 * <para>
 * The edge connectivity of a graph is the same as group adhesion as
 * defined by White and Harary.
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * Douglas R. White and Frank Harary: The cohesiveness of blocks in social
 * networks: node connectivity and conditional density.
 * Sociological Methodology 31:305--359, 2001.
 * https://doi.org/10.1111/0081-1750.00098
 *
 * \param graph The input graph.
 * \param res Pointer to an integer, the result will be stored here.
 * \param checks Boolean constant. Whether to check that the graph is
 *    connected and also the degree of the vertices. If the graph is
 *    not (strongly) connected then the connectivity is obviously zero. Otherwise
 *    if the minimum degree is one then the edge connectivity is also
 *    one. It is a good idea to perform these checks, as they can be
 *    done quickly compared to the connectivity calculation itself.
 *    They were suggested by Peter McMahan, thanks Peter.
 * \return Error code.
 *
 * Time complexity: O(log(|V|)*|V|^2) for undirected graphs and
 * O(|V|^4) for directed graphs, but see also the discussion at the
 * documentation of \ref igraph_maxflow_value().
 *
 * \sa \ref igraph_st_edge_connectivity(), \ref igraph_maxflow_value(),
 * \ref igraph_vertex_connectivity().
 */

igraph_error_t igraph_edge_connectivity(const igraph_t *graph,
                                        igraph_int_t *res,
                                        igraph_bool_t checks) {

    igraph_bool_t ret = false;
    igraph_int_t number_of_nodes = igraph_vcount(graph);

    /* igraph_mincut_value returns infinity for the singleton graph,
     * which cannot be cast to an integer. We catch this case early
     * and postulate the edge-connectivity of this graph to be 0.
     * This is consistent with what other software packages return. */
    if (number_of_nodes <= 1) {
        *res = 0;
        return IGRAPH_SUCCESS;
    }

    /* Use that vertex.connectivity(G) <= edge.connectivity(G) <= min(degree(G)) */
    if (checks) {
        IGRAPH_CHECK(igraph_i_connectivity_checks(graph, res, &ret));
    }

    if (!ret) {
        igraph_real_t real_res;
        IGRAPH_CHECK(igraph_mincut_value(graph, &real_res, 0));
        *res = (igraph_int_t)real_res;
    }

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_edge_disjoint_paths
 * \brief The maximum number of edge-disjoint paths between two vertices.
 *
 * A set of paths between two vertices is called edge-disjoint if they do not
 * share any edges. The maximum number of edge-disjoint paths is calculated
 * by this function using maximum flow techniques. Directed paths are
 * considered in directed graphs.
 *
 * </para><para>Note that the number of disjoint paths is the same as the
 * edge connectivity of the two vertices using uniform edge weights.
 *
 * \param graph The input graph, can be directed or undirected.
 * \param res Pointer to an integer variable, the result will be
 *        stored here.
 * \param source The ID of the source vertex.
 * \param target The ID of the target vertex.
 * \return Error code.
 *
 * Time complexity: O(|V|^3), but see the discussion at \ref
 * igraph_maxflow_value().
 *
 * \sa \ref igraph_vertex_disjoint_paths(), \ref
 * igraph_st_edge_connectivity(), \ref igraph_maxflow_value().
 */

igraph_error_t igraph_edge_disjoint_paths(const igraph_t *graph,
                                          igraph_int_t *res,
                                          igraph_int_t source,
                                          igraph_int_t target) {

    igraph_real_t flow;

    if (source == target) {
        IGRAPH_ERROR("Not implemented when the source and target are the same.",
                     IGRAPH_UNIMPLEMENTED);
    }

    IGRAPH_CHECK(igraph_maxflow_value(graph, &flow, source, target, NULL, NULL));

    *res = (igraph_int_t) flow;

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_vertex_disjoint_paths
 * \brief Maximum number of vertex-disjoint paths between two vertices.
 *
 * A set of paths between two vertices is called vertex-disjoint if
 * they share no vertices, other than the endpoints. This function computes
 * the largest number of such paths that can be constructed between
 * a source and a target vertex. The calculation is performed by using maximum
 * flow techniques.
 *
 * </para><para>
 * When there are no edges from the source to the target, the number of
 * vertex-disjoint paths is the same as the vertex connectivity of
 * the two vertices. When some edges are present, each one of them
 * contributes one extra path.
 *
 * \param graph The input graph.
 * \param res Pointer to an integer variable, the result will be
 *        stored here.
 * \param source The ID of the source vertex.
 * \param target The ID of the target vertex.
 * \return Error code.
 *
 * Time complexity: O(|V|^3).
 *
 * \sa \ref igraph_edge_disjoint_paths(),
 * \ref igraph_st_vertex_connectivity(), \ref igraph_maxflow_value().
 */

igraph_error_t igraph_vertex_disjoint_paths(const igraph_t *graph,
                                            igraph_int_t *res,
                                            igraph_int_t source,
                                            igraph_int_t target) {

    igraph_vector_int_t eids;

    if (source == target) {
        IGRAPH_ERROR("Not implemented when the source and target are the same.",
                     IGRAPH_UNIMPLEMENTED);
    }

    IGRAPH_VECTOR_INT_INIT_FINALLY(&eids, 4);
    IGRAPH_CHECK(igraph_get_all_eids_between(graph, &eids, source, target, /*directed*/ true));

    if (igraph_is_directed(graph)) {
        IGRAPH_CHECK(igraph_i_st_vertex_connectivity_directed(graph, res,
                     source, target,
                     IGRAPH_VCONN_NEI_IGNORE));
    } else {
        IGRAPH_CHECK(igraph_i_st_vertex_connectivity_undirected(graph, res,
                     source, target,
                     IGRAPH_VCONN_NEI_IGNORE));
    }

    *res += igraph_vector_int_size(&eids);

    igraph_vector_int_destroy(&eids);
    IGRAPH_FINALLY_CLEAN(1);

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_adhesion
 * \brief Graph adhesion, this is (almost) the same as edge connectivity.
 *
 * </para><para> This quantity is defined by White and Harary
 * and is basically the edge connectivity of the graph
 * with uniform edge weights.
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * Douglas R. White and Frank Harary: The cohesiveness of blocks in social
 * networks: node connectivity and conditional density.
 * Sociological Methodology 31:305--359, 2001.
 * https://doi.org/10.1111/0081-1750.00098
 *
 * \param graph The input graph, either directed or undirected.
 * \param res Pointer to an integer, the result will be stored here.
 * \param checks Boolean constant. Whether to check that the graph is
 *    connected and also the degree of the vertices. If the graph is
 *    not (strongly) connected then the adhesion is obviously zero. Otherwise
 *    if the minimum degree is one then the adhesion is also
 *    one. It is a good idea to perform these checks, as they can be
 *    done quickly compared to the edge connectivity calculation itself.
 *    They were suggested by Peter McMahan, thanks Peter.
 * \return Error code.
 *
 * Time complexity: O(log(|V|)*|V|^2) for undirected graphs and
 * O(|V|^4) for directed graphs, but see also the discussion at the
 * documentation of \ref igraph_maxflow_value().
 *
 * \sa \ref igraph_cohesion(), \ref igraph_maxflow_value(), \ref
 * igraph_edge_connectivity(), \ref igraph_mincut_value().
 */

igraph_error_t igraph_adhesion(const igraph_t *graph,
                               igraph_int_t *res,
                               igraph_bool_t checks) {
    return igraph_edge_connectivity(graph, res, checks);
}

/**
 * \function igraph_cohesion
 * \brief Graph cohesion, this is the same as vertex connectivity.
 *
 * </para><para> This quantity was defined by White and Harary
 * and is the same as the vertex connectivity of a graph.
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * Douglas R. White and Frank Harary: The cohesiveness of blocks in social
 * networks: node connectivity and conditional density.
 * Sociological Methodology 31:305--359, 2001.
 * https://doi.org/10.1111/0081-1750.00098
 *
 * \param graph The input graph.
 * \param res Pointer to an integer variable, the result will be
 *        stored here.
 * \param checks Boolean constant. Whether to perform some quick checks before
 *    the vertex connectivity calculation. It is a good idea to do so. See
 *    \ref igraph_vertex_connectivity() for details.
 * \return Error code.
 *
 * Time complexity: see \ref igraph_vertex_connectivity().
 *
 * \sa \ref igraph_vertex_connectivity(), \ref igraph_adhesion(),
 * \ref igraph_maxflow_value().
 */

igraph_error_t igraph_cohesion(const igraph_t *graph,
                               igraph_int_t *res,
                               igraph_bool_t checks) {

    IGRAPH_CHECK(igraph_vertex_connectivity(graph, res, checks));
    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_gomory_hu_tree
 * \brief Gomory-Hu tree of a graph.
 *
 * </para><para>
 * The Gomory-Hu tree is a concise representation of the value of all the
 * maximum flows (or minimum cuts) in a graph. The vertices of the tree
 * correspond exactly to the vertices of the original graph in the same order.
 * Edges of the Gomory-Hu tree are annotated by flow values.  The value of
 * the maximum flow (or minimum cut) between an arbitrary (u,v) vertex
 * pair in the original graph is then given by the minimum flow value (i.e.
 * edge annotation) along the shortest path between u and v in the
 * Gomory-Hu tree.
 *
 * </para><para>This implementation uses Gusfield's algorithm to construct the
 * Gomory-Hu tree. See the following paper for more details:
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * Gusfield D: Very simple methods for all pairs network flow analysis. SIAM J
 * Comput 19(1):143-155, 1990
 * https://doi.org/10.1137/0219009.
 *
 * \param graph The input graph.
 * \param tree  Pointer to an uninitialized graph; the result will be
 *              stored here.
 * \param flows Pointer to an uninitialized vector; the flow values
 *              corresponding to each edge in the Gomory-Hu tree will
 *              be returned here. You may pass a NULL pointer here if you are
 *              not interested in the flow values.
 * \param capacity Vector containing the capacity of the edges. Capacities
 *        must be non-negative. If \c NULL, then every edge is considered
 *        to have capacity 1.
 * \return Error code.
 *
 * Time complexity: O(|V|^4) since it performs a max-flow calculation
 * between vertex zero and every other vertex and max-flow is
 * O(|V|^3).
 *
 * \sa \ref igraph_maxflow()
 */
igraph_error_t igraph_gomory_hu_tree(const igraph_t *graph,
                                     igraph_t *tree,
                                     igraph_vector_t *flows,
                                     const igraph_vector_t *capacity) {

    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_int_t source, target, mid, i, n;
    igraph_vector_int_t neighbors;
    igraph_vector_t flow_values;
    igraph_vector_int_t partition;
    igraph_vector_int_t partition2;
    igraph_real_t flow_value;

    if (igraph_is_directed(graph)) {
        IGRAPH_ERROR("Gomory-Hu tree can only be calculated for undirected graphs.",
                     IGRAPH_EINVAL);
    }
    IGRAPH_CHECK(igraph_i_check_capacity(graph, capacity));

    /* Allocate memory */
    IGRAPH_VECTOR_INT_INIT_FINALLY(&neighbors, no_of_nodes);
    IGRAPH_VECTOR_INIT_FINALLY(&flow_values, no_of_nodes);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&partition, 0);
    IGRAPH_VECTOR_INT_INIT_FINALLY(&partition2, 0);

    /* Initialize the tree: every edge points to node 0 */
    /* Actually, this is done implicitly since both 'neighbors' and 'flow_values' are
     * initialized to zero already */

    /* For each source vertex except vertex zero... */
    for (source = 1; source < no_of_nodes; source++) {
        IGRAPH_ALLOW_INTERRUPTION();
        IGRAPH_PROGRESS("Gomory-Hu tree", (100.0 * (source - 1)) / (no_of_nodes - 1), 0);

        /* Find its current neighbor in the tree */
        target = VECTOR(neighbors)[source];

        /* Find the maximum flow between source and target */
        IGRAPH_CHECK(igraph_i_maxflow(graph, &flow_value, NULL, NULL, &partition, &partition2,
                                      source, target, capacity, NULL));

        /* Store the maximum flow */
        VECTOR(flow_values)[source] = flow_value;

        /* Update the tree */
        /* igraph_maxflow() guarantees that the source vertex will be in &partition
         * and not in &partition2 so we need to iterate over &partition to find
         * all the nodes that are of interest to us */
        n = igraph_vector_int_size(&partition);
        for (i = 0; i < n; i++) {
            mid = VECTOR(partition)[i];
            if (mid != source) {
                if (VECTOR(neighbors)[mid] == target) {
                    VECTOR(neighbors)[mid] = source;
                } else if (VECTOR(neighbors)[target] == mid) {
                    VECTOR(neighbors)[target] = source;
                    VECTOR(neighbors)[source] = mid;
                    VECTOR(flow_values)[source] = VECTOR(flow_values)[target];
                    VECTOR(flow_values)[target] = flow_value;
                }
            }
        }
    }

    IGRAPH_PROGRESS("Gomory-Hu tree", 100.0, 0);

    /* Re-use the 'partition' vector as an edge list now */
    IGRAPH_CHECK(igraph_vector_int_resize(&partition, no_of_nodes > 0 ? 2 * (no_of_nodes - 1) : 0));
    for (i = 1, mid = 0; i < no_of_nodes; i++, mid += 2) {
        VECTOR(partition)[mid]   = i;
        VECTOR(partition)[mid + 1] = VECTOR(neighbors)[i];
    }

    /* Return the flow values to the caller. This is done before creating the
     * tree so that no step can fail after the tree was created. */
    if (flows != 0) {
        IGRAPH_CHECK(igraph_vector_update(flows, &flow_values));
        if (no_of_nodes > 0) {
            igraph_vector_remove(flows, 0);
        }
    }

    /* Create the tree graph; we use igraph_subgraph_from_edges here to keep the
     * graph and vertex attributes */
    IGRAPH_CHECK(igraph_subgraph_from_edges(graph, tree, igraph_ess_none(), 0));
    IGRAPH_FINALLY(igraph_destroy, tree);
    IGRAPH_CHECK(igraph_add_edges(tree, &partition, 0));
    IGRAPH_FINALLY_CLEAN(1); /* ownership of 'tree' passed to the caller */

    /* Free the allocated memory */
    igraph_vector_int_destroy(&partition2);
    igraph_vector_int_destroy(&partition);
    igraph_vector_destroy(&flow_values);
    igraph_vector_int_destroy(&neighbors);
    IGRAPH_FINALLY_CLEAN(4);

    return IGRAPH_SUCCESS;
}
