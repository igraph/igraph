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

/* The original version of this file was written by Joerg Reichardt
   The original copyright notice follows here */

/***************************************************************************
                          main.cpp  -  description
                             -------------------
    begin                : Tue Jul 13 11:26:47 CEST 2004
    copyright            : (C) 2004 by
    email                :
 ***************************************************************************/

/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/

#include "NetDataTypes.h"
#include "NetRoutines.h"
#include "pottsmodel_2.h"

#include "igraph_community.h"
#include "igraph_components.h"
#include "igraph_error.h"
#include "igraph_interface.h"
#include "igraph_properties.h"

#include "core/interruption.h"
#include "core/exceptions.h"

#include <cmath> /* std::isfinite() */

/* Exception handling in this file: C++ code that may throw while objects are registered
 * with IGRAPH_FINALLY() must be wrapped in IGRAPH_HANDLE_EXCEPTIONS() within the function
 * that owns these objects. A handler in a caller would be too late: it would free the
 * finally stack when the registered objects, usually local variables, no longer exist.
 * Code that runs with nothing of its own on the finally stack, such as the annealing loop
 * of igraph_i_community_spinglass_orig(), may rely on the handler of its caller. */

static igraph_error_t igraph_i_community_spinglass_orig(
        const igraph_t *graph,
        const igraph_vector_t *weights,
        igraph_real_t *modularity,
        igraph_real_t *temperature,
        igraph_vector_int_t *membership,
        igraph_vector_int_t *csize,
        igraph_int_t spins,
        igraph_bool_t parupdate,
        igraph_real_t starttemp,
        igraph_real_t stoptemp,
        igraph_real_t coolfact,
        igraph_spincomm_update_t update_rule,
        igraph_real_t gamma);

static igraph_error_t igraph_i_community_spinglass_negative(
        const igraph_t *graph,
        const igraph_vector_t *weights,
        igraph_real_t *modularity,
        igraph_real_t *temperature,
        igraph_vector_int_t *membership,
        igraph_vector_int_t *csize,
        igraph_int_t spins,
        igraph_bool_t parupdate,
        igraph_real_t starttemp,
        igraph_real_t stoptemp,
        igraph_real_t coolfact,
        igraph_spincomm_update_t update_rule,
        igraph_real_t gamma,
        igraph_real_t gamma_minus);

/* Computes the value of the objective function that spinglass maximizes, normalized by
 * the total edge weight, for the given membership vector. This is the value reported in
 * the 'modularity' output of igraph_community_spinglass(). Self-loops must have been
 * rejected by the caller, and for the original implementation, weights must be
 * non-negative and the graph undirected. 'weights' may be NULL.
 *
 * Original implementation, configuration model (equal to igraph_modularity()):
 *
 *     Q = 1/(2m) sum_ij (A_ij - gamma k_i k_j / (2m)) delta(c_i, c_j)
 *
 * Original implementation, simple (Erdos-Renyi) null model, with p = 2m / (n (n-1)):
 *
 *     Q = 1/(2m) sum_{i != j} (A_ij - gamma p) delta(c_i, c_j)
 *
 * Implementation for negative weights (directed or undirected): with Q+ and Q- being
 * igraph_modularity() computed from the positive weights at resolution gamma, and from
 * the absolute values of the negative weights at resolution gamma_minus,
 *
 *     Q = (m+ Q+ - m- Q-) / (m+ + m-)
 *
 * where m+ and m- are the total positive and absolute negative weights. A term whose
 * total weight is zero is dropped. The result is NaN when the total weight is zero, or
 * for the simple null model when there are fewer than two vertices.
 */
static igraph_error_t igraph_i_spinglass_objective(
        const igraph_t *graph, const igraph_vector_t *weights,
        const igraph_vector_int_t *membership,
        igraph_spincomm_update_t update_rule,
        igraph_spinglass_implementation_t implementation,
        igraph_real_t gamma, igraph_real_t gamma_minus,
        igraph_real_t *result) {

    const igraph_int_t vcount = igraph_vcount(graph);
    const igraph_int_t ecount = igraph_ecount(graph);

    if (implementation == IGRAPH_SPINCOMM_IMP_NEG) {
        igraph_vector_t weights_pos, weights_neg;
        igraph_real_t m_pos = 0, m_neg = 0, q_pos = 0, q_neg = 0;

        IGRAPH_VECTOR_INIT_FINALLY(&weights_pos, ecount);
        IGRAPH_VECTOR_INIT_FINALLY(&weights_neg, ecount);
        for (igraph_int_t eid = 0; eid < ecount; eid++) {
            const igraph_real_t w = weights ? VECTOR(*weights)[eid] : 1.0;
            if (w > 0) {
                VECTOR(weights_pos)[eid] = w;
                m_pos += w;
            } else {
                VECTOR(weights_neg)[eid] = -w;
                m_neg -= w;
            }
        }
        if (m_pos > 0) {
            IGRAPH_CHECK(igraph_modularity(graph, membership, &weights_pos, gamma,
                                           IGRAPH_DIRECTED, &q_pos));
        }
        if (m_neg > 0) {
            IGRAPH_CHECK(igraph_modularity(graph, membership, &weights_neg, gamma_minus,
                                           IGRAPH_DIRECTED, &q_neg));
        }
        igraph_vector_destroy(&weights_neg);
        igraph_vector_destroy(&weights_pos);
        IGRAPH_FINALLY_CLEAN(2);

        *result = (m_pos + m_neg > 0) ? (m_pos * q_pos - m_neg * q_neg) / (m_pos + m_neg) : IGRAPH_NAN;
    } else if (update_rule == IGRAPH_SPINCOMM_UPDATE_CONFIG) {
        IGRAPH_CHECK(igraph_modularity(graph, membership, weights, gamma, IGRAPH_UNDIRECTED, result));
    } else {
        /* Simple null model. The sum over all ordered pairs i != j within communities is
         * twice the total weight of within-community edges, minus gamma p times the
         * number of ordered vertex pairs within communities. */
        igraph_vector_int_t comm_size;
        igraph_real_t m = 0, m_in = 0, pairs_in = 0;
        const igraph_int_t comm_count = vcount > 0 ? igraph_vector_int_max(membership) + 1 : 0;

        IGRAPH_VECTOR_INT_INIT_FINALLY(&comm_size, comm_count);
        for (igraph_int_t v = 0; v < vcount; v++) {
            VECTOR(comm_size)[ VECTOR(*membership)[v] ]++;
        }
        for (igraph_int_t c = 0; c < comm_count; c++) {
            const igraph_real_t size = VECTOR(comm_size)[c];
            pairs_in += size * (size - 1);
        }
        igraph_vector_int_destroy(&comm_size);
        IGRAPH_FINALLY_CLEAN(1);

        for (igraph_int_t eid = 0; eid < ecount; eid++) {
            const igraph_real_t w = weights ? VECTOR(*weights)[eid] : 1.0;
            m += w;
            if (VECTOR(*membership)[IGRAPH_FROM(graph, eid)] == VECTOR(*membership)[IGRAPH_TO(graph, eid)]) {
                m_in += w;
            }
        }

        if (vcount < 2 || m == 0) {
            *result = IGRAPH_NAN;
        } else {
            const igraph_real_t p = 2 * m / ((igraph_real_t) vcount * (vcount - 1));
            *result = (2 * m_in - gamma * p * pairs_in) / (2 * m);
        }
    }

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_community_spinglass
 * \brief Community detection based on statistical mechanics.
 *
 * This function implements the community structure detection
 * algorithm proposed by Joerg Reichardt and Stefan Bornholdt.
 * The algorithm is described in their paper:
 *
 * </para><para>
 * Statistical Mechanics of
 * Community Detection, https://arxiv.org/abs/cond-mat/0603718 .
 *
 * </para><para>
 * From version 0.6, igraph also supports an extension to
 * the algorithm that allows negative edge weights. This is described
 * in V. A. Traag and Jeroen Bruggeman: Community detection in networks
 * with positive and negative links, https://arxiv.org/abs/0811.2329 .
 *
 * \param graph The input graph, it may be directed but the direction
 *     of the edges is ignored by the algorithm.
 * \param weights The vector giving the edge weights, it may be \c NULL,
 *     in which case all edges are weighted equally. The edge weights
 *     must be positive unless using the \c IGRAPH_SPINCOMM_IMP_NEG
 *     implementation.
 * \param modularity Pointer to a real number, if not \c NULL then the
 *     modularity score of the solution will be stored here. This is the
 *     generalized modularity, taking into account the resolution parameter
 *     \p gamma. See \ref igraph_modularity() for details.
 * \param temperature Pointer to a real number, if not \c NULL then
 *     the temperature at the end of the algorithm will be stored
 *     here.
 * \param membership Pointer to an initialized vector or \c NULL. If
 *     not \c NULL then the result of the clustering will be stored
 *     here. For each vertex, the number of its cluster is given, with the
 *     first cluster numbered zero. The vector will be resized as
 *     needed.
 * \param csize Pointer to an initialized vector or \c NULL. If not \c
 *     NULL then the sizes of the clusters will be stored here in cluster
 *     number order. The vector will be resized as needed.
 * \param spins Integer giving the number of spins, i.e. the maximum
 *     number of clusters. Even if the number of spins is high the number of
 *     clusters in the result might be small.
 * \param parupdate A Boolean constant, whether to update all spins in
 *     parallel. It is not implemented in the \c IGRAPH_SPINCOMM_IMP_NEG
 *     implementation.
 * \param starttemp Real number, the temperature at the start. A reasonable
 *     default is 1.0.
 * \param stoptemp Real number, the algorithm stops at this temperature. A
 *     reasonable default is 0.01.
 * \param coolfact Real number, the cooling factor for the simulated
 *     annealing. A reasonable default is 0.99.
 * \param update_rule The type of the update rule. Possible values: \c
 *     IGRAPH_SPINCOMM_UPDATE_SIMPLE and \c
 *     IGRAPH_SPINCOMM_UPDATE_CONFIG. Basically this parameter defines
 *     the null model based on which the actual clustering is done. If
 *     this is \c IGRAPH_SPINCOMM_UPDATE_SIMPLE then the random graph
 *     (i.e. G(n,p)), if it is \c IGRAPH_SPINCOMM_UPDATE_CONFIG then the
 *     configuration model is used. The configuration means that the
 *     baseline for the clustering is a random graph with the same
 *     degree distribution as the input graph.
 * \param gamma Real number. The gamma parameter of the algorithm,
 *     acting as a resolution parameter. Smaller values typically lead to
 *     larger clusters, larger values typically lead to smaller clusters.
 * \param implementation Constant, chooses between the two
 *     implementations of the spin-glass algorithm that are included
 *     in igraph. \c IGRAPH_SPINCOMM_IMP_ORIG selects the original
 *     implementation, this is faster, \c IGRAPH_SPINCOMM_IMP_NEG selects
 *     an implementation that allows negative edge weights.
 * \param gamma_minus Real number. Parameter for the \c IGRAPH_SPINCOMM_IMP_NEG
 *     implementation. This acts as a resolution parameter for the negative part
 *     of the network. Smaller values of \p gamma_minus lead to fewer negative
 *     edges within clusters. If this argument is set to zero, the algorithm
 *     reduces to a graph coloring algorithm when all edges have negative
 *     weights, using the number of spins as the number of colors.
 * \return Error code.
 *
 * \sa \ref igraph_community_spinglass_single() for calculating the community
 * of a single vertex.
 *
 * Time complexity: TODO.
 *
 */

igraph_error_t igraph_community_spinglass(const igraph_t *graph,
                               const igraph_vector_t *weights,
                               igraph_real_t *modularity,
                               igraph_real_t *temperature,
                               igraph_vector_int_t *membership,
                               igraph_vector_int_t *csize,
                               igraph_int_t spins,
                               igraph_bool_t parupdate,
                               igraph_real_t starttemp,
                               igraph_real_t stoptemp,
                               igraph_real_t coolfact,
                               igraph_spincomm_update_t update_rule,
                               igraph_real_t gamma,
                               igraph_spinglass_implementation_t implementation,
                               igraph_real_t gamma_minus) {

    /* Checks shared by both implementations */

    if (spins < 2) {
        IGRAPH_ERROR("Number of spins must be at least 2.", IGRAPH_EINVAL);
    }
    if (update_rule != IGRAPH_SPINCOMM_UPDATE_SIMPLE &&
        update_rule != IGRAPH_SPINCOMM_UPDATE_CONFIG) {
        IGRAPH_ERROR("Invalid update rule for spinglass community detection.", IGRAPH_EINVAL);
    }
    if (weights) {
        const igraph_int_t ecount = igraph_ecount(graph);
        if (igraph_vector_size(weights) != ecount) {
            IGRAPH_ERROR("Invalid edge weight vector length.", IGRAPH_EINVAL);
        }
        if (!igraph_vector_is_all_finite(weights)) {
            IGRAPH_ERROR("Edge weights must be finite for spinglass community detection.", IGRAPH_EINVAL);
        }
        if (ecount > 0) {
            igraph_real_t min, max;
            igraph_vector_minmax(weights, &min, &max);
            if (min == 0 && max == 0) {
                IGRAPH_ERROR("Spinglass community detection requires at least one non-zero edge weight.",
                             IGRAPH_EINVAL);
            }
        }
    }
    if (!(gamma >= 0.0 && std::isfinite(gamma))) {
        IGRAPH_ERROR("The gamma value must be non-negative and finite.", IGRAPH_EINVAL);
    }
    if (!std::isfinite(starttemp) || !std::isfinite(stoptemp)) {
        IGRAPH_ERROR("Starting and stopping temperatures must be finite.", IGRAPH_EINVAL);
    }

    /* The spinglass code does not handle self-loops. */
    igraph_bool_t has_loop;
    IGRAPH_CHECK(igraph_has_loop(graph, &has_loop));
    if (has_loop) {
        IGRAPH_ERROR("Spinglass community detection does not support graphs with self-loops. Remove them first.",
                     IGRAPH_EINVAL);
    }

    IGRAPH_HANDLE_EXCEPTIONS(
        switch (implementation) {
        case IGRAPH_SPINCOMM_IMP_ORIG:
            return igraph_i_community_spinglass_orig(graph, weights, modularity,
                    temperature, membership, csize,
                    spins, parupdate, starttemp,
                    stoptemp, coolfact, update_rule,
                    gamma);
            break;
        case IGRAPH_SPINCOMM_IMP_NEG:
            return igraph_i_community_spinglass_negative(graph, weights, modularity,
                    temperature, membership, csize,
                    spins, parupdate, starttemp,
                    stoptemp, coolfact,
                    update_rule, gamma,
                    gamma_minus);
            break;
        default:
            IGRAPH_ERROR("Unknown implementation in spinglass community detection.",
                         IGRAPH_EINVAL);
        }
    );
}

static igraph_error_t igraph_i_community_spinglass_orig(
        const igraph_t *graph,
        const igraph_vector_t *weights,
        igraph_real_t *modularity,
        igraph_real_t *temperature,
        igraph_vector_int_t *membership,
        igraph_vector_int_t *csize,
        igraph_int_t spins,
        igraph_bool_t parupdate,
        igraph_real_t starttemp,
        igraph_real_t stoptemp,
        igraph_real_t coolfact,
        igraph_spincomm_update_t update_rule,
        igraph_real_t gamma) {

    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_int_t changes, runs;
    igraph_bool_t use_weights = false;
    bool zeroT;
    double kT, acc, prob;

    /* Check arguments */

    if (igraph_is_directed(graph)) {
        IGRAPH_ERROR("The original implementation of spinglass community detection does not support "
                     "directed graphs. Convert the graph to undirected first.",
                     IGRAPH_UNIMPLEMENTED);
    }
    if (weights) {
        use_weights = true;
        if (igraph_vector_size(weights) > 0 && igraph_vector_min(weights) < 0) {
            IGRAPH_ERROR(
                "Weights must not be negative when using the original implementation of spinglass community detection. "
                "Select the implementation meant for negative weights.",
                IGRAPH_EINVAL);
        }
    }
    /* A zero cooling factor is allowed only in zero temperature mode, where it is not used. */
    if (!(coolfact >= 0 && coolfact < 1.0) || (coolfact == 0 && !(starttemp == 0 && stoptemp == 0))) {
        IGRAPH_ERROR("Cooling factor must be positive and strictly smaller than 1.", IGRAPH_EINVAL);
    }
    if ( !(starttemp == 0 && stoptemp == 0) ) {
        if (! (starttemp > 0 && stoptemp > 0)) {
            IGRAPH_ERROR("Starting and stopping temperatures must be both positive or both zero.",
                         IGRAPH_EINVAL);
        }
        if (starttemp <= stoptemp) {
            IGRAPH_ERROR("The starting temperature must be larger than the stopping temperature.",
                         IGRAPH_EINVAL);
        }
    }

    /* The spinglass algorithm does not handle the trivial cases of the
       null and singleton graphs, so we catch them here. */
    if (no_of_nodes < 2) {
        if (membership) {
            IGRAPH_CHECK(igraph_vector_int_resize(membership, no_of_nodes));
            igraph_vector_int_null(membership);
        }
        if (modularity) {
            /* Use a temporary membership vector, as 'membership' may be NULL. */
            igraph_vector_int_t tmp_membership;
            IGRAPH_VECTOR_INT_INIT_FINALLY(&tmp_membership, no_of_nodes);
            IGRAPH_CHECK(igraph_i_spinglass_objective(graph, weights, &tmp_membership, update_rule,
                                                      IGRAPH_SPINCOMM_IMP_ORIG, gamma, 0, modularity));
            igraph_vector_int_destroy(&tmp_membership);
            IGRAPH_FINALLY_CLEAN(1);
        }
        if (temperature) {
            *temperature = stoptemp;
        }
        if (csize) {
            /* 0 clusters for 0 nodes, 1 cluster for 1 node */
            IGRAPH_CHECK(igraph_vector_int_resize(csize, no_of_nodes));
            igraph_vector_int_fill(csize, 1);
        }
        return IGRAPH_SUCCESS;
    }

    /* Check whether we have a single component */
    igraph_bool_t conn;
    IGRAPH_CHECK(igraph_is_connected(graph, &conn, IGRAPH_WEAK));
    if (!conn) {
        IGRAPH_ERROR("Cannot work with an unconnected graph.", IGRAPH_EINVAL);
    }

    network net;

    /* Transform the igraph_t */
    IGRAPH_CHECK(igraph_i_read_network_spinglass(graph, weights,
                                       &net, use_weights));

    prob = 2.0 * net.sum_weights / double(net.node_list.Size())
           / double(net.node_list.Size() - 1);

    PottsModel pm(&net, spins, update_rule);

    /* starttemp == stoptemp == 0 selects an undocumented "zero temperature" mode,
       inherited from the original code of Reichardt and Bornholdt: no annealing is
       done. Starting from a random configuration, the HeatBath*ZeroTemp() functions
       greedily move vertices to the best spin, in at most 150 rounds of 50 sweeps.
       This is much faster than annealing but gives clearly lower quality results.
       It is kept only for compatibility. Its removal should be considered, with
       care, as some users may rely on it. The implementation meant for negative
       weights has no such mode and rejects these values. */
    if ((stoptemp == 0.0) && (starttemp == 0.0)) {
        zeroT = true;
    } else {
        zeroT = false;
    }
    if (!zeroT) {
        kT = pm.FindStartTemp(gamma, prob, starttemp);
    } else {
        kT = stoptemp;
    }
    /* assign random initial configuration */
    pm.assign_initial_conf(-1);
    runs = 0;
    changes = 1;

    while (changes > 0 && (kT / stoptemp > 1.0 || (zeroT && runs < 150))) {

        IGRAPH_ALLOW_INTERRUPTION();

        runs++;
        if (!zeroT) {
            kT *= coolfact;
            if (parupdate) {
                changes = pm.HeatBathParallelLookup(gamma, prob, kT, 50);
            } else {
                acc = pm.HeatBathLookup(gamma, prob, kT, 50);
                if (acc < (1.0 - 1.0 / double(spins)) * 0.01) {
                    changes = 0;
                } else {
                    changes = 1;
                }
            }
        } else {
            if (parupdate) {
                changes = pm.HeatBathParallelLookupZeroTemp(gamma, prob, 50);
            } else {
                acc = pm.HeatBathLookupZeroTemp(gamma, prob, 50);
                /* less than 1 percent acceptance ratio */
                if (acc < (1.0 - 1.0 / double(spins)) * 0.01) {
                    changes = 0;
                } else {
                    changes = 1;
                }
            }
        }
    } /* while loop */

    /* The modularity computed by WriteClusters() is incorrect for weighted graphs
       and for the simple update rule, so we compute it ourselves. A temporary
       membership vector is used if 'membership' is NULL. */
    igraph_vector_int_t tmp_membership;
    igraph_vector_int_t *memb = membership;
    if (modularity && !membership) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&tmp_membership, 0);
        memb = &tmp_membership;
    }

    /* Exceptions must be handled here, while tmp_membership is still alive. */
    IGRAPH_HANDLE_EXCEPTIONS(
        IGRAPH_CHECK(pm.WriteClusters(nullptr, temperature, csize, memb, kT, gamma));
    );

    if (modularity) {
        IGRAPH_CHECK(igraph_i_spinglass_objective(graph, weights, memb, update_rule,
                                                  IGRAPH_SPINCOMM_IMP_ORIG, gamma, 0, modularity));
    }

    if (memb == &tmp_membership) {
        igraph_vector_int_destroy(&tmp_membership);
        IGRAPH_FINALLY_CLEAN(1);
    }

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_community_spinglass_single
 * \brief Community of a single node based on statistical mechanics.
 *
 * This function implements the community structure detection
 * algorithm proposed by Joerg Reichardt and Stefan Bornholdt. It is
 * described in their paper:
 *
 * </para><para>
 * Statistical Mechanics of
 * Community Detection, https://arxiv.org/abs/cond-mat/0603718 .
 *
 * </para><para>
 * This function calculates the community of a single vertex without
 * calculating all the communities in the graph.
 *
 * \param graph The input graph, it may be directed but the direction
 *    of the edges is not used in the algorithm.
 * \param weights Pointer to a vector with the weights of the edges.
 *    Alternatively \c NULL can be supplied to have the same weight
 *    for every edge.
 * \param vertex The vertex ID of the vertex of which this community is
 *    calculated.
 * \param community Pointer to an initialized vector, the result, the
 *    IDs of the vertices in the community of the input vertex will be
 *    stored here. The vector will be resized as needed.
 * \param cohesion Pointer to a real variable, if not \c NULL the
 *     cohesion index of the community will be stored here.
 * \param adhesion Pointer to a real variable, if not \c NULL the
 *     adhesion index of the community will be stored here.
 * \param inner_links Pointer to a real, if not \c NULL the
 *     number of edges within the community (or the sum of their weights)
 *     is stored here.
 * \param outer_links Pointer to a real, if not \c NULL the
 *     number of edges between the community and the rest of the graph
 *     (or the sum of their weights) will be stored here.
 * \param spins The number of spins to use, this can be higher than
 *    the actual number of clusters in the network, in which case some
 *    clusters will contain zero vertices.
 * \param update_rule The type of the update rule. Possible values: \c
 *     IGRAPH_SPINCOMM_UPDATE_SIMPLE and \c
 *     IGRAPH_SPINCOMM_UPDATE_CONFIG. Basically this parameter defines
 *     the null model based on which the actual clustering is done. If
 *     this is \c IGRAPH_SPINCOMM_UPDATE_SIMPLE then the random graph
 *     (i.e. G(n,p)), if it is \c IGRAPH_SPINCOMM_UPDATE_CONFIG then the
 *     configuration model is used. The configuration means that the
 *     baseline for the clustering is a random graph with the same
 *     degree distribution as the input graph.
 * \param gamma Real number. The gamma parameter of the
 *     algorithm. This defines the weight of the missing and existing
 *     links in the quality function for the clustering. The default
 *     value in the original code was 1.0, which is equal weight to
 *     missing and existing edges. Smaller values make the existing
 *     links contribute more to the energy function which is minimized
 *     in the algorithm. Bigger values make the missing links more
 *     important. (If my understanding is correct.)
 * \return Error code.
 *
 * \sa \ref igraph_community_spinglass() for the traditional version of the
 * algorithm.
 *
 * Time complexity: TODO.
 */

igraph_error_t igraph_community_spinglass_single(const igraph_t *graph,
                                      const igraph_vector_t *weights,
                                      igraph_int_t vertex,
                                      igraph_vector_int_t *community,
                                      igraph_real_t *cohesion,
                                      igraph_real_t *adhesion,
                                      igraph_real_t *inner_links,
                                      igraph_real_t *outer_links,
                                      igraph_int_t spins,
                                      igraph_spincomm_update_t update_rule,
                                      igraph_real_t gamma) {
    IGRAPH_HANDLE_EXCEPTIONS(
        igraph_bool_t use_weights = false;
        char startnode[SPINGLASS_MAX_NAME_LEN];

        /* Check arguments */

        if (spins < 2) {
            IGRAPH_ERROR("Number of spins must be at least 2.", IGRAPH_EINVAL);
        }
        if (igraph_is_directed(graph)) {
            IGRAPH_ERROR("Single-vertex spinglass community detection does not support directed graphs. "
                         "Convert the graph to undirected first.",
                         IGRAPH_UNIMPLEMENTED);
        }
        if (update_rule != IGRAPH_SPINCOMM_UPDATE_SIMPLE &&
            update_rule != IGRAPH_SPINCOMM_UPDATE_CONFIG) {
            IGRAPH_ERROR("Invalid update rule for spinglass community detection.", IGRAPH_EINVAL);
        }
        if (update_rule == IGRAPH_SPINCOMM_UPDATE_SIMPLE) {
            IGRAPH_ERROR("Single-vertex spinglass community detection supports only the "
                         "configuration model update rule.", IGRAPH_UNIMPLEMENTED);
        }
        if (weights) {
            if (igraph_vector_size(weights) != igraph_ecount(graph)) {
                IGRAPH_ERROR("Invalid edge weight vector length.", IGRAPH_EINVAL);
            }
            if (!igraph_vector_is_all_finite(weights)) {
                IGRAPH_ERROR("Edge weights must be finite for spinglass community detection.", IGRAPH_EINVAL);
            }
            if (igraph_vector_size(weights) > 0) {
                const igraph_real_t min = igraph_vector_min(weights);
                const igraph_real_t max = igraph_vector_max(weights);
                if (min < 0) {
                    IGRAPH_ERROR("Weights must not be negative for single-vertex spinglass community detection.",
                                 IGRAPH_EINVAL);
                }
                if (max == 0) {
                    IGRAPH_ERROR("Spinglass community detection requires at least one non-zero edge weight.",
                                 IGRAPH_EINVAL);
                }
            }
            use_weights = 1;
        }
        if (!(gamma >= 0.0 && std::isfinite(gamma))) {
            IGRAPH_ERROR("The gamma value must be non-negative and finite.", IGRAPH_EINVAL);
        }
        if (vertex < 0 || vertex >= igraph_vcount(graph)) {
            IGRAPH_ERROR("Invalid vertex ID.", IGRAPH_EINVVID);
        }
        /* The spinglass code does not handle self-loops. */
        igraph_bool_t has_loop;
        IGRAPH_CHECK(igraph_has_loop(graph, &has_loop));
        if (has_loop) {
            IGRAPH_ERROR("Spinglass community detection does not support graphs with self-loops. Remove them first.",
                         IGRAPH_EINVAL);
        }

        /* Check whether we have a single component */
        igraph_bool_t conn;
        IGRAPH_CHECK(igraph_is_connected(graph, &conn, IGRAPH_WEAK));
        if (!conn) {
            IGRAPH_ERROR("Cannot work with a disconnected graph.", IGRAPH_EINVAL);
        }

        network net;

        /* Transform the igraph_t */
        IGRAPH_CHECK(igraph_i_read_network_spinglass(graph, weights,
                                           &net, use_weights));

        PottsModel pm(&net, spins, update_rule);

        /* assign_initial_conf() also stores the strength of each vertex in its weight property
         * and computes the total strength, both of which FindCommunityFromStart() needs.
         * The initial spins themselves are not used: this algorithm is deterministic.
         * Assign the same spin to all vertices instead of random ones, so that the random
         * number generator is not advanced. */
        pm.assign_initial_conf(1);
        snprintf(startnode, sizeof(startnode) / sizeof(startnode[0]), "%" IGRAPH_PRId "", vertex + 1);
        IGRAPH_CHECK(pm.FindCommunityFromStart(gamma, startnode, community,
                                   cohesion, adhesion, inner_links, outer_links));
    );

    return IGRAPH_SUCCESS;
}

static igraph_error_t igraph_i_community_spinglass_negative(
        const igraph_t *graph,
        const igraph_vector_t *weights,
        igraph_real_t *modularity,
        igraph_real_t *temperature,
        igraph_vector_int_t *membership,
        igraph_vector_int_t *csize,
        igraph_int_t spins,
        igraph_bool_t parupdate,
        igraph_real_t starttemp,
        igraph_real_t stoptemp,
        igraph_real_t coolfact,
        igraph_spincomm_update_t update_rule,
        igraph_real_t gamma,
        igraph_real_t gamma_minus) {

    igraph_int_t no_of_nodes = igraph_vcount(graph);
    igraph_bool_t use_weights = false;
    double kT, acc;

    /* Check arguments */

    if (parupdate) {
        IGRAPH_ERROR("The implementation of spinglass community detection meant for negative weights "
                     "does not support parallel spin updates.",
                     IGRAPH_UNIMPLEMENTED);
    }

    if (update_rule == IGRAPH_SPINCOMM_UPDATE_SIMPLE) {
        IGRAPH_ERROR("The implementation of spinglass community detection meant for negative weights "
                     "supports only the configuration model update rule.", IGRAPH_UNIMPLEMENTED);
    }
    if (starttemp == 0 && stoptemp == 0) {
        IGRAPH_ERROR("The implementation of spinglass community detection meant for negative weights "
                     "does not support zero temperature mode.",
                     IGRAPH_UNIMPLEMENTED);
    }
    if (weights) {
        use_weights = true;
    }
    if (!(coolfact > 0 && coolfact < 1.0)) {
        IGRAPH_ERROR("Cooling factor must be positive and strictly smaller than 1.", IGRAPH_EINVAL);
    }
    if (!(gamma_minus >= 0.0 && std::isfinite(gamma_minus))) {
        IGRAPH_ERROR("The gamma_minus value must be non-negative and finite.", IGRAPH_EINVAL);
    }
    if (! (starttemp > 0 && stoptemp > 0)) {
        IGRAPH_ERROR("Starting and stopping temperatures must be positive.", IGRAPH_EINVAL);
    }
    if (starttemp <= stoptemp) {
        IGRAPH_ERROR("The starting temperature must be larger than the stopping temperature.",
                     IGRAPH_EINVAL);
    }

    /* The spinglass algorithm does not handle the trivial cases of the
       null and singleton graphs, so we catch them here. */
    if (no_of_nodes < 2) {
        if (membership) {
            IGRAPH_CHECK(igraph_vector_int_resize(membership, no_of_nodes));
            igraph_vector_int_null(membership);
        }
        if (modularity) {
            /* Use a temporary membership vector, as 'membership' may be NULL. */
            igraph_vector_int_t tmp_membership;
            IGRAPH_VECTOR_INT_INIT_FINALLY(&tmp_membership, no_of_nodes);
            IGRAPH_CHECK(igraph_i_spinglass_objective(graph, weights, &tmp_membership, update_rule,
                                                      IGRAPH_SPINCOMM_IMP_NEG, gamma, gamma_minus, modularity));
            igraph_vector_int_destroy(&tmp_membership);
            IGRAPH_FINALLY_CLEAN(1);
        }
        if (temperature) {
            *temperature = stoptemp;
        }
        if (csize) {
            /* 0 clusters for 0 nodes, 1 cluster for 1 node */
            IGRAPH_CHECK(igraph_vector_int_resize(csize, no_of_nodes));
            igraph_vector_int_fill(csize, 1);
        }
        return IGRAPH_SUCCESS;
    }

    /* Check whether we have a single component */
    igraph_bool_t conn;
    IGRAPH_CHECK(igraph_is_connected(graph, &conn, IGRAPH_WEAK));
    if (!conn) {
        IGRAPH_ERROR("Cannot work with an unconnected graph.", IGRAPH_EINVAL);
    }

    network net;

    /* Transform the igraph_t */
    IGRAPH_CHECK(igraph_i_read_network_spinglass(graph, weights,
                                       &net, use_weights));

    const bool directed = igraph_is_directed(graph);

    /* Positive and negative strengths are computed from the original edges, since
       the network representation merges parallel and reciprocal edges. Edges with
       zero weight are counted as negative, consistently with PottsModelN. */
    const igraph_int_t no_of_edges = igraph_ecount(graph);
    igraph_vector_t strength_pos_out, strength_pos_in, strength_neg_out, strength_neg_in;
    IGRAPH_VECTOR_INIT_FINALLY(&strength_pos_out, no_of_nodes);
    IGRAPH_VECTOR_INIT_FINALLY(&strength_pos_in, no_of_nodes);
    IGRAPH_VECTOR_INIT_FINALLY(&strength_neg_out, no_of_nodes);
    IGRAPH_VECTOR_INIT_FINALLY(&strength_neg_in, no_of_nodes);
    for (igraph_int_t eid = 0; eid < no_of_edges; eid++) {
        const igraph_int_t from = IGRAPH_FROM(graph, eid);
        const igraph_int_t to = IGRAPH_TO(graph, eid);
        const igraph_real_t w = use_weights ? VECTOR(*weights)[eid] : 1.0;
        if (w > 0) {
            VECTOR(strength_pos_out)[from] += w;
            VECTOR(strength_pos_in)[to] += w;
        } else {
            VECTOR(strength_neg_out)[from] -= w;
            VECTOR(strength_neg_in)[to] -= w;
        }
    }
    if (!directed) {
        for (igraph_int_t v = 0; v < no_of_nodes; v++) {
            VECTOR(strength_pos_out)[v] += VECTOR(strength_pos_in)[v];
            VECTOR(strength_pos_in)[v] = VECTOR(strength_pos_out)[v];
            VECTOR(strength_neg_out)[v] += VECTOR(strength_neg_in)[v];
            VECTOR(strength_neg_in)[v] = VECTOR(strength_neg_out)[v];
        }
    }

    /* The modularity computed by WriteClusters() does not take gamma and gamma_minus
       into account, so we compute it ourselves. A temporary membership vector is used
       if 'membership' is NULL. */
    igraph_vector_int_t tmp_membership;
    igraph_vector_int_t *memb = membership;
    if (modularity && !membership) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&tmp_membership, 0);
        memb = &tmp_membership;
    }

    /* Exceptions must be handled here, while the vectors registered on the
       finally stack are still alive. */
    IGRAPH_HANDLE_EXCEPTIONS_BEGIN;

    PottsModelN pm(&net, spins, directed,
                   &strength_pos_out, &strength_pos_in, &strength_neg_out, &strength_neg_in);

    //Begin at a high enough temperature
    kT = pm.FindStartTemp(gamma, gamma_minus, starttemp);

    /* assign random initial configuration */
    pm.assign_initial_conf(true);

    while (kT / stoptemp > 1.0) {
        IGRAPH_ALLOW_INTERRUPTION();

        kT = kT * coolfact;
        acc = pm.HeatBathLookup(gamma, gamma_minus, kT, 50);
        if (acc < (1.0 - 1.0 / double(spins)) * 0.001) {
            break;
        }
    } /* while loop */

    IGRAPH_CHECK(pm.WriteClusters(nullptr, temperature, csize, memb,
                                  nullptr, nullptr, nullptr, kT, 0, 0));

    IGRAPH_HANDLE_EXCEPTIONS_END;

    if (modularity) {
        IGRAPH_CHECK(igraph_i_spinglass_objective(graph, weights, memb, update_rule,
                                                  IGRAPH_SPINCOMM_IMP_NEG, gamma, gamma_minus, modularity));
    }

    if (memb == &tmp_membership) {
        igraph_vector_int_destroy(&tmp_membership);
        IGRAPH_FINALLY_CLEAN(1);
    }

    igraph_vector_destroy(&strength_neg_in);
    igraph_vector_destroy(&strength_neg_out);
    igraph_vector_destroy(&strength_pos_in);
    igraph_vector_destroy(&strength_pos_out);
    IGRAPH_FINALLY_CLEAN(4);

    return IGRAPH_SUCCESS;
}
