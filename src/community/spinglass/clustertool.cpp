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
        igraph_real_t *quality,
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
        igraph_real_t *quality,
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
 * the 'quality' output of igraph_community_spinglass(). Self-loops must have been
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
 *     Q = (m^+ Q^+ - m^- Q^-) / (m^+ + m^-)
 *
 * where m^+ and m^- are the total positive and absolute negative weights. A term whose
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
 * \brief Finds community structure by modularity maximization using simulated annealing.
 *
 * This function finds communities by maximizing modularity, or a related
 * objective function, using simulated annealing. It implements the method of
 * Reichardt and Bornholdt, which treats community detection as finding the
 * lowest energy state of a Potts spin glass: each vertex takes one of
 * \p spins possible states, called spins, and vertices with the same spin
 * form a community. With the configuration model update rule
 * (\c IGRAPH_SPINCOMM_UPDATE_CONFIG) and non-negative weights, the objective
 * is the generalized modularity computed by \ref igraph_modularity(), with
 * resolution parameter \p gamma.
 *
 * </para><para>
 * For graphs without negative edge weights,
 * \ref igraph_community_leiden_simple() is usually the better choice: it
 * optimizes equivalent objective functions, is much faster, and achieves
 * similar quality. \c IGRAPH_SPINCOMM_UPDATE_CONFIG is equivalent to its
 * \c IGRAPH_LEIDEN_OBJECTIVE_MODULARITY objective with the same resolution
 * parameter. This function remains useful for graphs with both positive and
 * negative edge weights. To find the community of a single vertex, see
 * \ref igraph_community_spinglass_single().
 *
 * </para><para>
 * The parameters fall into three groups. \p weights, \p update_rule,
 * \p gamma, \p gamma_minus and \p implementation determine the objective
 * function. \p spins limits the number of communities, and thus restricts
 * the set of partitions that is searched. \p parupdate, \p starttemp,
 * \p stoptemp and \p coolfact only control the simulated annealing: they
 * affect the quality of the result and the running time, but not the
 * objective function.
 *
 * </para><para>
 * <emphasis>Objective functions.</emphasis>
 * In the formulas below, \c A is the adjacency matrix with edge weights,
 * \c m is the total edge weight, \c k_i is the strength (weighted degree) of
 * vertex \c i, and <code>δ(c_i, c_j)</code> is 1 if vertices \c i and \c j
 * are in the same community and 0 otherwise.
 *
 * </para><para>
 * The original implementation (\c IGRAPH_SPINCOMM_IMP_ORIG) supports
 * undirected graphs with non-negative edge weights. With the configuration
 * model update rule (\c IGRAPH_SPINCOMM_UPDATE_CONFIG), it maximizes the
 * generalized modularity
 *
 * </para><para>
 * <code>Q = 1/(2m) sum_ij (A_ij - γ k_i k_j / (2m)) δ(c_i, c_j)</code>.
 *
 * </para><para>
 * With the simple update rule (\c IGRAPH_SPINCOMM_UPDATE_SIMPLE), it uses
 * an Erdős-Rényi random graph as null model, and maximizes
 *
 * </para><para>
 * <code>Q = 1/(2m) sum_{i != j} (A_ij - γ p) δ(c_i, c_j)</code>,
 *
 * </para><para>
 * where <code>p = 2m / (n (n-1))</code> is the weighted density of the graph
 * with \c n vertices. Up to a constant, this is the objective function of
 * \ref igraph_community_leiden_simple() with \c IGRAPH_LEIDEN_OBJECTIVE_CPM and
 * resolution <code>γ p</code>.
 *
 * </para><para>
 * The implementation meant for negative weights (\c IGRAPH_SPINCOMM_IMP_NEG),
 * proposed by Traag and Bruggeman, supports both positive and negative edge
 * weights and both undirected and directed graphs, but only the configuration
 * model update rule. It maximizes
 *
 * </para><para>
 * <code>Q = (m^+ Q^+ - m^- Q^-) / (m^+ + m^-)</code>,
 *
 * </para><para>
 * where <code>m^+</code> and <code>m^-</code> are the total absolute weights
 * of the positive-weight and negative-weight edges, respectively, and
 * <code>Q^+</code> and <code>Q^-</code> are the generalized modularities of
 * the subgraphs formed by these edges, using absolute weights, with
 * resolutions \p gamma and \p gamma_minus, respectively. In multigraphs,
 * parallel edges with positive and negative weights are considered separately
 * instead of being summed. For directed graphs, the directed version of
 * modularity is used, see \ref igraph_modularity(). With
 * <code>gamma = gamma_minus = 1</code>, \c Q is the signed modularity of
 * Gómez, Jensen and Arenas.
 *
 * </para><para>
 * Self-loops are not supported.
 * Positive weights favor placing vertices in the same community, while negative
 * weights favor placing them in different communities.
 * With the configuration model update rule, isolated vertices do not influence
 * the objective function, and are assigned to communities arbitrarily.
 *
 * </para><para>
 * References:
 *
 * </para><para>
 * J. Reichardt and S. Bornholdt:
 * Statistical mechanics of community detection.
 * Phys. Rev. E 74, 016110 (2006).
 * https://doi.org/10.1103/PhysRevE.74.016110
 * https://arxiv.org/abs/cond-mat/0603718
 *
 * </para><para>
 * V. A. Traag and J. Bruggeman:
 * Community detection in networks with positive and negative links.
 * Phys. Rev. E 80, 036115 (2009).
 * https://doi.org/10.1103/PhysRevE.80.036115
 * https://arxiv.org/abs/0811.2329
 *
 * </para><para>
 * S. Gómez, P. Jensen and A. Arenas:
 * Analysis of community structure in networks of correlated data.
 * Phys. Rev. E 80, 016114 (2009).
 * https://doi.org/10.1103/PhysRevE.80.016114
 * https://arxiv.org/abs/0812.3030
 *
 * \param graph The input graph. It must not have self-loops, and it must have
 *     at least one edge, unless it has fewer than two vertices. Directed
 *     graphs are supported only by the \c IGRAPH_SPINCOMM_IMP_NEG
 *     implementation.
 * \param weights Pointer to the vector of edge weights. If \c NULL, all edges
 *     are treated as having weight 1. Negative weights are supported only by
 *     the \c IGRAPH_SPINCOMM_IMP_NEG implementation. At least one weight must
 *     be non-zero.
 * \param quality Pointer to a real number. If not \c NULL, the value of
 *     the objective function for the resulting partition, as described above,
 *     will be stored here.
 * \param temperature Pointer to a real number. If not \c NULL, the
 *     temperature at the end of the annealing will be stored here. The
 *     annealing stops early when the configuration does not change
 *     significantly anymore. A value close to \p stoptemp indicates that
 *     the annealing was stopped by reaching \p stoptemp; in this case, a lower
 *     \p stoptemp or a cooling factor closer to 1 may give a better result.
 * \param membership Pointer to an initialized vector or \c NULL. If not
 *     \c NULL, the community index of each vertex will be stored here,
 *     starting from zero. The vector will be resized as needed.
 * \param csize Pointer to an initialized vector or \c NULL. If not \c NULL,
 *     the sizes of the communities will be stored here, in the order of
 *     their indices. The vector will be resized as needed.
 * \param spins Integer, the number of spins, which is the maximum number of
 *     communities. It must be at least 2. The result may contain fewer
 *     communities. If the result contains exactly \p spins communities,
 *     consider repeating the calculation with a larger value. The running
 *     time grows with the number of spins.
 * \param parupdate Boolean, whether to update all spins simultaneously
 *     instead of one at a time. Not recommended: it is unreliable and has no
 *     significant advantage over sequential updating. The annealing may stop
 *     prematurely and return a poor result, especially on small or sparse
 *     graphs or with few spins. Not implemented in the
 *     \c IGRAPH_SPINCOMM_IMP_NEG implementation.
 * \param starttemp Real number, the temperature at the start of the
 *     annealing. The actual starting temperature is chosen automatically, by
 *     increasing this value until most spin changes are accepted. A
 *     reasonable default is 1.0.
 * \param stoptemp Real number, the annealing stops at the latest when the
 *     temperature drops to this value. Must be positive and smaller than \p
 *     starttemp. A reasonable default is 0.01 when typical edge weights are
 *     around 1. With much smaller weights, decrease it in proportion,
 *     otherwise the annealing ends too early and the result is poor.
 * \param coolfact Real number, the factor by which the temperature is
 *     multiplied in each step of the annealing. Must be strictly between 0 and
 *     1. Values closer to 1 give slower cooling, which may give better results
 *     at the cost of a longer running time. A reasonable default is 0.99.
 * \param update_rule The null model of the objective function, see above.
 *     \c IGRAPH_SPINCOMM_UPDATE_CONFIG selects the configuration model, which
 *     preserves the vertex strengths, and gives modularity.
 *     \c IGRAPH_SPINCOMM_UPDATE_SIMPLE selects the Erdős-Rényi random graph,
 *     and is supported only by the \c IGRAPH_SPINCOMM_IMP_ORIG implementation.
 * \param gamma Non-negative real number, the resolution parameter for the
 *     positive-weight edges. Larger values typically lead to more, smaller
 *     communities. With the configuration model, 1 gives the classical
 *     definition of modularity.
 * \param implementation Chooses between the two implementations included in
 *     igraph. \c IGRAPH_SPINCOMM_IMP_ORIG selects the original implementation,
 *     which is faster. \c IGRAPH_SPINCOMM_IMP_NEG selects an implementation
 *     that allows negative edge weights and directed graphs. For undirected
 *     graphs with non-negative weights, both maximize the same objective
 *     function when using the configuration model.
 * \param gamma_minus Non-negative real number, the resolution parameter for
 *     the negative-weight edges, used only by the \c IGRAPH_SPINCOMM_IMP_NEG
 *     implementation. Smaller values lead to fewer negative-weight edges
 *     within communities. If it is zero and all edge weights are negative,
 *     the method reduces to graph coloring, using the number of spins as the
 *     number of colors.
 * \return Error code.
 *
 * \sa \ref igraph_community_spinglass_single() for calculating the community
 * of a single vertex, \ref igraph_community_leiden_simple() for a much faster
 * method for non-negative weights.
 *
 * Time complexity: O(s (|E| + |V| spins)), where s is the number of
 * temperature steps, at most about
 * <code>log(T / stoptemp) / (-log(coolfact))</code>, with T the actual
 * starting temperature. It is thus roughly proportional to
 * <code>1 / (1 - coolfact)</code> for cooling factors close to 1.
 */

igraph_error_t igraph_community_spinglass(
        const igraph_t *graph,
        const igraph_vector_t *weights,
        igraph_real_t *quality,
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
    {
        const igraph_int_t ecount = igraph_ecount(graph);
        /* Graphs with fewer than two vertices are trivial cases that need no edges. */
        igraph_bool_t has_nonzero_weight = ecount > 0;
        if (weights) {
            if (igraph_vector_size(weights) != ecount) {
                IGRAPH_ERROR("Invalid edge weight vector length.", IGRAPH_EINVAL);
            }
            if (!igraph_vector_is_all_finite(weights)) {
                IGRAPH_ERROR("Edge weights must be finite for spinglass community detection.", IGRAPH_EINVAL);
            }
            if (ecount > 0) {
                igraph_real_t min, max;
                igraph_vector_minmax(weights, &min, &max);
                has_nonzero_weight = !(min == 0 && max == 0);
            }
        }
        if (igraph_vcount(graph) >= 2 && !has_nonzero_weight) {
            IGRAPH_ERROR("Spinglass community detection requires at least one edge with non-zero weight.",
                         IGRAPH_EINVAL);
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
            return igraph_i_community_spinglass_orig(graph, weights, quality,
                    temperature, membership, csize,
                    spins, parupdate, starttemp,
                    stoptemp, coolfact, update_rule,
                    gamma);
            break;
        case IGRAPH_SPINCOMM_IMP_NEG:
            return igraph_i_community_spinglass_negative(graph, weights, quality,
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
        igraph_real_t *quality,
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
        if (quality) {
            /* Use a temporary membership vector, as 'membership' may be NULL. */
            igraph_vector_int_t tmp_membership;
            IGRAPH_VECTOR_INT_INIT_FINALLY(&tmp_membership, no_of_nodes);
            IGRAPH_CHECK(igraph_i_spinglass_objective(graph, weights, &tmp_membership, update_rule,
                                                      IGRAPH_SPINCOMM_IMP_ORIG, gamma, 0, quality));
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
    if (quality && !membership) {
        IGRAPH_VECTOR_INT_INIT_FINALLY(&tmp_membership, 0);
        memb = &tmp_membership;
    }

    /* Exceptions must be handled here, while tmp_membership is still alive. */
    IGRAPH_HANDLE_EXCEPTIONS(
        IGRAPH_CHECK(pm.WriteClusters(nullptr, temperature, csize, memb, kT, gamma));
    );

    if (quality) {
        IGRAPH_CHECK(igraph_i_spinglass_objective(graph, weights, memb, update_rule,
                                                  IGRAPH_SPINCOMM_IMP_ORIG, gamma, 0, quality));
    }

    if (memb == &tmp_membership) {
        igraph_vector_int_destroy(&tmp_membership);
        IGRAPH_FINALLY_CLEAN(1);
    }

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_community_spinglass_single
 * \brief Finds the community of a single vertex using a greedy local search.
 *
 * This function finds the community of a single vertex, without computing
 * the communities of all vertices, using the method of Reichardt and
 * Bornholdt. It looks for a vertex set containing the given vertex that
 * maximizes the generalized modularity, with resolution \p gamma, of the
 * partition into this set and the rest of the graph. This is the objective
 * function of \ref igraph_community_spinglass() with the original
 * implementation and the configuration model update rule.
 *
 * </para><para>
 * Unlike \ref igraph_community_spinglass(), this function does not use
 * simulated annealing, and it is deterministic. The community starts out as
 * the given vertex and its neighbors. It is then changed one vertex at a
 * time, by adding a nearby vertex or removing one, always choosing the
 * change that increases the objective function the most, until none does.
 * The given vertex is never removed.
 *
 * </para><para>
 * This is useful when only the community of a few vertices is of interest.
 * The result is a local optimum of this restricted search around the given
 * vertex. It is not necessarily the same as the community of the vertex in
 * the partition found by \ref igraph_community_spinglass(), and it may differ
 * from it considerably when the community structure is weak. The search
 * visits only the community and its surroundings, but each call first
 * processes the entire graph, taking at least O(|V| + |E|) time.
 *
 * </para><para>
 * Self-loops are not supported, the graph must be undirected, and edge
 * weights must not be negative. Parallel edges are treated as a single edge
 * whose weight is the sum of their weights.
 *
 * </para><para>
 * Reference:
 *
 * </para><para>
 * J. Reichardt and S. Bornholdt:
 * Statistical mechanics of community detection.
 * Phys. Rev. E 74, 016110 (2006).
 * https://doi.org/10.1103/PhysRevE.74.016110
 * https://arxiv.org/abs/cond-mat/0603718
 *
 * \param graph The input graph. It must be undirected and must not have
 *    self-loops. Unless it has only one vertex, it must have at least one edge.
 * \param weights Pointer to the vector of edge weights. If \c NULL, all edges
 *    are treated as having weight 1. Weights must not be negative, and at
 *    least one weight must be non-zero.
 * \param vertex The ID of the vertex whose community is sought.
 * \param community Pointer to an initialized vector, the result, the
 *    IDs of the vertices in the community of the input vertex will be
 *    stored here. The vector will be resized as needed.
 * \param cohesion Pointer to a real variable, if not \c NULL the
 *    cohesion of the community will be stored here. This is the total
 *    weight of edges within the community minus its expected value in the
 *    null model, <code>m_in - γ K^2 / (4m)</code>, where \c m_in is the
 *    total weight of edges within the community, \c K is the total strength
 *    of its vertices, and \c m is the total edge weight of the graph.
 * \param adhesion Pointer to a real variable, if not \c NULL the
 *    adhesion of the community will be stored here. This is the total
 *    weight of edges between the community and the rest of the graph minus
 *    its expected value in the null model, <code>m_out - γ K (2m - K) / (2m)</code>,
 *    where \c m_out is the total weight of these edges.
 * \param inner_links Pointer to a real, if not \c NULL the
 *    number of edges within the community (or the sum of their weights)
 *    is stored here.
 * \param outer_links Pointer to a real, if not \c NULL the
 *    number of edges between the community and the rest of the graph
 *    (or the sum of their weights) will be stored here.
 * \param spins The number of spins. It must be at least 2, but otherwise
 *    it does not affect the result. It is kept for consistency with
 *    \ref igraph_community_spinglass().
 * \param update_rule The null model of the objective function. Only
 *    \c IGRAPH_SPINCOMM_UPDATE_CONFIG, the configuration model, is
 *    supported. See \ref igraph_community_spinglass().
 * \param gamma Real number, the resolution parameter. Must not be negative.
 *    See \ref igraph_community_spinglass().
 * \return Error code.
 *
 * \sa \ref igraph_community_spinglass() for finding the communities of all
 * vertices.
 *
 * Time complexity: TODO.
 */

igraph_error_t igraph_community_spinglass_single(
        const igraph_t *graph,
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
                    IGRAPH_ERROR("Spinglass community detection requires at least one edge with non-zero weight.",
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
        if (igraph_vcount(graph) >= 2 && igraph_ecount(graph) == 0) {
            IGRAPH_ERROR("Spinglass community detection requires at least one edge with non-zero weight.",
                         IGRAPH_EINVAL);
        }

        /* The spinglass code does not handle self-loops. */
        igraph_bool_t has_loop;
        IGRAPH_CHECK(igraph_has_loop(graph, &has_loop));
        if (has_loop) {
            IGRAPH_ERROR("Spinglass community detection does not support graphs with self-loops. Remove them first.",
                         IGRAPH_EINVAL);
        }

        network net;

        /* Transform the igraph_t */
        IGRAPH_CHECK(igraph_i_read_network_spinglass(graph, weights,
                                           &net, use_weights));

        /* 'spins' does not affect the result. Use a single spin state (1 instead of 'spins'). */
        PottsModel pm(&net, 1, update_rule);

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
        igraph_real_t *quality,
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
        if (quality) {
            /* Use a temporary membership vector, as 'membership' may be NULL. */
            igraph_vector_int_t tmp_membership;
            IGRAPH_VECTOR_INT_INIT_FINALLY(&tmp_membership, no_of_nodes);
            IGRAPH_CHECK(igraph_i_spinglass_objective(graph, weights, &tmp_membership, update_rule,
                                                      IGRAPH_SPINCOMM_IMP_NEG, gamma, gamma_minus, quality));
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
    if (quality && !membership) {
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

    if (quality) {
        IGRAPH_CHECK(igraph_i_spinglass_objective(graph, weights, memb, update_rule,
                                                  IGRAPH_SPINCOMM_IMP_NEG, gamma, gamma_minus, quality));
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
