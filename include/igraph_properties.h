/*
   igraph library.
   Copyright (C) 2009-2026  The igraph development team <igraph@igraph.org>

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

#ifndef IGRAPH_PROPERTIES_H
#define IGRAPH_PROPERTIES_H

#include "igraph_constants.h"
#include "igraph_datatype.h"
#include "igraph_decls.h"
#include "igraph_error.h"
#include "igraph_iterators.h"
#include "igraph_types.h"
#include "igraph_vector.h"

IGRAPH_BEGIN_C_DECLS

/* -------------------------------------------------- */
/* Basic graph properties                             */
/* -------------------------------------------------- */

IGRAPH_EXPORT igraph_error_t igraph_density(
        const igraph_t *graph, const igraph_vector_t *weights, igraph_real_t *res,
        igraph_bool_t loops);

IGRAPH_EXPORT igraph_error_t igraph_is_complete(const igraph_t *graph, igraph_bool_t *res);

/* -------------------------------------------------- */
/* Degrees and strengths                              */
/* -------------------------------------------------- */

IGRAPH_EXPORT igraph_error_t igraph_maxdegree(
        const igraph_t *graph, igraph_int_t *res, igraph_vs_t vids, igraph_neimode_t mode,
        igraph_loops_t loops);

IGRAPH_EXPORT igraph_error_t igraph_mean_degree(
        const igraph_t *graph, igraph_real_t *res, igraph_bool_t loops);

IGRAPH_EXPORT igraph_error_t igraph_strength(
    const igraph_t *graph, igraph_vector_t *res, igraph_vs_t vids,
    igraph_neimode_t mode, igraph_loops_t loops, const igraph_vector_t *weights
);

IGRAPH_EXPORT igraph_error_t igraph_sort_vertex_ids_by_degree(
    const igraph_t *graph, igraph_vector_int_t *outvids, igraph_vs_t vids,
    igraph_neimode_t mode, igraph_loops_t loops, igraph_order_t order,
    igraph_bool_t only_indices
);

/* -------------------------------------------------- */
/* Self-loops and multi-edges                         */
/* -------------------------------------------------- */

IGRAPH_EXPORT igraph_error_t igraph_is_simple(const igraph_t *graph, igraph_bool_t *res, igraph_bool_t directed);

IGRAPH_EXPORT igraph_error_t igraph_has_loop(const igraph_t *graph, igraph_bool_t *res);

IGRAPH_EXPORT igraph_error_t igraph_is_loop(
        const igraph_t *graph, igraph_vector_bool_t *res, igraph_es_t es);

IGRAPH_EXPORT igraph_error_t igraph_count_loops(const igraph_t *graph, igraph_int_t *loop_count);

IGRAPH_EXPORT igraph_error_t igraph_has_multiple(const igraph_t *graph, igraph_bool_t *res);

IGRAPH_EXPORT igraph_error_t igraph_is_multiple(
        const igraph_t *graph, igraph_vector_bool_t *res, igraph_es_t es);

IGRAPH_EXPORT igraph_error_t igraph_count_multiple(const igraph_t *graph, igraph_vector_int_t *res, igraph_es_t es);

IGRAPH_EXPORT igraph_error_t igraph_count_multiple_1(const igraph_t *graph, igraph_int_t *res, igraph_int_t eid);

/* -------------------------------------------------- */
/* Mutual edges and reciprocity                       */
/* -------------------------------------------------- */

IGRAPH_EXPORT igraph_error_t igraph_has_mutual(const igraph_t *graph, igraph_bool_t *res, igraph_bool_t loops);

IGRAPH_EXPORT igraph_error_t igraph_is_mutual(const igraph_t *graph, igraph_vector_bool_t *res, igraph_es_t es, igraph_bool_t loops);

IGRAPH_EXPERIMENTAL IGRAPH_EXPORT igraph_error_t igraph_is_reciprocal(const igraph_t *graph, igraph_bool_t *res);

IGRAPH_EXPORT igraph_error_t igraph_reciprocity(
        const igraph_t *graph, igraph_real_t *res, igraph_bool_t ignore_loops,
        igraph_reciprocity_t mode);

IGRAPH_END_C_DECLS

#endif /* IGRAPH_PROPERTIES_H */
