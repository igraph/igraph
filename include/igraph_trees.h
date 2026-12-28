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

#ifndef IGRAPH_TREES_H
#define IGRAPH_TREES_H

#include "igraph_constants.h"
#include "igraph_datatype.h"
#include "igraph_decls.h"
#include "igraph_error.h"
#include "igraph_types.h"
#include "igraph_vector.h"

IGRAPH_BEGIN_C_DECLS

/* -------------------------------------------------- */
/* Trees and forests                                  */
/* -------------------------------------------------- */

IGRAPH_EXPORT igraph_error_t igraph_is_tree(const igraph_t *graph, igraph_bool_t *res, igraph_int_t *root, igraph_neimode_t mode);

IGRAPH_EXPORT igraph_error_t igraph_is_forest(
        const igraph_t *graph, igraph_bool_t *res, igraph_vector_int_t *roots,
        igraph_neimode_t mode);

IGRAPH_EXPORT igraph_error_t igraph_unfold_tree(
        const igraph_t *graph, igraph_t *tree, igraph_neimode_t mode,
        const igraph_vector_int_t *roots, igraph_vector_int_t *vertex_index);

IGRAPH_EXPORT igraph_error_t igraph_to_prufer(const igraph_t *graph, igraph_vector_int_t *prufer);

/* -------------------------------------------------- */
/* Spanning trees                                     */
/* -------------------------------------------------- */

IGRAPH_EXPORT igraph_error_t igraph_minimum_spanning_tree(
    const igraph_t *graph, igraph_vector_int_t *res,
    const igraph_vector_t *weights, igraph_mst_algorithm_t method);

IGRAPH_EXPORT igraph_error_t igraph_random_spanning_tree(
        const igraph_t *graph, igraph_vector_int_t *res, igraph_int_t vid);

IGRAPH_END_C_DECLS

#endif /* IGRAPH_TREES_H */
