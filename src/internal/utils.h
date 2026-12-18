/*
   igraph library.
   Copyright (C) 2008-2021  The igraph development team <igraph@igraph.org>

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

#ifndef IGRAPH_INTERNAL_UTILS_H
#define IGRAPH_INTERNAL_UTILS_H

#include "igraph_datatype.h"
#include "igraph_iterators.h"
#include "igraph_matrix.h"

igraph_error_t igraph_i_matrix_subset_vertices(
        igraph_matrix_t *m,
        const igraph_t *graph,
        igraph_vs_t from,
        igraph_vs_t to);

void igraph_i_simplify_edge_list(
        igraph_vector_int_t *edges,
        igraph_bool_t self_loops, igraph_bool_t multi_edges,
        igraph_bool_t directed);

igraph_error_t igraph_i_vector_int_shuffle_pairs(igraph_vector_int_t *pairs);

/* Locale-independent replacements for strcasecmp() and strncasecmp(). */
int igraph_i_strcasecmp_ascii(const char *s1, const char *s2);
int igraph_i_strncasecmp_ascii(const char *s1, const char *s2, size_t n);

#endif /* IGRAPH_INTERNAL_UTILS_H */
