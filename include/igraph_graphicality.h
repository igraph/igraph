/*
   igraph library.
   Copyright (C) 2020-2025  The igraph development team <igraph@igraph.org>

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

#ifndef IGRAPH_GRAPHICALITY_H
#define IGRAPH_GRAPHICALITY_H

#include "igraph_decls.h"
#include "igraph_constants.h"
#include "igraph_error.h"
#include "igraph_types.h"
#include "igraph_vector.h"

IGRAPH_BEGIN_C_DECLS

IGRAPH_EXPORT igraph_error_t igraph_is_graphical(const igraph_vector_int_t *out_degrees,
                                      const igraph_vector_int_t *in_degrees,
                                      igraph_edge_type_sw_t allowed_edge_types,
                                      igraph_bool_t *res);

IGRAPH_EXPORT igraph_error_t igraph_is_bigraphical(const igraph_vector_int_t *degrees1,
                                        const igraph_vector_int_t *degrees2,
                                        igraph_edge_type_sw_t allowed_edge_types,
                                        igraph_bool_t *res);

IGRAPH_EXPERIMENTAL IGRAPH_EXPORT igraph_error_t igraph_is_potentially_connected(const igraph_vector_int_t *out_degrees,
                                        const igraph_vector_int_t *in_degrees,
                                        igraph_edge_type_sw_t allowed_edge_types,
                                        igraph_connectedness_t mode,
                                        igraph_bool_t *res);

IGRAPH_END_C_DECLS

#endif // IGRAPH_GRAPHICALITY_H
