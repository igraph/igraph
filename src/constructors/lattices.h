/*
   igraph library.
   Copyright (C) 2026  The igraph development team <igraph@igraph.org>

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

#ifndef IGRAPH_CONSTRUCTORS_LATTICES_H
#define IGRAPH_CONSTRUCTORS_LATTICES_H

#include "igraph_decls.h"
#include "igraph_vector.h"

IGRAPH_BEGIN_C_DECLS

igraph_error_t igraph_i_lattice_dims_validate(const igraph_vector_int_t *dims,
                                             igraph_bool_t *empty);

/* Requires valid, strictly positive dimensions. */

igraph_error_t igraph_i_hexagonal_lattice_rows(const igraph_vector_int_t *dims,
                                              igraph_vector_int_t *lengths,
                                              igraph_vector_int_t *starts);

igraph_error_t igraph_i_triangular_lattice_rows(const igraph_vector_int_t *dims,
                                               igraph_vector_int_t *lengths,
                                               igraph_vector_int_t *starts);

IGRAPH_END_C_DECLS

#endif
