/*
   igraph library.
   Copyright (C) 2011-2012  Gabor Csardi <csardi@rmki.kfki.hu>
   334 Harvard street, Cambridge MA, 02139 USA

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
   Foundation, Inc.,  51 Franklin Street, Fifth Floor, Boston, MA
   02110-1301 USA

*/

#include "igraph_attributes.h"
#include "igraph_bitset.h"
#include "igraph_error.h"
#include "igraph_vector.h"

#include "core/trie.h"

/* According to Pajek's author, limits of the Pajek program as of 2022-1-1 are:
 * "At the moment regular Pajek has limit one billion vertices,
 *  PajekXXL two billions, while Pajek 3XL ten billions."
 * Hard-coding the limit INT32_MAX is safe when compiling wiht 32-bit integers,
 * and likely sufficient for practical applications.
 */
#ifdef FUZZING_BUILD_MODE_UNSAFE_FOR_PRODUCTION
/* Limit maximum vertex count when using a fuzzer, to avoid out-of-memory failure. */
#define IGRAPH_PAJEK_MAX_VERTEX_COUNT (1 << 18)
#else
#define IGRAPH_PAJEK_MAX_VERTEX_COUNT INT32_MAX
#endif

#define CHECK_OOM_RP(p) IGRAPH_CHECK_OOM((p), "Not enough memory to read Pajek format.")
#define CHECK_OOM_WP(p) IGRAPH_CHECK_OOM((p), "Not enough memory to write Pajek format.")

typedef struct {
    void *scanner;
    igraph_bool_t eof;
    char errmsg[300];
    igraph_error_t igraph_errno;
    igraph_vector_int_t *vector;
    igraph_bitset_t *seen;
    igraph_bool_t has_arcs; /* an arc section or one-mode matrix contained data */
    igraph_bool_t has_edges; /* an edge section or two-mode matrix contained data */
    igraph_bool_t has_arcs_header; /* an arc section or one-mode matrix was present */
    igraph_bool_t has_edges_header; /* an edge section or two-mode matrix was present */
    igraph_int_t vcount, vcount2;
    igraph_int_t actfrom;
    igraph_int_t actto;
    igraph_trie_t *vertex_attribute_names;
    igraph_attribute_record_list_t *vertex_attributes;
    igraph_trie_t *edge_attribute_names;
    igraph_attribute_record_list_t *edge_attributes;
    igraph_int_t vertexid;
    igraph_int_t actvertex;
    igraph_int_t actedge;
} igraph_i_pajek_parsedata_t;
