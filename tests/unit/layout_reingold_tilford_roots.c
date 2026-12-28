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

#include <igraph.h>
#include "test_utilities.h"

int main(void) {
    igraph_t g;
    igraph_matrix_t res, res2;
    igraph_vector_int_t roots, rootlevel, dimvector;

    /* Two components: 0-1 and 2-3 */
    igraph_small(&g, 4, IGRAPH_UNDIRECTED, 0,1, 2,3, -1);
    igraph_matrix_init(&res, 0, 0);
    igraph_matrix_init(&res2, 0, 0);

    /* 'roots' must not be modified, and repeated calls must give the same result. */
    igraph_vector_int_init_int(&roots, 2, 0, 2);
    igraph_vector_int_init_int(&rootlevel, 2, 1, 0);
    igraph_layout_reingold_tilford(&g, &res, IGRAPH_ALL, &roots, &rootlevel);
    IGRAPH_ASSERT(VECTOR(roots)[0] == 0 && VECTOR(roots)[1] == 2);
    IGRAPH_ASSERT(MATRIX(res, 0, 1) == MATRIX(res, 2, 1) + 1);
    igraph_layout_reingold_tilford(&g, &res2, IGRAPH_ALL, &roots, &rootlevel);
    IGRAPH_ASSERT(igraph_matrix_all_e(&res, &res2));
    igraph_vector_int_destroy(&roots);

    /* Invalid root IDs, including those of the vertices added internally. */
    igraph_vector_int_init_int(&roots, 1, 4);
    CHECK_ERROR(igraph_layout_reingold_tilford(&g, &res, IGRAPH_ALL, &roots, NULL), IGRAPH_EINVVID);
    igraph_vector_int_destroy(&roots);

    igraph_vector_int_init_int(&roots, 2, 0, 4);
    CHECK_ERROR(igraph_layout_reingold_tilford(&g, &res, IGRAPH_ALL, &roots, NULL), IGRAPH_EINVVID);
    CHECK_ERROR(igraph_layout_reingold_tilford(&g, &res, IGRAPH_ALL, &roots, &rootlevel), IGRAPH_EINVVID);
    VECTOR(roots)[1] = -1;
    CHECK_ERROR(igraph_layout_reingold_tilford(&g, &res, IGRAPH_ALL, &roots, NULL), IGRAPH_EINVVID);
    igraph_vector_int_destroy(&roots);

    /* Negative root levels. */
    igraph_vector_int_init_int(&roots, 2, 0, 2);
    VECTOR(rootlevel)[0] = 3; VECTOR(rootlevel)[1] = -1;
    CHECK_ERROR(igraph_layout_reingold_tilford(&g, &res, IGRAPH_ALL, &roots, &rootlevel), IGRAPH_EINVAL);
    VECTOR(rootlevel)[0] = 2; VECTOR(rootlevel)[1] = -2;
    CHECK_ERROR(igraph_layout_reingold_tilford(&g, &res, IGRAPH_ALL, &roots, &rootlevel), IGRAPH_EINVAL);
    igraph_vector_int_destroy(&roots);

    igraph_vector_int_destroy(&rootlevel);
    igraph_destroy(&g);

    /* Automatic root selection in small graphs uses the lowest eccentricity
     * (vertex 2 or 3), not the highest degree (vertex 4). */
    igraph_small(&g, 8, IGRAPH_UNDIRECTED, 0,1, 1,2, 2,3, 3,4, 4,5, 4,6, 4,7, -1);
    igraph_layout_reingold_tilford(&g, &res, IGRAPH_ALL, NULL, NULL);
    IGRAPH_ASSERT(MATRIX(res, 2, 1) == 0 || MATRIX(res, 3, 1) == 0);

    igraph_destroy(&g);

    /* With several roots, the layout of in-trees must be the same as that of
     * the corresponding out-trees. */
    igraph_small(&g, 6, IGRAPH_DIRECTED, 0,1, 0,2, 3,4, 4,5, -1);
    igraph_vector_int_init_int(&roots, 2, 0, 3);
    igraph_vector_int_init_int(&rootlevel, 2, 2, 0);

    igraph_layout_reingold_tilford(&g, &res, IGRAPH_OUT, &roots, NULL);
    igraph_reverse_edges(&g, igraph_ess_all(IGRAPH_EDGEORDER_ID));
    igraph_layout_reingold_tilford(&g, &res2, IGRAPH_IN, &roots, NULL);
    IGRAPH_ASSERT(MATRIX(res2, 5, 1) == MATRIX(res2, 3, 1) + 2);
    IGRAPH_ASSERT(igraph_matrix_all_e(&res, &res2));

    igraph_layout_reingold_tilford(&g, &res2, IGRAPH_IN, &roots, &rootlevel);
    igraph_reverse_edges(&g, igraph_ess_all(IGRAPH_EDGEORDER_ID));
    igraph_layout_reingold_tilford(&g, &res, IGRAPH_OUT, &roots, &rootlevel);
    IGRAPH_ASSERT(igraph_matrix_all_e(&res, &res2));

    igraph_vector_int_destroy(&rootlevel);
    igraph_vector_int_destroy(&roots);

    igraph_destroy(&g);

    /* Many shortest paths between the same vertices: must not take exponential time. */
    igraph_vector_int_init_int(&dimvector, 2, 30, 30);
    igraph_square_lattice(&g, &dimvector, 1, IGRAPH_UNDIRECTED, /* mutual = */ false, /* periodic = */ NULL);
    igraph_vector_int_init_int(&roots, 1, 0);
    igraph_layout_reingold_tilford(&g, &res, IGRAPH_ALL, &roots, NULL);
    IGRAPH_ASSERT(MATRIX(res, 30*30 - 1, 1) == 29 + 29);
    igraph_vector_int_destroy(&roots);
    igraph_vector_int_destroy(&dimvector);

    igraph_matrix_destroy(&res2);
    igraph_matrix_destroy(&res);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();

    return 0;
}
