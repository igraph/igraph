/*
   igraph library.
   Copyright (C) 2006-2026  The igraph development team <igraph@igraph.org>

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
#include <math.h>

#include "test_utilities.h"

int main(void) {

    igraph_t g;
    FILE *f;
    igraph_matrix_t coords;
    /* igraph_int_t i, n; */

    f = fopen("igraph_layout_reingold_tilford.in", "r");
    IGRAPH_ASSERT(f != NULL);
    igraph_read_graph_edgelist(&g, f, /* n = */ 0, IGRAPH_DIRECTED);
    fclose(f);
    igraph_matrix_init(&coords, 0, 0);

    igraph_layout_reingold_tilford(&g, &coords, IGRAPH_IN, /* roots = */ NULL, /* rootlevel = */ NULL);

    /*
    n=igraph_vcount(&g);
    for (i=0; i<n; i++) {
      printf("%6.3f %6.3f\n", MATRIX(coords, i, 0), MATRIX(coords, i, 1));
    }
    */

    igraph_matrix_destroy(&coords);
    igraph_destroy(&g);

    VERIFY_FINALLY_STACK();

    return 0;
}
