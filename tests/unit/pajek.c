/*
   igraph library.
   Copyright (C) 2010-2012  Gabor Csardi <csardi.gabor@gmail.com>
   334 Harvard st, Cambridge MA, 02139 USA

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

#include <igraph.h>

#include "test_utilities.h"

#define FILENAME TEST_TMP_FILE("directedness.net")

/* Writes 'contents' to a file and reads it back as a Pajek file. */
static igraph_error_t read_pajek_string(igraph_t *graph, const char *contents) {
    FILE *file = fopen(FILENAME, "wb");
    IGRAPH_ASSERT(file != NULL);
    IGRAPH_ASSERT(fputs(contents, file) >= 0);
    fclose(file);

    file = fopen(FILENAME, "rb");
    IGRAPH_ASSERT(file != NULL);
    igraph_error_t err = igraph_read_graph_pajek(graph, file);
    fclose(file);
    remove(FILENAME);

    return err;
}

/* Checks the directedness and edge count of the graph read from 'contents'. */
static void check_directedness(const char *contents, igraph_bool_t directed, igraph_int_t ecount) {
    igraph_t g;
    read_pajek_string(&g, contents);
    IGRAPH_ASSERT(igraph_is_directed(&g) == directed);
    IGRAPH_ASSERT(igraph_ecount(&g) == ecount);
    igraph_destroy(&g);
}

int main(void) {
    igraph_t g;
    igraph_bool_t simple;
    FILE *ifile;

    /* turn on attribute handling */
    igraph_set_attribute_table(&igraph_cattribute_table);

    ifile = fopen("pajek5.net", "r");
    IGRAPH_ASSERT(ifile != NULL);

    igraph_read_graph_pajek(&g, ifile);
    fclose(ifile);

    IGRAPH_ASSERT(igraph_vcount(&g) == 10);
    IGRAPH_ASSERT(igraph_ecount(&g) == 9);

    igraph_destroy(&g);

    ifile = fopen("pajek6.net", "r");
    IGRAPH_ASSERT(ifile != NULL);

    igraph_read_graph_pajek(&g, ifile);
    fclose(ifile);

    IGRAPH_ASSERT(igraph_vcount(&g) == 10);
    IGRAPH_ASSERT(igraph_ecount(&g) == 9);

    igraph_destroy(&g);

    /* This file starts with a UTF-8 BOM, which Pajek itself supports.
     * It also contains some custom attributes. */
    ifile = fopen("utf8_with_bom.net", "r");
    IGRAPH_ASSERT(ifile != NULL);

    igraph_read_graph_pajek(&g, ifile);
    fclose(ifile);

    IGRAPH_ASSERT(igraph_vcount(&g) == 10);
    IGRAPH_ASSERT(igraph_ecount(&g) == 6);

    igraph_destroy(&g);

    /* File in Arcslist format */
    ifile = fopen("pajek_arcslist.net", "r");
    IGRAPH_ASSERT(ifile != NULL);

    igraph_read_graph_pajek(&g, ifile);
    fclose(ifile);

    IGRAPH_ASSERT(igraph_vcount(&g) == 18);
    IGRAPH_ASSERT(igraph_ecount(&g) == 55);
    IGRAPH_ASSERT(igraph_is_directed(&g));

    igraph_is_simple(&g, &simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(simple);

    igraph_destroy(&g);

    /* File in Edgeslist format */
    ifile = fopen("pajek_edgeslist.net", "r");
    IGRAPH_ASSERT(ifile != NULL);

    igraph_read_graph_pajek(&g, ifile);
    fclose(ifile);

    IGRAPH_ASSERT(igraph_vcount(&g) == 3);
    IGRAPH_ASSERT(igraph_ecount(&g) == 3);
    IGRAPH_ASSERT(! igraph_is_directed(&g));

    igraph_is_simple(&g, &simple, IGRAPH_DIRECTED);
    IGRAPH_ASSERT(simple);

    igraph_destroy(&g);

    /* Directedness is decided by the sections that contain data. Pajek writes
     * both an *Arcs and an *Edges header, leaving one of them empty. */
    check_directedness("*Vertices 3\n*Arcs\n1 2\n2 3\n*Edges\n", IGRAPH_DIRECTED, 2);
    check_directedness("*Vertices 3\n*Arcs\n*Edges\n1 2\n", IGRAPH_UNDIRECTED, 1);
    check_directedness("*Vertices 3\n*Edges\n1 2\n*Arcs\n", IGRAPH_UNDIRECTED, 1);
    check_directedness("*Vertices 3\n*Arcslist\n1 2 3\n*Edgeslist\n", IGRAPH_DIRECTED, 2);

    /* Without data, the graph is directed only if all section headers are for arcs. */
    check_directedness("*Vertices 3\n*Arcs\n", IGRAPH_DIRECTED, 0);
    check_directedness("*Vertices 3\n*Edges\n", IGRAPH_UNDIRECTED, 0);
    check_directedness("*Vertices 3\n*Arcs\n*Edges\n", IGRAPH_UNDIRECTED, 0);
    check_directedness("*Vertices 3\n*Edges\n*Arcs\n", IGRAPH_UNDIRECTED, 0);

    /* Mixed directed/undirected files are read as directed, with a warning. */
    {
        const char *mixed[] = {
            "*Vertices 3\n*Arcs\n1 2\n*Edges\n2 3\n",
            "*Vertices 3\n*Edges\n2 3\n*Arcs\n1 2\n"
        };
        for (igraph_int_t i = 0; i < 2; i++) {
            EXPECT_WARNING(read_pajek_string(&g, mixed[i]),
                           "Pajek file contains both directed and undirected edges, which igraph does not support. "
                           "Reading the graph as directed, with each undirected edge converted to a single directed arc.");
            IGRAPH_ASSERT(igraph_is_directed(&g));
            IGRAPH_ASSERT(igraph_ecount(&g) == 2);
            igraph_destroy(&g);
        }
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
