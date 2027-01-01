/*
   igraph library.
   Copyright (C) 2027  The igraph development team <igraph@igraph.org>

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

#define FILENAME TEST_TMP_FILE("number-formats.tmp")

typedef igraph_error_t graph_reader_t(igraph_t *graph, FILE *file);

igraph_error_t read_dl(igraph_t *graph, FILE *file) {
    return igraph_read_graph_dl(graph, file, IGRAPH_DIRECTED);
}

/* Inserts 'number' into the template 'format' as an edge weight and reads the result. */
igraph_error_t read_with_number(igraph_t *graph, graph_reader_t *reader,
                                const char *format, const char *number) {
    FILE *file = fopen(FILENAME, "wb");
    IGRAPH_ASSERT(file != NULL);
    IGRAPH_ASSERT(fprintf(file, format, number) > 0);
    fclose(file);

    file = fopen(FILENAME, "rb");
    IGRAPH_ASSERT(file != NULL);
    igraph_error_t err = reader(graph, file);
    fclose(file);
    remove(FILENAME);

    return err;
}

void check_reader(graph_reader_t *reader, const char *format) {
    const struct {
        const char *string;
        igraph_real_t value;
    } valid[] = {
        { "12", 12 }, { "-12", -12 }, { "+12", 12 }, { "12.5", 12.5 }, { "25e-1", 2.5 },
        { "2.", 2 }, { "-2.", -2 }, { ".5", 0.5 }, { "-.5", -0.5 }, { "+.5", 0.5 },
        { "1.E-07", 1e-7 }, { "1.e+3", 1000 }, { ".5E1", 5 }
    };
    const char *invalid[] = { ".", "-.", ".e1", "1.e", "1e", "1.2.3" };
    const igraph_int_t valid_count = sizeof(valid) / sizeof(valid[0]);
    const igraph_int_t invalid_count = sizeof(invalid) / sizeof(invalid[0]);
    igraph_t graph;

    for (igraph_int_t i = 0; i < valid_count; i++) {
        read_with_number(&graph, reader, format, valid[i].string);
        IGRAPH_ASSERT(igraph_vcount(&graph) == 2);
        IGRAPH_ASSERT(igraph_ecount(&graph) == 1);
        IGRAPH_ASSERT(EAN(&graph, "weight", 0) == valid[i].value);
        igraph_destroy(&graph);
    }

    for (igraph_int_t i = 0; i < invalid_count; i++) {
        CHECK_ERROR(read_with_number(&graph, reader, format, invalid[i]), IGRAPH_PARSEERROR);
    }
}

int main(void) {
    igraph_set_attribute_table(&igraph_cattribute_table);

    check_reader(igraph_read_graph_gml,
                 "graph [ node [ id 1 ] node [ id 2 ] edge [ source 1 target 2 weight %s ] ]\n");
    check_reader(igraph_read_graph_pajek, "*Vertices 2\n*Arcs\n1 2 %s\n");
    check_reader(read_dl, "dl n=2\nformat = edgelist1\ndata:\n1 2 %s\n");

    /* Used to be treated as the end of the file, with a warning, losing all edges. */
    igraph_t graph;
    read_with_number(&graph, igraph_read_graph_pajek, "*Vertices 2\n*Matrix\n%s 1\n1 0\n", "0.");
    IGRAPH_ASSERT(igraph_ecount(&graph) == 2);
    igraph_destroy(&graph);

    /* Used to be read as the shape and a custom attribute, without a warning. */
    read_with_number(&graph, igraph_read_graph_pajek, "*Vertices 1\n1 \"a\" %s 1. 0.5\n", ".5");
    IGRAPH_ASSERT(VAN(&graph, "x", 0) == 0.5);
    IGRAPH_ASSERT(VAN(&graph, "y", 0) == 1);
    IGRAPH_ASSERT(VAN(&graph, "z", 0) == 0.5);
    igraph_destroy(&graph);

    VERIFY_FINALLY_STACK();

    return 0;
}
