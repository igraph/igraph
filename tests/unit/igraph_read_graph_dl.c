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

#define FILENAME TEST_TMP_FILE("dl.tmp")

/* Writes 'contents' to a file and reads it back as a DL file. */
igraph_error_t read_dl_string(igraph_t *graph, const char *contents) {
    FILE *file = fopen(FILENAME, "wb");
    IGRAPH_ASSERT(file != NULL);
    IGRAPH_ASSERT(fputs(contents, file) >= 0);
    fclose(file);

    file = fopen(FILENAME, "rb");
    IGRAPH_ASSERT(file != NULL);
    igraph_error_t err = igraph_read_graph_dl(graph, file, IGRAPH_DIRECTED);
    fclose(file);
    remove(FILENAME);

    return err;
}

void print_dl_string(const char *contents) {
    igraph_t graph;

    read_dl_string(&graph, contents);
    print_graph(&graph);
    if (igraph_cattribute_has_attr(&graph, IGRAPH_ATTRIBUTE_VERTEX, "name")) {
        const igraph_int_t vcount = igraph_vcount(&graph);
        for (igraph_int_t v = 0; v < vcount; v++) {
            printf("\"%s\" ", VAS(&graph, "name", v));
        }
        printf("\n");
    }
    if (igraph_cattribute_has_attr(&graph, IGRAPH_ATTRIBUTE_EDGE, "weight")) {
        const igraph_int_t ecount = igraph_ecount(&graph);
        for (igraph_int_t e = 0; e < ecount; e++) {
            print_real(stdout, EAN(&graph, "weight", e), "%g");
            printf(" ");
        }
        printf("\n");
    }
    printf("\n");
    igraph_destroy(&graph);
}

int main(void) {
    igraph_t graph;

    igraph_set_attribute_table(&igraph_cattribute_table);

    printf("Vertex count after format, no newline at end of file:\n");
    print_dl_string("dl\nformat = edgelist1\nn = 3\ndata:\n1 2\n2 3");

    printf("DL alone on first line, DIAGONAL PRESENT:\n");
    print_dl_string("DL\r\nN=3\r\nFORMAT = FULLMATRIX DIAGONAL PRESENT\r\nDATA:\r\n0 1 0\r\n0 0 1\r\n1 0 0\r\n");

    printf("Embedded labels and weights, vertex count after format:\n");
    print_dl_string("dl\nformat = edgelist1\nn = 3\nlabels embedded:\ndata:\nfoo bar 0.5\nbar baz 2\n");

    printf("Labels with surrounding whitespace:\n");
    print_dl_string("dl n=3\nformat = fullmatrix\nlabels:\nA , B\t\nC \ndata:\n0 1 0\n0 0 1\n1 0 0\n");

    printf("Numbers as embedded labels, edge list:\n");
    print_dl_string("dl n=4\nformat = edgelist1\nlabels embedded:\ndata:\n1 2 0.5\n2 2.5 3\n2.5 -1\n");

    printf("Numbers as embedded labels, node list:\n");
    print_dl_string("dl n=3\nformat = nodelist1\nlabels embedded:\ndata:\n10 20 foo\nfoo 10\n");

    /* Vertex count missing */
    CHECK_ERROR(read_dl_string(&graph, "dl\nformat = edgelist1\ndata:\n1 2\n"), IGRAPH_PARSEERROR);

    /* Vertex count given twice */
    CHECK_ERROR(read_dl_string(&graph, "dl n=3\nformat = edgelist1\nn=3\ndata:\n1 2\n"), IGRAPH_PARSEERROR);

    /* DIAGONAL ABSENT means that diagonal entries are left out of the data, which is not supported */
    CHECK_ERROR(read_dl_string(&graph, "dl n=2\nformat = fullmatrix diagonal absent\ndata:\n1\n1\n"), IGRAPH_PARSEERROR);

    /* Matrix row too short */
    CHECK_ERROR(read_dl_string(&graph, "dl n=3\ndata:\n0 1 0\n0 1\n1 0 0\n"), IGRAPH_PARSEERROR);

    /* Matrix row too long */
    CHECK_ERROR(read_dl_string(&graph, "dl n=2\ndata:\n0 1 0\n1 0\n"), IGRAPH_PARSEERROR);

    /* Row labels must match column labels, as rows are taken in order */
    CHECK_ERROR(read_dl_string(&graph, "dl n=2\nlabels embedded\ndata:\na b\nb 0 1\na 1 0\n"), IGRAPH_PARSEERROR);

    /* Too few matrix rows */
    CHECK_ERROR(read_dl_string(&graph, "dl n=3\ndata:\n0 1 0\n0 0 1\n"), IGRAPH_PARSEERROR);

    /* Data uses more vertices than declared */
    EXPECT_WARNING(read_dl_string(&graph, "dl n=2\nformat = edgelist1\ndata:\n1 2\n2 3\n"),
                   "More vertices than specified in `DL' file.");
    IGRAPH_ASSERT(igraph_vcount(&graph) == 3);
    igraph_destroy(&graph);

    /* Node list: data on the line after DATA:, vertex with no neighbors beyond declared count */
    EXPECT_WARNING(read_dl_string(&graph, "dl\nformat = nodelist1\nn = 2\ndata:\n1 2\n3\n"),
                   "More vertices than specified in `DL' file.");
    IGRAPH_ASSERT(igraph_vcount(&graph) == 3);
    IGRAPH_ASSERT(igraph_ecount(&graph) == 1);
    igraph_destroy(&graph);

    /* Embedded label that is not in the labels: list */
    CHECK_ERROR(read_dl_string(&graph, "dl n=3\nformat = edgelist1\nlabels:\nx,y,z\nlabels embedded:\ndata:\nz x\ny q\n"), IGRAPH_PARSEERROR);

    /* Label count does not match vertex count */
    CHECK_ERROR(read_dl_string(&graph, "dl n=2\nlabels:\na b c\ndata:\n0 1\n1 0\n"), IGRAPH_PARSEERROR);

    /* Invalid character; this used to silently end the input */
    CHECK_ERROR(read_dl_string(&graph, "dl n=3\nformat = edgelist1\ndata:\n1 2\n,\n2 3\n"), IGRAPH_PARSEERROR);

    VERIFY_FINALLY_STACK();

    return 0;
}
