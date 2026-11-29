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
#include <stdlib.h>
#include <stdio.h>

#include "test_utilities.h"

/* TODO: Make public? */
void igraph_is_same_graph_weighted(const igraph_t *graph1,
                                   const igraph_t *graph2, igraph_bool_t *res,
                                   igraph_vector_t *weights1,
                                   igraph_vector_t *weights2) {
    igraph_int_t nv1 = igraph_vcount(graph1);
    igraph_int_t nv2 = igraph_vcount(graph2);
    igraph_int_t ne1 = igraph_ecount(graph1);
    igraph_int_t ne2 = igraph_ecount(graph2);
    igraph_int_t i, eid1, eid2;

    *res = false; /* Assume that the graphs differ */

    /* Check for same number of vertices/edges */
    if ((nv1 != nv2) || (ne1 != ne2)) {
        return;
    }

    /* Check for same directedness */
    if (igraph_is_directed(graph1) != igraph_is_directed(graph2)) {
        return;
    }

    for (i = 0; i < ne1; i++) {
        eid1 = VECTOR(graph1->ii)[i];
        eid2 = VECTOR(graph2->ii)[i];

        /* Check they have the same source */
        if (IGRAPH_FROM(graph1, eid1) != IGRAPH_FROM(graph2, eid2)) {
            return;
        }

        /* Check they have the same target */
        if (IGRAPH_TO(graph1, eid1) != IGRAPH_TO(graph2, eid2)) {
            return;
        }

        /* Check they have the same weight */
        if (VECTOR(*weights1)[eid1] != VECTOR(*weights2)[eid2]) {
            return;
        }
    }

    *res = true; /* No difference was found, graphs are the same */
}

void check_sparsemat(igraph_t *g, igraph_adjacency_t mode, igraph_loops_t loops,
                     igraph_matrix_t *adjmatrix,
                     igraph_vector_t *other_weights) {
    igraph_t g_sparse;
    igraph_sparsemat_t sparse_adjmatrix, sparse_adjmatrix_comp;
    igraph_bool_t same;
    igraph_vector_t weights;

    igraph_vector_init(&weights, 0);

    igraph_matrix_as_sparsemat(&sparse_adjmatrix, adjmatrix, 0.0001);
    igraph_sparsemat_compress(&sparse_adjmatrix, &sparse_adjmatrix_comp);
    igraph_sparse_weighted_adjacency(&g_sparse, &sparse_adjmatrix_comp, mode, &weights, loops);
    igraph_is_same_graph_weighted(g, &g_sparse, &same, other_weights, &weights);
    if (!same) {
        printf("Sparse graph differs from non-sparse:\n");
        print_weighted_graph_canon(&g_sparse, &weights);
        fflush(stdout);
        IGRAPH_ASSERT(same);
    }
    igraph_sparsemat_destroy(&sparse_adjmatrix);
    igraph_sparsemat_destroy(&sparse_adjmatrix_comp);
    igraph_destroy(&g_sparse);
    igraph_vector_destroy(&weights);
}

void test_single_matrix(igraph_matrix_t *mat, igraph_adjacency_t mode) {
    igraph_t g;
    igraph_vector_t weights;

    igraph_vector_init(&weights, 0);

    printf("No loops\n--------\n\n");
    igraph_weighted_adjacency(&g, mat, mode, &weights, IGRAPH_NO_LOOPS);

    print_weighted_graph_canon(&g, &weights);
    check_sparsemat(&g, mode, IGRAPH_NO_LOOPS, mat, &weights);

    igraph_destroy(&g);
    printf("\n");

    printf("Loops once\n----------\n\n");
    igraph_weighted_adjacency(&g, mat, mode, &weights, IGRAPH_LOOPS_ONCE);
    print_weighted_graph_canon(&g, &weights);
    check_sparsemat(&g, mode, IGRAPH_LOOPS_ONCE, mat, &weights);
    igraph_destroy(&g);
    printf("\n");

    printf("Loops twice\n-----------\n\n");
    igraph_weighted_adjacency(&g, mat, mode, &weights, IGRAPH_LOOPS_TWICE);
    print_weighted_graph_canon(&g, &weights);
    check_sparsemat(&g, mode, IGRAPH_LOOPS_TWICE, mat, &weights);
    igraph_destroy(&g);
    printf("\n");

    igraph_vector_destroy(&weights);

    VERIFY_FINALLY_STACK();
}

/* Checks that the sparse and dense functions agree for all loop modes. */
void compare_sparse_dense(igraph_matrix_t *mat, igraph_adjacency_t mode) {
    const igraph_loops_t loop_modes[] = { IGRAPH_NO_LOOPS, IGRAPH_LOOPS_ONCE, IGRAPH_LOOPS_TWICE };
    igraph_t g;
    igraph_vector_t weights;

    igraph_vector_init(&weights, 0);
    for (igraph_int_t i = 0; i < 3; i++) {
        igraph_weighted_adjacency(&g, mat, mode, &weights, loop_modes[i]);
        check_sparsemat(&g, mode, loop_modes[i], mat, &weights);
        igraph_destroy(&g);
    }
    igraph_vector_destroy(&weights);
}

/* Checks the result of igraph_sparse_weighted_adjacency() on a 2x2 matrix
 * built from explicitly stored entries, which may be zero. */
void check_explicit_entries(igraph_real_t upper, igraph_real_t lower,
                            igraph_adjacency_t mode, igraph_real_t expected) {
    igraph_sparsemat_t triplet, cc;
    igraph_t g;
    igraph_vector_t weights;

    igraph_sparsemat_init(&triplet, 2, 2, 2);
    igraph_sparsemat_entry(&triplet, 0, 1, upper);
    igraph_sparsemat_entry(&triplet, 1, 0, lower);
    igraph_sparsemat_compress(&triplet, &cc);

    igraph_vector_init(&weights, 0);
    igraph_sparse_weighted_adjacency(&g, &cc, mode, &weights, IGRAPH_LOOPS_ONCE);
    if (expected == 0) {
        IGRAPH_ASSERT(igraph_ecount(&g) == 0);
    } else {
        IGRAPH_ASSERT(igraph_ecount(&g) == 1);
        IGRAPH_ASSERT(VECTOR(weights)[0] == expected);
    }

    igraph_destroy(&g);
    igraph_vector_destroy(&weights);
    igraph_sparsemat_destroy(&cc);
    igraph_sparsemat_destroy(&triplet);
}

/* An entry of a sparse matrix. The same position may appear several times. */
typedef struct {
    igraph_int_t row, col;
    igraph_real_t value;
} matrix_piece_t;

/* Creates a dense matrix and a column-compressed sparse matrix from the same
 * pieces. The sparse matrix stores every piece separately, including zeros. */
void matrices_from_pieces(igraph_int_t n, const matrix_piece_t *pieces, igraph_int_t count,
                          igraph_matrix_t *dense, igraph_sparsemat_t *sparse) {
    igraph_sparsemat_t triplet;

    igraph_matrix_init(dense, n, n);
    igraph_sparsemat_init(&triplet, n, n, count);
    for (igraph_int_t i = 0; i < count; i++) {
        MATRIX(*dense, pieces[i].row, pieces[i].col) += pieces[i].value;
        igraph_sparsemat_entry(&triplet, pieces[i].row, pieces[i].col, pieces[i].value);
    }
    igraph_sparsemat_compress(&triplet, sparse);
    igraph_sparsemat_destroy(&triplet);
}

typedef struct {
    igraph_int_t from, to;
    igraph_real_t weight;
} weighted_edge_t;

/* Orders edges by endpoints, then by weight, with NaN after all numbers. */
int compare_weighted_edges(const void *a, const void *b) {
    const weighted_edge_t *ea = a, *eb = b;
    if (ea->from != eb->from) {
        return ea->from < eb->from ? -1 : 1;
    }
    if (ea->to != eb->to) {
        return ea->to < eb->to ? -1 : 1;
    }
    if (isnan(ea->weight) || isnan(eb->weight)) {
        return isnan(ea->weight) - isnan(eb->weight);
    }
    if (ea->weight != eb->weight) {
        return ea->weight < eb->weight ? -1 : 1;
    }
    return 0;
}

/* Returns the edges of the graph with their weights, sorted, with the
 * endpoints of undirected edges in increasing order. The caller frees it. */
weighted_edge_t *sorted_weighted_edges(const igraph_t *graph, const igraph_vector_t *weights) {
    const igraph_int_t ecount = igraph_ecount(graph);
    weighted_edge_t *edges = malloc(sizeof(weighted_edge_t) * (ecount + 1));
    IGRAPH_ASSERT(edges != NULL);
    for (igraph_int_t i = 0; i < ecount; i++) {
        igraph_int_t from = IGRAPH_FROM(graph, i), to = IGRAPH_TO(graph, i);
        if (!igraph_is_directed(graph) && from > to) {
            igraph_int_t tmp = from; from = to; to = tmp;
        }
        edges[i].from = from;
        edges[i].to = to;
        edges[i].weight = VECTOR(*weights)[i];
    }
    qsort(edges, ecount, sizeof(weighted_edge_t), compare_weighted_edges);
    return edges;
}

/* Checks that the sparse function gives the same weighted graph as the dense
 * one for the matrix given as pieces, in all modes and loop settings.
 * NaN weights are considered equal to each other. The UNDIRECTED mode is
 * checked only if 'symmetric' is true. */
void compare_pieces(igraph_int_t n, const matrix_piece_t *pieces, igraph_int_t count,
                    igraph_bool_t symmetric) {
    const igraph_adjacency_t modes[] = {
        IGRAPH_ADJ_DIRECTED, IGRAPH_ADJ_UNDIRECTED, IGRAPH_ADJ_UPPER, IGRAPH_ADJ_LOWER,
        IGRAPH_ADJ_MIN, IGRAPH_ADJ_PLUS, IGRAPH_ADJ_MAX
    };
    const igraph_loops_t loop_modes[] = { IGRAPH_NO_LOOPS, IGRAPH_LOOPS_ONCE, IGRAPH_LOOPS_TWICE };

    for (igraph_int_t m = 0; m < sizeof(modes) / sizeof(modes[0]); m++) {
        if (modes[m] == IGRAPH_ADJ_UNDIRECTED && !symmetric) {
            continue;
        }
        for (igraph_int_t l = 0; l < 3; l++) {
            igraph_matrix_t dense;
            igraph_sparsemat_t sparse;
            igraph_t g_dense, g_sparse;
            igraph_vector_t w_dense, w_sparse;
            weighted_edge_t *e_dense, *e_sparse;

            /* The sparse function sums up duplicate pieces in place, so a
             * fresh matrix is made for each call. */
            matrices_from_pieces(n, pieces, count, &dense, &sparse);
            igraph_vector_init(&w_dense, 0);
            igraph_vector_init(&w_sparse, 0);

            igraph_weighted_adjacency(&g_dense, &dense, modes[m], &w_dense, loop_modes[l]);
            igraph_sparse_weighted_adjacency(&g_sparse, &sparse, modes[m], &w_sparse, loop_modes[l]);

            IGRAPH_ASSERT(igraph_is_directed(&g_dense) == igraph_is_directed(&g_sparse));
            IGRAPH_ASSERT(igraph_vcount(&g_dense) == igraph_vcount(&g_sparse));
            IGRAPH_ASSERT(igraph_ecount(&g_dense) == igraph_ecount(&g_sparse));

            e_dense = sorted_weighted_edges(&g_dense, &w_dense);
            e_sparse = sorted_weighted_edges(&g_sparse, &w_sparse);
            for (igraph_int_t i = 0; i < igraph_ecount(&g_dense); i++) {
                IGRAPH_ASSERT(compare_weighted_edges(&e_dense[i], &e_sparse[i]) == 0);
            }

            free(e_dense);
            free(e_sparse);
            igraph_destroy(&g_dense);
            igraph_destroy(&g_sparse);
            igraph_vector_destroy(&w_dense);
            igraph_vector_destroy(&w_sparse);
            igraph_matrix_destroy(&dense);
            igraph_sparsemat_destroy(&sparse);
        }
    }
}

void check_error(const igraph_matrix_t *adjmatrix, igraph_adjacency_t mode,
                 igraph_loops_t loops, igraph_error_t error) {
    igraph_t g;
    igraph_sparsemat_t sparse_adjmatrix, sparse_adjmatrix_comp;
    igraph_vector_t weights;
    igraph_vector_init(&weights, 0);

    igraph_matrix_as_sparsemat(&sparse_adjmatrix, adjmatrix, 0.0001);
    igraph_sparsemat_compress(&sparse_adjmatrix, &sparse_adjmatrix_comp);

    CHECK_ERROR(igraph_weighted_adjacency(&g, adjmatrix, mode, &weights, loops), error);
    CHECK_ERROR(igraph_sparse_weighted_adjacency(&g, &sparse_adjmatrix_comp,
                                               mode, &weights, loops), error);

    igraph_sparsemat_destroy(&sparse_adjmatrix);
    igraph_sparsemat_destroy(&sparse_adjmatrix_comp);
    igraph_vector_destroy(&weights);
}

int main(void) {
    igraph_matrix_t mat;
    igraph_matrix_t mat_sym;
    int m[4][4] = { { 0, 1, 2, 0 }, { 2, 0, 0, 1 }, { 0, 0, 4, 0 }, { 0, 1, 0, 0 } };
    int m_sym[4][4] = { { 0, 2, 2, 0 }, { 2, 0, 0, 1 }, { 2, 0, 4, 0 }, { 0, 1, 0, 0 } };
    igraph_int_t i, j;

    printf("0x0 matrix\n");
    printf("==========\n\n");
    igraph_matrix_init(&mat, 0, 0);
    test_single_matrix(&mat, IGRAPH_ADJ_DIRECTED);
    igraph_matrix_destroy(&mat);

    igraph_matrix_init(&mat, 4, 4);
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            MATRIX(mat, i, j) = m[i][j];
        }
    }
    igraph_matrix_init(&mat_sym, 4, 4);
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            MATRIX(mat_sym, i, j) = m_sym[i][j];
        }
    }

    /* [ 0 1 2 0 ]
       [ 2 0 0 1 ]
       [ 0 0 4 0 ]
       [ 0 1 0 0 ] */
    printf("IGRAPH_ADJ_DIRECTED\n");
    printf("===================\n\n");
    test_single_matrix(&mat, IGRAPH_ADJ_DIRECTED);

    /* [ 0 1 2 0 ]
       [ - 0 0 1 ]
       [ - - 4 0 ]
       [ - - - 0 ] */
    printf("IGRAPH_ADJ_UPPER\n");
    printf("================\n\n");
    test_single_matrix(&mat, IGRAPH_ADJ_UPPER);

    /* [ 0 - - - ]
       [ 2 0 - - ]
       [ 0 0 4 - ]
       [ 0 1 0 0 ] */
    printf("IGRAPH_ADJ_LOWER\n");
    printf("================\n\n");
    test_single_matrix(&mat, IGRAPH_ADJ_LOWER);

    /* [ 0 1 0 0 ]
       [ 1 0 0 1 ]
       [ 0 0 4 0 ]
       [ 0 1 0 0 ] */
    printf("IGRAPH_ADJ_MIN\n");
    printf("==============\n\n");
    test_single_matrix(&mat, IGRAPH_ADJ_MIN);

    /* [ 0 2 2 0 ]
       [ 2 0 0 1 ]
       [ 2 0 4 0 ]
       [ 0 1 0 0 ] */
    printf("IGRAPH_ADJ_MAX\n");
    printf("==============\n\n");
    test_single_matrix(&mat, IGRAPH_ADJ_MAX);

    /* [ 0 2 2 0 ]
       [ 2 0 0 1 ]
       [ 2 0 4 0 ]
       [ 0 1 0 0 ] */
    printf("IGRAPH_ADJ_UNDIRECTED\n");
    printf("==============\n\n");
    test_single_matrix(&mat_sym, IGRAPH_ADJ_UNDIRECTED);

    /* [ 0 3 2 0 ]
       [ 3 0 0 2 ]
       [ 2 0 4 0 ]
       [ 0 2 0 0 ] */
    printf("IGRAPH_ADJ_PLUS\n");
    printf("===============\n\n");
    test_single_matrix(&mat, IGRAPH_ADJ_PLUS);

    igraph_matrix_destroy(&mat);
    igraph_matrix_destroy(&mat_sym);

    VERIFY_FINALLY_STACK();

    {
        igraph_real_t elem[] = { 0,          1.5,              IGRAPH_INFINITY,
                                 IGRAPH_NAN, -IGRAPH_INFINITY, -5.2,
                                 IGRAPH_NAN, 0,                IGRAPH_NAN };

        igraph_real_t elem_sym[] = { 0,               IGRAPH_NAN,       IGRAPH_INFINITY,
                                     IGRAPH_NAN,      -IGRAPH_INFINITY, 0,
                                     IGRAPH_INFINITY, 0,                IGRAPH_NAN };

        igraph_matrix_t am;
        igraph_vector_t weights;
        igraph_t graph;

        printf("\nTesting NaN and Inf passthrough\n");

        igraph_vector_init(&weights, 0);

        matrix_init_real_row_major(&am, 3, 3, elem);

        printf("\nIGRAPH_ADJ_DIRECTED\n");
        igraph_weighted_adjacency(&graph, &am, IGRAPH_ADJ_DIRECTED, &weights, IGRAPH_LOOPS_TWICE);
        print_weighted_graph_canon(&graph, &weights);
        igraph_destroy(&graph);

        printf("\nIGRAPH_ADJ_MAX\n");
        igraph_weighted_adjacency(&graph, &am, IGRAPH_ADJ_MAX, &weights, IGRAPH_LOOPS_TWICE);
        print_weighted_graph_canon(&graph, &weights);
        igraph_destroy(&graph);

        printf("\nIGRAPH_ADJ_MIN\n");
        igraph_weighted_adjacency(&graph, &am, IGRAPH_ADJ_MIN, &weights, IGRAPH_LOOPS_TWICE);
        print_weighted_graph_canon(&graph, &weights);
        igraph_destroy(&graph);

        printf("\nIGRAPH_ADJ_LOWER\n");
        igraph_weighted_adjacency(&graph, &am, IGRAPH_ADJ_LOWER, &weights, IGRAPH_LOOPS_TWICE);
        print_weighted_graph_canon(&graph, &weights);
        igraph_destroy(&graph);

        printf("\nIGRAPH_ADJ_UPPER\n");
        igraph_weighted_adjacency(&graph, &am, IGRAPH_ADJ_UPPER, &weights, IGRAPH_LOOPS_TWICE);
        print_weighted_graph_canon(&graph, &weights);
        igraph_destroy(&graph);

        printf("\nIGRAPH_ADJ_PLUS\n");
        igraph_weighted_adjacency(&graph, &am, IGRAPH_ADJ_PLUS, &weights, IGRAPH_LOOPS_TWICE);
        print_weighted_graph_canon(&graph, &weights);
        igraph_destroy(&graph);

        /* Must detect that the matrix is not symmetric and throw an error. */
        CHECK_ERROR(
            igraph_weighted_adjacency(&graph, &am, IGRAPH_ADJ_UNDIRECTED, &weights, IGRAPH_LOOPS_TWICE),
            IGRAPH_EINVAL);

        igraph_matrix_destroy(&am);

        matrix_init_real_row_major(&am, 3, 3, elem_sym);

        /* Must detect that the matrix is symmetric (despite the NaNs) and succeed. */
        printf("\nIGRAPH_ADJ_UNDIRECTED (symmetric)\n");
        igraph_weighted_adjacency(&graph, &am, IGRAPH_ADJ_UNDIRECTED, &weights, IGRAPH_LOOPS_TWICE);
        print_weighted_graph_canon(&graph, &weights);
        igraph_destroy(&graph);

        igraph_matrix_destroy(&am);

        igraph_vector_destroy(&weights);

        printf("\n");
    }

    VERIFY_FINALLY_STACK();

    {
        /* Pairs stored only in the lower triangle, including a negative entry,
         * must not be ignored by the sparse function in MAX, MIN and PLUS modes. */
        igraph_real_t e[] = { 1, 0, 2, 0,
                              3, 0, 0, 0,
                              0, -4, 0, 5,
                              0, 0, 6, 2 };
        igraph_matrix_t mat;
        matrix_init_real_row_major(&mat, 4, 4, e);
        compare_sparse_dense(&mat, IGRAPH_ADJ_MAX);
        compare_sparse_dense(&mat, IGRAPH_ADJ_MIN);
        compare_sparse_dense(&mat, IGRAPH_ADJ_PLUS);
        igraph_matrix_destroy(&mat);

        /* Explicitly stored zeros must not cause a pair to be skipped or
         * counted twice. */
        check_explicit_entries(0, 3, IGRAPH_ADJ_MAX, 3);
        check_explicit_entries(0, 3, IGRAPH_ADJ_PLUS, 3);
        check_explicit_entries(0, -3, IGRAPH_ADJ_MIN, -3);
        check_explicit_entries(3, 0, IGRAPH_ADJ_PLUS, 3);
        check_explicit_entries(0, 0, IGRAPH_ADJ_MAX, 0);
    }

    VERIFY_FINALLY_STACK();

    {
        /* Sparse matrices may store the same position several times, and may
         * store explicit zeros. Pieces in the same position are summed up. */
        const matrix_piece_t pieces[] = {
            {0, 1, 2}, {0, 1, 3}, {1, 0, -1},    /* duplicates in upper triangle */
            {2, 0, 3},                           /* lower triangle only */
            {3, 0, -2},                          /* negative, lower triangle only */
            {1, 2, 0}, {2, 1, 4},                /* explicit zero in upper triangle */
            {2, 3, 1.5}, {3, 2, 0},              /* explicit zero in lower triangle */
            {0, 4, 2}, {0, 4, -2}, {4, 0, IGRAPH_NAN}, /* upper pieces cancel out */
            {1, 3, 1}, {1, 3, -1},               /* only entry of pair cancels out */
            {1, 4, IGRAPH_NAN}, {4, 1, 1},       /* NaN in upper triangle */
            {3, 4, 2}, {4, 3, -2},               /* PLUS cancels out */
            {0, 0, 1}, {0, 0, 1},                /* duplicates on diagonal */
            {1, 1, 0},                           /* explicit zero on diagonal */
            {2, 2, 3}, {4, 4, IGRAPH_NAN}
        };
        const matrix_piece_t sym_pieces[] = {
            {0, 1, 1}, {0, 1, 1}, {1, 0, 2},     /* symmetric after summing */
            {1, 2, 0},                           /* explicit zero, transpose not stored */
            {1, 3, 0.0}, {3, 1, -0.0},
            {2, 3, IGRAPH_NAN}, {3, 2, IGRAPH_NAN},
            {0, 3, -1.5}, {3, 0, -1.5},
            {2, 2, 3}, {2, 2, 1}, {3, 3, 0}
        };

        compare_pieces(5, pieces, sizeof(pieces) / sizeof(pieces[0]), false);
        compare_pieces(4, sym_pieces, sizeof(sym_pieces) / sizeof(sym_pieces[0]), true);
    }

    VERIFY_FINALLY_STACK();

    {
        printf("Check handling of non-square matrix error.\n");
        igraph_real_t e[] = {1, 2, 0};
        const igraph_matrix_t mat = igraph_matrix_view(e, 1, 3);
        check_error(&mat, IGRAPH_ADJ_DIRECTED, IGRAPH_NO_LOOPS, IGRAPH_EINVAL);
    }

    {
        printf("Check handling of invalid adjacency mode.\n");
        igraph_real_t e[] = {0, 2, 0, 3, 0, 4, 0, 5, 6};
        const igraph_matrix_t mat = igraph_matrix_view(e, 3, 3);
        check_error(&mat, (igraph_adjacency_t) 42, IGRAPH_LOOPS_TWICE, IGRAPH_EINVAL);
    }

    {
        printf("Check error for 0x1 matrix.\n");
        igraph_matrix_init(&mat, 0, 1);
        check_error(&mat, IGRAPH_ADJ_DIRECTED, IGRAPH_LOOPS_TWICE, IGRAPH_EINVAL);
        igraph_matrix_destroy(&mat);
    }

    {
        printf("Check error for non-symmetric matrix and IGRAPH_ADJ_UNDIRECTED.\n");
        igraph_real_t e[] = {0, 2, 0, 3, 0, 4, 0, 5, 6};
        const igraph_matrix_t mat = igraph_matrix_view(e, 3, 3);
        check_error(&mat, IGRAPH_ADJ_UNDIRECTED, IGRAPH_LOOPS_TWICE, IGRAPH_EINVAL);
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
