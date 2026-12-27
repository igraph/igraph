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

/* Interruption must be reported through the error handler while the
 * temporary objects of the interrupted calculation are still on the
 * finally stack, so that the error handler can free them. */

static igraph_int_t check_count, interrupt_at;
static igraph_bool_t free_in_handler;
static igraph_int_t error_count;
static igraph_error_t last_errno;

/* Requests interruption at the interrupt_at-th check. */
igraph_bool_t interruption_handler(void) {
    if (++check_count == interrupt_at) {
        /* Older interfaces free the finally stack in the interruption
         * handler. This must not destroy objects that are still in use. */
        if (free_in_handler) {
            IGRAPH_FINALLY_FREE();
        }
        return true;
    }
    return false;
}

void error_handler(const char *reason, const char *file, int line,
                   igraph_error_t igraph_errno) {
    IGRAPH_UNUSED(reason);
    IGRAPH_UNUSED(file);
    IGRAPH_UNUSED(line);
    error_count++;
    last_errno = igraph_errno;
    IGRAPH_FINALLY_FREE();
}

void start(igraph_int_t k, igraph_bool_t free) {
    check_count = 0;
    free_in_handler = free;
    interrupt_at = k;
    error_count = 0;
    last_errno = IGRAPH_SUCCESS;
}

void check_interrupted(igraph_error_t ret) {
    IGRAPH_ASSERT(ret == IGRAPH_INTERRUPTED);
    IGRAPH_ASSERT(error_count >= 1);
    IGRAPH_ASSERT(last_errno == IGRAPH_INTERRUPTED);
    IGRAPH_ASSERT(IGRAPH_FINALLY_STACK_SIZE() == 0);
}

int main(void) {
    igraph_t graph;
    igraph_vector_t res;
    igraph_error_handler_t *old_error_handler;
    igraph_error_t ret;

    igraph_ring(&graph, 20, IGRAPH_UNDIRECTED, /* mutual */ false, /* circular */ true);
    igraph_vector_init(&res, 0);

    old_error_handler = igraph_set_error_handler(error_handler);
    igraph_set_interruption_handler(interruption_handler);

    /* The interruption check is in a function whose return value is passed
     * directly to the caller, without IGRAPH_CHECK(). */
    start(2, false);
    ret = igraph_transitivity_local_undirected(&graph, &res, igraph_vss_range(0, 10),
                                               IGRAPH_TRANSITIVITY_NAN);
    check_interrupted(ret);

    /* The interruption check is in a helper called through IGRAPH_CHECK(). */
    start(2, false);
    ret = igraph_betweenness(&graph, NULL, &res, igraph_vss_all(), IGRAPH_UNDIRECTED, false);
    check_interrupted(ret);

    /* Same, with a handler that frees the finally stack itself. */
    start(2, true);
    ret = igraph_betweenness(&graph, NULL, &res, igraph_vss_all(), IGRAPH_UNDIRECTED, false);
    check_interrupted(ret);

    /* The interruption check is inside bliss, which keeps using its graph
     * after the handler returns. With a handler that freed the finally stack,
     * this was a use-after-free (detected by AddressSanitizer). */
    {
        igraph_t lattice;
        igraph_vector_int_t dims;
        igraph_real_t count;

        igraph_vector_int_init_int(&dims, 2, 6, 6);
        igraph_square_lattice(&lattice, &dims, 1, IGRAPH_UNDIRECTED, false, NULL);
        igraph_vector_int_destroy(&dims);

        /* TODO: Check for IGRAPH_INTERRUPTED once interruption is handled
         * correctly. Currently, bliss stops early, but igraph does not notice
         * this, and returns IGRAPH_SUCCESS with an incorrect result. */
        start(1, true);
        igraph_count_automorphisms(&lattice, NULL, &count);
        IGRAPH_ASSERT(check_count >= 1);
        IGRAPH_ASSERT(IGRAPH_FINALLY_STACK_SIZE() == 0);

        igraph_destroy(&lattice);
    }

    igraph_set_interruption_handler(NULL);
    igraph_set_error_handler(old_error_handler);

    igraph_vector_destroy(&res);
    igraph_destroy(&graph);

    VERIFY_FINALLY_STACK();

    return 0;
}
