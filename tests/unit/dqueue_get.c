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

/* Checks that igraph_dqueue_int_get() returns first, first + 1, ... */
static void check_contents(const igraph_dqueue_int_t *q, igraph_int_t first) {
    const igraph_int_t size = igraph_dqueue_int_size(q);
    for (igraph_int_t i = 0; i < size; i++) {
        IGRAPH_ASSERT(igraph_dqueue_int_get(q, i) == first + i);
    }
}

int main(void) {
    igraph_dqueue_int_t q;

    /* Create queues whose contents wrap around the end of the storage,
     * in all possible positions, both full and not full. */
    for (igraph_int_t capacity = 1; capacity <= 5; capacity++) {
        for (igraph_int_t shift = 0; shift <= capacity; shift++) {
            igraph_int_t first = 0, next = 0;

            igraph_dqueue_int_init(&q, capacity);
            while (next < capacity) {
                igraph_dqueue_int_push(&q, next++);
            }
            for (igraph_int_t i = 0; i < shift; i++) {
                igraph_dqueue_int_pop(&q);
                first++;
            }
            check_contents(&q, first);
            for (igraph_int_t i = 0; i < shift; i++) {
                igraph_dqueue_int_push(&q, next++); /* fits, no reallocation */
            }
            check_contents(&q, first); /* full, wrapped */
            if (! igraph_dqueue_int_empty(&q)) {
                igraph_dqueue_int_pop(&q);
                first++;
                check_contents(&q, first); /* not full, wrapped */
            }
            igraph_dqueue_int_destroy(&q);
        }
    }

    VERIFY_FINALLY_STACK();

    return 0;
}
