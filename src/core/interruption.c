/*
   igraph library.
   Copyright (C) 2005-2012  Gabor Csardi <csardi.gabor@gmail.com>
   334 Harvard street, Cambridge, MA 02139 USA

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
   Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
   02110-1301 USA

*/

#include "igraph_error.h"
#include "igraph_interrupt.h"

#include "config.h" /* IGRAPH_THREAD_LOCAL */

IGRAPH_THREAD_LOCAL igraph_interruption_handler_t *igraph_i_interruption_handler = NULL;

igraph_bool_t igraph_allow_interruption(void) {
    if (igraph_i_interruption_handler) {
        /* Run the handler on a new level of the finally stack, so that an
         * IGRAPH_FINALLY_FREE() call in the handler does not destroy objects
         * that the interrupted calculation is still using. Cleanup happens
         * when the interruption is reported through the error handler. */
        IGRAPH_FINALLY_ENTER();
        const igraph_bool_t interrupt = igraph_i_interruption_handler();
        IGRAPH_FINALLY_EXIT();
        return interrupt;
    }
    return false;
}

igraph_interruption_handler_t *igraph_set_interruption_handler (igraph_interruption_handler_t *new_handler) {
    igraph_interruption_handler_t *previous_handler = igraph_i_interruption_handler;
    igraph_i_interruption_handler = new_handler;
    return previous_handler;
}
