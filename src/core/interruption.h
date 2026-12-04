/*
   igraph library.
   Copyright (C) 2003-2012  Gabor Csardi <csardi.gabor@gmail.com>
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
   Foundation, Inc.,  51 Franklin Street, Fifth Floor, Boston, MA
   02110-1301 USA

*/

#ifndef IGRAPH_INTERRUPT_INTERNAL_H
#define IGRAPH_INTERRUPT_INTERNAL_H

#include "igraph_decls.h"
#include "igraph_error.h"
#include "igraph_interrupt.h"

#include "config.h" /* IGRAPH_THREAD_LOCAL */

IGRAPH_BEGIN_C_DECLS

extern IGRAPH_THREAD_LOCAL igraph_interruption_handler_t *igraph_i_interruption_handler;

/**
 * \define IGRAPH_ALLOW_INTERRUPTION
 * \brief
 *
 * This macro should be called when interruption is allowed. It calls
 * \ref igraph_allow_interruption() and if that returns true, it reports
 * an \c IGRAPH_INTERRUPTED error through \ref IGRAPH_ERROR, which also
 * returns from the calling function. Reporting the error, instead of
 * simply returning the error code, ensures that the error handler frees
 * the objects of the calling function that are on the finally stack while
 * they are still valid.
 *
 * The error message is intentionally empty: higher-level interfaces
 * recognize interruption from the error code.
 */

#define IGRAPH_ALLOW_INTERRUPTION() \
    do { \
        if (igraph_i_interruption_handler) { \
            if (igraph_allow_interruption()) { \
                IGRAPH_ERROR("", IGRAPH_INTERRUPTED); \
            } \
        } \
    } while (0)

/**
 * \define IGRAPH_ALLOW_INTERRUPTION_LIMITED
 *
 * This is a variant of IGRAPH_ALLOW_INTERRUPTION() that checks for interruption
 * only on every 'skips' call. The 'iter' macro parameter is the name of a variable,
 * usually of type 'int', that is used to count calls to this macro. It must be declared
 * separately, outside of the loop where IGRAPH_ALLOW_INTERRUPTION_LIMITED() is called,
 * and initialized to 0. Example:
 *
 * int myiter = 0;
 * for (igraph_int_t i=0; i < n; i++) {
 *     // Allow for interruption every 1000th iteration
 *     IGRAPH_ALLOW_INTERRUPTION_LIMITED(myiter, 1000);
 * }
 *
 */
#define IGRAPH_ALLOW_INTERRUPTION_LIMITED(iter, skips) \
    do { \
        if (++iter >= skips) { \
            IGRAPH_ALLOW_INTERRUPTION(); \
            iter = 0; \
        } \
    } while (0)

IGRAPH_END_C_DECLS

#endif
