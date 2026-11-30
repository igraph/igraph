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

#ifndef IGRAPH_LINALG_COMMON_H
#define IGRAPH_LINALG_COMMON_H

#include "igraph_error.h"
#include "igraph_types.h"

#include "config.h" /* INTERNAL_BLAS, INTERNAL_LAPACK, INTERNAL_ARPACK */

#include <limits.h>
#include <stdint.h>

/* Size limits for calls to BLAS, LAPACK and ARPACK.
 *
 * LP64 BLAS/LAPACK/ARPACK take sizes, leading dimensions and increments as
 * 32-bit int. We cap all of these at INT_MAX - 1, for every implementation.
 * This is a plausible upper limit: the interface cannot express more than
 * INT_MAX, and an implementation written in C may not even handle INT_MAX
 * itself.
 *
 * Why INT_MAX itself is not safe: the natural C loop
 *
 *     for (int i = 1; i <= n; i++) { ... }
 *
 * never terminates through its condition when n == INT_MAX, and the final
 * i++ is signed overflow. This is not hypothetical: igraph's vendored,
 * f2c-translated BLAS uses exactly this pattern and crashes at n == INT_MAX
 * (in ddot, dnrm2, dgemv and dgemm). The original Fortran code does not have
 * this problem, as Fortran DO loops precompute the number of iterations.
 *
 * The interface limits each dimension, not the total number of matrix
 * elements. Most implementations compute offsets in 64 bits internally and
 * handle matrices with more than INT_MAX elements, as long as each dimension
 * fits. R takes the same position (R Internals, "Current and future
 * directions"). Two exceptions:
 *
 *  - The vendored f2c routines compute offsets such as i + j*lda in int,
 *    with 1-based i <= nrow and j <= ncol. When the vendored version of a
 *    library is used, we therefore also require nrow * (ncol + 1) <= INT_MAX
 *    for the matrices passed to it, see IGRAPH_I_LINALG_CHECK_MATRIX_SIZE().
 *  - Some LAPACK routines index flat workspace arrays with INTEGER even in
 *    Fortran. SciPy guards linalg.svd against this, see
 *    https://github.com/scipy/scipy/issues/21837
 *
 * MKL's documentation states that ILP64 is needed for "large data arrays
 * (with more than 2^31 - 1 elements)", but does not say whether this includes
 * matrices whose dimensions each fit in an int. In practice, MKL's LP64
 * interface handled such matrices in our tests (2026).
 * https://www.intel.com/content/www/us/en/docs/onemkl/developer-guide-linux/2026-2/using-the-ilp64-interface-vs-lp64-interface.html
 */
#define IGRAPH_I_LINALG_MAX_DIM (INT_MAX - 1)

/* Each of BLAS, LAPACK and ARPACK can be vendored or external, independently
 * of the others. A vendored library calls the others through igraph-prefixed
 * symbols, so an external library never calls into a vendored one. Callers
 * therefore guard IGRAPH_I_LINALG_CHECK_MATRIX_SIZE() with the INTERNAL_* macro
 * of the library they call. */

/* Checks that a vector length or other single dimension can be passed to
 * 'lib' (a string used in the error message). For use in functions returning
 * igraph_error_t. */
#define IGRAPH_I_LINALG_CHECK_LENGTH(n, lib) \
    do { \
        const igraph_int_t igraph_i_n = (n); \
        if (igraph_i_n > IGRAPH_I_LINALG_MAX_DIM) { \
            IGRAPH_ERRORF("Vector of length %" IGRAPH_PRId " is too large for %s.", \
                          IGRAPH_EOVERFLOW, igraph_i_n, (lib)); \
        } \
    } while (0)

/* Checks that both dimensions of an nrow-by-ncol matrix can be passed to
 * 'lib'. For use in functions returning igraph_error_t. */
#define IGRAPH_I_LINALG_CHECK_MATRIX(nrow, ncol, lib) \
    do { \
        const igraph_int_t igraph_i_nrow = (nrow), igraph_i_ncol = (ncol); \
        if (igraph_i_nrow > IGRAPH_I_LINALG_MAX_DIM || igraph_i_ncol > IGRAPH_I_LINALG_MAX_DIM) { \
            IGRAPH_ERRORF("Matrix of size %" IGRAPH_PRId " by %" IGRAPH_PRId \
                          " is too large for %s.", IGRAPH_EOVERFLOW, \
                          igraph_i_nrow, igraph_i_ncol, (lib)); \
        } \
    } while (0)

/* Checks that an nrow-by-ncol matrix, stored with leading dimension nrow, can
 * be passed to the vendored version of 'lib'. Use after
 * IGRAPH_I_LINALG_CHECK_MATRIX(), which ensures that the product below fits
 * in 64 bits. For use in functions returning igraph_error_t. */
#define IGRAPH_I_LINALG_CHECK_MATRIX_SIZE(nrow, ncol, lib) \
    do { \
        const igraph_int_t igraph_i_nrow = (nrow), igraph_i_ncol = (ncol); \
        if ((int64_t) igraph_i_nrow * ((int64_t) igraph_i_ncol + 1) > INT_MAX) { \
            IGRAPH_ERRORF("Matrix of size %" IGRAPH_PRId " by %" IGRAPH_PRId \
                          " is too large for the internal %s.", IGRAPH_EOVERFLOW, \
                          igraph_i_nrow, igraph_i_ncol, (lib)); \
        } \
    } while (0)

#endif
