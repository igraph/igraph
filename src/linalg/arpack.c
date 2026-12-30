/* vim:set ts=4 sw=4 sts=4 noet: */
/*
   igraph library.
   Copyright (C) 2007-2012  Gabor Csardi <csardi.gabor@gmail.com>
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

#include "igraph_arpack.h"

#include "core/interruption.h"
#include "linalg/arpack_internal.h"
#include "linalg/linalg_common.h"
#include "math/safe_intop.h"

#include "igraph_memory.h"
#include "igraph_random.h"

#include <math.h>
#include <stdio.h>
#include <string.h>
#include <limits.h>

/* The ARPACK example file dssimp.f is used as a template */

static igraph_arpack_error_t igraph_i_arpack_err_dsaupd(int error);
static igraph_arpack_error_t igraph_i_arpack_err_dseupd(int error);
static igraph_arpack_error_t igraph_i_arpack_err_dnaupd(int error);
static igraph_arpack_error_t igraph_i_arpack_err_dneupd(int error);

static igraph_arpack_error_t last_arpack_error = IGRAPH_ARPACK_NO_ERROR;

#define IGRAPH_ARPACK_ERROR(code) { \
    last_arpack_error = code; \
    IGRAPH_ERROR(igraph_arpack_error_to_string(code), IGRAPH_EARPACK); \
}

/* Pristine ARPACK options object that is not exposed to the user; this is used
 * as a template for \c igraph_i_arpack_options_default when the user requests
 * a pointer to the default object */
static const igraph_arpack_options_t igraph_i_arpack_options_pristine = {
    /* .bmat = */ { 'I' },
    /* .n = */ 0,
    /* .which = */ { 'X', 'X' },
    /* .nev = */ 1,
    /* .tol = */ 0,
    /* .ncv = */ 0, /* 0 means "automatic" */
    /* .ldv = */ 0,
    /* .ishift = */ 1,
    /* .mxiter = */ 3000,
    /* .nb = */ 1,
    /* .mode = */ 1,
    /* .start = */ 0,
    /* .lworl = */ 0,
    /* .sigma = */ 0,
    /* .sigmai = */ 0,
    /* .info = */ 0,
    /* .ierr = */ 0,
    /* .noiter = */ 0,
    /* .nconv = */ 0,
    /* .numop = */ 0,
    /* .numopb = */ 0,
    /* .numreo = */ 0,
    /* .iparam = */ {
        /* same as ishift: */ 1,
        0,
        /* same as mxiter: */ 3000,
        /* same as nb: */ 1,
        0,
        0,
        /* same as mode: */ 1
        /* the rest are all zeros */
    },
    /* .ipntr = */ { 0 /* the rest are all zeros */ }
};

static IGRAPH_THREAD_LOCAL igraph_arpack_options_t igraph_i_arpack_options_default;

/**
 * \function igraph_arpack_options_init
 * \brief Initializes ARPACK options.
 *
 * Initializes ARPACK options, setting them to default values.
 * You can always pass the initialized \ref igraph_arpack_options_t
 * object to built-in igraph functions without any modification. The
 * built-in igraph functions modify the options to perform their
 * calculation, e.g. \ref igraph_pagerank() always searches for the
 * eigenvalue with the largest magnitude, regardless of the supplied
 * value.
 *
 * </para><para>
 * If you want to implement your own function involving eigenvalue
 * calculation using ARPACK, however, you will likely need to set up
 * the fields for yourself.
 *
 * \param o The \ref igraph_arpack_options_t object to initialize.
 *
 * Time complexity: O(1).
 */

void igraph_arpack_options_init(igraph_arpack_options_t *o) {
    *o = igraph_i_arpack_options_pristine;

    o->bmat[0] = 'I';
    o->n = 0;         /* needs to be updated! */
    o->which[0] = 'X'; o->which[1] = 'X';
    o->nev = 1;
    o->tol = 0;
    o->ncv = 0;       /* 0 means "automatic" */
    o->ldv = o->n;        /* will be updated to (real) n */
    o->ishift = 1;
    o->mxiter = 3000;
    o->nb = 1;
    o->mode = 1;
    o->start = 0;
    o->lworkl = 0;
    o->sigma = 0;
    o->sigmai = 0;
    o->info = o->start;

    o->iparam[0] = o->ishift; o->iparam[1] = 0; o->iparam[2] = o->mxiter; o->iparam[3] = o->nb;
    o->iparam[4] = 0; o->iparam[5] = 0; o->iparam[6] = o->mode; o->iparam[7] = 0;
    o->iparam[8] = 0; o->iparam[9] = 0; o->iparam[10] = 0;
}

/**
 * \function igraph_arpack_options_get_default
 * \brief Returns a pointer to a "default" ARPACK options object.
 *
 * This function is used by other igraph functions taking an \ref igraph_arpack_options_t
 * object as an argument to get a reference to a pre-initialized "default"
 * ARPACK options object when the user passes \c NULL instead of a real ARPACK
 * options object. The object returned from this function is reset to a pristine
 * state with every call to \c igraph_arpack_options_get_default().
 *
 * </para><para>
 * The object returned from this function must \em not be destroyed.
 *
 * Time complexity: O(1).
 */
igraph_arpack_options_t* igraph_arpack_options_get_default(void) {
    igraph_i_arpack_options_default = igraph_i_arpack_options_pristine;
    return &igraph_i_arpack_options_default;
}

/*
 * ARPACK, like BLAS and LAPACK, uses int for array sizes and for indexing,
 * see IGRAPH_I_LINALG_MAX_DIM. Checks that n, ldv and ncv, and the arrays
 * needed for them, fit. On success, the minimum size of the workl array is
 * stored in 'lworkl', which may be NULL.
 *
 * Code translated from Fortran with f2c, such as the vendored ARPACK and
 * BLAS, indexes a matrix with leading dimension ld as a[i + j * ld] with
 * 1-based i and j, so the index can exceed the size of the array by up to
 * ld. Therefore each size plus the largest leading dimension must fit.
 * This is applied with external ARPACK too, because igraph itself computes
 * some offsets into these arrays in int.
 */
static igraph_error_t igraph_i_arpack_check_sizes(igraph_int_t n, igraph_int_t ldv,
                                                  igraph_int_t ncv, igraph_bool_t symmetric,
                                                  igraph_int_t *lworkl) {
    igraph_int_t maxdim = n > ldv ? n : ldv;
    igraph_int_t v_size, workd_size, workl_size;

    if (ncv > maxdim) {
        maxdim = ncv;
    }

    if (maxdim > IGRAPH_I_LINALG_MAX_DIM) {
        IGRAPH_ERRORF("Problem too large for ARPACK: n = %" IGRAPH_PRId
                      ", ldv = %" IGRAPH_PRId " and ncv = %" IGRAPH_PRId
                      " must not exceed %d.", IGRAPH_EOVERFLOW,
                      n, ldv, ncv, IGRAPH_I_LINALG_MAX_DIM);
    }

    IGRAPH_SAFE_MULT(maxdim, ncv, &v_size);
    IGRAPH_SAFE_MULT(3, n, &workd_size);
    if (symmetric) {
        /* ncv * (ncv + 8) */
        IGRAPH_SAFE_ADD(ncv, 8, &workl_size);
        IGRAPH_SAFE_MULT(ncv, workl_size, &workl_size);
    } else {
        /* 3 * ncv * (ncv + 2) */
        IGRAPH_SAFE_ADD(ncv, 2, &workl_size);
        IGRAPH_SAFE_MULT(ncv, workl_size, &workl_size);
        IGRAPH_SAFE_MULT(3, workl_size, &workl_size);
    }

    if (v_size > INT_MAX - maxdim || workd_size > INT_MAX - maxdim ||
        workl_size > INT_MAX - maxdim) {
        IGRAPH_ERRORF("Problem too large for ARPACK: with n = %" IGRAPH_PRId
                      " and ncv = %" IGRAPH_PRId ", the size of its work arrays "
                      "would exceed the range of int.", IGRAPH_EOVERFLOW, n, ncv);
    }

    if (lworkl) {
        *lworkl = workl_size;
    }

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_arpack_storage_init
 * \brief Initializes ARPACK storage.
 *
 * You only need this function if you want to run multiple eigenvalue
 * calculations using ARPACK, and want to spare the memory
 * allocation/deallocation between each two runs. Otherwise it is safe
 * to supply a null pointer as the \c storage argument of both \ref
 * igraph_arpack_rssolve() and \ref igraph_arpack_rnsolve() to have
 * memory allocated and deallocated automatically.
 *
 * </para><para>
 * Don't forget to call the \ref igraph_arpack_storage_destroy()
 * function on the storage object if you don't need it any more.
 *
 * \param s The \ref igraph_arpack_storage_t object to initialize.
 * \param maxn The maximum order of the matrices.
 * \param maxncv The maximum NCV parameter you intend to use.
 * \param maxldv The maximum LDV parameter you intend to use.
 * \param symm Whether symmetric or non-symmetric problems will be
 *    solved using this \ref igraph_arpack_storage_t. (You cannot use
 *    the same storage both with symmetric and non-symmetric solvers.)
 * \return Error code.
 *
 * Time complexity: O(maxncv*(maxldv+maxn)).
 */

igraph_error_t igraph_arpack_storage_init(igraph_arpack_storage_t *s, igraph_int_t maxn,
                               igraph_int_t maxncv, igraph_int_t maxldv,
                               igraph_bool_t symm) {

    /* TODO: check arguments */
    if (maxn > IGRAPH_I_LINALG_MAX_DIM) {
        IGRAPH_ERROR("Maximum order of matrices too large for ARPACK.", IGRAPH_EOVERFLOW);
    }
    if (maxncv > IGRAPH_I_LINALG_MAX_DIM) {
        IGRAPH_ERROR("Maximum NCV parameter too large for ARPACK.", IGRAPH_EOVERFLOW);
    }
    if (maxldv > IGRAPH_I_LINALG_MAX_DIM) {
        IGRAPH_ERROR("Maximum LDV parameter too large for ARPACK.", IGRAPH_EOVERFLOW);
    }
    IGRAPH_CHECK(igraph_i_arpack_check_sizes(maxn, maxldv, maxncv, symm, NULL));

    s->maxn = (int) maxn;
    s->maxncv = (int) maxncv;
    s->maxldv = (int) maxldv;

#define CHECKMEM(x) \
    if (!x) { \
        IGRAPH_ERROR("Cannot allocate memory for ARPACK", IGRAPH_ENOMEM); /* LCOV_EXCL_LINE */ \
    } \
    IGRAPH_FINALLY(igraph_free, x);

    s->v = IGRAPH_CALLOC(maxldv * maxncv, igraph_real_t); CHECKMEM(s->v);
    s->workd = IGRAPH_CALLOC(3 * maxn, igraph_real_t); CHECKMEM(s->workd);
    s->d = IGRAPH_CALLOC(2 * maxncv, igraph_real_t); CHECKMEM(s->d);
    s->resid = IGRAPH_CALLOC(maxn, igraph_real_t); CHECKMEM(s->resid);
    s->ax = IGRAPH_CALLOC(maxn, igraph_real_t); CHECKMEM(s->ax);
    s->select = IGRAPH_CALLOC(maxncv, int); CHECKMEM(s->select);

    if (symm) {
        s->workl = IGRAPH_CALLOC(maxncv * (maxncv + 8), igraph_real_t); CHECKMEM(s->workl);
        s->di = 0;
        s->workev = 0;
    } else {
        s->workl = IGRAPH_CALLOC(3 * maxncv * (maxncv + 2), igraph_real_t); CHECKMEM(s->workl);
        s->di = IGRAPH_CALLOC(2 * maxncv, igraph_real_t); CHECKMEM(s->di);
        s->workev = IGRAPH_CALLOC(3 * maxncv, igraph_real_t); CHECKMEM(s->workev);
        IGRAPH_FINALLY_CLEAN(2);
    }

#undef CHECKMEM

    IGRAPH_FINALLY_CLEAN(7);
    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_arpack_storage_destroy
 * \brief Deallocates ARPACK storage.
 *
 * \param s The \ref igraph_arpack_storage_t object for which the
 *    memory will be deallocated.
 *
 * Time complexity: operating system dependent.
 */

void igraph_arpack_storage_destroy(igraph_arpack_storage_t *s) {

    if (s->di) {
        IGRAPH_FREE(s->di);
    }
    if (s->workev) {
        IGRAPH_FREE(s->workev);
    }

    IGRAPH_FREE(s->workl);
    IGRAPH_FREE(s->select);
    IGRAPH_FREE(s->ax);
    IGRAPH_FREE(s->resid);
    IGRAPH_FREE(s->d);
    IGRAPH_FREE(s->workd);
    IGRAPH_FREE(s->v);
}

/**
 * "Solver" for 1x1 eigenvalue problems since ARPACK sometimes blows up with
 * these.
 */
static igraph_error_t igraph_i_arpack_rssolve_1x1(igraph_arpack_function_t *fun, void *extra,
                                       igraph_arpack_options_t* options,
                                       igraph_vector_t* values, igraph_matrix_t* vectors) {
    igraph_real_t a, b;
    int nev = options->nev;

    if (nev <= 0) {
        IGRAPH_ARPACK_ERROR(IGRAPH_ARPACK_NEVNPOS);
    }

    /* Probe the value in the matrix */
    a = 1;
    IGRAPH_CHECK(fun(&b, &a, 1, extra));

    options->nconv = nev;

    if (values != 0) {
        IGRAPH_CHECK(igraph_vector_resize(values, 1));
        VECTOR(*values)[0] = b;
    }

    if (vectors != 0) {
        IGRAPH_CHECK(igraph_matrix_resize(vectors, 1, 1));
        MATRIX(*vectors, 0, 0) = 1;
    }

    return IGRAPH_SUCCESS;
}

/**
 * "Solver" for 1x1 eigenvalue problems since ARPACK sometimes blows up with
 * these.
 */
static igraph_error_t igraph_i_arpack_rnsolve_1x1(igraph_arpack_function_t *fun, void *extra,
                                       igraph_arpack_options_t* options,
                                       igraph_matrix_t* values, igraph_matrix_t* vectors) {
    igraph_real_t a, b;
    int nev = options->nev;

    if (nev <= 0) {
        IGRAPH_ARPACK_ERROR(IGRAPH_ARPACK_NEVNPOS);
    }

    /* Probe the value in the matrix */
    a = 1;
    IGRAPH_CHECK(fun(&b, &a, 1, extra));

    options->nconv = nev;

    if (values != 0) {
        IGRAPH_CHECK(igraph_matrix_resize(values, 1, 2));
        MATRIX(*values, 0, 0) = b; MATRIX(*values, 0, 1) = 0;
    }

    if (vectors != 0) {
        IGRAPH_CHECK(igraph_matrix_resize(vectors, 1, 1));
        MATRIX(*vectors, 0, 0) = 1;
    }

    return IGRAPH_SUCCESS;
}

/* The 2x2 special cases receive the matrix only implicitly, through the
 * matrix-vector product 'fun', just like ARPACK. This function recovers its
 * entries, in row-major order, by multiplying with the unit vectors.
 * It rejects matrices with non-finite entries. */
static igraph_error_t igraph_i_arpack_probe_2x2(igraph_arpack_function_t *fun, void *extra,
                                                igraph_real_t mat[4]) {
    igraph_real_t e1[2] = { 1, 0 }, e2[2] = { 0, 1 }, col[2];

    IGRAPH_CHECK(fun(col, e1, 2, extra));
    mat[0] = col[0]; mat[2] = col[1];
    IGRAPH_CHECK(fun(col, e2, 2, extra));
    mat[1] = col[0]; mat[3] = col[1];

    for (igraph_int_t i = 0; i < 4; i++) {
        if (! isfinite(mat[i])) {
            IGRAPH_ERROR("The matrix of the eigenproblem contains non-finite values.", IGRAPH_EINVAL);
        }
    }

    return IGRAPH_SUCCESS;
}

/* Eigenvalues l1 >= l2 and orthonormal eigenvectors v1, v2 of the symmetric
 * matrix ((a, b), (b, d)), computed with a Jacobi rotation, see Golub and
 * Van Loan, Matrix Computations, 4th edition, Algorithm 8.5.1. */
static void igraph_i_arpack_sym_eigen_2x2(igraph_real_t a, igraph_real_t b, igraph_real_t d,
                                          igraph_real_t *l1, igraph_real_t *l2,
                                          igraph_real_t v1[2], igraph_real_t v2[2]) {
    /* Eigenvectors belonging to a and d after the rotation below. */
    igraph_real_t x[2] = { 1, 0 }, y[2] = { 0, 1 };

    if (b != 0) {
        /* The rotation ((c, s), (-s, c)) with t = s/c diagonalizes the matrix
         * if t^2 + 2 tau t - 1 = 0. We take the root with the smaller magnitude,
         * computed without cancellation, which gives a rotation angle of at
         * most 45 degrees. */
        const igraph_real_t tau = (d - a) / (2 * b);
        const igraph_real_t t = (tau >= 0 ? 1 : -1) / (fabs(tau) + hypot(1, tau));
        const igraph_real_t c = 1 / hypot(1, t), s = t * c;
        x[0] = c; x[1] = -s;
        y[0] = s; y[1] = c;
        a -= t * b;
        d += t * b;
    }

    if (a >= d) {
        *l1 = a; v1[0] = x[0]; v1[1] = x[1];
        *l2 = d; v2[0] = y[0]; v2[1] = y[1];
    } else {
        *l1 = d; v1[0] = y[0]; v1[1] = y[1];
        *l2 = a; v2[0] = x[0]; v2[1] = x[1];
    }
}

/* Unit-length eigenvector v of the matrix mat (row-major) for the real
 * eigenvalue l. Both (b, l - a) and (l - d, c) are orthogonal to a row of
 * mat - l*I, thus they are eigenvectors unless zero. The one with the smaller
 * norm is more affected by cancellation in l - a or l - d, and may even be zero,
 * e.g. for triangular matrices, so we use the one with the larger norm. If both
 * are zero, mat is l times the identity, and we use 'fallback'. */
static void igraph_i_arpack_eigenvector_2x2(const igraph_real_t mat[4], igraph_real_t l,
                                            const igraph_real_t fallback[2], igraph_real_t v[2]) {
    const igraph_real_t a = mat[0], b = mat[1], c = mat[2], d = mat[3];
    const igraph_real_t norm1 = hypot(b, l - a), norm2 = hypot(l - d, c);

    if (norm1 == 0 && norm2 == 0) {
        v[0] = fallback[0]; v[1] = fallback[1];
    } else if (norm1 >= norm2) {
        v[0] = b / norm1; v[1] = (l - a) / norm1;
    } else {
        v[0] = (l - d) / norm2; v[1] = c / norm2;
    }
}

/* Decides whether the real eigenvalues l1 >= l2 must be swapped so that the one
 * selected by 'which' comes first. Also checks that 'which' is valid, therefore
 * it is called even when there is nothing to order. As in the general code
 * path, a 'which' starting with X means LM. BE puts the largest eigenvalue
 * first; note that the general path puts the smallest first when nev = 2. */
static igraph_error_t igraph_i_arpack_order_2x2(const char which[2], igraph_bool_t symmetric,
                                                igraph_real_t l1, igraph_real_t l2,
                                                igraph_bool_t *swap) {
#define WHICH(x, y) (which[0] == x && which[1] == y)
    if (which[0] == 'X' || WHICH('L', 'M')) {
        *swap = fabs(l2) > fabs(l1);
    } else if (WHICH('S', 'M')) {
        *swap = fabs(l2) < fabs(l1);
    } else if (symmetric && (WHICH('L', 'A') || WHICH('B', 'E'))) {
        *swap = false;
    } else if (symmetric && WHICH('S', 'A')) {
        *swap = true;
    } else if (!symmetric && (WHICH('L', 'R') || WHICH('L', 'I') || WHICH('S', 'I'))) {
        *swap = false; /* imaginary parts are all zero */
    } else if (!symmetric && WHICH('S', 'R')) {
        *swap = true;
    } else {
        IGRAPH_ARPACK_ERROR(IGRAPH_ARPACK_WHICHINV);
    }
#undef WHICH
    return IGRAPH_SUCCESS;
}

/**
 * "Solver" for 2x2 nonsymmetric eigenvalue problems since ARPACK sometimes
 * blows up with these.
 */
static igraph_error_t igraph_i_arpack_rnsolve_2x2(igraph_arpack_function_t *fun, void *extra,
                                       igraph_arpack_options_t* options, igraph_matrix_t* values,
                                       igraph_matrix_t* vectors) {
    igraph_real_t mat[4], l1, l2, v1[2], v2[2];
    igraph_bool_t swap;
    int nev = options->nev;

    if (nev <= 0) {
        IGRAPH_ARPACK_ERROR(IGRAPH_ARPACK_NEVNPOS);
    }
    if (nev > 2) {
        nev = 2;
    }

    IGRAPH_CHECK(igraph_i_arpack_probe_2x2(fun, extra, mat));
    const igraph_real_t a = mat[0], b = mat[1], c = mat[2], d = mat[3];
    const igraph_real_t mean = (a + d) / 2, half_diff = (a - d) / 2;

    /* The eigenvalues are mean +- sqrt(disc). Kahan's algorithm, using fma(),
     * computes the discriminant accurately even when the two terms cancel. */
    const igraph_real_t bc = b * c;
    const igraph_real_t disc = fma(half_diff, half_diff, bc) + fma(b, c, -bc);

    if (disc < 0) {
        /* Complex conjugate pair mean +- i*im. Like ARPACK, regardless of
         * 'which', we return the eigenvalue with positive imaginary part,
         * followed by its conjugate when nev = 2, and the real and imaginary
         * parts of its eigenvector (b, lambda - a) in two columns. */
        const igraph_real_t im = sqrt(-disc);
        const igraph_real_t norm = hypot(hypot(b, mean - a), im);

        IGRAPH_CHECK(igraph_i_arpack_order_2x2(options->which, false, 0, 0, &swap)); /* validate 'which' */
        options->nconv = nev;
        if (values) {
            IGRAPH_CHECK(igraph_matrix_resize(values, nev, 2));
            MATRIX(*values, 0, 0) = mean; MATRIX(*values, 0, 1) = im;
            if (nev > 1) {
                MATRIX(*values, 1, 0) = mean; MATRIX(*values, 1, 1) = -im;
            }
        }
        if (vectors) {
            IGRAPH_CHECK(igraph_matrix_resize(vectors, 2, 2));
            MATRIX(*vectors, 0, 0) = b / norm;          MATRIX(*vectors, 0, 1) = 0;
            MATRIX(*vectors, 1, 0) = (mean - a) / norm; MATRIX(*vectors, 1, 1) = im / norm;
        }
        return IGRAPH_SUCCESS;
    }

    const igraph_real_t e1[2] = { 1, 0 }, e2[2] = { 0, 1 };
    if (b == 0 || c == 0) {
        /* Triangular matrix, the eigenvalues are exactly a and d. */
        l1 = fmax(a, d); l2 = fmin(a, d);
    } else {
        l1 = mean + sqrt(disc); l2 = mean - sqrt(disc);
    }
    igraph_i_arpack_eigenvector_2x2(mat, l1, e1, v1);
    igraph_i_arpack_eigenvector_2x2(mat, l2, e2, v2);

    IGRAPH_CHECK(igraph_i_arpack_order_2x2(options->which, false, l1, l2, &swap));
    options->nconv = nev;

    if (values) {
        IGRAPH_CHECK(igraph_matrix_resize(values, nev, 2));
        igraph_matrix_null(values);
        MATRIX(*values, 0, 0) = swap ? l2 : l1;
        if (nev > 1) {
            MATRIX(*values, 1, 0) = swap ? l1 : l2;
        }
    }
    if (vectors) {
        IGRAPH_CHECK(igraph_matrix_resize(vectors, 2, nev));
        for (igraph_int_t i = 0; i < 2; i++) {
            MATRIX(*vectors, i, 0) = swap ? v2[i] : v1[i];
            if (nev > 1) {
                MATRIX(*vectors, i, 1) = swap ? v1[i] : v2[i];
            }
        }
    }

    return IGRAPH_SUCCESS;
}

/**
 * "Solver" for symmetric 2x2 eigenvalue problems since ARPACK sometimes blows
 * up with these.
 */
static igraph_error_t igraph_i_arpack_rssolve_2x2(igraph_arpack_function_t *fun, void *extra,
                                       igraph_arpack_options_t* options, igraph_vector_t* values,
                                       igraph_matrix_t* vectors) {
    igraph_real_t mat[4], l1, l2, v1[2], v2[2];
    igraph_bool_t swap;
    int nev = options->nev;

    if (nev <= 0) {
        IGRAPH_ARPACK_ERROR(IGRAPH_ARPACK_NEVNPOS);
    }
    if (nev > 2) {
        nev = 2;
    }

    IGRAPH_CHECK(igraph_i_arpack_probe_2x2(fun, extra, mat));

    /* The matrix is assumed to be symmetric, and this is not checked, as in
     * ARPACK. We use the average of the two off-diagonal entries to guard
     * against rounding errors in the matrix-vector product. */
    igraph_i_arpack_sym_eigen_2x2(mat[0], (mat[1] + mat[2]) / 2, mat[3], &l1, &l2, v1, v2);

    IGRAPH_CHECK(igraph_i_arpack_order_2x2(options->which, true, l1, l2, &swap));
    options->nconv = nev;

    if (values) {
        IGRAPH_CHECK(igraph_vector_resize(values, nev));
        VECTOR(*values)[0] = swap ? l2 : l1;
        if (nev > 1) {
            VECTOR(*values)[1] = swap ? l1 : l2;
        }
    }
    if (vectors) {
        IGRAPH_CHECK(igraph_matrix_resize(vectors, 2, nev));
        for (igraph_int_t i = 0; i < 2; i++) {
            MATRIX(*vectors, i, 0) = swap ? v2[i] : v1[i];
            if (nev > 1) {
                MATRIX(*vectors, i, 1) = swap ? v1[i] : v2[i];
            }
        }
    }

    return IGRAPH_SUCCESS;
}

static igraph_error_t igraph_arpack_rssort(igraph_vector_t *values, igraph_matrix_t *vectors,
                                           const igraph_arpack_options_t *options,
                                           igraph_real_t *d, const igraph_real_t *v) {

    igraph_vector_t order;
    char sort[2];
    int apply = 1;
    unsigned int n = (unsigned int) options->n;
    int nconv = options->nconv;
    int nev = options->nev;
    unsigned int nans = (unsigned int) (nconv < nev ? nconv : nev);
    unsigned int i;

#define which(a,b) (options->which[0]==a && options->which[1]==b)

    if (which('L', 'A')) {
        sort[0] = 'S'; sort[1] = 'A';
    } else if (which('S', 'A')) {
        sort[0] = 'L'; sort[1] = 'A';
    } else if (which('L', 'M')) {
        sort[0] = 'S'; sort[1] = 'M';
    } else if (which('S', 'M')) {
        sort[0] = 'L'; sort[1] = 'M';
    } else if (which('B', 'E')) {
        sort[0] = 'L'; sort[1] = 'A';
    } else {
        /* None of the above, no sorting. These 'X' values are
         * ignored by ARPACK, but we set them anyway in order to
         * avoid an uninitialized 'sort' which would trigger
         * checkers such as MemorySanitizer. */
        sort[0] = 'X'; sort[1] = 'X';
    }

    IGRAPH_CHECK(igraph_vector_init_range(&order, 0, nconv));
    IGRAPH_FINALLY(igraph_vector_destroy, &order);
#ifdef HAVE_GFORTRAN
    igraphdsortr_(sort, &apply, &nconv, d, VECTOR(order), /*which_len=*/ 2);
#else
    igraphdsortr_(sort, &apply, &nconv, d, VECTOR(order));
#endif

    /* BE is special */
    if (which('B', 'E')) {
        int w = 0, l1 = 0, l2 = nev - 1;
        igraph_vector_t order2, d2;
        IGRAPH_VECTOR_INIT_FINALLY(&order2, nev);
        IGRAPH_VECTOR_INIT_FINALLY(&d2, nev);
        while (l1 <= l2) {
            VECTOR(order2)[w] = VECTOR(order)[l1];
            VECTOR(d2)[w] = d[l1];
            w++; l1++;
            if (l1 <= l2) {
                VECTOR(order2)[w] = VECTOR(order)[l2];
                VECTOR(d2)[w] = d[l2];
                w++; l2--;
            }
        }
        IGRAPH_CHECK(igraph_vector_update(&order, &order2));
        igraph_vector_copy_to(&d2, d);
        igraph_vector_destroy(&order2);
        igraph_vector_destroy(&d2);
        IGRAPH_FINALLY_CLEAN(2);
    }

#undef which

    /* Copy values */
    if (values) {
        IGRAPH_CHECK(igraph_vector_resize(values, nans));
        memcpy(VECTOR(*values), d, sizeof(igraph_real_t) * nans);
    }

    /* Reorder vectors */
    if (vectors) {
        IGRAPH_CHECK(igraph_matrix_resize(vectors, n, nans));
        for (i = 0; i < nans; i++) {
            unsigned int idx = (unsigned int) VECTOR(order)[i];
            const igraph_real_t *ptr = v + n * idx;
            memcpy(&MATRIX(*vectors, 0, i), ptr, sizeof(igraph_real_t) * n);
        }
    }

    igraph_vector_destroy(&order);
    IGRAPH_FINALLY_CLEAN(1);

    return IGRAPH_SUCCESS;
}

static igraph_error_t igraph_arpack_rnsort(igraph_matrix_t *values, igraph_matrix_t *vectors,
                                           const igraph_arpack_options_t *options,
                                           igraph_real_t *dr, igraph_real_t *di,
                                           igraph_real_t *v) {

    igraph_vector_t order;
    char sort[2];
    int apply = 1;
    unsigned int n = (unsigned int) options->n;
    int nconv = options->nconv;
    int nev = options->nev;
    unsigned int nans = (unsigned int) (nconv < nev ? nconv : nev);
    unsigned int i;

#define which(a,b) (options->which[0]==a && options->which[1]==b)

    if (which('L', 'M')) {
        sort[0] = 'S'; sort[1] = 'M';
    } else if (which('S', 'M')) {
        sort[0] = 'L'; sort[1] = 'M';
    } else if (which('L', 'R')) {
        sort[0] = 'S'; sort[1] = 'R';
    } else if (which('S', 'R')) {
        sort[0] = 'L'; sort[1] = 'R';
    } else if (which('L', 'I')) {
        sort[0] = 'S'; sort[1] = 'I';
    } else if (which('S', 'I')) {
        sort[0] = 'L'; sort[1] = 'I';
    } else {
        /* None of the above, no sorting. These 'X' values are
         * ignored by ARPACK, but we set them anyway in order to
         * avoid an uninitialized 'sort' which would trigger
         * checkers such as MemorySanitizer. */
        sort[0] = 'X'; sort[1] = 'X';
    }

#undef which

    IGRAPH_CHECK(igraph_vector_init_range(&order, 0, nconv));
    IGRAPH_FINALLY(igraph_vector_destroy, &order);
#ifdef HAVE_GFORTRAN
    igraphdsortc_(sort, &apply, &nconv, dr, di, VECTOR(order), /*which_len=*/ 2);
#else
    igraphdsortc_(sort, &apply, &nconv, dr, di, VECTOR(order));
#endif

    if (values) {
        IGRAPH_CHECK(igraph_matrix_resize(values, nans, 2));
        memcpy(&MATRIX(*values, 0, 0), dr, sizeof(igraph_real_t) * nans);
        memcpy(&MATRIX(*values, 0, 1), di, sizeof(igraph_real_t) * nans);
    }

    if (vectors) {
        int nc = 0, nr = 0, ncol, vx = 0;
        for (i = 0; i < nans; i++) {
            if (di[i] == 0) {
                nr++;
            } else {
                nc++;
            }
        }
        ncol = (nc / 2) * 2 + (nc % 2) * 2 + nr;
        IGRAPH_CHECK(igraph_matrix_resize(vectors, n, ncol));

        for (i = 0; i < nans; i++) {
            unsigned int idx;

            idx = (unsigned int) VECTOR(order)[i];

            if (di[i] == 0) {
                /* real eigenvalue, single eigenvector */
                memcpy(&MATRIX(*vectors, 0, vx), v + n * idx, sizeof(igraph_real_t) * n);
                vx++;
            } else if (di[i] > 0) {
                /* complex eigenvalue, positive imaginary part encountered first.
                 * ARPACK stores its eigenvector directly in two consecutive columns.
                 * The complex conjugate pair of the eigenvalue (if any) will be in
                 * the next column and we will skip it because we advance 'i' below */
                memcpy(&MATRIX(*vectors, 0, vx), v + n * idx, sizeof(igraph_real_t) * 2 * n);
                vx += 2;
                i++;
            } else {
                /* complex eigenvalue, negative imaginary part encountered first.
                     * The positive one will be the next one, but we need to copy the
                     * eigenvector corresponding to the eigenvalue with the positive
                     * imaginary part. */
                idx = (unsigned int) VECTOR(order)[i + 1];
                memcpy(&MATRIX(*vectors, 0, vx), v + n * idx, sizeof(igraph_real_t) * 2 * n);
                vx += 2;
                i++;
            }
        }
    }

    igraph_vector_destroy(&order);
    IGRAPH_FINALLY_CLEAN(1);

    if (values) {
        /* Strive to include complex conjugate eigenvalue pairs in a way that the
         * positive imaginary part comes first */
        for (i = 0; i < nans; i++) {
            if (MATRIX(*values, i, 1) == 0) {
                /* Real eigenvalue, nothing to do */
            } else if (MATRIX(*values, i, 1) < 0) {
                /* Negative imaginary part came first; negate the imaginary part for
                 * this eigenvalue and the next one (which is the complex conjugate
                 * pair), and skip it */
                MATRIX(*values, i, 1) *= -1;
                i++;
                if (i < nans) {
                    MATRIX(*values, i, 1) *= -1;
                }
            } else {
                /* Positive imaginary part; skip the next eigenvalue, which is the
                 * complex conjugate pair */
                i++;
            }
        }
    }

    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_i_arpack_auto_ncv
 * \brief Chooses the value of \c ncv in an \c igraph_arpack_options_t.
 *
 * The default is ncv = min(n, max(2 nev + 1, 20)), the same as in SciPy,
 * Arpack.jl and RSpectra.
 *
 * For symmetric problems, this default is used as is. Using ncv < n on small
 * matrices made the symmetric solver fail with "No shifts could be applied"
 * when the largest eigenvalue was repeated. For example, a perfect matching
 * on 6 vertices with ncv = 5: the Lanczos tridiagonal matrix splits, and the
 * Ritz estimate of the wanted eigenvalue stays just above the tolerance.
 * With ncv = n, this failure was not observed in testing. The Krylov space
 * generated by a single starting vector has at most as many dimensions as
 * there are distinct eigenvalues (two for the matching), but ARPACK extends
 * the basis with random orthogonal vectors when the Lanczos process breaks
 * down. Once the basis spans the whole space, the residual is zero in exact
 * arithmetic.
 *
 * For non-symmetric problems, ncv is additionally capped at
 * min(n/2 + 2, n - 1), as long as this is at least 2 nev + 1. The cap was
 * originally found empirically using the eigen_stress.c test. It is kept
 * because in tests on small graphs, ncv = n did not help the non-symmetric
 * solver, and made two problems more frequent:
 *
 * - With the vendored ARPACK, dnaupd failed more often with info = -8 (Schur
 *   form computation failed) in directed PageRank. This was not observed with
 *   arpack-ng 3.9.1.
 * - Where PageRank is not unique (damping 1 and several closed components,
 *   e.g. "A <--> C, D <--> E, B" with weights), the result had mixed signs
 *   more often, with both the vendored ARPACK and arpack-ng 3.9.1.
 *
 * If the caller provided storage, ncv is also capped at storage->maxncv, as
 * long as this still leaves a valid ncv (more than nev for symmetric problems,
 * at least nev + 2 for non-symmetric ones). Otherwise the solver reports that
 * the storage is too small.
 *
 * TODO: Review the non-symmetric cap once the vendored ARPACK is replaced by
 * ARNAUD, the C rewrite of ARPACK used by SciPy. It may then be possible to
 * use the same rule for both cases.
 */
static void igraph_i_arpack_auto_ncv(igraph_arpack_options_t* options, igraph_bool_t symmetric,
                                     const igraph_arpack_storage_t *storage) {
    const int min_ncv = options->nev * 2 + 1;

    /* Use twice the number of desired eigenvectors plus one by default,
     * but use at least 20 Lanczos vectors... */
    options->ncv = min_ncv;
    if (options->ncv < 20) {
        options->ncv = 20;
    }
    /* ...in the non-symmetric case, keep it no more than min(n/2 + 2, n - 1),
     * see above... */
    if (!symmetric) {
        if (options->ncv > options->n / 2 + 2) {
            options->ncv = options->n / 2 + 2;
        }
        if (options->ncv > options->n - 1) {
            options->ncv = options->n - 1;
        }
        /* ...but we need at least min_ncv... */
        if (options->ncv < min_ncv) {
            options->ncv = min_ncv;
        }
    }
    /* ...and at most n... */
    if (options->ncv > options->n) {
        options->ncv = options->n;
    }
    /* ...and at most what the caller's storage can hold, if that is enough. */
    if (storage && options->ncv > storage->maxncv &&
        storage->maxncv >= options->nev + (symmetric ? 1 : 2)) {
        options->ncv = storage->maxncv;
    }
}

/**
 * \function igraph_i_arpack_report_no_convergence
 * \brief Prints a warning that informs the user that the ARPACK solver
 *        did not converge.
 */
static void igraph_i_arpack_report_no_convergence(const igraph_arpack_options_t* options) {
    char buf[1024];
    snprintf(buf, sizeof(buf), "ARPACK solver failed to converge (%d iterations, "
             "%d/%d eigenvectors converged)", options->iparam[2],
             options->iparam[4], options->nev);
    IGRAPH_WARNING(buf);
}

/**
 * \function igraph_arpack_rssolve
 * \brief ARPACK solver for symmetric matrices.
 *
 * This is the ARPACK solver for symmetric matrices. Please use
 * \ref igraph_arpack_rnsolve() for non-symmetric matrices.
 * \param fun Pointer to an \ref igraph_arpack_function_t object,
 *     the function that performs the matrix-vector multiplication.
 * \param extra An extra argument to be passed to \c fun.
 * \param options An \ref igraph_arpack_options_t object.
 * \param storage An \ref igraph_arpack_storage_t object, or a null
 *     pointer. In the latter case memory allocation and deallocation
 *     is performed automatically. Either this or the \p vectors argument
 *     must be non-null if the ARPACK iteration is started from a
 *     given starting vector. If both are given \p vectors takes
 *     precedence.
 * \param values If not a null pointer, then it should be a pointer to an
 *     initialized vector. The eigenvalues will be stored here. The
 *     vector will be resized as needed.
 * \param vectors If not a null pointer, then it must be a pointer to
 *     an initialized matrix. The eigenvectors will be stored in the
 *     columns of the matrix. The matrix will be resized as needed.
 *     Either this or the \p storage argument must be non-null if the
 *     ARPACK iteration is started from a given starting vector. If
 *     both are given \p vectors takes precedence.
 * \return Error code.
 *
 * Time complexity: depends on the matrix-vector
 * multiplication. Usually a small number of iterations is enough, so
 * if the matrix is sparse and the matrix-vector multiplication can be
 * done in O(n) time (the number of vertices), then the eigenvalues
 * are found in O(n) time as well.
 */

igraph_error_t igraph_arpack_rssolve(igraph_arpack_function_t *fun, void *extra,
                          igraph_arpack_options_t *options,
                          igraph_arpack_storage_t *storage,
                          igraph_vector_t *values, igraph_matrix_t *vectors) {

    igraph_real_t *v, *workl, *workd, *d, *resid, *ax;
    igraph_bool_t free_them = false;
    int *select, i;

    int ido = 0;
    igraph_int_t lworkl;
    int rvec = vectors || storage ? 1 : 0; /* calculate eigenvectors? */
    char *all = "A";

    int origldv = options->ldv, origlworkl = options->lworkl,
        orignev = options->nev, origncv = options->ncv;
    igraph_real_t origtol = options->tol;
    char origwhich[2];

    origwhich[0] = options->which[0];
    origwhich[1] = options->which[1];

    /* Special case for 1x1 and 2x2 matrices in mode 1 */
    if (options->mode == 1 && options->n == 1) {
        return igraph_i_arpack_rssolve_1x1(fun, extra, options, values, vectors);
    } else if (options->mode == 1 && options->n == 2) {
        return igraph_i_arpack_rssolve_2x2(fun, extra, options, values, vectors);
    }

    /* Brush up options if needed */
    if (options->ldv == 0) {
        options->ldv = options->n;
    }
    if (options->ncv == 0) {
        igraph_i_arpack_auto_ncv(options, /* symmetric = */ true, storage);
    }
    IGRAPH_CHECK(igraph_i_arpack_check_sizes(options->n, options->ldv, options->ncv,
                                             /* symmetric = */ true, &lworkl));
    if (options->lworkl == 0) {
        options->lworkl = (int) lworkl;
    }
    if (options->which[0] == 'X') {
        options->which[0] = 'L';
        options->which[1] = 'M';
    }

    if (storage) {
        /* Storage provided */
        if (storage->maxn < options->n) {
            IGRAPH_ERROR("Not enough storage for ARPACK (`n')", IGRAPH_EINVAL);
        }
        if (storage->maxncv < options->ncv) {
            IGRAPH_ERROR("Not enough storage for ARPACK (`ncv')", IGRAPH_EINVAL);
        }
        if (storage->maxldv < options->ldv) {
            IGRAPH_ERROR("Not enough storage for ARPACK (`ldv')", IGRAPH_EINVAL);
        }

        v      = storage->v;
        workl  = storage->workl;
        workd  = storage->workd;
        d      = storage->d;
        resid  = storage->resid;
        ax     = storage->ax;
        select = storage->select;

    } else {
        /* Storage not provided */
        free_them = true;

#define CHECKMEM(x) \
    if (!x) { \
        IGRAPH_ERROR("Cannot allocate memory for ARPACK", IGRAPH_ENOMEM); /* LCOV_EXCL_LINE */ \
    } \
    IGRAPH_FINALLY(igraph_free, x);

        v = IGRAPH_CALLOC(options->ldv * options->ncv, igraph_real_t); CHECKMEM(v);
        workl = IGRAPH_CALLOC(options->lworkl, igraph_real_t); CHECKMEM(workl);
        workd = IGRAPH_CALLOC(3 * options->n, igraph_real_t); CHECKMEM(workd);
        d = IGRAPH_CALLOC(2 * options->ncv, igraph_real_t); CHECKMEM(d);
        resid = IGRAPH_CALLOC(options->n, igraph_real_t); CHECKMEM(resid);
        ax = IGRAPH_CALLOC(options->n, igraph_real_t); CHECKMEM(ax);
        select = IGRAPH_CALLOC(options->ncv, int); CHECKMEM(select);

#undef CHECKMEM

    }

    /* Set final bits */
    options->bmat[0] = 'I';
    options->iparam[0] = options->ishift;
    options->iparam[1] = 0;   // not referenced
    options->iparam[2] = options->mxiter;
    options->iparam[3] = 1;   // currently dsaupd() works only for nb=1
    options->iparam[4] = 0;
    options->iparam[5] = 0;   // not referenced
    options->iparam[6] = options->mode;
    options->iparam[7] = 0;   // return value
    options->iparam[8] = 0;   // return value
    options->iparam[9] = 0;   // return value
    options->iparam[10] = 0;  // return value
    options->info = 1;  // always use a provided starting vector
    if (options->start) {
        // user provided the starting vector so we just use that
        if (!storage && !vectors) {
            IGRAPH_ERROR("Starting vector not given", IGRAPH_EINVAL);
        }
        if (vectors && (igraph_matrix_nrow(vectors) != options->n ||
                        igraph_matrix_ncol(vectors) < 1)) {
            IGRAPH_ERROR("Invalid starting vector size", IGRAPH_EINVAL);
        }
        if (vectors) {
            for (i = 0; i < options->n; i++) {
                resid[i] = MATRIX(*vectors, i, 0);
            }
        }
    } else {
        // we need to generate a random vector on our own; let's not rely on
        // ARPACK to do so because we want to use our own RNG
        for (i = 0; i < options->n; i++) {
            resid[i] = RNG_UNIF(-1, 1);
        }
    }

    /* Ok, we have everything */
    while (1) {
        igraph_real_t *from, *to;

        IGRAPH_ALLOW_INTERRUPTION();

#ifdef HAVE_GFORTRAN
        igraphdsaupd_(&ido, options->bmat, &options->n, options->which,
                      &options->nev, &options->tol,
                      resid, &options->ncv, v, &options->ldv,
                      options->iparam, options->ipntr,
                      workd, workl, &options->lworkl, &options->info,
                      /*bmat_len=*/ 1, /*which_len=*/ 2);
#else
        igraphdsaupd_(&ido, options->bmat, &options->n, options->which,
                      &options->nev, &options->tol,
                      resid, &options->ncv, v, &options->ldv,
                      options->iparam, options->ipntr,
                      workd, workl, &options->lworkl, &options->info);
#endif
        /* When there is a non-zero error code in options->info, we expect that
         * ARPACK requests a termination of the iteration by setting ido=99. */
        IGRAPH_ASSERT(ido == 99 || options->info == 0);

        if (ido == -1 || ido == 1) {
            from = workd + options->ipntr[0] - 1;
            to = workd + options->ipntr[1] - 1;
            IGRAPH_CHECK(fun(to, from, options->n, extra));
        } else if (ido == 2) {
            from = workd + options->ipntr[0] - 1;
            to = workd + options->ipntr[1] - 1;
            memcpy(to, from, sizeof(igraph_real_t) * options->n);
        } else if (ido == 99) {
            break;
        } else {
            IGRAPH_ERRORF("Unexpected IDO value %d when running ARPACK.", IGRAPH_FAILURE, ido);
        }
    }

    if (options->info == 1) {
        igraph_i_arpack_report_no_convergence(options);
    }
    if (options->info != 0) {
        IGRAPH_ARPACK_ERROR(igraph_i_arpack_err_dsaupd(options->info));
    }

    options->ierr = 0;
#ifdef HAVE_GFORTRAN
    igraphdseupd_(&rvec, all, select, d, v, &options->ldv,
                  &options->sigma, options->bmat, &options->n,
                  options->which, &options->nev, &options->tol,
                  resid, &options->ncv, v, &options->ldv, options->iparam,
                  options->ipntr, workd, workl, &options->lworkl,
                  &options->ierr, /*howmny_len=*/ 1, /*bmat_len=*/ 1,
                  /*which_len=*/ 2);
#else
    igraphdseupd_(&rvec, all, select, d, v, &options->ldv,
                  &options->sigma, options->bmat, &options->n,
                  options->which, &options->nev, &options->tol,
                  resid, &options->ncv, v, &options->ldv, options->iparam,
                  options->ipntr, workd, workl, &options->lworkl,
                  &options->ierr);
#endif

    if (options->ierr != 0) {
        IGRAPH_ARPACK_ERROR(igraph_i_arpack_err_dseupd(options->ierr));
    }

    /* Save the result */

    options->noiter = options->iparam[2];
    options->nconv = options->iparam[4];
    options->numop = options->iparam[8];
    options->numopb = options->iparam[9];
    options->numreo = options->iparam[10];

    if (options->nconv < options->nev) {
        IGRAPH_WARNING("Not enough eigenvalues/vectors in symmetric ARPACK "
                       "solver");
    }

    if (values || vectors) {
        IGRAPH_CHECK(igraph_arpack_rssort(values, vectors, options, d, v));
    }

    options->ldv = origldv;
    options->ncv = origncv;
    options->lworkl = origlworkl;
    options->which[0] = origwhich[0]; options->which[1] = origwhich[1];
    options->tol = origtol;
    options->nev = orignev;

    /* Clean up if needed */
    if (free_them) {
        IGRAPH_FREE(select);
        IGRAPH_FREE(ax);
        IGRAPH_FREE(resid);
        IGRAPH_FREE(d);
        IGRAPH_FREE(workd);
        IGRAPH_FREE(workl);
        IGRAPH_FREE(v);
        IGRAPH_FINALLY_CLEAN(7);
    }
    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_arpack_rnsolve
 * \brief ARPACK solver for non-symmetric matrices.
 *
 * Please always consider calling \ref igraph_arpack_rssolve() if your
 * matrix is symmetric; it is much faster.
 * \ref igraph_arpack_rnsolve() for non-symmetric matrices.
 * </para><para>
 * Note that ARPACK is not called for 2x2 matrices as an exact algebraic
 * solution exists in these cases.
 *
 * \param fun Pointer to an \ref igraph_arpack_function_t object,
 *     the function that performs the matrix-vector multiplication.
 * \param extra An extra argument to be passed to \c fun.
 * \param options An \ref igraph_arpack_options_t object.
 * \param storage An \ref igraph_arpack_storage_t object, or a null
 *     pointer. In the latter case memory allocation and deallocation
 *     is performed automatically.
 * \param values If not a null pointer, then it should be a pointer to an
 *     initialized matrix. The (possibly complex) eigenvalues will be
 *     stored here. The matrix will have two columns, the first column
 *     contains the real, the second the imaginary parts of the
 *     eigenvalues.
 *     The matrix will be resized as needed.
 * \param vectors If not a null pointer, then it must be a pointer to
 *     an initialized matrix. The eigenvectors will be stored in the
 *     columns of the matrix. The matrix will be resized as needed.
 *     Note that real eigenvalues will have real eigenvectors in a single
 *     column in this matrix; however, complex eigenvalues come in conjugate
 *     pairs and the result matrix will store the eigenvector corresponding to
 *     the eigenvalue with \em positive imaginary part only. Since in this case
 *     the eigenvector is also complex, it will occupy \em two columns in the
 *     eigenvector matrix (the real and the imaginary parts, in this order).
 *     Caveat: if the eigenvalue vector returns only the eigenvalue with the
 *     \em negative imaginary part for a complex conjugate eigenvalue pair, the
 *     result vector will \em still store the eigenvector corresponding to the
 *     eigenvalue with the positive imaginary part (since this is how ARPACK
 *     works).
 * \return Error code.
 *
 * Time complexity: depends on the matrix-vector
 * multiplication. Usually a small number of iterations is enough, so
 * if the matrix is sparse and the matrix-vector multiplication can be
 * done in O(n) time (the number of vertices), then the eigenvalues
 * are found in O(n) time as well.
 */

igraph_error_t igraph_arpack_rnsolve(igraph_arpack_function_t *fun, void *extra,
                          igraph_arpack_options_t *options,
                          igraph_arpack_storage_t *storage,
                          igraph_matrix_t *values, igraph_matrix_t *vectors) {

    igraph_real_t *v, *workl, *workd, *dr, *di, *resid, *workev;
    igraph_bool_t free_them = false;
    int *select, i;

    int ido = 0;
    igraph_int_t lworkl;
    int rvec = vectors || storage ? 1 : 0;
    char *all = "A";

    int origldv = options->ldv, origlworkl = options->lworkl,
        orignev = options->nev, origncv = options->ncv;
    igraph_real_t origtol = options->tol;
    int d_size;
    char origwhich[2];

    origwhich[0] = options->which[0];
    origwhich[1] = options->which[1];

    /* Special case for 1x1 and 2x2 matrices in mode 1 */
    if (options->mode == 1 && options->n == 1) {
        return igraph_i_arpack_rnsolve_1x1(fun, extra, options, values, vectors);
    } else if (options->mode == 1 && options->n == 2) {
        return igraph_i_arpack_rnsolve_2x2(fun, extra, options, values, vectors);
    }

    /* Brush up options if needed */
    if (options->ldv == 0) {
        options->ldv = options->n;
    }
    if (options->ncv == 0) {
        igraph_i_arpack_auto_ncv(options, /* symmetric = */ false, storage);
    }
    IGRAPH_CHECK(igraph_i_arpack_check_sizes(options->n, options->ldv, options->ncv,
                                             /* symmetric = */ false, &lworkl));
    if (options->lworkl == 0) {
        options->lworkl = (int) lworkl;
    }
    if (options->which[0] == 'X') {
        options->which[0] = 'L';
        options->which[1] = 'M';
    }

    if (storage) {
        /* Storage provided */
        if (storage->maxn < options->n) {
            IGRAPH_ERROR("Not enough storage for ARPACK (`n')", IGRAPH_EINVAL);
        }
        if (storage->maxncv < options->ncv) {
            IGRAPH_ERROR("Not enough storage for ARPACK (`ncv')", IGRAPH_EINVAL);
        }
        if (storage->maxldv < options->ldv) {
            IGRAPH_ERROR("Not enough storage for ARPACK (`ldv')", IGRAPH_EINVAL);
        }

        v      = storage->v;
        workl  = storage->workl;
        workd  = storage->workd;
        workev = storage->workev;
        dr     = storage->d;
        di     = storage->di;
        d_size = options->n;
        resid  = storage->resid;
        select = storage->select;

    } else {
        /* Storage not provided */
        free_them = true;

#define CHECKMEM(x) \
    if (!x) { \
        IGRAPH_ERROR("Cannot allocate memory for ARPACK", IGRAPH_ENOMEM); /* LCOV_EXCL_LINE */ \
    } \
    IGRAPH_FINALLY(igraph_free, x);

        v = IGRAPH_CALLOC(options->n * options->ncv, igraph_real_t); CHECKMEM(v);
        workl = IGRAPH_CALLOC(options->lworkl, igraph_real_t); CHECKMEM(workl);
        workd = IGRAPH_CALLOC(3 * options->n, igraph_real_t); CHECKMEM(workd);
        d_size = 2 * options->nev + 1 > options->ncv ? 2 * options->nev + 1 : options->ncv;
        dr = IGRAPH_CALLOC(d_size, igraph_real_t); CHECKMEM(dr);
        di = IGRAPH_CALLOC(d_size, igraph_real_t); CHECKMEM(di);
        resid = IGRAPH_CALLOC(options->n, igraph_real_t); CHECKMEM(resid);
        select = IGRAPH_CALLOC(options->ncv, int); CHECKMEM(select);
        workev = IGRAPH_CALLOC(3 * options->ncv, igraph_real_t); CHECKMEM(workev);

#undef CHECKMEM

    }

    /* Set final bits */
    options->bmat[0] = 'I';
    options->iparam[0] = options->ishift;
    options->iparam[1] = 0;   // not referenced
    options->iparam[2] = options->mxiter;
    options->iparam[3] = 1;   // currently dnaupd() works only for nb=1
    options->iparam[4] = 0;
    options->iparam[5] = 0;   // not referenced
    options->iparam[6] = options->mode;
    options->iparam[7] = 0;   // return value
    options->iparam[8] = 0;   // return value
    options->iparam[9] = 0;   // return value
    options->iparam[10] = 0;  // return value
    options->info = 1;  // always use a provided starting vector
    if (options->start) {
        if (!storage && !vectors) {
            IGRAPH_ERROR("Starting vector not given", IGRAPH_EINVAL);
        }
        if (vectors && (igraph_matrix_nrow(vectors) != options->n ||
                        igraph_matrix_ncol(vectors) != 1)) {
            IGRAPH_ERROR("Invalid starting vector size", IGRAPH_EINVAL);
        }
        if (vectors) {
            for (i = 0; i < options->n; i++) {
                resid[i] = MATRIX(*vectors, i, 0);
            }
        }
    } else {
        // we need to generate a random vector on our own; let's not rely on
        // ARPACK to do so because we want to use our own RNG
        for (i = 0; i < options->n; i++) {
            resid[i] = RNG_UNIF(-1, 1);
        }
    }

    /* Ok, we have everything */
    while (1) {
        igraph_real_t *from, *to;

        IGRAPH_ALLOW_INTERRUPTION();

#ifdef HAVE_GFORTRAN
        igraphdnaupd_(&ido, options->bmat, &options->n, options->which,
                      &options->nev, &options->tol,
                      resid, &options->ncv, v, &options->ldv,
                      options->iparam, options->ipntr,
                      workd, workl, &options->lworkl, &options->info,
                      /*bmat_len=*/ 1, /*which_len=*/ 2);
#else
        igraphdnaupd_(&ido, options->bmat, &options->n, options->which,
                      &options->nev, &options->tol,
                      resid, &options->ncv, v, &options->ldv,
                      options->iparam, options->ipntr,
                      workd, workl, &options->lworkl, &options->info);
#endif
        /* When there is a non-zero error code in options->info, we expect that
         * ARPACK requests a termination of the iteration by setting ido=99. */
        IGRAPH_ASSERT(ido == 99 || options->info == 0);

        if (ido == -1 || ido == 1) {
            from = workd + options->ipntr[0] - 1;
            to = workd + options->ipntr[1] - 1;
            IGRAPH_CHECK(fun(to, from, options->n, extra));
        } else if (ido == 2) {
            from = workd + options->ipntr[0] - 1;
            to = workd + options->ipntr[1] - 1;
            memcpy(to, from, sizeof(igraph_real_t) * options->n);
        } else if (ido == 4) {
            /* same as ido == 1 but the arguments are at different places */
            from = workd + options->ipntr[0] - 1;
            to = workd + options->ipntr[2] - 1;
            IGRAPH_CHECK(fun(to, from, options->n, extra));
        } else if (ido == 99) {
            break;
        } else {
            IGRAPH_ERRORF("Unexpected IDO value %d when running ARPACK.", IGRAPH_FAILURE, ido);
        }
    }

    if (options->info == 1) {
        igraph_i_arpack_report_no_convergence(options);
    }
    if (options->info != 0 && options->info != -9999) {
        IGRAPH_ARPACK_ERROR(igraph_i_arpack_err_dnaupd(options->info));
    }

    options->ierr = 0;
#ifdef HAVE_GFORTRAN
    igraphdneupd_(&rvec, all, select, dr, di, v, &options->ldv,
                  &options->sigma, &options->sigmai, workev, options->bmat,
                  &options->n, options->which, &options->nev, &options->tol,
                  resid, &options->ncv, v, &options->ldv, options->iparam,
                  options->ipntr, workd, workl, &options->lworkl,
                  &options->ierr, /*howmny_len=*/ 1, /*bmat_len=*/ 1,
                  /*which_len=*/ 2);
#else
    igraphdneupd_(&rvec, all, select, dr, di, v, &options->ldv,
                  &options->sigma, &options->sigmai, workev, options->bmat,
                  &options->n, options->which, &options->nev, &options->tol,
                  resid, &options->ncv, v, &options->ldv, options->iparam,
                  options->ipntr, workd, workl, &options->lworkl,
                  &options->ierr);
#endif

    if (options->ierr != 0) {
        IGRAPH_ARPACK_ERROR(igraph_i_arpack_err_dneupd(options->ierr));
    }

    /* Save the result */

    options->noiter = options->iparam[2];
    options->nconv = options->iparam[4];
    options->numop = options->iparam[8];
    options->numopb = options->iparam[9];
    options->numreo = options->iparam[10];

    if (options->nconv < options->nev) {
        IGRAPH_WARNING("Not enough eigenvalues/vectors in ARPACK "
                       "solver");
    }

    /* ARPACK might modify stuff in 'options' so reset everything that could
     * potentially get modified */
    options->ldv = origldv;
    options->ncv = origncv;
    options->lworkl = origlworkl;
    options->which[0] = origwhich[0]; options->which[1] = origwhich[1];
    options->tol = origtol;
    options->nev = orignev;

    if (values || vectors) {
        IGRAPH_CHECK(igraph_arpack_rnsort(values, vectors, options,
                                          dr, di, v));
    }

    /* Clean up if needed */
    if (free_them) {
        IGRAPH_FREE(workev);
        IGRAPH_FREE(select);
        IGRAPH_FREE(resid);
        IGRAPH_FREE(di);
        IGRAPH_FREE(dr);
        IGRAPH_FREE(workd);
        IGRAPH_FREE(workl);
        IGRAPH_FREE(v);
        IGRAPH_FINALLY_CLEAN(8);
    }
    return IGRAPH_SUCCESS;
}

/**
 * \function igraph_arpack_unpack_complex
 * \brief Makes the result of the non-symmetric ARPACK solver more readable.
 *
 * This function works on the output of \ref igraph_arpack_rnsolve and
 * brushes it up a bit: it only keeps \p nev eigenvalues/vectors and
 * every eigenvector is stored in two columns of the \p vectors
 * matrix.
 *
 * </para><para>
 * The output of the non-symmetric ARPACK solver is somewhat hard to
 * parse, as real eigenvectors occupy only one column in the matrix,
 * and the complex conjugate eigenvectors are not stored at all
 * (usually). The other problem is that the solver might return more
 * eigenvalues than requested. The common use of this function is to
 * call it directly after \ref igraph_arpack_rnsolve with its \p
 * vectors and \p values arguments and \c options->nev as \p nev.
 * This will add the vectors for eigenvalues with a negative imaginary
 * part and return all vectors as two columns, containing the real and imaginary parts.
 * \param vectors The eigenvector matrix, as returned by \ref
 *   igraph_arpack_rnsolve. It will be resized, typically it will be
 *   larger.
 * \param values The eigenvalue matrix, as returned by \ref
 *   igraph_arpack_rnsolve. It will be resized, typically extra,
 *   unneeded rows (=eigenvalues) will be removed.
 * \param nev The number of eigenvalues/vectors to keep. Can be less
 *   than or equal to the number originally requested from ARPACK.
 * \return Error code.
 *
 * Time complexity: linear in the number of elements in the \p vectors
 * matrix.
 */

igraph_error_t igraph_arpack_unpack_complex(igraph_matrix_t *vectors, igraph_matrix_t *values,
                                 igraph_int_t nev) {

    igraph_int_t nodes = igraph_matrix_nrow(vectors);
    igraph_int_t no_evs = igraph_matrix_nrow(values);
    igraph_int_t i, j;
    igraph_int_t new_vector_pos, vector_pos;
    igraph_matrix_t new_vectors;

    /* Error checks */
    if (nev < 0) {
        IGRAPH_ERROR("`nev' cannot be negative.", IGRAPH_EINVAL);
    }
    if (nev > no_evs) {
        IGRAPH_ERROR("`nev' too large, we don't have that many in `values'.",
                     IGRAPH_EINVAL);
    }

    for (i = no_evs -1; i >= nev; i--) {
        IGRAPH_CHECK(igraph_matrix_remove_row(values, i));
    }

    IGRAPH_CHECK(igraph_matrix_init(&new_vectors, nodes, nev * 2));
    IGRAPH_FINALLY(igraph_matrix_destroy, &new_vectors);

    const igraph_int_t vector_count = igraph_matrix_ncol(vectors);
    new_vector_pos = 0;
    vector_pos = 0;
    for (i = 0; i < nev && vector_pos < vector_count; i++) {
        if (MATRIX(*values, i, 1) == 0) {
            /* Real eigenvalue */
            for (j = 0; j < nodes; j++) {
                MATRIX(new_vectors, j, new_vector_pos) = MATRIX(*vectors, j, vector_pos);
            }
            new_vector_pos += 2;
            vector_pos += 1;
        } else {
            /* complex eigenvalue */
            for (j = 0; j < nodes; j++) {
                MATRIX(new_vectors, j, new_vector_pos) = MATRIX(*vectors, j, vector_pos);
                MATRIX(new_vectors, j, new_vector_pos + 1) = MATRIX(*vectors, j, vector_pos + 1);
            }

            /* handle the conjugate */

            /* first check if the conjugate eigenvalue is there */
            i++;
            if (i >= nev) {
                break;
            }

            if (MATRIX(*values, i, 1) != -MATRIX(*values, i-1, 1)) {
                IGRAPH_ERROR("Complex eigenvalue not followed by its conjugate.", IGRAPH_EINVAL);
            }

            /* then copy and negate */
            for (j = 0; j < nodes; j++) {
                MATRIX(new_vectors, j, new_vector_pos + 2) = MATRIX(*vectors, j, vector_pos);
                MATRIX(new_vectors, j, new_vector_pos + 3) = -MATRIX(*vectors, j, vector_pos + 1);
            }
            new_vector_pos += 4;
            vector_pos += 2;
        }
    }
    igraph_matrix_destroy(vectors);
    IGRAPH_CHECK(igraph_matrix_init_copy(vectors, &new_vectors));
    igraph_matrix_destroy(&new_vectors);
    IGRAPH_FINALLY_CLEAN(1);

    return IGRAPH_SUCCESS;
}

/* ************************************************************************* */

/* Helper functions to map ARPACK error codes to \c igraph_arpack_error_t    */

static igraph_arpack_error_t igraph_i_arpack_err_dsaupd(int error) {
    switch (error) {
    case  0:      return IGRAPH_ARPACK_NO_ERROR;
    case  1:      return IGRAPH_ARPACK_MAXIT;
    case  3:      return IGRAPH_ARPACK_NOSHIFT;
    case -1:      return IGRAPH_ARPACK_NPOS;
    case -2:      return IGRAPH_ARPACK_NEVNPOS;
    case -3:      return IGRAPH_ARPACK_NCVSMALL;
    case -4:      return IGRAPH_ARPACK_NONPOSI;
    case -5:      return IGRAPH_ARPACK_WHICHINV;
    case -6:      return IGRAPH_ARPACK_BMATINV;
    case -7:      return IGRAPH_ARPACK_WORKLSMALL;
    case -8:      return IGRAPH_ARPACK_TRIDERR;
    case -9:      return IGRAPH_ARPACK_ZEROSTART;
    case -10:     return IGRAPH_ARPACK_MODEINV;
    case -11:     return IGRAPH_ARPACK_MODEBMAT;
    case -12:     return IGRAPH_ARPACK_ISHIFT;
    case -13:     return IGRAPH_ARPACK_NEVBE;
    case -9999:   return IGRAPH_ARPACK_NOFACT;
    default:      return IGRAPH_ARPACK_UNKNOWN;
    }
}

static igraph_arpack_error_t igraph_i_arpack_err_dseupd(int error) {
    switch (error) {
    case  0:      return IGRAPH_ARPACK_NO_ERROR;
    case -1:      return IGRAPH_ARPACK_NPOS;
    case -2:      return IGRAPH_ARPACK_NEVNPOS;
    case -3:      return IGRAPH_ARPACK_NCVSMALL;
    case -5:      return IGRAPH_ARPACK_WHICHINV;
    case -6:      return IGRAPH_ARPACK_BMATINV;
    case -7:      return IGRAPH_ARPACK_WORKLSMALL;
    case -8:      return IGRAPH_ARPACK_TRIDERR;
    case -9:      return IGRAPH_ARPACK_ZEROSTART;
    case -10:     return IGRAPH_ARPACK_MODEINV;
    case -11:     return IGRAPH_ARPACK_MODEBMAT;
    case -12:     return IGRAPH_ARPACK_NEVBE;
    case -14:     return IGRAPH_ARPACK_FAILED;
    case -15:     return IGRAPH_ARPACK_HOWMNY;
    case -16:     return IGRAPH_ARPACK_HOWMNYS;
    case -17:     return IGRAPH_ARPACK_EVDIFF;
    default:      return IGRAPH_ARPACK_UNKNOWN;
    }

}

static igraph_arpack_error_t igraph_i_arpack_err_dnaupd(int error) {
    switch (error) {
    case  0:      return IGRAPH_ARPACK_NO_ERROR;
    case  1:      return IGRAPH_ARPACK_MAXIT;
    case  3:      return IGRAPH_ARPACK_NOSHIFT;
    case -1:      return IGRAPH_ARPACK_NPOS;
    case -2:      return IGRAPH_ARPACK_NEVNPOS;
    case -3:      return IGRAPH_ARPACK_NCVSMALL;
    case -4:      return IGRAPH_ARPACK_NONPOSI;
    case -5:      return IGRAPH_ARPACK_WHICHINV;
    case -6:      return IGRAPH_ARPACK_BMATINV;
    case -7:      return IGRAPH_ARPACK_WORKLSMALL;
    case -8:      return IGRAPH_ARPACK_TRIDERR;
    case -9:      return IGRAPH_ARPACK_ZEROSTART;
    case -10:     return IGRAPH_ARPACK_MODEINV;
    case -11:     return IGRAPH_ARPACK_MODEBMAT;
    case -12:     return IGRAPH_ARPACK_ISHIFT;
    case -9999:   return IGRAPH_ARPACK_NOFACT;
    default:      return IGRAPH_ARPACK_UNKNOWN;
    }
}

static igraph_arpack_error_t igraph_i_arpack_err_dneupd(int error) {
    switch (error) {
    case  0:      return IGRAPH_ARPACK_NO_ERROR;
    case  1:      return IGRAPH_ARPACK_REORDER;
    case -1:      return IGRAPH_ARPACK_NPOS;
    case -2:      return IGRAPH_ARPACK_NEVNPOS;
    case -3:      return IGRAPH_ARPACK_NCVSMALL;
    case -5:      return IGRAPH_ARPACK_WHICHINV;
    case -6:      return IGRAPH_ARPACK_BMATINV;
    case -7:      return IGRAPH_ARPACK_WORKLSMALL;
    case -8:      return IGRAPH_ARPACK_SHUR;
    case -9:      return IGRAPH_ARPACK_LAPACK;
    case -10:     return IGRAPH_ARPACK_MODEINV;
    case -11:     return IGRAPH_ARPACK_MODEBMAT;
    case -12:     return IGRAPH_ARPACK_HOWMNYS;
    case -13:     return IGRAPH_ARPACK_HOWMNY;
    case -14:     return IGRAPH_ARPACK_FAILED;
    case -15:     return IGRAPH_ARPACK_EVDIFF;
    default:      return IGRAPH_ARPACK_UNKNOWN;
    }
}

static const char* igraph_i_arpack_error_strings[] = {
    /* 15 */ "Matrix-vector product failed",
    /* 16 */ "N must be positive",
    /* 17 */ "NEV must be positive",
    /* 18 */ "NCV must be greater than NEV and less than or equal to N "
    "(and for the non-symmetric solver NCV-NEV >=2 must also hold)",
    /* 19 */ "Maximum number of iterations should be positive",
    /* 20 */ "Invalid WHICH parameter",
    /* 21 */ "Invalid BMAT parameter",
    /* 22 */ "WORKL is too small",
    /* 23 */ "LAPACK error in tridiagonal eigenvalue calculation",
    /* 24 */ "Starting vector is zero",
    /* 25 */ "MODE is invalid",
    /* 26 */ "MODE and BMAT are not compatible",
    /* 27 */ "ISHIFT must be 0 or 1",
    /* 28 */ "NEV and WHICH='BE' are incompatible",
    /* 29 */ "Could not build an Arnoldi factorization",
    /* 30 */ "No eigenvalues to sufficient accuracy",
    /* 31 */ "HOWMNY is invalid",
    /* 32 */ "HOWMNY='S' is not implemented",
    /* 33 */ "Different number of converged Ritz values",
    /* 34 */ "Error from calculation of a real Schur form",
    /* 35 */ "LAPACK (dtrevc) error for calculating eigenvectors",
    /* 36 */ "Unknown ARPACK error",
    /* 37 */ 0,
    /* 38 */ 0,
    /* 39 */ "Maximum number of iterations reached",
    /* 40 */ "No shifts could be applied during a cycle of the "
    "Implicitly restarted Arnoldi iteration. One possibility "
    "is to increase the size of NCV relative to NEV",
    /* 41 */ "The Schur form computed by LAPACK routine dlahqr "
    "could not be reordered by LAPACK routine dtrsen."
};

/**
 * \function igraph_arpack_error_to_string
 * \brief Converts an ARPACK error code to a human-readable representation.
 */
const char* igraph_arpack_error_to_string(igraph_arpack_error_t error) {
    if (error == IGRAPH_ARPACK_NO_ERROR) {
        return "No error";
    }

    int index = (error >= IGRAPH_ARPACK_PROD)
        ? error - IGRAPH_ARPACK_PROD
        : -1;
    const char* message = 0;

    if (index >= 0 && index < sizeof(igraph_i_arpack_error_strings) / sizeof(igraph_i_arpack_error_strings[0])) {
        message = igraph_i_arpack_error_strings[index];
    }

    return message ? message : "Unknown ARPACK error";
}

/**
 * \function igraph_arpack_get_last_error
 * \brief Returns the last error code returned from an ARPACK function.
 */
igraph_arpack_error_t igraph_arpack_get_last_error(void) {
    return last_arpack_error;
}
