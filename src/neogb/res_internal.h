/* This file is part of msolve.
 *
 * msolve is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 2 of the License, or
 * (at your option) any later version.
 *
 * msolve is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with msolve.  If not, see <https://www.gnu.org/licenses/>
 *
 * Authors:
 * Mahrud Sayrafi */

/* Internal grading groups, Schreyer frames and differentials. */

#ifndef GB_RES_INTERNAL_H
#define GB_RES_INTERNAL_H

#include "res.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --------------------------------------------------------------------- *
 *  Degrees
 *
 *  Modules are graded by a finitely generated abelian group
 *
 *      A  =  Z^r (+) Z/t_1 (+) ... (+) Z/t_nt
 *
 *  which covers the standard grading (r = 1, nt = 0), multigradings by
 *  Z^r, the class group Cl(X) of a toric variety, and -- once an external
 *  group-arithmetic backend is attached to the vtable below -- character
 *  groups for equivariant resolutions.
 *
 *  A degree is a *struct*, never a bare array: its layout is private to
 *  the owning res_dgrp_t so that it can later grow a cached hash, a
 *  torsion handle, or a pointer into an external library without breaking
 *  any consumer.
 * --------------------------------------------------------------------- */

typedef struct res_deg_t res_deg_t;
struct res_deg_t
{
    int32_t *e;  /* [0,r) free part, [r,r+nt) torsion residues;
                  * interpretation belongs to the owning res_dgrp_t */
};

typedef struct res_dgrp_t res_dgrp_t;
struct res_dgrp_t
{
    len_t    r;      /* rank of the free part                            */
    len_t    nt;     /* number of torsion factors                        */
    len_t    len;    /* int32 slots per degree, = r + nt                 */
    len_t    nv;     /* number of ring variables                         */
    int32_t *tord;   /* orders of the torsion factors, length nt         */
    int32_t *heft;   /* length r; heft . deg(x_j) > 0 for every j        */
    int32_t *dmat;   /* len x nv, column major: column j is deg(x_j)     */
    deg_t   *vhdeg;  /* length nv, precomputed heft . deg(x_j)           */
    int      simple; /* 1 iff r == 1 && nt == 0 (the standard grading)   */

    /* Arithmetic vtable.  This is the seam an external group-arithmetic
     * library plugs into; the defaults in res_grading.c implement
     * Z^r (+) torsion directly. */
    void  (*sub)(const res_dgrp_t *g, res_deg_t d,
                 const res_deg_t a, const res_deg_t b);
    int   (*cmp)(const res_dgrp_t *g, const res_deg_t a, const res_deg_t b);
    hl_t  (*hash)(const res_dgrp_t *g, const res_deg_t a);
    deg_t (*heft_of)(const res_dgrp_t *g, const res_deg_t a);
};

/* Contiguous storage for many degrees of one group.  Degrees are handed
 * out as views into the pool, so a res_deg_t stays one pointer wide. */
typedef struct res_dpool_t res_dpool_t;
struct res_dpool_t
{
    const res_dgrp_t *grp;
    int32_t *data;
    hl_t     ld;   /* number of degrees in use   */
    hl_t     sz;   /* number of degrees allocated */
};

/* --- construction ---------------------------------------------------- */

/* degs is len x nv in column-major order: entries [j*len, (j+1)*len) give
 * deg(x_j), free part first then torsion residues.  heft has length r and
 * must satisfy heft . deg(x_j) > 0 for every variable j; pass NULL to use
 * the all-ones vector.  Returns NULL and reports on stderr if the heft is
 * not strictly positive on some variable. */
res_dgrp_t *res_dgrp_new(
        const len_t r,
        const len_t nt,
        const int32_t *tord,
        const len_t nv,
        const int32_t *degs,
        const int32_t *heft
        );

/* The standard grading: A = Z, every variable in degree 1. */
res_dgrp_t *res_dgrp_new_standard(
        const len_t nv
        );

void res_dgrp_free(
        res_dgrp_t **gp
        );

/* Builds the engine's degree group from the caller's description.
 * grading == NULL asks for res_dgrp_new_standard(nv).  Returns NULL and
 * reports on stderr if the description is inconsistent -- a torsion order
 * below two, or a heft that is not strictly positive on some variable,
 * which is what would make the degree by degree schedule non-terminating. */
res_dgrp_t *res_dgrp_of_grading(
        const res_grading_t * const grading,
        const len_t nv
        );

res_dpool_t *res_dpool_new(
        const res_dgrp_t *grp,
        const hl_t sz
        );

void res_dpool_free(
        res_dpool_t **pp
        );

/* View of degree i; the pool must already hold at least i+1 degrees. */
res_deg_t res_dpool_at(
        const res_dpool_t *p,
        const hl_t i
        );

/* Appends a zero degree and returns a view of it, growing if needed.
 * The index of the new degree is written to *idx when idx != NULL.
 * NOTE: any previously handed out res_deg_t is invalidated by a growth,
 * so hold indices rather than views across calls. */
res_deg_t res_dpool_push(
        res_dpool_t *p,
        hl_t *idx
        );

/* --- multidegree buckets --------------------------------------------- *
 *
 *  Everything graded that this engine reports -- frame ranks, minimal
 *  Betti numbers, the Hilbert numerator -- is a table indexed by degree.
 *  Under the standard grading a degree is a small nonnegative integer and
 *  the table is a dense array; under a grading by Z^r (+) torsion it is
 *  not, and the degrees that actually occur are a sparse, unpredictable
 *  subset of a lattice that may well be negative in places.
 *
 *  So the general table is indexed by *bucket*: an index into the set of
 *  distinct degrees that occur, discovered as the frame is walked.  This
 *  is a hash set over the group's own hash and comparison, which is why
 *  those are in the vtable -- an external group backend gets bucketing for
 *  free by supplying them.
 *
 *  res_dbkt_sort puts the buckets in the group's own order once, after
 *  which bucket indices are stable and every table built on them can be
 *  reported directly.  Bucket 0 is not special.
 * --------------------------------------------------------------------- */

typedef struct res_dbkt_t res_dbkt_t;
struct res_dbkt_t
{
    res_dpool_t      *pool; /* the distinct degrees, in insertion order  */
    hl_t             *map;  /* open addressed, entries are 1 + bucket    */
    hl_t              msz;  /* a power of two                            */
};

res_dbkt_t *res_dbkt_new(
        const res_dgrp_t *grp,
        const hl_t sz
        );

void res_dbkt_free(
        res_dbkt_t **bp
        );

/* The bucket of a, inserting it if it is new; -1 on allocation failure. */
hl_t res_dbkt_insert(
        res_dbkt_t *b,
        const res_deg_t a
        );

/* A view of the degree in bucket i.  Invalidated by a later insert, so
 * hold buckets rather than views. */
res_deg_t res_dbkt_at(
        const res_dbkt_t * const b,
        const hl_t i
        );

/* Reorders the buckets into the group's own order, writing the new bucket
 * of every old bucket into perm. The caller uses this permutation to
 * relabel its tables. Returns 0 on success. No further insert may
 * follow a sort. */
int res_dbkt_sort(
        res_dbkt_t *b,
        hl_t *perm
        );

/* --- arithmetic ------------------------------------------------------ */

/* d <- multidegree of the monomial with exponent vector exps[0..nv), i.e.
 * the column sum of dmat weighted by the exponents.  exps points at the
 * *variable* slots, not at a raw hash-table exponent vector; callers pass
 * ev + 1 for a non-block order. Returns 1 if an exponent or the
 * resulting multidegree is out of range, and 0 on success. */
int res_deg_of_exponents(
        const res_dgrp_t *g,
        res_deg_t d,
        const exp_t *exps
        );

/* heft . (dmat . exps), the single integer that schedules and orders the
 * computation and that gets stored in ev[DEG]. */
deg_t res_heft_of_exponents(
        const res_dgrp_t *g,
        const exp_t *exps
        );

/* Install the grading's variable weights on a hash table, or verify that
 * a weighted block order already put the same ones there.  Call before
 * the secondary hash tables are built, since they share vwt by pointer.
 * Returns 0 on success. */
int res_install_weights(
        ht_t *ht,
        const res_dgrp_t * const grp
        );

#ifdef __cplusplus
}
#endif

#endif /* GB_RES_INTERNAL_H */
