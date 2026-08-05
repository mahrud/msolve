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

/* --------------------------------------------------------------------- *
 *  Schreyer frames
 *
 *  The frame is the skeleton of a free resolution: the lead terms of
 *  every differential, and nothing else.  Schreyer's theorem determines
 *  the lead terms at level i+1 from those at level i, so the whole thing
 *  is combinatorics -- not one field operation is performed here.
 *
 *  Level 0 is the ambient free module R^ncomp, level 1 is the Gröbner
 *  basis of the input submodule, and level i+1 is obtained from level i
 *  as follows.  Write the elements of level i as m_k e_{up(k)}, with m_k a
 *  ring monomial.  Schreyer's theorem says the lead terms of the syzygies
 *  are the monomials (lcm(m_k,m_l)/m_k) e_k for l != k with up(l) == up(k),
 *  the larger of the two indices carrying the lead term.  For fixed k the
 *  ring monomials so obtained generate the ideal quotient
 *
 *      J_k = ( <m_l : up(l) == up(k), l < k> : m_k ),
 *
 *  and the level i+1 elements sitting over k are exactly its minimal
 *  generators.  "l < k" is the storage index order, which is also the tie
 *  break of the Schreyer order, so the two are consistent by construction.
 *
 *  Storage order within a level is (up ascending, own monomial ascending).
 *  The elements over a given parent are therefore contiguous, which is what
 *  makes the ideal quotient above a scan of one block, and within a block
 *  the order is the Schreyer order, since all of its elements share the
 *  same lift below.
 *
 *  Only the within-block order is visible in the result: elements in
 *  different blocks never pair up, so the number and the degrees of the
 *  frame elements do not depend on how the blocks themselves are arranged.
 *  The direction of the within-block order, on the other hand, changes the
 *  frame -- every direction gives a valid one, but ascending gives the
 *  small one, and is what Macaulay2 uses; see res_frame.c.
 * --------------------------------------------------------------------- */

typedef struct res_felt_t res_felt_t;
struct res_felt_t
{
    hm_t    mono;   /* own ring monomial, in the frame hash table       */
    hm_t    total;  /* mono lifted all the way to level 0, same table   */
    int32_t up;     /* index of the parent at the previous level,
                     * -1 at level 0                                    */
    int32_t root;   /* 1-based component of R^ncomp this element lifts
                     * to; constant along the chain of parents          */
    deg_t   hdeg;   /* heft degree, component shifts included           */
};

/* total is what makes a Schreyer comparison at any level cost one ring
 * monomial comparison: comparing u*e_a with v*e_b is comparing the ring
 * monomials u*total(a) and v*total(b), and, if those agree and the two
 * elements lift to the same component of R^ncomp, the indices a and b,
 * larger index being the larger monomial.  Without it every comparison
 * would walk the chain of parents. */

typedef struct res_level_t res_level_t;
struct res_level_t
{
    res_felt_t  *elts;
    len_t        ld;    /* number of elements            */
    len_t        sz;    /* number of elements allocated  */
    res_dpool_t *degs;  /* one multidegree per element   */
};

typedef struct res_frame_t res_frame_t;
struct res_frame_t
{
    res_level_t      *lv;     /* lv[0 .. lvsz)                         */
    len_t             nlv;    /* number of levels built, so lv[0,nlv)  */
    len_t             lvsz;   /* levels allocated                      */
    len_t             maxlv;  /* highest level index that may be built,
                               * or 0 for no ceiling at all            */
    ht_t             *ht;     /* ring monomials of the frame; a plain
                               * table, the component lives in up      */
    const res_dgrp_t *grp;
    len_t             ncomp;  /* rank of the ambient free module       */
    len_t             ngens;  /* input count before the Gröbner basis  */
    res_strat_t       strat;  /* the order strategy the whole tower runs
                               * in: strat.base and strat.pos are what the
                               * Gröbner basis in levels 0 and 1 was
                               * computed under, cross checked against the
                               * module hash table in res_frame_init, and
                               * strat.lift is how every level above 0 is
                               * derived from it                        */
    int32_t          *gbmap;  /* for each level 1 element, the index in
                               * the Gröbner basis it was read off, so
                               * that res_diff.c can find its
                               * coefficients again after the frame has
                               * sorted the lead terms; length lv[1].ld */
    int               bad;    /* set once a level could not be built;
                               * a truncated frame must never be read
                               * as a complete one                     */
};

/* md supplies the number of variables, the ring order and the initial
 * hash table size; a private ring hash table is built from it.  Levels 0
 * to maxlevel may be built; pass maxlevel <= 0 for no ceiling, which is
 * the only way to get a complete frame.
 *
 * There is no a priori level that is "always enough".  The frame is a
 * nonminimal resolution, so Hilbert's syzygy theorem does not apply to
 * it: (z, y^2, x^2 y, x^3) in three variables has the frame 1,4,6,4,1 and
 * so reaches level four.  Any ceiling is therefore a truncation, and
 * res_frame_is_complete is what tells the two apart. */
res_frame_t *res_frame_new(
        const res_dgrp_t *grp,
        const md_t *md,
        const int32_t maxlevel
        );

void res_frame_free(
        res_frame_t **fp
        );

/* Fills levels 0 and 1 from a module Gröbner basis and the module hash
 * table it lives in.  row_mdegs holds the multidegrees of the generators
 * of R^ncomp, ncomp * grp->len int32 slots with component i at offset
 * i*grp->len; NULL is read as all zero.  Heft degrees come from
 * bht->cshift, which is what the Gröbner basis itself was graded by.
 * Returns 0 on success. */
int res_frame_init(
        res_frame_t *f,
        const bs_t * const gb,
        const ht_t * const bht,
        const int32_t *row_mdegs
        );

/* Builds one more level from the last one; returns the number of elements
 * added, which is 0 exactly when the frame is complete. */
len_t res_frame_next_level(
        res_frame_t *f
        );

/* Repeats res_frame_next_level until a level comes out empty or maxlv is
 * reached.  Returns the total number of frame elements, or -1 if a level
 * could not be built, in which case the frame is truncated at an
 * arbitrary point and its ranks mean nothing. */
int64_t res_frame_complete(
        res_frame_t *f
        );

/* Whether the frame ended on its own -- a level came out empty -- rather
 * than being cut off at maxlv.  Alternating sums over a cut off frame are
 * missing their tail, so anything Hilbert refuses to run on one. */
int res_frame_is_complete(
        const res_frame_t * const f
        );

/* Checks the invariants the rest of the engine reads the frame through:
 * every element's lifted monomial really is its own times its parent's,
 * it lifts to the same component of R^ncomp as its parent, its heft
 * degree is its parent's plus its own, and each level is grouped by
 * parent.  Returns the number of violations, so 0 means the frame is
 * sound.  Cheap -- the lift is a hash lookup of a monomial the frame
 * already inserted -- so it runs on every frame rather than under a
 * debug flag. */
int res_frame_verify(
        const res_frame_t * const f
        );

deg_t res_frame_max_hdeg(
        const res_frame_t * const f
        );

/* Writes the frame ranks into tab, which must have f->nlv * (maxdeg+1)
 * int32 entries: tab[i*(maxdeg+1) + d] is the number of level i elements
 * of heft degree d.  Returns the total number of frame elements. */
int64_t res_frame_betti(
        const res_frame_t * const f,
        int32_t *tab,
        const deg_t maxdeg
        );

/* --------------------------------------------------------------------- *
 *  The nonminimal differential
 *
 *  The frame gives the lead term of every entry of the resolution; this
 *  layer fills in the rest.  Write D_i(k) for the image in F_{i-1} of the
 *  k-th basis element of F_i.  Level 1 is the module Gröbner basis, and
 *  for i >= 2 the defining property D_{i-1}(D_i(k)) = 0 reads
 *
 *      m_k * D_{i-1}(up(k))  =  sum_j c_j u_j D_{i-1}(q_j),
 *
 *  so D_i(k) = m_k e_{up(k)} - sum_j c_j u_j e_{q_j}.  The left hand side
 *  is a multiple of a generator, hence lies in the module the D_{i-1}(q)
 *  generate, and Schreyer's theorem says those are a Gröbner basis of it;
 *  the reduction therefore always reaches zero, and the coefficients it
 *  used *are* the differential.  Not one S-pair is formed: the frame is
 *  the entire schedule.
 *
 *  The one rule that makes the lead term come out right is to reduce the
 *  leading monomial of the left hand side by the *smallest indexed*
 *  admissible reducer.  The frame guarantees one with index < up(k)
 *  exists -- that is exactly what minimality of m_k in the colon ideal
 *  says -- and every tail term is then automatically below m_k e_{up(k)}
 *  in the Schreyer order.
 *
 *  Finish one level at a time, in ascending degree within each level.
 *  Level i in degree d reduces against level i-1 in degrees
 *  *up to and including* d: a reducer used with multiplier 1 has the same
 *  degree as the row it reduces.  That is why the slanted degree d - i is
 *  not by itself a valid schedule -- it would put level i-1 in degree d,
 *  whose slanted degree is one larger, after the row that needs it.
 * --------------------------------------------------------------------- */

/* Accumulator bound.  Every summand mult*val is below fc^2 <= 2^62, and a
 * value is reduced as soon as it reaches 2^62, so the addition itself
 * always happens below 2^63 and cannot wrap.
 *
 * Used by both res_diff.c (delayed reduction of a differential row) and
 * res_betti.c (delayed reduction of a rank-extraction row).  gb.c's unity
 * build includes res_diff.c before res_betti.c, so this has to live here
 * rather than in either .c file. */
#define RES_ACC_LIMIT (((uint64_t)1) << 62)

/* One column of a differential: an element of the free module one level
 * down, as a sorted list of terms cf * mon * e_pos with mon a ring
 * monomial in the frame's hash table and pos an index into that level. */
typedef struct res_dpoly_t res_dpoly_t;
struct res_dpoly_t
{
    len_t     len;
    hm_t     *mon;
    int32_t  *pos;
    uint32_t *cf;
};

typedef struct res_diff_t res_diff_t;
struct res_diff_t
{
    res_frame_t  *f;    /* not owned                                    */
    uint32_t      fc;   /* field characteristic                         */
    res_dpoly_t **d;    /* d[i][k] = D_i(k) for 1 <= i < f->nlv         */
    len_t         nlv;
    len_t         thru;  /* levels 1 to thru are filled in; 0 before
                          * res_diff_init has run                       */
    len_t         nthrds; /* set from md->nthrds in res_diff_init, clamped
                           * to at least 1; rows within one res_diff_block
                           * are independent once the pivot set is fixed,
                           * which is the only parallelism available -- the
                           * degree-then-level schedule that calls it is
                           * genuinely sequential                        */
    int           bad;
};

/* The differential of a completed frame, in the order the frame's own
 * strategy induces.  Both bases are supported: under position over term
 * components are compared first, so the ring comparison happens inside a
 * single component where the degree shifts cancel and the frame's plain
 * ring table is enough; under term over position degrees come first and
 * the shift is added back from level 0, where res_frame_init stored it as
 * the heft degree of each generator of R^ncomp. */
res_diff_t *res_diff_new(
        res_frame_t *f,
        const uint32_t fc
        );

void res_diff_free(
        res_diff_t **dp
        );

/* Level 1: the Gröbner basis itself, re-expressed over the frame's ring
 * hash table and made monic.  gb and bht are the same ones res_frame_init
 * was given. */
int res_diff_init(
        res_diff_t *rd,
        const bs_t * const gb,
        const ht_t * const bht,
        const md_t * const md
        );

/* Levels 2 upwards.  Returns 0 on success. */
int res_diff_compute(
        res_diff_t *rd
        );

/* Levels rd->thru+1 up to and including maxlev, leaving the rest empty.
 * Returns 0 on success, and 0 immediately if there is nothing to do.
 * On failure the previous differential prefix remains usable.
 *
 * A prefix is the only truncation that makes sense: the block at level i
 * in degree d reduces against level i-1 in degrees up to and including d,
 * so D_i cannot be had without all of D_2 ... D_{i-1}.  Within that
 * constraint the work is exactly the same as computing the levels in one
 * go. Each block sees the same already reduced data one level below it.
 * So res_diff_compute is res_diff_compute_thru(rd, rd->nlv - 1), and
 * calling it in several steps costs no more than calling it once. */
int res_diff_compute_thru(
        res_diff_t *rd,
        const len_t maxlev
        );

/* Checks the differential against the frame: every column leads with the
 * frame's monomial, with coefficient one, over the frame's parent.  That
 * is O(number of columns) and is what the rest of the engine reads the
 * differential through.
 *
 * With deep != 0 it also expands D_{i-1}(D_i(k)) term by term and
 * requires every coefficient to vanish.  That is the real check -- it
 * needs nothing but the answer itself, and everything the frame and
 * Schreyer's theorem and the reducer selection contribute shows up in it
 * -- but it is a polynomial multiplication per column and costs several
 * times the resolution it checks, so it is off by default.
 *
 * Returns the number of violations, so 0 means the differential is a
 * complex. */
int res_diff_verify(
        const res_diff_t * const rd,
        const int deep
        );

/* --------------------------------------------------------------------- *
 *  Minimal Betti numbers, by rank extraction
 *
 *  The frame gives the ranks of a *nonminimal* resolution.  The minimal
 *  ones come from it without ever building the minimal complex: for each
 *  level i and degree d let (d_i)_d be the part of the differential whose
 *  ring monomial is 1, a plain scalar matrix over F_p from the generators
 *  of F_i in degree d to those of F_{i-1} in degree d.  Then
 *
 *      beta_{i,d} = frame_{i,d} - rank (d_i)_d - rank (d_{i+1})_d,
 *
 *  because a constant entry of the differential cancels one generator
 *  against one generator one level down, and the ranks count how many such
 *  cancellations are independent.  Only ranks are ever needed -- no back
 *  substitution, no minimalized complex -- which is what makes this
 *  dramatically cheaper than resolving and then pruning.
 *
 *  The blocks are mutually independent across (i, d) and dense-ish, which
 *  is what makes them the natural device offload target.
 *
 *  The Hilbert numerator is cheaper again.  Writing the Hilbert series of
 *  the resolved module as K(t) / product_j (1-t^w_j), the numerator K is
 *
 *      K_d = sum_i (-1)^i beta_{i,d} = sum_i (-1)^i frame_{i,d},
 *
 *  the two agreeing because the rank corrections telescope away.  So K
 *  needs no field arithmetic beyond the Gröbner basis: the frame alone
 *  determines it, and res_betti_new fills it in without ever looking at a
 *  differential.  This is Macaulay2's poincare, up to the degree shift
 *  applied to row_degs.  It is only correct for a *complete* frame, since
 *  a truncated one is missing the tail of the alternating sum.
 * --------------------------------------------------------------------- */

/*  Under a grading by Z^r (+) torsion every table here exists twice.
 *
 *  The *heft* tables -- frame, rank, betti, hilb -- are indexed by the
 *  single integer heft . a that schedules the computation, and are what a
 *  caller that does not care about the finer grading reads.  They remain
 *  correct under any grading: a heft class is a disjoint union of
 *  multidegree classes, the differential is multihomogeneous so its scalar
 *  part is block diagonal with respect to them, and ranks therefore add.
 *
 *  The *multigraded* tables -- mframe, mrank, mbetti, mhilb -- are indexed
 *  by bucket, mdegs listing the distinct multidegrees in the group's own
 *  order.  Under the standard grading the two indexings coincide and the
 *  multigraded tables are a permutation of the heft ones.
 *
 *  Rank extraction always runs on the *finer* blocks and sums up, which is
 *  not a compromise but a strict improvement: the blocks are smaller, so
 *  the elimination is cheaper. The exporter can use those blocks to
 *  compute the heft ranks without allocating the multigraded tables. */

typedef struct res_betti_t res_betti_t;
struct res_betti_t
{
    const res_frame_t *f;  /* not owned                                  */
    len_t    nlv;          /* levels, so 0 <= i < nlv                    */
    deg_t    maxdeg;       /* largest heft degree, so 0 <= d <= maxdeg   */
    int32_t *frame;        /* nlv*(maxdeg+1), the nonminimal ranks       */
    int32_t *rank;         /* nlv*(maxdeg+1), rank of the scalar part of
                            * d_i in degree d; row 0 is zero, there
                            * being no d_0                               */
    int32_t *betti;        /* nlv*(maxdeg+1) minimal Betti numbers, but
                            * a copy of frame until res_betti_minimalize
                            * has run                                    */
    int32_t *hilb;         /* maxdeg+1 Hilbert numerator coefficients    */

    hl_t     ndeg;         /* distinct multidegrees, so 0 <= u < ndeg    */
    int32_t *mdegs;        /* ndeg*grp->len, in the group's own order    */
    deg_t   *mheft;        /* ndeg, the heft degree of each bucket       */
    int32_t *mframe;       /* nlv*ndeg                                   */
    int32_t *mrank;        /* nlv*ndeg                                   */
    int32_t *mbetti;       /* nlv*ndeg                                   */
    int32_t *mhilb;        /* ndeg                                       */
    hl_t   **bkt;          /* bkt[i][k] is the bucket of frame element
                            * (i,k); this is the blocking rank extraction
                            * runs on, kept rather than rebuilt          */

    int      bad;
};

/* Tabulates the frame ranks through nlv - 1 and the Hilbert numerator.
 * These levels must cover the whole frame for the numerator to be exact.
 * Set compute_ranks for rank extraction and multigraded for multidegree tables. */
res_betti_t *res_betti_new(
        const res_frame_t * const f,
        const len_t nlv,
        const int compute_ranks,
        const int multigraded
        );

void res_betti_free(
        res_betti_t **bp
        );

/* For a table initialized with compute_ranks, returns zero if no
 * adjacent levels share a multidegree and all scalar parts vanish. */
int res_betti_has_scalar_blocks(
        const res_betti_t * const b
        );

/* Extracts the ranks of the scalar parts of rd and turns the frame ranks
 * into minimal Betti numbers.  rd must be the differential of the very
 * frame the table was built from.  Returns 0 on success. */
int res_betti_minimalize(
        res_betti_t *b,
        const res_diff_t * const rd
        );

/* Projective dimension and Castelnuovo-Mumford regularity, the largest i
 * and the largest d - i carrying a nonzero entry.  Both are -1 for the
 * zero module, and both are upper bounds rather than the real thing until
 * res_betti_minimalize has run. */
int32_t res_betti_pdim(
        const res_betti_t * const b
        );

int32_t res_betti_reg(
        const res_betti_t * const b
        );

/* Krull dimension and degree (multiplicity) from a Hilbert numerator of
 * len coefficients over nv variables: writing num(t) = (1-t)^c * G(t) with
 * G(1) != 0, the dimension is nv - c and the degree is G(1).  Both are
 * unaffected by the degree shift, which only multiplies num by a power of
 * t.  The zero module reports dimension -1 and degree 0.  Either output
 * may be NULL.  Returns 0 on success. */
int res_hilbert_invariants(
        const int32_t * const num,
        const len_t len,
        const len_t nv,
        int32_t *dim,
        int64_t *degree
        );

#ifdef __cplusplus
}
#endif

#endif /* GB_RES_INTERNAL_H */
