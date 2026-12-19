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

/* Module Gröbner bases, syzygies and free resolutions. */

#ifndef GB_RES_H
#define GB_RES_H

#include "data.h"
#include "order.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The base order compares terms in the ambient module (POT or TOP).
 * pos selects the direction of the component comparison. Higher levels
 * use the Schreyer order induced by the preceding differential.
 *
 * Frame, Betti and resolution computations with a Schreyer frame also
 * accept RES_MORD_AUTO. For linear presentations of equigenerated modules
 * this can choose TOP when it makes the input interreduced. Otherwise it
 * uses POT. The choice can change the nonminimal ranks and matrices.
 * Ordinary Gröbner bases and syzygies of the input require a fixed order. */
typedef enum {
    RES_POS_DOWN = 0, /* smaller component index is the larger monomial */
    RES_POS_UP   = 1  /* larger component index is the larger monomial  */
} res_mpos_t;

typedef enum {
    RES_LIFT_SCHREYER = 0 /* levels above 0 carry the order level 0 induces */
} res_mlift_t;

typedef struct res_strat_t res_strat_t;
struct res_strat_t
{
    int32_t base; /* res_mord_t  */
    int32_t pos;  /* res_mpos_t  */
    int32_t lift; /* res_mlift_t */
    /* Ignore row shifts in the term order while grading with them. */
    int32_t ungraded_order;
};

/* Default strategy for a NULL argument, with position over term,
 * smaller components first and Schreyer order above level zero. */
res_strat_t res_strat_default(
        void
        );

/* Use the requested base order and the remaining defaults. */
res_strat_t res_strat_of_order(
        const int32_t module_order
        );

/* Check a strategy for a resolution (for_resolution != 0) or a module
 * Gröbner basis. Only the former accepts RES_MORD_AUTO, and only the
 * latter accepts ungraded_order. Returns 0 when the strategy is usable
 * and reports the reason on stderr otherwise. */
int res_strat_check(
        const res_strat_t * const s,
        const int for_resolution
        );

/* Return a strategy name such as "pot-down-schreyer" in static storage. */
const char *res_strat_name(
        const res_strat_t * const s
        );

/* Optional bounds on module bases and input syzygies.
 * max_degree is a multidegree in the caller's grading. Its heft bounds
 * the degrees of homogeneous input generators and S-pairs. Weighted
 * orders must use the same variable weights as the grading heft.
 * syz_limit stops after finding the requested number of input syzygies.
 * syz_rows projects each exported syzygy onto its first syz_rows
 * coordinates and drops zero columns. This projection can have nonzero
 * composite with the corresponding columns of the input matrix.
 * NULL requests the complete result. */
typedef struct res_stop_t res_stop_t;
struct res_stop_t
{
    const int32_t *max_degree; /* res_grading_len entries, or NULL */
    int32_t        syz_limit;  /* <= 0 means no limit  */
    int32_t        syz_rows;   /* <= 0 means all rows  */
};

/* Everything, i.e. what a NULL res_stop_t means. */
res_stop_t res_stop_none(
        void
        );

/* Generators of the defining ideal J of a quotient S/J.  Each relation
 * acts in every module component.  The generators use the ring's sparse
 * polynomial layout and must be homogeneous for a graded computation.
 * Supported by module bases, input syzygies, bounded input resolutions
 * and saturation. */
typedef struct res_quot_t res_quot_t;
struct res_quot_t
{
    const int32_t *lens;    /* nr_gens entries                       */
    const int32_t *exps;    /* nr_vars exponents per term            */
    const void    *cfs;     /* one int32_t coefficient per term      */
    int32_t        nr_gens; /* number of generators of J, at least 1 */
};

/* A single nonzero polynomial f defining the saturation M : f^infinity.
 * Supply nonzero coefficients in a prime field of characteristic strictly
 * between 2^16 and 2^31.  Exponents and heft degrees must fit exp_t.
 * The saturation kernel supports one order block. */
typedef struct res_sat_t res_sat_t;
struct res_sat_t
{
    const int32_t *lens;    /* nr_gens entries                  */
    const int32_t *exps;    /* nr_vars exponents per term       */
    const void    *cfs;     /* one int32_t coefficient per term */
    int32_t        nr_gens; /* 1                                */
};

/* Grading by a free abelian group with optional cyclic torsion factors.
 * The caller owns these arrays.  NULL selects the standard grading. */
typedef struct res_grading_t res_grading_t;
struct res_grading_t
{
    int32_t r;           /* rank of the free part of A                   */
    int32_t nt;          /* number of torsion factors                    */
    const int32_t *tord; /* nt orders, each >= 2; NULL iff nt == 0       */
    const int32_t *degs; /* (r+nt) x nv, column major: entries
                          * [j*(r+nt), (j+1)*(r+nt)) are deg(x_j), free
                          * part first then torsion residues             */
    const int32_t *heft; /* r entries with heft . deg(x_j) > 0 for every
                          * j; NULL means the all ones vector            */
};

/* The number of int32 slots one degree of this grading occupies, which is
 * how many entries per row the row_degs argument of every entry point
 * carries and how many per generator res_comp_multidegrees writes.  A NULL
 * grading is the standard one and reports 1. */
int32_t res_grading_len(
        const res_grading_t * const g
        );

/* --------------------------------------------------------------------- *
 *  Gröbner bases of submodules of a free module
 *
 *  export_module_f4 is the module counterpart of export_f4 in f4.h: it
 *  takes a presentation matrix instead of a list of polynomials.  The
 *  columns of that matrix generate a submodule of R^nr_rows, and the flat
 *  input arrays extend msolve's usual convention with one component per
 *  term:
 *
 *    lens   nr_gens entries, the number of terms of each column
 *    exps   nr_vars entries per term, concatenated column by column
 *    comps  one entry per term, the 1-based row that term sits in
 *    cfs    one int32_t coefficient per term
 *
 *  and, describing the ambient free module,
 *
 *    row_degs  the degree of each generator of R^nr_rows, i.e.
 *              R^nr_rows = (+)_i R(-row_degs[i]); res_grading_len(grading)
 *              entries per row, concatenated row by row, so nr_rows
 *              entries under the standard grading.  May be NULL, which is
 *              read as all zero.  Only differences matter, so the degrees
 *              are normalized internally by subtracting the degree of the
 *              row of least heft; export_module_betti reports that shift.
 *
 *  stop asks for less than the whole basis; see res_stop_t, of which only
 *  max_degree means anything here, a plain Gröbner basis computing no
 *  syzygies to count or rows to project.  The ceiling is stated on the
 *  caller's scale, i.e. against the row_degs above and not against their
 *  normalization.  NULL, and a NULL max_degree, ask for everything.
 *
 *  The output uses the same layout, with bcomp giving the component of
 *  each term of the basis.  All four output arrays are allocated with the
 *  caller supplied mallocp and are released by
 *  free_module_f4_result_data.  The return value is the total number of
 *  terms, or 0 on failure. If mallocp fails, the basis count is zero and the caller
 *  must release any non-NULL output arrays with its deallocator.
 *
 *  Under a grading other than the standard one the ring order is the
 *  *heft* degree reverse lexicographic order: monomials are compared by
 *  heft . deg first and ties broken reverse lexicographically.  That is a
 *  term order precisely because res_dgrp_of_grading insists the heft be
 *  strictly positive on every variable, which is also what makes the
 *  degree by degree schedules terminate.  With the standard grading the
 *  heft degree is the total degree and this is msolve's usual DRL.
 *
 *  export_module_f4_blocks takes a block description on top of that (see
 *  order.h), so the ring part of the module order can be a block grevlex
 *  order with any number of blocks and per variable weights; NULL asks
 *  for the single block order, which is what export_module_f4 passes.
 *  Blocks refine the ring order within POT and TOP. If the grading
 *  and block order both supply weights, they must agree.
 *
 *  Pass the ring relations in quot for a basis over S/J, or NULL for S.
 *  The basis omits ring relations and elements leading in in(J).
 *
 *  Restrictions, all reported on stderr rather than assumed:
 *    - prime field of characteristic 0 < p < 2^31,
 *    - degree reverse lexicographic order (mon_order 0); blocks refine
 *      DRL, so a block description does not combine with mon_order 1,
 *    - strat is checked by res_strat_check: its base is RES_MORD_POT or
 *      RES_MORD_TOP, and NULL asks for the default.  RES_MORD_SCHREYER
 *      needs per component base monomials that only the resolution engine
 *      can supply.
 *
 *  The frame, resolution and Betti entry points below keep the single
 *  block order: their Schreyer lift is only implemented for it.
 * --------------------------------------------------------------------- */

int64_t export_module_f4_blocks(
        void *(*mallocp) (size_t),
        /* return values */
        int32_t *bld,      /* number of basis elements */
        int32_t **blen,    /* number of terms of each basis element */
        int32_t **bexp,    /* nr_vars exponents per term */
        int32_t **bcomp,   /* 1-based component of each term */
        void **bcf,        /* one int32_t coefficient per term */
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs, /* may be NULL */
        const uint32_t field_char,
        const int32_t mon_order,
        const mo_block_t * const blk, /* NULL means one block */
        const res_strat_t *strat,     /* NULL means the default  */
        const res_grading_t *grading, /* NULL means the standard */
        const res_stop_t *stop,       /* NULL means no limits    */
        const res_quot_t *quot,       /* NULL means S, not S/J   */
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t reduce_gb,
        const int32_t info_level
        );

/* A Groebner basis of M : f^oo, with the arguments of export_module_f4
 * and one res_sat_t giving f; see res_sat_t for what it computes and
 * what it refuses.  Returns the number of terms exported, 0 on failure. */
int64_t export_module_f4sat(
        void *(*mallocp) (size_t),
        int32_t *bld,
        int32_t **blen,
        int32_t **bexp,
        int32_t **bcomp,
        void **bcf,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,
        const res_grading_t *grading,
        const res_stop_t *stop,
        const res_quot_t *quot,       /* NULL means S, not S/J   */
        const res_sat_t *sat,         /* the polynomial to saturate by */
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t reduce_gb,
        const int32_t info_level
        );

int64_t export_module_f4(
        void *(*mallocp) (size_t),
        /* return values */
        int32_t *bld,      /* number of basis elements */
        int32_t **blen,    /* number of terms of each basis element */
        int32_t **bexp,    /* nr_vars exponents per term */
        int32_t **bcomp,   /* 1-based component of each term */
        void **bcf,        /* one int32_t coefficient per term */
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs, /* may be NULL */
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,     /* NULL means the default  */
        const res_grading_t *grading, /* NULL means the standard */
        const res_stop_t *stop,       /* NULL means no limits    */
        const res_quot_t *quot,       /* NULL means S, not S/J   */
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t reduce_gb,
        const int32_t info_level
        );

void free_module_f4_result_data(
        void (*freep) (void *),
        int32_t **blen,
        int32_t **bexp,
        int32_t **bcomp,
        void **bcf
        );

/* --------------------------------------------------------------------- *
 *  Schreyer frame of a presentation matrix
 *
 *  Takes exactly the input of export_module_f4 and returns the ranks of
 *  the frame instead of the Gröbner basis: betti[i*(*maxdeg+1) + d] is the
 *  number of level i frame elements of degree d, for 0 <= i < *nlevels and
 *  0 <= d <= *maxdeg.  Level 0 is the ambient free module, level 1 the
 *  Gröbner basis of the submodule, and level i+1 the Schreyer syzygies of
 *  level i, so these are the ranks of a nonminimal free resolution.
 *
 *  Degrees are shifted so that the smallest of row_degs is zero, exactly
 *  as in export_module_f4; the caller can shift them back.
 *
 *  max_level truncates the computation after that many levels; pass 0 to
 *  run to completion.  Note the frame is a *nonminimal* resolution and can
 *  be longer than nr_vars -- (z, y^2, x^2 y, x^3) in three variables has
 *  the frame 1,4,6,4,1 -- so nr_vars is not a safe ceiling.  betti is
 *  allocated with mallocp and
 *  released by free_module_frame_result_data.  The return value is the
 *  total number of frame elements, or 0 on failure, in which case nothing
 *  is allocated.
 * --------------------------------------------------------------------- */

int64_t export_module_frame(
        void *(*mallocp) (size_t),
        /* return values */
        int32_t *nlevels,
        int32_t *maxdeg,
        int32_t **betti,
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs, /* may be NULL */
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,     /* NULL means the default  */
        const res_grading_t *grading, /* NULL means the standard */
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t max_level,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        );

void free_module_frame_result_data(
        void (*freep) (void *),
        int32_t **betti
        );

/* --------------------------------------------------------------------- *
 *  Nonminimal free resolutions and syzygies
 *
 *  Two things are called a syzygy and they are not the same object:
 *
 *    RES_SYZ_OF_GB     syzygies of the *Gröbner basis* of the submodule.
 *                      This is what the Schreyer frame produces and what
 *                      the resolution is built out of; d_1 is the Gröbner
 *                      basis and d_2 its first syzygies.
 *    RES_SYZ_OF_INPUT  syzygies of the *generators the caller gave*, which
 *                      is what Macaulay2's syz returns.  msolve discards
 *                      the change of basis from the input to the Gröbner
 *                      basis, so these are computed instead by the graph
 *                      module trick: take the Gröbner basis of the columns
 *                      (f_j, e_j) of R^nr_rows (+) R^nr_gens under a
 *                      position over term order with the R^nr_rows block
 *                      first, and keep the elements whose R^nr_rows part
 *                      vanishes.  This requires RES_MORD_POT and
 *                      RES_POS_DOWN (also the default strategy).
 *                      Here d_1 is the input matrix itself.
 *    RES_SYZ_GENERATORS_OF_INPUT
 *                      Also resolves the input matrix. For squarefree
 *                      quadratic trinomials in the standard grading, a
 *                      Betti degree bound can let the graph computation
 *                      stop once it generates the kernel. The columns
 *                      of d_2 need not be a Gröbner basis. An explicit
 *                      stop condition has the same meaning as in
 *                      RES_SYZ_OF_INPUT.
 *
 *  In all three modes the result is a complex of free modules
 *
 *      F_0 <-- F_1 <-- ... <-- F_{nlevels-1},
 *
 *  reported as
 *
 *    ranks   nlevels entries, the rank of each F_i
 *    degs    sum(ranks) entries, the degree of every generator of every
 *            F_i, concatenated level by level; shifted so that the
 *            smallest row degree is zero, exactly as in export_module_f4
 *    dlen    one entry per generator of F_1, ..., F_{nlevels-1}, again
 *            concatenated level by level: the number of terms of that
 *            column of the differential
 *    dexp    nr_vars exponents per term
 *    dcomp   one entry per term, the 1-based generator of F_{i-1} it sits
 *            in
 *    dcf     one int32_t coefficient per term
 *
 *  max_level truncates at that level, so max_level = 2 is the single
 *  syzygy matrix and 0 runs to completion.  There is no level that is
 *  always enough: the complex reported here is the nonminimal one and can
 *  run past nr_vars, unlike the minimal resolution Hilbert's syzygy
 *  theorem bounds. Both input modes accept max_level at most 2 here.
 *  To continue resolving the input, use export_module_input_resolution.
 *
 *  verify != 0 additionally runs the exact d o d = 0 check of
 *  res_diff_verify over the whole complex, refusing to report a result
 *  that is not a complex.  It costs several times the resolution itself,
 *  so it is a request, not the default. In the two input modes,
 *  d_1 o d_2 = 0 is structural: a column is
 *  reported only once every one of its terms has been seen to sit in the
 *  adjoined components, and that is exactly the statement that its
 *  original components cancel.  A row bound breaks that -- see stop below.
 *
 *  The differential may be nonminimal. In RES_SYZ_OF_GB its ranks
 *  are the frame ranks of export_module_frame.
 *
 *  stop asks for less than the whole thing; see res_stop_t. All three
 *  fields apply to the input modes:
 *
 *    max_degree  a ceiling on the degree of the Gröbner basis the
 *                syzygies are read off, so on the graph module in the
 *                input modes and on the presentation for RES_SYZ_OF_GB.
 *                This can truncate the complex.
 *
 *    syz_limit   stops as soon as that many syzygies are known and
 *                reports that many.  It is a genuine early stop, not a
 *                cap on the output: the round loop counts the relations
 *                the basis has picked up and quits.  A round is always
 *                finished, so more than syz_limit of them can turn up at
 *                once, and the extras are dropped rather than reported.
 *                Only the input modes count syzygies.
 *
 *    syz_rows    projects each column of d_2 onto the first syz_rows
 *                generators of F_1 and drops the columns that become
 *                zero, so ranks[2] can come back smaller.  The result is
 *                a submatrix of the syzygy matrix and *not* a complex;
 *                verify is ignored, as it would have to be.  Only
 *                the input modes project syzygies.
 *
 *  quot makes the ring a quotient S/J; see res_quot_t. This entry point
 *  supports quot in both input modes and returns the caller's matrix
 *  together with its syzygies over S/J.
 *
 *  All six arrays are allocated with mallocp and released by
 *  free_module_resolution_result_data.  The return value is the total
 *  number of terms, or 0 on failure. If mallocp fails, nlevels is zero
 *  and the caller must release any non-NULL output arrays with its
 *  deallocator.
 *  A resolution with no terms at all cannot occur, since every column of
 *  d_1 is nonzero.
 * --------------------------------------------------------------------- */

/* Clients can test for the new input mode at compile time. */
#define RES_HAS_SYZ_GENERATORS_OF_INPUT 1

typedef enum {
    RES_SYZ_OF_GB               = 0,
    RES_SYZ_OF_INPUT            = 1,
    RES_SYZ_GENERATORS_OF_INPUT = 2
} res_syz_t;

int64_t export_module_resolution(
        void *(*mallocp) (size_t),
        /* return values */
        int32_t *nlevels,
        int32_t **ranks,
        int32_t **degs,
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf,
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs, /* may be NULL */
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,     /* NULL means the default  */
        const res_grading_t *grading, /* NULL means the standard */
        const res_stop_t *stop,       /* NULL means no limits    */
        const res_quot_t *quot,       /* NULL means S, not S/J   */
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t max_level,
        const int32_t syz_of,
        const int32_t verify,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        );

void free_module_resolution_result_data(
        void (*freep) (void *),
        int32_t **ranks,
        int32_t **degs,
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf
        );

/* Export the complete minimal graded free resolution of the cokernel of
 * the supplied matrix over a polynomial ring. Use the same homogeneous
 * input as export_module_resolution, with at least one column and at
 * least one term per column. Each stored coefficient must be nonzero
 * in the prime field.
 * The bases at all levels, including F_0, may change. Every surviving
 * differential term has positive degree.
 *
 * The arrays use the flat layout of export_module_resolution, with mdegs
 * holding res_grading_len(grading) entries per generator. These are the
 * full multidegrees in the input coordinates, with torsion residues in
 * [0, order). The export fails if a degree coordinate exceeds int32_t.
 *
 * Minimization requires the complete frame, so this entry point has no
 * truncation limits. For a singly graded complete intersection generated
 * in one degree, the Koszul matrices can be built directly from the
 * lowest degree part of the basis. With verify != 0 the products of
 * adjacent minimal differentials are checked exactly.
 *
 * Returns the total term count. A successful result has nlevels >= 1.
 * Free cokernels return just F_0, of rank zero for the zero module, and
 * have zero terms. Arrays of length zero are NULL. On failure the return
 * value and nlevels are both zero. Release any non-NULL arrays with
 * free_module_resolution_result_data, even on failure. */
int64_t export_module_minimal_resolution(
        void *(*mallocp) (size_t),
        int32_t *nlevels,
        int32_t **ranks,
        int32_t **mdegs,
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,
        const res_grading_t *grading,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t verify,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        );

/* A graded free resolution of the cokernel of the caller's matrix, through
 * max_level, over the polynomial ring or the quotient described by quot.
 * The first differential is the caller's matrix with coefficients reduced
 * modulo the characteristic. Each following differential generates the
 * full kernel over the specified ring. The output can be nonminimal.
 *
 * Use the sparse layout of export_module_resolution. Supply each nonzero
 * term once. A column of length zero requires col_degs, in the same layout
 * as row_degs but indexed by source generators. For nonempty columns these
 * degrees can be inferred; any supplied degrees must agree with the terms.
 * nr_gens may be zero, yielding just F_0. If the input has no stored terms,
 * exps, comps, and cfs may be NULL.
 *
 * max_level must be positive and below INT32_MAX. A final kernel computation
 * determines whether the last level is injective. is_complete is one if
 * the resolution ends at or before max_level, and zero if it is truncated.
 * The complex is exact below its last reported level, and also exact there
 * when is_complete is one. A NULL quot selects the polynomial ring.
 *
 * nlevels counts F_0 and each subsequent free module. mdegs has
 * res_grading_len(grading) entries per generator, ordered by level, in the
 * caller's original grading with torsion coordinates reduced to their
 * canonical residues. Terms, columns and components follow the same
 * format as export_module_resolution.
 *
 * Use the position-over-term elimination order of RES_SYZ_OF_INPUT and
 * exact linear algebra (la_option 1 or 2; 0 defaults to 2). The field must
 * have prime characteristic below 2^31. The quotient relations must be
 * homogeneous for the chosen grading.
 *
 * The return value is the total number of stored terms. nlevels is zero
 * on failure and positive even on success with zero terms. The arrays are
 * allocated with mallocp; use free_module_resolution_result_data to free
 * them, including any non-NULL arrays on allocation failure. Arrays with
 * no entries are NULL.
 */
int64_t export_module_input_resolution(
        void *(*mallocp) (size_t),
        int32_t *nlevels,
        int32_t *is_complete,
        int32_t **ranks,
        int32_t **mdegs,
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs,
        const int32_t *col_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,
        const res_grading_t *grading,
        const res_quot_t *quot,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t max_level,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        );

/* --------------------------------------------------------------------- *
 *  Minimal Betti numbers and Hilbert information
 *
 *  Takes exactly the input of export_module_f4 and reports invariants of
 *  the module it presents, that is of R^nr_rows modulo the submodule the
 *  columns generate.  With minimal != 0 or when pdim or reg is requested,
 *  the ranks of the scalar parts of the differential determine the table.
 *  With verification disabled the differential can be skipped if adjacent
 *  frame levels have disjoint multidegrees or if the full Hilbert numerator
 *  certifies a singly graded complete intersection. A one-shot query
 *  can also use verified symmetries of the ideal to compute scalar
 *  ranks in representative weights only. With minimal == 0 and both
 *  pdim and reg omitted, the tables and Hilbert invariants need only
 *  the Gröbner basis and frame. Squarefree quadratic initial ideals
 *  admit a direct count of the frame ranks in the standard grading.
 *
 *    betti     (*nlevels)*(*maxdeg+1) entries, the number of generators of
 *              the minimal resolution at level i in degree d at index
 *              i*(*maxdeg+1) + d.  With minimal == 0 these are the frame
 *              ranks instead, which bound the minimal ones from above.
 *              Level 0 is R^nr_rows, so an ideal starts with a single 1.
 *    hilbnum   *maxdeg+1 coefficients of the numerator of the Hilbert
 *              series with denominator product_j (1-t^w_j), where w_j is
 *              the heft of variable j, low degree first; Macaulay2
 *              calls this poincare.  It is the alternating sum of either
 *              table and so costs nothing beyond the frame, but it needs
 *              a complete resolution: max_level must not truncate.
 *    pdim      projective dimension, the largest level with a generator
 *    reg       Castelnuovo-Mumford regularity, the largest d - i
 *    dimension Krull dimension of the module, nr_vars minus the order of
 *              vanishing of the numerator at t = 1
 *    degree    degree (multiplicity), the numerator divided by that many
 *              factors of (1-t) and evaluated at 1
 *
 *  betti and hilbnum are arrays indexed by degree, so they have to start
 *  at zero: their degrees are shifted so that the smallest of row_degs is
 *  zero, exactly as everywhere else here, and degshift reports the shift
 *  that was applied.  The caller's own degrees are betti's plus degshift,
 *  and its own numerator is hilbnum times t^degshift.  The four scalars
 *  are under no such constraint and are reported in the caller's own
 *  degrees: reg has degshift already added, and pdim, dimension and degree
 *  do not depend on it at all.  The zero module reports dimension -1,
 *  degree 0 and pdim = reg = -1.
 *
 *  All of that is in terms of the single *heft* degree, and it stays
 *  correct under any grading -- a heft class is a disjoint union of
 *  multidegree classes.  The finer table lives in mtab, below, which is
 *  computed only when one is supplied.  dimension and degree in particular
 *  need no generalization: they are read off the heft numerator, and
 *  because dividing by (1 - t^w) contributes exactly one zero at t = 1 per
 *  variable whatever the weight w, the same "write K = (1-t)^c G, then
 *  dim = nv - c and degree = G(1)" recovers what Macaulay2 reports for
 *  weighted and multigraded rings alike.
 *
 *  max_level truncates the reported table at that level.  The frame is
 *  still built one level further, since beta at level i reads the rank of
 *  d_{i+1}, so the top row of a truncated table is exact rather than an
 *  upper bound.  pdim, reg, dimension, degree and hilbnum are refused on a
 *  truncated table: they are invariants of the whole module and there is
 *  no level past which the frame is known to be empty -- it is a
 *  nonminimal resolution and really can run past nr_vars.
 *
 *  Every return value except nlevels and maxdeg may be NULL and is then
 *  not computed. Requesting a degshift or reg outside int32_t fails.
 *  betti and hilbnum are allocated with mallocp and are
 *  released by free_module_betti_result_data.  The return value is the
 *  number of frame elements built, which for a truncated table counts the
 *  extra level too, or 0 on failure. If mallocp fails, nlevels and maxdeg
 *  are zero and the caller must release any non-NULL output arrays with
 *  its deallocator.
 * --------------------------------------------------------------------- */

/* The multigraded half of export_module_betti: the same Betti numbers and
 * the same Hilbert numerator, indexed by the multidegrees that actually
 * occur rather than by a single heft degree.  Macaulay2 has no
 * minimalBetti for a multigraded module, so this is the novel output.
 *
 *   dlen      int32 slots per multidegree, res_grading_len(grading)
 *   ndegs     number of distinct multidegrees occurring anywhere in the
 *             resolution, so a bucket u runs over 0 <= u < ndegs
 *   degs      ndegs * dlen, the multidegrees themselves, in the grading
 *             group's own order, free part first then torsion residues
 *   heft      ndegs, the heft degree of each bucket, i.e. the column of
 *             the heft indexed table each bucket contributes to
 *   betti     nlevels * ndegs at index i*ndegs + u
 *   hilbnum   ndegs, the multigraded Hilbert numerator: the coefficient of
 *             the monomial degs[u] is hilbnum[u].  NULL on a truncated
 *             table, the numerator being an alternating sum over every
 *             level, exactly as max_level refuses the heft indexed one
 *   degshift  dlen, the multidegree subtracted from every row degree, so
 *             the caller's own degrees are degs plus this
 *
 * degs, heft, betti and hilbnum are allocated with mallocp and released by
 * free_module_mtable_data. If mallocp fails, the table counts are zero
 * and any non-NULL arrays still need to be released. degshift is a fixed
 * size array inside the struct. */

#define RES_MTAB_MAXLEN 64  /* slots the inline degshift holds */

typedef struct res_mtable_t res_mtable_t;
struct res_mtable_t
{
    int32_t  nlevels;
    int32_t  ndegs;
    int32_t  dlen;
    int32_t  degshift[RES_MTAB_MAXLEN];
    int32_t *degs;
    int32_t *heft;
    int32_t *betti;
    int32_t *hilbnum;
};

void free_module_mtable_data(
        void (*freep) (void *),
        res_mtable_t *mtab
        );

int64_t export_module_betti(
        void *(*mallocp) (size_t),
        /* return values */
        int32_t *nlevels,
        int32_t *maxdeg,
        int32_t *degshift,   /* may be NULL */
        int32_t **betti,     /* may be NULL */
        int32_t **hilbnum,   /* may be NULL */
        int32_t *pdim,       /* may be NULL */
        int32_t *reg,        /* may be NULL */
        int32_t *dimension,  /* may be NULL */
        int64_t *degree,     /* may be NULL */
        res_mtable_t *mtab,  /* may be NULL */
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs, /* may be NULL */
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,     /* NULL means the default  */
        const res_grading_t *grading, /* NULL means the standard */
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t max_level,
        const int32_t minimal,
        const int32_t verify,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        );

void free_module_betti_result_data(
        void (*freep) (void *),
        int32_t **betti,
        int32_t **hilbnum
        );

/* --------------------------------------------------------------------- *
 *  A resolution kept alive: ranks now, differentials on demand
 *
 *  export_module_resolution is a single shot -- it resolves everything and
 *  hands back the whole complex in flat arrays.  That is the wrong shape
 *  for a caller that wants to look at a large resolution before deciding
 *  what to materialize, which is what Macaulay2 does: rawResolutionGetFree
 *  asks only for the rank and the degrees of F_i, and rawResolutionGetMatrix
 *  asks for one differential at a time, each of them possibly much later.
 *
 *  res_comp_t is that computation, kept across calls.  res_comp_new runs
 *  the module Gröbner basis and builds the whole Schreyer frame, which is
 *  combinatorial -- no field arithmetic happens past the Gröbner basis --
 *  and so answers every question about the shape of the resolution
 *  immediately.  The differential is filled in only when asked for, one
 *  request at a time, and remembered.
 *
 *  The complex reported is the *nonminimal* one, exactly as with
 *  export_module_resolution: the ranks are the frame ranks, not the
 *  minimal Betti numbers, and there is no level past which the frame is
 *  known to be empty. Use res_comp_betti to query minimal Betti numbers
 *  or Hilbert invariants from the same computation.
 *
 *  Level 0 is the ambient free module R^nr_rows, level 1 the Gröbner basis
 *  of the submodule -- not the input generators, which msolve does not
 *  keep a change of basis to -- and level i+1 the Schreyer syzygies of
 *  level i.
 *
 *  The differential is only ever computed as a prefix: asking for D_i
 *  computes D_2 ... D_i, because the block at level i in degree d reduces
 *  against level i-1 in degrees up to and including d.  Asking for them
 *  out of order is allowed and costs the same as asking in order; asking
 *  for one already computed costs nothing.
 *
 *  Ownership: res_comp_new returns a handle the caller owns and must
 *  release with res_comp_free. The Gröbner basis and its hash table are
 *  released inside res_comp_new, once level 1 of the differential has been
 *  read off them; what the handle holds afterwards is the frame, its own
 *  ring hash table, and whatever differential has been asked for.
 * --------------------------------------------------------------------- */

typedef struct res_comp_t res_comp_t;

/* Takes exactly the input of export_module_f4, plus max_level, which
 * truncates the frame at that level; pass 0 for no ceiling.  Returns NULL
 * on failure, reporting the reason on stderr, exactly as the export_module
 * entry points do. */
res_comp_t *res_comp_new(
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs, /* may be NULL */
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,     /* NULL means the default  */
        const res_grading_t *grading, /* NULL means the standard */
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t max_level,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        );

void res_comp_free(
        res_comp_t **cp
        );

/* The number of levels the frame has, so the free modules are F_0 to
 * F_{nlevels-1} and the differentials D_1 to D_{nlevels-1}.  0 if the
 * handle is unusable. */
int32_t res_comp_nlevels(
        const res_comp_t * const c
        );

/* Heft of the shift subtracted from the input rows. Returns zero for a
 * null handle or when the heft is outside int32_t. res_comp_multidegshift
 * gives the full shift in the caller's coordinates. */
int32_t res_comp_degshift(
        const res_comp_t * const c
        );

/* Whether the frame ended on its own rather than being cut off at
 * max_level.  A truncated resolution is still exact everywhere it is
 * reported; it just does not end. */
int res_comp_is_complete(
        const res_comp_t * const c
        );

/* The rank of F_level, or -1 if level is out of range. */
int32_t res_comp_rank(
        const res_comp_t * const c,
        const int32_t level
        );

/* The degrees of the generators of F_level, res_comp_rank(c, level)
 * entries, written into degs, which the caller supplies.  Returns 0 on
 * success.  Needs no field arithmetic: this is the frame. */
int res_comp_degrees(
        const res_comp_t * const c,
        const int32_t level,
        int32_t *degs
        );

/* The number of int32 slots one multidegree occupies here, so 1 under the
 * standard grading.  0 if the handle is unusable. */
int32_t res_comp_glen(
        const res_comp_t * const c
        );

/* The multidegrees of the generators of F_level, res_comp_glen(c) entries
 * each and res_comp_rank(c, level) of them, written into mdegs.  These are
 * the shifted degrees, exactly as res_comp_degrees reports the shifted
 * heft degree; res_comp_multidegshift is the shift.  Returns 0 on success. */
int res_comp_multidegrees(
        const res_comp_t * const c,
        const int32_t level,
        int32_t *mdegs
        );

/* The multidegree that was subtracted from every row degree, res_comp_glen
 * entries written into shift.  Its heft is res_comp_degshift. */
int res_comp_multidegshift(
        const res_comp_t * const c,
        int32_t *shift
        );

/* D_level, as one column per generator of F_level in the flat layout
 * export_module_resolution uses:
 *
 *   dlen   one entry per generator of F_level, the number of terms
 *   dexp   nr_vars exponents per term, concatenated column by column
 *   dcomp  one entry per term, the 1-based generator of F_{level-1} it
 *          sits in
 *   dcf    one int32_t coefficient per term
 *
 * Computes whatever is missing below level as well, and remembers all of
 * it.  The four arrays are allocated with mallocp and are released by
 * free_module_differential_data; the handle keeps its own copy and stays
 * usable.  Returns the number of terms, or 0 on failure. If mallocp
 * fails, the caller must release any non-NULL output arrays with its
 * deallocator.  D_level of a zero F_level is 0 terms and is
 * reported as a failure only if level itself is out of range, so check
 * res_comp_rank first. */
int64_t res_comp_differential(
        void *(*mallocp) (size_t),
        res_comp_t *c,
        const int32_t level,
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf
        );

void free_module_differential_data(
        void (*freep) (void *),
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf
        );

/* Query Betti numbers and invariants with the outputs and options of
 * export_module_betti. The handle computes and retains any differential
 * levels needed beyond its current prefix. Outputs have their own
 * storage and use the same allocation and release functions as the
 * one-shot call, including partially allocated arrays on failure.
 *
 * Pass max_level = 0 for a complete table, or a positive ceiling to
 * report levels through that ceiling. On a bounded handle, the frame
 * must cover the requested levels. A minimal table also requires the
 * next frame level if the handle is incomplete. Hilbert and projective
 * invariants require a complete table. The return value is the number
 * of frame elements used, including any extra level, or 0 on failure. */
int64_t res_comp_betti(
        void *(*mallocp) (size_t),
        res_comp_t *c,
        int32_t *nlevels,
        int32_t *maxdeg,
        int32_t *degshift,
        int32_t **betti,
        int32_t **hilbnum,
        int32_t *pdim,
        int32_t *reg,
        int32_t *dimension,
        int64_t *degree,
        res_mtable_t *mtab,
        const int32_t max_level,
        const int32_t minimal,
        const int32_t verify
        );

#ifdef __cplusplus
}
#endif

#endif /* GB_RES_H */
