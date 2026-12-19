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

/* Gröbner bases of submodules of a free module.
 *
 * The entry point here mirrors export_f4 in f4.c, but takes a presentation
 * matrix rather than a list of polynomials: the columns of the matrix
 * generate a submodule of the free module R^nr_rows, and every term
 * carries the row it sits in.  See res.h for the flat array convention. */

#include "res_internal.h"
#include "f4sat.h"
#include "../msolve/streams.h"

/* Like set_exponent_vector in io.c, but for a module monomial: writes the
 * component into the trailing slot and folds that component's degree
 * shift into ev[DEG], which is the invariant the rest of the hash table
 * relies on (see data.h).
 *
 * With a block order there is one degree slot per block; the component
 * shift goes into the first of them, matching get_lcm in hash.c, so that
 * the module degree is the shifted one in exactly one place and the
 * remaining blocks carry their plain ring degrees. */
static inline void set_module_exponent_vector(
        exp_t *ev,
        const int32_t *iev,
        const int32_t *icomp,
        const int32_t idx,
        const ht_t *ht
        )
{
    const exp_t comp = (exp_t)icomp[idx];

    set_exponent_vector(ev, iev, idx, ht, NULL);
    const uint64_t degree = (uint64_t)ev[DEG] + (uint64_t)ht->cshift[comp];
    if (degree > EXP_MAX) {
        exponent_overflow();
    }
    ev[DEG] = (exp_t)degree;
    ev[ht->cpos] = comp;
}

/* Presentations of truncations often come interreduced in TOP. In POT
 * their leading terms can occur in other columns' tails, and eliminating
 * them can enlarge the basis and every level of the frame. For linear
 * entries divisibility is equality, so the monomial indices suffice to
 * detect this situation before F4. Repeated POT heads alone are common
 * even when the two frames have the same size. */
static res_mord_t module_resolution_order(
        const bs_t *bs,
        const len_t ngens
        )
{
    const ht_t *ht = bs->ht;
    if (ht->ncomp == 1 || ngens < 2 || ht->vwt != NULL) {
        return RES_MORD_POT;
    }
    for (len_t i = 1; i <= ht->ncomp; ++i) {
        if (ht->cshift[i] != 0) {
            return RES_MORD_POT;
        }
    }
    for (hl_t i = 1; i < ht->eld; ++i) {
        if (ht->hd[i].deg != 1) {
            return RES_MORD_POT;
        }
    }

    enum { TOP_HEAD = 1, TOP_TAIL = 2, POT_HEAD = 4, POT_TAIL = 8 };
    uint8_t *seen = calloc(ht->eld, sizeof(uint8_t));
    if (seen == NULL) {
        return RES_MORD_POT;
    }
    ht_t top = *ht, pot = *ht;
    top.mord = RES_MORD_TOP;
    pot.mord = RES_MORD_POT;
    for (len_t i = 0; i < ngens; ++i) {
        const hm_t *col = bs->hm[i] + OFFSET;
        const len_t n = bs->hm[i][LENGTH];
        hi_t t = col[0], p = col[0];
        for (len_t j = 1; j < n; ++j) {
            if (monomial_cmp_mod(col[j], t, &top) > 0) {
                t = col[j];
            }
            if (monomial_cmp_mod(col[j], p, &pot) > 0) {
                p = col[j];
            }
        }
        if (seen[t] & TOP_HEAD) {
            free(seen);
            return RES_MORD_POT;
        }
        for (len_t j = 0; j < n; ++j) {
            const hi_t m = col[j];
            seen[m] |= (m == t ? TOP_HEAD : TOP_TAIL)
                     | (m == p ? POT_HEAD : POT_TAIL);
        }
    }
    res_mord_t order = RES_MORD_POT;
    for (hl_t i = 1; i < ht->eld; ++i) {
        if ((seen[i] & TOP_HEAD) && (seen[i] & TOP_TAIL)) {
            order = RES_MORD_POT;
            break;
        }
        if ((seen[i] & POT_HEAD) && (seen[i] & POT_TAIL)) {
            order = RES_MORD_TOP;
        }
    }
    free(seen);
    return order;
}

/* The module counterpart of import_input_data in io.c.  Only the monomial
 * import differs; coefficients go through the very same helper. */
static void import_module_input_data(
        bs_t *bs,
        md_t *st,
        const int32_t start,
        const int32_t stop,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *vcfs,
        const int *invalid_gens
        )
{
    int32_t i, j;
    len_t k;
    hm_t *hm;
    len_t ctr = 0;

    ht_t *ht = bs->ht;

    int32_t off       = 0;
    int32_t init_off  = 0;

    len_t ngens = stop - start;

    for (i = 0; i < start; ++i) {
        init_off += lens[i];
    }

    check_enlarge_basis(bs, ngens, st);

    /* import monomials */
    exp_t *e = ht->ev[0]; /* scratch, as in import_input_data */
    off = init_off;
    for (i = start; i < stop; ++i) {
        if (invalid_gens == NULL || invalid_gens[i] == 0) {
            while (lens[i] >= ht->esz-ht->eld) {
                enlarge_hash_table(ht);
                e = ht->ev[0];
            }
            hm = (hm_t *)malloc(((unsigned long)lens[i]+OFFSET) * sizeof(hm_t));
            bs->hm[ctr] = hm;

            hm[COEFFS]  = ctr;
            hm[PRELOOP] = (lens[i] % UNROLL);
            hm[LENGTH]  = lens[i];

            bs->red[ctr] = 0;

            for (j = off; j < off+lens[i]; ++j) {
                set_module_exponent_vector(e, exps, comps, j, ht);
                hm[j-off+OFFSET] = insert_in_hash_table(e, ht);
            }
            ctr++;
        }
        off += lens[i];
    }

    if (st->mord == RES_MORD_AUTO) {
        st->mord = ht->mord = module_resolution_order(bs, ctr);
    }

    /* import coefficients and sort each generator into the module order */
    ctr = import_input_coefficients(
            bs, st, start, stop, lens, vcfs, invalid_gens, init_off);

    ngens = ctr;

    /* The degree of a module element is that of its lead term, which
     * already includes the component shift.  There is no block order to
     * worry about here, so this is the nev == 0 branch of
     * import_input_data. */
    for (i = 0; i < ngens; ++i) {
        hm = bs->hm[i];
        bs->hm[i][DEG] = ht->hd[hm[OFFSET]].deg;
    }

    /* homogeneous means every term of every generator has the same
     * (shifted) degree; this is what makes the degree by degree strategy
     * in F4 exact rather than heuristic */
    st->homogeneous = 1;
    for (i = 0; i < ngens; ++i) {
        hm = bs->hm[i];
        const deg_t deg = ht->hd[hm[OFFSET]].deg;
        k = hm[LENGTH] + OFFSET;
        for (j = OFFSET+1; j < (int32_t)k; ++j) {
            if (deg != ht->hd[hm[j]].deg) {
                st->homogeneous = 0;
                goto done;
            }
        }
    }
done:

    st->ngens      = ngens;
    st->ngens_input = ngens;
    bs->ld         = ngens;
}

/* The allocator has no matching deallocator here. The caller receives
 * every successful allocation, including a partial result on failure.
 * A size of zero omits an optional array. */
static int module_alloc_arrays(
        void *(*mallocp) (size_t),
        const size_t count,
        const size_t * const sizes,
        void **arrays
        )
{
    for (size_t i = 0; i < count; ++i) {
        if (sizes[i] == 0) {
            continue;
        }
        arrays[i] = mallocp != NULL ? (*mallocp)(sizes[i]) : NULL;
        if (arrays[i] == NULL) {
            fprintf(ERRSTREAM, "Could not allocate module output.\n");
            return 1;
        }
    }
    return 0;
}

/* Exports the basis in the same flat layout as export_data in io.c, with
 * one extra array giving the component of each term. */
static int64_t export_module_data(
        int32_t *bload,
        int32_t **blen,
        int32_t **bexp,
        int32_t **bcomp,
        void **bcf,
        void *(*mallocp) (size_t),
        const bs_t * const bs,
        const ht_t * const ht,
        const md_t * const md,
        /* what to do with a component 0 element: 0 drops it, and r writes
         * it once per component of R^r.  See below. */
        const len_t ring_copies
        )
{
    len_t i, j, k;
    hm_t *dt;

    const len_t nv   = ht->nv;
    const len_t lml  = bs->lml;

    /* the exponent vector slot of each variable, which under a block
     * order is not simply k+1: the per block degree slots sit in between */
    const len_t * const evi = ht->dv;

    int64_t nterms = 0;
    int64_t nelts  = 0;

    /* Component 0 is the ring, so a basis element that carries it is one
     * of the quotient's own: a Groebner basis of J, which is not part of
     * the answer and which the caller already has.  The elements whose
     * lead term lies in in(J) are gone before this point without anything
     * being done about them here, since a component 0 element divides
     * them and the redundancy marking in update.c drops exactly what is
     * divisible by another lead term.  Between them these two replace the
     * filtering a caller doing the lift by hand has to do afterwards.
     *
     * With no quotient there is no component 0 element to find and the
     * test never fires.
     *
     * A saturation is the one computation where those elements are not
     * the caller's own J.  The component 0 part of M : f^oo is J : f^oo,
     * which is larger than J exactly when f is a zero divisor somewhere
     * on S/J, and every element g of it contributes g*e_c to the answer
     * in every component c: f^k g e_c lies in J R^r, which is in M.  The
     * engine keeps one copy of such a g because one copy reduces in every
     * component, but the caller is owed all r of them, so ring_copies
     * writes them out.  They are a Groebner basis together with the rest:
     * the lead term of g*e_c is lt(g)*e_c, and those are exactly the lead
     * terms the one stored copy was standing in for. */
#define MODULE_IS_RING_ELEMENT(bi) \
    (ht->cpos != 0 && bs->hm[bi] != NULL \
     && ht->ev[bs->hm[bi][OFFSET]][ht->cpos] == 0)

    for (i = 0; i < lml; ++i) {
        const bl_t bi = bs->lmps[i];
        const len_t copies = MODULE_IS_RING_ELEMENT(bi) ? ring_copies : 1;
        if (copies == 0) {
            continue;
        }
        if (bs->hm[bi] != NULL) {
            nterms += (int64_t)copies * (int64_t)bs->hm[bi][LENGTH];
        } else {
            nterms += copies; /* one term for the zero element */
        }
        nelts += copies;
    }

    if (nelts > (int64_t)(pow(2, 31))) {
        fprintf(ERRSTREAM,
                "Basis has more than 2^31 elements, cannot store it.\n");
        return 0;
    }

    /* Over a quotient the answer can be empty -- the submodule may lie
     * inside J R^r -- and 0 terms is how every entry point here reports a
     * failure.  Say it with the one zero element the loop below already
     * knows how to write, which is the same thing a basis element that
     * reduced away looks like. */
    const int empty = nelts == 0;
    if (empty) {
        nelts  = 1;
        nterms = 1;
    }

    const size_t sizes[4] = {
        (size_t)nelts * sizeof(int32_t),
        (size_t)nterms * (size_t)nv * sizeof(int32_t),
        (size_t)nterms * sizeof(int32_t),
        (size_t)nterms * sizeof(int32_t)
    };
    void *arrays[4] = {NULL};
    const int alloc_failed = module_alloc_arrays(mallocp, 4, sizes, arrays);
    int32_t *len  = *blen  = arrays[0];
    int32_t *exp  = *bexp  = arrays[1];
    int32_t *comp = *bcomp = arrays[2];
    int32_t *cf   = *bcf   = arrays[3];
    if (alloc_failed) {
        return 0;
    }

    int64_t cl = 0, ce = 0, cc = 0;

    if (empty) {
        /* the empty basis of the paragraph above; lml may be zero, in
         * which case the loop below would write nothing at all */
        cf[0]   = 0;
        comp[0] = 0;
        for (k = 0; k < nv; ++k) {
            exp[k] = 0;
        }
        len[0] = 1;
        goto done;
    }

    for (i = 0; i < lml; ++i) {
        const bl_t bi = bs->lmps[i];
        const int isring   = MODULE_IS_RING_ELEMENT(bi);
        const len_t copies = isring ? ring_copies : 1;
        if (copies == 0) {
            continue;
        }
      for (len_t cp = 1; cp <= copies; ++cp) {
        if (bs->hm[bi] == NULL) {
            cf[cc]   = 0;
            comp[cc] = 0;
            for (k = 0; k < nv; ++k) {
                exp[ce++] = 0;
            }
            cc += 1;
            len[cl++] = 1;
            continue; /* the next copy, of which a NULL element has one */
        }
        len[cl] = bs->hm[bi][LENGTH];
        /* msolve picks the coefficient width from the characteristic in
         * set_ff_bits, so a small prime lands in cf_8 or cf_16 and only a
         * large one in cf_32; the exported array is int32_t either way */
        switch (md->ff_bits) {
            case 8:
                for (j = 0; j < len[cl]; ++j) {
                    cf[cc+j] = (int32_t)bs->cf_8[bs->hm[bi][COEFFS]][j];
                }
                break;
            case 16:
                for (j = 0; j < len[cl]; ++j) {
                    cf[cc+j] = (int32_t)bs->cf_16[bs->hm[bi][COEFFS]][j];
                }
                break;
            case 32:
                for (j = 0; j < len[cl]; ++j) {
                    cf[cc+j] = (int32_t)bs->cf_32[bs->hm[bi][COEFFS]][j];
                }
                break;
            default:
                fprintf(ERRSTREAM, "Unsupported coefficient width %d in a "
                        "module basis.\n", md->ff_bits);
                return 0;
        }
        dt = bs->hm[bi] + OFFSET;
        for (j = 0; j < len[cl]; ++j) {
            for (k = 0; k < nv; ++k) {
                exp[ce++] = (int32_t)ht->ev[dt[j]][evi[k]];
            }
            /* a ring element is written into the component this copy is
             * for, every term of it, since all of them carry component 0 */
            comp[cc+j] = isring
                ? (int32_t)cp : (int32_t)ht->ev[dt[j]][ht->cpos];
        }
        cc += len[cl];
        cl++;
      }
    }

#undef MODULE_IS_RING_ELEMENT

done:
    *bload = (int32_t)nelts;

    return nterms;
}

/* Everything the module entry points have in common: the Gröbner basis,
 * the grading it was computed under, and the normalized row degrees.  All
 * of it is owned by the caller and released together by
 * module_input_clear, which is safe on a partially filled struct. */
typedef struct module_input_t module_input_t;
struct module_input_t
{
    md_t       *st;
    bs_t       *gb;
    res_dgrp_t *grp;
    int32_t    *rowmd;    /* nr_rows * grp->len, normalized as below   */
    int32_t     degshift[RES_MTAB_MAXLEN];  /* what was subtracted     */
    int         graded;   /* every generator is multihomogeneous       */
    /* The caller's input with the quotient's generators appended at
     * component 0; NULL when there is no quotient, and released as soon
     * as the basis has been imported, which is well before core_gba. */
    int32_t    *mlens;
    int32_t    *mexps;
    int32_t    *mcomps;
    int32_t    *mcfs;
};

static void module_input_clear(
        module_input_t *mi
        )
{
    if (mi->gb != NULL) {
        free_shared_hash_data(mi->gb->ht);
        free_basis(&mi->gb);
    }
    res_dgrp_free(&mi->grp);
    free(mi->rowmd);
    free(mi->mlens);
    free(mi->mexps);
    free(mi->mcomps);
    free(mi->mcfs);
    if (mi->st != NULL) {
        free_meta_data(&mi->st);
    }
    memset(mi, 0, sizeof(module_input_t));
}

/* The resolution arithmetic uses residues in a prime field below 2^31. */
static int module_is_prime_field(const uint32_t fc)
{
    if (fc < 2 || fc > INT32_MAX) {
        return 0;
    }
    mpz_t p;
    mpz_init_set_ui(p, fc);
    const int prime = mpz_probab_prime_p(p, 10);
    mpz_clear(p);
    return prime != 0;
}

/* The heft degree of a raw multidegree.  heft_of never writes through the
 * view, so handing it a pointer into a const array is sound. */
static inline deg_t module_row_heft(
        const res_dgrp_t * const g,
        const int32_t * const d
        )
{
    res_deg_t a;

    a.e = (int32_t *)d;

    return g->heft_of(g, a);
}

/* Imported monomials store both the exponents and the shifted heft in exp_t. */
static int module_term_fits(
        const res_dgrp_t *grp,
        const int32_t *exps,
        int64_t heft
        )
{
    for (len_t i = 0; i < grp->nv; ++i) {
        if (exps[i] < 0 || exps[i] > EXP_MAX) {
            return 0;
        }
        heft += (int64_t)exps[i] * grp->vhdeg[i];
        if (heft > EXP_MAX) {
            return 0;
        }
    }
    return 1;
}

/* The multidegree of an input monomial plus the degree of its row. */
static int module_term_multidegree(
        const res_dgrp_t * const g,
        int32_t *out,
        const int32_t * const exps,
        const int32_t * const rowmd
        )
{
    res_deg_t degree = {out};
    if (res_deg_from_exponents(g, degree, NULL, exps, rowmd)) {
        fprintf(ERRSTREAM, "Input term has an exponent or multidegree "
                "outside the supported range.\n");
        return 1;
    }
    return 0;
}

/* The multidegree of the row a term sits in.  Component 0 is not a row
 * but the ring, which is where a quotient's generators live: they are
 * elements of S and carry no shift, so the zero degree is what the two
 * callers below want to add.  With no quotient the branch never fires,
 * every input term carrying a component of its own. */
static inline const int32_t *module_term_rowmd(
        const int32_t * const rowmd,
        const int32_t * const zero,
        const len_t glen,
        const int32_t comp
        )
{
    return comp == 0 ? zero : rowmd + (int64_t)(comp-1) * glen;
}

/* Validate the input, build the grading, normalize the row degrees, build
 * the meta data, import the presentation matrix and run F4.  Returns 0 on
 * success, filling *mi; on failure everything allocated is released and
 * *mi is zeroed, so module_input_clear on it is harmless either way.
 *
 * A NULL strategy selects the default order. Normalize row degrees by
 * subtracting the multidegree of a row of least heft, so the shifts
 * stored in the hash table are nonnegative. */
static int module_gb_from_input(
        module_input_t *mi,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const mo_block_t * const blk,
        const res_strat_t * const strat,
        /* whether a frame and a differential are going to be built on top
         * of this basis, which res_strat_check asks about because not
         * every order a Gröbner basis can be computed in carries one */
        const int for_resolution,
        const res_grading_t * const grading,
        const res_stop_t * const stop,
        const res_quot_t * const quot,
        /* NULL computes a Groebner basis of the input; otherwise the
         * basis computed is that of M : f^oo, see res_sat_t */
        const res_sat_t * const sat,
        const int32_t syz_comp_lo,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t in_nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t reduce_gb,
        const int32_t info_level
        )
{
    int32_t i, j;

    memset(mi, 0, sizeof(module_input_t));

    if (res_strat_check(strat, for_resolution)) {
        return 1;
    }
    const res_strat_t sdef = res_strat_default();
    const res_strat_t * const sp = strat != NULL ? strat : &sdef;

    if (field_char == 0 || field_char > INT32_MAX
            || (for_resolution && !module_is_prime_field(field_char))) {
        fprintf(ERRSTREAM, "Module Groebner bases need a prime field of "
                "characteristic less than 2^31.\n");
        return 1;
    }
    if (nr_rows < 1 || in_nr_gens < 1 || nr_vars < 1) {
        fprintf(ERRSTREAM, "Empty module input.\n");
        return 1;
    }
    if ((uint64_t)nr_rows > EXP_MAX) {
        fprintf(ERRSTREAM, "The module has more components than the "
                "exponent table can represent.\n");
        return 1;
    }
    if (lens == NULL || exps == NULL || comps == NULL || cfs == NULL) {
        fprintf(ERRSTREAM, "Missing sparse module input.\n");
        return 1;
    }
    if (mon_order != 0) {
        fprintf(ERRSTREAM, "Module Groebner bases are only implemented for "
                "the degree reverse lexicographic order.\n");
        return 1;
    }
    if (quot != NULL && (quot->nr_gens < 1 || quot->lens == NULL
                || quot->exps == NULL || quot->cfs == NULL)) {
        fprintf(ERRSTREAM, "The quotient has no generators; pass NULL for a "
                "polynomial ring.\n");
        return 1;
    }

    /* F4SAT keeps one element in the basis it multiplies by the quotient
     * basis, so a list of polynomials to saturate by has no meaning here;
     * saturating by several is saturating by their product. */
    if (sat != NULL && (sat->lens == NULL || sat->exps == NULL
                || sat->cfs == NULL || sat->nr_gens != 1)) {
        fprintf(ERRSTREAM, "Saturation is with respect to a single "
                "polynomial; saturating by several is saturating by their "
                "product.\n");
        return 1;
    }
    /* The saturation kernel accesses cf_32 directly, unlike ordinary F4,
     * which dispatches on the coefficient width.  Match the ideal entry
     * point's restriction before importing narrower coefficient arrays. */
    if (sat != NULL && check_ff_bits(field_char) != 32) {
        fprintf(ERRSTREAM, "Saturation needs a prime field of characteristic "
                "greater than 2^16.\n");
        return 1;
    }
    if (sat != NULL && sat->lens[0] < 1) {
        fprintf(ERRSTREAM, "The polynomial to saturate by has no terms.\n");
        return 1;
    }
    /* Under a block order the standard monomials would have to be
     * enumerated against per block degrees, and the degree the saturation
     * steps are scheduled by is the one the block structure refuses to
     * refine.  See res_sat_t. */
    if (sat != NULL && blk != NULL) {
        fprintf(ERRSTREAM, "Saturation is not implemented for block "
                "orders.\n");
        return 1;
    }
    /* A saturation step adds elements in whatever degree it finds them,
     * which is not a degree the caller's ceiling has any say over. */
    if (sat != NULL && stop != NULL && stop->max_degree != NULL) {
        fprintf(ERRSTREAM, "A degree limit does not apply to a saturation: "
                "the saturation steps add elements in whatever degree the "
                "kernel of the multiplication map turns up.\n");
        return 1;
    }

    /* The caller's generators, and then the quotient's.  Everything from
     * here on runs on the concatenation, which is the whole of what makes
     * this a quotient computation: J's generators are ordinary input at
     * component 0, and component 0 is the ring, so one copy of each of
     * them reduces and pairs in every component (see res_quot_t).  The
     * relations are appended rather than prepended so that a basis index
     * below the caller's count still means the generator it always did. */
    const int32_t nr_gens = quot == NULL
        ? in_nr_gens : in_nr_gens + quot->nr_gens;
    if (quot != NULL && nr_gens < in_nr_gens) {
        fprintf(ERRSTREAM, "Module input has too many generators.\n");
        return 1;
    }

    /* --- the grading ------------------------------------------------- */

    res_dgrp_t *grp = res_dgrp_of_grading(grading, nr_vars);
    if (grp == NULL) {
        return 1;
    }
    mi->grp = grp;

    const len_t glen = grp->len;

    /* Validate all dimensions before anything else is allocated.  The
     * importer below uses int32_t offsets, while the hash table stores both
     * individual exponents and shifted heft degrees in exp_t.  Reject values
     * that would otherwise be silently narrowed to a different monomial. */
    int64_t nt = 0, ntin = 0;
    for (i = 0; i < in_nr_gens; ++i) {
        if (lens[i] < 1) {
            fprintf(ERRSTREAM, "Generator %d has no terms.\n", i);
            goto fail;
        }
        ntin += lens[i];
        if (ntin > INT32_MAX) {
            fprintf(ERRSTREAM, "Module input has too many terms.\n");
            goto fail;
        }
    }
    nt = ntin;

    /* --- the quotient's generators, appended at component 0 ----------- */

    if (quot != NULL) {
        int64_t qnt = 0;
        for (i = 0; i < quot->nr_gens; ++i) {
            if (quot->lens[i] < 1) {
                fprintf(ERRSTREAM, "Generator %d of the quotient has no "
                        "terms.\n", i);
                goto fail;
            }
            qnt += quot->lens[i];
            if (ntin + qnt > INT32_MAX) {
                fprintf(ERRSTREAM, "Module input has too many terms.\n");
                goto fail;
            }
        }
        nt = ntin + qnt;

        mi->mlens  = (int32_t *)malloc(
                (unsigned long)nr_gens * sizeof(int32_t));
        mi->mexps  = (int32_t *)malloc(
                (unsigned long)nt * (unsigned long)nr_vars * sizeof(int32_t));
        mi->mcomps = (int32_t *)malloc((unsigned long)nt * sizeof(int32_t));
        mi->mcfs   = (int32_t *)malloc((unsigned long)nt * sizeof(int32_t));
        if (mi->mlens == NULL || mi->mexps == NULL
                || mi->mcomps == NULL || mi->mcfs == NULL) {
            goto fail;
        }

        memcpy(mi->mlens, lens,
                (unsigned long)in_nr_gens * sizeof(int32_t));
        memcpy(mi->mlens + in_nr_gens, quot->lens,
                (unsigned long)quot->nr_gens * sizeof(int32_t));
        memcpy(mi->mexps, exps,
                (unsigned long)ntin * (unsigned long)nr_vars * sizeof(int32_t));
        memcpy(mi->mexps + ntin * nr_vars, quot->exps,
                (unsigned long)qnt * (unsigned long)nr_vars * sizeof(int32_t));
        memcpy(mi->mcomps, comps, (unsigned long)ntin * sizeof(int32_t));
        /* component 0 is the ring, which is what an element of J is */
        memset(mi->mcomps + ntin, 0, (unsigned long)qnt * sizeof(int32_t));
        memcpy(mi->mcfs, cfs, (unsigned long)ntin * sizeof(int32_t));
        memcpy(mi->mcfs + ntin, quot->cfs,
                (unsigned long)qnt * sizeof(int32_t));

        lens  = mi->mlens;
        exps  = mi->mexps;
        comps = mi->mcomps;
        cfs   = mi->mcfs;
    }

    /* --- row degrees, normalized to the row of least heft ------------- */

    int32_t *rowmd = (int32_t *)calloc(
            (unsigned long)nr_rows * (unsigned long)glen, sizeof(int32_t));
    if (rowmd == NULL) {
        goto fail;
    }
    mi->rowmd = rowmd;

    if (row_degs != NULL) {
        int32_t i0  = 0;
        __int128 hmn = res_heft_dot(grp, row_degs);
        for (i = 1; i < nr_rows; ++i) {
            const __int128 h = res_heft_dot(
                    grp, row_degs + (int64_t)i * glen);
            if (h < hmn) {
                hmn = h;
                i0  = i;
            }
        }

        /* Check the relative heft and each free coordinate before narrowing. */
        const int32_t * const base = row_degs + (int64_t)i0 * glen;
        for (i = 0; i < nr_rows; ++i) {
            const int32_t * const rd = row_degs + (int64_t)i * glen;
            const __int128 shift = res_heft_dot(grp, rd) - hmn;
            if (shift < 0 || shift > EXP_MAX) {
                fprintf(ERRSTREAM, "The heft of row %d relative to the lightest row "
                        "exceeds the exponent range.\n", i);
                goto fail;
            }
            for (j = 0; j < grp->r; ++j) {
                const int64_t v = (int64_t)rd[j] - (int64_t)base[j];
                if (v < INT32_MIN || v > INT32_MAX) {
                    fprintf(ERRSTREAM, "Row %d has a degree too far from the "
                            "lightest row to normalize against it.\n", i);
                    goto fail;
                }
            }
        }

        memcpy(mi->degshift, base, (unsigned long)glen * sizeof(int32_t));

        res_deg_t vbase = {mi->degshift};
        for (i = 0; i < nr_rows; ++i) {
            res_deg_t d = {rowmd + (int64_t)i * glen};
            res_deg_t s = {(int32_t *)(row_degs + (int64_t)i * glen)};
            grp->sub(grp, d, s, vbase);
        }
    }

    /* --- every term: bounds, and the multidegree it sits in ----------- */

    const deg_t * const vhdeg = grp->vhdeg;

    /* f uses the same exponent table as the module input, and the kernel
     * assumes its sparse terms have nonzero coefficients in the field. */
    if (sat != NULL) {
        const int32_t * const scfs = (const int32_t *)sat->cfs;
        for (j = 0; j < sat->lens[0]; ++j) {
            if ((int64_t)scfs[j] % (int64_t)field_char == 0) {
                fprintf(ERRSTREAM, "The polynomial to saturate by has a "
                        "zero coefficient in the field.\n");
                goto fail;
            }
            if (!module_term_fits(grp, sat->exps + (int64_t)j * nr_vars, 0)) {
                fprintf(ERRSTREAM, "Term %d of the saturating polynomial exceeds "
                        "the exponent or degree range.\n", j);
                goto fail;
            }
        }
    }

    /* the ring's degree shift, which is no shift at all; see
     * module_term_rowmd */
    const int32_t ringmd[RES_MTAB_MAXLEN] = {0};

    for (j = 0; j < nt; ++j) {
        if (for_resolution && ((const int32_t *)cfs)[j] % (int32_t)field_char == 0) {
            fprintf(ERRSTREAM, "Resolution term %d has a zero coefficient in the field.\n", j);
            goto fail;
        }
        /* Component 0 is the ring and is only ever the quotient's own,
         * which starts at term ntin; the caller's terms have to name a
         * row of the free module. */
        if (comps[j] > nr_rows || comps[j] < (j < ntin ? 1 : 0)) {
            fprintf(ERRSTREAM, "Term %d has component %d, outside the range "
                    "1 to %d.\n", j, comps[j], nr_rows);
            goto fail;
        }
        const deg_t shift = module_row_heft(grp,
                module_term_rowmd(rowmd, ringmd, glen, comps[j]));
        if (!module_term_fits(grp, exps + (int64_t)j * nr_vars, shift)) {
            fprintf(ERRSTREAM, "Term %d is outside the exponent or shifted degree range.\n", j);
            goto fail;
        }
    }

    /* Multihomogeneity.  With the standard grading this is exactly the
     * heft homogeneity import_module_input_data goes on to compute, so
     * nothing changes there; with any other it is strictly stronger, and it
     * is what every graded output here means.  Checking it on the input
     * rather than on the basis is the cheap place: the Gröbner basis of a
     * multihomogeneous module is multihomogeneous. */
    {
        int32_t da[RES_MTAB_MAXLEN], db[RES_MTAB_MAXLEN];
        mi->graded = 1;
        int64_t off = 0;
        for (i = 0; i < nr_gens; ++i) {
            for (j = 0; j < lens[i]; ++j) {
                const int64_t t = off + j;
                int32_t * const cur = j == 0 ? da : db;
                if (module_term_multidegree(grp, cur, exps + t * nr_vars,
                            module_term_rowmd(rowmd, ringmd, glen, comps[t]))) {
                    goto fail;
                }
                if (j > 0 && memcmp(da, db, (size_t)glen * sizeof(int32_t))) {
                    mi->graded = 0;
                }
            }
            off += lens[i];
        }
    }

    md_t *st = allocate_meta_data();
    if (st == NULL) {
        goto fail;
    }
    mi->st = st;

    int32_t elim_block_len = 0, nr_nf = 0, reset_ht = 0, use_signatures = 0;
    int32_t pbm_file = 0, truncate_lifting = 0;
    int32_t l_mon_order = mon_order, l_nr_vars = nr_vars, l_nr_gens = nr_gens;
    int32_t l_ht_size = ht_size, l_nr_threads = nr_threads;
    int32_t l_max_nr_pairs = max_nr_pairs, l_la_option = la_option;
    int32_t l_reduce_gb = reduce_gb, l_info_level = info_level;
    uint32_t l_field_char = field_char;

    int *invalid_gens = NULL;
    int res = validate_input_data(&invalid_gens, cfs, lens, &l_field_char,
            &l_mon_order, &elim_block_len, &l_nr_vars, &l_nr_gens, &nr_nf,
            &l_ht_size, &l_nr_threads, &l_max_nr_pairs, &reset_ht,
            &l_la_option, &use_signatures, &l_reduce_gb, &truncate_lifting,
            &l_info_level);
    if (res == -1) {
        free(invalid_gens);
        goto fail;
    }
    if (check_and_set_meta_data(st, lens, exps, cfs, invalid_gens,
                l_field_char, l_mon_order, elim_block_len, l_nr_vars,
                l_nr_gens, nr_nf, l_ht_size, l_nr_threads, l_max_nr_pairs,
                reset_ht, l_la_option, use_signatures, l_reduce_gb, pbm_file,
                truncate_lifting, l_info_level)) {
        free(invalid_gens);
        goto fail;
    }

    /* A general block order replaces the single block default.  cmp_blocks
     * reads only the slots below ht->cpos, so the module order keeps the
     * component key it always had and only its ring part changes. */
    if (set_monomial_block_order(st, blk)) {
        free(invalid_gens);
        goto fail;
    }

    /* The pair schedule uses the sum of the block degrees.  A ceiling
     * expressed as a grading heft is valid on that schedule only if the
     * order and grading assign the same weight to every variable. */
    if (stop != NULL && stop->max_degree != NULL && st->bwt != NULL) {
        for (i = 0; i < nr_vars; ++i) {
            if (st->bwt[i] != vhdeg[i]) {
                fprintf(ERRSTREAM, "A degree limit requires the block "
                        "weights to match the grading heft.\n");
                free(invalid_gens);
                goto fail;
            }
        }
    }

    /* this is what makes the hash table a module one; it has to happen
     * before initialize_basis, which is where the table is built */
    st->ncomp = nr_rows;
    st->mord  = sp->base;
    st->mpos  = sp->pos;

    bs_t *bs  = initialize_basis(st, NULL);
    ht_t *bht = bs->ht;

    /* Variable weights, which a weighted block order may already have
     * put here; see res_install_weights. */
    if (res_install_weights(bht, grp)) {
        free(invalid_gens);
        free_shared_hash_data(bht);
        free_basis(&bs);
        goto fail;
    }

    /* Degree shifts of the ambient free module, as heft degrees, which is
     * what ev[DEG] carries.  They are normalized to start at zero because
     * msolve stores these shifts as exponents; a global shift of all row
     * degrees changes neither the module nor its Gröbner basis, only the
     * absolute degrees, which the caller puts back from degshift.
     *
     * An ungraded order puts them in dshift instead, where they reach the
     * degree hd[].deg caches and so the S-pair schedule, but not ev[DEG]
     * and so not a single comparison; see ungraded_order in res.h. */
    deg_t *shift = bht->cshift;
    if (sp->ungraded_order) {
        bht->dshift = (deg_t *)calloc(
                (unsigned long)nr_rows + 1, sizeof(deg_t));
        if (bht->dshift == NULL) {
            free(invalid_gens);
            free_shared_hash_data(bht);
            free_basis(&bs);
            goto fail;
        }
        shift = bht->dshift;
    }
    for (i = 0; i < nr_rows; ++i) {
        shift[i+1] = module_row_heft(grp, rowmd + (int64_t)i * glen);
    }

    import_module_input_data(bs, st, 0, st->ngens_input,
            lens, exps, comps, cfs, invalid_gens);

    /* The concatenation has done its job; nothing below reads the input
     * arrays again, and on a quotient over a large module this is the
     * biggest single allocation the import makes. */
    free(mi->mlens);  mi->mlens  = NULL;
    free(mi->mexps);  mi->mexps  = NULL;
    free(mi->mcomps); mi->mcomps = NULL;
    free(mi->mcfs);   mi->mcfs   = NULL;
    lens = exps = comps = NULL;
    cfs  = NULL;

    print_initial_statistics(VERBSTREAM, st);

    calculate_divmask(bht);

    sort_r(bs->hm, (unsigned long)bs->ld, sizeof(hm_t *),
            initial_input_cmp, bht);
    normalize_initial_basis(bs, st->fc);

    /* A degree ceiling.  The caller's multidegree is on the caller's own
     * scale and the computation runs on the normalized one, so subtract
     * what the rows were shifted by; and the schedule is by heft, so the
     * ceiling that reaches the round loop is a heft degree.  See
     * res_stop_t for why the coarsening is the safe direction.
     *
     * A ceiling at or below the shift leaves the round loop nothing it
     * could ever select.  That is refused rather than answered with the
     * input generators, because the only way to ask for it is to have the
     * scale wrong -- forgetting the degree shift, or handing over a heft
     * where a multidegree was wanted.
     *
     * And a ceiling only says what it appears to say about a *homogeneous*
     * computation.  For inhomogeneous input the degree the round loop
     * schedules by is a sugar degree that can fall -- which is what
     * md->min_deg_in_first_deg_fall is there to notice -- so "complete
     * through degree d" is not a true statement about the result.  Refused,
     * rather than silently meaning something else. */
    if (stop != NULL && stop->max_degree != NULL) {
        const __int128 h = res_heft_dot(grp, stop->max_degree)
            - res_heft_dot(grp, mi->degshift);
        if (!st->homogeneous) {
            fprintf(ERRSTREAM, "A degree limit needs homogeneous input: the "
                    "degree an inhomogeneous computation schedules by is a "
                    "sugar degree and can fall, so a ceiling on it does not "
                    "mean the basis is complete through that degree.\n");
            free(invalid_gens);
            free_shared_hash_data(bht);
            free_basis(&bs);
            goto fail;
        }
        if (h <= 0) {
            fprintf(ERRSTREAM, "The degree limit is at or below the degree "
                    "of the lightest generator of the ambient free module, "
                    "so no S-pair could be selected.\n");
            free(invalid_gens);
            free_shared_hash_data(bht);
            free_basis(&bs);
            goto fail;
        }
        st->max_gb_degree = (deg_t)(h > (int64_t)INT32_MAX ? INT32_MAX : h);
    }

    /* A syzygy limit only means anything where there is an adjoined block
     * to read relations off, which the caller says by passing its lower
     * boundary; everywhere else the round loop has nothing to count. */
    if (stop != NULL && stop->syz_limit > 0 && syz_comp_lo > 0) {
        st->syz_limit   = stop->syz_limit;
        st->syz_comp_lo = syz_comp_lo;
    }

    int32_t err = 0;
    bs_t *gb = NULL;

    if (sat == NULL) {
        gb = core_gba(bs, st, &err, (len_t)field_char);
    } else {
        /* f is a ring element, so it imports at component 0 exactly as a
         * quotient's generators do, but into a basis of its own: what
         * core_f4sat keeps in there is f together with the multipliers it
         * has already multiplied f by, and it grows as the quotient basis
         * of the current in(M) does.  The import reports the number of
         * generators and the homogeneity of what it just read, and both
         * of those are statements about the whole computation here: the
         * caller's input is what st->ngens has to keep counting, and a
         * computation is homogeneous only if f is homogeneous too, since
         * every product f*m is a term of the matrices the rounds build. */
        bs_t *satbs = initialize_basis(st, bht);
        int32_t *satcomps = calloc((size_t)sat->lens[0], sizeof(*satcomps));
        if (satbs == NULL || satcomps == NULL) {
            free(satcomps);
            free(invalid_gens);
            free_shared_hash_data(bht);
            free_basis(&bs);
            free_basis(&satbs);
            goto fail;
        }
        const int32_t ngens_kept  = st->ngens;
        const int32_t ninput_kept = st->ngens_input;
        const int32_t homog_kept  = st->homogeneous;

        import_module_input_data(satbs, st, 0, sat->nr_gens,
                sat->lens, sat->exps, satcomps, sat->cfs, NULL);
        free(satcomps);

        st->homogeneous = homog_kept && st->homogeneous;
        st->ngens       = ngens_kept;
        st->ngens_input = ninput_kept;

        if (satbs->ld < 1) {
            fprintf(ERRSTREAM, "The polynomial to saturate by is zero.\n");
            free(invalid_gens);
            free_shared_hash_data(bht);
            free_basis(&bs);
            free_basis(&satbs);
            goto fail;
        }
        /* as in msolve.c: the input element is fixed in the basis of
         * multipliers, it is not a basis element to be reduced */
        satbs->lml = satbs->ld;
        for (i = 0; i < satbs->lml; ++i) {
            satbs->lmps[i] = (bl_t)i;
        }

        /* core_f4sat releases the basis of multipliers itself, with
         * free_basis_elements followed by free_basis_without_hash_table,
         * so there is nothing to free here on the way out. */
        if (core_f4sat(bs, satbs, st, &err) && err == 0) {
            gb = bs;
        }
    }

    free(invalid_gens);

    if (gb == NULL || err > 0) {
        fprintf(ERRSTREAM, "Module %s computation failed.\n",
                sat == NULL ? "Groebner basis" : "saturation");
        mi->gb = gb;
        goto fail;
    }

    mi->gb = gb;

    return 0;

fail:
    module_input_clear(mi);

    return 1;
}

/* Frames and resolutions are graded objects: every degree they report,
 * and the whole degree by degree schedule the differential runs on, is
 * meaningless if the input is not homogeneous.  A module Gröbner basis is
 * not, which is why this guard sits here rather than in
 * module_gb_from_input.  st->homogeneous is set by
 * import_module_input_data and already accounts for the component shifts. */
static int module_input_is_graded(
        const module_input_t * const mi
        )
{
    if (mi->st->homogeneous && mi->graded) {
        return 1;
    }
    fprintf(ERRSTREAM, "The input is not homogeneous, so it has no graded "
            "free resolution; check the degree shifts of the ambient free "
            "module%s.\n", mi->grp->simple
            ? "" : " and the degrees of the variables");

    return 0;
}

void free_module_f4_result_data(
        void (*freep) (void *),
        int32_t **blen,
        int32_t **bexp,
        int32_t **bcomp,
        void **bcf
        )
{
    if (*blen != NULL) {
        (*freep)(*blen);
        *blen = NULL;
    }
    if (*bexp != NULL) {
        (*freep)(*bexp);
        *bexp = NULL;
    }
    if (*bcomp != NULL) {
        (*freep)(*bcomp);
        *bcomp = NULL;
    }
    if (*bcf != NULL) {
        (*freep)(*bcf);
        *bcf = NULL;
    }
}

int64_t export_module_f4_blocks(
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
        const mo_block_t * const blk,
        const res_strat_t * const strat,
        const res_grading_t * const grading,
        const res_stop_t * const stop,
        const res_quot_t * const quot,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t reduce_gb,
        const int32_t info_level
        )
{
    int64_t nterms = 0;
    module_input_t mi;

    *bld   = 0;
    *blen  = NULL;
    *bexp  = NULL;
    *bcomp = NULL;
    *bcf   = NULL;

    if (module_gb_from_input(&mi, lens, exps, comps, cfs, row_degs,
                field_char, mon_order, blk, strat, 0 /* no resolution follows */,
                grading, stop, quot, NULL, 0, nr_vars, nr_rows,
                nr_gens, ht_size, nr_threads, max_nr_pairs, la_option,
                reduce_gb, info_level)) {
        return 0;
    }

    nterms = export_module_data(
            bld, blen, bexp, bcomp, bcf, mallocp, mi.gb, mi.gb->ht, mi.st,
            0 /* the component 0 elements are the caller's own J */);

    module_input_clear(&mi);

    return nterms;
}

/* The single block order is the general one with no block description. */
int64_t export_module_f4(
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
        const res_strat_t * const strat,
        const res_grading_t * const grading,
        const res_stop_t * const stop,
        const res_quot_t * const quot,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t reduce_gb,
        const int32_t info_level
        )
{
    return export_module_f4_blocks(mallocp, bld, blen, bexp, bcomp, bcf,
            lens, exps, comps, cfs, row_degs, field_char, mon_order, NULL,
            strat, grading, stop, quot, nr_vars, nr_rows, nr_gens, ht_size,
            nr_threads, max_nr_pairs, la_option, reduce_gb, info_level);
}

/* --------------------------------------------------------------------- *
 *  Saturation of a submodule
 * --------------------------------------------------------------------- */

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
        const res_strat_t * const strat,
        const res_grading_t * const grading,
        const res_stop_t * const stop,
        const res_quot_t * const quot,
        const res_sat_t * const sat,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t reduce_gb,
        const int32_t info_level
        )
{
    int64_t nterms = 0;
    module_input_t mi;

    *bld   = 0;
    *blen  = NULL;
    *bexp  = NULL;
    *bcomp = NULL;
    *bcf   = NULL;

    if (sat == NULL) {
        fprintf(ERRSTREAM, "No polynomial to saturate by; for a Groebner "
                "basis of the input use export_module_f4.\n");
        return 0;
    }

    if (module_gb_from_input(&mi, lens, exps, comps, cfs, row_degs,
                field_char, mon_order, NULL, strat, 0 /* no resolution follows */,
                grading, stop, quot, sat, 0, nr_vars, nr_rows,
                nr_gens, ht_size, nr_threads, max_nr_pairs, la_option,
                reduce_gb, info_level)) {
        return 0;
    }

    nterms = export_module_data(
            bld, blen, bexp, bcomp, bcf, mallocp, mi.gb, mi.gb->ht, mi.st,
            /* J : f^oo is larger than J in general, and all r copies of
             * each of its elements are owed to the caller */
            quot != NULL ? (len_t)nr_rows : 0);

    module_input_clear(&mi);

    return nterms;
}

/* --------------------------------------------------------------------- *
 *  Schreyer frame of a presentation matrix
 * --------------------------------------------------------------------- */

void free_module_frame_result_data(
        void (*freep) (void *),
        int32_t **betti
        )
{
    if (*betti != NULL) {
        (*freep)(*betti);
        *betti = NULL;
    }
}

int64_t export_module_frame(
        void *(*mallocp) (size_t),
        int32_t *nlevels,
        int32_t *maxdeg,
        int32_t **betti,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t * const strat,
        const res_grading_t * const grading,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t max_level,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        )
{
    /* With no truncation the two calls count exactly the same levels.
     * This also lets a frame query count a quadratic initial ideal
     * without storing its generators at every level. */
    if (max_level == 0) {
        return export_module_betti(mallocp, nlevels, maxdeg, NULL,
                betti, NULL, NULL, NULL, NULL, NULL, NULL,
                lens, exps, comps, cfs, row_degs, field_char, mon_order,
                strat, grading, nr_vars, nr_rows, nr_gens, 0, 0, 0,
                ht_size, nr_threads, max_nr_pairs, la_option, info_level);
    }

    int64_t nelts = 0;
    module_input_t mi;
    res_frame_t *f = NULL;

    *nlevels = 0;
    *maxdeg  = 0;
    *betti   = NULL;

    /* The frame is read off the lead terms of a *reduced* basis, which are
     * the minimal generators of the module of lead terms; a non-reduced
     * basis would carry redundant elements into level 1 and inflate every
     * level above it. */
    if (module_gb_from_input(&mi, lens, exps, comps, cfs, row_degs,
                field_char, mon_order, NULL, strat, 1 /* a resolution follows */,
                grading, NULL, NULL, NULL, 0, nr_vars, nr_rows,
                nr_gens, ht_size, nr_threads, max_nr_pairs, la_option,
                1 /* reduce */, info_level)) {
        return 0;
    }

    ht_t *bht = mi.gb->ht;

    if (!module_input_is_graded(&mi)) {
        module_input_clear(&mi);
        return 0;
    }

    f = res_frame_new(mi.grp, mi.st, max_level);
    if (f == NULL) {
        fprintf(ERRSTREAM, "Could not set up the Schreyer frame.\n");
        goto cleanup;
    }

    if (res_frame_init(f, mi.gb, bht, mi.rowmd)) {
        goto cleanup;
    }
    nelts = res_frame_complete(f);
    if (nelts < 0 || res_frame_verify(f)) {
        nelts = 0;
        goto cleanup;
    }

    /* Tabulate into plain memory first: mallocp comes without a matching
     * free, so nothing allocated with it may be abandoned on a failure
     * path.  The caller only ever sees a table that is already known
     * good. */
    const deg_t mxd = res_frame_max_hdeg(f);
    if (mxd < 0) {
        fprintf(ERRSTREAM, "A frame has a negative maximum degree.\n");
        nelts = 0;
        goto cleanup;
    }
    const size_t nrows = (size_t)f->nlv;
    const size_t ncols = (size_t)mxd + 1;
    if (ncols > SIZE_MAX / sizeof(int32_t)
            || nrows > SIZE_MAX / (ncols * sizeof(int32_t))) {
        fprintf(ERRSTREAM, "The frame rank table is too large to allocate.\n");
        nelts = 0;
        goto cleanup;
    }
    const size_t tsz = nrows * ncols * sizeof(int32_t);
    int32_t *tmp = (int32_t *)malloc(tsz);
    if (tmp == NULL || res_frame_betti(f, tmp, mxd) != nelts) {
        fprintf(ERRSTREAM, "Frame ranks do not add up to the frame size.\n");
        free(tmp);
        nelts = 0;
        goto cleanup;
    }

    int32_t *tab = (int32_t *)(*mallocp)(tsz);
    if (tab == NULL) {
        free(tmp);
        nelts = 0;
        goto cleanup;
    }
    memcpy(tab, tmp, tsz);
    free(tmp);

    *nlevels = (int32_t)f->nlv;
    *maxdeg  = (int32_t)mxd;
    *betti   = tab;

cleanup:
    res_frame_free(&f);
    module_input_clear(&mi);

    return nelts;
}

/* --------------------------------------------------------------------- *
 *  Nonminimal free resolutions and syzygies
 * --------------------------------------------------------------------- */

void free_module_resolution_result_data(
        void (*freep) (void *),
        int32_t **ranks,
        int32_t **degs,
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf
        )
{
    if (*ranks != NULL) {
        (*freep)(*ranks);
        *ranks = NULL;
    }
    if (*degs != NULL) {
        (*freep)(*degs);
        *degs = NULL;
    }
    if (*dlen != NULL) {
        (*freep)(*dlen);
        *dlen = NULL;
    }
    if (*dexp != NULL) {
        (*freep)(*dexp);
        *dexp = NULL;
    }
    if (*dcomp != NULL) {
        (*freep)(*dcomp);
        *dcomp = NULL;
    }
    if (*dcf != NULL) {
        (*freep)(*dcf);
        *dcf = NULL;
    }
}

/* Write the columns of one differential level into preallocated arrays. */
static int64_t export_differential_columns(
        const res_diff_t * const rd,
        const len_t level,
        int32_t *dlen,
        int32_t *dexp,
        int32_t *dcomp,
        int32_t *dcf
        )
{
    const res_frame_t * const f = rd->f;
    const len_t nv = f->ht->nv;
    int64_t nterms = 0;

    for (len_t k = 0; k < f->lv[level].ld; ++k) {
        const res_dpoly_t * const p = rd->d[level] + k;
        dlen[k] = (int32_t)p->len;
        for (len_t t = 0; t < p->len; ++t) {
            const exp_t * const ev = f->ht->ev[p->mon[t]];
            for (len_t j = 1; j <= nv; ++j) {
                *dexp++ = (int32_t)ev[j];
            }
            dcomp[nterms] = p->pos[t] + 1;
            dcf[nterms] = (int32_t)p->cf[t];
            nterms++;
        }
    }
    return nterms;
}

/* The resolution has been computed and checked; the sizes are exact. */
static int64_t export_resolution_data(
        void *(*mallocp) (size_t),
        int32_t *nlevels,
        int32_t **ranks,
        int32_t **degs,
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf,
        const res_diff_t * const rd,
        const len_t nv
        )
{
    len_t i, k;

    const res_frame_t * const f = rd->f;
    const len_t nlv = f->nlv;

    int64_t ngens = 0, ncols = 0, nterms = 0;
    for (i = 0; i < nlv; ++i) {
        ngens += (int64_t)f->lv[i].ld;
        if (i == 0) {
            continue;
        }
        ncols += (int64_t)f->lv[i].ld;
        for (k = 0; k < f->lv[i].ld; ++k) {
            nterms += (int64_t)rd->d[i][k].len;
        }
    }

    if (nterms > (int64_t)INT32_MAX / (nv > 0 ? (int64_t)nv : 1)) {
        fprintf(ERRSTREAM,
                "The resolution is too large to store in flat arrays.\n");
        return 0;
    }

    const size_t nt = (size_t)(nterms > 0 ? nterms : 1);
    const size_t sizes[6] = {
        (size_t)nlv * sizeof(int32_t),
        (size_t)ngens * sizeof(int32_t),
        (size_t)(ncols > 0 ? ncols : 1) * sizeof(int32_t),
        nt * (size_t)nv * sizeof(int32_t),
        nt * sizeof(int32_t),
        nt * sizeof(int32_t)
    };
    void *arrays[6] = {NULL};
    const int alloc_failed = module_alloc_arrays(mallocp, 6, sizes, arrays);
    int32_t *rk = *ranks = arrays[0];
    int32_t *dg = *degs  = arrays[1];
    int32_t *dl = *dlen  = arrays[2];
    int32_t *de = *dexp  = arrays[3];
    int32_t *dc = *dcomp = arrays[4];
    int32_t *cf = *dcf   = arrays[5];
    if (alloc_failed) {
        return 0;
    }

    int64_t cg = 0, cl = 0, ct = 0;

    for (i = 0; i < nlv; ++i) {
        rk[i] = (int32_t)f->lv[i].ld;
        for (k = 0; k < f->lv[i].ld; ++k) {
            dg[cg++] = (int32_t)f->lv[i].elts[k].hdeg;
        }
    }
    for (i = 1; i < nlv; ++i) {
        ct += export_differential_columns(rd, i, dl + cl,
                de + ct * nv, dc + ct, cf + ct);
        cl += f->lv[i].ld;
    }

    *nlevels = (int32_t)nlv;

    return nterms;
}

/* A homogeneous presentation splits, after graded changes of basis,
 * into a minimal presentation and redundant columns. The latter give
 * free kernel generators in the degrees of those columns. The former
 * needs precisely the degrees in homological level 2 of the cokernel's
 * minimal Betti table. Hence a graph basis through the larger of these
 * degrees generates the kernel, even if higher degrees change its
 * Gröbner basis. Look for the quadratic trinomials that occur in
 * Plücker presentations, where the Betti calculation can use symmetry. */
static int input_syzygy_degree_bound(
        int32_t *degree_bound,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,
        const int32_t nr_vars,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option
        )
{
    /* Match the variable range of res_action_find. This is a cost
     * heuristic only. The degree bound comes from exact ranks over
     * the input field even when no symmetry can be certified. */
    if (nr_vars < 6 || nr_vars > 63 || nr_gens < 3
            || field_char < 2 || field_char > INT32_MAX
            || mon_order != 0 || la_option < 0 || la_option > 2) {
        return 0;
    }
    for (int32_t i = 0; i < nr_gens; ++i) {
        if (lens[i] != 3) {
            return 0;
        }
    }
    for (size_t t = 0; t < (size_t)nr_gens * 3; ++t) {
        int32_t degree = 0;
        for (int32_t j = 0; j < nr_vars; ++j) {
            const int32_t e = exps[t * (size_t)nr_vars + (size_t)j];
            if (e != 0 && e != 1) {
                return 0;
            }
            degree += e;
        }
        if (degree != 2) {
            return 0;
        }
    }

    int32_t nlevels = 0, maxdeg = 0, shift = 0;
    int32_t *betti = NULL;
    const int64_t result = export_module_betti(malloc, &nlevels, &maxdeg,
            &shift, &betti, NULL, NULL, NULL, NULL, NULL, NULL, lens, exps,
            comps, cfs, row_degs, field_char, mon_order, strat, NULL, nr_vars,
            1, nr_gens, 2, 1, 0, ht_size, nr_threads, max_nr_pairs, la_option, 0);
    if (result <= 0 || betti == NULL) {
        free_module_betti_result_data(free, &betti, NULL);
        return 0;
    }
    int32_t degree = 2;
    if (nlevels > 2) {
        const size_t width = (size_t)maxdeg + 1;
        for (int32_t d = maxdeg; d > degree; --d) {
            if (betti[2 * width + (size_t)d] != 0) {
                degree = d;
                break;
            }
        }
    }
    free_module_betti_result_data(free, &betti, NULL);
    if (shift > INT32_MAX - degree) {
        return 0;
    }
    *degree_bound = degree + shift;
    return 1;
}

/* --- syzygies of the input generators -------------------------------- *
 *
 * The graph module trick.  Adjoin one new component per input generator
 * and one extra term e_{nr_rows+j} to generator j; under position over
 * term with the original components first, an element of the Gröbner
 * basis whose original components all vanish is exactly a relation among
 * the generators, read off its new components.  No frame and no
 * differential are involved -- this is a module Gröbner basis and nothing
 * else, which is the whole reason msolve can do it at all despite
 * discarding the change of basis from the input to the Gröbner basis. */
static int64_t module_syz_of_input(
        void *(*mallocp) (size_t),
        int32_t *nlevels,
        int32_t **ranks,
        int32_t **degs,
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
        const res_strat_t * const strat,
        const res_grading_t * const grading,
        const res_stop_t *stop,
        const res_quot_t * const quot,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level,
        const int32_t max_level,
        const int generators_only,
        int32_t *kernel_rank
        )
{
    int32_t i, j;
    int64_t t, nterms = 0;
    module_input_t mi;

    int32_t *lens2 = NULL, *exps2 = NULL, *comps2 = NULL, *cfs2 = NULL;
    int32_t *rdeg  = NULL, *sylen = NULL;
    int64_t *syidx = NULL;
    res_dgrp_t *grp = NULL;

    if (kernel_rank != NULL) {
        *kernel_rank = -1;
    }
    memset(&mi, 0, sizeof(module_input_t));

    if (nr_rows < 1 || nr_gens < 1 || nr_vars < 1) {
        fprintf(ERRSTREAM, "Empty module input.\n");
        return 0;
    }

    if (lens == NULL) {
        fprintf(ERRSTREAM, "Missing generator lengths.\n");
        return 0;
    }
    if ((uint64_t)nr_rows + (uint64_t)nr_gens > EXP_MAX) {
        fprintf(ERRSTREAM, "The graph module has more components than the "
                "exponent table can represent.\n");
        return 0;
    }

    /* The grading is needed here, before the Gröbner basis, because the
     * adjoined component of generator j carries that generator's own
     * multidegree and there is nowhere else to compute it. */
    grp = res_dgrp_of_grading(grading, nr_vars);
    if (grp == NULL) {
        return 0;
    }
    const len_t glen = grp->len;

    int64_t nt = 0;
    for (i = 0; i < nr_gens; ++i) {
        if (lens[i] < 0 || (lens[i] == 0 && col_degs == NULL)) {
            fprintf(ERRSTREAM, "Generator %d has no terms.\n", i);
            goto cleanup;
        }
        nt += lens[i];
        if (nt > INT32_MAX - nr_gens) {
            fprintf(ERRSTREAM, "The graph module is too large to index.\n");
            goto cleanup;
        }
    }
    if (nt > 0 && (exps == NULL || comps == NULL || cfs == NULL)) {
        fprintf(ERRSTREAM, "Missing sparse module input.\n");
        goto cleanup;
    }
    for (t = 0; t < nt; ++t) {
        if (comps[t] < 1 || comps[t] > nr_rows) {
            fprintf(ERRSTREAM, "Term %ld has component %d, outside the range "
                    "1 to %d.\n", (long)t, comps[t], nr_rows);
            goto cleanup;
        }
    }

    const int32_t nr2 = nr_rows + nr_gens;
    const int64_t nt2 = nt + nr_gens;
    if ((uint64_t)nt2 > SIZE_MAX / sizeof(int32_t)
            || (uint64_t)nt2 > SIZE_MAX / (uint64_t)nr_vars
                / sizeof(int32_t)
            || (uint64_t)nr2 > SIZE_MAX / glen / sizeof(int32_t)) {
        fprintf(ERRSTREAM, "The graph module is too large to allocate.\n");
        goto cleanup;
    }

    /* Explicit limits describe the graph computation itself. Preserve
     * those semantics even when the caller only needs generators. */
    res_stop_t inferred = res_stop_none();
    int32_t degree_bound;
    if (generators_only && max_level == 2 && nr_rows == 1
            && grading == NULL && quot == NULL
            && (stop == NULL || (stop->max_degree == NULL
                    && stop->syz_limit <= 0 && stop->syz_rows <= 0))
            && input_syzygy_degree_bound(&degree_bound, lens, exps, comps,
                cfs, row_degs, field_char, mon_order, strat, nr_vars,
                nr_gens, ht_size, nr_threads, max_nr_pairs, la_option)) {
        inferred.max_degree = &degree_bound;
        stop = &inferred;
    }

    lens2  = (int32_t *)malloc((unsigned long)nr_gens * sizeof(int32_t));
    exps2  = (int32_t *)calloc(
            (size_t)nt2 * (size_t)nr_vars,
            sizeof(int32_t));
    comps2 = (int32_t *)malloc(
            (size_t)nt2 * sizeof(int32_t));
    cfs2   = (int32_t *)malloc(
            (size_t)nt2 * sizeof(int32_t));
    rdeg   = (int32_t *)calloc(
            (unsigned long)nr2 * (unsigned long)glen, sizeof(int32_t));
    if (lens2 == NULL || exps2 == NULL || comps2 == NULL
            || cfs2 == NULL || rdeg == NULL) {
        goto cleanup;
    }

    /* Row degrees are passed through unnormalized; module_gb_from_input
     * applies the same normalization every other entry point gets, so both
     * report the same table. */
    if (row_degs != NULL) {
        memcpy(rdeg, row_degs,
                (unsigned long)nr_rows * (unsigned long)glen * sizeof(int32_t));
    }

    const int32_t *icf = (const int32_t *)cfs;
    int64_t off = 0, off2 = 0;
    for (i = 0; i < nr_gens; ++i) {
        lens2[i] = lens[i] + 1;
        /* the generator's multidegree, read off its first term; for the
         * graded input this machinery is about, every term agrees */
        int32_t * const degree = rdeg + (int64_t)(nr_rows + i) * glen;
        if (col_degs != NULL) {
            memcpy(degree, col_degs + (int64_t)i * glen,
                    (size_t)glen * sizeof(int32_t));
        } else if (module_term_multidegree(grp, degree, exps + off * nr_vars,
                    rdeg + (int64_t)(comps[off] - 1) * glen)) {
            goto cleanup;
        }

        for (t = 0; t < lens[i]; ++t) {
            for (j = 0; j < nr_vars; ++j) {
                exps2[(off2 + t) * nr_vars + j] = exps[(off + t) * nr_vars + j];
            }
            comps2[off2 + t] = comps[off + t];
            cfs2[off2 + t]   = icf[off + t];
        }
        /* ... and the tautological term e_{nr_rows + i} */
        comps2[off2 + lens[i]] = nr_rows + i + 1;
        cfs2[off2 + lens[i]]   = 1;

        off  += lens[i];
        off2 += lens2[i];
    }

    if (module_gb_from_input(&mi, lens2, exps2, comps2, cfs2, rdeg,
                field_char, mon_order, NULL, strat, 1 /* a resolution follows */,
                grading, stop, quot, NULL, nr_rows, nr_vars, nr2,
                nr_gens, ht_size, nr_threads, max_nr_pairs, la_option,
                1 /* reduce */, info_level)) {
        goto cleanup;
    }
    if (!module_input_is_graded(&mi)) {
        goto cleanup;
    }

    bs_t * const gb = mi.gb;
    md_t * const st = mi.st;
    ht_t *bht       = gb->ht;

    /* At the level bound only injectivity matters. The reduced graph basis
     * already contains the kernel, so its leading components suffice. */
    if (kernel_rank != NULL && dlen == NULL) {
        *kernel_rank = count_syzygies(gb, nr_rows);
        goto cleanup;
    }

    /* pick out the elements supported in the adjoined components */
    sylen = (int32_t *)malloc(
            (unsigned long)(gb->lml > 0 ? gb->lml : 1) * sizeof(int32_t));
    syidx = (int64_t *)malloc(
            (unsigned long)(gb->lml > 0 ? gb->lml : 1) * sizeof(int64_t));
    if (sylen == NULL || syidx == NULL) {
        goto cleanup;
    }

    /* Keep only the first syz_rows rows of the syzygy matrix, i.e. only
     * the terms sitting in the first syz_rows adjoined components.  This
     * is a projection of each syzygy onto those coordinates, so a column
     * whose every term is dropped is the zero syzygy and goes with them.
     * 0 keeps everything, and so does any bound at or above nr_gens. */
    const int32_t syrows =
        (stop != NULL && stop->syz_rows > 0 && stop->syz_rows < nr_gens)
        ? stop->syz_rows : nr_gens;
    /* The round loop has already stopped on this, so what is left here is
     * to report no more than was asked for: the basis it stopped with can
     * hold one or two syzygies past the limit, the last round having
     * produced several at once. */
    const int32_t sylimit =
        (stop != NULL && stop->syz_limit > 0) ? stop->syz_limit : INT32_MAX;

    int32_t nsyz = 0;
    int64_t syterms = 0;
    for (i = 0; i < (int32_t)gb->lml && nsyz < sylimit; ++i) {
        const bl_t bi   = gb->lmps[i];
        const hm_t *hm  = gb->hm[bi];
        if (hm == NULL) {
            continue;
        }
        /* Position over term puts the original components first, so the
         * lead term alone would decide.  Every term is looked at anyway:
         * that turns "the original components vanish" from something
         * inferred from the order into something seen, and it is exactly
         * the statement that this column is a relation among the
         * generators, which is why the syzygies of the input need no
         * separate d_1 o d_2 = 0 check. */
        int pure = 1;
        int32_t klen = 0;
        for (t = 0; t < (int64_t)hm[LENGTH]; ++t) {
            const int32_t c = (int32_t)bht->ev[hm[OFFSET+t]][bht->cpos];
            if (c <= nr_rows) {
                pure = 0;
                break;
            }
            if (c - nr_rows <= syrows) {
                klen++;
            }
        }
        if (!pure || klen == 0) {
            continue;
        }
        syidx[nsyz] = bi;
        sylen[nsyz] = klen;
        syterms    += (int64_t)klen;
        nsyz++;
    }

    const int32_t nlv = (max_level == 1 || nsyz == 0) ? 2 : 3;
    if (nlv == 2) {
        syterms = 0;
        nsyz    = 0;
    }

    /* Iterated input resolutions already own d_1 and its degrees. They
     * need only the kernel columns and their count from this call. */
    nterms = kernel_rank != NULL ? syterms : nt + syterms;
    if (nterms > (int64_t)INT32_MAX / (int64_t)nr_vars) {
        fprintf(ERRSTREAM,
                "The resolution is too large to store in flat arrays.\n");
        nterms = 0;
        goto cleanup;
    }

    const int64_t ngens = kernel_rank != NULL ? 0 : (int64_t)nr_rows + nr_gens + nsyz;
    const int64_t ncols = kernel_rank != NULL ? nsyz : (int64_t)nr_gens + nsyz;

    const size_t sizes[6] = {
        kernel_rank == NULL ? (size_t)nlv * sizeof(int32_t) : 0,
        (size_t)ngens * sizeof(int32_t),
        (size_t)ncols * sizeof(int32_t),
        (size_t)nterms * (size_t)nr_vars * sizeof(int32_t),
        (size_t)nterms * sizeof(int32_t),
        (size_t)nterms * sizeof(int32_t)
    };
    void *arrays[6] = {NULL};
    const int alloc_failed = module_alloc_arrays(mallocp, 6, sizes, arrays);
    if (kernel_rank == NULL) {
        *ranks = arrays[0];
        *degs = arrays[1];
    }
    int32_t *dg = arrays[1];
    int32_t *dl = *dlen  = arrays[2];
    int32_t *de = *dexp  = arrays[3];
    int32_t *dc = *dcomp = arrays[4];
    int32_t *cf = *dcf   = arrays[5];
    if (alloc_failed) {
        nterms = 0;
        goto cleanup;
    }

    int64_t cg = 0, cl = 0, ce = 0, cc = 0;
    if (kernel_rank == NULL) {
        (*ranks)[0] = nr_rows;
        (*ranks)[1] = nr_gens;
        if (nlv == 3) {
            (*ranks)[2] = nsyz;
        }
        /* The normalized heft degrees, as in the rest of this interface. */
        for (i = 0; i < nr2; ++i) {
            dg[cg++] = module_row_heft(grp, mi.rowmd + (int64_t)i * glen);
        }

        /* d_1 is the caller's matrix, only reduced into [0, p). */
        const uint32_t fc = st->fc;
        off = 0;
        for (i = 0; i < nr_gens; ++i) {
            dl[cl++] = lens[i];
            for (t = 0; t < lens[i]; ++t) {
                for (j = 0; j < nr_vars; ++j) {
                    de[ce++] = exps[(off + t) * nr_vars + j];
                }
                dc[cc] = comps[off + t];
                cf[cc] = reduce_signed_coefficient(icf[off + t], fc);
                cc++;
            }
            off += lens[i];
        }
    }

    /* d_2 is the syzygies, with the adjoined components folded back onto
     * the generators they index.  The generator degree is read off the
     * lead term even when syrows drops it: the input is graded, so every
     * term of a syzygy carries the same heft degree, component shifts
     * included, and that is what the projection preserves. */
    for (i = 0; i < nsyz; ++i) {
        const hm_t *hm = gb->hm[syidx[i]];
        if (kernel_rank == NULL) {
            dg[cg++] = (int32_t)bht->hd[hm[OFFSET]].deg;
        }
        dl[cl++] = sylen[i];
        for (t = 0; t < (int64_t)hm[LENGTH]; ++t) {
            const exp_t * const ev = bht->ev[hm[OFFSET+t]];
            if ((int32_t)ev[bht->cpos] - nr_rows > syrows) {
                continue;
            }
            for (j = 1; j <= nr_vars; ++j) {
                de[ce++] = (int32_t)ev[j];
            }
            dc[cc] = (int32_t)ev[bht->cpos] - nr_rows;
            switch (st->ff_bits) {
                case 8:
                    cf[cc] = (int32_t)gb->cf_8[hm[COEFFS]][t];
                    break;
                case 16:
                    cf[cc] = (int32_t)gb->cf_16[hm[COEFFS]][t];
                    break;
                default:
                    cf[cc] = (int32_t)gb->cf_32[hm[COEFFS]][t];
                    break;
            }
            cc++;
        }
    }

    if (kernel_rank != NULL) {
        *kernel_rank = nsyz;
    } else {
        *nlevels = nlv;
    }

cleanup:
    free(lens2);
    free(exps2);
    free(comps2);
    free(cfs2);
    free(rdeg);
    free(sylen);
    free(syidx);
    res_dgrp_free(&grp);
    module_input_clear(&mi);

    return nterms;
}

int64_t export_module_resolution(
        void *(*mallocp) (size_t),
        int32_t *nlevels,
        int32_t **ranks,
        int32_t **degs,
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
        const res_strat_t * const strat,
        const res_grading_t * const grading,
        const res_stop_t * const stop,
        const res_quot_t * const quot,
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
        )
{
    int64_t nterms = 0;
    module_input_t mi;
    res_frame_t *f = NULL;
    res_diff_t *rd = NULL;

    memset(&mi, 0, sizeof(module_input_t));

    *nlevels = 0;
    *ranks   = NULL;
    *degs    = NULL;
    *dlen    = NULL;
    *dexp    = NULL;
    *dcomp   = NULL;
    *dcf     = NULL;

    if (max_level < 0) {
        fprintf(ERRSTREAM, "A negative truncation level makes no sense.\n");
        return 0;
    }

    if (syz_of == RES_SYZ_OF_INPUT || syz_of == RES_SYZ_GENERATORS_OF_INPUT) {
        if (strat != NULL
                && (strat->base != RES_MORD_POT || strat->pos != RES_POS_DOWN)) {
            fprintf(ERRSTREAM, "Input syzygies require position over term "
                    "with smaller components first.\n");
            return 0;
        }
        if (max_level > 2) {
            fprintf(ERRSTREAM, "Syzygies of the input generators stop at "
                    "level 2 in this entry point; use "
                    "export_module_input_resolution for higher levels.\n");
            return 0;
        }
        return module_syz_of_input(mallocp, nlevels, ranks, degs,
                dlen, dexp, dcomp, dcf, lens, exps, comps, cfs, row_degs,
                NULL, field_char, mon_order, strat, grading, stop, quot, nr_vars,
                nr_rows, nr_gens, ht_size, nr_threads, max_nr_pairs,
                la_option, info_level, max_level == 0 ? 2 : max_level,
                syz_of == RES_SYZ_GENERATORS_OF_INPUT, NULL);
    }
    if (syz_of != RES_SYZ_OF_GB) {
        fprintf(ERRSTREAM, "Unknown syzygy flavour %d.\n", syz_of);
        return 0;
    }
    if (quot != NULL) {
        fprintf(ERRSTREAM, "The Schreyer resolution requires a polynomial "
                "ring. Use export_module_input_resolution for a bounded "
                "resolution over a quotient ring.\n");
        return 0;
    }

    /* As for the frame: the lead terms have to be the minimal generators
     * of the module of lead terms, which is what reducing gives. */
    if (module_gb_from_input(&mi, lens, exps, comps, cfs, row_degs,
                field_char, mon_order, NULL, strat, 1 /* a resolution follows */,
                grading, stop, NULL, NULL, 0, nr_vars, nr_rows,
                nr_gens, ht_size, nr_threads, max_nr_pairs, la_option,
                1 /* reduce */, info_level)) {
        return 0;
    }

    ht_t *bht = mi.gb->ht;

    if (!module_input_is_graded(&mi)) {
        module_input_clear(&mi);
        return 0;
    }

    f = res_frame_new(mi.grp, mi.st, max_level);
    if (f == NULL) {
        fprintf(ERRSTREAM, "Could not set up the Schreyer frame.\n");
        goto cleanup;
    }

    if (res_frame_init(f, mi.gb, bht, mi.rowmd)) {
        goto cleanup;
    }
    if (res_frame_complete(f) < 0 || res_frame_verify(f)) {
        goto cleanup;
    }

    rd = res_diff_new(f, mi.st->fc);
    if (rd == NULL) {
        fprintf(ERRSTREAM, "Could not set up the differential.\n");
        goto cleanup;
    }
    if (res_diff_init(rd, mi.gb, bht, mi.st) || res_diff_compute(rd)) {
        goto cleanup;
    }
    if (res_diff_verify(rd, verify != 0)) {
        fprintf(ERRSTREAM, "The computed differential is not a complex.\n");
        goto cleanup;
    }

    nterms = export_resolution_data(mallocp, nlevels, ranks, degs,
            dlen, dexp, dcomp, dcf, rd, (len_t)nr_vars);

cleanup:
    res_diff_free(&rd);
    res_frame_free(&f);
    module_input_clear(&mi);

    return nterms;
}

/* --------------------------------------------------------------------- *
 *  Minimal Betti numbers and Hilbert information
 * --------------------------------------------------------------------- */

void free_module_betti_result_data(
        void (*freep) (void *),
        int32_t **betti,
        int32_t **hilbnum
        )
{
    if (betti != NULL && *betti != NULL) {
        (*freep)(*betti);
        *betti = NULL;
    }
    if (hilbnum != NULL && *hilbnum != NULL) {
        (*freep)(*hilbnum);
        *hilbnum = NULL;
    }
}

void free_module_mtable_data(
        void (*freep) (void *),
        res_mtable_t *mtab
        )
{
    if (mtab == NULL) {
        return;
    }
    if (mtab->degs != NULL) {
        (*freep)(mtab->degs);
        mtab->degs = NULL;
    }
    if (mtab->heft != NULL) {
        (*freep)(mtab->heft);
        mtab->heft = NULL;
    }
    if (mtab->betti != NULL) {
        (*freep)(mtab->betti);
        mtab->betti = NULL;
    }
    if (mtab->hilbnum != NULL) {
        (*freep)(mtab->hilbnum);
        mtab->hilbnum = NULL;
    }
    mtab->ndegs = 0;
}

typedef struct module_betti_output_t module_betti_output_t;
struct module_betti_output_t
{
    void *(*mallocp) (size_t);
    int32_t *nlevels, *maxdeg, *degshift;
    int32_t **betti, **hilbnum;
    int32_t *pdim, *reg, *dimension;
    int64_t *degree;
    res_mtable_t *mtab;
};

static void module_betti_reset(
        const module_betti_output_t * const out
        )
{
    *out->nlevels = 0;
    *out->maxdeg  = 0;
    if (out->degshift != NULL) {
        *out->degshift = 0;
    }
    if (out->betti != NULL) {
        *out->betti = NULL;
    }
    if (out->hilbnum != NULL) {
        *out->hilbnum = NULL;
    }
    if (out->mtab != NULL) {
        memset(out->mtab, 0, sizeof(res_mtable_t));
    }
}

static int module_export_betti_table(
        const module_betti_output_t *out,
        const res_betti_t *bt,
        const int32_t *mdegshift,
        const len_t rlv,
        const int complete,
        const int minimal
        )
{
    const res_frame_t *f = bt->f;
    const size_t nd  = (size_t)bt->maxdeg + 1;
    const size_t tsz = (size_t)rlv * nd * sizeof(int32_t);
    const len_t glen = f->grp->len;
    const __int128 dshift = res_heft_dot(f->grp, mdegshift);
    int32_t xpd = -1, xreg = -1;
    if (out->degshift != NULL && (dshift < INT32_MIN || dshift > INT32_MAX)) {
        fprintf(ERRSTREAM, "The Betti degree shift exceeds int32_t.\n");
        return 1;
    }
    if (out->pdim != NULL || out->reg != NULL) {
        xpd = res_betti_pdim(bt);
        if (out->reg != NULL && xpd >= 0) {
            const __int128 reg = res_betti_reg(bt) + dshift;
            if (reg < INT32_MIN || reg > INT32_MAX) {
                fprintf(ERRSTREAM, "The regularity exceeds int32_t.\n");
                return 1;
            }
            xreg = (int32_t)reg;
        }
    }
    int32_t xdim     = -1;
    int64_t xdeg     = 0;

    if (out->dimension != NULL || out->degree != NULL) {
        if (res_hilbert_invariants(bt->hilb, (len_t)nd, f->ht->nv,
                    &xdim, &xdeg)) {
            return 1;
        }
    }

    const size_t sizes[2] = {
        out->betti != NULL ? tsz : 0,
        out->hilbnum != NULL ? nd * sizeof(int32_t) : 0
    };
    void *arrays[2] = {NULL};
    const int alloc_failed = module_alloc_arrays(out->mallocp, 2, sizes, arrays);
    if (out->betti != NULL) {
        *out->betti = arrays[0];
    }
    if (out->hilbnum != NULL) {
        *out->hilbnum = arrays[1];
    }
    if (alloc_failed) {
        return 1;
    }

    if (out->betti != NULL) {
        memcpy(*out->betti, minimal ? bt->betti : bt->frame, tsz);
    }
    if (out->hilbnum != NULL) {
        memcpy(*out->hilbnum, bt->hilb, nd * sizeof(int32_t));
    }

    if (out->mtab != NULL) {
        const size_t ndeg = (size_t)bt->ndeg;
        const size_t mtsz = (size_t)rlv * ndeg * sizeof(int32_t);

        if (ndeg > 0) {
            const size_t msizes[4] = {
                ndeg * (size_t)glen * sizeof(int32_t),
                ndeg * sizeof(int32_t),
                mtsz,
                complete ? ndeg * sizeof(int32_t) : 0
            };
            void *marrays[4] = {NULL};
            const int malloc_failed =
                module_alloc_arrays(out->mallocp, 4, msizes, marrays);
            out->mtab->degs    = marrays[0];
            out->mtab->heft    = marrays[1];
            out->mtab->betti   = marrays[2];
            out->mtab->hilbnum = marrays[3];
            if (malloc_failed) {
                return 1;
            }
            memcpy(out->mtab->degs, bt->mdegs, msizes[0]);
            memcpy(out->mtab->betti, minimal ? bt->mbetti : bt->mframe, mtsz);
            if (complete) {
                memcpy(out->mtab->hilbnum, bt->mhilb, msizes[3]);
            }
            for (hl_t u = 0; u < bt->ndeg; ++u) {
                out->mtab->heft[u] = (int32_t)bt->mheft[u];
            }
        }
        out->mtab->nlevels = (int32_t)rlv;
        out->mtab->ndegs   = (int32_t)bt->ndeg;
        out->mtab->dlen    = (int32_t)glen;
        memcpy(out->mtab->degshift, mdegshift, (size_t)glen * sizeof(int32_t));
    }
    if (out->pdim != NULL) {
        *out->pdim = xpd;
    }
    if (out->reg != NULL) {
        *out->reg = xreg;
    }
    if (out->dimension != NULL) {
        *out->dimension = xdim;
    }
    if (out->degree != NULL) {
        *out->degree = xdeg;
    }

    *out->nlevels = (int32_t)rlv;
    *out->maxdeg  = (int32_t)bt->maxdeg;
    if (out->degshift != NULL) {
        *out->degshift = (int32_t)dshift;
    }

    return 0;
}

/* Use one extra level for scalar cancellation. A one-shot call can
 * initialize the differential from its basis if the frame needs it.
 * A handle has already initialized level 1 and supplies its differential. */
static int64_t module_betti_from_frame(
        const module_betti_output_t * const out,
        res_frame_t *f,
        res_diff_t **rd,
        const module_input_t * const mi,
        const int32_t *mdegshift,
        const int32_t max_level,
        const int32_t minimal,
        const int32_t verify
        )
{
    const int frame_complete = res_frame_is_complete(f);
    const int compute_ranks = minimal || out->pdim != NULL || out->reg != NULL;
    const len_t ceiling = max_level > 0 ? (len_t)max_level + 1 : f->nlv;
    if (!frame_complete && (max_level == 0 || ceiling > f->nlv)) {
        fprintf(ERRSTREAM, "The Betti query extends beyond the stored frame.\n");
        return 0;
    }
    const len_t rlv = ceiling < f->nlv ? ceiling : f->nlv;
    const len_t nlv = rlv < f->nlv ? rlv + 1 : rlv;
    const int complete = frame_complete && rlv == f->nlv;
    if (!complete && (out->hilbnum != NULL || out->dimension != NULL
                || out->degree != NULL || out->pdim != NULL || out->reg != NULL)) {
        fprintf(ERRSTREAM, "Invariants of the whole module need a complete "
                "Betti table.\n");
        return 0;
    }
    if (!frame_complete && compute_ranks && rlv == f->nlv) {
        fprintf(ERRSTREAM, "An exact Betti table through level %u needs "
                "one more frame level.\n", (unsigned)(rlv - 1));
        return 0;
    }

    res_betti_t *bt = res_betti_new(f, nlv, compute_ranks, out->mtab != NULL);
    if (bt == NULL) {
        fprintf(ERRSTREAM, "Could not tabulate the frame ranks.\n");
        return 0;
    }
    int64_t nelts = 0;
    const int need_ranks = compute_ranks && nlv > 1;
    const int koszul = need_ranks && !verify && complete && res_betti_koszul(bt);
    if (need_ranks && !koszul && (verify || res_betti_has_scalar_blocks(bt))) {
        if (*rd == NULL && mi != NULL) {
            *rd = res_diff_new(f, mi->st->fc);
            if (*rd == NULL || res_diff_init(*rd, mi->gb, mi->gb->ht, mi->st)) {
                fprintf(ERRSTREAM, "Could not initialize the differential.\n");
                goto cleanup;
            }
        }
        const int ranks_only = mi != NULL && !verify;
        const int sym = ranks_only ? res_betti_symmetric(bt, *rd) : 0;
        if (sym < 0) {
            goto cleanup;
        }
        if (!sym) {
            if (res_diff_compute_prefix(*rd, nlv-1, ranks_only, NULL)) {
                goto cleanup;
            }
            if (res_diff_verify_thru(*rd, nlv-1-ranks_only, verify != 0, 1)) {
                fprintf(ERRSTREAM, "The computed differential is not a "
                        "complex.\n");
                goto cleanup;
            }
            if (res_betti_minimalize(bt, *rd)) {
                goto cleanup;
            }
        }
    }

    if (module_export_betti_table(out, bt, mdegshift, rlv, complete, minimal)) {
        goto cleanup;
    }
    for (len_t lev = 0; lev < nlv; ++lev) {
        nelts += f->lv[lev].ld;
    }

cleanup:
    res_betti_free(&bt);
    return nelts;
}

int64_t export_module_betti(
        void *(*mallocp) (size_t),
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
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t * const strat,
        const res_grading_t * const grading,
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
        )
{
    const module_betti_output_t out = {
        mallocp, nlevels, maxdeg, degshift, betti, hilbnum,
        pdim, reg, dimension, degree, mtab
    };
    module_betti_reset(&out);
    if (max_level < 0) {
        fprintf(ERRSTREAM, "A negative truncation level makes no sense.\n");
        return 0;
    }

    int64_t nelts = 0;
    module_input_t mi;
    res_frame_t *f = NULL;
    res_diff_t *rd = NULL;

    if (module_gb_from_input(&mi, lens, exps, comps, cfs, row_degs,
                field_char, mon_order, NULL, strat, 1 /* a resolution follows */,
                grading, NULL, NULL, NULL, 0, nr_vars, nr_rows,
                nr_gens, ht_size, nr_threads, max_nr_pairs, la_option,
                1 /* reduce */, info_level)) {
        return 0;
    }

    ht_t *bht = mi.gb->ht;

    if (!module_input_is_graded(&mi)) {
        module_input_clear(&mi);
        return 0;
    }

    /* Keep one more level than will be reported so the top Betti
     * numbers include the rank of the differential coming into it. */
    const int32_t limit = max_level > 0 && max_level < INT32_MAX
        ? max_level + 1 : 0;
    f = res_frame_new(mi.grp, mi.st, limit);
    if (f == NULL) {
        fprintf(ERRSTREAM, "Could not set up the Schreyer frame.\n");
        goto cleanup;
    }
    if (res_frame_init(f, mi.gb, bht, mi.rowmd)) {
        goto cleanup;
    }
    if (!max_level && !minimal && pdim == NULL && reg == NULL && !verify) {
        res_betti_t *bt = NULL;
        nelts = res_betti_edges(&bt, f, mtab != NULL);
        if (nelts != 0) {
            if (nelts < 0 || module_export_betti_table(&out, bt, mi.degshift,
                        bt->nlv, 1, 0)) {
                nelts = 0;
            }
            res_betti_free(&bt);
            goto cleanup;
        }
    }
    if (res_frame_complete(f) < 0 || res_frame_verify(f)) {
        goto cleanup;
    }
    nelts = module_betti_from_frame(&out, f, &rd, &mi, mi.degshift,
            max_level, minimal, verify);

cleanup:
    res_diff_free(&rd);
    res_frame_free(&f);
    module_input_clear(&mi);
    return nelts;
}

/* --------------------------------------------------------------------- *
 *  A resolution kept alive
 *
 *  Everything the one shot entry points do in a single call, split at the
 *  one place the work naturally divides: the frame, which is
 *  combinatorial and answers every question about the shape of the
 *  resolution, and the differential, which is where the field arithmetic
 *  is and which nobody should pay for until they ask for a matrix.
 *
 *  The Gröbner basis does not survive res_comp_new.  Level 1 of the
 *  differential is the only thing that ever reads it -- res_frame_init
 *  takes the lead terms and res_diff_init the coefficients -- so both run
 *  eagerly and the basis and its hash table are released before the handle
 *  is returned.  res_diff_init is O(the basis) and buys the caller the
 *  right to hold a large resolution without also holding the Gröbner basis
 *  it came from, which for the inputs this interface exists for is the
 *  bigger of the two.
 * --------------------------------------------------------------------- */

struct res_comp_t
{
    res_dgrp_t  *grp;
    res_frame_t *f;
    res_diff_t  *rd;   /* NULL when there is no level to differentiate */
    int32_t      mdegshift[RES_MTAB_MAXLEN];
};

void res_comp_free(
        res_comp_t **cp
        )
{
    res_comp_t *c = *cp;

    if (c == NULL) {
        return;
    }
    res_diff_free(&c->rd);
    res_frame_free(&c->f);
    res_dgrp_free(&c->grp);
    free(c);
    *cp = NULL;
}

res_comp_t *res_comp_new(
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t * const strat,
        const res_grading_t * const grading,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t max_level,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        )
{
    module_input_t mi;
    res_comp_t *c = NULL;

    memset(&mi, 0, sizeof(module_input_t));

    if (max_level < 0) {
        fprintf(ERRSTREAM, "A negative truncation level makes no sense.\n");
        return NULL;
    }

    /* reduced, as for the frame: the lead terms have to be the minimal
     * generators of the module of lead terms */
    if (module_gb_from_input(&mi, lens, exps, comps, cfs, row_degs,
                field_char, mon_order, NULL, strat, 1 /* a resolution follows */,
                grading, NULL, NULL, NULL, 0, nr_vars, nr_rows,
                nr_gens, ht_size, nr_threads, max_nr_pairs, la_option,
                1 /* reduce */, info_level)) {
        return NULL;
    }

    ht_t * const bht = mi.gb->ht;

    if (!module_input_is_graded(&mi)) {
        goto cleanup;
    }

    c = (res_comp_t *)calloc(1, sizeof(res_comp_t));
    if (c == NULL) {
        goto cleanup;
    }
    memcpy(c->mdegshift, mi.degshift,
            (unsigned long)mi.grp->len * sizeof(int32_t));

    /* The grading group outlives the Gröbner basis: the frame holds a
     * pointer to it and every multidegree the handle reports is a view
     * into a pool it owns, so it moves from mi into the handle here
     * rather than being freed with the rest of the input. */
    c->grp   = mi.grp;
    mi.grp   = NULL;

    c->f = res_frame_new(c->grp, mi.st, max_level);
    if (c->f == NULL) {
        fprintf(ERRSTREAM, "Could not set up the Schreyer frame.\n");
        goto cleanup;
    }

    if (res_frame_init(c->f, mi.gb, bht, mi.rowmd)) {
        goto cleanup;
    }
    if (res_frame_complete(c->f) < 0 || res_frame_verify(c->f)) {
        goto cleanup;
    }

    /* A frame with only level 0 has nothing to differentiate; that is the
     * zero submodule, and a legitimate answer rather than a failure. */
    if (c->f->nlv >= 2) {
        c->rd = res_diff_new(c->f, mi.st->fc);
        if (c->rd == NULL) {
            fprintf(ERRSTREAM, "Could not set up the differential.\n");
            goto cleanup;
        }
        if (res_diff_init(c->rd, mi.gb, bht, mi.st)) {
            goto cleanup;
        }
    }

    module_input_clear(&mi);

    return c;

cleanup:
    res_comp_free(&c);
    module_input_clear(&mi);

    return NULL;
}

int32_t res_comp_nlevels(
        const res_comp_t * const c
        )
{
    if (c == NULL || c->f == NULL || c->f->bad) {
        return 0;
    }

    return (int32_t)c->f->nlv;
}

int32_t res_comp_degshift(
        const res_comp_t * const c
        )
{
    if (c == NULL) {
        return 0;
    }
    const __int128 shift = res_heft_dot(c->grp, c->mdegshift);
    if (shift < INT32_MIN || shift > INT32_MAX) {
        fprintf(ERRSTREAM, "The resolution degree shift exceeds int32_t.\n");
        return 0;
    }
    return (int32_t)shift;
}

int res_comp_is_complete(
        const res_comp_t * const c
        )
{
    if (c == NULL || c->f == NULL) {
        return 0;
    }

    return res_frame_is_complete(c->f);
}

int32_t res_comp_rank(
        const res_comp_t * const c,
        const int32_t level
        )
{
    const int32_t nlv = res_comp_nlevels(c);

    if (level < 0 || level >= nlv) {
        return -1;
    }

    return (int32_t)c->f->lv[level].ld;
}

int res_comp_degrees(
        const res_comp_t * const c,
        const int32_t level,
        int32_t *degs
        )
{
    len_t k;
    const int32_t rk = res_comp_rank(c, level);

    if (rk < 0 || degs == NULL) {
        return 1;
    }
    for (k = 0; k < (len_t)rk; ++k) {
        degs[k] = (int32_t)c->f->lv[level].elts[k].hdeg;
    }

    return 0;
}

int32_t res_comp_glen(
        const res_comp_t * const c
        )
{
    if (c == NULL || c->grp == NULL) {
        return 0;
    }

    return (int32_t)c->grp->len;
}

int res_comp_multidegrees(
        const res_comp_t * const c,
        const int32_t level,
        int32_t *mdegs
        )
{
    len_t k;
    const int32_t rk = res_comp_rank(c, level);

    if (rk < 0 || mdegs == NULL) {
        return 1;
    }

    const res_level_t * const lv = c->f->lv + level;
    const len_t glen = c->grp->len;

    for (k = 0; k < (len_t)rk; ++k) {
        const res_deg_t d = res_dpool_at(lv->degs, k);
        memcpy(mdegs + (int64_t)k * glen, d.e,
                (unsigned long)glen * sizeof(int32_t));
    }

    return 0;
}

int res_comp_multidegshift(
        const res_comp_t * const c,
        int32_t *shift
        )
{
    if (c == NULL || c->grp == NULL || shift == NULL) {
        return 1;
    }
    memcpy(shift, c->mdegshift,
            (unsigned long)c->grp->len * sizeof(int32_t));

    return 0;
}

void free_module_differential_data(
        void (*freep) (void *),
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf
        )
{
    if (dlen != NULL && *dlen != NULL) {
        (*freep)(*dlen);
        *dlen = NULL;
    }
    if (dexp != NULL && *dexp != NULL) {
        (*freep)(*dexp);
        *dexp = NULL;
    }
    if (dcomp != NULL && *dcomp != NULL) {
        (*freep)(*dcomp);
        *dcomp = NULL;
    }
    if (dcf != NULL && *dcf != NULL) {
        (*freep)(*dcf);
        *dcf = NULL;
    }
}

int64_t res_comp_differential(
        void *(*mallocp) (size_t),
        res_comp_t *c,
        const int32_t level,
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf
        )
{
    len_t k;
    int64_t nterms = 0;

    if (dlen == NULL || dexp == NULL || dcomp == NULL || dcf == NULL) {
        return 0;
    }
    *dlen  = NULL;
    *dexp  = NULL;
    *dcomp = NULL;
    *dcf   = NULL;

    const int32_t rk = res_comp_rank(c, level);
    if (rk < 0 || level < 1) {
        fprintf(ERRSTREAM, "There is no differential at level %d; the "
                "resolution has levels 0 to %d.\n",
                level, res_comp_nlevels(c) - 1);
        return 0;
    }
    if (c->rd == NULL || c->rd->bad) {
        fprintf(ERRSTREAM, "The differential is unusable.\n");
        return 0;
    }

    /* the prefix below this level, once; already computed levels cost
     * nothing */
    if (res_diff_compute_thru(c->rd, (len_t)level)) {
        fprintf(ERRSTREAM, "Could not compute the differential up to "
                "level %d.\n", level);
        return 0;
    }
    if (res_diff_verify(c->rd, 0)) {
        fprintf(ERRSTREAM, "The computed differential is not a complex.\n");
        return 0;
    }

    const len_t nv = c->f->ht->nv;

    for (k = 0; k < (len_t)rk; ++k) {
        nterms += (int64_t)c->rd->d[level][k].len;
    }
    if (nterms > (int64_t)INT32_MAX / (nv > 0 ? (int64_t)nv : 1)) {
        fprintf(ERRSTREAM,
                "The differential is too large to store in flat arrays.\n");
        return 0;
    }

    const size_t nt = (size_t)(nterms > 0 ? nterms : 1);
    const size_t sizes[4] = {
        (size_t)(rk > 0 ? rk : 1) * sizeof(int32_t),
        nt * (size_t)nv * sizeof(int32_t),
        nt * sizeof(int32_t),
        nt * sizeof(int32_t)
    };
    void *arrays[4] = {NULL};
    const int alloc_failed = module_alloc_arrays(mallocp, 4, sizes, arrays);
    int32_t *dl = *dlen  = arrays[0];
    int32_t *de = *dexp  = arrays[1];
    int32_t *dc = *dcomp = arrays[2];
    int32_t *cf = *dcf   = arrays[3];
    if (alloc_failed) {
        return 0;
    }

    export_differential_columns(c->rd, (len_t)level, dl, de, dc, cf);

    return nterms;
}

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
        )
{
    const module_betti_output_t out = {
        mallocp, nlevels, maxdeg, degshift, betti, hilbnum,
        pdim, reg, dimension, degree, mtab
    };
    module_betti_reset(&out);
    if (max_level < 0 || res_comp_nlevels(c) == 0) {
        fprintf(ERRSTREAM, "The Betti query needs a usable handle and a "
                "nonnegative truncation level.\n");
        return 0;
    }
    return module_betti_from_frame(&out, c->f, &c->rd, NULL, c->mdegshift,
            max_level, minimal, verify);
}
