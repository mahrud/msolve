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

#include "res_test.h"

int res_test_failures;

/* Runs export_module_betti under a grading and checks the multigraded
 * table entry for entry, the heft table entry for entry, and that the one
 * really is the fibrewise sum of the other.  ref is triples-with-a-degree:
 * level, then dlen degree slots, then the count, terminated by a level of
 * -1.  href is the heft table in the usual (level, degree, count) triples. */
void res_check_graded_betti(
        const char *what,
        const res_grading_t * const grading,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ngens,
        const int32_t *ref,
        const int32_t *href,
        const int32_t rpdim,
        const int32_t rreg,
        const int32_t rdim,
        const int64_t rdeg
        )
{
    int32_t i, l;

    const int32_t dlen = res_grading_len(grading);

    int32_t nlv = 0, maxdeg = 0, shift = 0;
    int32_t pdim = -2, reg = -2, dim = -2;
    int64_t deg  = -1;
    int32_t *tab = NULL, *num = NULL;
    res_mtable_t mt;

    memset(&mt, 0, sizeof(res_mtable_t));

    const int64_t nelts = export_module_betti(malloc, &nlv, &maxdeg, &shift,
            &tab, &num, &pdim, &reg, &dim, &deg, &mt,
            lens, exps, comps, cfs, row_degs, RES_FC, 0 /* drl */,
            NULL, grading, nv, nrows, ngens, 0 /* full */, 1 /* minimal */,
            1 /* verify */, 12, 1, 0, 2, 0);

    RES_CHECK(nelts > 0 && tab != NULL && mt.betti != NULL, what);
    if (nelts <= 0 || tab == NULL || mt.betti == NULL) {
        free_module_betti_result_data(free, &tab, &num);
        free_module_mtable_data(free, &mt);
        return;
    }

    RES_CHECK(mt.dlen == dlen,
            "the multigraded table reports the grading's own degree length");
    RES_CHECK(mt.nlevels == nlv,
            "both tables report the same levels");

    /* every reference entry is present in the multigraded table, and the
     * table holds nothing besides them */
    int ok = 1;
    int64_t want = 0, seen = 0;
    for (i = 0; ref[i] >= 0; i += dlen + 2) {
        int32_t u, found = -1;
        want += ref[i + dlen + 1];
        for (u = 0; u < mt.ndegs; ++u) {
            int32_t j, eq = 1;
            for (j = 0; j < dlen; ++j) {
                if (mt.degs[u*dlen + j] != ref[i + 1 + j]) {
                    eq = 0;
                }
            }
            if (eq) {
                found = u;
            }
        }
        if (found < 0 || ref[i] >= mt.nlevels
                || mt.betti[ref[i]*mt.ndegs + found] != ref[i + dlen + 1]) {
            ok = 0;
        }
    }
    for (l = 0; l < mt.nlevels; ++l) {
        for (i = 0; i < mt.ndegs; ++i) {
            seen += mt.betti[l*mt.ndegs + i];
        }
    }
    RES_CHECK(ok && seen == want,
            "the multigraded Betti table matches its Macaulay2 reference");

    /* the heft table, which has to stay exactly what it always was */
    int hok = 1;
    int64_t hwant = 0, hseen = 0;
    for (i = 0; href[i] >= 0; i += 3) {
        hwant += href[i+2];
        if (href[i] >= nlv || href[i+1] > maxdeg
                || tab[href[i]*(maxdeg+1) + href[i+1]] != href[i+2]) {
            hok = 0;
        }
    }
    for (l = 0; l < nlv; ++l) {
        int32_t d;
        for (d = 0; d <= maxdeg; ++d) {
            hseen += tab[l*(maxdeg+1) + d];
        }
    }
    RES_CHECK(hok && hseen == hwant,
            "the heft indexed Betti table matches its Macaulay2 reference");

    /* and the two are the same numbers: summing the multigraded table over
     * a heft fibre has to reproduce the heft table.  This is the check
     * that fails if the rank extraction blocks by the wrong thing. */
    int fib = 1;
    int32_t *acc = (int32_t *)calloc(
            (unsigned long)nlv * (unsigned long)(maxdeg+1), sizeof(int32_t));
    if (acc != NULL) {
        for (l = 0; l < mt.nlevels; ++l) {
            for (i = 0; i < mt.ndegs; ++i) {
                const int32_t h = mt.heft[i];
                if (h < 0 || h > maxdeg) {
                    fib = 0;
                    continue;
                }
                acc[l*(maxdeg+1) + h] += mt.betti[l*mt.ndegs + i];
            }
        }
        for (l = 0; l < nlv; ++l) {
            int32_t d;
            for (d = 0; d <= maxdeg; ++d) {
                if (acc[l*(maxdeg+1) + d] != tab[l*(maxdeg+1) + d]) {
                    fib = 0;
                }
            }
        }
        free(acc);
    }
    RES_CHECK(fib, "the heft table is the multigraded one summed over each "
            "heft fibre");

    /* the same identity for the Hilbert numerator */
    int nok = 1;
    if (num != NULL) {
        int32_t *hn = (int32_t *)calloc(
                (unsigned long)maxdeg + 1, sizeof(int32_t));
        if (hn != NULL) {
            for (i = 0; i < mt.ndegs; ++i) {
                if (mt.heft[i] >= 0 && mt.heft[i] <= maxdeg) {
                    hn[mt.heft[i]] += mt.hilbnum[i];
                }
            }
            for (i = 0; i <= maxdeg; ++i) {
                if (hn[i] != num[i]) {
                    nok = 0;
                }
            }
            free(hn);
        }
    }
    RES_CHECK(nok, "the heft Hilbert numerator is the multigraded one "
            "specialized along the heft");

    RES_CHECK(pdim == rpdim, "the projective dimension matches Macaulay2");
    RES_CHECK(reg == rreg, "the regularity matches Macaulay2");
    RES_CHECK(dim == rdim, "the Krull dimension matches Macaulay2");
    RES_CHECK(deg == rdeg, "the degree matches Macaulay2");

    free_module_betti_result_data(free, &tab, &num);
    free_module_mtable_data(free, &mt);
}

int64_t res_run_resolution_stop(
        res_res_t *r,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ngens,
        const int32_t max_level,
        const int32_t syz_of,
        const res_strat_t * const strat,
        const res_grading_t * const grading,
        const res_stop_t * const stop
        )
{
    void *cf = NULL;

    memset(r, 0, sizeof(res_res_t));
    r->nterms = export_module_resolution(malloc, &r->nlv, &r->ranks,
            &r->degs, &r->dlen, &r->dexp, &r->dcomp, &cf,
            lens, exps, comps, cfs, row_degs, RES_FC, 0 /* drl */,
            strat, grading, stop,
            NULL /* quot */, nv, nrows, ngens, max_level, syz_of,
            1 /* verify d o d = 0 exactly */,
            12 /* ht size */, 1 /* threads */, 0 /* max pairs */,
            2 /* la */, 0 /* info */);
    r->dcf = (int32_t *)cf;

    return r->nterms;
}

int64_t res_run_resolution(
        res_res_t *r,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ngens,
        const int32_t max_level,
        const int32_t syz_of,
        const res_strat_t * const strat
        )
{
    return res_run_resolution_stop(r, lens, exps, comps, cfs, row_degs,
            nv, nrows, ngens, max_level, syz_of, strat, NULL, NULL);
}

void res_free_resolution(
        res_res_t *r
        )
{
    void *cf = r->dcf;
    free_module_resolution_result_data(free, &r->ranks, &r->degs,
            &r->dlen, &r->dexp, &r->dcomp, &cf);
    r->dcf = NULL;
}

/* d_{i-1} o d_i = 0, checked by substituting a point of F_p^n into every
 * entry and multiplying the resulting scalar matrices.  A nonzero
 * composite is a nonzero polynomial matrix of degree well under a
 * hundred, so one point of F_32003 already misses it with probability
 * below 1/300; two independent points make that negligible, and this way
 * the test needs no polynomial arithmetic of its own -- it shares no code
 * at all with the engine it is checking. */
int res_composite_is_zero(
        const res_res_t * const r,
        const int32_t nv,
        const uint32_t * const pt
        )
{
    int32_t i, k, j, c;
    int64_t cl = 0, ce = 0, cc = 0;
    int ok = 1;

    if (r->nlv < 3) {
        return 1;
    }

    /* mat[i] is the ranks[i-1] x ranks[i] matrix of d_i at the point */
    uint32_t **mat = (uint32_t **)calloc(
            (unsigned long)r->nlv, sizeof(uint32_t *));

    for (i = 1; i < r->nlv; ++i) {
        const int32_t nr = r->ranks[i-1];
        const int32_t nc = r->ranks[i];
        mat[i] = (uint32_t *)calloc(
                (unsigned long)(nr > 0 && nc > 0 ? nr * nc : 1),
                sizeof(uint32_t));
        for (k = 0; k < nc; ++k) {
            const int32_t len = r->dlen[cl++];
            for (j = 0; j < len; ++j) {
                uint64_t v = (uint64_t)(uint32_t)r->dcf[cc];
                for (c = 0; c < nv; ++c) {
                    int32_t e = r->dexp[ce++];
                    while (e-- > 0) {
                        v = (v * (uint64_t)pt[c]) % RES_FC;
                    }
                }
                const int32_t row = r->dcomp[cc] - 1;
                uint32_t *slot = mat[i] + (int64_t)row * nc + k;
                *slot = (uint32_t)(((uint64_t)*slot + v) % RES_FC);
                cc++;
            }
        }
    }

    for (i = 2; i < r->nlv; ++i) {
        const int32_t nr = r->ranks[i-2];
        const int32_t nm = r->ranks[i-1];
        const int32_t nc = r->ranks[i];
        for (j = 0; j < nr; ++j) {
            for (k = 0; k < nc; ++k) {
                uint64_t s = 0;
                for (c = 0; c < nm; ++c) {
                    s += (uint64_t)mat[i-1][(int64_t)j * nm + c]
                        * (uint64_t)mat[i][(int64_t)c * nc + k];
                    s %= RES_FC;
                }
                if (s != 0) {
                    ok = 0;
                }
            }
        }
    }

    for (i = 1; i < r->nlv; ++i) {
        free(mat[i]);
    }
    free(mat);

    return ok;
}

/* ranks, the multiset of degrees at every level, and d o d = 0 */
void res_check_resolution(
        const char *what,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ngens,
        const int32_t max_level,
        const int32_t syz_of,
        const int32_t *ranks,   /* terminated by a negative entry */
        const int32_t *degs     /* sum(ranks) entries, ascending per level */
        )
{
    int32_t i, k;
    res_res_t r;

    const int64_t n = res_run_resolution(&r, lens, exps, comps, cfs,
            row_degs, nv, nrows, ngens, max_level, syz_of, RES_STRATEGY(RES_MORD_POT));

    int32_t nlv = 0;
    while (ranks[nlv] >= 0) {
        nlv++;
    }

    RES_CHECK(n > 0 && r.nlv == nlv, what);
    if (n <= 0 || r.nlv != nlv) {
        res_free_resolution(&r);
        return;
    }

    int ok = 1;
    for (i = 0; i < nlv; ++i) {
        if (r.ranks[i] != ranks[i]) {
            ok = 0;
        }
    }
    RES_CHECK(ok, "the free modules of the resolution have the expected "
            "ranks");

    /* degrees, compared as a sorted list per level: the order inside a
     * level is the frame's storage order, which is not part of the
     * contract */
    int okd = 1;
    int32_t off = 0;
    for (i = 0; i < nlv && okd; ++i) {
        for (k = 0; k < ranks[i]; ++k) {
            int32_t seen = 0, j;
            for (j = 0; j < ranks[i]; ++j) {
                if (r.degs[off+j] == degs[off+k]) {
                    seen++;
                }
            }
            int32_t want = 0;
            for (j = 0; j < ranks[i]; ++j) {
                if (degs[off+j] == degs[off+k]) {
                    want++;
                }
            }
            if (seen != want) {
                okd = 0;
            }
        }
        off += ranks[i];
    }
    RES_CHECK(okd, "every free module is generated in the expected degrees");

    const uint32_t pt1[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29};
    const uint32_t pt2[] = {9161, 421, 30011, 7, 12289, 251, 4099, 65, 821, 31};
    RES_CHECK((size_t)nv <= sizeof(pt1) / sizeof(*pt1)
            && (size_t)nv <= sizeof(pt2) / sizeof(*pt2)
            && res_composite_is_zero(&r, nv, pt1)
            && res_composite_is_zero(&r, nv, pt2),
            "the differential composes to zero");

    res_free_resolution(&r);
}

/* Term for term against a reference, for the cases small enough that the
 * whole differential can be written down. */
void res_check_differential(
        const char *what,
        const res_res_t * const r,
        const int32_t nv,
        const int32_t *dlen,
        const int32_t *dexp,
        const int32_t *dcomp,
        const int32_t *dcf
        )
{
    int32_t i;
    int64_t ncols = 0, nterms = 0;

    for (i = 1; i < r->nlv; ++i) {
        ncols += r->ranks[i];
    }
    for (i = 0; i < ncols; ++i) {
        nterms += dlen[i];
    }

    int ok = nterms == r->nterms;
    for (i = 0; i < ncols && ok; ++i) {
        if (r->dlen[i] != dlen[i]) {
            ok = 0;
        }
    }
    for (i = 0; i < nterms && ok; ++i) {
        if (r->dcomp[i] != dcomp[i] || r->dcf[i] != dcf[i]) {
            ok = 0;
        }
    }
    for (i = 0; i < nterms * nv && ok; ++i) {
        if (r->dexp[i] != dexp[i]) {
            ok = 0;
        }
    }
    RES_CHECK(ok, what);
}

int64_t res_run_module_gb(
        res_mgb_t *g,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ngens,
        const res_grading_t * const grading,
        const res_stop_t * const stop,
        const res_quot_t * const quot
        )
{
    void *cf = NULL;

    memset(g, 0, sizeof(res_mgb_t));
    g->nterms = export_module_f4(malloc, &g->bld, &g->blen, &g->bexp,
            &g->bcomp, &cf, lens, exps, comps, cfs, row_degs,
            RES_FC, 0 /* drl */, RES_STRATEGY(RES_MORD_POT), grading, stop,
            quot,
            nv, nrows, ngens, 12 /* ht size */, 1 /* threads */,
            0 /* max pairs */, 2 /* la */, 1 /* reduce */, 0 /* info */);
    g->bcf = (int32_t *)cf;

    return g->nterms;
}

void res_free_module_gb(
        res_mgb_t *g
        )
{
    void *cf = g->bcf;
    free_module_f4_result_data(free, &g->blen, &g->bexp, &g->bcomp, &cf);
    g->bcf = NULL;
}

/* Element k of a basis, as an offset into the flat term arrays. */
int64_t res_gb_offset(
        const res_mgb_t * const g,
        const int32_t k
        )
{
    int64_t o = 0;
    int32_t i;

    for (i = 0; i < k; ++i) {
        o += g->blen[i];
    }
    return o;
}

/* Whether element a of one basis and element b of another are the same
 * element of the free module, term for term. */
int res_gb_elements_agree(
        const res_mgb_t * const x,
        const int32_t a,
        const res_mgb_t * const y,
        const int32_t b,
        const int32_t nv
        )
{
    const int32_t len = x->blen[a];
    const int64_t oa  = res_gb_offset(x, a);
    const int64_t ob  = res_gb_offset(y, b);
    int64_t t;

    if (len != y->blen[b]) {
        return 0;
    }
    for (t = 0; t < len; ++t) {
        int32_t c;
        if (x->bcomp[oa+t] != y->bcomp[ob+t]
                || x->bcf[oa+t] != y->bcf[ob+t]) {
            return 0;
        }
        for (c = 0; c < nv; ++c) {
            if (x->bexp[(oa+t)*nv + c] != y->bexp[(ob+t)*nv + c]) {
                return 0;
            }
        }
    }
    return 1;
}
