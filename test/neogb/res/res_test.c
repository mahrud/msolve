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
