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

static void res_run_minimal(
        res_res_t *r,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const res_grading_t *grading,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ngens
        )
{
    void *cf;
    r->nterms = export_module_minimal_resolution(malloc, &r->nlv, &r->ranks,
            &r->degs, &r->dlen, &r->dexp, &r->dcomp, &cf,
            lens, exps, comps, cfs, row_degs, RES_FC, 0,
            RES_STRATEGY(RES_MORD_POT), grading, nv, nrows, ngens,
            1 /* exact composition check */, 12, 1, 0, 2, 0);
    r->dcf = cf;
}

/* All examples use variables of degree 1 in the first coordinate.
 * Check the flattened matrices independently, then evaluate their
 * compositions at two field points. */
static void res_check_minimal_differentials(
        const res_res_t *r,
        const int32_t nv,
        const int32_t glen
        )
{
    int64_t col = 0, term = 0, shift = r->ranks[0];
    int valid = 1;
    for (int32_t lev = 1; lev < r->nlv; ++lev) {
        for (int32_t k = 0; k < r->ranks[lev]; ++k) {
            const int32_t len = r->dlen[col++];
            for (int32_t t = 0; t < len; ++t, ++term) {
                if (term >= r->nterms || r->dcomp[term] < 1
                        || r->dcomp[term] > r->ranks[lev-1]) {
                    RES_CHECK(0, "the minimal complex has valid term indices");
                    return;
                }
                const int32_t row = r->dcomp[term] - 1;
                int32_t weight = 0;
                for (int32_t j = 0; j < nv; ++j) {
                    weight += r->dexp[term * nv + j];
                }
                valid &= weight > 0 && r->dcf[term] > 0 && r->dcf[term] < RES_FC
                    && weight + r->degs[(shift - r->ranks[lev-1] + row) * glen]
                        == r->degs[(shift + k) * glen];
            }
        }
        shift += r->ranks[lev];
    }
    RES_CHECK(valid && term == r->nterms,
            "every minimal term has positive degree, a valid coefficient and the right shift");
    const uint32_t p[] = {3, 23, 41}, q[] = {20, 6, 53};
    RES_CHECK(res_composite_is_zero(r, nv, p) && res_composite_is_zero(r, nv, q),
            "adjacent exported differential matrices compose to zero");
}

static void res_test_minimal_complete_intersection(void)
{
    const int32_t lens[] = {2, 2, 2};
    const int32_t exps[] = {
        2,0,0,  0,1,1,   /* x^2 + yz */
        0,2,0,  1,0,1,   /* y^2 + xz */
        0,0,2,  1,1,0    /* z^2 + xy */
    };
    const int32_t cfs[] = {1, 1, 1, 1, 1, 1};
    const int32_t comps[] = {1, 1, 1, 1, 1, 1};
    const int32_t ranks[] = {1, 3, 3, 1};
    const int32_t degs[] = {0, 2,2,2, 4,4,4, 6};
    res_res_t r;
    res_run_minimal(&r, lens, exps, comps, cfs, NULL, NULL, 3, 1, 3);
    const int matches = r.nlv == 4 && memcmp(r.ranks, ranks, sizeof(ranks)) == 0
        && memcmp(r.degs, degs, sizeof(degs)) == 0;
    RES_CHECK(matches, "the minimal resolution is the Koszul complex on the three quadrics");
    if (matches) {
        res_check_minimal_differentials(&r, 3, 1);
        /* Independent rank extraction gives the same level/degree counts. */
        int32_t nlv, maxdeg;
        int32_t *betti;
        export_module_betti(malloc, &nlv, &maxdeg, NULL, &betti, NULL,
                NULL, NULL, NULL, NULL, NULL, lens, exps, comps, cfs, NULL,
                RES_FC, 0, RES_STRATEGY(RES_MORD_POT), NULL,
                3, 1, 3, 0, 1, 0, 12, 1, 0, 2, 0);
        int32_t tab[4][7] = {{0}};
        int32_t g = 0;
        for (int32_t lev = 0; lev < r.nlv; ++lev) {
            for (int32_t k = 0; k < r.ranks[lev]; ++k) {
                ++tab[lev][r.degs[g++]];
            }
        }
        RES_CHECK(nlv == 4 && maxdeg == 6 && memcmp(tab, betti, sizeof(tab)) == 0,
                "the exported degrees have the same counts as rank extraction");
        free(betti);
    }
    res_free_resolution(&r);
}

/* Cokernel of ((3x+6y)e1 + 7e2, xe2, ye2, y^2e1) with e3 free.
 * Eliminating e2 gives ((x+2y)x, (x+2y)y, y^2) = (x,y)^2 in row 1.
 * The unit is a tail term in position over term order. The removed
 * row e2 and the surviving row e3 have the same heft. */
static void res_test_minimal_presentation(void)
{
    const int32_t lens[] = {3, 1, 1, 1};
    const int32_t exps[] = {1,0, 0,1, 0,0, 1,0, 0,1, 0,2};
    const int32_t comps[] = {1, 1, 2, 2, 2, 1};
    const int32_t cfs[] = {3, 6, 7, 1, 1, 1};
    const int32_t rows[] = {-4,2,-1, -3,2,6, -2,1,-5};
    const int32_t tord[] = {3};
    const int32_t vdegs[] = {1,0,1, 1,0,1};
    const res_grading_t grading = {.r = 2, .nt = 1, .tord = tord, .degs = vdegs};
    const int32_t ranks[] = {2, 3, 2};
    const int32_t degs[] = {
        -4,2,2, -2,1,1,
        -2,2,1, -2,2,1, -2,2,1,
        -1,2,2, -1,2,2
    };
    const res_strat_t *strat = RES_STRATEGY(RES_MORD_POT);

    res_res_t frame;
    res_run_resolution_stop(&frame, lens, exps, comps, cfs, rows,
            2, 3, 4, 0, RES_SYZ_OF_GB, strat, &grading, NULL);
    int upper_has_pivot = 0;
    if (frame.nlv >= 3) {
        int32_t pivot_col = 0;
        int64_t d2 = 0, d2_end;
        for (int32_t k = 0; k < frame.ranks[1]; ++k) {
            for (int32_t t = 0; t < frame.dlen[k]; ++t, ++d2) {
                if (frame.dexp[2*d2] == 0 && frame.dexp[2*d2+1] == 0) {
                    pivot_col = k + 1;
                }
            }
        }
        d2_end = d2;
        for (int32_t k = 0; k < frame.ranks[2]; ++k) {
            d2_end += frame.dlen[frame.ranks[1] + k];
        }
        for (int64_t t = d2; t < d2_end; ++t) {
            upper_has_pivot |= frame.dcomp[t] == pivot_col;
        }
    }
    RES_CHECK(upper_has_pivot,
            "the test presentation requires removing a nonzero row of the upper differential");
    res_free_resolution(&frame);

    res_res_t r;
    res_run_minimal(&r, lens, exps, comps, cfs, rows, &grading, 2, 3, 4);
    const int matches = r.nlv == 3 && memcmp(r.ranks, ranks, sizeof(ranks)) == 0
        && memcmp(r.degs, degs, sizeof(degs)) == 0;
    RES_CHECK(matches, "cancelling the presentation unit preserves the graded shifts");
    if (matches) {
        res_check_minimal_differentials(&r, 2, 3);
        int64_t quadrics[3][3] = {{0}};
        int64_t t = 0;
        int only_quadrics = 1;
        for (int32_t k = 0; k < 3; ++k) {
            for (int32_t j = 0; j < r.dlen[k]; ++j, ++t) {
                const int32_t a = r.dexp[2*t], b = r.dexp[2*t+1];
                if (r.dcomp[t] != 1 || a < 0 || b < 0 || a+b != 2) {
                    only_quadrics = 0;
                    continue;
                }
                quadrics[k][a] += r.dcf[t];
            }
        }
        const int64_t *a = quadrics[0], *b = quadrics[1], *c = quadrics[2];
        const int64_t det = a[0]*(b[1]*c[2] - b[2]*c[1])
            - a[1]*(b[0]*c[2] - b[2]*c[0]) + a[2]*(b[0]*c[1] - b[1]*c[0]);
        RES_CHECK(only_quadrics && det % RES_FC != 0,
                "the minimized presentation generates (x,y)^2 in row 1");
    }
    res_free_resolution(&r);
}

/* The columns are x e1 + e3, y e2 + e3 + e4, (x+y)e3 + y e4.
 * Pivoting on e3 in the second column introduces e4 in the first.
 * Substitution into the last column then cancels the mixed terms,
 * leaving -x^2 e1 - y^2 e2. */
static void res_test_minimal_fill_in(void)
{
    const int32_t lens[] = {2, 3, 3};
    const int32_t exps[] = {1,0, 0,0,  0,1, 0,0, 0,0,  1,0, 0,1, 0,1};
    const int32_t comps[] = {1,3, 2,3,4, 3,3,4};
    const int32_t cfs[] = {1,1, 1,1,1, 1,1,1};
    const int32_t rows[] = {0, 0, 1, 1};
    res_res_t r;
    res_run_minimal(&r, lens, exps, comps, cfs, rows, NULL, 2, 4, 3);
    const int matches = r.nlv == 2 && r.ranks[0] == 2 && r.ranks[1] == 1
        && r.nterms == 2 && r.degs[2] == 2;
    RES_CHECK(matches, "the two pivot rows leave a single quadratic relation");
    if (matches) {
        res_check_minimal_differentials(&r, 2, 1);
        const int x = r.dcomp[0] == 1 ? 0 : 1;
        const int y = 1 - x;
        RES_CHECK(r.dcomp[x] == 1 && r.dcomp[y] == 2
                && r.dexp[2*x] == 2 && r.dexp[2*y+1] == 2
                && r.dcf[x] == r.dcf[y],
                "successive substitutions give a multiple of (x^2,y^2)");
    }
    res_free_resolution(&r);
}

static void res_test_minimal_zero_terms(void)
{
    const int32_t lens[] = {1, 1};
    const int32_t exps[] = {0, 0};
    const int32_t comps[] = {1, 2};
    const int32_t cfs[] = {1, 1};
    const int32_t rows[] = {-4, -2};
    for (int32_t ngens = 1; ngens <= 2; ++ngens) {
        res_res_t r;
        res_run_minimal(&r, lens, exps, comps, cfs, rows, NULL, 1, 2, ngens);
        const int32_t expected_rank = 2 - ngens;
        RES_CHECK(r.nlv == 1 && r.ranks[0] == expected_rank && r.nterms == 0,
                "the free and zero cokernels successfully return one level with zero terms");
        RES_CHECK(r.dlen == NULL && r.dexp == NULL && r.dcomp == NULL && r.dcf == NULL,
                "an empty differential allocates no arrays");
        RES_CHECK(expected_rank == 0 ? r.degs == NULL : r.degs != NULL && r.degs[0] == -2,
                "the surviving free generator retains its original shift");
        res_free_resolution(&r);
    }
}

static void res_test_minimal_degree_overflow(void)
{
    const int32_t lens[] = {1}, exps[] = {1}, comps[] = {1}, cfs[] = {1};
    const int32_t rows[] = {INT32_MAX};
    res_res_t r;
    res_run_minimal(&r, lens, exps, comps, cfs, rows, NULL, 1, 1, 1);
    RES_CHECK(r.nterms == 0 && r.nlv == 0 && r.ranks == NULL && r.degs == NULL,
            "the export rejects a minimal degree outside the output coordinates");
    res_free_resolution(&r);
}

static void res_test_minimal_field_input(void)
{
    const int32_t one = 1;
    res_res_t r;
    void *cf;
    r.nterms = export_module_minimal_resolution(malloc, &r.nlv, &r.ranks,
            &r.degs, &r.dlen, &r.dexp, &r.dcomp, &cf, &one, &one, &one,
            &one, NULL, 4, 0, NULL, NULL, 1, 1, 1, 0, 12, 1, 0, 2, 0);
    r.dcf = cf;
    RES_CHECK(r.nlv == 0 && r.ranks == NULL && r.nterms == 0,
            "minimal resolutions reject a composite characteristic");
    res_free_resolution(&r);

    const int32_t lens[] = {2, 1}, exps[] = {1,0, 0,1, 2,0};
    const int32_t comps[] = {1, 1, 1}, cfs[] = {RES_FC, 1, 1};
    res_run_minimal(&r, lens, exps, comps, cfs, NULL, NULL, 2, 1, 2);
    RES_CHECK(r.nlv == 0 && r.ranks == NULL,
            "a zero residue in a sparse column is rejected before reduction");
    res_free_resolution(&r);
}

int main(void)
{
    res_test_minimal_complete_intersection();
    res_test_minimal_presentation();
    res_test_minimal_fill_in();
    res_test_minimal_zero_terms();
    res_test_minimal_field_input();
    res_test_minimal_degree_overflow();
    return res_test_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
