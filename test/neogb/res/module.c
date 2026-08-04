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
#include "../../../src/neogb/res_internal.h"

/* --------------------------------------------------------------------- *
 *  Module Groebner bases, end to end through the C entry point
 * --------------------------------------------------------------------- */

/* A rank one free module is the ring itself, so a module Groebner basis
 * over R^1 has to agree term for term with the ideal Groebner basis of
 * the same generators.  That makes export_f4 an exact oracle for
 * export_module_f4 and exercises the whole module path -- import with
 * components, the module order, get_lcm, the export -- against code that
 * is already known to be right. */
static void res_test_module_gb_rank_one(
        const int32_t module_order,
        const char *what
        )
{
    /* x1^2 + x2*x3, x2^2 + x1*x3, x3^2 + x1*x2 over F_32003 */
    const int32_t lens[3] = {2, 2, 2};
    const int32_t exps[18] = {
        2,0,0,  0,1,1,
        0,2,0,  1,0,1,
        0,0,2,  1,1,0
    };
    const int32_t cfs[6] = {1, 1, 1, 1, 1, 1};
    const int32_t comps[6]   = {1, 1, 1, 1, 1, 1};
    const uint32_t fc = 32003;

    int32_t ibld = 0, *iblen = NULL, *ibexp = NULL;
    void *ibcf = NULL;
    const int64_t interms = export_f4(malloc, &ibld, &iblen, &ibexp, &ibcf,
            lens, exps, cfs, fc, 0 /* drl */, 0 /* no elim block */,
            3 /* nvars */, 3 /* ngens */, 12 /* ht size */, 1 /* threads */,
            0 /* max pairs */, 0 /* reset ht */, 2 /* la */, 1 /* reduce */,
            0 /* pbm */, 0 /* info */);

    int32_t mbld = 0, *mblen = NULL, *mbexp = NULL, *mbcomp = NULL;
    void *mbcf = NULL;
    const int64_t mterms = export_module_f4(malloc,
            &mbld, &mblen, &mbexp, &mbcomp, &mbcf,
            lens, exps, comps, cfs, NULL /* row degrees */,
            fc, 0 /* drl */, RES_STRATEGY(module_order), NULL, NULL /* stop */,
            NULL /* quot */,
            3 /* nvars */, 1 /* nrows */, 3 /* ngens */,
            12 /* ht size */, 1 /* threads */, 0 /* max pairs */,
            2 /* la */, 1 /* reduce */, 0 /* info */);

    RES_CHECK(interms > 0, "the ideal oracle produced a basis");
    RES_CHECK(mterms == interms, what);
    RES_CHECK(mbld == ibld, "rank one module and ideal bases agree in size");

    if (mterms == interms && mbld == ibld
            && iblen != NULL && mblen != NULL) {
        int ok_len = 1, ok_exp = 1, ok_cf = 1, ok_comp = 1;
        int64_t t;
        for (t = 0; t < mbld; ++t) {
            if (mblen[t] != iblen[t]) {
                ok_len = 0;
            }
        }
        for (t = 0; t < interms * 3; ++t) {
            if (mbexp[t] != ibexp[t]) {
                ok_exp = 0;
            }
        }
        for (t = 0; t < interms; ++t) {
            if (((int32_t *)mbcf)[t] != ((int32_t *)ibcf)[t]) {
                ok_cf = 0;
            }
            if (mbcomp[t] != 1) {
                ok_comp = 0;
            }
        }
        RES_CHECK(ok_len, "rank one basis element lengths agree");
        RES_CHECK(ok_exp, "rank one basis exponents agree");
        RES_CHECK(ok_cf, "rank one basis coefficients agree");
        RES_CHECK(ok_comp, "every term of a rank one basis is in component 1");
    }

    free_f4_julia_result_data(free, &iblen, &ibexp, &ibcf,
            (int64_t)ibld, (int32_t)fc);
    free_module_f4_result_data(free, &mblen, &mbexp, &mbcomp, &mbcf);
}

/* Generators living in disjoint components generate no S-pairs across
 * them, so the basis is the union of the component-wise ideal bases.
 * Here <x1^2, x1*x2> sits in component 1 and <x3> in component 2. */
static void res_test_module_gb_split_components(
        void
        )
{
    const int32_t lens[3] = {1, 1, 1};
    const int32_t exps[9] = {
        2,0,0,   /* x1^2 */
        1,1,0,   /* x1*x2 */
        0,0,1    /* x3    */
    };
    int32_t cfs[3]  = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 2};
    const uint32_t fc = 32003;

    int32_t bld = 0, *blen = NULL, *bexp = NULL, *bcomp = NULL;
    void *bcf = NULL;
    const int64_t nterms = export_module_f4(malloc,
            &bld, &blen, &bexp, &bcomp, &bcf,
            lens, exps, comps, cfs, NULL,
            fc, 0, RES_STRATEGY(RES_MORD_POT), NULL, NULL /* stop */,
            NULL /* quot */,
            3 /* nvars */, 2 /* nrows */, 3 /* ngens */,
            12, 1, 0, 2, 1, 0);

    RES_CHECK(nterms == 3, "the split module basis has three terms");
    RES_CHECK(bld == 3, "the split module basis has three elements");
    if (bld == 3 && nterms == 3) {
        /* x1^2 and x1*x2 are already a Groebner basis of their ideal and
         * x3 of its own, so nothing is added or removed */
        int n_c1 = 0, n_c2 = 0;
        int64_t t;
        for (t = 0; t < nterms; ++t) {
            if (bcomp[t] == 1) n_c1++;
            if (bcomp[t] == 2) n_c2++;
        }
        RES_CHECK(n_c1 == 2, "two basis terms stayed in component 1");
        RES_CHECK(n_c2 == 1, "one basis term stayed in component 2");
    }
    free_module_f4_result_data(free, &blen, &bexp, &bcomp, &bcf);
}

/* A genuine rank two computation whose answer is known independently:
 * the columns (x1, x2) and (x2, x1) of a 2x2 matrix over k[x1,x2,x3].
 * Their S-pair is x2*(x1,x2) - x1*(x2,x1) = (0, x2^2 - x1^2) under any
 * order, so the basis must acquire an element supported in one component
 * only. */
static void res_test_module_gb_rank_two(
        void
        )
{
    const int32_t lens[2] = {2, 2};
    const int32_t exps[12] = {
        1,0,0,  0,1,0,   /* first column:  x1*e1 + x2*e2 */
        0,1,0,  1,0,0    /* second column: x2*e1 + x1*e2 */
    };
    int32_t cfs[4] = {1, 1, 1, 1};
    const int32_t comps[4] = {1, 2, 1, 2};
    const uint32_t fc = 32003;

    int32_t bld = 0, *blen = NULL, *bexp = NULL, *bcomp = NULL;
    void *bcf = NULL;
    const int64_t nterms = export_module_f4(malloc,
            &bld, &blen, &bexp, &bcomp, &bcf,
            lens, exps, comps, cfs, NULL,
            fc, 0, RES_STRATEGY(RES_MORD_POT), NULL, NULL /* stop */,
            NULL /* quot */,
            3 /* nvars */, 2 /* nrows */, 2 /* ngens */,
            12, 1, 0, 2, 1, 0);

    RES_CHECK(nterms > 0, "the rank two module basis is nonempty");
    RES_CHECK(bld >= 3,
            "the rank two basis grew beyond its two generators, so a "
            "cross-generator S-pair really was formed");
    if (bld > 0 && nterms > 0) {
        /* every element must be homogeneous of degree one or two and live
         * in components 1 and 2 only */
        int comps_ok = 1;
        int64_t t;
        for (t = 0; t < nterms; ++t) {
            if (bcomp[t] < 1 || bcomp[t] > 2) {
                comps_ok = 0;
            }
        }
        RES_CHECK(comps_ok, "every basis term has a valid component");

        /* look for an element all of whose terms sit in one component:
         * that is the reduced S-pair (0, x2^2 - x1^2) */
        int found_pure = 0;
        int64_t off = 0;
        for (t = 0; t < bld; ++t) {
            int pure = 1;
            int64_t u;
            for (u = 1; u < blen[t]; ++u) {
                if (bcomp[off+u] != bcomp[off]) {
                    pure = 0;
                }
            }
            if (pure && blen[t] > 1) {
                found_pure = 1;
            }
            off += blen[t];
        }
        RES_CHECK(found_pure,
                "the basis contains the reduced S-pair, supported in a "
                "single component");
    }
    free_module_f4_result_data(free, &blen, &bexp, &bcomp, &bcf);
}

/* Bad input must be refused rather than trusted. */
static void res_test_module_gb_rejects_bad_input(
        void
        )
{
    const int32_t lens[1] = {1};
    const int32_t exps[3] = {1, 0, 0};
    int32_t cfs[1] = {1};
    const int32_t bad_comps[1] = {3};   /* only 2 rows exist */
    const int32_t ok_comps[1]  = {1};

    int32_t bld = 0, *blen = NULL, *bexp = NULL, *bcomp = NULL;
    void *bcf = NULL;

    RES_CHECK(export_module_f4(malloc, &bld, &blen, &bexp, &bcomp, &bcf,
                lens, exps, bad_comps, cfs, NULL, 32003, 0, RES_STRATEGY(RES_MORD_POT), NULL, NULL /* stop */,
                NULL /* quot */,
                3, 2, 1, 12, 1, 0, 2, 1, 0) == 0,
            "an out of range component is rejected");
    RES_CHECK(blen == NULL && bexp == NULL && bcomp == NULL && bcf == NULL,
            "a rejected call allocates nothing");

    RES_CHECK(export_module_f4(malloc, &bld, &blen, &bexp, &bcomp, &bcf,
                lens, exps, ok_comps, cfs, NULL, 32003, 0,
                RES_STRATEGY(RES_MORD_SCHREYER), NULL, NULL /* stop */,
                NULL /* quot */,
                3, 2, 1, 12, 1, 0, 2, 1, 0) == 0,
            "the Schreyer order is refused as a *base* order");

    RES_CHECK(export_module_f4(malloc, &bld, &blen, &bexp, &bcomp, &bcf,
                lens, exps, ok_comps, cfs, NULL, 0 /* char 0 */, 0,
                RES_STRATEGY(RES_MORD_POT), NULL, NULL /* stop */,
            NULL /* quot */, 3, 2, 1, 12, 1, 0, 2, 1, 0) == 0,
            "characteristic zero is refused");
}

int main(void)
{
    res_test_module_gb_rank_one(RES_MORD_POT,
            "a rank one module basis equals the ideal basis under POT");
    res_test_module_gb_rank_one(RES_MORD_TOP,
            "a rank one module basis equals the ideal basis under TOP");
    res_test_module_gb_split_components();
    res_test_module_gb_rank_two();
    res_test_module_gb_rejects_bad_input();
    return res_test_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
