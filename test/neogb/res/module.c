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

/* The same weighted ring, but an ideal whose *order* depends on the
 * weights: y^4 - x^5 z and z^2 - x^2 y^2 are weighted homogeneous of
 * degrees 8 and 6 and are not homogeneous at all for the standard grading,
 * so the weights are not decoration here -- they decide which term of each
 * generator leads, hence the Gröbner basis, hence the frame.  Under plain
 * degree reverse lexicographic the lead of the first would be x^5 z rather
 * than y^4.
 *
 * This is the test that fails if the heft degree is not carried in ev[DEG]:
 * the input then looks inhomogeneous and is refused outright.  Macaulay2
 * reference in test/neogb/res/res_reference.m2. */
static void res_test_weighted_order(
        void
        )
{
    const int32_t vdegs[3] = {1, 2, 3};
    const res_grading_t grading = {1, 0, NULL, vdegs, NULL};

    const int32_t lens[2]  = {2, 2};
    const int32_t exps[12] = {
        0,4,0, 5,0,1,   /* y^4 - x^5 z,   weighted degree 8 */
        0,0,2, 2,2,0    /* z^2 - x^2 y^2, weighted degree 6 */
    };
    const int32_t comps[4] = {1, 1, 1, 1};
    const int32_t cfs[4]   = {1, RES_FC-1, 1, RES_FC-1};

    const int32_t ref[]  = {0,0,1,  1,6,1,  1,8,1,  2,14,1,  -1};
    const int32_t href[] = {0,0,1,  1,6,1,  1,8,1,  2,14,1,  -1};

    res_check_graded_betti(
            "a weighted grading decides the order, not just the degrees",
            &grading, lens, exps, comps, cfs, NULL, 3, 1, 2,
            ref, href, 2 /* pdim */, 12 /* reg */, 1 /* dim */, 48 /* deg */);
}

static void res_test_plucker_syzygy_generators(
        void
        )
{
    /* Plücker quadrics for Gr(2,5), with variables in colex order.
     * The minimal first syzygies are five cubics. Shifting the target
     * by -3 makes the corresponding absolute degree bound zero. */
    const int32_t lens[] = {3, 3, 3, 3, 3};
    const int32_t row_degs[] = {-3};
    int32_t exps[15 * 10] = {0};
    int32_t comps[15], cfs[15];
    int32_t term = 0;

    for (int32_t d = 3; d < 5; ++d) {
        for (int32_t c = 2; c < d; ++c) {
            for (int32_t b = 1; b < c; ++b) {
                for (int32_t a = 0; a < b; ++a) {
                    const int32_t left[] = {
                        b*(b-1)/2+a, c*(c-1)/2+a, d*(d-1)/2+a
                    };
                    const int32_t right[] = {
                        d*(d-1)/2+c, d*(d-1)/2+b, c*(c-1)/2+b
                    };
                    for (int32_t i = 0; i < 3; ++i, ++term) {
                        exps[term*10 + left[i]] = exps[term*10 + right[i]] = 1;
                        comps[term] = 1;
                        cfs[term] = i == 1 ? RES_FC-1 : 1;
                    }
                }
            }
        }
    }
    const int32_t ranks[] = {1, 5, 5, -1};
    const int32_t degs[] = {0, 2,2,2,2,2, 3,3,3,3,3};
    res_check_resolution("the Plücker kernel is generated by five cubics",
            lens, exps, comps, cfs, row_degs, 10, 1, 5, 2,
            RES_SYZ_GENERATORS_OF_INPUT, ranks, degs);

    res_res_t r;
    res_run_resolution(&r, lens, exps, comps, cfs, row_degs, 10, 1, 5,
            2, RES_SYZ_OF_INPUT, NULL);
    RES_CHECK(r.nlv == 3 && r.ranks[2] > 5,
            "the full graph basis still contains higher relations");
    res_free_resolution(&r);

    const int32_t limit = -1;
    const res_stop_t stop = {.max_degree = &limit};
    res_run_resolution_stop(&r, lens, exps, comps, cfs, row_degs, 10, 1,
            5, 2, RES_SYZ_GENERATORS_OF_INPUT, NULL, NULL, &stop);
    RES_CHECK(r.nlv == 2 || (r.nlv == 3 && r.ranks[2] == 0),
            "an explicit degree bound below the cubics takes precedence");
    res_free_resolution(&r);

    /* Three copies of one quadric have no minimal second Betti numbers.
     * The two redundant columns still give degree-two relations. */
    memcpy(exps + 30, exps, 30 * sizeof(*exps));
    memcpy(exps + 60, exps, 30 * sizeof(*exps));
    const int32_t duplicate_ranks[] = {1, 3, 2, -1};
    const int32_t duplicate_degs[] = {0, 2,2,2, 2,2};
    res_check_resolution("repeated quadrics give free kernel generators",
            lens, exps, comps, cfs, NULL, 10, 1, 3, 2,
            RES_SYZ_GENERATORS_OF_INPUT, duplicate_ranks, duplicate_degs);
}

static void res_test_syz_of_input_elimination_order(
        void
        )
{
    const int32_t lens[] = {1, 1};
    const int32_t exps[] = {1, 1};
    const int32_t comps[] = {1, 1};
    const int32_t cfs[] = {1, 1};

    res_strat_t strat = res_strat_default();
    res_res_t r;
    res_run_resolution(&r, lens, exps, comps, cfs, NULL,
            1, 1, 2, 2, RES_SYZ_OF_INPUT, &strat);
    RES_CHECK(r.nlv == 3 && r.ranks[2] == 1,
            "the graph elimination order finds the relation between x and x");
    res_free_resolution(&r);

    strat.pos = RES_POS_UP;
    res_run_resolution(&r, lens, exps, comps, cfs, NULL,
            1, 1, 2, 2, RES_SYZ_OF_INPUT, &strat);
    RES_CHECK(r.nlv == 0 && r.nterms == 0,
            "the graph rejects a reversed component order");
    res_free_resolution(&r);

    strat.pos = RES_POS_DOWN;
    strat.base = RES_MORD_TOP;
    res_run_resolution(&r, lens, exps, comps, cfs, NULL,
            1, 1, 2, 2, RES_SYZ_OF_INPUT, &strat);
    RES_CHECK(r.nlv == 0 && r.nterms == 0,
            "the graph rejects term over position");
    res_free_resolution(&r);
}

/* The three Koszul relations, and nothing else: here the input generators
 * are already a Gröbner basis and already minimal, so the graph module
 * trick has to reproduce Macaulay2's syz exactly. */
static void res_test_syz_of_input_koszul(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};
    const int32_t ranks[]  = {1, 3, 3, -1};
    const int32_t degs[]   = {0,  1,1,1,  2,2,2};
    const int32_t p        = RES_FC;

    /* d_1 is the caller's matrix, in the caller's order */
    const int32_t rlen[6]  = {1, 1, 1,  2, 2, 2};
    const int32_t rexp[]   = {
        1,0,0,   0,1,0,   0,0,1,
        0,0,1, 0,1,0,   0,0,1, 1,0,0,   0,1,0, 1,0,0
    };
    const int32_t rcomp[]  = {1, 1, 1,  2,3,  1,3,  1,2};
    const int32_t rcf[]    = {1, 1, 1,  1,p-1,  1,p-1,  1,p-1};

    res_check_resolution("the syzygies of (x,y,z) are the three Koszul "
            "relations",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 2, RES_SYZ_OF_INPUT,
            ranks, degs);

    res_res_t r;
    res_run_resolution(&r, lens, exps, comps, cfs, NULL,
            3, 1, 3, 2, RES_SYZ_OF_INPUT, RES_STRATEGY(RES_MORD_POT));
    if (r.nterms == 9 && r.nlv == 3) {
        res_check_differential("the Koszul syzygy matrix matches its "
                "reference entry for entry", &r, 3, rlen, rexp, rcomp, rcf);
    } else {
        RES_CHECK(0, "the Koszul syzygy matrix has nine terms");
    }
    res_free_resolution(&r);
}

/* The catalecticant {{x,y,z},{y,z,w}} has a single syzygy, the vector of
 * signed maximal minors; this is Macaulay2's syz A term for term. */
static void res_test_syz_of_input_catalecticant(
        void
        )
{
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[24] = {
        1,0,0,0,  0,1,0,0,
        0,1,0,0,  0,0,1,0,
        0,0,1,0,  0,0,0,1
    };
    const int32_t cfs[6]   = {1, 1, 1, 1, 1, 1};
    const int32_t comps[6] = {1, 2, 1, 2, 1, 2};
    const int32_t rd[2]    = {0, 0};
    const int32_t ranks[]  = {2, 3, 1, -1};
    const int32_t degs[]   = {0,0,  1,1,1,  3};
    const int32_t p        = RES_FC;

    const int32_t rlen[4]  = {2, 2, 2,  6};
    const int32_t rexp[]   = {
        1,0,0,0, 0,1,0,0,
        0,1,0,0, 0,0,1,0,
        0,0,1,0, 0,0,0,1,
        /* z^2 - yw, -yz + xw, y^2 - xz */
        0,0,2,0, 0,1,0,1,
        0,1,1,0, 1,0,0,1,
        0,2,0,0, 1,0,1,0
    };
    const int32_t rcomp[]  = {1,2, 1,2, 1,2,  1,1,2,2,3,3};
    const int32_t rcf[]    = {1,1, 1,1, 1,1,  1,p-1, p-1,1, 1,p-1};

    res_check_resolution("the catalecticant has one syzygy, in degree 3",
            lens, exps, comps, cfs, rd, 4, 2, 3, 2, RES_SYZ_OF_INPUT,
            ranks, degs);

    res_res_t r;
    res_run_resolution(&r, lens, exps, comps, cfs, rd,
            4, 2, 3, 2, RES_SYZ_OF_INPUT, RES_STRATEGY(RES_MORD_POT));
    if (r.nterms == 12 && r.nlv == 3) {
        res_check_differential("the catalecticant syzygy is the vector of "
                "signed maximal minors", &r, 4, rlen, rexp, rcomp, rcf);
    } else {
        RES_CHECK(0, "the catalecticant syzygy matrix has twelve terms");
    }
    res_free_resolution(&r);
}

/* Where the two flavours part company.  For the twisted cubic the input
 * generators are a Gröbner basis, so the Schreyer syzygies of the basis
 * are the two Hilbert--Burch columns, while the graph module produces a
 * Gröbner basis of the same syzygy module and that has a third, redundant
 * element in degree 4.  Both generate what Macaulay2's syz generates --
 * res_reference.m2 checks the module equality -- but only the first is
 * minimal. */
static void res_test_syz_of_input_is_a_basis_not_a_minimal_one(
        void
        )
{
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[24] = {
        1,0,1,0,  0,2,0,0,
        1,0,0,1,  0,1,1,0,
        0,1,0,1,  0,0,2,0
    };
    const int32_t cfs[6]   = {1, -1, 1, -1, 1, -1};
    const int32_t comps[6] = {1, 1, 1, 1, 1, 1};
    const int32_t ranks[]  = {1, 3, 3, -1};
    const int32_t degs[]   = {0,  2,2,2,  3,3,4};

    res_check_resolution("the syzygies of the twisted cubic generators are "
            "a Gröbner basis of the syzygy module, so 3 rather than 2",
            lens, exps, comps, cfs, NULL, 4, 1, 3, 2, RES_SYZ_OF_INPUT,
            ranks, degs);
}

/* The heft degree of element k, read off its lead term: the input is
 * homogeneous, so any term would do. */
static int32_t res_gb_degree(
        const res_mgb_t * const g,
        const int32_t k,
        const int32_t nv,
        const int32_t * const vdegs, /* NULL means the standard grading */
        const int32_t * const heft
        )
{
    const int64_t o = res_gb_offset(g, k);
    int32_t c, d = 0;

    for (c = 0; c < nv; ++c) {
        const int32_t e = g->bexp[o*nv + c];
        if (vdegs == NULL) {
            d += e;
        } else {
            /* one weight per variable, folded through the heft */
            int32_t j, w = 0;
            for (j = 0; j < 2; ++j) {
                w += heft[j] * vdegs[c*2 + j];
            }
            d += e * w;
        }
    }
    return d;
}

/* The whole point of a ceiling: what a truncated run has in hand when it
 * stops is exactly the part of the complete basis it had reached.  F4
 * selects S-pairs by degree, and for homogeneous input a term of degree d
 * can only be reduced by a lead term of degree at most d, so the final
 * interreduction cannot tell the two runs apart either. */
static void res_check_degree_limit(
        const char *what,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t nv,
        const int32_t ngens,
        const res_grading_t * const grading,
        const int32_t *vdegs, /* NULL, or grading->degs again for the test */
        const int32_t *heft
        )
{
    res_mgb_t full;
    int32_t i, k, d, dmin = INT32_MAX, dmax = -1;

    if (res_run_module_gb(&full, lens, exps, comps, cfs, NULL,
                nv, 1, ngens, grading, NULL, NULL /* quot */) <= 0) {
        RES_CHECK(0, what);
        return;
    }

    for (k = 0; k < full.bld; ++k) {
        const int32_t dk = res_gb_degree(&full, k, nv, vdegs, heft);
        if (dk < dmin) { dmin = dk; }
        if (dk > dmax) { dmax = dk; }
    }
    RES_CHECK(dmax > dmin, what);

    for (d = dmin; d <= dmax; ++d) {
        /* the ceiling is a multidegree; the one used here is d times the
         * multidegree of the first variable, whose heft is d when the
         * grading is standard and the caller's own scale otherwise */
        int32_t md[RES_MTAB_MAXLEN];
        res_stop_t stop = res_stop_none();
        res_mgb_t part;
        int32_t nexp = 0;
        int ok = 1;

        memset(md, 0, sizeof(md));
        if (grading == NULL) {
            md[0] = d;
        } else {
            for (i = 0; i < 2; ++i) {
                md[i] = d * vdegs[i]; /* deg of x_1^d, so heft d * heft(x_1) */
            }
        }
        stop.max_degree = md;

        if (res_run_module_gb(&part, lens, exps, comps, cfs, NULL,
                    nv, 1, ngens, grading, &stop, NULL /* quot */) <= 0) {
            RES_CHECK(0, "a run under a degree ceiling produced a basis");
            res_free_module_gb(&full);
            return;
        }

        for (k = 0; k < full.bld; ++k) {
            if (res_gb_degree(&full, k, nv, vdegs, heft) <= d) {
                nexp++;
            }
        }
        RES_CHECK(part.bld == nexp, "a degree ceiling keeps exactly the "
                "elements of the complete basis that are of no greater "
                "degree");

        for (k = 0; k < part.bld; ++k) {
            int found = 0;
            if (res_gb_degree(&part, k, nv, vdegs, heft) > d) {
                ok = 0;
            }
            for (i = 0; i < full.bld && !found; ++i) {
                found = res_gb_elements_agree(&part, k, &full, i, nv);
            }
            if (!found) {
                ok = 0;
            }
        }
        RES_CHECK(ok, "every element of a truncated basis is an element of "
                "the complete one, of degree within the ceiling");

        res_free_module_gb(&part);
    }

    res_free_module_gb(&full);
}

static void res_test_gb_degree_limit(
        void
        )
{
    /* x1^2 + x2*x3, x2^2 + x1*x3, x3^2 + x1*x2, whose basis reaches
     * degree 3 */
    const int32_t lens[3] = {2, 2, 2};
    const int32_t exps[18] = {
        2,0,0,  0,1,1,
        0,2,0,  1,0,1,
        0,0,2,  1,1,0
    };
    const int32_t cfs[6]   = {1, 1, 1, 1, 1, 1};
    const int32_t comps[6] = {1, 1, 1, 1, 1, 1};

    res_check_degree_limit("the basis of three quadrics spans more than one "
            "degree, so a ceiling has something to cut",
            lens, exps, comps, cfs, 3, 3, NULL, NULL, NULL);
}

/* The ceiling is a multidegree and is honoured as its heft, which is the
 * coarsening res_stop_t documents.  Here the heft is (1,2) rather than
 * (1,1), so a ceiling that is small in the first coordinate and one that
 * is small in the second are *not* interchangeable -- only their hefts
 * matter, and the test below pins that down by asking for two different
 * multidegrees of the same heft and demanding the same answer. */
static void res_test_gb_degree_limit_multigraded(
        void
        )
{
    /* R = k[x,y,z,w] with deg x = deg z = (1,0) and deg y = deg w = (0,1),
     * hefted by (1,2); I = (xy, zw, xw - zy) is bihomogeneous of
     * multidegree (1,1) and heft degree 3 */
    const int32_t vdegs[8] = {1,0,  0,1,  1,0,  0,1};
    const int32_t heft[2]  = {1, 2};
    const res_grading_t grading = {2, 0, NULL, vdegs, heft};

    const int32_t lens[3]  = {1, 1, 2};
    const int32_t exps[16] = {
        1,1,0,0,
        0,0,1,1,
        1,0,0,1,  0,1,1,0
    };
    const int32_t cfs[4]   = {1, 1, 1, RES_FC-1};
    const int32_t comps[4] = {1, 1, 1, 1};

    res_check_degree_limit("a hefted Z^2 grading truncates by heft degree",
            lens, exps, comps, cfs, 4, 3, &grading, vdegs, heft);

    /* Two ceilings of the same heft must truncate at the same place, and
     * the heft picked here is one below the top degree of the complete
     * basis, so both of them really do cut something. */
    res_mgb_t full;
    int32_t k, dmax = -1;
    if (res_run_module_gb(&full, lens, exps, comps, cfs, NULL,
                4, 1, 3, &grading, NULL, NULL /* quot */) <= 0) {
        RES_CHECK(0, "the multigraded example has a basis to truncate");
        return;
    }
    for (k = 0; k < full.bld; ++k) {
        const int32_t dk = res_gb_degree(&full, k, 4, vdegs, heft);
        if (dk > dmax) { dmax = dk; }
    }

    /* the heft is (1,2), so (h,0) and (h-2,1) are different multidegrees
     * of the same heft h */
    const int32_t h  = dmax - 1;
    const int32_t a[2] = {h, 0};
    const int32_t b[2] = {h - 2, 1};
    res_stop_t sa = res_stop_none(), sb = res_stop_none();
    res_mgb_t ga, gb;
    sa.max_degree = a;
    sb.max_degree = b;

    const int64_t na = res_run_module_gb(&ga, lens, exps, comps, cfs, NULL,
            4, 1, 3, &grading, &sa, NULL /* quot */);
    const int64_t nb = res_run_module_gb(&gb, lens, exps, comps, cfs, NULL,
            4, 1, 3, &grading, &sb, NULL /* quot */);

    RES_CHECK(h >= 2 && na > 0 && ga.bld < full.bld,
            "a ceiling one heft degree below the top of the basis cuts "
            "something");
    RES_CHECK(na > 0 && na == nb && ga.bld == gb.bld,
            "two ceilings of the same heft truncate at the same place");
    if (na > 0 && na == nb && ga.bld == gb.bld) {
        int ok = 1;
        for (k = 0; k < ga.bld; ++k) {
            if (!res_gb_elements_agree(&ga, k, &gb, k, 4)) {
                ok = 0;
            }
        }
        RES_CHECK(ok, "and produce the same basis term for term");
    }

    res_free_module_gb(&ga);
    res_free_module_gb(&gb);
    res_free_module_gb(&full);
}

/* A ceiling at or below the degree shift of the ambient free module leaves
 * the round loop nothing it could select, and the only way to ask for one
 * is to have the scale wrong.  It is refused rather than answered. */
static void res_test_gb_degree_limit_rejects_bad_scale(
        void
        )
{
    const int32_t lens[2]  = {1, 1};
    const int32_t exps[6]  = {1,0,0,  0,1,0};
    const int32_t cfs[2]   = {1, 1};
    const int32_t comps[2] = {1, 1};
    const int32_t rd[1]    = {5}; /* R(-5), so the shift is 5 */

    const int32_t at[1]  = {5};
    const int32_t under[1] = {4};
    res_stop_t sa = res_stop_none(), su = res_stop_none();
    res_mgb_t ga, gu;
    sa.max_degree = at;
    su.max_degree = under;

    /* x + 1 is not homogeneous, so its schedule is by sugar degree */
    const int32_t ilens[2]  = {2, 1};
    const int32_t iexps[9]  = {1,0,0,  0,0,0,  0,1,0};
    const int32_t icfs[3]   = {1, 1, 1};
    const int32_t icomps[3] = {1, 1, 1};
    const int32_t two[1]    = {2};
    res_stop_t si = res_stop_none();
    res_mgb_t gi;
    si.max_degree = two;

    RES_CHECK(res_run_module_gb(&ga, lens, exps, comps, cfs, rd,
                3, 1, 2, NULL, &sa, NULL /* quot */) == 0,
            "a ceiling at the degree shift is refused");
    RES_CHECK(res_run_module_gb(&gu, lens, exps, comps, cfs, rd,
                3, 1, 2, NULL, &su, NULL /* quot */) == 0,
            "a ceiling below the degree shift is refused");
    RES_CHECK(res_run_module_gb(&gi, ilens, iexps, icomps, icfs, NULL,
                3, 1, 2, NULL, &si, NULL /* quot */) == 0,
            "a ceiling on inhomogeneous input is refused, since the degree "
            "it would bound is a sugar degree");
    /* and the same input without a ceiling is computed as it always was */
    RES_CHECK(res_run_module_gb(&gi, ilens, iexps, icomps, icfs, NULL,
                3, 1, 2, NULL, NULL, NULL /* quot */) > 0,
            "while the same inhomogeneous input without one still computes");

    res_free_module_gb(&ga);
    res_free_module_gb(&gu);
    res_free_module_gb(&gi);
}

/* SyzygyLimit.  The three Koszul relations of (x,y,z) all turn up in the
 * same round, so the round loop cannot stop after exactly one of them --
 * the cap on the export is what makes the count come out.  Both halves
 * matter and this test pins the visible half; that the round loop really
 * does stop early is what res_test_syz_limit_stops_early checks. */
static void res_test_syz_limit(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};
    int32_t lim;

    for (lim = 1; lim <= 5; ++lim) {
        const int32_t want = lim < 3 ? lim : 3;
        res_stop_t stop = res_stop_none();
        res_res_t r;
        stop.syz_limit = lim;

        res_run_resolution_stop(&r, lens, exps, comps, cfs, NULL,
                3, 1, 3, 2, RES_SYZ_OF_INPUT, RES_STRATEGY(RES_MORD_POT),
                NULL, &stop);

        RES_CHECK(r.nlv == 3 && r.ranks[0] == 1 && r.ranks[1] == 3
                && r.ranks[2] == want,
                "a syzygy limit reports that many Koszul relations, or all "
                "of them if it asks for more than there are");

        res_free_resolution(&r);
    }
}

/* That the limit is a genuine early stop and not only a cap on the output.
 * The twisted cubic's syzygy module has a Gröbner basis of three elements,
 * two in degree 3 and a redundant one in degree 4; asking for two stops in
 * degree 3, so the degree 4 element is never computed, and the reported
 * degrees say so. */
static void res_test_syz_limit_stops_early(
        void
        )
{
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[24] = {
        1,0,1,0,  0,2,0,0,
        1,0,0,1,  0,1,1,0,
        0,1,0,1,  0,0,2,0
    };
    const int32_t cfs[6]   = {1, RES_FC-1, 1, RES_FC-1, 1, RES_FC-1};
    const int32_t comps[6] = {1, 1, 1, 1, 1, 1};

    res_stop_t stop = res_stop_none();
    res_res_t r;
    stop.syz_limit = 2;

    res_run_resolution_stop(&r, lens, exps, comps, cfs, NULL,
            4, 1, 3, 2, RES_SYZ_OF_INPUT, RES_STRATEGY(RES_MORD_POT),
            NULL, &stop);

    RES_CHECK(r.nlv == 3 && r.ranks[2] == 2,
            "asking for two of the twisted cubic's three syzygies gives two");
    if (r.nlv == 3 && r.ranks[2] == 2) {
        /* degs is laid out level by level: 1 + 3 entries come first */
        RES_CHECK(r.degs[4] == 3 && r.degs[5] == 3,
                "and they are the two of degree 3, so the degree 4 element "
                "was never reached");
    }

    res_free_resolution(&r);
}

/* SyzygyRows projects each syzygy onto its first rows and drops the
 * columns that become zero.  For the Koszul relations of (x,y,z) --
 * z*e2 - y*e3, z*e1 - x*e3, y*e1 - x*e2 -- keeping one row kills the
 * first column outright and leaves the other two with a single term
 * each.  Note the result is deliberately no longer a complex: this is a
 * submatrix of the syzygy matrix, so d_1 o d_2 is not zero and the test
 * does not ask for it. */
static void res_test_syz_rows(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};
    const int32_t p        = RES_FC;

    /* one row: d_1 unchanged, then z*e1 and y*e1 */
    const int32_t rlen1[5] = {1, 1, 1,  1, 1};
    const int32_t rexp1[]  = {
        1,0,0,   0,1,0,   0,0,1,
        0,0,1,   0,1,0
    };
    const int32_t rcomp1[] = {1, 1, 1,  1, 1};
    const int32_t rcf1[]   = {1, 1, 1,  1, 1};

    /* two rows: every column keeps something, the first only its e2 term */
    const int32_t rlen2[6] = {1, 1, 1,  1, 1, 2};
    const int32_t rexp2[]  = {
        1,0,0,   0,1,0,   0,0,1,
        0,0,1,
        0,0,1,
        0,1,0, 1,0,0
    };
    const int32_t rcomp2[] = {1, 1, 1,  2,  1,  1,2};
    const int32_t rcf2[]   = {1, 1, 1,  1,  1,  1,p-1};

    res_stop_t s1 = res_stop_none(), s2 = res_stop_none(), s3 = res_stop_none();
    res_res_t r1, r2, r3;
    s1.syz_rows = 1;
    s2.syz_rows = 2;
    s3.syz_rows = 3;

    res_run_resolution_stop(&r1, lens, exps, comps, cfs, NULL,
            3, 1, 3, 2, RES_SYZ_OF_INPUT, RES_STRATEGY(RES_MORD_POT),
            NULL, &s1);
    RES_CHECK(r1.nlv == 3 && r1.ranks[2] == 2 && r1.nterms == 5,
            "keeping one syzygy row drops the column supported on the "
            "other two");
    if (r1.nlv == 3 && r1.ranks[2] == 2 && r1.nterms == 5) {
        res_check_differential("the surviving columns are the projections "
                "of the Koszul relations onto their first coordinate",
                &r1, 3, rlen1, rexp1, rcomp1, rcf1);
    }
    res_free_resolution(&r1);

    res_run_resolution_stop(&r2, lens, exps, comps, cfs, NULL,
            3, 1, 3, 2, RES_SYZ_OF_INPUT, RES_STRATEGY(RES_MORD_POT),
            NULL, &s2);
    RES_CHECK(r2.nlv == 3 && r2.ranks[2] == 3 && r2.nterms == 7,
            "keeping two syzygy rows keeps every column, one of them with "
            "a single term");
    if (r2.nlv == 3 && r2.ranks[2] == 3 && r2.nterms == 7) {
        res_check_differential("and the entries are the ones of the full "
                "syzygy matrix, in place", &r2, 3, rlen2, rexp2, rcomp2,
                rcf2);
    }
    res_free_resolution(&r2);

    /* asking for as many rows as there are generators is no restriction */
    res_run_resolution_stop(&r3, lens, exps, comps, cfs, NULL,
            3, 1, 3, 2, RES_SYZ_OF_INPUT, RES_STRATEGY(RES_MORD_POT),
            NULL, &s3);
    RES_CHECK(r3.nlv == 3 && r3.ranks[2] == 3 && r3.nterms == 9,
            "a row bound at the number of generators changes nothing");
    res_free_resolution(&r3);
}

static void res_test_module_exponent_capacity(
        void
        )
{
    const int32_t lens[] = {1, 1};
    const int32_t cfs[] = {1, 1};
    const int32_t comps[] = {1, 1};

    res_res_t r;
    const int32_t exps[] = {1, 1};
    res_run_resolution(&r, lens, exps, comps, cfs, NULL,
            1, EXP_MAX, 2, 2, RES_SYZ_OF_INPUT, NULL);
    RES_CHECK(r.nlv == 0 && r.nterms == 0,
            "the graph rejects an augmented component count beyond EXP_MAX");
    res_free_resolution(&r);

#ifdef EXP32
    const int32_t large_exps[] = {40000,0,  0,40000};
    const int32_t ranks[] = {1, 2, 1, -1};
    const int32_t degs[] = {0, 40000,40000, 80000};
    res_check_resolution("the 32-bit frame supports lifts beyond 16 bits",
            lens, large_exps, comps, cfs, NULL, 2, 1, 2, 2, RES_SYZ_OF_GB,
            ranks, degs);

    const int32_t heavy[] = {70000};
    res_dgrp_t *g = res_dgrp_new(1, 0, NULL, 1, heavy, NULL);
    RES_CHECK(g != NULL && g->vhdeg[0] == 70000,
            "the 32-bit grading supports a variable heft beyond 16 bits");
    res_dgrp_free(&g);
#else
    res_run_resolution(&r, lens, exps, comps, cfs, NULL,
            1, EXP_MAX + 1, 2, 2, RES_SYZ_OF_GB, NULL);
    RES_CHECK(r.nlv == 0 && r.nterms == 0,
            "the module rejects a component count beyond EXP_MAX");
    res_free_resolution(&r);
#endif
}

int main(void)
{
    res_test_module_exponent_capacity();
    res_test_module_gb_rank_one(RES_MORD_POT,
            "a rank one module basis equals the ideal basis under POT");
    res_test_module_gb_rank_one(RES_MORD_TOP,
            "a rank one module basis equals the ideal basis under TOP");
    res_test_module_gb_split_components();
    res_test_module_gb_rank_two();
    res_test_module_gb_rejects_bad_input();
    res_test_plucker_syzygy_generators();
    res_test_syz_of_input_elimination_order();
    res_test_syz_of_input_koszul();
    res_test_syz_of_input_catalecticant();
    res_test_syz_of_input_is_a_basis_not_a_minimal_one();
    res_test_gb_degree_limit();
    res_test_gb_degree_limit_multigraded();
    res_test_gb_degree_limit_rejects_bad_scale();
    res_test_syz_limit();
    res_test_syz_limit_stops_early();
    res_test_syz_rows();
    res_test_weighted_order();
    return res_test_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
