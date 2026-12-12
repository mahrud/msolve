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

/* R = k[x,y,z] with deg x = 1, deg y = 2, deg z = 3, and I = (x^2 y, yz, xz).
 * The heft degree is the weighted degree, so the Gröbner basis itself is
 * computed in weighted DRL; with the weights dropped the generators would
 * sit in degrees 3, 2, 2 instead of 4, 5, 4 and every number below would
 * change.  Macaulay2 reference in test/neogb/res/res_reference.m2. */
static void res_test_weighted_betti(
        void
        )
{
    const int32_t vdegs[3] = {1, 2, 3};
    const res_grading_t grading = {1, 0, NULL, vdegs, NULL};

    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {2,1,0,  0,1,1,  1,0,1};
    const int32_t comps[3] = {1, 1, 1};
    const int32_t cfs[3]   = {1, 1, 1};

    /* level, degree, count -- r = 1, so the two tables coincide */
    const int32_t ref[]  = {0,0,1,  1,4,2,  1,5,1,  2,6,1,  2,7,1,  -1};
    const int32_t href[] = {0,0,1,  1,4,2,  1,5,1,  2,6,1,  2,7,1,  -1};

    res_check_graded_betti(
            "a weighted grading resolves through the C entry point",
            &grading, lens, exps, comps, cfs, NULL, 3, 1, 3,
            ref, href, 2 /* pdim */, 5 /* reg */, 1 /* dim */, 14 /* deg */);
}

/* Over P^1 x P^1 the second syzygy module of T/(ac, bd, ad) has
 * generators of degrees (1,2) and (2,1). Both have heft 3. */
static void res_test_multigraded_betti(
        void
        )
{
    const int32_t vdegs[8] = {1,0,  1,0,  0,1,  0,1};
    const int32_t heft[2]  = {1, 1};
    const res_grading_t grading = {2, 0, NULL, vdegs, heft};

    const int32_t lens[3]   = {1, 1, 1};
    const int32_t exps[12]  = {1,0,1,0,  0,1,0,1,  1,0,0,1};
    const int32_t comps[3]  = {1, 1, 1};
    const int32_t cfs[3]    = {1, 1, 1};

    /* level, deg0, deg1, count */
    const int32_t ref[]  = {0,0,0,1,  1,1,1,3,  2,1,2,1,  2,2,1,1,  -1};
    const int32_t href[] = {0,0,1,  1,2,3,  2,3,2,  -1};

    res_check_graded_betti(
            "a Z^2 grading resolves through the C entry point",
            &grading, lens, exps, comps, cfs, NULL, 4, 1, 3,
            ref, href, 2 /* pdim */, 1 /* reg */, 2 /* dim */, 3 /* deg */);
}

/* The same ring and module presented with a degree shift: N = coker[ac bd]
 * over R^1, whose resolution is 1, 2, 1 in multidegrees (0,0), (1,1),
 * (2,2). */
static void res_test_multigraded_module(
        void
        )
{
    const int32_t vdegs[8] = {1,0,  1,0,  0,1,  0,1};
    const int32_t heft[2]  = {1, 1};
    const res_grading_t grading = {2, 0, NULL, vdegs, heft};

    const int32_t lens[2]  = {1, 1};
    const int32_t exps[8]  = {1,0,1,0,  0,1,0,1};
    const int32_t comps[2] = {1, 1};
    const int32_t cfs[2]   = {1, 1};

    const int32_t ref[]  = {0,0,0,1,  1,1,1,2,  2,2,2,1,  -1};
    const int32_t href[] = {0,0,1,  1,2,2,  2,4,1,  -1};

    res_check_graded_betti(
            "a Z^2 graded cokernel resolves through the C entry point",
            &grading, lens, exps, comps, cfs, NULL, 4, 1, 2,
            ref, href, 2 /* pdim */, 2 /* reg */, 2 /* dim */, 4 /* deg */);
}

/* Torsion.  R = k[x,y] graded by Z (+) Z/2 with deg x = (1,0) and
 * deg y = (1,1); the heft ignores the torsion, so x and y both have heft
 * degree 1 and the ring order is msolve's ordinary DRL, but the two
 * generators of I = (x^2, xy) land in different multidegrees, (2,0) and
 * (2,1).  Macaulay2 has no grading group with torsion, so the reference
 * here is by hand: the resolution is the Koszul-like 1, 2, 1 with the
 * syzygy y*x^2 - x*(xy) in multidegree (3,1).
 *
 * This is the test that the torsion arithmetic is real rather than carried
 * along: with nt = 0 the two level 1 generators share a bucket and the
 * multigraded table collapses onto the heft one. */
static void res_test_torsion_betti(
        void
        )
{
    const int32_t tord[1]  = {2};
    const int32_t vdegs[4] = {1,0,  1,1};
    const int32_t heft[1]  = {1};
    const res_grading_t grading = {1, 1, tord, vdegs, heft};

    const int32_t lens[2]  = {1, 1};
    const int32_t exps[4]  = {2,0,  1,1};
    const int32_t comps[2] = {1, 1};
    const int32_t cfs[2]   = {1, 1};

    /* level, free part, torsion residue, count */
    const int32_t ref[]  = {0,0,0,1,  1,2,0,1,  1,2,1,1,  2,3,1,1,  -1};
    const int32_t href[] = {0,0,1,  1,2,2,  2,3,1,  -1};

    res_check_graded_betti(
            "a grading with torsion resolves through the C entry point",
            &grading, lens, exps, comps, cfs, NULL, 2, 1, 2,
            ref, href, 2 /* pdim */, 1 /* reg */, 1 /* dim */, 1 /* deg */);
}

/* The standard grading spelled out as a res_grading_t has to give exactly
 * what NULL gives -- not merely the same Betti numbers, but the same
 * arrays.  This is what makes every test above a test of the *grading*
 * rather than of a second code path. */
static void res_test_explicit_standard_grading(
        void
        )
{
    const int32_t vdegs[4] = {1, 1, 1, 1};
    const res_grading_t grading = {1, 0, NULL, vdegs, NULL};

    /* the twisted cubic, whose resolution is 1, 3, 2 */
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[24] = {
        1,0,1,0, 0,2,0,0,   /* xz - y^2 */
        1,0,0,1, 0,1,1,0,   /* xw - yz  */
        0,1,0,1, 0,0,2,0    /* yw - z^2 */
    };
    const int32_t comps[6] = {1,1, 1,1, 1,1};
    const int32_t cfs[6]   = {1, RES_FC-1, 1, RES_FC-1, 1, RES_FC-1};

    int32_t a_nlv = 0, a_max = 0, b_nlv = 0, b_max = 0;
    int32_t *a_tab = NULL, *a_num = NULL, *b_tab = NULL, *b_num = NULL;

    const int64_t na = export_module_betti(malloc, &a_nlv, &a_max, NULL,
            &a_tab, &a_num, NULL, NULL, NULL, NULL, NULL,
            lens, exps, comps, cfs, NULL, RES_FC, 0, NULL, NULL,
            4, 1, 3, 0, 1, 0, 12, 1, 0, 2, 0);
    const int64_t nb = export_module_betti(malloc, &b_nlv, &b_max, NULL,
            &b_tab, &b_num, NULL, NULL, NULL, NULL, NULL,
            lens, exps, comps, cfs, NULL, RES_FC, 0, NULL, &grading,
            4, 1, 3, 0, 1, 0, 12, 1, 0, 2, 0);

    RES_CHECK(na == nb && a_nlv == b_nlv && a_max == b_max,
            "the explicit standard grading agrees with NULL on the shape");
    if (a_tab != NULL && b_tab != NULL && a_nlv == b_nlv && a_max == b_max) {
        RES_CHECK(memcmp(a_tab, b_tab,
                    (unsigned long)a_nlv * (a_max+1) * sizeof(int32_t)) == 0,
                "the explicit standard grading gives an identical table");
        RES_CHECK(memcmp(a_num, b_num,
                    (unsigned long)(a_max+1) * sizeof(int32_t)) == 0,
                "the explicit standard grading gives an identical numerator");
    }

    free_module_betti_result_data(free, &a_tab, &a_num);
    free_module_betti_result_data(free, &b_tab, &b_num);
}

/* --------------------------------------------------------------------- *
 *  Minimal Betti numbers and Hilbert information
 *
 *  Every reference table below came from Macaulay2's
 *
 *      minimalBetti M, poincare M, pdim M, regularity M, dim M, degree M
 *
 *  over the same prime; see res_reference.m2.  The tables are written as
 *  (level, degree, value) triples exactly as the frame ones are, so the
 *  two can be read side by side -- the interesting examples are the ones
 *  where they differ.
 * --------------------------------------------------------------------- */
static void res_check_betti(
        const char *what,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ngens,
        const int32_t *ref,
        const int32_t rpdim,
        const int32_t rreg,
        const int32_t rdim,
        const int64_t rdeg
        )
{
    int32_t i, l, d;

    int32_t nlv = 0, maxdeg = 0, shift = 0;
    int32_t pdim = -2, reg = -2, dim = -2;
    int64_t deg  = -1;
    int32_t *tab = NULL, *num = NULL;

    const int64_t nelts = export_module_betti(malloc, &nlv, &maxdeg, &shift,
            &tab, &num, &pdim, &reg, &dim, &deg, NULL,
            lens, exps, comps, cfs, row_degs, 32003, 0 /* drl */,
            RES_STRATEGY(RES_MORD_POT), NULL, nv, nrows, ngens, 0 /* full */, 1 /* minimal */,
            1 /* verify */, 12, 1, 0, 2, 0);

    RES_CHECK(nelts > 0 && tab != NULL && num != NULL, what);
    if (nelts <= 0 || tab == NULL || num == NULL) {
        free_module_betti_result_data(free, &tab, &num);
        return;
    }

    /* every reference entry is present, and nothing else is */
    int ok = 1;
    int64_t seen = 0, want = 0;
    for (i = 0; ref[i] >= 0; i += 3) {
        want += ref[i+2];
        if (ref[i] >= nlv || ref[i+1] > maxdeg
                || tab[ref[i]*(maxdeg+1) + ref[i+1]] != ref[i+2]) {
            ok = 0;
        }
    }
    for (l = 0; l < nlv; ++l) {
        for (d = 0; d <= maxdeg; ++d) {
            seen += tab[l*(maxdeg+1) + d];
        }
    }
    RES_CHECK(ok && seen == want,
            "the minimal Betti table matches its Macaulay2 reference");

    RES_CHECK(pdim == rpdim, "the projective dimension matches Macaulay2");
    RES_CHECK(reg == rreg, "the regularity matches Macaulay2");
    RES_CHECK(dim == rdim, "the Krull dimension matches Macaulay2");
    RES_CHECK(deg == rdeg, "the degree matches Macaulay2");

    /* The numerator the engine reports is the alternating sum of the
     * *frame* ranks, computed before any field arithmetic happens; this
     * recomputes it from the minimal table, which is a different set of
     * numbers whenever the frame is nonminimal.  The two agreeing is the
     * telescoping identity of res.h, and it fails the moment a rank
     * correction lands at the wrong level or degree. */
    int hok = 1;
    for (d = 0; d <= maxdeg; ++d) {
        int32_t s = 0;
        for (l = 0; l < nlv; ++l) {
            const int32_t c = tab[l*(maxdeg+1) + d];
            s = (l & 1) ? s - c : s + c;
        }
        if (s != num[d]) {
            hok = 0;
        }
    }
    RES_CHECK(hok, "the Hilbert numerator is the alternating sum of the "
            "minimal Betti numbers, not just of the frame ranks");

    /* Request the frame table together with the exact invariants. */
    int32_t fnlv = 0, fmaxdeg = 0, fpdim = -2, freg = -2;
    int32_t *ftab = NULL, *fnum = NULL;

    const int64_t fnelts = export_module_betti(malloc, &fnlv, &fmaxdeg, NULL,
            &ftab, &fnum, &fpdim, &freg, NULL, NULL, NULL,
            lens, exps, comps, cfs, row_degs, 32003, 0, RES_STRATEGY(RES_MORD_POT),
            NULL, nv, nrows, ngens, 0, 0 /* frame ranks */, 0, 12, 1, 0, 2, 0);

    RES_CHECK(fpdim == rpdim && freg == rreg,
            "projective dimension and regularity are exact with frame ranks");
    RES_CHECK(fnelts == nelts && fnlv == nlv && fmaxdeg == maxdeg
            && ftab != NULL && fnum != NULL,
            "the frame only run agrees on the shape of the table");
    if (ftab != NULL && fnum != NULL && fnlv == nlv && fmaxdeg == maxdeg) {
        int dom = 1, same = 1;
        int64_t ftot = 0;
        for (l = 0; l < nlv; ++l) {
            for (d = 0; d <= maxdeg; ++d) {
                const int32_t fv = ftab[l*(maxdeg+1) + d];
                ftot += fv;
                if (fv < tab[l*(maxdeg+1) + d]) {
                    dom = 0;
                }
            }
        }
        for (d = 0; d <= maxdeg; ++d) {
            if (fnum[d] != num[d]) {
                same = 0;
            }
        }
        RES_CHECK(dom, "the frame ranks dominate the minimal Betti numbers");
        RES_CHECK(ftot == nelts,
                "the frame ranks add up to the size of the frame");
        RES_CHECK(same, "both runs report the same Hilbert numerator");
    }
    free_module_betti_result_data(free, &ftab, &fnum);

    /* Disabling verification allows the Hilbert numerator to certify a
     * Koszul table. Compare with the scalar ranks computed above. */
    if (nrows == 1 && ngens <= nv) {
        const int64_t n = export_module_betti(malloc, &fnlv, &fmaxdeg, NULL,
                &ftab, NULL, NULL, NULL, NULL, NULL, NULL,
                lens, exps, comps, cfs, row_degs, RES_FC, 0,
                RES_STRATEGY(RES_MORD_POT), NULL, nv, nrows, ngens,
                0, 1, 0, 12, 1, 0, 2, 0);
        RES_CHECK(n == nelts && fnlv == nlv && fmaxdeg == maxdeg && ftab != NULL
                && memcmp(ftab, tab, (size_t)nlv * (maxdeg+1) * sizeof(*tab)) == 0,
                "the minimal table agrees with full rank extraction");
        free_module_betti_result_data(free, &ftab, NULL);
    }
    free_module_betti_result_data(free, &tab, &num);
}

static void res_test_betti_koszul(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};
    const int32_t ref[]    = {
        0,0,1,  1,1,3,  2,2,3,  3,3,1,  -1
    };

    res_check_betti("the Koszul complex is already minimal, 1,3,3,1",
            lens, exps, comps, cfs, NULL, 3, 1, 3, ref, 3, 0, 0, 1);
}

/* The three quadrics have frame ranks 1,6,8,3. Cancelling five
 * pairs leaves the Koszul ranks 1,3,3,1. */
static void res_test_betti_nonminimal(
        void
        )
{
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[18] = {
        2,0,0,  0,1,1,   /* x^2 + yz */
        0,2,0,  1,0,1,   /* y^2 + xz */
        0,0,2,  1,1,0    /* z^2 + xy */
    };
    const int32_t cfs[6]   = {1, 1, 1, 1, 1, 1};
    const int32_t comps[6] = {1, 1, 1, 1, 1, 1};
    const int32_t ref[]    = {
        0,0,1,  1,2,3,  2,4,3,  3,6,1,  -1
    };

    res_check_betti("three quadrics minimalize from the frame 1,6,8,3 to "
            "the Koszul shape 1,3,3,1",
            lens, exps, comps, cfs, NULL, 3, 1, 3, ref, 3, 3, 0, 8);
}

static void res_test_betti_twisted_cubic(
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
    const int32_t ref[]    = {
        0,0,1,  1,2,3,  2,3,2,  -1
    };

    res_check_betti("the twisted cubic is the Hilbert-Burch resolution, of "
            "dimension two and degree three",
            lens, exps, comps, cfs, NULL, 4, 1, 3, ref, 2, 1, 2, 3);
}

static void res_test_betti_mixed_koszul(void)
{
    const int32_t lens[] = {2, 2, 1};
    const int32_t exps[] = {2,0,0, 0,1,1,  0,2,0, 1,0,1,  0,0,3};
    const int32_t cfs[] = {1, 1, 1, 1, 1};
    const int32_t comps[] = {1, 1, 1, 1, 1};
    const int32_t ref[] = {
        0,0,1,  1,2,2,  1,3,1,  2,4,1,  2,5,2,  3,7,1,  -1
    };
    res_check_betti("the regular sequence x^2+yz, y^2+xz, z^3 has degrees 2,2,3",
            lens, exps, comps, cfs, NULL, 3, 1, 3, ref, 3, 4, 0, 12);
}

static void res_test_betti_block_order(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {2,0,0,  1,1,0,  0,3,0};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};
    const int32_t ref[]    = {
        0,0,1,  1,2,2,  1,3,1,  2,3,1,  2,4,1,  -1
    };

    res_check_betti("(x^2, xy, y^3) is minimal already, and z leaves it "
            "one dimensional",
            lens, exps, comps, cfs, NULL, 3, 1, 3, ref, 2, 2, 1, 4);
}

/* A rank two module: level 0 carries two generators and the minimal
 * resolution 2,3,1 sits inside the frame 2,6,5,1, so a whole level
 * disappears. */
static void res_test_betti_module(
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
    const int32_t ref[]    = {
        0,0,2,  1,1,3,  2,3,1,  -1
    };

    res_check_betti("the catalecticant cokernel minimalizes from 2,6,5,1 "
            "to 2,3,1",
            lens, exps, comps, cfs, rd, 4, 2, 3, ref, 2, 1, 2, 3);
}

/* Row degrees, and a global shift on top of them: only the differences
 * matter, so the table is the same and degshift carries the offset. */
static void res_test_betti_row_degrees(
        void
        )
{
    const int32_t lens[2]  = {2, 2};
    const int32_t exps[16] = {
        2,0,0,0,  0,0,1,0,
        0,2,0,0,  0,0,0,1
    };
    int32_t cfs[4]         = {1, 1, 1, 1};
    const int32_t comps[4] = {1, 2, 1, 2};
    const int32_t rd[2]    = {0, 1};
    const int32_t sd[2]    = {5, 6};
    const int32_t ref[]    = {
        0,0,1,  0,1,1,  1,2,2,  -1
    };

    res_check_betti("coker {{x2,y2},{z,w}} has the minimal table 2,2 with "
            "the second generator in degree one",
            lens, exps, comps, cfs, rd, 4, 2, 2, ref, 1, 1, 3, 3);

    int32_t nlv = 0, maxdeg = 0, shift = 0, pdim = -2, reg = -2, dim = -2;
    int64_t deg  = -1;
    int32_t *tab = NULL;

    int32_t c2[4] = {1, 1, 1, 1};
    const int64_t n = export_module_betti(malloc, &nlv, &maxdeg, &shift,
            &tab, NULL, &pdim, &reg, &dim, &deg, NULL,
            lens, exps, comps, c2, sd, 32003, 0, RES_STRATEGY(RES_MORD_POT),
            NULL, 4, 2, 2, 0, 1, 1, 12, 1, 0, 2, 0);

    RES_CHECK(n > 0 && tab != NULL && shift == 5,
            "a global shift of the row degrees is reported, not baked in");
    if (tab != NULL) {
        int ok = nlv >= 2 && maxdeg >= 2
            && tab[0*(maxdeg+1) + 0] == 1
            && tab[0*(maxdeg+1) + 1] == 1
            && tab[1*(maxdeg+1) + 2] == 2;
        RES_CHECK(ok, "shifting every row degree by five leaves the table "
                "where it was");
    }
    /* The table is indexed by degree and so has to stay shifted, but the
     * scalars are reported in the caller's own degrees: only regularity
     * sees the difference. */
    RES_CHECK(reg == 1 + 5, "the regularity comes back on the caller's own "
            "degree scale, not the shifted one");
    RES_CHECK(pdim == 1 && dim == 3 && deg == 3,
            "projective dimension, dimension and degree do not move with "
            "the shift");
    free_module_betti_result_data(free, &tab, NULL);
}

/* Something with a table wide enough to exercise the elimination: the
 * cube of the maximal ideal in three variables, 1,10,15,6. */
static void res_test_betti_monomial(
        void
        )
{
    const int32_t lens[10]   = {1,1,1,1,1,1,1,1,1,1};
    const int32_t exps[30]   = {
        3,0,0,  2,1,0,  2,0,1,  1,2,0,  1,1,1,
        1,0,2,  0,3,0,  0,2,1,  0,1,2,  0,0,3
    };
    const int32_t cfs[10]    = {1,1,1,1,1,1,1,1,1,1};
    const int32_t comps[10]  = {1,1,1,1,1,1,1,1,1,1};
    const int32_t ref[]      = {
        0,0,1,  1,3,10,  2,4,15,  3,5,6,  -1
    };

    res_check_betti("the cube of the maximal ideal in three variables has "
            "the Eagon-Northcott table 1,10,15,6",
            lens, exps, comps, cfs, NULL, 3, 1, 10, ref, 3, 2, 0, 10);
}

static void res_test_betti_minimalize_twice(
        void
        )
{
    const int32_t vdeg[] = {1, 0};
    const res_grading_t grading = {2, 0, NULL, vdeg, NULL};
    res_dgrp_t *grp = res_dgrp_of_grading(&grading, 1);
    RES_CHECK(grp != NULL, "constructed the grading for a scalar differential");
    if (grp == NULL) {
        return;
    }

    int32_t degree[] = {0, 0};
    int32_t other_degree[] = {1, -1};
    res_dpool_t pool = {.grp = grp, .data = degree, .ld = 1, .sz = 1};
    res_dpool_t other = {.grp = grp, .data = other_degree, .ld = 1, .sz = 1};
    res_felt_t elements[2] = {{0}, {0}};
    res_level_t levels[2] = {
        {.elts = &elements[0], .ld = 1, .degs = &pool},
        {.elts = &elements[1], .ld = 1, .degs = &other}
    };
    hd_t monomials[2] = {{0}, {0}};
    ht_t ht = {.hd = monomials};
    res_frame_t frame = {.lv = levels, .nlv = 2, .ht = &ht, .grp = grp};

    res_betti_t *b = res_betti_new(&frame, 2, 1, 0);
    RES_CHECK(b != NULL && !res_betti_has_scalar_blocks(b),
            "equal heft in adjacent levels allows no scalar block when "
            "the multidegrees differ");
    res_betti_free(&b);

    /* With equal multidegrees the differential 1 cancels both generators. */
    levels[1].degs = &pool;

    hm_t mon = 1;
    int32_t pos = 0;
    uint32_t cf = 1;
    res_dpoly_t column = {.len = 1, .mon = &mon, .pos = &pos, .cf = &cf};
    res_dpoly_t *diff[2] = {NULL, &column};
    res_diff_t rd = {.f = &frame, .fc = RES_FC, .d = diff, .nlv = 2, .thru = 1};

    b = res_betti_new(&frame, 2, 1, 1);
    RES_CHECK(b != NULL && res_betti_has_scalar_blocks(b),
            "adjacent equal multidegrees require computing the scalar rank");
    if (b != NULL) {
        for (int i = 0; i < 2; ++i) {
            RES_CHECK(res_betti_minimalize(b, &rd) == 0
                    && b->rank[1] == 1 && b->mrank[1] == 1
                    && b->betti[0] == 0 && b->betti[1] == 0
                    && b->mbetti[0] == 0 && b->mbetti[1] == 0,
                    "each minimalization cancels the two generators once");
        }
    }
    res_betti_free(&b);
    res_dgrp_free(&grp);
}

static void res_test_betti_frame_invariants(
        void
        )
{
    const int32_t lens[4] = {1,1,1,1};
    const int32_t exps[12] = {0,0,1,  0,2,0,  2,1,0,  3,0,0};
    const int32_t comps[4] = {1,1,1,1};
    const int32_t cfs[4] = {1,1,1,1};
    const int32_t ref[] = {
        0,0,1,  1,1,1,  1,2,1,  1,3,2,  2,3,1,  2,4,4,  3,5,2,  -1
    };

    res_check_betti("(z, y^2, x^2*y, x^3) has a frame through level four "
            "and a minimal resolution through level three",
            lens, exps, comps, cfs, NULL, 3, 1, 4, ref, 3, 2, 0, 5);
}

/* Six random cubics in four variables.  Every example above has scalar
 * blocks whose pivots happen to be plus or minus one, so the elimination
 * gets the right rank even without normalizing its pivot rows; here the
 * coefficients are generic and it does not.  This is the only check in the
 * file that fails when res_ech_rank stops dividing by the pivot. */
static void res_test_betti_generic_cubics(
        void
        )
{
    const int32_t lens[6]   = {3, 3, 3, 3, 3, 3};
    const int32_t exps[72]  = {
        0,1,2,0,  1,1,0,1,  0,2,0,1,
        1,0,0,2,  1,1,1,0,  1,2,0,0,
        1,0,1,1,  0,1,1,1,  1,0,0,2,
        2,1,0,0,  1,0,2,0,  2,0,0,1,
        1,0,2,0,  1,1,1,0,  2,0,0,1,
        0,0,1,2,  1,1,1,0,  2,0,1,0
    };
    const int32_t cfs[18]   = {
         3277, 10825, 23704,
        22284, 19561, 23260,
        19176, 20404, 27057,
         3298,  4024,  8445,
         1838, 10295,  1669,
        12895, 14444, 10377
    };
    const int32_t comps[18] = {
        1,1,1, 1,1,1, 1,1,1, 1,1,1, 1,1,1, 1,1,1
    };
    const int32_t ref[]     = {
        0,0,1,
        1,3,6,
        2,5,12,  2,6,2,
        3,6,6,   3,7,6,
        4,8,3,
        -1
    };

    res_check_betti("six generic cubics minimalize from the frame "
            "1,18,39,30,8 to 1,6,14,12,3",
            lens, exps, comps, cfs, NULL, 4, 1, 6, ref, 4, 4, 1, 8);
}

/* Gr(2,6), with the pairs in colexicographic order as in Grassmannian.
 * Compare orbit ranks with actual scalar elimination, and edge counts
 * with the explicit frame. Removing one relation breaks the symmetry
 * while leaving all the remaining equations weight homogeneous. */
static void res_test_betti_plucker(void)
{
    int32_t lens[15], exps[45*15] = {0}, comps[45], cfs[45];
    int32_t x[6][6], n = 0;
    for (int j = 1; j < 6; ++j) {
        for (int i = 0; i < j; ++i) {
            x[i][j] = n++;
        }
    }
    n = 0;
    for (int l = 3; l < 6; ++l) {
        for (int k = 2; k < l; ++k) {
            for (int j = 1; j < k; ++j) {
                for (int i = 0; i < j; ++i) {
                    const int32_t pairs[6] = {
                        x[i][j], x[k][l], x[i][k], x[j][l], x[i][l], x[j][k]
                    };
                    lens[n++] = 3;
                    for (int t = 0; t < 3; ++t) {
                        const int u = 3*(n-1) + t;
                        exps[15*u + pairs[2*t]] = 1;
                        exps[15*u + pairs[2*t+1]] = 1;
                        comps[u] = 1;
                        cfs[u] = t == 1 ? -1 : 1;
                    }
                }
            }
        }
    }

    const int32_t primes[] = {2, RES_FC};
    for (int i = 0; i < 2; ++i) {
        for (int gens = 14; gens <= 15; ++gens) {
            for (int minimal = 0; minimal <= 1; ++minimal) {
                int32_t nl[2], d[2], *tab[2], *num[2];
                int64_t size[2];
                for (int verify = 0; verify <= 1; ++verify) {
                    size[verify] = export_module_betti(malloc, nl+verify, d+verify,
                            NULL, tab+verify, num+verify, NULL, NULL, NULL, NULL,
                            NULL, lens, exps, comps, cfs, NULL, primes[i], 0,
                            NULL, NULL, 15, 1, gens, 0, minimal, verify,
                            12, 1, 0, 2, 0);
                }
                RES_CHECK(size[0] > 0 && size[0] == size[1] && nl[0] == nl[1]
                        && d[0] == d[1] && memcmp(num[0], num[1],
                            (d[0]+1)*sizeof(int32_t)) == 0
                        && memcmp(tab[0], tab[1],
                            nl[0]*(d[0]+1)*sizeof(int32_t)) == 0,
                        "the Plucker table and numerator agree with the full frame");
                for (int j = 0; j < 2; ++j) {
                    free_module_betti_result_data(free, tab+j, num+j);
                }
            }
        }
    }
}

/* Truncation keeps the head of the table, but Hilbert information needs
 * the whole alternating sum and has to be refused. */
static void res_test_betti_truncation(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    int32_t cfs[3]         = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};

    int32_t nlv = 0, maxdeg = 0;
    int32_t *tab = NULL, *num = NULL;

    int32_t c1[3] = {1, 1, 1};
    const int64_t n = export_module_betti(malloc, &nlv, &maxdeg, NULL,
            &tab, NULL, NULL, NULL, NULL, NULL, NULL,
            lens, exps, comps, c1, NULL, 32003, 0, RES_STRATEGY(RES_MORD_POT),
            NULL, 3, 1, 3, 2 /* truncate */, 1, 1, 12, 1, 0, 2, 0);

    /* The frame is built to level three so that beta_2 knows about d_3,
     * hence eight elements, but only levels zero to two are reported. */
    RES_CHECK(n == 8 && nlv == 3 && tab != NULL,
            "truncating the Koszul table at level two keeps 1,3,3");
    if (tab != NULL) {
        RES_CHECK(tab[0*(maxdeg+1)+0] == 1 && tab[1*(maxdeg+1)+1] == 3
                && tab[2*(maxdeg+1)+2] == 3,
                "the truncated table is the head of the full one");
    }
    free_module_betti_result_data(free, &tab, &num);

    RES_CHECK(export_module_betti(malloc, &nlv, &maxdeg, NULL,
                &tab, &num, NULL, NULL, NULL, NULL, NULL,
                lens, exps, comps, cfs, NULL, 32003, 0, RES_STRATEGY(RES_MORD_POT),
                NULL, 3, 1, 3, 2, 1, 1, 12, 1, 0, 2, 0) == 0,
            "a truncated resolution has no Hilbert numerator");
    RES_CHECK(tab == NULL && num == NULL,
            "a rejected Betti call allocates nothing");
    RES_CHECK(export_module_betti(malloc, &nlv, &maxdeg, NULL,
                &tab, NULL, NULL, NULL, NULL, NULL, NULL,
                lens, exps, comps, cfs, NULL, 32003, 0,
                RES_STRATEGY(RES_MORD_SCHREYER),
                NULL, 3, 1, 3, 0, 1, 1, 12, 1, 0, 2, 0) == 0,
            "the Schreyer order is refused as a base by the Betti table");
}

static void res_test_comp_betti(
        void
        )
{
    const int32_t lens[] = {2, 2, 2};
    const int32_t exps[] = {
        2,0,0, 0,1,1,  0,2,0, 1,0,1,  0,0,2, 1,1,0
    };
    const int32_t comps[] = {1, 1, 1, 1, 1, 1};
    const int32_t cfs[] = {1, 1, 1, 1, 1, 1};
    const int32_t vdeg[] = {1,0, 1,1, 1,2};
    const int32_t tord[] = {3};
    const int32_t row_deg[] = {4, 2};
    const res_grading_t grading = {1, 1, tord, vdeg, NULL};
    res_comp_t *c = res_comp_new(lens, exps, comps, cfs, row_deg, RES_FC, 0,
            NULL, &grading, 3, 1, 3, 0, 12, 1, 0, 2, 0);
    RES_CHECK(c != NULL, "created the multigraded Betti handle");
    if (c == NULL) {
        return;
    }

    int32_t *len = NULL, *exp = NULL, *comp = NULL;
    void *cf = NULL;
    RES_CHECK(res_comp_differential(malloc, c, 2, &len, &exp, &comp, &cf) > 0,
            "filled a differential prefix before the Betti query");
    free_module_differential_data(free, &len, &exp, &comp, &cf);

    for (int32_t limit = 0; limit <= 1; ++limit) {
        int32_t nlv = 0, md = 0, shift = 0, pd = 0, reg = 0, dim = 0;
        int32_t rnlv = 0, rmd = 0;
        int64_t deg = 0;
        int32_t *betti = NULL, *reference = NULL;
        res_mtable_t mt, rmt;

        const int64_t count = res_comp_betti(malloc, c, &nlv, &md, &shift,
                &betti, NULL, limit ? NULL : &pd, limit ? NULL : &reg,
                limit ? NULL : &dim, limit ? NULL : &deg, &mt, limit, 1, 1);
        const int64_t ref = export_module_betti(malloc, &rnlv, &rmd, NULL,
                &reference, NULL, NULL, NULL, NULL, NULL, &rmt,
                lens, exps, comps, cfs, row_deg, RES_FC, 0, NULL, &grading,
                3, 1, 3, limit, 1, 0, 12, 1, 0, 2, 0);
        const size_t width = (size_t)md + 1;
        RES_CHECK(count > 0 && count == ref && nlv == rnlv && md == rmd
                && betti != NULL && reference != NULL && shift == 4
                && memcmp(betti, reference,
                    (size_t)nlv * width * sizeof(int32_t)) == 0,
                "the complete and truncated handle tables match one-shot");
        RES_CHECK(mt.dlen == 2 && mt.ndegs > 0 && mt.ndegs == rmt.ndegs
                && mt.nlevels == rmt.nlevels
                && mt.degshift[0] == 4 && mt.degshift[1] == 2
                && memcmp(mt.degs, rmt.degs, (size_t)mt.ndegs * 2
                    * sizeof(int32_t)) == 0
                && memcmp(mt.betti, rmt.betti, (size_t)mt.nlevels * mt.ndegs
                    * sizeof(int32_t)) == 0,
                "multidegrees and Betti numbers agree over the torsion grading");
        if (limit == 0) {
            RES_CHECK(pd == 3 && reg == 7 && dim == 0 && deg == 8,
                    "complete queries report the invariants in caller degrees");
        } else {
            RES_CHECK(mt.hilbnum == NULL,
                    "a truncated query omits the multigraded Hilbert numerator");
        }
        free_module_betti_result_data(free, &betti, NULL);
        free_module_betti_result_data(free, &reference, NULL);
        free_module_mtable_data(free, &mt);
        free_module_mtable_data(free, &rmt);
    }
    res_comp_free(&c);

    c = res_comp_new(lens, exps, comps, cfs, row_deg, RES_FC, 0,
            NULL, &grading, 3, 1, 3, 2, 12, 1, 0, 2, 0);
    RES_CHECK(c != NULL && !res_comp_is_complete(c), "created a bounded handle");
    if (c != NULL) {
        int32_t nlv = 0, md = 0;
        int32_t *betti = NULL;
        RES_CHECK(res_comp_betti(malloc, c, &nlv, &md, NULL, &betti,
                    NULL, NULL, NULL, NULL, NULL, NULL, 2, 1, 0) == 0
                && nlv == 0 && betti == NULL,
                "an exact table rejects a missing lookahead level");
        RES_CHECK(res_comp_betti(malloc, c, &nlv, &md, NULL, &betti,
                    NULL, NULL, NULL, NULL, NULL, NULL, 2, 0, 0) > 0
                && nlv == 3 && betti != NULL,
                "frame ranks are available through the handle ceiling");
        free_module_betti_result_data(free, &betti, NULL);
        RES_CHECK(res_comp_betti(NULL, c, &nlv, &md, NULL, &betti,
                    NULL, NULL, NULL, NULL, NULL, NULL, 1, 1, 0) == 0
                && nlv == 0 && betti == NULL,
                "allocation failure leaves a clean result");
        RES_CHECK(res_comp_betti(malloc, c, &nlv, &md, NULL, &betti,
                    NULL, NULL, NULL, NULL, NULL, NULL, 1, 1, 0) > 0
                && nlv == 2 && betti != NULL && md >= 2 && betti[md + 3] == 3,
                "a retry can compute exact Betti numbers with one lookahead level");
        free_module_betti_result_data(free, &betti, NULL);
    }
    res_comp_free(&c);
}

/* The normalized table fits even when a requested scalar in the caller's
 * grading does not. A failed query must leave the same handle usable. */
static void res_test_comp_betti_degree_range(void)
{
    const int32_t one = 1, two = 2, row = INT32_MAX;
    int32_t nlv, md, shift, reg, *tab;
    res_comp_t *c = res_comp_new(&one, &two, &one, &one, &row, RES_FC, 0,
            NULL, NULL, 1, 1, 1, 0, 12, 1, 0, 2, 0);
    RES_CHECK(c != NULL, "constructed the shifted quadratic hypersurface");
    if (c == NULL) {
        return;
    }
    RES_CHECK(res_comp_betti(malloc, c, &nlv, &md, NULL, &tab, NULL, NULL,
                &reg, NULL, NULL, NULL, 0, 1, 0) == 0 && nlv == 0 && tab == NULL,
            "regularity INT32_MAX + 1 is reported as out of range");
    RES_CHECK(res_comp_betti(malloc, c, &nlv, &md, &shift, &tab, NULL, NULL,
                NULL, NULL, NULL, NULL, 0, 1, 0) == 2 && nlv == 2 && md == 2
                && shift == INT32_MAX && tab[0] == 1 && tab[5] == 1,
            "the same handle returns the normalized table and exact shift");
    free_module_betti_result_data(free, &tab, NULL);
    res_comp_free(&c);

    const res_grading_t grading = {.r = 1, .degs = &one, .heft = &two};
    RES_CHECK(export_module_betti(malloc, &nlv, &md, &shift, &tab, NULL, NULL,
                NULL, NULL, NULL, NULL, &one, &one, &one, &one, &row, RES_FC,
                0, NULL, &grading, 1, 1, 1, 0, 1, 0, 12, 1, 0, 2, 0) == 0
                && nlv == 0 && tab == NULL,
            "one-shot Betti rejects an unrepresentable weighted shift");

    c = res_comp_new(&one, &one, &one, &one, NULL, 4, 0, NULL, NULL,
            1, 1, 1, 0, 12, 1, 0, 2, 0);
    RES_CHECK(c == NULL, "a resolution handle requires a prime characteristic");
    res_comp_free(&c);

    /* Three large positive products exceed int64_t before cancellation. */
    const int32_t m = INT32_MAX;
    const int32_t v[] = {0,0,0, 0,0,0, 1}, heft[] = {m,m,m, m,m,m, 1};
    const int32_t rows[] = {m,m,m, -m,-m,-m, 7};
    const res_grading_t wide = {.r = 7, .degs = v, .heft = heft};
    RES_CHECK(export_module_betti(malloc, &nlv, &md, &shift, NULL, NULL, NULL,
                &reg, NULL, NULL, NULL, &one, &one, &one, &one, rows, RES_FC,
                0, NULL, &wide, 1, 1, 1, 0, 1, 0, 12, 1, 0, 2, 0) == 2
                && shift == 7 && reg == 7,
            "large cancelling heft products preserve a representable result");
}

int main(void)
{
    res_test_betti_koszul();
    res_test_betti_nonminimal();
    res_test_betti_mixed_koszul();
    res_test_betti_twisted_cubic();
    res_test_betti_block_order();
    res_test_betti_module();
    res_test_betti_row_degrees();
    res_test_betti_monomial();
    res_test_betti_frame_invariants();
    res_test_betti_minimalize_twice();
    res_test_betti_generic_cubics();
    res_test_betti_plucker();
    res_test_betti_truncation();
    res_test_weighted_betti();
    res_test_multigraded_betti();
    res_test_multigraded_module();
    res_test_torsion_betti();
    res_test_explicit_standard_grading();
    res_test_comp_betti();
    res_test_comp_betti_degree_range();
    return res_test_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
