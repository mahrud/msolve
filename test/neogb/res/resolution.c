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

/* Two classical resolutions exercise the module entry point with realistic
 * maps rather than synthetic generators.
 *
 * For the twisted cubic I = (xz-y^2, xw-yz, yw-z^2), Hilbert--Burch gives
 *
 *   0 <- R/I <- R <- R(-2)^3 <- R(-3)^2 <- 0,
 *
 * with columns (z,-y,x) and (-w,z,-y) in the second differential.  The
 * catalecticant A = {{x,y,z},{y,z,w}} has resolution
 *
 *   0 <- coker A <- R^2 <- R(-1)^3 <- R(-3) <- 0,
 *
 * whose last map is the signed vector of the same three quadrics.  Under
 * POT, reducing the columns of A exposes those maximal minors as three
 * pure component-2 basis elements, giving a useful cross-check between the
 * two computations. */
static void res_test_classical_resolutions(
        void
        )
{
    const uint32_t fc = 32003;

    /* --- first differential of the twisted cubic -------------------- */
    const int32_t tc_lens[3] = {2, 2, 2};
    const int32_t tc_exps[24] = {
        1,0,1,0,  0,2,0,0,   /* xz - y^2 */
        1,0,0,1,  0,1,1,0,   /* xw - yz  */
        0,1,0,1,  0,0,2,0    /* yw - z^2 */
    };
    const int32_t tc_comps[6] = {1, 1, 1, 1, 1, 1};
    int32_t tc_cfs[6] = {1, -1, 1, -1, 1, -1};
    const int32_t tc_row_degs[1] = {0};

    const int32_t tc_gb_lens[3] = {2, 2, 2};
    const int32_t tc_gb_exps[24] = {
        0,0,2,0,  0,1,0,1,   /* z^2 - yw */
        0,1,1,0,  1,0,0,1,   /* yz  - xw */
        0,2,0,0,  1,0,1,0    /* y^2 - xz */
    };
    const int32_t tc_gb_comps[6] = {1, 1, 1, 1, 1, 1};
    const int32_t tc_gb_cfs[6] = {1, 32002, 1, 32002, 1, 32002};

    int32_t tc_bld = 0, *tc_blen = NULL, *tc_bexp = NULL;
    int32_t *tc_bcomp = NULL;
    void *tc_bcf = NULL;
    const int64_t tc_nterms = export_module_f4(malloc,
            &tc_bld, &tc_blen, &tc_bexp, &tc_bcomp, &tc_bcf,
            tc_lens, tc_exps, tc_comps, tc_cfs, tc_row_degs,
            fc, 0, RES_STRATEGY(RES_MORD_POT), NULL, NULL /* stop */,
            NULL /* quot */, 4, 1, 3, 12, 1, 0, 2, 1, 0);

    const int tc_shape_ok = tc_bld == 3 && tc_nterms == 6
        && tc_blen != NULL && tc_bexp != NULL
        && tc_bcomp != NULL && tc_bcf != NULL;
    RES_CHECK(tc_shape_ok,
            "the twisted cubic first differential has three quadratic "
            "Groebner generators");
    RES_CHECK(tc_shape_ok
            && memcmp(tc_blen, tc_gb_lens, sizeof(tc_gb_lens)) == 0
            && memcmp(tc_bexp, tc_gb_exps, sizeof(tc_gb_exps)) == 0
            && memcmp(tc_bcomp, tc_gb_comps, sizeof(tc_gb_comps)) == 0
            && memcmp(tc_bcf, tc_gb_cfs, sizeof(tc_gb_cfs)) == 0,
            "the twisted cubic first differential matches its reference "
            "reduced basis");

    /* --- Hilbert--Burch differential of the twisted cubic ------------ */
    const int32_t hb_lens[2] = {3, 3};
    const int32_t hb_exps[24] = {
        0,0,1,0,  0,1,0,0,  1,0,0,0,   /* (z,-y,x)  */
        0,0,0,1,  0,0,1,0,  0,1,0,0    /* (-w,z,-y) */
    };
    const int32_t hb_comps[6] = {1, 2, 3, 1, 2, 3};
    int32_t hb_cfs[6] = {1, -1, 1, -1, 1, -1};
    const int32_t hb_row_degs[3] = {2, 2, 2};

    const int32_t hb_gb_lens[3] = {4, 3, 3};
    const int32_t hb_gb_exps[40] = {
        0,0,2,0,  0,1,0,1,  0,1,1,0,  1,0,0,1,
        0,0,0,1,  0,0,1,0,  0,1,0,0,
        0,0,1,0,  0,1,0,0,  1,0,0,0
    };
    const int32_t hb_gb_comps[10] = {2,2,3,3, 1,2,3, 1,2,3};
    const int32_t hb_gb_cfs[10] = {
        1,32002,32002,1, 1,32002,1, 1,32002,1
    };

    int32_t hb_bld = 0, *hb_blen = NULL, *hb_bexp = NULL;
    int32_t *hb_bcomp = NULL;
    void *hb_bcf = NULL;
    const int64_t hb_nterms = export_module_f4(malloc,
            &hb_bld, &hb_blen, &hb_bexp, &hb_bcomp, &hb_bcf,
            hb_lens, hb_exps, hb_comps, hb_cfs, hb_row_degs,
            fc, 0, RES_STRATEGY(RES_MORD_POT), NULL, NULL /* stop */,
            NULL /* quot */, 4, 3, 2, 12, 1, 0, 2, 1, 0);

    const int hb_shape_ok = hb_bld == 3 && hb_nterms == 10
        && hb_blen != NULL && hb_bexp != NULL
        && hb_bcomp != NULL && hb_bcf != NULL;
    RES_CHECK(hb_shape_ok,
            "the twisted cubic Hilbert-Burch columns acquire one module "
            "Groebner generator");
    RES_CHECK(hb_shape_ok
            && memcmp(hb_blen, hb_gb_lens, sizeof(hb_gb_lens)) == 0
            && memcmp(hb_bexp, hb_gb_exps, sizeof(hb_gb_exps)) == 0
            && memcmp(hb_bcomp, hb_gb_comps, sizeof(hb_gb_comps)) == 0
            && memcmp(hb_bcf, hb_gb_cfs, sizeof(hb_gb_cfs)) == 0,
            "the twisted cubic Hilbert-Burch differential matches its "
            "reference module basis");

    /* --- presentation of coker {{x,y,z},{y,z,w}} -------------------- */
    const int32_t cat_lens[3] = {2, 2, 2};
    const int32_t cat_exps[24] = {
        1,0,0,0,  0,1,0,0,   /* (x,y) */
        0,1,0,0,  0,0,1,0,   /* (y,z) */
        0,0,1,0,  0,0,0,1    /* (z,w) */
    };
    const int32_t cat_comps[6] = {1, 2, 1, 2, 1, 2};
    int32_t cat_cfs[6] = {1, 1, 1, 1, 1, 1};
    const int32_t cat_row_degs[2] = {0, 0};

    const int32_t cat_gb_lens[6] = {2, 2, 2, 2, 2, 2};
    const int32_t cat_gb_exps[48] = {
        0,0,2,0,  0,1,0,1,
        0,1,1,0,  1,0,0,1,
        0,2,0,0,  1,0,1,0,
        0,0,1,0,  0,0,0,1,
        0,1,0,0,  0,0,1,0,
        1,0,0,0,  0,1,0,0
    };
    const int32_t cat_gb_comps[12] = {2,2, 2,2, 2,2, 1,2, 1,2, 1,2};
    const int32_t cat_gb_cfs[12] = {
        1,32002, 1,32002, 1,32002, 1,1, 1,1, 1,1
    };

    int32_t cat_bld = 0, *cat_blen = NULL, *cat_bexp = NULL;
    int32_t *cat_bcomp = NULL;
    void *cat_bcf = NULL;
    const int64_t cat_nterms = export_module_f4(malloc,
            &cat_bld, &cat_blen, &cat_bexp, &cat_bcomp, &cat_bcf,
            cat_lens, cat_exps, cat_comps, cat_cfs, cat_row_degs,
            fc, 0, RES_STRATEGY(RES_MORD_POT), NULL, NULL /* stop */,
            NULL /* quot */, 4, 2, 3, 12, 1, 0, 2, 1, 0);

    const int cat_shape_ok = cat_bld == 6 && cat_nterms == 12
        && cat_blen != NULL && cat_bexp != NULL
        && cat_bcomp != NULL && cat_bcf != NULL;
    RES_CHECK(cat_shape_ok,
            "the catalecticant cokernel presentation has six module "
            "Groebner generators");
    RES_CHECK(cat_shape_ok
            && memcmp(cat_blen, cat_gb_lens, sizeof(cat_gb_lens)) == 0
            && memcmp(cat_bexp, cat_gb_exps, sizeof(cat_gb_exps)) == 0
            && memcmp(cat_bcomp, cat_gb_comps, sizeof(cat_gb_comps)) == 0
            && memcmp(cat_bcf, cat_gb_cfs, sizeof(cat_gb_cfs)) == 0,
            "the catalecticant cokernel presentation matches its reference "
            "module basis");

    /* Its first three POT basis elements are the maximal minors, supported
     * in component 2.  They must agree term-for-term with the twisted
     * cubic basis above; these are the entries of the last differential
     * R(-3) -> R(-1)^3 in the cokernel resolution. */
    RES_CHECK(tc_shape_ok && cat_shape_ok
            && memcmp(cat_bexp, tc_bexp, sizeof(tc_gb_exps)) == 0
            && memcmp(cat_bcf, tc_bcf, sizeof(tc_gb_cfs)) == 0,
            "the cokernel resolution recovers the twisted cubic maximal "
            "minors");

    free_module_f4_result_data(
            free, &tc_blen, &tc_bexp, &tc_bcomp, &tc_bcf);
    free_module_f4_result_data(
            free, &hb_blen, &hb_bexp, &hb_bcomp, &hb_bcf);
    free_module_f4_result_data(
            free, &cat_blen, &cat_bexp, &cat_bcomp, &cat_bcf);
}

/* --------------------------------------------------------------------- *
 *  Schreyer frames
 *
 *  Every reference table below was read off Macaulay2's
 *
 *      betti res(M, Strategy => Nonminimal)
 *
 *  over the same prime, which is the resolution whose ranks the frame
 *  predicts.  They are written as (level, degree, rank) triples, one per
 *  nonzero entry, terminated by a negative level; Macaulay2 prints the
 *  same numbers with the rows indexed by the slanted degree, degree minus
 *  level. */
static void res_check_frame(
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
        const int32_t *ref
        )
{
    int32_t i, l, d;

    int32_t nlv = 0, maxdeg = 0, *betti = NULL;
    const int64_t nelts = export_module_frame(malloc, &nlv, &maxdeg, &betti,
            lens, exps, comps, cfs, row_degs, 32003, 0 /* drl */,
            RES_STRATEGY(RES_MORD_POT), NULL, nv, nrows, ngens, max_level,
            12 /* ht size */, 1 /* threads */, 0 /* max pairs */,
            2 /* la */, 0 /* info */);

    int64_t rtotal = 0;
    int32_t rlevels = 0;
    for (i = 0; ref[i] >= 0; i += 3) {
        rtotal += ref[i+2];
        if (ref[i] + 1 > rlevels) {
            rlevels = ref[i] + 1;
        }
    }

    RES_CHECK(nelts == rtotal && betti != NULL, what);
    if (betti == NULL || nelts != rtotal) {
        free_module_frame_result_data(free, &betti);
        return;
    }
    RES_CHECK(nlv == rlevels, "the frame has the expected number of levels");

    /* every reference entry is present, and nothing else is */
    int ok = nlv == rlevels;
    for (i = 0; ref[i] >= 0 && ok; i += 3) {
        if (ref[i+1] > maxdeg
                || betti[ref[i]*(maxdeg+1) + ref[i+1]] != ref[i+2]) {
            ok = 0;
        }
    }
    int64_t seen = 0;
    for (l = 0; l < nlv; ++l) {
        for (d = 0; d <= maxdeg; ++d) {
            seen += betti[l*(maxdeg+1) + d];
        }
    }
    RES_CHECK(ok && seen == rtotal, "the frame ranks match their reference "
            "Macaulay2 nonminimal Betti table");

    /* The frame is a subcomplex of the Taylor complex on level 1, so it
     * stops by that many levels.  Note this is *not* nv: the frame is a
     * nonminimal resolution and res_test_frame_past_nv is a three variable
     * example that reaches level four. */
    int32_t ngb = 0;
    if (nlv > 1) {
        for (d = 0; d <= maxdeg; ++d) {
            ngb += betti[1*(maxdeg+1) + d];
        }
    }
    RES_CHECK(nlv <= ngb + 1, "the frame stops by the length of the Taylor "
            "complex on the Gröbner basis");

    free_module_frame_result_data(free, &betti);
}

/* The Koszul complex, the one case where the frame is forced: the lead
 * terms are the variables themselves. */
static void res_test_frame_koszul(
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

    res_check_frame("the Koszul frame of (x,y,z) has 1+3+3+1 elements",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 0, ref);
}

/* The Hilbert-Burch case: the Groebner basis is already a minimal
 * generating set, so the frame is the minimal resolution. */
static void res_test_frame_twisted_cubic(
        void
        )
{
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[24] = {
        1,0,1,0,  0,2,0,0,   /* xz - y^2 */
        1,0,0,1,  0,1,1,0,   /* xw - yz  */
        0,1,0,1,  0,0,2,0    /* yw - z^2 */
    };
    const int32_t cfs[6]   = {1, -1, 1, -1, 1, -1};
    const int32_t comps[6] = {1, 1, 1, 1, 1, 1};
    const int32_t ref[]    = {
        0,0,1,  1,2,3,  2,3,2,  -1
    };

    res_check_frame("the twisted cubic frame is its Hilbert-Burch resolution",
            lens, exps, comps, cfs, NULL, 4, 1, 3, 0, ref);
}

/* A genuinely nonminimal frame: three quadrics that form a complete
 * intersection, whose minimal resolution is 1,3,3,1 in degrees 0,2,4,6
 * while the frame is 1,6,8,3.  This is the case that would silently pass
 * if the frame merely reproduced minimal Betti numbers. */
static void res_test_frame_nonminimal(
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
        0,0,1,
        1,2,3,  1,3,2,  1,4,1,
        2,3,2,  2,4,4,  2,5,2,
        3,5,2,  3,6,1,
        -1
    };

    res_check_frame("a complete intersection of three quadrics has the "
            "nonminimal frame 1,6,8,3",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 0, ref);
}

/* Discriminating test for the within-block storage order, which is degree
 * ascending and then ring order *descending*.  For (z^2, y^2 z, y^3) that
 * gives the frame 1,3,3,1, which is what Macaulay2 reports; flipping the
 * direction in res_frame_cmp_mono gives 1,3,2 instead -- a valid frame,
 * a smaller one, and the wrong one.  Direction is not about size: on
 * (z, y^3, x y^2, x^2) the sizes come out the other way round, 1,4,5,2
 * for descending against 1,4,6,4,1 for ascending.
 *
 * The classical (x^2, xy, y^3) does *not* discriminate -- both directions
 * give 1,3,2 -- so it is kept only as a second small case. */
static void res_test_frame_block_order(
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

    const int32_t dexps[9] = {0,0,2,  0,2,1,  0,3,0};
    const int32_t dref[]   = {
        0,0,1,  1,2,1,  1,3,2,  2,4,2,  2,5,1,  3,5,1,  -1
    };

    res_check_frame("(z^2, y^2 z, y^3) has the frame 1,3,3,1, so blocks "
            "are ordered by descending monomial",
            lens, dexps, comps, cfs, NULL, 3, 1, 3, 0, dref);

    res_check_frame("(x^2, xy, y^3) has the frame 1,3,2",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 0, ref);
}

/* The frame is a *nonminimal* resolution, so Hilbert's syzygy theorem
 * does not bound its length: (z, y^2, x^2 y, x^3) resolves in three
 * variables but its frame runs to level four, 1,4,6,4,1.  Macaulay2 shows
 * the same table once LengthLimit is raised past its own default of nv,
 * which is exactly the truncation this used to hide behind. */
static void res_test_frame_past_nv(
        void
        )
{
    const int32_t lens[4]   = {1, 1, 1, 1};
    const int32_t exps[12]  = {0,0,1,  0,2,0,  2,1,0,  3,0,0};
    const int32_t cfs[4]    = {1, 1, 1, 1};
    const int32_t comps[4]  = {1, 1, 1, 1};
    const int32_t ref[]     = {
        0,0,1,
        1,1,1,  1,2,1,  1,3,2,
        2,3,1,  2,4,4,  2,5,1,
        3,5,3,  3,6,1,
        4,6,1,
        -1
    };

    res_check_frame("the frame of (z, y^2, x^2 y, x^3) reaches level four "
            "in three variables",
            lens, exps, comps, cfs, NULL, 3, 1, 4, 0, ref);
}

/* A rank two module rather than an ideal: the cokernel of the
 * catalecticant, whose level 0 already has two elements. */
static void res_test_frame_module(
        void
        )
{
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[24] = {
        1,0,0,0,  0,1,0,0,   /* (x,y) */
        0,1,0,0,  0,0,1,0,   /* (y,z) */
        0,0,1,0,  0,0,0,1    /* (z,w) */
    };
    const int32_t cfs[6]   = {1, 1, 1, 1, 1, 1};
    const int32_t comps[6] = {1, 2, 1, 2, 1, 2};
    const int32_t rd[2]    = {0, 0};
    const int32_t ref[]    = {
        0,0,2,
        1,1,3,  1,2,3,
        2,2,3,  2,3,2,
        3,3,1,
        -1
    };

    res_check_frame("the catalecticant cokernel has the frame 2,6,5,1",
            lens, exps, comps, cfs, rd, 4, 2, 3, 0, ref);
}

/* Degree shifts of the ambient free module have to reach the frame, not
 * just the Groebner basis: the columns of {{x^2,y^2},{z,w}} are
 * homogeneous only because the second row sits in degree one.  Getting
 * the shift wrong moves half the table without changing any rank. */
static void res_test_frame_row_degrees(
        void
        )
{
    const int32_t lens[2]  = {2, 2};
    const int32_t exps[16] = {
        2,0,0,0,  0,0,1,0,   /* (x^2, z) */
        0,2,0,0,  0,0,0,1    /* (y^2, w) */
    };
    const int32_t cfs[4]   = {1, 1, 1, 1};
    const int32_t comps[4] = {1, 2, 1, 2};
    const int32_t rd[2]    = {0, 1};
    const int32_t ref[]    = {
        0,0,1,  0,1,1,
        1,2,2,  1,4,1,
        2,4,1,
        -1
    };

    res_check_frame("row degrees shift the frame of coker {{x2,y2},{z,w}}",
            lens, exps, comps, cfs, rd, 4, 2, 2, 0, ref);
}

/* Truncating at a level must give exactly the head of the full frame. */
static void res_test_frame_truncation(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};
    const int32_t ref[]    = {
        0,0,1,  1,1,3,  2,2,3,  -1
    };

    res_check_frame("truncating the Koszul frame at level 2 keeps 1,3,3",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 2, ref);
}

static void res_test_frame_rejects_bad_input(
        void
        )
{
    const int32_t lens[1]  = {1};
    const int32_t exps[3]  = {1, 0, 0};
    int32_t cfs[1]         = {1};
    const int32_t comps[1] = {1};

    int32_t nlv = 0, maxdeg = 0, *betti = NULL;

    RES_CHECK(export_module_frame(malloc, &nlv, &maxdeg, &betti,
                lens, exps, comps, cfs, NULL, 32003, 0,
                RES_STRATEGY(RES_MORD_SCHREYER), NULL,
                3, 1, 1, 0, 12, 1, 0, 2, 0) == 0,
            "the Schreyer order is refused as a base order by the frame");
    RES_CHECK(betti == NULL && nlv == 0,
            "a rejected frame call allocates nothing");

    RES_CHECK(export_module_frame(malloc, &nlv, &maxdeg, &betti,
                lens, exps, comps, cfs, NULL, 0 /* char 0 */, 0,
                RES_STRATEGY(RES_MORD_POT), NULL, 3, 1, 1, 0, 12, 1, 0, 2, 0) == 0,
            "characteristic zero is refused by the frame");
}

static void res_test_frame_rejects_exponent_overflow(
        void
        )
{
    const int32_t lens[2]  = {1, 1};
    const int32_t exponent = EXP_MAX / 2 + 1;
    const int32_t exps[4]  = {exponent, 0,  0, exponent};
    int32_t cfs[2]         = {1, 1};
    const int32_t comps[2] = {1, 1};
    int32_t nlv = 0, maxdeg = 0, *betti = NULL;

    RES_CHECK(export_module_frame(malloc, &nlv, &maxdeg, &betti,
                lens, exps, comps, cfs, NULL, 32003, 0, RES_STRATEGY(RES_MORD_POT), NULL,
                2, 1, 2, 0, 12, 1, 0, 2, 0) == 0,
            "a lifted monomial exceeding the exponent representation is refused");
    RES_CHECK(betti == NULL && nlv == 0,
            "exponent overflow publishes no partial frame");
}

/* The resolution kept alive reports multidegrees too, and they have to be
 * the ones the one shot entry point tabulates. */
static void res_test_comp_multidegrees(
        void
        )
{
    const int32_t vdegs[8] = {1,0,  1,0,  0,1,  0,1};
    const int32_t heft[2]  = {1, 1};
    const res_grading_t grading = {2, 0, NULL, vdegs, heft};

    const int32_t lens[3]   = {1, 1, 1};
    const int32_t exps[12]  = {1,0,1,0,  0,1,0,1,  1,0,0,1};
    const int32_t comps[3]  = {1, 1, 1};
    int32_t cfs[3]          = {1, 1, 1};

    res_comp_t *c = res_comp_new(lens, exps, comps, cfs, NULL, RES_FC, 0,
            NULL, &grading, 4, 1, 3, 0, 12, 1, 0, 2, 0);

    RES_CHECK(c != NULL, "a multigraded resolution handle is built");
    if (c == NULL) {
        return;
    }

    RES_CHECK(res_comp_glen(c) == 2,
            "the handle reports the grading's degree length");

    int32_t shift[2] = {-1, -1};
    RES_CHECK(res_comp_multidegshift(c, shift) == 0
            && shift[0] == 0 && shift[1] == 0,
            "an unshifted ambient module has a zero multidegree shift");

    /* level 1 is the Gröbner basis of (ac, bd, ad), every element of which
     * sits in multidegree (1,1) */
    const int32_t rk = res_comp_rank(c, 1);
    RES_CHECK(rk == 3, "the multigraded frame has three level 1 elements");
    if (rk > 0) {
        int32_t *md = (int32_t *)malloc(
                (unsigned long)rk * 2 * sizeof(int32_t));
        int32_t *hd = (int32_t *)malloc(
                (unsigned long)rk * sizeof(int32_t));
        int ok = md != NULL && hd != NULL
            && res_comp_multidegrees(c, 1, md) == 0
            && res_comp_degrees(c, 1, hd) == 0;
        int32_t k;
        for (k = 0; ok && k < rk; ++k) {
            if (md[2*k] != 1 || md[2*k+1] != 1 || hd[k] != 2) {
                ok = 0;
            }
        }
        RES_CHECK(ok, "every level 1 generator sits in multidegree (1,1), "
                "of heft degree 2");
        free(md);
        free(hd);
    }

    res_comp_free(&c);
    RES_CHECK(c == NULL, "the multigraded handle is nulled on free");
}

/* The Koszul complex on (x,y,z), the one resolution that is forced all
 * the way down to the sign of every entry. */
static void res_test_resolution_koszul(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};
    const int32_t ranks[]  = {1, 3, 3, 1, -1};
    const int32_t degs[]   = {0,  1,1,1,  2,2,2,  3};

    /* d_1 = (x, y, z), the Gröbner basis in the frame's storage order,
     * which sorts a block by descending monomial */
    const int32_t rlen[7]  = {1, 1, 1,  2, 2, 2,  3};
    const int32_t rexp[]   = {
        1,0,0,   0,1,0,   0,0,1,
        1,0,0, 0,1,0,   1,0,0, 0,0,1,   0,1,0, 0,0,1,
        1,0,0, 0,1,0, 0,0,1
    };
    const int32_t rcomp[]  = {1, 1, 1,  2,1,  3,1,  3,2,  3,2,1};
    const int32_t p        = RES_FC;
    const int32_t rcf[]    = {
        1, 1, 1,
        1, p-1,   1, p-1,   1, p-1,
        1, p-1, 1
    };

    res_check_resolution("the Koszul resolution of (x,y,z) is 1,3,3,1",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 0, RES_SYZ_OF_GB,
            ranks, degs);

    res_res_t r;
    res_run_resolution(&r, lens, exps, comps, cfs, NULL,
            3, 1, 3, 0, RES_SYZ_OF_GB, RES_STRATEGY(RES_MORD_POT));
    if (r.nterms == 12 && r.nlv == 4) {
        res_check_differential("the Koszul differential matches its "
                "reference entry for entry", &r, 3, rlen, rexp, rcomp, rcf);
    } else {
        RES_CHECK(0, "the Koszul differential has twelve terms");
    }
    res_free_resolution(&r);
}

/* Hilbert--Burch: the frame is already the minimal resolution, and the
 * second differential is the classical 3 x 2 matrix. */
static void res_test_resolution_twisted_cubic(
        void
        )
{
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[24] = {
        1,0,1,0,  0,2,0,0,   /* xz - y^2 */
        1,0,0,1,  0,1,1,0,   /* xw - yz  */
        0,1,0,1,  0,0,2,0    /* yw - z^2 */
    };
    const int32_t cfs[6]   = {1, -1, 1, -1, 1, -1};
    const int32_t comps[6] = {1, 1, 1, 1, 1, 1};
    const int32_t ranks[]  = {1, 3, 2, -1};
    const int32_t degs[]   = {0,  2,2,2,  3,3};

    res_check_resolution("the twisted cubic resolves as 1,3,2",
            lens, exps, comps, cfs, NULL, 4, 1, 3, 0, RES_SYZ_OF_GB,
            ranks, degs);

    /* d_1 is y^2-xz, yz-xw, z^2-yw and d_2 the Hilbert--Burch columns
     * y e_2 - z e_1 - x e_3 and y e_3 - z e_2 + w e_1 */
    const int32_t p        = RES_FC;
    const int32_t rlen[5]  = {2, 2, 2,  3, 3};
    const int32_t rexp[]   = {
        0,2,0,0, 1,0,1,0,
        0,1,1,0, 1,0,0,1,
        0,0,2,0, 0,1,0,1,
        0,1,0,0, 0,0,1,0, 1,0,0,0,
        0,1,0,0, 0,0,1,0, 0,0,0,1
    };
    const int32_t rcomp[]  = {1,1, 1,1, 1,1,  2,1,3,  3,2,1};
    const int32_t rcf[]    = {
        1,p-1, 1,p-1, 1,p-1,
        1,p-1,p-1,
        1,p-1,1
    };

    res_res_t r;
    res_run_resolution(&r, lens, exps, comps, cfs, NULL,
            4, 1, 3, 0, RES_SYZ_OF_GB, RES_STRATEGY(RES_MORD_POT));
    if (r.nterms == 12 && r.nlv == 3) {
        res_check_differential("the twisted cubic differential is its "
                "Hilbert-Burch matrix", &r, 4, rlen, rexp, rcomp, rcf);
    } else {
        RES_CHECK(0, "the twisted cubic differential has twelve terms");
    }
    res_free_resolution(&r);
}

/* The case where the resolution is genuinely nonminimal: the frame 1,6,8,3
 * of a complete intersection of three quadrics whose minimal resolution is
 * 1,3,3,1.  This is also the example that forces the schedule -- level 2
 * in degree 3 reduces against a level 1 generator of degree 3, with
 * multiplier 1, so a slanted degree driver would need it before it had
 * been computed. */
static void res_test_resolution_nonminimal(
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
    const int32_t ranks[]  = {1, 6, 8, 3, -1};
    const int32_t degs[]   = {
        0,
        2,2,2,3,3,4,
        3,3,4,4,4,4,5,5,
        5,5,6
    };

    res_check_resolution("a complete intersection of three quadrics has "
            "the nonminimal resolution 1,6,8,3",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 0, RES_SYZ_OF_GB,
            ranks, degs);
}

/* A rank two module rather than an ideal. */
static void res_test_resolution_module(
        void
        )
{
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[24] = {
        1,0,0,0,  0,1,0,0,   /* (x,y) */
        0,1,0,0,  0,0,1,0,   /* (y,z) */
        0,0,1,0,  0,0,0,1    /* (z,w) */
    };
    const int32_t cfs[6]   = {1, 1, 1, 1, 1, 1};
    const int32_t comps[6] = {1, 2, 1, 2, 1, 2};
    const int32_t rd[2]    = {0, 0};
    const int32_t ranks[]  = {2, 6, 5, 1, -1};
    const int32_t degs[]   = {0,0,  1,1,1,2,2,2,  2,2,2,3,3,  3};

    res_check_resolution("the catalecticant cokernel resolves as 2,6,5,1",
            lens, exps, comps, cfs, rd, 4, 2, 3, 0, RES_SYZ_OF_GB,
            ranks, degs);
}

/* Degree shifts of the ambient free module have to reach the coefficients
 * too, not just the frame: this module is homogeneous only because the
 * second row sits in degree one. */
static void res_test_resolution_row_degrees(
        void
        )
{
    const int32_t lens[2]  = {2, 2};
    const int32_t exps[16] = {
        2,0,0,0,  0,0,1,0,   /* (x^2, z) */
        0,2,0,0,  0,0,0,1    /* (y^2, w) */
    };
    const int32_t cfs[4]   = {1, 1, 1, 1};
    const int32_t comps[4] = {1, 2, 1, 2};
    const int32_t rd[2]    = {0, 1};
    const int32_t ranks[]  = {2, 3, 1, -1};
    const int32_t degs[]   = {0,1,  2,2,4,  4};

    res_check_resolution("row degrees shift the resolution of "
            "coker {{x2,y2},{z,w}}",
            lens, exps, comps, cfs, rd, 4, 2, 2, 0, RES_SYZ_OF_GB,
            ranks, degs);
}

/* Truncation must give exactly the head of the full resolution. */
static void res_test_resolution_truncation(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};
    const int32_t ranks1[] = {1, 3, -1};
    const int32_t degs1[]  = {0,  1,1,1};
    const int32_t ranks2[] = {1, 3, 3, -1};
    const int32_t degs2[]  = {0,  1,1,1,  2,2,2};

    res_check_resolution("truncating the Koszul resolution at level 1 "
            "leaves the Gröbner basis",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 1, RES_SYZ_OF_GB,
            ranks1, degs1);
    res_check_resolution("truncating at level 2 leaves the single syzygy "
            "matrix",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 2, RES_SYZ_OF_GB,
            ranks2, degs2);
}

/* Compare the ranks from the differentials with the frame at each level. */
static void res_test_resolution_matches_frame(
        void
        )
{
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[18] = {
        2,0,0,  0,1,1,
        0,2,0,  1,0,1,
        0,0,2,  1,1,0
    };
    const int32_t cfs[6] = {1, 1, 1, 1, 1, 1};
    const int32_t comps[6]   = {1, 1, 1, 1, 1, 1};

    int32_t nlv = 0, maxdeg = 0, *betti = NULL;
    export_module_frame(malloc, &nlv, &maxdeg, &betti,
            lens, exps, comps, cfs, NULL, RES_FC, 0, RES_STRATEGY(RES_MORD_POT), NULL,
            3, 1, 3, 0, 12, 1, 0, 2, 0);

    res_res_t r;
    res_run_resolution(&r, lens, exps, comps, cfs, NULL,
            3, 1, 3, 0, RES_SYZ_OF_GB, RES_STRATEGY(RES_MORD_POT));

    int ok = betti != NULL && r.nterms > 0 && r.nlv == nlv;
    int32_t i, d, off = 0;
    for (i = 0; i < nlv && ok; ++i) {
        int32_t sum = 0;
        for (d = 0; d <= maxdeg; ++d) {
            sum += betti[i*(maxdeg+1) + d];
            /* and degree by degree, not just in total */
            int32_t seen = 0, k;
            for (k = 0; k < r.ranks[i]; ++k) {
                if (r.degs[off+k] == d) {
                    seen++;
                }
            }
            if (seen != betti[i*(maxdeg+1) + d]) {
                ok = 0;
            }
        }
        if (sum != r.ranks[i]) {
            ok = 0;
        }
        off += r.ranks[i];
    }
    RES_CHECK(ok, "the resolution has exactly the frame's ranks, degree by "
            "degree");

    free_module_frame_result_data(free, &betti);
    res_free_resolution(&r);
}

/* Bad input must be refused rather than trusted. */
static void res_test_resolution_rejects_bad_input(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};

    /* x + 1 is not homogeneous */
    const int32_t ilens[1]  = {2};
    const int32_t iexps[6]  = {1,0,0,  0,0,0};
    const int32_t icfs[2]   = {1, 1};
    const int32_t icomps[2] = {1, 1};

    const int32_t xlens[1]  = {1};
    const int32_t xexps[2]  = {EXP_MAX, 1};
    const int32_t xcfs[1]   = {1};
    const int32_t xcomps[1] = {1};
    const int32_t xrows[2]  = {INT32_MIN, INT32_MAX};

    res_res_t r;

    RES_CHECK(res_run_resolution(&r, lens, exps, comps, cfs, NULL,
                3, 1, 3, 0, RES_SYZ_OF_GB, RES_STRATEGY(RES_MORD_SCHREYER)) == 0,
            "the Schreyer order is refused as a base by the resolution");
    RES_CHECK(r.ranks == NULL && r.dlen == NULL && r.dcf == NULL,
            "a rejected resolution allocates nothing");
    res_free_resolution(&r);

    RES_CHECK(res_run_resolution(&r, lens, exps, comps, cfs, NULL,
                3, 1, 3, 3, RES_SYZ_OF_INPUT, RES_STRATEGY(RES_MORD_POT)) == 0,
            "syzygies of the input do not resolve past level 2");
    res_free_resolution(&r);

    RES_CHECK(res_run_resolution(&r, ilens, iexps, icomps, icfs, NULL,
                3, 1, 1, 0, RES_SYZ_OF_GB, RES_STRATEGY(RES_MORD_POT)) == 0,
            "an inhomogeneous ideal has no graded resolution");
    res_free_resolution(&r);

    RES_CHECK(res_run_resolution(&r, ilens, iexps, icomps, icfs, NULL,
                3, 1, 1, 2, RES_SYZ_OF_INPUT, RES_STRATEGY(RES_MORD_POT)) == 0,
            "an inhomogeneous ideal has no graded syzygy matrix either");
    res_free_resolution(&r);

    RES_CHECK(res_run_resolution(&r, xlens, xexps, xcomps, xcfs, NULL,
                2, 1, 1, 0, RES_SYZ_OF_GB, RES_STRATEGY(RES_MORD_POT)) == 0,
            "a monomial degree outside the hash table range is refused");
    res_free_resolution(&r);

    RES_CHECK(res_run_resolution(&r, xlens, xcomps, xcomps, xcfs, xrows,
                1, 2, 1, 0, RES_SYZ_OF_GB, RES_STRATEGY(RES_MORD_POT)) == 0,
            "row shifts outside the hash table range are refused");
    res_free_resolution(&r);
}

static int res_alloc_calls;

static int res_alloc_fail_at;

static int res_alloc_live;

static void *res_fail_malloc(size_t size)
{
    if (++res_alloc_calls == res_alloc_fail_at) {
        return NULL;
    }
    /* Deliberately require the matching deallocator. */
    int32_t *allocation = malloc(size + sizeof(int32_t));
    if (allocation == NULL) {
        return NULL;
    }
    res_alloc_live++;
    return allocation + 1;
}

static void res_fail_free(void *p)
{
    res_alloc_live--;
    free((int32_t *)p - 1);
}

static void res_test_output_allocation_failure(void)
{
    const int32_t lens[] = {1, 1};
    const int32_t exps[] = {1,0, 0,1};
    const int32_t comps[] = {1, 1};
    int32_t cfs[] = {1, 1};
    int32_t count, maxdeg;
    int32_t *ranks, *degs, *len, *exp, *comp;
    void *cf;

    fprintf(VERBSTREAM, "neogb_res_resolution: allocator errors are expected next\n");

    for (res_alloc_fail_at = 1; res_alloc_fail_at <= 4; ++res_alloc_fail_at) {
        res_alloc_calls = 0;
        const int64_t n = export_module_f4(res_fail_malloc, &count, &len,
                &exp, &comp, &cf, lens, exps, comps, cfs, NULL, RES_FC, 0,
                NULL, NULL, NULL, NULL, 2, 1, 2, 12, 1, 0, 2, 1, 0);
        RES_CHECK(n == 0 && count == 0 && res_alloc_calls == res_alloc_fail_at,
                "basis export reports the allocator failure");
        free_module_f4_result_data(res_fail_free, &len, &exp, &comp, &cf);
        RES_CHECK(res_alloc_live == 0,
                "the caller can release all partial basis output");
    }

    const int32_t flavors[] = {RES_SYZ_OF_GB, RES_SYZ_OF_INPUT};
    for (size_t i = 0; i < sizeof(flavors) / sizeof(flavors[0]); ++i) {
        for (res_alloc_fail_at = 1; res_alloc_fail_at <= 6; ++res_alloc_fail_at) {
            res_alloc_calls = 0;
            const int64_t n = export_module_resolution(res_fail_malloc, &count,
                    &ranks, &degs, &len, &exp, &comp, &cf,
                    lens, exps, comps, cfs, NULL, RES_FC, 0,
                    NULL, NULL, NULL, NULL, 2, 1, 2, 2, flavors[i], 0,
                    12, 1, 0, 2, 0);
            RES_CHECK(n == 0 && count == 0
                    && res_alloc_calls == res_alloc_fail_at,
                    "resolution export reports the allocator failure");
            free_module_resolution_result_data(res_fail_free, &ranks, &degs,
                    &len, &exp, &comp, &cf);
            RES_CHECK(res_alloc_live == 0,
                    "the caller can release all partial resolution output");
        }
    }

    for (res_alloc_fail_at = 1; res_alloc_fail_at <= 6; ++res_alloc_fail_at) {
        int32_t *betti, *hilbnum;
        res_mtable_t mtab;
        res_alloc_calls = 0;
        const int64_t n = export_module_betti(res_fail_malloc, &count, &maxdeg,
                NULL, &betti, &hilbnum, NULL, NULL, NULL, NULL, &mtab,
                lens, exps, comps, cfs, NULL, RES_FC, 0, NULL, NULL,
                2, 1, 2, 0, 0, 0, 12, 1, 0, 2, 0);
        RES_CHECK(n == 0 && count == 0 && maxdeg == 0
                && mtab.nlevels == 0 && mtab.ndegs == 0
                && res_alloc_calls == res_alloc_fail_at,
                "Betti export reports the allocator failure");
        free_module_betti_result_data(res_fail_free, &betti, &hilbnum);
        free_module_mtable_data(res_fail_free, &mtab);
        RES_CHECK(res_alloc_live == 0,
                "the caller can release all partial Betti output");
    }

    res_comp_t *c = res_comp_new(lens, exps, comps, cfs, NULL,
            RES_FC, 0, NULL, NULL, 2, 1, 2, 0, 12, 1, 0, 2, 0);
    RES_CHECK(c != NULL, "allocated a reusable resolution computation");
    if (c != NULL) {
        for (res_alloc_fail_at = 1; res_alloc_fail_at <= 4; ++res_alloc_fail_at) {
            res_alloc_calls = 0;
            const int64_t n = res_comp_differential(res_fail_malloc, c, 2,
                    &len, &exp, &comp, &cf);
            RES_CHECK(n == 0 && res_alloc_calls == res_alloc_fail_at,
                    "differential export reports the allocator failure");
            free_module_differential_data(res_fail_free, &len, &exp, &comp, &cf);
            RES_CHECK(res_alloc_live == 0,
                    "the caller can release all partial differential output");
        }
        RES_CHECK(res_comp_differential(malloc, c, 2, &len, &exp, &comp, &cf) == 2,
                "the same differential can be exported after allocator failure");
        free_module_differential_data(free, &len, &exp, &comp, &cf);
    }
    res_comp_free(&c);
}

/* --------------------------------------------------------------------- *
 *  A resolution kept alive
 *
 *  The handle has to be indistinguishable from the one shot entry point:
 *  same ranks, same degrees in the same storage order, and the same
 *  differential term for term.  What makes it worth its own tests is the
 *  laziness -- asking for level i computes levels 2 to i, so asking for
 *  the levels in descending order makes the driver fill in a prefix it
 *  was never asked for, and asking twice must change nothing.
 * --------------------------------------------------------------------- */
static void res_check_comp(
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
        const int descending
        )
{
    int32_t i, k, lev;
    int64_t t;
    res_res_t r;

    const int64_t n = res_run_resolution(&r, lens, exps, comps, cfs,
            row_degs, nv, nrows, ngens, max_level, RES_SYZ_OF_GB,
            RES_STRATEGY(RES_MORD_POT));
    if (n <= 0) {
        RES_CHECK(0, what);
        res_free_resolution(&r);
        return;
    }

    res_comp_t *c = res_comp_new(lens, exps, comps, cfs, row_degs, RES_FC,
            0 /* drl */, RES_STRATEGY(RES_MORD_POT), NULL, nv, nrows, ngens, max_level,
            12 /* ht size */, 1 /* threads */, 0 /* max pairs */,
            2 /* la */, 0 /* info */);

    RES_CHECK(c != NULL && res_comp_nlevels(c) == r.nlv, what);
    if (c == NULL || res_comp_nlevels(c) != r.nlv) {
        res_comp_free(&c);
        res_free_resolution(&r);
        return;
    }

    /* the shape of the resolution, with no differential computed at all */
    int ok = 1, okd = 1;
    int32_t off = 0;
    for (i = 0; i < r.nlv; ++i) {
        if (res_comp_rank(c, i) != r.ranks[i]) {
            ok = 0;
            break;
        }
        int32_t *dg = (int32_t *)malloc(
                (unsigned long)(r.ranks[i] > 0 ? r.ranks[i] : 1)
                * sizeof(int32_t));
        if (res_comp_degrees(c, i, dg)) {
            okd = 0;
        }
        for (k = 0; k < r.ranks[i]; ++k) {
            if (dg[k] != r.degs[off+k]) {
                okd = 0;
            }
        }
        off += r.ranks[i];
        free(dg);
    }
    RES_CHECK(ok, "the free modules of the handle have the frame's ranks");
    RES_CHECK(okd, "the free modules of the handle have the frame's degrees, "
            "in the frame's own storage order");
    RES_CHECK(res_comp_rank(c, -1) == -1 && res_comp_rank(c, r.nlv) == -1,
            "a level outside the resolution has no free module");

    /* offsets of each level in the one shot entry point's flat arrays */
    int64_t *coff = (int64_t *)calloc((unsigned long)r.nlv + 1,
            sizeof(int64_t));
    int64_t *toff = (int64_t *)calloc((unsigned long)r.nlv + 1,
            sizeof(int64_t));
    for (i = 1; i < r.nlv; ++i) {
        coff[i+1] = coff[i] + r.ranks[i];
        toff[i+1] = toff[i];
        for (k = 0; k < r.ranks[i]; ++k) {
            toff[i+1] += r.dlen[coff[i] + k];
        }
    }

    int okt = 1;
    for (i = 1; i < r.nlv; ++i) {
        lev = descending ? r.nlv - i : i;

        int32_t *dlen = NULL, *dexp = NULL, *dcomp = NULL;
        void *dcf = NULL;
        const int64_t nterms = res_comp_differential(malloc, c, lev,
                &dlen, &dexp, &dcomp, &dcf);
        const int32_t *cf = (const int32_t *)dcf;

        if (nterms != toff[lev+1] - toff[lev] || dlen == NULL
                || dexp == NULL || dcomp == NULL || cf == NULL) {
            okt = 0;
        } else {
            for (k = 0; k < r.ranks[lev]; ++k) {
                if (dlen[k] != r.dlen[coff[lev] + k]) {
                    okt = 0;
                }
            }
            for (t = 0; t < nterms; ++t) {
                if (dcomp[t] != r.dcomp[toff[lev] + t]
                        || cf[t] != r.dcf[toff[lev] + t]) {
                    okt = 0;
                }
            }
            for (t = 0; t < nterms * nv; ++t) {
                if (dexp[t] != r.dexp[toff[lev] * nv + t]) {
                    okt = 0;
                }
            }
        }
        free_module_differential_data(free, &dlen, &dexp, &dcomp, &dcf);
        RES_CHECK(dlen == NULL && dexp == NULL && dcomp == NULL
                && dcf == NULL, "releasing a differential clears the "
                "caller's pointers");
    }
    RES_CHECK(okt, descending
            ? "every differential matches the one shot entry point term for "
              "term, asked for from the top down"
            : "every differential matches the one shot entry point term for "
              "term");

    /* asking again for one already computed changes nothing */
    if (r.nlv > 1) {
        int32_t *dlen = NULL, *dexp = NULL, *dcomp = NULL;
        void *dcf = NULL;
        const int64_t again = res_comp_differential(malloc, c, 1,
                &dlen, &dexp, &dcomp, &dcf);
        int oka = again == toff[2] - toff[1];
        for (t = 0; t < again && oka; ++t) {
            if (dcomp[t] != r.dcomp[t]
                    || ((const int32_t *)dcf)[t] != r.dcf[t]) {
                oka = 0;
            }
        }
        RES_CHECK(oka, "asking twice for the same differential gives the "
                "same answer");
        free_module_differential_data(free, &dlen, &dexp, &dcomp, &dcf);
    }

    RES_CHECK(res_comp_differential(malloc, c, 0, NULL, NULL, NULL, NULL)
            == 0, "there is no differential at level zero");

    free(coff);
    free(toff);
    res_comp_free(&c);
    RES_CHECK(c == NULL, "releasing the handle clears the caller's pointer");
    res_free_resolution(&r);
}

static void res_test_comp_koszul(
        void
        )
{
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t cfs[3]   = {1, 1, 1};
    const int32_t comps[3] = {1, 1, 1};

    res_check_comp("the handle resolves the Koszul complex",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 0, 0);
    res_check_comp("the Koszul complex, from the top down",
            lens, exps, comps, cfs, NULL, 3, 1, 3, 0, 1);
}

static void res_test_comp_twisted_cubic(
        void
        )
{
    /* y^2-xz, yz-xw, z^2-yw in x,y,z,w */
    const int32_t lens[3]   = {2, 2, 2};
    const int32_t exps[24]  = {
        0,2,0,0,  1,0,1,0,
        0,1,1,0,  1,0,0,1,
        0,0,2,0,  0,1,0,1};
    const int32_t cfs[6]    = {1, RES_FC-1, 1, RES_FC-1, 1, RES_FC-1};
    const int32_t comps[6]  = {1, 1, 1, 1, 1, 1};

    res_check_comp("the handle resolves the twisted cubic",
            lens, exps, comps, cfs, NULL, 4, 1, 3, 0, 0);
    res_check_comp("the twisted cubic, from the top down",
            lens, exps, comps, cfs, NULL, 4, 1, 3, 0, 1);
}

/* A frame strictly larger than the minimal resolution, so the levels
 * really do have work to do, and one that runs past nv. */
static void res_test_comp_nonminimal(
        void
        )
{
    /* z, y^2, x^2 y, x^3 in x,y,z: the frame is 1,4,6,4,1 */
    const int32_t lens[4]   = {1, 1, 1, 1};
    const int32_t exps[12]  = {0,0,1,  0,2,0,  2,1,0,  3,0,0};
    const int32_t cfs[4]    = {1, 1, 1, 1};
    const int32_t comps[4]  = {1, 1, 1, 1};

    res_check_comp("the handle resolves a frame that runs past nv",
            lens, exps, comps, cfs, NULL, 3, 1, 4, 0, 0);
    res_check_comp("a frame that runs past nv, from the top down",
            lens, exps, comps, cfs, NULL, 3, 1, 4, 0, 1);
}

static void res_test_comp_module(
        void
        )
{
    /* coker {{x2,y2},{z,w}}: a rank two ambient free module that is
     * homogeneous only because the second row sits in degree one, so
     * components and row degrees both have to reach the handle */
    const int32_t lens[2]   = {2, 2};
    const int32_t exps[16]  = {
        2,0,0,0,  0,0,1,0,
        0,2,0,0,  0,0,0,1};
    const int32_t cfs[4]    = {1, 1, 1, 1};
    const int32_t comps[4]  = {1, 2, 1, 2};
    const int32_t rd[2]     = {0, 1};

    res_check_comp("the handle resolves a shifted rank two module",
            lens, exps, comps, cfs, rd, 4, 2, 2, 0, 0);
    res_check_comp("a shifted rank two module, from the top down",
            lens, exps, comps, cfs, rd, 4, 2, 2, 0, 1);
}

static void res_test_comp_degshift_and_truncation(
        void
        )
{
    /* the catalecticant cokernel, whose frame is 2,6,5,1, with every row
     * degree pushed up by three so that the normalization has something
     * to report */
    const int32_t lens[3]  = {2, 2, 2};
    const int32_t exps[24] = {
        1,0,0,0,  0,1,0,0,
        0,1,0,0,  0,0,1,0,
        0,0,1,0,  0,0,0,1};
    int32_t cfs[6]         = {1, 1, 1, 1, 1, 1};
    const int32_t comps[6] = {1, 2, 1, 2, 1, 2};
    const int32_t rd[2]    = {3, 3};

    res_comp_t *c = res_comp_new(lens, exps, comps, cfs, rd, RES_FC, 0,
            RES_STRATEGY(RES_MORD_POT), NULL, 4, 2, 3, 0, 12, 1, 0, 2, 0);
    RES_CHECK(c != NULL, "the handle takes shifted row degrees");
    if (c == NULL) {
        return;
    }
    RES_CHECK(res_comp_degshift(c) == 3,
            "the handle reports the shift it normalized the row degrees by");
    RES_CHECK(res_comp_is_complete(c),
            "a frame with no ceiling on it ends on its own");
    const int32_t full = res_comp_nlevels(c);
    RES_CHECK(full == 4 && res_comp_rank(c, 1) == 6,
            "the handle's frame is the catalecticant's 2,6,5,1");
    res_comp_free(&c);

    /* the same input, cut off */
    int32_t cfs2[6] = {1, 1, 1, 1, 1, 1};
    c = res_comp_new(lens, exps, comps, cfs2, rd, RES_FC, 0, RES_STRATEGY(RES_MORD_POT), NULL,
            4, 2, 3, 2, 12, 1, 0, 2, 0);
    RES_CHECK(c != NULL && res_comp_nlevels(c) == 3,
            "max_level truncates the handle's frame");
    RES_CHECK(c != NULL && full > 3 && !res_comp_is_complete(c),
            "a cut off frame does not report itself as complete");
    if (c != NULL) {
        int32_t *dlen = NULL, *dexp = NULL, *dcomp = NULL;
        void *dcf = NULL;
        RES_CHECK(res_comp_differential(malloc, c, 2, &dlen, &dexp,
                    &dcomp, &dcf) > 0,
                "the top level of a truncated handle still differentiates");
        free_module_differential_data(free, &dlen, &dexp, &dcomp, &dcf);
        RES_CHECK(res_comp_differential(malloc, c, 3, &dlen, &dexp,
                    &dcomp, &dcf) == 0,
                "past the truncation there is no differential to ask for");
        RES_CHECK(dlen == NULL && dcf == NULL,
                "a refused differential allocates nothing");
    }
    res_comp_free(&c);
}

static void res_test_comp_rejects_bad_input(
        void
        )
{
    int32_t cfs[3]         = {1, 1, 1};
    const int32_t lens[3]  = {1, 1, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t comps[3] = {1, 1, 1};

    RES_CHECK(res_comp_new(lens, exps, comps, cfs, NULL, RES_FC, 0,
                RES_STRATEGY(RES_MORD_SCHREYER), NULL,
                3, 1, 3, 0, 12, 1, 0, 2, 0) == NULL,
            "the handle refuses the Schreyer order as a base");
    res_strat_t bad = res_strat_default();
    bad.pos = 42;
    RES_CHECK(res_comp_new(lens, exps, comps, cfs, NULL, RES_FC, 0,
                &bad, NULL, 3, 1, 3, 0, 12, 1, 0, 2, 0) == NULL,
            "the handle refuses an unknown component direction");
    bad = res_strat_default();
    bad.lift = 42;
    RES_CHECK(res_comp_new(lens, exps, comps, cfs, NULL, RES_FC, 0,
                &bad, NULL, 3, 1, 3, 0, 12, 1, 0, 2, 0) == NULL,
            "the handle refuses an unknown lift");
    RES_CHECK(res_comp_new(lens, exps, comps, cfs, NULL, RES_FC, 0,
                RES_STRATEGY(RES_MORD_POT), NULL, 3, 1, 3, -1, 12, 1, 0, 2, 0) == NULL,
            "the handle refuses a negative truncation level");

    /* x + y^2 is not homogeneous, so it has no graded resolution */
    int32_t icfs[2]         = {1, 1};
    const int32_t ilens[1]  = {2};
    const int32_t iexps[6]  = {1,0,0,  0,2,0};
    const int32_t icomps[2] = {1, 1};
    RES_CHECK(res_comp_new(ilens, iexps, icomps, icfs, NULL, RES_FC, 0,
                RES_STRATEGY(RES_MORD_POT), NULL, 3, 1, 1, 0, 12, 1, 0, 2, 0) == NULL,
            "the handle refuses inhomogeneous input");

    res_comp_t *nc = NULL;
    res_comp_free(&nc);
    RES_CHECK(res_comp_nlevels(NULL) == 0 && res_comp_rank(NULL, 0) == -1
            && res_comp_degrees(NULL, 0, NULL) != 0,
            "every query of a null handle is answered rather than crashing");
}

/* --------------------------------------------------------------------- *
 *  Strategies
 *
 *  The order the resolution runs in is a parameter, and the four bases
 *  and directions produce genuinely different Gröbner bases, frames and
 *  differentials -- the whole point of making it a parameter.  What they
 *  must *not* change is anything that is an invariant of the module, and
 *  that is what these tests pin down:
 *
 *    - the minimal Betti numbers, entry for entry;
 *    - the Hilbert numerator, which is the alternating sum of the frame
 *      ranks under every strategy even though the ranks themselves are
 *      not equal;
 *    - projective dimension, regularity, Krull dimension and degree.
 *
 *  Anything wrong with a comparator shows up here immediately, because a
 *  broken order gives a Gröbner basis that is not one and the ranks stop
 *  telescoping.  d o d = 0 is checked exactly for every strategy too, on
 *  the resolution rather than the table.
 * --------------------------------------------------------------------- */
static const res_strat_t res_strat_matrix[4] = {
    {RES_MORD_POT, RES_POS_DOWN, RES_LIFT_SCHREYER},
    {RES_MORD_POT, RES_POS_UP,   RES_LIFT_SCHREYER},
    {RES_MORD_TOP, RES_POS_DOWN, RES_LIFT_SCHREYER},
    {RES_MORD_TOP, RES_POS_UP,   RES_LIFT_SCHREYER}
};

static void res_check_strategies(
        const char *what,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ngens
        )
{
    int32_t k, i, d;
    char msg[160];

    int32_t rnlv = 0, rmax = 0, rshift = 0, rpdim = 0, rreg = 0, rdim = 0;
    int64_t rdeg = 0;
    int32_t *rbetti = NULL, *rhilb = NULL;

    for (k = 0; k < 4; ++k) {
        const res_strat_t * const sp = res_strat_matrix + k;
        const char * const nm = res_strat_name(sp);

        int32_t nlv = 0, maxdeg = 0, shift = 0, pdim = 0, reg = 0, dim = 0;
        int64_t deg = 0;
        int32_t *betti = NULL, *hilb = NULL;
        const int64_t n = export_module_betti(malloc, &nlv, &maxdeg, &shift,
                &betti, &hilb, &pdim, &reg, &dim, &deg, NULL,
                lens, exps, comps, cfs, row_degs, RES_FC, 0, sp,
                NULL, nv, nrows, ngens, 0 /* no ceiling */, 1 /* minimal */,
                0 /* the exact d o d = 0 check runs below instead */,
                12, 1, 0, 2, 0);

        snprintf(msg, sizeof(msg), "%s resolves under %s", what, nm);
        RES_CHECK(n > 0 && betti != NULL && hilb != NULL, msg);
        if (n <= 0 || betti == NULL || hilb == NULL) {
            free_module_betti_result_data(free, &betti, &hilb);
            continue;
        }

        if (k == 0) {
            rnlv = nlv; rmax = maxdeg; rshift = shift;
            rpdim = pdim; rreg = reg; rdim = dim; rdeg = deg;
            rbetti = betti; rhilb = hilb;
            continue;
        }

        /* the tables may run to different lengths, the frames being
         * different; every entry they do not share has to be zero */
        int okb = shift == rshift;
        const int32_t md = maxdeg > rmax ? maxdeg : rmax;
        const int32_t ml = nlv > rnlv ? nlv : rnlv;
        for (i = 0; i < ml && okb; ++i) {
            for (d = 0; d <= md; ++d) {
                const int32_t a = (i < rnlv && d <= rmax)
                    ? rbetti[(size_t)i * (rmax + 1) + d] : 0;
                const int32_t b = (i < nlv && d <= maxdeg)
                    ? betti[(size_t)i * (maxdeg + 1) + d] : 0;
                if (a != b) {
                    okb = 0;
                    break;
                }
            }
        }
        snprintf(msg, sizeof(msg),
                "%s has the same minimal Betti numbers under %s", what, nm);
        RES_CHECK(okb, msg);

        int okh = 1;
        for (d = 0; d <= md; ++d) {
            const int32_t a = d <= rmax ? rhilb[d] : 0;
            const int32_t b = d <= maxdeg ? hilb[d] : 0;
            if (a != b) {
                okh = 0;
            }
        }
        snprintf(msg, sizeof(msg),
                "%s has the same Hilbert numerator under %s", what, nm);
        RES_CHECK(okh, msg);

        snprintf(msg, sizeof(msg),
                "%s has the same pdim, regularity, dimension and degree "
                "under %s", what, nm);
        RES_CHECK(pdim == rpdim && reg == rreg && dim == rdim && deg == rdeg,
                msg);

        free_module_betti_result_data(free, &betti, &hilb);
    }
    free_module_betti_result_data(free, &rbetti, &rhilb);

    /* and the differential itself, checked exactly, under each strategy */
    for (k = 0; k < 4; ++k) {
        res_res_t r;
        const int64_t n = res_run_resolution(&r, lens, exps, comps, cfs,
                row_degs, nv, nrows, ngens, 0, RES_SYZ_OF_GB,
                res_strat_matrix + k);
        snprintf(msg, sizeof(msg), "%s is a complex under %s", what,
                res_strat_name(res_strat_matrix + k));
        const uint32_t pt[8] = {2, 3, 5, 7, 11, 13, 17, 19};
        RES_CHECK(n > 0 && res_composite_is_zero(&r, nv, pt), msg);
        res_free_resolution(&r);
    }
}

static void res_test_strategies(
        void
        )
{
    /* an ideal: every strategy has to agree here for a trivial reason,
     * there being one component, which makes this the control */
    {
        const int32_t lens[3]  = {2, 2, 2};
        const int32_t exps[24] = {
            0,2,0,0,  1,0,1,0,
            0,1,1,0,  1,0,0,1,
            0,0,2,0,  0,1,0,1};
        const int32_t cfs[6]   = {1, RES_FC-1, 1, RES_FC-1, 1, RES_FC-1};
        const int32_t comps[6] = {1, 1, 1, 1, 1, 1};
        res_check_strategies("the twisted cubic",
                lens, exps, comps, cfs, NULL, 4, 1, 3);
    }

    /* the catalecticant cokernel, rank two and no degree shift */
    {
        const int32_t lens[3]  = {2, 2, 2};
        const int32_t exps[24] = {
            1,0,0,0,  0,1,0,0,
            0,1,0,0,  0,0,1,0,
            0,0,1,0,  0,0,0,1};
        const int32_t cfs[6]   = {1, 1, 1, 1, 1, 1};
        const int32_t comps[6] = {1, 2, 1, 2, 1, 2};
        const int32_t rd[2]    = {0, 0};
        res_check_strategies("the catalecticant cokernel",
                lens, exps, comps, cfs, rd, 4, 2, 3);
    }

    /* a shifted ambient free module, where the two bases really diverge:
     * the component's degree shift is in the degree the Gröbner basis was
     * compared by, so term over position has to add it back and position
     * over term must not */
    {
        const int32_t lens[2]  = {2, 2};
        const int32_t exps[16] = {
            2,0,0,0,  0,0,1,0,
            0,2,0,0,  0,0,0,1};
        const int32_t cfs[4]   = {1, 1, 1, 1};
        const int32_t comps[4] = {1, 2, 1, 2};
        const int32_t rd[2]    = {0, 1};
        res_check_strategies("coker {{x2,y2},{z,w}} with a shifted row",
                lens, exps, comps, cfs, rd, 4, 2, 2);
    }

    /* rank three, so the direction of the component key has three values
     * to permute rather than two */
    {
        const int32_t lens[3]  = {2, 2, 2};
        const int32_t exps[18] = {
            1,0,0,  0,1,0,
            0,1,0,  0,0,1,
            1,0,0,  0,0,1};
        const int32_t cfs[6]   = {1, 1, 1, 1, 1, 1};
        const int32_t comps[6] = {1, 2, 2, 3, 1, 3};
        const int32_t rd[3]    = {0, 0, 0};
        res_check_strategies("a rank three module",
                lens, exps, comps, cfs, rd, 3, 3, 3);
    }
}

static void res_test_automatic_order(
        void
        )
{
    /* (R/(x^2+y^2+z^2))_{>=2}, generated by xy,y^2,xz,yz,z^2.
     * In POT the leading term z e_4 of the last relation also occurs
     * in the tail of the first. In TOP the columns are interreduced. */
    const int32_t lens[] = {3,2,3,2,2,2,2,2};
    int32_t exps[] = {
        1,0,0, 0,1,0, 0,0,1,   1,0,0, 0,1,0,
        1,0,0, 0,0,1, 0,0,1,   1,0,0, 0,0,1,
        1,0,0, 0,0,1,          0,1,0, 0,0,1,
        0,1,0, 0,0,1,          0,1,0, 0,0,1
    };
    const int32_t comps[] = {1,2,4, 2,1, 3,2,5, 4,1, 5,3, 3,1, 4,2, 5,4};
    const int32_t cfs[] = {1,1,1, 1,-1, 1,1,1, 1,-1, 1,-1, 1,-1, 1,-1, 1,-1};
    const int32_t rd[] = {2,2,2,2,2};
    res_res_t r;
    res_run_resolution(&r, lens, exps, comps, cfs, rd,
            3, 5, 8, 0, RES_SYZ_OF_GB, RES_STRATEGY(RES_MORD_POT));
    RES_CHECK(r.nlv == 4 && r.ranks[1] == 11,
            "an explicit POT order keeps the larger frame");
    res_free_resolution(&r);

    const res_strat_t s = res_strat_of_order(RES_MORD_AUTO);
    res_run_resolution(&r, lens, exps, comps, cfs, rd,
            3, 5, 8, 0, RES_SYZ_OF_GB, &s);
    RES_CHECK(r.nlv == 3 && r.ranks[1] == 8 && r.ranks[2] == 3,
            "the automatic order gives a minimal frame for the conic");
    res_free_resolution(&r);

    /* Substituting squares preserves the two frames but the presentation
     * is no longer linear. */
    for (size_t i = 0; i < sizeof(exps) / sizeof(*exps); ++i) {
        exps[i] *= 2;
    }
    res_run_resolution(&r, lens, exps, comps, cfs, rd,
            3, 5, 8, 0, RES_SYZ_OF_GB, &s);
    RES_CHECK(r.nlv == 4 && r.ranks[1] == 11,
            "the automatic order keeps POT for nonlinear presentations");
    res_free_resolution(&r);
}

static void res_test_strategy_names(
        void
        )
{
    res_strat_t s = res_strat_default();

    RES_CHECK(s.base == RES_MORD_POT && s.pos == RES_POS_DOWN
            && s.lift == RES_LIFT_SCHREYER,
            "the default strategy is position over term, component down, "
            "Schreyer above level zero");
    RES_CHECK(strcmp(res_strat_name(NULL), "pot-down-schreyer") == 0,
            "a null strategy names itself as the default");
    RES_CHECK(strcmp(res_strat_name(&s), "pot-down-schreyer") == 0,
            "the default strategy has the name the default has");
    s.base = RES_MORD_TOP;
    s.pos  = RES_POS_UP;
    RES_CHECK(strcmp(res_strat_name(&s), "top-up-schreyer") == 0,
            "each axis appears in the name");
    RES_CHECK(res_strat_check(&s, 1) == 0,
            "term over position with the component up is a usable strategy");
    RES_CHECK(res_strat_check(NULL, 1) == 0,
            "a null strategy is usable, being the default");
    s.base = RES_MORD_AUTO;
    RES_CHECK(strcmp(res_strat_name(&s), "auto-up-schreyer") == 0
            && res_strat_check(&s, 1) == 0 && res_strat_check(&s, 0) != 0,
            "automatic order is available only for a Schreyer frame");
    s.base = RES_MORD_SCHREYER;
    RES_CHECK(res_strat_check(&s, 1) != 0,
            "the Schreyer order is not usable as a *base* order");
    RES_CHECK(strcmp(res_strat_name(&s), "unknown") == 0,
            "an unusable strategy has no name");

    const res_strat_t t = res_strat_of_order(RES_MORD_TOP);
    RES_CHECK(t.base == RES_MORD_TOP && t.pos == RES_POS_DOWN
            && t.lift == RES_LIFT_SCHREYER,
            "a bare module order becomes that base with the other axes "
            "left at their defaults");
}

int main(void)
{
    res_test_classical_resolutions();
    res_test_frame_koszul();
    res_test_frame_twisted_cubic();
    res_test_frame_nonminimal();
    res_test_frame_block_order();
    res_test_frame_past_nv();
    res_test_frame_module();
    res_test_frame_row_degrees();
    res_test_frame_truncation();
    res_test_frame_rejects_bad_input();
    res_test_frame_rejects_exponent_overflow();
    res_test_resolution_koszul();
    res_test_resolution_twisted_cubic();
    res_test_resolution_nonminimal();
    res_test_resolution_module();
    res_test_resolution_row_degrees();
    res_test_resolution_truncation();
    res_test_resolution_matches_frame();
    res_test_resolution_rejects_bad_input();
    res_test_output_allocation_failure();
    res_test_comp_koszul();
    res_test_comp_twisted_cubic();
    res_test_comp_nonminimal();
    res_test_comp_module();
    res_test_comp_degshift_and_truncation();
    res_test_comp_rejects_bad_input();
    res_test_comp_multidegrees();
    res_test_strategy_names();
    res_test_strategies();
    res_test_automatic_order();
    return res_test_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
