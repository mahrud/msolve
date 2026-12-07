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

/* Compare a basis over S/J with the computation over S obtained by
 * adjoining one copy of J per component. Discard elements whose lead
 * terms lie in the initial ideal of J. */
typedef struct res_quot_case_t res_quot_case_t;
struct res_quot_case_t
{
    const char    *what;
    int32_t        nv;
    int32_t        nrows;
    int32_t        ngens;
    const int32_t *lens;
    const int32_t *exps;
    const int32_t *comps;
    const int32_t *cfs;
    int32_t        qgens;
    const int32_t *qlens;
    const int32_t *qexps;
    const int32_t *qcfs;
};

/* The lead exponents of a Groebner basis of J, which is what the oracle
 * needs in order to throw away what this engine never produces.  J is an
 * ideal of the ring, so this is an ordinary rank one computation.
 * Returns the number of elements, or -1. */
static int32_t res_quot_lead_terms(
        res_mgb_t *g,
        int32_t **lead,
        const res_quot_case_t * const c
        )
{
    int32_t i, qnt = 0;
    int32_t *comps = NULL;

    *lead = NULL;
    for (i = 0; i < c->qgens; ++i) {
        qnt += c->qlens[i];
    }
    comps = (int32_t *)malloc((unsigned long)qnt * sizeof(int32_t));
    for (i = 0; i < qnt; ++i) {
        comps[i] = 1;
    }
    const int64_t nt = res_run_module_gb(g, c->qlens, c->qexps, comps,
            c->qcfs, NULL, c->nv, 1 /* nrows */, c->qgens, NULL, NULL,
            NULL /* quot */);
    free(comps);
    if (nt <= 0) {
        return -1;
    }

    *lead = (int32_t *)malloc(
            (unsigned long)g->bld * (unsigned long)c->nv * sizeof(int32_t));
    for (i = 0; i < g->bld; ++i) {
        const int64_t o = res_gb_offset(g, i);
        memcpy(*lead + (int64_t)i * c->nv, g->bexp + o * c->nv,
                (unsigned long)c->nv * sizeof(int32_t));
    }
    return g->bld;
}

/* Whether the lead term of element k of g lies in in(J). */
static int res_quot_lead_in_J(
        const res_mgb_t * const g,
        const int32_t k,
        const int32_t * const lead,
        const int32_t nlead,
        const int32_t nv
        )
{
    const int64_t o = res_gb_offset(g, k);
    int32_t i, v;

    for (i = 0; i < nlead; ++i) {
        int divides = 1;
        for (v = 0; v < nv; ++v) {
            if (g->bexp[o*nv + v] < lead[(int64_t)i*nv + v]) {
                divides = 0;
                break;
            }
        }
        if (divides) {
            return 1;
        }
    }
    return 0;
}

/* The oracle's input: the caller's generators, then one copy of each
 * generator of J in each of the nrows components.  Everything is
 * allocated with malloc and released by the caller. */
static int32_t res_quot_lift(
        const res_quot_case_t * const c,
        int32_t **lens,
        int32_t **exps,
        int32_t **comps,
        int32_t **cfs
        )
{
    int32_t i, j, r, nt = 0, qnt = 0;

    for (i = 0; i < c->ngens; ++i) {
        nt += c->lens[i];
    }
    for (i = 0; i < c->qgens; ++i) {
        qnt += c->qlens[i];
    }

    const int32_t ng = c->ngens + c->nrows * c->qgens;
    const int32_t nterms = nt + c->nrows * qnt;

    *lens  = (int32_t *)malloc((unsigned long)ng * sizeof(int32_t));
    *exps  = (int32_t *)malloc(
            (unsigned long)nterms * (unsigned long)c->nv * sizeof(int32_t));
    *comps = (int32_t *)malloc((unsigned long)nterms * sizeof(int32_t));
    *cfs   = (int32_t *)malloc((unsigned long)nterms * sizeof(int32_t));

    memcpy(*lens, c->lens, (unsigned long)c->ngens * sizeof(int32_t));
    memcpy(*exps, c->exps,
            (unsigned long)nt * (unsigned long)c->nv * sizeof(int32_t));
    memcpy(*comps, c->comps, (unsigned long)nt * sizeof(int32_t));
    memcpy(*cfs, c->cfs, (unsigned long)nt * sizeof(int32_t));

    int32_t cg = c->ngens;
    int64_t ct = nt;
    for (r = 1; r <= c->nrows; ++r) {
        int64_t qo = 0;
        for (i = 0; i < c->qgens; ++i) {
            (*lens)[cg++] = c->qlens[i];
            for (j = 0; j < c->qlens[i]; ++j) {
                memcpy(*exps + (ct + j) * c->nv,
                        c->qexps + (qo + j) * c->nv,
                        (unsigned long)c->nv * sizeof(int32_t));
                (*comps)[ct + j] = r;
                (*cfs)[ct + j]   = c->qcfs[qo + j];
            }
            ct += c->qlens[i];
            qo += c->qlens[i];
        }
    }

    return ng;
}

static void res_test_quotient_case(
        const res_quot_case_t * const c
        )
{
    res_mgb_t nat, lift, jgb;
    int32_t *lead = NULL;
    int32_t *llens = NULL, *lexps = NULL, *lcomps = NULL, *lcfs = NULL;
    char msg[192];

    const res_quot_t quot = {c->qlens, c->qexps, c->qcfs, c->qgens};

    const int64_t nnat = res_run_module_gb(&nat, c->lens, c->exps, c->comps,
            c->cfs, NULL, c->nv, c->nrows, c->ngens, NULL, NULL, &quot);
    snprintf(msg, sizeof(msg), "%s: the native basis was computed", c->what);
    RES_CHECK(nnat > 0, msg);
    if (nnat <= 0) {
        return;
    }

    const int32_t nlead = res_quot_lead_terms(&jgb, &lead, c);
    snprintf(msg, sizeof(msg), "%s: J has a Groebner basis", c->what);
    RES_CHECK(nlead > 0, msg);

    const int32_t lg = res_quot_lift(c, &llens, &lexps, &lcomps, &lcfs);
    const int64_t nlift = res_run_module_gb(&lift, llens, lexps, lcomps,
            lcfs, NULL, c->nv, c->nrows, lg, NULL, NULL, NULL /* quot */);
    snprintf(msg, sizeof(msg), "%s: the lifted basis was computed", c->what);
    RES_CHECK(nlift > 0, msg);

    if (nlead > 0 && nlift > 0) {
        /* No element of the answer may carry component 0: that is the
         * ring, so it would be an element of J reported as an element of
         * the submodule. */
        int32_t t;
        int ring_free = 1;
        for (t = 0; t < nnat; ++t) {
            if (nat.bcomp[t] == 0) {
                ring_free = 0;
            }
        }
        snprintf(msg, sizeof(msg),
                "%s: J itself is not in the answer", c->what);
        RES_CHECK(ring_free, msg);

        int32_t k, want = 0, matched = 0;
        for (k = 0; k < lift.bld; ++k) {
            if (res_quot_lead_in_J(&lift, k, lead, nlead, c->nv)) {
                continue;
            }
            want++;
            int32_t m;
            for (m = 0; m < nat.bld; ++m) {
                if (res_gb_elements_agree(&lift, k, &nat, m, c->nv)) {
                    matched++;
                    break;
                }
            }
        }
        snprintf(msg, sizeof(msg),
                "%s: the lift leaves something behind, so this case is "
                "testing something", c->what);
        RES_CHECK(want > 0, msg);
        snprintf(msg, sizeof(msg),
                "%s: the native basis has as many elements as the lift "
                "leaves behind", c->what);
        RES_CHECK(want == nat.bld, msg);
        snprintf(msg, sizeof(msg),
                "%s: every element the lift leaves behind is in the native "
                "basis, term for term", c->what);
        RES_CHECK(matched == want, msg);
    }

    if (nlead > 0) {
        res_free_module_gb(&jgb);
    }
    if (nlift > 0) {
        res_free_module_gb(&lift);
    }
    res_free_module_gb(&nat);
    free(lead);
    free(llens);
    free(lexps);
    free(lcomps);
    free(lcfs);
}

/* Pair (x+z)e1 and (y+z)e2 against every generator of (x,y)^65.
 * The ring candidates span two 64-bit masks in the same update. */
static void res_test_quotient_pair_blocks(void)
{
    enum { degree = 65, nq = degree + 1 };
    const int32_t lens[] = {2, 2}, comps[] = {1, 1, 2, 2};
    const int32_t exps[] = {1,0,0, 0,0,1, 0,1,0, 0,0,1};
    const int32_t cfs[] = {1, 1, 1, 1};
    int32_t qlens[nq], qexps[nq * 3], qcfs[nq];
    for (int32_t i = 0; i < nq; ++i) {
        qlens[i] = 1;
        qexps[3*i] = degree - i;
        qexps[3*i+1] = i;
        qexps[3*i+2] = 0;
        qcfs[i] = 1;
    }
    const res_quot_case_t c = {"component pairs across a mask boundary",
        3, 2, 2, lens, exps, comps, cfs, nq, qlens, qexps, qcfs};
    res_test_quotient_case(&c);
}

/* Every component has its own x+z reducer and shares xy-z^2 with
 * the others. Components 1 and 65 collide in the pair filter. */
static void res_test_quotient_many_components(void)
{
    enum { n = 65 };
    const int32_t qlens[] = {2}, qexps[] = {1,1,0, 0,0,2};
    const int32_t qcfs[] = {1, RES_FC-1};
    int32_t lens[n], comps[2*n], cfs[2*n], exps[6*n] = {0};
    for (int32_t i = 0; i < n; ++i) {
        lens[i] = 2;
        comps[2*i] = comps[2*i+1] = i+1;
        cfs[2*i] = cfs[2*i+1] = 1;
        exps[6*i] = exps[6*i+5] = 1;
    }
    const res_quot_case_t c = {"shared quotient reducer in rank 65",
        3, n, n, lens, exps, comps, cfs, 1, qlens, qexps, qcfs};
    res_test_quotient_case(&c);
}

static void res_test_quotient_corpus(
        void
        )
{
    /* All of these are over k[x,y,z]; the exponent rows below are read
     * three at a time. */

    /* ---- a hypersurface, J = <x*y - z^2>, and the ideal <x^2, y^2> --- */
    static const int32_t h_qlens[1] = {2};
    static const int32_t h_qexps[6] = {1,1,0,  0,0,2};
    static const int32_t h_qcfs[2]  = {1, RES_FC-1};

    static const int32_t a_lens[2]  = {1, 1};
    static const int32_t a_exps[6]  = {2,0,0,  0,2,0};
    static const int32_t a_comps[2] = {1, 1};
    static const int32_t a_cfs[2]   = {1, 1};

    /* ---- a complete intersection, J = <x^2, y^2> --------------------- */
    static const int32_t ci_qlens[2] = {1, 1};
    static const int32_t ci_qexps[6] = {2,0,0,  0,2,0};
    static const int32_t ci_qcfs[2]  = {1, 1};

    static const int32_t b_lens[2]  = {1, 1};
    static const int32_t b_exps[6]  = {1,1,0,  0,1,1};
    static const int32_t b_comps[2] = {1, 1};
    static const int32_t b_cfs[2]   = {1, 1};

    /* ---- a monomial J = <x*y, y*z> ----------------------------------- */
    static const int32_t m_qlens[2] = {1, 1};
    static const int32_t m_qexps[6] = {1,1,0,  0,1,1};
    static const int32_t m_qcfs[2]  = {1, 1};

    static const int32_t c_lens[1]  = {2};
    static const int32_t c_exps[6]  = {2,0,0,  0,1,1};
    static const int32_t c_comps[2] = {1, 1};
    static const int32_t c_cfs[2]   = {1, RES_FC-1};

    /* ---- a non-radical J = <x^2> ------------------------------------- */
    static const int32_t nr_qlens[1] = {1};
    static const int32_t nr_qexps[3] = {2,0,0};
    static const int32_t nr_qcfs[1]  = {1};

    static const int32_t d_lens[2]  = {1, 1};
    static const int32_t d_exps[6]  = {1,1,0,  0,0,2};
    static const int32_t d_comps[2] = {1, 1};
    static const int32_t d_cfs[2]   = {1, 1};

    /* ---- rank two over the hypersurface: (x, y) and (y, x) ---------- */
    static const int32_t e_lens[2]  = {2, 2};
    static const int32_t e_exps[12] = {
        1,0,0,  0,1,0,
        0,1,0,  1,0,0
    };
    static const int32_t e_comps[4] = {1, 2, 1, 2};
    static const int32_t e_cfs[4]   = {1, 1, 1, 1};

    /* ---- rank two over the complete intersection -------------------- */
    static const int32_t f_lens[2]  = {2, 2};
    static const int32_t f_exps[12] = {
        1,1,0,  0,0,1,
        0,0,1,  1,1,0
    };
    static const int32_t f_comps[4] = {1, 2, 1, 2};
    static const int32_t f_cfs[4]   = {1, 1, 1, 1};

    /* ---- rank three, so the copies the oracle makes really pile up --- */
    static const int32_t g_lens[2]  = {2, 1};
    static const int32_t g_exps[9]  = {
        1,0,0,  0,0,1,
        0,1,0
    };
    static const int32_t g_comps[3] = {1, 3, 2};
    static const int32_t g_cfs[3]   = {1, 1, 1};

    static const res_quot_case_t cases[] = {
        {"hypersurface", 3, 1, 2, a_lens, a_exps, a_comps, a_cfs,
            1, h_qlens, h_qexps, h_qcfs},
        {"complete intersection", 3, 1, 2, b_lens, b_exps, b_comps, b_cfs,
            2, ci_qlens, ci_qexps, ci_qcfs},
        {"monomial J", 3, 1, 1, c_lens, c_exps, c_comps, c_cfs,
            2, m_qlens, m_qexps, m_qcfs},
        {"non-radical J", 3, 1, 2, d_lens, d_exps, d_comps, d_cfs,
            1, nr_qlens, nr_qexps, nr_qcfs},
        {"module over a hypersurface", 3, 2, 2, e_lens, e_exps, e_comps,
            e_cfs, 1, h_qlens, h_qexps, h_qcfs},
        {"module over a complete intersection", 3, 2, 2, f_lens, f_exps,
            f_comps, f_cfs, 2, ci_qlens, ci_qexps, ci_qcfs},
        {"module over a monomial J", 3, 2, 2, e_lens, e_exps, e_comps,
            e_cfs, 2, m_qlens, m_qexps, m_qcfs},
        {"rank three over a hypersurface", 3, 3, 2, g_lens, g_exps,
            g_comps, g_cfs, 1, h_qlens, h_qexps, h_qcfs},
        {"rank three over a non-radical J", 3, 3, 2, g_lens, g_exps,
            g_comps, g_cfs, 1, nr_qlens, nr_qexps, nr_qcfs},
    };

    size_t i;
    for (i = 0; i < sizeof(cases)/sizeof(cases[0]); ++i) {
        res_test_quotient_case(cases + i);
    }
}

/* A submodule that is already inside J R^r has nothing left over it, and
 * an empty basis is a legitimate answer rather than the failure that zero
 * terms usually reports.  Everything here is over k[x,y,z]/<x>. */
static void res_test_quotient_empty_basis(
        void
        )
{
    static const int32_t qlens[1] = {1};
    static const int32_t qexps[3] = {1,0,0};
    static const int32_t qcfs[1]  = {1};

    static const int32_t lens[2]  = {1, 1};
    static const int32_t exps[6]  = {2,0,0,  1,1,0};  /* x^2 and x*y */
    static const int32_t comps[2] = {1, 1};
    static const int32_t cfs[2]   = {1, 1};

    const res_quot_t quot = {qlens, qexps, qcfs, 1};
    res_mgb_t g;

    const int64_t nt = res_run_module_gb(&g, lens, exps, comps, cfs, NULL,
            3 /* nvars */, 1 /* nrows */, 2 /* ngens */, NULL, NULL, &quot);

    RES_CHECK(nt == 1 && g.bld == 1,
            "a submodule inside J reports the zero element rather than a "
            "failure");
    if (nt == 1 && g.bld == 1) {
        RES_CHECK(g.bcf[0] == 0,
                "and the element it reports is zero");
    }
    if (nt > 0) {
        res_free_module_gb(&g);
    }
}

/* Everything the quotient entry points refuse, and refuse rather than
 * answer with something else. */
static void res_test_quotient_rejects_bad_input(
        void
        )
{
    static const int32_t qlens[1] = {1};
    static const int32_t qexps[3] = {1,1,0};
    static const int32_t qcfs[1]  = {1};

    static const int32_t lens[1]  = {1};
    static const int32_t exps[3]  = {0,0,1};
    static const int32_t comps[1] = {1};
    static const int32_t cfs[1]   = {1};

    res_mgb_t g;

    const res_quot_t empty  = {qlens, qexps, qcfs, 0};
    RES_CHECK(res_run_module_gb(&g, lens, exps, comps, cfs, NULL,
                3, 1, 1, NULL, NULL, &empty) == 0,
            "a quotient with no generators is refused");

    const res_quot_t nogens = {NULL, qexps, qcfs, 1};
    RES_CHECK(res_run_module_gb(&g, lens, exps, comps, cfs, NULL,
                3, 1, 1, NULL, NULL, &nogens) == 0,
            "a quotient with no lengths array is refused");

    static const int32_t badlens[1] = {0};
    const res_quot_t noterms = {badlens, qexps, qcfs, 1};
    RES_CHECK(res_run_module_gb(&g, lens, exps, comps, cfs, NULL,
                3, 1, 1, NULL, NULL, &noterms) == 0,
            "a quotient generator with no terms is refused");

    /* A free resolution over a quotient is infinite in general, so the
     * resolution flavour has to say no where the syzygy flavour says yes. */
    const res_quot_t quot = {qlens, qexps, qcfs, 1};
    int32_t nlv = 0, *ranks = NULL, *degs = NULL, *dlen = NULL;
    int32_t *dexp = NULL, *dcomp = NULL;
    void *dcf = NULL;

    RES_CHECK(export_module_resolution(malloc, &nlv, &ranks, &degs, &dlen,
                &dexp, &dcomp, &dcf, lens, exps, comps, cfs, NULL,
                RES_FC, 0, RES_STRATEGY(RES_MORD_POT), NULL, NULL /* stop */,
                &quot, 3 /* nvars */, 1 /* nrows */, 1 /* ngens */,
                0 /* max level */, RES_SYZ_OF_GB, 0 /* verify */,
                12, 1, 0, 2, 0) == 0,
            "a free resolution over a quotient is refused");
}

/* Syzygies of the input generators over a quotient, against the same
 * oracle the bases use: lift, append J once per component, and project
 * onto the caller's own generators with stop->syz_rows.  The example is
 * <x, y> over k[x,y,z]/<x*y>, where x*y = 0 makes (y, 0) and (0, x)
 * syzygies that do not exist over the polynomial ring. */
static void res_test_quotient_syzygies(
        void
        )
{
    static const int32_t qlens[1] = {1};
    static const int32_t qexps[3] = {1,1,0};
    static const int32_t qcfs[1]  = {1};

    static const int32_t lens[2]  = {1, 1};
    static const int32_t exps[6]  = {1,0,0,  0,1,0};
    static const int32_t comps[2] = {1, 1};

    const res_quot_t quot = {qlens, qexps, qcfs, 1};

    int32_t nlv = 0, *ranks = NULL, *degs = NULL, *dlen = NULL;
    int32_t *dexp = NULL, *dcomp = NULL;
    void *dcf = NULL;
    int32_t wcfs[2] = {1, 1};

    const int64_t nt = export_module_resolution(malloc, &nlv, &ranks, &degs,
            &dlen, &dexp, &dcomp, &dcf, lens, exps, comps, wcfs, NULL,
            RES_FC, 0, RES_STRATEGY(RES_MORD_POT), NULL, NULL /* stop */,
            &quot, 3 /* nvars */, 1 /* nrows */, 2 /* ngens */,
            2 /* max level */, RES_SYZ_OF_INPUT, 0 /* verify */,
            12, 1, 0, 2, 0);

    RES_CHECK(nt > 0, "syzygies over a quotient were computed");
    if (nt > 0) {
        RES_CHECK(nlv == 3, "and they make a three level complex");
        if (nlv == 3) {
            /* x and y are their own Groebner basis over the quotient, and
             * the relations among them are generated by y*e_1, x*e_2 and
             * the Koszul relation y*e_1 - x*e_2, of which the first two
             * suffice: the Koszul one is their difference. */
            RES_CHECK(ranks[1] == 2, "d_1 still has the two generators");
            RES_CHECK(ranks[2] == 2,
                    "and there are two syzygies, one for each generator, "
                    "which the polynomial ring does not have");
        }
        free_module_resolution_result_data(free, &ranks, &degs, &dlen,
                &dexp, &dcomp, &dcf);
    }
}

/* --------------------------------------------------------------------- *
 *  Saturation of a submodule
 * --------------------------------------------------------------------- */

/* Runs export_module_f4sat and hands back the flat arrays; the caller
 * frees them.  A one element res_sat_t is all F4SAT takes. */
static int64_t res_module_sat(
        int32_t *bld,
        int32_t **blen,
        int32_t **bexp,
        int32_t **bcomp,
        void **bcf,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        int32_t *cfs,
        const int32_t *slens,
        const int32_t *sexps,
        int32_t *scfs,
        const res_quot_t * const quot,
        const int32_t nvars,
        const int32_t nrows,
        const int32_t ngens
        )
{
    const res_sat_t sat = {slens, sexps, scfs, 1};

    *bld   = 0;
    *blen  = NULL;
    *bexp  = NULL;
    *bcomp = NULL;
    *bcf   = NULL;

    return export_module_f4sat(malloc, bld, blen, bexp, bcomp, bcf,
            lens, exps, comps, cfs, NULL /* row degrees */,
            65537 /* F4SAT wants more than 2^16 */, 0 /* drl */,
            RES_STRATEGY(RES_MORD_TOP), NULL /* grading */, NULL /* stop */,
            quot, &sat, nvars, nrows, ngens, 12, 1, 0, 2, 1, 0);
}

/* Is there a basis element with exactly these terms?  Terms are compared
 * as (component, exponent vector) pairs in the order given. */
static int res_sat_has(
        const int32_t bld,
        const int32_t * const blen,
        const int32_t * const bexp,
        const int32_t * const bcomp,
        const int32_t nvars,
        const int32_t nterms,
        const int32_t * const comps,
        const int32_t * const exps
        )
{
    int32_t i, j, k;
    int64_t off = 0;

    for (i = 0; i < bld; ++i) {
        if (blen[i] == nterms) {
            int match = 1;
            for (j = 0; j < nterms; ++j) {
                if (bcomp[off+j] != comps[j]) {
                    match = 0;
                }
                for (k = 0; k < nvars; ++k) {
                    if (bexp[(off+j)*nvars+k] != exps[j*nvars+k]) {
                        match = 0;
                    }
                }
            }
            if (match) {
                return 1;
            }
        }
        off += blen[i];
    }

    return 0;
}

/* A rank one free module is the ring, so the saturation of a submodule of
 * R^1 is the saturation of the ideal with the same generators, which is
 * what the ideal F4SAT computes: (x1*x4^2, x3) : x1^oo is (x3, x4^2).
 * That also pins down the two places the ideal algorithm had to be taught
 * about components, since with one component both of them are in play and
 * the answer is one the ideal path can be checked against. */
static void res_test_module_sat_rank_one(
        void
        )
{
    const int32_t lens[2]  = {1, 1};
    const int32_t exps[8]  = {1,0,0,2,  0,0,1,0};
    const int32_t comps[2] = {1, 1};
    int32_t cfs[2]         = {1, 1};

    const int32_t slens[1] = {1};
    const int32_t sexps[4] = {1,0,0,0};
    int32_t scfs[1]        = {1};

    int32_t bld = 0, *blen = NULL, *bexp = NULL, *bcomp = NULL;
    void *bcf = NULL;
    const int64_t nterms = res_module_sat(&bld, &blen, &bexp, &bcomp, &bcf,
            lens, exps, comps, cfs, slens, sexps, scfs, NULL /* quot */,
            4 /* nvars */, 1 /* nrows */, 2 /* ngens */);

    RES_CHECK(nterms == 2 && bld == 2,
            "the rank one saturation has the two elements of (x3, x4^2)");
    if (bld == 2) {
        const int32_t c[1]  = {1};
        const int32_t x3[4] = {0,0,1,0};
        const int32_t x4[4] = {0,0,0,2};
        RES_CHECK(res_sat_has(bld, blen, bexp, bcomp, 4, 1, c, x3),
                "the rank one saturation contains x3");
        RES_CHECK(res_sat_has(bld, blen, bexp, bcomp, 4, 1, c, x4),
                "the rank one saturation contains x4^2, which the input "
                "only had as x1*x4^2");
    }
    free_module_f4_result_data(free, &blen, &bexp, &bcomp, &bcf);
}

/* <x1*e1 + x2*e2, x3*e2> : x3^oo.  x3*e2 is in the submodule, so e2 is in
 * the saturation, and then x1*e1 is too.  Neither is in the submodule, so
 * a saturation that did nothing would fail both checks; and e2 is the
 * case that made the round loop stop early when a degree 0 element in a
 * component other than 0 was still being read as a constant. */
static void res_test_module_sat_rank_two(
        void
        )
{
    const int32_t lens[2]  = {2, 1};
    const int32_t exps[9]  = {1,0,0,  0,1,0,  0,0,1};
    const int32_t comps[3] = {1, 2, 2};
    int32_t cfs[3]         = {1, 1, 1};

    const int32_t slens[1] = {1};
    const int32_t sexps[3] = {0,0,1};
    int32_t scfs[1]        = {1};

    int32_t bld = 0, *blen = NULL, *bexp = NULL, *bcomp = NULL;
    void *bcf = NULL;
    const int64_t nterms = res_module_sat(&bld, &blen, &bexp, &bcomp, &bcf,
            lens, exps, comps, cfs, slens, sexps, scfs, NULL /* quot */,
            3 /* nvars */, 2 /* nrows */, 2 /* ngens */);

    RES_CHECK(nterms == 2 && bld == 2,
            "the rank two saturation is <e2, x1*e1>");
    if (bld == 2) {
        const int32_t c1[1] = {1};
        const int32_t c2[1] = {2};
        const int32_t one[3] = {0,0,0};
        const int32_t x1[3]  = {1,0,0};
        RES_CHECK(res_sat_has(bld, blen, bexp, bcomp, 3, 1, c2, one),
                "the saturation contains e2, a generator of the free module");
        RES_CHECK(res_sat_has(bld, blen, bexp, bcomp, 3, 1, c1, x1),
                "the saturation contains x1*e1, which needs e2 first");
    }
    free_module_f4_result_data(free, &blen, &bexp, &bcomp, &bcf);
}

/* The component seeds outnumber the initial hash table slots. */
static void res_test_module_sat_seed_capacity(void)
{
    const int32_t lens[] = {1}, exps[] = {1}, comps[] = {1}, cfs[] = {1};
    const res_sat_t sat = {lens, exps, cfs, 1};
    int32_t bld = 0, *blen = NULL, *bexp = NULL, *bcomp = NULL;
    void *bcf = NULL;

    const int64_t nterms = export_module_f4sat(malloc, &bld, &blen, &bexp,
            &bcomp, &bcf, lens, exps, comps, cfs, NULL, 65537, 0,
            RES_STRATEGY(RES_MORD_TOP), NULL, NULL, NULL, &sat,
            1 /* nvars */, 16 /* nrows */, 1 /* ngens */, 4 /* ht size */,
            1, 0, 2, 1, 0);

    RES_CHECK(nterms == 1 && bld == 1 && blen[0] == 1
            && bexp[0] == 0 && bcomp[0] == 1 && ((int32_t *)bcf)[0] == 1,
            "saturating <x*e1> by x in rank 16 gives <e1>");
    free_module_f4_result_data(free, &blen, &bexp, &bcomp, &bcf);
}

/* Over S/J the component 0 part of the answer is J : f^oo, not J, and
 * every element of it is in the saturation in every component.  Here
 * J = (x1^2*x2) and f = x1, so J : f^oo is (x2), and x2*e1 and x2*e2 are
 * both in the answer although neither is in the submodule <x3*e1, x3*e2>
 * and neither is in J. */
static void res_test_module_sat_quotient(
        void
        )
{
    const int32_t lens[2]  = {1, 1};
    const int32_t exps[6]  = {0,0,1,  0,0,1};
    const int32_t comps[2] = {1, 2};
    int32_t cfs[2]         = {1, 1};

    const int32_t qlens[1] = {1};
    const int32_t qexps[3] = {2,1,0};
    int32_t qcfs[1]        = {1};
    const res_quot_t quot  = {qlens, qexps, qcfs, 1};

    const int32_t slens[1] = {1};
    const int32_t sexps[3] = {1,0,0};
    int32_t scfs[1]        = {1};

    int32_t bld = 0, *blen = NULL, *bexp = NULL, *bcomp = NULL;
    void *bcf = NULL;
    const int64_t nterms = res_module_sat(&bld, &blen, &bexp, &bcomp, &bcf,
            lens, exps, comps, cfs, slens, sexps, scfs, &quot,
            3 /* nvars */, 2 /* nrows */, 2 /* ngens */);

    RES_CHECK(nterms > 0, "the saturation over a quotient is nonempty");
    if (bld > 0) {
        const int32_t c1[1] = {1};
        const int32_t c2[1] = {2};
        const int32_t x2[3] = {0,1,0};
        RES_CHECK(res_sat_has(bld, blen, bexp, bcomp, 3, 1, c1, x2),
                "x2*e1 is in the saturation, from J : f^oo");
        RES_CHECK(res_sat_has(bld, blen, bexp, bcomp, 3, 1, c2, x2),
                "x2*e2 is in it too: the one stored copy of an element of "
                "J : f^oo is written out once per component");
    }
    free_module_f4_result_data(free, &blen, &bexp, &bcomp, &bcf);
}

/* What the entry point refuses, as opposed to what it gets wrong. */
static void res_test_module_sat_rejects_bad_input(
        void
        )
{
    const int32_t lens[1]  = {1};
    const int32_t exps[3]  = {1,0,0};
    const int32_t comps[1] = {1};
    int32_t cfs[1]         = {1};

    const int32_t slens[2] = {1, 1};
    const int32_t sexps[6] = {0,1,0,  0,0,1};
    int32_t scfs[2]        = {1, 1};

    int32_t bld = 0, *blen = NULL, *bexp = NULL, *bcomp = NULL;
    void *bcf = NULL;


    /* two polynomials to saturate by */
    const res_sat_t two = {slens, sexps, scfs, 2};
    RES_CHECK(export_module_f4sat(malloc, &bld, &blen, &bexp, &bcomp, &bcf,
                lens, exps, comps, cfs, NULL, 65537, 0,
                RES_STRATEGY(RES_MORD_TOP), NULL, NULL, NULL, &two,
                3, 1, 1, 12, 1, 0, 2, 1, 0) == 0,
            "saturating by two polynomials is refused");

    /* no polynomial at all */
    RES_CHECK(export_module_f4sat(malloc, &bld, &blen, &bexp, &bcomp, &bcf,
                lens, exps, comps, cfs, NULL, 65537, 0,
                RES_STRATEGY(RES_MORD_TOP), NULL, NULL, NULL, NULL,
                3, 1, 1, 12, 1, 0, 2, 1, 0) == 0,
            "a saturation with no polynomial to saturate by is refused");

    /* a degree limit, which a saturation step does not respect */
    const res_sat_t one = {slens, sexps, scfs, 1};
    const int32_t maxdeg[1] = {3};
    res_stop_t stop = res_stop_none();
    stop.max_degree = maxdeg;
    RES_CHECK(export_module_f4sat(malloc, &bld, &blen, &bexp, &bcomp, &bcf,
                lens, exps, comps, cfs, NULL, 65537, 0,
                RES_STRATEGY(RES_MORD_TOP), NULL, &stop, NULL, &one,
                3, 1, 1, 12, 1, 0, 2, 1, 0) == 0,
            "a degree limit on a saturation is refused");

    /* Invalid saturating polynomials must be rejected before the kernel
     * reads 32-bit coefficients or imports narrowed exponents. */
    const int32_t empty[1] = {0};
    const int32_t negative_len[1] = {-1};
    const int32_t negative_exp[3] = {-1,0,0};
#ifndef EXP32
    const int32_t wide_exp[3] = {EXP_MAX + 1,0,0};
#endif
    const int32_t wide_degree[3] = {EXP_MAX,1,0};
    int32_t zero[1] = {0};
    int32_t zero_mod_p[1] = {65537};
    const struct {
        uint32_t fc;
        const int32_t *lens;
        const int32_t *exps;
        int32_t *cfs;
        const char *message;
    } bad[] = {
        {101, slens, sexps, scfs, "8-bit saturation is refused"},
        {32003, slens, sexps, scfs, "16-bit saturation is refused"},
        {65537, empty, sexps, scfs, "an empty saturating polynomial is refused"},
        {65537, negative_len, sexps, scfs, "a negative term count is refused"},
        {65537, slens, sexps, zero, "a zero saturating coefficient is refused"},
        {65537, slens, sexps, zero_mod_p, "a coefficient zero modulo p is refused"},
        {65537, slens, negative_exp, scfs, "a negative saturating exponent is refused"},
#ifndef EXP32
        {65537, slens, wide_exp, scfs, "a wide saturating exponent is refused"},
#endif
        {65537, slens, wide_degree, scfs, "a wide saturating degree is refused"}
    };
    for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); ++i) {
        const res_sat_t invalid = {bad[i].lens, bad[i].exps, bad[i].cfs, 1};
        RES_CHECK(export_module_f4sat(malloc, &bld, &blen, &bexp, &bcomp, &bcf,
                    lens, exps, comps, cfs, NULL, bad[i].fc, 0,
                    RES_STRATEGY(RES_MORD_TOP), NULL, NULL, NULL, &invalid,
                    3, 1, 1, 12, 1, 0, 2, 1, 0) == 0
                && bld == 0 && blen == NULL && bexp == NULL
                && bcomp == NULL && bcf == NULL, bad[i].message);
    }
}

static int32_t res_test_input_resolution(
        res_res_t *r,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const int32_t *col_degs,
        const res_grading_t *grading,
        const res_quot_t *quot,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ncols,
        const int32_t bound
        )
{
    int32_t complete;
    void *out_cf = NULL;
    r->nterms = export_module_input_resolution(malloc, &r->nlv, &complete,
            &r->ranks, &r->degs, &r->dlen, &r->dexp, &r->dcomp, &out_cf,
            lens, exps, comps, cfs, row_degs, col_degs, RES_FC, 0, NULL,
            grading, quot, nv, nrows, ncols, bound, 12, 1, 0, 2, 0);
    r->dcf = out_cf;
    return complete;
}

static void res_test_periodic_input_resolution(void)
{
    /* In k[x]/(x^2), the kernel and image of multiplication by x are
     * both (x), so the entire requested prefix has a known kernel. */
    const int32_t lens[] = {1}, exps[] = {1}, qexps[] = {2};
    const int32_t comps[] = {1}, cfs[] = {-1}, qcfs[] = {1};
    const res_quot_t quot = {lens, qexps, qcfs, 1};
    res_res_t r;
    const int32_t bound = 6;
    const int32_t complete = res_test_input_resolution(&r, lens, exps,
            comps, cfs, NULL, NULL, NULL, &quot, 1, 1, 1, bound);

    RES_CHECK(r.nlv == bound + 1 && r.nterms == bound && !complete,
            "a periodic resolution has a differential at every requested level");
    if (r.nlv == bound + 1 && r.nterms == bound) {
        for (int32_t i = 0; i < r.nlv; ++i) {
            RES_CHECK(r.ranks[i] == 1 && r.degs[i] == i,
                    "the periodic resolution has rank one and degree i");
        }
        for (int32_t i = 0; i < bound; ++i) {
            RES_CHECK(r.dlen[i] == 1 && r.dexp[i] == 1 && r.dcomp[i] == 1
                    && r.dcf[i] == (i == 0 ? RES_FC - 1 : 1),
                    "every map is a nonzero multiple of x over the quotient");
        }
    }
    res_free_resolution(&r);
}

static void res_test_multigraded_input_resolution(void)
{
    /* (x-y)(x+y) = x^2-y^2. In the polynomial ring cancellation shows
     * that each factor generates the other's annihilator in the quotient. */
    const int32_t lens[] = {2}, exps[] = {1,0, 0,1}, comps[] = {2,2};
    const int32_t cfs[] = {2,-2}, qexps[] = {2,0, 0,2}, qcfs[] = {1,-1};
    const res_quot_t quot = {lens, qexps, qcfs, 1};
    const int32_t order[] = {3}, degs[] = {1,2,1, 1,2,1};
    const res_grading_t grading = {2, 1, order, degs, NULL};
    const int32_t rows[] = {1,-7,0, 3,-8,-1};
    const int32_t cols[] = {4,-6,0};
    res_res_t r;
    const int32_t complete = res_test_input_resolution(&r, lens, exps,
            comps, cfs, rows, cols, &grading, &quot, 2, 2, 1, 4);

    RES_CHECK(r.nlv == 5 && r.nterms == 8 && !complete,
            "the nonmonomial quotient has four maps in its requested prefix");
    if (r.nlv == 5 && r.nterms == 8) {
        RES_CHECK(r.ranks[0] == 2, "the unused ambient row is preserved");
        RES_CHECK(memcmp(r.degs, (int32_t[]){1,-7,0, 3,-8,2},
                    6 * sizeof(int32_t)) == 0,
                "ambient degrees preserve shifts and canonicalize torsion");
        for (int32_t i = 1; i < r.nlv; ++i) {
            const int32_t want[] = {3 + i, -8 + 2 * i, (2 + i) % 3};
            RES_CHECK(r.ranks[i] == 1 && r.dlen[i-1] == 2
                    && memcmp(r.degs + 3 * (i + 1), want, sizeof(want)) == 0,
                    "each periodic generator has the translated multidegree");
            const int32_t t = 2 * (i - 1);
            const int32_t ratio = i % 2 == 0 ? 1 : RES_FC - 1;
            RES_CHECK(r.dcomp[t] == (i == 1 ? 2 : 1)
                    && r.dcomp[t+1] == r.dcomp[t]
                    && memcmp(r.dexp + 2 * t, exps, sizeof(exps)) == 0
                    && r.dcf[t] != 0 && r.dcf[t+1] == r.dcf[t] * ratio % RES_FC,
                    "the maps alternate nonzero multiples of x-y and x+y");
        }
        RES_CHECK(r.dcf[0] == 2, "the first differential keeps the input scaling");
    }
    res_free_resolution(&r);
}

static void res_test_terminating_input_resolution(void)
{
    const int32_t qlens[] = {1}, qexps[] = {2}, qcfs[] = {1};
    const res_quot_t quot = {qlens, qexps, qcfs, 1};
    /* The second column is zero in the quotient, but its generator
     * remains present, just as the explicitly empty first column does. */
    const int32_t lens[] = {0,1}, comps[] = {1}, cols[] = {-3,2};
    res_res_t r;
    int32_t complete = res_test_input_resolution(&r, lens, qexps, comps,
            qcfs, NULL, cols, NULL, &quot, 1, 1, 2, 2);
    RES_CHECK(r.nlv == 3 && r.nterms == 3 && complete,
            "the identity on the two zero columns ends the resolution at the bound");
    if (r.nlv == 3 && r.nterms == 3) {
        RES_CHECK(r.ranks[1] == 2 && r.ranks[2] == 2
                && r.dlen[0] == 0 && r.dlen[1] == 1 && r.dexp[0] == 2,
                "d1 preserves both the empty column and the lift of x^2");
        const int distinct_rows = r.dcomp[1] >= 1 && r.dcomp[1] <= 2
                && r.dcomp[2] == 3 - r.dcomp[1];
        RES_CHECK(r.dlen[2] == 1 && r.dlen[3] == 1
                && r.dexp[1] == 0 && r.dexp[2] == 0
                && distinct_rows
                && r.dcf[1] == 1 && r.dcf[2] == 1,
                "the kernel contains one unit vector for each zero column");
        RES_CHECK(distinct_rows && r.degs[1] == -3 && r.degs[2] == 2
                && r.degs[3] == cols[r.dcomp[1] - 1]
                && r.degs[4] == cols[r.dcomp[2] - 1],
                "unit syzygies inherit their input generators' shifts");
    }
    res_free_resolution(&r);

    complete = res_test_input_resolution(&r, NULL, NULL, NULL, NULL, NULL,
            NULL, NULL, &quot, 1, 1, 0, 3);
    RES_CHECK(r.nlv == 1 && complete && r.nterms == 0 && r.dlen == NULL
            && r.ranks[0] == 1, "an empty presentation resolves a free module");
    res_free_resolution(&r);

    complete = res_test_input_resolution(&r, lens, NULL, NULL, NULL, NULL,
            cols, NULL, &quot, 1, 1, 1, 1);
    RES_CHECK(r.nlv == 2 && !complete && r.nterms == 0 && r.dlen[0] == 0
            && r.dexp == NULL, "a zero-term result can be truncated");
    res_free_resolution(&r);

    complete = res_test_input_resolution(&r, lens, NULL, NULL, NULL, NULL,
            NULL, NULL, &quot, 1, 1, 1, 1);
    RES_CHECK(r.nlv == 0 && !complete && r.ranks == NULL,
            "an empty input column needs a source degree");
    res_free_resolution(&r);

    complete = res_test_input_resolution(&r, qlens, qexps, comps, qcfs,
            NULL, NULL, NULL, &quot, 1, 1, 1, 0);
    RES_CHECK(r.nlv == 0 && !complete && r.ranks == NULL,
            "an input resolution needs an explicit positive level bound");
    res_free_resolution(&r);
}

/* The ring relations must fit the exponent table even when the empty
 * matrix lets the resolution finish without constructing a graph basis. */
static void res_test_empty_weighted_quotient(void)
{
    const int32_t one = 1, exponent = EXP_MAX / 2 + 1, weight = 2;
    const res_quot_t quot = {&one, &exponent, &one, 1};
    const res_grading_t grading = {.r = 1, .degs = &one, .heft = &weight};
    res_res_t r;
    const int32_t complete = res_test_input_resolution(&r, NULL, NULL, NULL,
            NULL, NULL, NULL, &grading, &quot, 1, 1, 0, 1);
    RES_CHECK(r.nlv == 0 && !complete && r.ranks == NULL,
            "an empty presentation rejects an unrepresentable quotient relation");
    res_free_resolution(&r);
}

static void res_test_redundant_polynomial_presentation(void)
{
    /* [2x 3x] has kernel generated by a constant vector; the kernel
     * of that vector is zero over k[x]. */
    const int32_t lens[] = {1,1}, exps[] = {1,1}, comps[] = {1,1};
    const int32_t cfs[] = {2,3};
    res_res_t r;
    const int32_t complete = res_test_input_resolution(&r, lens, exps, comps,
            cfs, NULL, NULL, NULL, NULL, 1, 1, 2, 4);
    RES_CHECK(r.nlv == 3 && r.nterms == 4 && complete,
            "the redundant polynomial presentation terminates after one kernel");
    if (r.nlv == 3 && r.nterms == 4) {
        RES_CHECK(r.ranks[1] == 2 && r.ranks[2] == 1
                && r.dcf[0] == 2 && r.dcf[1] == 3
                && r.dlen[2] == 2 && r.dexp[2] == 0 && r.dexp[3] == 0,
                "both input columns are present and the first syzygy is constant");
        RES_CHECK(res_composite_is_zero(&r, 1, (uint32_t[]){1}),
                "the constant vector spans the polynomial kernel");
    }
    res_free_resolution(&r);
}

static int res_input_allocs_remaining;

static void *res_input_test_malloc(size_t n)
{
    return res_input_allocs_remaining-- > 0 ? malloc(n) : NULL;
}

static void res_test_input_resolution_allocation_failure(void)
{
    const int32_t lens[] = {1}, exps[] = {1}, comps[] = {1}, cfs[] = {1};
    for (int32_t i = 0; i < 6; ++i) {
        res_res_t r;
        int32_t complete;
        void *out_cf;
        res_input_allocs_remaining = i;
        r.nterms = export_module_input_resolution(res_input_test_malloc,
                &r.nlv, &complete, &r.ranks, &r.degs, &r.dlen, &r.dexp,
                &r.dcomp, &out_cf, lens, exps, comps, cfs, NULL, NULL,
                RES_FC, 0, NULL, NULL, NULL, 1, 1, 1, 1, 12, 1, 0, 2, 0);
        r.dcf = out_cf;
        RES_CHECK(r.nterms == 0 && r.nlv == 0 && !complete,
                "failure to allocate any output array invalidates the result");
        const void *arrays[] = {r.ranks, r.degs, r.dlen, r.dexp, r.dcomp, r.dcf};
        for (int32_t j = 0; j < 6; ++j) {
            RES_CHECK((arrays[j] != NULL) == (j < i),
                    "the caller can release every successful output allocation");
        }
        res_free_resolution(&r);
    }
}

int main(void)
{
    res_test_module_sat_rank_one();
    res_test_module_sat_rank_two();
    res_test_module_sat_seed_capacity();
    res_test_module_sat_quotient();
    res_test_module_sat_rejects_bad_input();
    res_test_quotient_corpus();
    res_test_quotient_pair_blocks();
    res_test_quotient_many_components();
    res_test_quotient_empty_basis();
    res_test_quotient_rejects_bad_input();
    res_test_quotient_syzygies();
    res_test_periodic_input_resolution();
    res_test_multigraded_input_resolution();
    res_test_terminating_input_resolution();
    res_test_empty_weighted_quotient();
    res_test_redundant_polynomial_presentation();
    res_test_input_resolution_allocation_failure();
    return res_test_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
