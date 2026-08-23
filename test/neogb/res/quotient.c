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
}

int main(void)
{
    res_test_quotient_corpus();
    res_test_quotient_pair_blocks();
    res_test_quotient_many_components();
    res_test_quotient_empty_basis();
    res_test_quotient_rejects_bad_input();
    return res_test_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
