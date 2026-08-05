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
 *  Grading groups
 * --------------------------------------------------------------------- */
static void res_test_standard_grading(
        void
        )
{
    exp_t e[3];
    res_dgrp_t *g = res_dgrp_new_standard(3);

    RES_CHECK(g != NULL, "standard grading is constructed");
    if (g == NULL) {
        return;
    }
    RES_CHECK(g->simple == 1, "standard grading takes the r==1 fast path");
    RES_CHECK(g->len == 1, "standard grading stores one slot per degree");

    /* x1^2 * x2 */
    e[0] = 2; e[1] = 1; e[2] = 0;
    RES_CHECK(res_heft_of_exponents(g, e) == 3,
            "standard heft degree of x1^2*x2 is 3");

    res_dpool_t *p = res_dpool_new(g, 2);
    res_deg_t a = res_dpool_push(p, NULL);
    res_deg_t b = res_dpool_push(p, NULL);
    res_deg_t c = res_dpool_push(p, NULL); /* forces a growth */

    /* A growth invalidates degree views.  Reacquire them by index before
     * using them; this also keeps the test honest about the pool API. */
    a = res_dpool_at(p, 0);
    b = res_dpool_at(p, 1);
    c = res_dpool_at(p, 2);

    res_deg_of_exponents(g, a, e);
    RES_CHECK(a.e[0] == 3, "standard multidegree of x1^2*x2 is 3");

    e[0] = 1; e[1] = 0; e[2] = 0;
    res_deg_of_exponents(g, b, e);
    g->sub(g, c, a, b);
    RES_CHECK(c.e[0] == 2, "degree subtraction in the standard grading");
    RES_CHECK(g->cmp(g, a, b) > 0, "degree 3 compares above degree 1");
    RES_CHECK(g->cmp(g, a, a) == 0, "degree comparison is reflexive");
    RES_CHECK(g->heft_of(g, a) == 3, "heft of the standard degree 3");

    res_dpool_free(&p);
    RES_CHECK(p == NULL, "degree pool is nulled on free");
    res_dgrp_free(&g);
    RES_CHECK(g == NULL, "grading group is nulled on free");
}

static void res_test_multigrading(
        void
        )
{
    /* P^1 x P^1 style bigrading on 4 variables */
    const int32_t degs[8] = {
        1, 0,   /* deg(x1) */
        1, 0,   /* deg(x2) */
        0, 1,   /* deg(x3) */
        0, 1    /* deg(x4) */
    };
    const int32_t heft[2] = {1, 1};
    exp_t e[4];

    res_dgrp_t *g = res_dgrp_new(2, 0, NULL, 4, degs, heft);
    RES_CHECK(g != NULL, "bigrading is constructed");
    if (g == NULL) {
        return;
    }
    RES_CHECK(g->simple == 0, "bigrading uses the generic path");
    RES_CHECK(g->len == 2, "bigrading stores two slots per degree");

    res_dpool_t *p = res_dpool_new(g, 4);
    res_deg_t a = res_dpool_push(p, NULL);

    /* x1 * x3^2 has bidegree (1,2) and heft degree 3 */
    e[0] = 1; e[1] = 0; e[2] = 2; e[3] = 0;
    res_deg_of_exponents(g, a, e);
    RES_CHECK(a.e[0] == 1 && a.e[1] == 2, "bidegree of x1*x3^2 is (1,2)");
    RES_CHECK(res_heft_of_exponents(g, e) == 3,
            "heft degree of x1*x3^2 is 3");
    RES_CHECK(g->heft_of(g, a) == 3, "heft_of agrees with heft_of_exponents");

    /* two monomials of the same heft degree but different bidegree must
     * not collide: this is exactly what rank bucketing relies on */
    res_deg_t b = res_dpool_push(p, NULL);
    e[0] = 2; e[1] = 1; e[2] = 0; e[3] = 0;
    res_deg_of_exponents(g, b, e);
    RES_CHECK(g->heft_of(g, b) == 3, "x1^2*x2 also has heft degree 3");
    RES_CHECK(g->cmp(g, a, b) != 0,
            "distinct bidegrees of equal heft degree stay distinct");
    RES_CHECK(g->hash(g, a) != g->hash(g, b),
            "distinct bidegrees hash apart");

    res_dpool_free(&p);
    res_dgrp_free(&g);
}

static void res_test_torsion_grading(
        void
        )
{
    /* A = Z (+) Z/3, as for the class group of a fake weighted space */
    const int32_t degs[4] = {
        1, 1,   /* deg(x1) = (1, 1 mod 3) */
        1, 2    /* deg(x2) = (1, 2 mod 3) */
    };
    const int32_t tord[1] = {3};
    const int32_t heft[1] = {1};
    exp_t e[2];

    res_dgrp_t *g = res_dgrp_new(1, 1, tord, 2, degs, heft);
    RES_CHECK(g != NULL, "grading with torsion is constructed");
    if (g == NULL) {
        return;
    }
    RES_CHECK(g->simple == 0, "torsion forces the generic path");
    RES_CHECK(g->len == 2, "Z (+) Z/3 stores two slots per degree");

    res_dpool_t *p = res_dpool_new(g, 4);
    res_deg_t a = res_dpool_push(p, NULL);

    /* x1*x2 has degree (2, (1+2) mod 3) = (2, 0) */
    e[0] = 1; e[1] = 1;
    res_deg_of_exponents(g, a, e);
    RES_CHECK(a.e[0] == 2, "free part of deg(x1*x2) is 2");
    RES_CHECK(a.e[1] == 0, "torsion part of deg(x1*x2) is 0 mod 3");

    /* x1^2*x2^2 has degree (4, (2+4) mod 3) = (4, 0) */
    e[0] = 2; e[1] = 2;
    res_deg_of_exponents(g, a, e);
    RES_CHECK(a.e[0] == 4 && a.e[1] == 0,
            "torsion reduces correctly on higher powers");

    /* Torsion coordinates wrap at the group order. */
    res_deg_t b = res_dpool_push(p, NULL);
    res_deg_t c = res_dpool_push(p, NULL);
    e[0] = 1; e[1] = 0;
    res_deg_of_exponents(g, b, e);          /* (1, 1) */
    RES_CHECK(b.e[1] == 1, "deg(x1) has torsion part 1");
    e[0] = 2;
    res_deg_of_exponents(g, c, e);
    RES_CHECK(c.e[0] == 2 && c.e[1] == 2, "deg(x1^2) = (2, 2)");
    e[0] = 3;
    res_deg_of_exponents(g, c, e);
    RES_CHECK(c.e[0] == 3 && c.e[1] == 0, "deg(x1^3) = (3, 0), wrapped");
    g->sub(g, c, b, c);
    RES_CHECK(c.e[0] == -2 && c.e[1] == 1,
            "subtraction keeps torsion in [0,3)");
    RES_CHECK(g->heft_of(g, b) == 1, "torsion carries no heft");

    res_dpool_free(&p);
    res_dgrp_free(&g);
}

static void res_test_grading_rejects_bad_heft(
        void
        )
{
    /* deg(x2) = 0, so no heft vector can be positive on it */
    const int32_t degs[2] = {1, 0};
    const int32_t heft[1] = {1};

    res_dgrp_t *g = res_dgrp_new(1, 0, NULL, 2, degs, heft);
    RES_CHECK(g == NULL, "a non positive heft is rejected");
    if (g != NULL) {
        res_dgrp_free(&g);
    }
}

/* --------------------------------------------------------------------- *
 *  Nonminimal differentials and syzygies
 *
 *  Every reference below was read off Macaulay2 over the same prime; the
 *  script that produced them is test/neogb/res/res_reference.m2, which
 *  also checks the things this file cannot check cheaply in C -- that
 *  each complex is exact and resolves the module it claims to, and that
 *  the syzygies generate the same module as Macaulay2's syz.
 * --------------------------------------------------------------------- */



static void res_test_degree_buckets(
        void
        )
{
    /* Z^2, so that two distinct degrees can share a heft */
    const int32_t degs[4] = {1, 0,  0, 1};
    const int32_t heft[2] = {1, 1};
    int32_t buf[2];
    hl_t perm[4];

    res_dgrp_t *g = res_dgrp_new(2, 0, NULL, 2, degs, heft);
    res_dbkt_t *b = g != NULL ? res_dbkt_new(g, 2) : NULL;

    RES_CHECK(g != NULL && b != NULL, "a multidegree bucket set is built");
    if (g == NULL || b == NULL) {
        res_dbkt_free(&b);
        res_dgrp_free(&g);
        return;
    }

    res_deg_t d = {buf};

    buf[0] = 2; buf[1] = 1;
    const hl_t u0 = res_dbkt_insert(b, d);
    buf[0] = 1; buf[1] = 2;
    const hl_t u1 = res_dbkt_insert(b, d);
    buf[0] = 2; buf[1] = 1;
    const hl_t u2 = res_dbkt_insert(b, d);

    RES_CHECK(u0 != u1, "two degrees of the same heft get distinct buckets");
    RES_CHECK(u0 == u2, "re-inserting a degree returns its bucket");
    RES_CHECK(b->pool->ld == 2, "the bucket set holds only the distinct degrees");

    /* force a rehash, then check nothing was lost */
    int32_t k;
    for (k = 0; k < 40; ++k) {
        buf[0] = k; buf[1] = -k;
        RES_CHECK(res_dbkt_insert(b, d) != (hl_t)-1,
                "bucket insertion survives a rehash");
    }
    buf[0] = 2; buf[1] = 1;
    RES_CHECK(res_dbkt_insert(b, d) == u0,
            "a bucket assigned before a rehash still resolves after it");

    res_dbkt_free(&b);

    /* sorting relabels the buckets into the group's own order */
    b = res_dbkt_new(g, 2);
    if (b != NULL) {
        buf[0] = 3; buf[1] = 0;
        const hl_t a0 = res_dbkt_insert(b, d);
        buf[0] = 1; buf[1] = 0;
        const hl_t a1 = res_dbkt_insert(b, d);
        buf[0] = 2; buf[1] = 0;
        const hl_t a2 = res_dbkt_insert(b, d);

        RES_CHECK(res_dbkt_sort(b, perm) == 0, "the bucket set sorts");
        RES_CHECK(perm[a1] == 0 && perm[a2] == 1 && perm[a0] == 2,
                "sorting puts the buckets in the group's own order");
        RES_CHECK(res_dbkt_at(b, 0).e[0] == 1 && res_dbkt_at(b, 2).e[0] == 3,
                "the sorted buckets hold the sorted degrees");
        res_dbkt_free(&b);
    }

    res_dgrp_free(&g);
}

/* A grading the engine cannot run, and input the grading cannot grade. */
static void res_test_grading_rejects_bad_input(
        void
        )
{
    const int32_t lens[2]  = {1, 1};
    const int32_t exps[4]  = {2,0,  1,1};
    const int32_t comps[2] = {1, 1};
    int32_t cfs[2]         = {1, 1};

    const int32_t vdegs[4] = {1,0,  1,1};
    const int32_t heft[1]  = {1};

    int32_t nlv = 0, maxdeg = 0;


    /* a torsion factor of order one is not a torsion factor */
    const int32_t bad_tord[1] = {1};
    const res_grading_t g1 = {1, 1, bad_tord, vdegs, heft};
    RES_CHECK(export_module_betti(malloc, &nlv, &maxdeg, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL,
                lens, exps, comps, cfs, NULL, RES_FC, 0, NULL, &g1,
                2, 1, 2, 0, 0, 0, 12, 1, 0, 2, 0) == 0,
            "a torsion factor of order below two is refused");

    /* torsion without the orders to reduce by */
    const res_grading_t g2 = {1, 1, NULL, vdegs, heft};
    RES_CHECK(export_module_betti(malloc, &nlv, &maxdeg, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL,
                lens, exps, comps, cfs, NULL, RES_FC, 0, NULL, &g2,
                2, 1, 2, 0, 0, 0, 12, 1, 0, 2, 0) == 0,
            "torsion factors without their orders are refused");

    /* no degrees at all */
    const res_grading_t g3 = {1, 0, NULL, NULL, heft};
    RES_CHECK(export_module_betti(malloc, &nlv, &maxdeg, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL,
                lens, exps, comps, cfs, NULL, RES_FC, 0, NULL, &g3,
                2, 1, 2, 0, 0, 0, 12, 1, 0, 2, 0) == 0,
            "a grading without variable degrees is refused");

    /* a variable of heft degree zero: the degree by degree schedule would
     * never terminate, so this is refused rather than attempted */
    const int32_t zdegs[2] = {1, 0};
    const res_grading_t g4 = {1, 0, NULL, zdegs, heft};
    RES_CHECK(export_module_betti(malloc, &nlv, &maxdeg, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL,
                lens, exps, comps, cfs, NULL, RES_FC, 0, NULL, &g4,
                2, 1, 2, 0, 0, 0, 12, 1, 0, 2, 0) == 0,
            "a variable of heft degree zero is refused");

    /* Input that is homogeneous for the heft but not for the grading:
     * x^2 + xy has heft degree 2 throughout, and multidegrees (2,0) and
     * (1,1), so it is graded for Z and not for Z^2.  Catching this needs
     * the multidegree of every term, which is exactly what the heft
     * homogeneity test the engine had before cannot see. */
    const int32_t mdegs[4] = {1,0,  0,1};
    const int32_t mheft[2] = {1, 1};
    const res_grading_t g5 = {2, 0, NULL, mdegs, mheft};
    const int32_t ilens[1]  = {2};
    const int32_t iexps[4]  = {2,0,  1,1};
    const int32_t icomps[2] = {1, 1};
    int32_t icfs[2]         = {1, 1};
    RES_CHECK(export_module_betti(malloc, &nlv, &maxdeg, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL,
                ilens, iexps, icomps, icfs, NULL, RES_FC, 0, NULL, &g5,
                2, 1, 1, 0, 0, 0, 12, 1, 0, 2, 0) == 0,
            "input homogeneous only for the heft is refused as multigraded");

    /* ... and the very same input *is* accepted for the heft grading it is
     * homogeneous for, which is what makes the refusal above about the
     * grading rather than about the input */
    icfs[0] = 1; icfs[1] = 1;
    RES_CHECK(export_module_betti(malloc, &nlv, &maxdeg, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL,
                ilens, iexps, icomps, icfs, NULL, RES_FC, 0, NULL, NULL,
                2, 1, 1, 0, 0, 0, 12, 1, 0, 2, 0) > 0,
            "the same input is accepted under the standard grading");
}

static void res_test_large_torsion_products(
        void
        )
{
    const int32_t torsion[] = {100003, INT32_MAX};
    const int32_t weights[] = {1, 80000, INT32_MAX - 1};
    res_dgrp_t *g = res_dgrp_new(1, 2, torsion, 1, weights, NULL);
    RES_CHECK(g != NULL, "a grading with large torsion factors is constructed");
    if (g == NULL) {
        return;
    }

    const exp_t exps[] = {30000};
    int32_t data[3];
    res_deg_t degree = {data};
    RES_CHECK(res_deg_of_exponents(g, degree, exps) == 0
            && data[0] == 30000 && data[1] == 28003
            && data[2] == INT32_MAX - 30000,
            "monomial degree reduces the full torsion product");

    const int32_t large[] = {0, 0, INT32_MAX - 1};
    const int32_t negative[] = {0, 0, INT32_MIN};
    res_deg_t a = {(int32_t *)large}, b = {(int32_t *)negative};
    g->sub(g, degree, a, b);
    RES_CHECK(data[2] == 0, "torsion subtraction reduces a wide difference");

    res_dgrp_free(&g);
}

int main(void)
{
    res_test_large_torsion_products();
    res_test_standard_grading();
    res_test_multigrading();
    res_test_torsion_grading();
    res_test_grading_rejects_bad_heft();
    res_test_degree_buckets();
    res_test_grading_rejects_bad_input();
    return res_test_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
