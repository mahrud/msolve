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

/* Monomial orders on a free module.
 *
 * These mirror the ring orders in order.c and are selected by the
 * dispatchers in io.c whenever ht->cpos != 0.  Sign conventions follow
 * order.c exactly: a positive return value means the first argument is
 * the larger monomial.
 *
 * RES_POS_DOWN gives priority to smaller component indices. The
 * opposite direction is RES_POS_UP. Component shifts affect the
 * order only when they are part of the degree slot. */

#include "res_internal.h"

/* Layout of a module exponent vector: the component sits at ht->cpos,
 * which is the last slot, and the ring part below it is laid out in
 * blocks as described in data.h. */

/* --------------------------------------------------------------------- *
 *  Strategies
 *
 *  The three axes of res_strat_t, bundled at the C entry points and
 *  unpacked into ht->mord / ht->mpos and res_frame_t::strat, which is
 *  where the comparisons read them.  Keeping them as plain int fields
 *  rather than as a struct on the hash table keeps the F4 hot path the
 *  shape it has always had.
 * --------------------------------------------------------------------- */

res_strat_t res_strat_default(
        void
        )
{
    res_strat_t s;

    s.base = RES_MORD_POT;
    s.pos  = RES_POS_DOWN;
    s.lift = RES_LIFT_SCHREYER;
    s.ungraded_order = 0;

    return s;
}

res_stop_t res_stop_none(
        void
        )
{
    res_stop_t s;

    s.max_degree = NULL;
    s.syz_limit  = 0;
    s.syz_rows   = 0;

    return s;
}

res_strat_t res_strat_of_order(
        const int32_t module_order
        )
{
    res_strat_t s = res_strat_default();

    s.base = module_order;

    return s;
}

int res_strat_check(
        const res_strat_t * const s,
        const int for_resolution
        )
{
    if (s == NULL) {
        return 0; /* NULL means the default, which is always usable */
    }
    if (s->pos != RES_POS_DOWN && s->pos != RES_POS_UP) {
        fprintf(ERRSTREAM, "Unknown component direction %d; it is "
                "RES_POS_DOWN or RES_POS_UP.\n", s->pos);
        return 1;
    }
    if (s->lift != RES_LIFT_SCHREYER) {
        fprintf(ERRSTREAM, "Unknown lift %d; only the Schreyer induced "
                "order is implemented for the levels above zero.\n",
                s->lift);
        return 1;
    }
    if (s->base == RES_MORD_SCHREYER) {
        fprintf(ERRSTREAM, "The Schreyer order as a *base* order needs per "
                "component base monomials, which only the resolution engine "
                "can supply, and by then the Gr\u00f6bner basis is already "
                "in hand.  Note this is a different thing from the Schreyer "
                "order the levels above zero are lifted into, which is what "
                "RES_LIFT_SCHREYER means and is always in force.\n");
        return 1;
    }
    if (s->base == RES_MORD_AUTO && !for_resolution) {
        fprintf(ERRSTREAM, "Automatic module order requires a Schreyer frame.\n");
        return 1;
    }
    if (s->base != RES_MORD_POT && s->base != RES_MORD_TOP
            && s->base != RES_MORD_AUTO) {
        fprintf(ERRSTREAM, "Unknown base module order %d.\n", s->base);
        return 1;
    }
    if (s->ungraded_order != 0 && s->ungraded_order != 1) {
        fprintf(ERRSTREAM, "ungraded_order is 0 or 1, not %d.\n",
                s->ungraded_order);
        return 1;
    }
    if (s->ungraded_order && for_resolution) {
        fprintf(ERRSTREAM, "An ungraded order asks for a Gr\u00f6bner basis "
                "in the order of the *untwisted* free module, which the "
                "frame and the Betti numbers cannot be read off: there the "
                "row degrees are part of the answer, not of an order fixed "
                "elsewhere.\n");
        return 1;
    }

    return 0;
}

const char *res_strat_name(
        const res_strat_t * const s
        )
{
    const res_strat_t d = res_strat_default();
    const res_strat_t * const t = s != NULL ? s : &d;

    if (t->lift != RES_LIFT_SCHREYER) {
        return "unknown";
    }
    if (t->ungraded_order) {
        switch (t->base) {
            case RES_MORD_POT:
                return t->pos == RES_POS_UP ? "pot-up-schreyer-ungraded"
                                            : "pot-down-schreyer-ungraded";
            case RES_MORD_TOP:
                return t->pos == RES_POS_UP ? "top-up-schreyer-ungraded"
                                            : "top-down-schreyer-ungraded";
            default:
                return "unknown";
        }
    }
    switch (t->base) {
        case RES_MORD_POT:
            return t->pos == RES_POS_UP ? "pot-up-schreyer"
                                        : "pot-down-schreyer";
        case RES_MORD_TOP:
            return t->pos == RES_POS_UP ? "top-up-schreyer"
                                        : "top-down-schreyer";
        case RES_MORD_AUTO:
            return t->pos == RES_POS_UP ? "auto-up-schreyer"
                                        : "auto-down-schreyer";
        default:
            return "unknown";
    }
}

/* The component key, in the direction the strategy asks for.  pos is
 * ht->mpos, constant for a whole computation, so the branch predicts
 * perfectly and the comparison still inlines into the sort. */
static inline int res_cmp_component(
        const exp_t * const ea,
        const exp_t * const eb,
        const len_t cpos,
        const int32_t pos
        )
{
    if (ea[cpos] == eb[cpos]) {
        return 0;
    }
    if (pos == RES_POS_UP) {
        return ea[cpos] > eb[cpos] ? 1 : -1;
    }
    return ea[cpos] < eb[cpos] ? 1 : -1;
}

/* The module order proper. */
static inline int res_monomial_cmp_ev(
        const exp_t * const ea,
        const exp_t * const eb,
        const ht_t * const ht
        )
{
    int c;
    const len_t cpos = ht->cpos;

    if (ht->mord == RES_MORD_POT) {
        c = res_cmp_component(ea, eb, cpos, ht->mpos);
        return c != 0 ? c : cmp_blocks(ea, eb, ht);
    }
    c = cmp_blocks(ea, eb, ht);
    return c != 0 ? c : res_cmp_component(ea, eb, cpos, ht->mpos);
}

static inline int monomial_cmp_mod(
        const hi_t a,
        const hi_t b,
        const ht_t *ht
        )
{
    if (a == b) {
        return 0;
    }
    return res_monomial_cmp_ev(ht->ev[a], ht->ev[b], ht);
}

static int monomial_cmp_pivots_mod(
        const hi_t a,
        const hi_t b,
        const ht_t * const ht
        )
{
#if ORDER_COLUMNS
    const hd_t ha = ht->hd[a];
    const hd_t hb = ht->hd[b];
    /* first known pivots vs. tail terms */
    if (ha.idx != hb.idx) {
        return ha.idx < hb.idx ? 1 : -1;
    }
#endif
    /* columns are sorted decreasingly, hence the sign flip w.r.t.
     * monomial_cmp_mod, matching monomial_cmp_pivots_drl in order.c */
    return -res_monomial_cmp_ev(ht->ev[a], ht->ev[b], ht);
}

/* --------------------------------------------------------------------- *
 *  Entry points used by the dispatchers in io.c
 * --------------------------------------------------------------------- */

static int initial_input_cmp_mod(
        const void *a,
        const void *b,
        void *htp
        )
{
    ht_t *ht = (ht_t *)htp;

    const hm_t ha = ((hm_t **)a)[0][OFFSET];
    const hm_t hb = ((hm_t **)b)[0][OFFSET];

    return res_monomial_cmp_ev(ht->ev[ha], ht->ev[hb], ht);
}

static int initial_gens_cmp_mod(
        const void *a,
        const void *b,
        void *htp
        )
{
    ht_t *ht = (ht_t *)htp;

    const hm_t ha = **(hm_t **)a;
    const hm_t hb = **(hm_t **)b;

    /* reversed w.r.t. initial_input_cmp_mod, as in order.c */
    return -res_monomial_cmp_ev(ht->ev[ha], ht->ev[hb], ht);
}

static int spair_cmp_mod(
        const void *a,
        const void *b,
        void *htp
        )
{
    const hi_t la  = ((spair_t *)a)->lcm;
    const hi_t lb  = ((spair_t *)b)->lcm;
    const ht_t *ht = (ht_t *)htp;

    const int mc = monomial_cmp_mod(la, lb, ht);
    if (mc != 0) {
        return mc < 0 ? -1 : 1;
    }
    return 0;
}

static int hcm_cmp_pivots_mod(
        const void *a,
        const void *b,
        void *htp
        )
{
    const ht_t *ht = (ht_t *)htp;
    const hi_t ma  = ((hi_t *)a)[0];
    const hi_t mb  = ((hi_t *)b)[0];

    return monomial_cmp_pivots_mod(ma, mb, ht);
}
