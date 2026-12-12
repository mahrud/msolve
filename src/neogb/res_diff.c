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

/* The nonminimal differential of a Schreyer resolution.
 *
 * See res_internal.h for what is being computed and why the reduction always
 * reaches zero.  This file is where the field arithmetic finally happens:
 * one Macaulay matrix per (level, degree), with no S-pairs, no pair
 * selection and no criteria -- the frame already decided every row, and
 * every matrix shape is known before a single coefficient is touched.
 *
 * Each pivot records a multiple of a generator of F_{i-1}. Reducing
 * the corresponding column in F_{i-2} gives its coefficient in the
 * differential. Record the nonzero multiples in Schreyer order as the
 * reduction visits them. */

#include "res_internal.h"
#include "../msolve/streams.h"

/* --------------------------------------------------------------------- *
 *  The module order the reduction runs in
 *
 *  A monomial of F_j is a pair (w, q) with w a ring monomial and q an
 *  index into level j.  It stands for the module monomial
 *
 *      w * total(q)  e_{root(q)}   of R^ncomp,
 *
 *  and the order on F_j is the one the strategy's base order on R^ncomp
 *  induces on those, with the index q breaking ties -- larger index
 *  larger, which is Schreyer's tie break.  That is the whole content of
 *  RES_LIFT_SCHREYER: level 0 is literally the base order (total(q) is 1
 *  and root(q) is the component) and every level above carries the order
 *  the one below induces, so the tower is consistent by construction.
 *  Schreyer's theorem needs exactly that consistency.
 *
 *  Both bases are here rather than one, because which is better is an
 *  empirical question and the frames they produce differ by a factor.
 *  The dispatch is on f->strat, constant for a whole computation, so the
 *  branches predict perfectly and the comparison still inlines into the
 *  sorts that call it -- which is why this is a switch and not the
 *  function-pointer vtable io.c uses for the ring orders.
 * --------------------------------------------------------------------- */

/* the component of R^ncomp, in the direction the strategy asks for */
static inline int res_diff_cmp_root(
        const int32_t ra,
        const int32_t rb,
        const int32_t pos
        )
{
    if (ra == rb) {
        return 0;
    }
    if (pos == RES_POS_UP) {
        return ra > rb ? 1 : -1;
    }
    return ra < rb ? 1 : -1;
}

/* The lifted monomials as *module* monomials, ignoring their components:
 * degree first, with the component's degree shift added back, then the
 * ring order's tie break.
 *
 * The shift is what the frame's own table cannot supply.  ev[DEG] of a
 * module monomial includes the shift of its component (res_module.c), and
 * that is the degree the Gröbner basis was compared by; the frame keeps
 * its monomials in a plain ring table, whose ev[DEG] is the ring degree
 * alone.  Level 0 stored the shift as the heft degree of each generator,
 * so it is read back from there. */
static inline int res_diff_cmp_lift(
        const hm_t la,
        const int32_t ra,
        const hm_t lb,
        const int32_t rb,
        const res_frame_t * const f
        )
{
    const ht_t * const ht  = f->ht;
    const exp_t * const ea = ht->ev[la];
    const exp_t * const eb = ht->ev[lb];

    /* block grevlex, which for a single block is the ordinary degree
     * reverse lexicographic order; the component shift goes into the
     * first block's degree, the same slot it occupies on the module
     * table the basis was computed on */
    return cmp_blocks_shifted(ea, eb, ht,
            (deg_t)f->lv[0].elts[ra-1].hdeg,
            (deg_t)f->lv[0].elts[rb-1].hdeg);
}

static inline int res_diff_cmp_mon(
        const hm_t la,
        const int32_t ra,
        const int32_t pa,
        const hm_t lb,
        const int32_t rb,
        const int32_t pb,
        const res_frame_t * const f
        )
{
    int c;

    if (f->strat.base == RES_MORD_TOP) {
        c = res_diff_cmp_lift(la, ra, lb, rb, f);
        if (c != 0) {
            return c;
        }
        c = res_diff_cmp_root(ra, rb, f->strat.pos);
        if (c != 0) {
            return c;
        }
    } else { /* RES_MORD_POT */
        c = res_diff_cmp_root(ra, rb, f->strat.pos);
        if (c != 0) {
            return c;
        }
        /* Same component, so the two shifts are equal and cancel: the
         * plain ring comparison on the frame's own table already is the
         * module one, and it is the cheaper of the two. */
        c = monomial_cmp(la, lb, f->ht);
        if (c != 0) {
            return c > 0 ? 1 : -1;
        }
    }

    if (pa != pb) {
        return pa > pb ? 1 : -1; /* Schreyer's tie break */
    }

    return 0;
}

/* --------------------------------------------------------------------- *
 *  Columns
 *
 *  One entry per monomial of F_{i-2} seen while building a block, found
 *  again by open addressing on (mon, pos).  lift and root are cached
 *  because the sort below touches them O(log n) times each.
 * --------------------------------------------------------------------- */

typedef struct res_col_t res_col_t;
struct res_col_t
{
    hm_t    mon;
    hm_t    lift;
    int32_t pos;
    int32_t root;
    int32_t piv;   /* reducer whose lead term this is, -1 if none */
};

typedef struct res_cmap_t res_cmap_t;
struct res_cmap_t
{
    res_col_t *col;
    int32_t    ld;
    int32_t    sz;
    int32_t   *map;   /* column index + 1, 0 marks an empty slot */
    int32_t    msz;   /* a power of two                          */
    uint32_t   msk;
    int        lift;  /* compute lift and root; off for d o d = 0,
                       * which only ever needs to tell monomials apart */
};

static inline uint32_t res_cmap_hash(
        const hm_t mon,
        const int32_t pos
        )
{
    return (uint32_t)mon * 2654435761u + (uint32_t)pos * 2246822519u;
}

static void res_cmap_clear(
        res_cmap_t *m
        )
{
    free(m->col);
    free(m->map);
    memset(m, 0, sizeof(res_cmap_t));
}

static int res_cmap_init(
        res_cmap_t *m,
        const int lift
        )
{
    memset(m, 0, sizeof(res_cmap_t));
    m->lift = lift;
    m->sz   = 256;
    m->msz  = 1024;
    m->msk  = (uint32_t)m->msz - 1;
    m->col  = (res_col_t *)malloc((unsigned long)m->sz * sizeof(res_col_t));
    m->map  = (int32_t *)calloc((unsigned long)m->msz, sizeof(int32_t));
    if (m->col == NULL || m->map == NULL) {
        res_cmap_clear(m);
        return 1;
    }
    return 0;
}

static int res_cmap_rehash(
        res_cmap_t *m
        )
{
    int32_t i;

    const int32_t nsz = 2 * m->msz;
    int32_t *nm = (int32_t *)calloc((unsigned long)nsz, sizeof(int32_t));
    if (nm == NULL) {
        return 1;
    }
    const uint32_t msk = (uint32_t)nsz - 1;
    for (i = 0; i < m->ld; ++i) {
        uint32_t k = res_cmap_hash(m->col[i].mon, m->col[i].pos) & msk;
        while (nm[k] != 0) {
            k = (k + 1) & msk;
        }
        nm[k] = i + 1;
    }
    free(m->map);
    m->map = nm;
    m->msz = nsz;
    m->msk = msk;

    return 0;
}

/* Returns the column index of (mon, pos), creating it if it is new, or -1
 * on failure.  *isnew, when not NULL, reports whether it was created. */
static int32_t res_cmap_get(
        res_cmap_t *m,
        const res_frame_t * const f,
        const len_t lev,
        const hm_t mon,
        const int32_t pos,
        int *isnew
        )
{
    if (isnew != NULL) {
        *isnew = 0;
    }

    uint32_t k = res_cmap_hash(mon, pos) & m->msk;
    while (m->map[k] != 0) {
        const int32_t c = m->map[k] - 1;
        if (m->col[c].mon == mon && m->col[c].pos == pos) {
            return c;
        }
        k = (k + 1) & m->msk;
    }

    if (m->ld == m->sz) {
        const int32_t nsz = 2 * m->sz;
        res_col_t *nc = (res_col_t *)realloc(
                m->col, (unsigned long)nsz * sizeof(res_col_t));
        if (nc == NULL) {
            return -1;
        }
        m->col = nc;
        m->sz  = nsz;
    }

    res_col_t *c = m->col + m->ld;
    c->mon  = mon;
    c->pos  = pos;
    c->piv  = -1;
    c->lift = 0;
    c->root = 0;
    if (m->lift) {
        ht_t *ht = f->ht;
        res_frame_ht_reserve(ht, 2);
        c->lift = res_frame_mul(ht, mon, f->lv[lev].elts[pos].total);
        if (c->lift == 0) {
            fprintf(ERRSTREAM, "A lifted monomial of the differential "
                    "exceeds the 16-bit exponent limit.\n");
            return -1;
        }
        c->root = f->lv[lev].elts[pos].root;
    }

    m->map[k] = m->ld + 1;
    m->ld++;

    if (isnew != NULL) {
        *isnew = 1;
    }
    if (2 * m->ld >= m->msz && res_cmap_rehash(m)) {
        return -1;
    }

    return m->ld - 1;
}

/* --------------------------------------------------------------------- *
 *  Growable flat row storage
 *
 *  Rows are appended whole and never revisited, so a pair of flat arrays
 *  with one offset per row is all the structure needed.
 * --------------------------------------------------------------------- */

typedef struct res_rows_t res_rows_t;
struct res_rows_t
{
    int32_t  *col;
    uint32_t *cf;
    int64_t  *off;   /* off[r] .. off[r+1] is row r; off[0] == 0 */
    int64_t   nt;
    int64_t   tsz;
    len_t     ld;
    len_t     sz;
};

static void res_rows_clear(
        res_rows_t *r
        )
{
    free(r->col);
    free(r->cf);
    free(r->off);
    memset(r, 0, sizeof(res_rows_t));
}

static int res_rows_init(
        res_rows_t *r
        )
{
    memset(r, 0, sizeof(res_rows_t));
    r->sz  = 64;
    r->tsz = 1024;
    r->col = (int32_t *)malloc((unsigned long)r->tsz * sizeof(int32_t));
    r->cf  = (uint32_t *)malloc((unsigned long)r->tsz * sizeof(uint32_t));
    r->off = (int64_t *)malloc(((unsigned long)r->sz + 1) * sizeof(int64_t));
    if (r->col == NULL || r->cf == NULL || r->off == NULL) {
        res_rows_clear(r);
        return 1;
    }
    r->off[0] = 0;

    return 0;
}

static int res_rows_reserve(
        res_rows_t *r,
        const int64_t n
        )
{
    if (r->nt + n <= r->tsz) {
        return 0;
    }
    int64_t nsz = r->tsz;
    while (r->nt + n > nsz) {
        nsz = 2 * nsz;
    }
    int32_t *nc = (int32_t *)realloc(
            r->col, (unsigned long)nsz * sizeof(int32_t));
    if (nc == NULL) {
        return 1;
    }
    r->col = nc;
    uint32_t *nf = (uint32_t *)realloc(
            r->cf, (unsigned long)nsz * sizeof(uint32_t));
    if (nf == NULL) {
        return 1;
    }
    r->cf  = nf;
    r->tsz = nsz;

    return 0;
}

/* Closes the row started at off[ld]; every term must already be in. */
static int res_rows_close(
        res_rows_t *r
        )
{
    if (r->ld == r->sz) {
        const len_t nsz = 2 * r->sz;
        int64_t *no = (int64_t *)realloc(
                r->off, ((unsigned long)nsz + 1) * sizeof(int64_t));
        if (no == NULL) {
            return 1;
        }
        r->off = no;
        r->sz  = nsz;
    }
    r->ld++;
    r->off[r->ld] = r->nt;

    return 0;
}

/* --------------------------------------------------------------------- *
 *  Construction and teardown
 * --------------------------------------------------------------------- */

static void res_dpoly_clear(
        res_dpoly_t *p
        )
{
    free(p->mon);
    free(p->pos);
    free(p->cf);
    p->mon = NULL;
    p->pos = NULL;
    p->cf  = NULL;
    p->len = 0;
}

static int res_dpoly_alloc(
        res_dpoly_t *p,
        const len_t len
        )
{
    /* Normally this runs on a calloc'd slot and clearing is a no-op.  It
     * is not one when a level is computed a second time, which is what
     * happens after res_diff_compute_thru is abandoned part way through
     * -- an interrupt in the caller -- and then asked for again: blocks
     * below rd->thru are untouched and correct, and everything above it
     * is recomputed over the top of a partial answer. */
    res_dpoly_clear(p);

    p->len = len;
    p->mon = (hm_t *)malloc((unsigned long)(len > 0 ? len : 1) * sizeof(hm_t));
    p->pos = (int32_t *)malloc(
            (unsigned long)(len > 0 ? len : 1) * sizeof(int32_t));
    p->cf  = (uint32_t *)malloc(
            (unsigned long)(len > 0 ? len : 1) * sizeof(uint32_t));
    if (p->mon == NULL || p->pos == NULL || p->cf == NULL) {
        res_dpoly_clear(p);
        return 1;
    }
    return 0;
}

res_diff_t *res_diff_new(
        res_frame_t *f,
        const uint32_t fc
        )
{
    len_t i;

    if (f == NULL || f->bad || f->nlv < 2 || fc == 0) {
        return NULL;
    }
    if (f->gbmap == NULL) {
        fprintf(ERRSTREAM, "The frame carries no Gröbner basis map.\n");
        return NULL;
    }

    res_diff_t *rd = (res_diff_t *)calloc(1, sizeof(res_diff_t));
    if (rd == NULL) {
        return NULL;
    }
    rd->f   = f;
    rd->fc  = fc;
    rd->nlv = f->nlv;
    rd->d   = (res_dpoly_t **)calloc(
            (unsigned long)f->nlv, sizeof(res_dpoly_t *));
    if (rd->d == NULL) {
        free(rd);
        return NULL;
    }
    for (i = 1; i < f->nlv; ++i) {
        rd->d[i] = (res_dpoly_t *)calloc(
                (unsigned long)(f->lv[i].ld > 0 ? f->lv[i].ld : 1),
                sizeof(res_dpoly_t));
        if (rd->d[i] == NULL) {
            res_diff_free(&rd);
            return NULL;
        }
    }

    return rd;
}

void res_diff_free(
        res_diff_t **dp
        )
{
    len_t i, k;
    res_diff_t *rd = *dp;

    if (rd == NULL) {
        return;
    }
    if (rd->d != NULL) {
        for (i = 1; i < rd->nlv; ++i) {
            if (rd->d[i] == NULL) {
                continue;
            }
            for (k = 0; k < rd->f->lv[i].ld; ++k) {
                res_dpoly_clear(rd->d[i] + k);
            }
            free(rd->d[i]);
        }
        free(rd->d);
    }
    free(rd);
    *dp = NULL;
}

/* --------------------------------------------------------------------- *
 *  Level 1: the Gröbner basis itself
 *
 *  The basis lives in the module hash table, whose monomials carry a
 *  component slot and a degree that already includes the component's
 *  shift.  The frame's table is a plain ring table, so each term is split
 *  into a ring monomial there and a level 0 index, and re-degreed.
 * --------------------------------------------------------------------- */

typedef struct res_term_t res_term_t;
struct res_term_t
{
    hm_t     mon;
    hm_t     lift;
    int32_t  pos;
    int32_t  root;
    uint32_t cf;
};

/* descending, so the lead term comes first */
static int res_diff_cmp_term(
        const void *a,
        const void *b,
        void *ctxp
        )
{
    const res_frame_t * const f = ctxp;
    const res_term_t * const x = (const res_term_t *)a;
    const res_term_t * const y = (const res_term_t *)b;

    return -res_diff_cmp_mon(x->lift, x->root, x->pos,
            y->lift, y->root, y->pos, f);
}

int res_diff_init(
        res_diff_t *rd,
        const bs_t * const gb,
        const ht_t * const bht,
        const md_t * const md
        )
{
    len_t i, j, k;
    int ret = 1;

    if (rd == NULL || gb == NULL || bht == NULL || md == NULL) {
        return 1;
    }

    res_frame_t *f = rd->f;
    ht_t *ht       = f->ht;
    const len_t nv = ht->nv;
    const uint32_t fc = rd->fc;

    rd->nthrds = md->nthrds > 1 ? (len_t)md->nthrds : 1;

    if (bht->mord != RES_MORD_POT && bht->mord != RES_MORD_TOP) {
        fprintf(ERRSTREAM, "The differential runs in the Schreyer order "
                "induced by the module order the Gr\u00f6bner basis was "
                "computed in, so that order has to be one res_diff_cmp_mon "
                "implements: position over term or term over position.\n");
        return 1;
    }

    exp_t *e = (exp_t *)calloc((unsigned long)ht->evl, sizeof(exp_t));
    res_term_t *tm = NULL;
    len_t tsz = 0;

    if (e == NULL) {
        goto cleanup;
    }

    for (k = 0; k < f->lv[1].ld; ++k) {
        const bl_t bi   = (bl_t)f->gbmap[k];
        const hm_t *hm  = gb->hm[bi];
        if (hm == NULL) {
            fprintf(ERRSTREAM, "A frame generator points at the zero "
                    "element of the Gröbner basis.\n");
            goto cleanup;
        }
        const len_t len = hm[LENGTH];

        if (len > tsz) {
            res_term_t *nt = (res_term_t *)realloc(
                    tm, (unsigned long)len * sizeof(res_term_t));
            if (nt == NULL) {
                goto cleanup;
            }
            tm  = nt;
            tsz = len;
        }

        /* the coefficients msolve stored, widened to 32 bits */
        for (j = 0; j < len; ++j) {
            switch (md->ff_bits) {
                case 8:
                    tm[j].cf = (uint32_t)gb->cf_8[hm[COEFFS]][j];
                    break;
                case 16:
                    tm[j].cf = (uint32_t)gb->cf_16[hm[COEFFS]][j];
                    break;
                case 32:
                    tm[j].cf = (uint32_t)gb->cf_32[hm[COEFFS]][j];
                    break;
                default:
                    fprintf(ERRSTREAM, "Unsupported coefficient width %d in "
                            "a module basis.\n", md->ff_bits);
                    goto cleanup;
            }
        }

        res_frame_ht_reserve(ht, (hl_t)len + 1);
        for (j = 0; j < len; ++j) {
            const exp_t * const be = bht->ev[hm[OFFSET+j]];
            for (i = 1; i <= nv; ++i) {
                e[i] = be[i];
            }
            e[0] = (exp_t)res_frame_hdeg(ht, e);
            const int32_t c = (int32_t)be[bht->cpos];
            if (c < 1 || c > (int32_t)f->ncomp) {
                fprintf(ERRSTREAM, "A basis term has component %d, outside "
                        "the ambient free module.\n", c);
                goto cleanup;
            }
            tm[j].mon  = insert_in_hash_table(e, ht);
            tm[j].pos  = c - 1;
            tm[j].lift = tm[j].mon;  /* total() is 1 at level 0 */
            tm[j].root = c;
        }

        sort_r(tm, (unsigned long)len, sizeof(res_term_t),
                res_diff_cmp_term, rd->f);

        if (tm[0].mon != f->lv[1].elts[k].mono
                || tm[0].pos != f->lv[1].elts[k].up) {
            fprintf(ERRSTREAM, "Gröbner basis element %u does not lead with "
                    "the frame's monomial.\n", (unsigned)k);
            goto cleanup;
        }

        /* make it monic: the reduction below subtracts multiples of these
         * rows assuming a unit lead coefficient, and the frame assumes the
         * lead coefficient of every column of the differential is one */
        if (tm[0].cf != 1) {
            const uint32_t inv =
                (uint32_t)mod_p_inverse_32((int64_t)tm[0].cf, (int64_t)fc);
            for (j = 0; j < len; ++j) {
                tm[j].cf = (uint32_t)(
                        ((uint64_t)tm[j].cf * (uint64_t)inv) % (uint64_t)fc);
            }
        }

        res_dpoly_t *p = rd->d[1] + k;
        if (res_dpoly_alloc(p, len)) {
            goto cleanup;
        }
        for (j = 0; j < len; ++j) {
            p->mon[j] = tm[j].mon;
            p->pos[j] = tm[j].pos;
            p->cf[j]  = tm[j].cf;
        }
    }

    ret = 0;
    rd->thru = 1;

cleanup:
    free(e);
    free(tm);
    rd->bad = ret;

    return ret;
}

/* --------------------------------------------------------------------- *
 *  One block: level lev, degree deg
 * --------------------------------------------------------------------- */

typedef struct res_cctx_t res_cctx_t;
struct res_cctx_t
{
    const res_col_t   *col;
    const res_frame_t *f;
};

/* descending, so column 0 carries the largest monomial */
static int res_diff_cmp_col(
        const void *a,
        const void *b,
        void *ctxp
        )
{
    const res_cctx_t *ctx = (const res_cctx_t *)ctxp;
    const res_col_t * const x = ctx->col + ((const int32_t *)a)[0];
    const res_col_t * const y = ctx->col + ((const int32_t *)b)[0];

    return -res_diff_cmp_mon(x->lift, x->root, x->pos,
            y->lift, y->root, y->pos, ctx->f);
}

static int res_diff_cmp_key(
        const void *a,
        const void *b,
        void *ctx
        )
{
    const uint64_t * const key = ctx;
    const uint64_t x = key[*(const int32_t *)a];
    const uint64_t y = key[*(const int32_t *)b];
    return (x < y) - (x > y);
}

/* In rank one every lift in a homogeneous block has the same degree.
 * Read from the high bit, e[nv] zeros and a one, then e[nv-1] zeros
 * and a one, etc., compare in grevlex order. The degree determines
 * e[1]. Leave the low bits for the Schreyer tie break. */
static int res_diff_sort(
        int32_t *ord,
        const res_cmap_t *cm,
        const res_frame_t *f,
        const len_t tgt
        )
{
    const ht_t * const ht = f->ht;
    if (!cm->lift) {
        uint64_t *key = malloc((size_t)cm->ld * sizeof(*key));
        if (key == NULL) {
            return 1;
        }
        for (int32_t c = 0; c < cm->ld; ++c) {
            const res_col_t *col = cm->col + c;
            const exp_t *e = ht->ev[col->mon];
            const exp_t *a = ht->ev[f->lv[tgt].elts[col->pos].total];
            uint64_t x = 0;
            for (len_t j = 2; j <= ht->nv; ++j) {
                x = ((x >> 1) | (UINT64_C(1) << 63)) >> (e[j]+a[j]);
            }
            key[c] = x | col->pos;
        }
        sort_r(ord, cm->ld, sizeof(*ord), res_diff_cmp_key, key);
        free(key);
        return 0;
    }
    res_cctx_t ctx = {cm->col, f};
    sort_r(ord, cm->ld, sizeof(*ord), res_diff_cmp_col, &ctx);
    return 0;
}

/* Smallest indexed level mid element sitting over parent and whose own
 * monomial divides w; -1 if there is none.
 *
 * Smallest is not an optimization, it is the correctness condition: the
 * lead term of a column of the differential is only m_k e_{up(k)} if the
 * leading monomial is reduced by something of index below up(k), and the
 * frame guarantees such a reducer exists.  Level mid is stored with up
 * ascending, so the candidates are one contiguous run and index order is
 * scan order. */
static inline int32_t res_diff_reducer(
        const res_frame_t * const f,
        const len_t mid,
        const len_t * const pfirst,
        const len_t * const pcount,
        const int32_t parent,
        const hm_t w
        )
{
    len_t i;

    const res_felt_t * const el = f->lv[mid].elts;
    const len_t b = pfirst[parent];
    const len_t n = pcount[parent];

    for (i = 0; i < n; ++i) {
        if (check_monomial_division(w, el[b+i].mono, f->ht)) {
            return (int32_t)(b + i);
        }
    }

    return -1;
}

/* The dividend is in the image of the preceding differential. Terms
 * outside its initial module must cancel and can never request another
 * reducer. For squarefree leading monomials we can recognize them on
 * the two factors, before multiplying or interning the product. */
static int res_diff_multiple(
        res_rows_t *r,
        res_cmap_t *cm,
        const res_frame_t *f,
        const len_t mid,
        const len_t *pfirst,
        const len_t *pcount,
        const uint64_t *lead,
        const hm_t a,
        const res_dpoly_t *p,
        const len_t start
        )
{
    ht_t *ht = f->ht;
    const uint64_t am = lead != NULL ? variable_mask(ht->ev[a], ht) : 0;
    if (p->len == 0 || res_rows_reserve(r, p->len - start)) {
        return 1;
    }
    for (len_t t = start; t < p->len; ++t) {
        const int32_t par = p->pos[t];
        const len_t count = pcount[par];
        if (!count) {
            continue;
        }
        if (lead != NULL) {
            const uint64_t missing = ~(am | ht->bvm[p->mon[t]]);
            const uint64_t *q = lead + pfirst[par];
            len_t j = 0;
            while (j < count && (q[j] & missing)) {
                ++j;
            }
            if (j == count) {
                continue;
            }
        }
        res_frame_ht_reserve(ht, 2);
        const hm_t w = res_frame_mul(ht, a, p->mon[t]);
        if (w == 0) {
            fprintf(ERRSTREAM, "A monomial of the differential exceeds "
                    "the 16-bit exponent limit.\n");
            return 1;
        }
        const int32_t c = res_cmap_get(cm, f, mid-1, w, par, NULL);
        if (c < 0) {
            return 1;
        }
        r->col[r->nt] = c;
        r->cf[r->nt] = p->cf[t];
        ++r->nt;
    }
    return res_rows_close(r);
}

/* Small blocks share one workspace to avoid per-thread setup costs. */
#define RES_DIFF_PAR_THRESHOLD 8

/* All degree and weight blocks of a level reduce against the same
 * leading monomials. Cache their supports once for the whole level. */
static uint64_t *res_diff_leads(
        const res_frame_t *f,
        const len_t mid
        )
{
    ht_t *ht = f->ht;
    const res_level_t *lv = f->lv + mid;
    if (mid < 2 || ht->evl > 64 || ht->vwt != NULL || lv->ld == 0) {
        return NULL;
    }
    uint64_t *lead = malloc((size_t)lv->ld * sizeof(*lead));
    if (lead != NULL) {
        update_boolean_masks(ht);
        for (len_t i = 0; i < lv->ld; ++i) {
            const hm_t a = lv->elts[i].mono;
            lead[i] = ht->bvm[a];
            if (__builtin_popcountll(lead[i]) != ht->ev[a][DEG]) {
                free(lead);
                return NULL;
            }
        }
    }
    return lead;
}

static int res_diff_block(
        res_diff_t *rd,
        const len_t lev,
        const int32_t * const rows,
        const len_t nrows,
        const len_t * const pfirst,
        const len_t * const pcount,
        const uint64_t *lead
        )
{
    len_t i;
    int32_t c;
    int64_t t;
    int ret = 1;

    res_frame_t *f    = rd->f;
    ht_t *ht          = f->ht;
    const uint32_t fc = rd->fc;
    const len_t mid   = lev - 1;
    const len_t tgt   = lev - 2;

    res_cmap_t cm;
    res_rows_t src, red;
    memset(&cm, 0, sizeof(cm));
    memset(&src, 0, sizeof(src));
    memset(&red, 0, sizeof(red));

    exp_t *e       = NULL;
    int32_t *rq    = NULL;   /* level mid index of each reducer      */
    hm_t *ru       = NULL;   /* multiplier monomial of each reducer  */
    len_t rsz      = 0;
    int32_t *ord   = NULL;
    int32_t *rank  = NULL;
    int32_t *piv   = NULL;
    uint64_t *dns  = NULL;
    uint64_t *active = NULL;
    hm_t *heap = NULL;
    res_term_t *tm = NULL;

    e = (exp_t *)calloc((unsigned long)ht->evl, sizeof(exp_t));
    /* The packed key can be formed from the two factors. In that
     * case the lifted products need never enter the hash table. */
    const unsigned bits = 32 - __builtin_clz(f->lv[tgt].ld | 1u);
    const int packed = f->ncomp == 1 && ht->nbl == 1
        && (uint64_t)ht->nv + f->lv[lev].elts[rows[0]].hdeg + bits <= 64;
    if (e == NULL || res_cmap_init(&cm, !packed)
            || res_rows_init(&src) || res_rows_init(&red)) {
        goto cleanup;
    }

    /* --- the rows: v_k = m_k * D_{lev-1}(up(k)) --------------------- */

    for (i = 0; i < nrows; ++i) {
        const res_felt_t * const el = f->lv[lev].elts + rows[i];
        const res_dpoly_t * const p = rd->d[mid] + el->up;

        if (res_diff_multiple(&src, &cm, f, mid, pfirst, pcount, lead,
                    el->mono, p, 0)) {
            goto cleanup;
        }
    }

    /* --- symbolic preprocessing -------------------------------------
     *
     * New columns are appended, so walking the column array forwards is
     * the work queue; nothing is ever revisited. */

    for (c = 0; c < cm.ld; ++c) {
        const hm_t w      = cm.col[c].mon;
        const int32_t par = cm.col[c].pos;
        const int32_t q   =
            res_diff_reducer(f, mid, pfirst, pcount, par, w);
        if (q < 0) {
            continue; /* no reducer; the entry has to cancel by itself */
        }

        if (red.ld == rsz) {
            const len_t nsz = rsz > 0 ? 2 * rsz : 64;
            int32_t *nq = (int32_t *)realloc(
                    rq, (unsigned long)nsz * sizeof(int32_t));
            if (nq == NULL) {
                goto cleanup;
            }
            rq = nq;
            hm_t *nu = (hm_t *)realloc(
                    ru, (unsigned long)nsz * sizeof(hm_t));
            if (nu == NULL) {
                goto cleanup;
            }
            ru  = nu;
            rsz = nsz;
        }

        res_frame_ht_reserve(ht, 2);
        const hm_t u = res_frame_colon(ht, e, w, f->lv[mid].elts[q].mono);
        rq[red.ld] = q;
        ru[red.ld] = u;
        cm.col[c].piv = (int32_t)red.ld;

        const res_dpoly_t * const p = rd->d[mid] + q;
        /* The leading term of u*p is the column that requested it.
         * Check p against the frame and store only the tail. */
        if (p->len == 0 || p->cf[0] != 1 || p->pos[0] != par
                || p->mon[0] != f->lv[mid].elts[q].mono) {
            fprintf(ERRSTREAM, "Invalid leading term in a differential reducer.\n");
            goto cleanup;
        }
        if (res_diff_multiple(&red, &cm, f, mid, pfirst, pcount, lead,
                    u, p, 1)) {
            goto cleanup;
        }
    }

    /* --- order the columns ------------------------------------------ */

    const int32_t ncols = cm.ld;

    /* Rows are independent once rank/piv/red are fixed, so they can run on
     * separate threads -- but dns and tm are read-write per row, so each
     * thread needs its own slab of them.  Small blocks stay serial: below
     * RES_DIFF_PAR_THRESHOLD rows the setup is not worth it. */
#ifdef _OPENMP
    const len_t bnthrds =
        nrows >= RES_DIFF_PAR_THRESHOLD ? rd->nthrds : 1;
#else
    const len_t bnthrds = 1;
#endif

    ord  = (int32_t *)malloc((unsigned long)ncols * sizeof(int32_t));
    rank = (int32_t *)malloc((unsigned long)ncols * sizeof(int32_t));
    piv  = (int32_t *)malloc((unsigned long)ncols * sizeof(int32_t));
    dns  = (uint64_t *)calloc((size_t)ncols * bnthrds, sizeof(uint64_t));
    /* For short reducers, tracking touched columns in a bitset costs
     * less than scanning the entire block for each source row. */
    const size_t words = ((size_t)ncols + 63) / 64;
    const int sparse = ncols > 256 && (red.nt <= 15 * (int64_t)red.ld
            || ncols > 32768);
    if (sparse) {
        active = calloc(words * bnthrds, sizeof(*active));
        heap = malloc(words * bnthrds * sizeof(*heap));
    }
    if (ord == NULL || rank == NULL || piv == NULL || dns == NULL
            || (sparse && (active == NULL || heap == NULL))) {
        goto cleanup;
    }

    for (c = 0; c < ncols; ++c) {
        ord[c] = c;
    }
    if (res_diff_sort(ord, &cm, f, tgt)) {
        goto cleanup;
    }
    for (c = 0; c < ncols; ++c) {
        rank[ord[c]] = c;
        piv[c] = cm.col[ord[c]].piv;
    }

    /* Map columns to dense-vector slots once for all rows in this block. */
    for (t = 0; t < src.nt; ++t) {
        src.col[t] = rank[src.col[t]];
    }
    for (t = 0; t < red.nt; ++t) {
        red.col[t] = rank[red.col[t]];
    }

    /* --- reduce ------------------------------------------------------ */

    tm = (res_term_t *)malloc(
            (unsigned long)(red.ld + 1) * (unsigned long)bnthrds
            * sizeof(res_term_t));
    if (tm == NULL) {
        goto cleanup;
    }

    /* Report a failure from any row after all workers leave the region. */
    int err = 0;

#ifdef _OPENMP
#pragma omp parallel for num_threads(bnthrds) private(i) schedule(dynamic) reduction(|:err)
#endif
    for (i = 0; i < nrows; ++i) {
        const int32_t tid = omp_get_thread_num();
        uint64_t   * const dnsl  = dns  + (size_t)tid * (size_t)ncols;
        res_term_t * const tml   = tm
            + (size_t)tid * (size_t)(red.ld + 1);

        const res_felt_t * const el = f->lv[lev].elts + rows[i];
        int32_t c;
        int64_t t;
        len_t k;
        int rowerr = 0;

        uint64_t * const bits = sparse ? active + tid * words : NULL;
        hm_t * const queue = sparse ? heap + tid * words : NULL;
        len_t nh = 0;
        len_t nt = 1;
        tml[0].mon  = el->mono;
        tml[0].pos  = el->up;
        tml[0].cf   = 1;

        for (t = src.off[i]; t < src.off[i+1]; ++t) {
            const int32_t j = src.col[t];
            dnsl[j] = src.cf[t];
            if (sparse) {
                push_column_to_heap(queue, &nh, bits, j);
            }
        }

        for (c = 0; c < ncols && !rowerr; ++c) {
            if (sparse) {
                if (nh == 0) {
                    break;
                }
                c = (int32_t)pop_column_from_heap(queue, &nh, bits);
            }
            if (dnsl[c] == 0) {
                continue;
            }
            const uint64_t v = dnsl[c] % (uint64_t)fc;  /* one division per
                                                          * column, not per
                                                          * term            */
            if (v == 0) {
                dnsl[c] = 0;
                continue;
            }
            const int32_t r = piv[c];
            if (r < 0) {
                fprintf(ERRSTREAM, "The differential of frame element "
                        "(%u,%u) does not reduce to zero: a monomial has no "
                        "reducer.\n", (unsigned)lev, (unsigned)rows[i]);
                rowerr = 1;
                continue;
            }
            /* The reducer and the column it cancels have the same lift.
             * Ties between columns are broken by their parent index, and
             * the frame lists reducers in parent order. Thus the nonzero
             * multipliers already arrive in descending Schreyer order. */
            tml[nt].mon  = ru[r];
            tml[nt].pos  = rq[r];
            tml[nt].cf   = fc - (uint32_t)v;
            nt++;
            dnsl[c] = 0;
            /* At most ncols < 2^31 contributions per slot. With 16-bit
             * factors their sum fits in uint64_t without corrections. */
            if (!sparse && fc <= 65536) {
                for (t = red.off[r]; t < red.off[r+1]; ++t) {
                    dnsl[red.col[t]] += v * (uint64_t)(fc - red.cf[t]);
                }
                continue;
            }
            for (t = red.off[r]; t < red.off[r+1]; ++t) {
                const int32_t j = red.col[t];
                if (sparse) {
                    push_column_to_heap(queue, &nh, bits, j);
                }
                uint64_t * const slot = dnsl + j;
                *slot += v * (uint64_t)(fc - red.cf[t]);
                if (*slot >= RES_ACC_LIMIT) {
                    *slot %= (uint64_t)fc;
                }
            }
        }
        if (rowerr) {
            memset(dnsl, 0, (size_t)ncols * sizeof(uint64_t));
            if (sparse) {
                memset(bits, 0, words * sizeof(*bits));
            }
            err = 1;
            continue;
        }

        /* The first reducer has the same lift as the source, so the
         * Schreyer tie break requires its index to be smaller. */
        if (nt < 2 || tml[1].pos >= el->up) {
            fprintf(ERRSTREAM, "The differential of frame element (%u,%u) "
                    "does not lead with the frame's monomial; the reducer "
                    "selection is wrong.\n",
                    (unsigned)lev, (unsigned)rows[i]);
            err = 1;
            continue;
        }

        res_dpoly_t *p = rd->d[lev] + rows[i];
        if (res_dpoly_alloc(p, nt)) {
            err = 1;
            continue;
        }
        for (k = 0; k < nt; ++k) {
            p->mon[k] = tml[k].mon;
            p->pos[k] = tml[k].pos;
            p->cf[k]  = tml[k].cf;
        }
    }

    if (err) {
        goto cleanup;
    }

    ret = 0;

cleanup:
    free(e);
    free(rq);
    free(ru);
    free(ord);
    free(rank);
    free(piv);
    free(active);
    free(heap);
    free(dns);
    free(tm);
    res_cmap_clear(&cm);
    res_rows_clear(&src);
    res_rows_clear(&red);

    return ret;
}

/* --------------------------------------------------------------------- *
 *  The driver
 * --------------------------------------------------------------------- */

int res_diff_compute(
        res_diff_t *rd
        )
{
    if (rd == NULL || rd->bad) {
        return 1;
    }

    return res_diff_compute_thru(rd, rd->nlv - 1);
}

/* In a rank-only computation the low bits of needed select a weight
 * batch, and the high bit marks columns needed for scalar elimination. */
enum {
    RES_DIFF_BATCH_BITS = 6,
    RES_DIFF_BATCHES = 1 << RES_DIFF_BATCH_BITS,
    RES_DIFF_KEEP = 128
};

/* Only one-shot queries may discard degree blocks and intermediate
 * columns. A live handle keeps a complete, reusable prefix. */
static int res_diff_compute_prefix(
        res_diff_t *rd,
        const len_t maxlev,
        const int ranks_only,
        uint8_t *const *needed
        )
{
    len_t i, k, lev, lo, hi;
    uint64_t *lead = NULL;
    deg_t d;
    int ret = 1;

    if (rd == NULL || rd->bad) {
        return 1;
    }

    res_frame_t *f   = rd->f;
    const len_t nlv  = f->nlv;

    /* Level 1 is res_diff_init's, so thru is at least 1 by the time this
     * can run; anything at or below what is already filled in is a no-op,
     * which is what makes repeated calls cheap. */
    lo = rd->thru + 1 > 2 ? rd->thru + 1 : 2;
    hi = maxlev < nlv - 1 ? maxlev : nlv - 1;
    if (hi < lo) {
        return 0;
    }
    res_frame_t prefix = *f;
    prefix.nlv = hi + 1;
    const deg_t maxd = res_frame_max_hdeg(&prefix);

    /* per level: the elements bucketed by degree, and the level below it
     * bucketed by parent.  Both are counting sorts over data the frame
     * already stores in the right order, done once rather than once per
     * block. */
    int32_t **bkt = (int32_t **)calloc((unsigned long)nlv, sizeof(int32_t *));
    int32_t **bof = (int32_t **)calloc((unsigned long)nlv, sizeof(int32_t *));
    len_t **pfst  = (len_t **)calloc((unsigned long)nlv, sizeof(len_t *));
    len_t **pcnt  = (len_t **)calloc((unsigned long)nlv, sizeof(len_t *));

    if (bkt == NULL || bof == NULL || pfst == NULL || pcnt == NULL) {
        goto cleanup;
    }

    for (lev = lo; lev <= hi; ++lev) {
        const res_level_t * const lv = f->lv + lev;

        bkt[lev] = (int32_t *)malloc(
                (unsigned long)(lv->ld > 0 ? lv->ld : 1) * sizeof(int32_t));
        bof[lev] = (int32_t *)calloc(
                (unsigned long)maxd + 2, sizeof(int32_t));
        if (bkt[lev] == NULL || bof[lev] == NULL) {
            goto cleanup;
        }
        for (k = 0; k < lv->ld; ++k) {
            const deg_t dd = lv->elts[k].hdeg;
            if (dd < 0 || dd > maxd) {
                fprintf(ERRSTREAM, "Frame element (%u,%u) has degree %d, "
                        "outside the frame's own range.\n",
                        (unsigned)lev, (unsigned)k, dd);
                goto cleanup;
            }
            bof[lev][dd + 1]++;
        }
        for (d = 0; d <= maxd; ++d) {
            bof[lev][d+1] += bof[lev][d];
        }
        {
            int32_t *ctr = (int32_t *)calloc(
                    (unsigned long)maxd + 2, sizeof(int32_t));
            if (ctr == NULL) {
                goto cleanup;
            }
            for (k = 0; k < lv->ld; ++k) {
                const deg_t dd = lv->elts[k].hdeg;
                bkt[lev][bof[lev][dd] + ctr[dd]] = (int32_t)k;
                ctr[dd]++;
            }
            free(ctr);
        }

        /* level lev-1 grouped by its parent at level lev-2 */
        const res_level_t * const ml = f->lv + lev - 1;
        const len_t np = f->lv[lev-2].ld;
        pfst[lev] = (len_t *)calloc(
                (unsigned long)(np > 0 ? np : 1), sizeof(len_t));
        pcnt[lev] = (len_t *)calloc(
                (unsigned long)(np > 0 ? np : 1), sizeof(len_t));
        if (pfst[lev] == NULL || pcnt[lev] == NULL) {
            goto cleanup;
        }
        for (k = 0; k < ml->ld; ++k) {
            const int32_t up = ml->elts[k].up;
            if (up < 0 || up >= (int32_t)np) {
                fprintf(ERRSTREAM, "Frame element (%u,%u) has an out of "
                        "range parent.\n", (unsigned)(lev-1), (unsigned)k);
                goto cleanup;
            }
            if (pcnt[lev][up] == 0) {
                pfst[lev][up] = k;
            }
            pcnt[lev][up]++;
        }
    }

    /* Each level depends only on the previous one. Finish it before
     * advancing so that all blocks can share the same reducer masks. */
    for (lev = lo; lev <= hi; ++lev) {
        if (f->lv[lev].ld >= 32) {
            lead = res_diff_leads(f, lev-1);
        }
        for (d = 0; d <= maxd; ++d) {
            const int32_t b = bof[lev][d];
            int32_t n = bof[lev][d+1] - b;
            if (needed != NULL) {
                int32_t kept = 0;
                for (int32_t j = 0; j < n; ++j) {
                    const int32_t r = bkt[lev][b+j];
                    if (needed[lev][r]) {
                        bkt[lev][b+kept++] = r;
                    }
                }
                n = kept;
            }
            if (n <= 0) {
                continue;
            }
            /* For a one-shot rank query the last level is used only
             * for its scalar part. A degree missing from the target
             * cannot contribute a scalar. */
            if (ranks_only && lev == hi && lev > lo
                    && bof[lev-1][d] == bof[lev-1][d+1]) {
                continue;
            }
            /* When the selected rows carry a finer grading, different
             * classes share no columns. Combine small classes and bound
             * the working set of the large sparse blocks. */
            int32_t *rows = bkt[lev] + b;
            if (!needed || n < 4096) {
                if (res_diff_block(rd, lev, rows, n, pfst[lev], pcnt[lev], lead)) {
                    goto cleanup;
                }
                continue;
            }
            int32_t off[RES_DIFF_BATCHES+1] = {0};
            for (int32_t j = 0; j < n; ++j) {
                ++off[needed[lev][rows[j]] & ~RES_DIFF_KEEP];
            }
            for (int j = 1; j <= RES_DIFF_BATCHES; ++j) {
                off[j] += off[j-1];
            }
            int32_t *order = malloc((size_t)n * sizeof(*order));
            if (order == NULL) {
                goto cleanup;
            }
            for (int32_t j = 0; j < n; ++j) {
                const int id = needed[lev][rows[j]] & ~RES_DIFF_KEEP;
                order[off[id-1]++] = rows[j];
            }
            int32_t start = 0;
            for (int j = 0; j < RES_DIFF_BATCHES; ++j) {
                const int32_t count = off[j] - start;
                if (count && (count >= 1024 || j+1 == RES_DIFF_BATCHES)) {
                    if (res_diff_block(rd, lev, order + start, count,
                                pfst[lev], pcnt[lev], lead)) {
                        free(order);
                        goto cleanup;
                    }
                    start = off[j];
                }
            }
            free(order);
        }
        free(lead);
        lead = NULL;
        if (needed != NULL && lev > lo) {
            /* Intermediate reducers have no further use after this level.
             * Keep only columns in the requested scalar rank blocks. */
            for (k = 0; k < f->lv[lev-1].ld; ++k) {
                if (needed[lev-1][k] && !(needed[lev-1][k] & RES_DIFF_KEEP)) {
                    res_dpoly_clear(rd->d[lev-1] + k);
                }
            }
        }
    }

    ret = 0;
    if (needed == NULL) {
        rd->thru = hi;
    }

cleanup:
    free(lead);
    if (bkt != NULL) {
        for (i = 0; i < nlv; ++i) {
            free(bkt[i]);
        }
        free(bkt);
    }
    if (bof != NULL) {
        for (i = 0; i < nlv; ++i) {
            free(bof[i]);
        }
        free(bof);
    }
    if (pfst != NULL) {
        for (i = 0; i < nlv; ++i) {
            free(pfst[i]);
        }
        free(pfst);
    }
    if (pcnt != NULL) {
        for (i = 0; i < nlv; ++i) {
            free(pcnt[i]);
        }
        free(pcnt);
    }
    if (ret) {
        /* Discard a partial extension so the previous prefix remains
         * usable, including on a later retry. */
        for (lev = lo; lev <= hi; ++lev) {
            for (k = 0; k < f->lv[lev].ld; ++k) {
                res_dpoly_clear(rd->d[lev] + k);
            }
        }
    }

    return ret;
}

int res_diff_compute_thru(
        res_diff_t *rd,
        const len_t maxlev
        )
{
    return res_diff_compute_prefix(rd, maxlev, 0, NULL);
}

/* --------------------------------------------------------------------- *
 *  d o d = 0
 *
 *  The one check that needs nothing but the answer itself: expand
 *  D_{i-1}(D_i(k)) term by term into a hash map keyed on the monomials of
 *  F_{i-2} and require every coefficient to vanish.  Everything else --
 *  the frame, Schreyer's theorem, the reducer selection -- only enters
 *  through the result being wrong if any of it is.
 *
 *  It is also a polynomial multiplication per column, which on a real
 *  input costs several times the resolution itself -- measured at six
 *  times on six generic cubics in six variables -- so unlike
 *  res_frame_verify it does not run on every computation.  The cheap
 *  half, the lead term of every column against the frame, always does.
 * --------------------------------------------------------------------- */

/* Cancellation retains the frame indices but may change leading terms
 * or leave empty columns. Products can still be checked in place. */
static int res_diff_verify_thru(
        const res_diff_t * const rd,
        const len_t maxlev,
        const int deep,
        const int check_frame
        )
{
    len_t lev, k;
    int64_t s, t;
    int bad = 0;

    if (rd == NULL || rd->bad) {
        return 1;
    }

    res_frame_t *f    = rd->f;
    ht_t *ht          = f->ht;
    const uint32_t fc = rd->fc;

    res_cmap_t cm;
    uint64_t *ac = NULL;
    int32_t acsz = 0;

    if (res_cmap_init(&cm, 0)) {
        return 1;
    }

    /* only what has actually been filled in: a level past thru is empty by
     * construction, not wrong, and every one of its columns would be
     * reported as a violation */
    for (lev = 1; lev <= rd->thru && lev <= maxlev && bad <= 8; ++lev) {
        for (k = 0; k < f->lv[lev].ld && bad <= 8; ++k) {
            const res_dpoly_t * const p = rd->d[lev] + k;

            if (p->len == 0) {
                if (!check_frame) {
                    continue;
                }
                fprintf(ERRSTREAM, "The differential of frame element "
                        "(%u,%u) is empty.\n", (unsigned)lev, (unsigned)k);
                bad++;
                continue;
            }
            if (check_frame && (p->cf[0] != 1
                        || p->mon[0] != f->lv[lev].elts[k].mono
                        || p->pos[0] != f->lv[lev].elts[k].up)) {
                fprintf(ERRSTREAM, "The differential of frame element "
                        "(%u,%u) does not lead with the frame's monomial.\n",
                        (unsigned)lev, (unsigned)k);
                bad++;
            }
            if (lev == 1 || !deep) {
                continue;
            }

            /* expand D_{lev-1}(D_lev(k)) */
            cm.ld = 0;
            memset(cm.map, 0, (unsigned long)cm.msz * sizeof(int32_t));

            int fail = 0;
            for (t = 0; t < p->len; ++t) {
                const res_dpoly_t * const q = rd->d[lev-1] + p->pos[t];
                for (s = 0; s < q->len; ++s) {
                    res_frame_ht_reserve(ht, 2);
                    const hm_t w = res_frame_mul(ht, p->mon[t], q->mon[s]);
                    if (w == 0) {
                        fail = 1;
                        break;
                    }
                    const int32_t c = res_cmap_get(
                            &cm, f, lev-2, w, q->pos[s], NULL);
                    if (c < 0) {
                        fail = 1;
                        break;
                    }
                    if (c >= acsz) {
                        const int32_t nsz = c + 64;
                        uint64_t *na = (uint64_t *)realloc(
                                ac, (unsigned long)nsz * sizeof(uint64_t));
                        if (na == NULL) {
                            fail = 1;
                            break;
                        }
                        memset(na + acsz, 0,
                                (unsigned long)(nsz - acsz) * sizeof(uint64_t));
                        ac   = na;
                        acsz = nsz;
                    }
                    ac[c] = (ac[c] + (uint64_t)p->cf[t] * (uint64_t)q->cf[s])
                        % (uint64_t)fc;
                }
                if (fail) {
                    break;
                }
            }
            int32_t c;
            if (fail) {
                bad++;
            } else {
                for (c = 0; c < cm.ld; ++c) {
                    if (ac[c] != 0) {
                        fprintf(ERRSTREAM, "d o d is not zero on frame "
                                "element (%u,%u).\n",
                                (unsigned)lev, (unsigned)k);
                        bad++;
                        break;
                    }
                }
            }
            /* the accumulator is reused, so clear exactly what was used */
            if (ac != NULL && cm.ld > 0) {
                memset(ac, 0, (unsigned long)cm.ld * sizeof(uint64_t));
            }
        }
    }

    free(ac);
    res_cmap_clear(&cm);

    return bad;
}

int res_diff_verify(
        const res_diff_t * const rd,
        const int deep
        )
{
    return res_diff_verify_thru(rd, rd != NULL ? rd->thru : 0, deep, 1);
}
