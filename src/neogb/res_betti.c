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

/* Minimal Betti numbers by rank extraction, and Hilbert numerators.
 *
 * See res_internal.h for the formula.  The point of the whole construction is that
 * the minimal resolution is never built: the only thing extracted from the
 * nonminimal differential is the rank of its *scalar* part, one small
 * independent matrix over F_p per (level, degree), and those ranks are
 * enough to recover every minimal Betti number.  Nothing here ever
 * back substitutes, so the elimination below stops at row echelon form.
 *
 * The Hilbert numerator is cheaper still: it is the alternating sum of the
 * frame ranks, so it needs no field arithmetic at all beyond the Gröbner
 * basis that produced the frame.  That it also equals the alternating sum
 * of the *minimal* Betti numbers is the telescoping identity
 *
 *     sum_i (-1)^i ( rank(d_i)_d + rank(d_{i+1})_d )  =  0,
 *
 * which the resolution tests check both ways round. */

#include "res_internal.h"
#include "../msolve/streams.h"

/* --------------------------------------------------------------------- *
 *  Row echelon form of a scalar block
 *
 *  Rows are the frame elements at (lev, d), columns the frame elements at
 *  (lev-1, d), and the entry is the coefficient of the term of D_lev(row)
 *  whose ring monomial is 1.  Only the rank is wanted, so pivot rows are
 *  kept but never back substituted, and the column order is irrelevant.
 *
 *  Pivot rows are stored sparsely in one arena that is reset per block:
 *  they start as sparse as the differential and only fill in as far as the
 *  elimination actually makes them, which is never worse than the dense
 *  representation and is usually far better.
 * --------------------------------------------------------------------- */

typedef struct res_ech_t res_ech_t;
struct res_ech_t
{
    uint64_t *dns;   /* dense accumulator, one slot per column       */
    int32_t  *piv;   /* piv[j] = pivot row leading in column j, or -1 */
    uint64_t *bits;  /* nonzero or pending columns, one bit per column */
    hm_t     *heap;  /* words with pending bits, in pivot order */
    len_t     ncol;  /* slots allocated in dns and piv                */

    /* the pivot rows, appended into one arena */
    int32_t  *beg;   /* beg[r], end[r]: the arena range of pivot row r */
    int32_t  *end;
    len_t     nr;    /* pivot rows in use          */
    len_t     rsz;   /* slots allocated in beg/end */
    int32_t  *idx;   /* column indices, arena      */
    uint32_t *val;   /* coefficients, arena        */
    int64_t   ld;    /* arena slots in use         */
    int64_t   sz;    /* arena slots allocated      */
};

static void res_ech_clear(
        res_ech_t *e
        )
{
    free(e->dns);
    free(e->piv);
    free(e->bits);
    free(e->heap);
    free(e->beg);
    free(e->end);
    free(e->idx);
    free(e->val);
    memset(e, 0, sizeof(res_ech_t));
}

/* Makes room for a block of ncol columns and nrow rows.  The workspace is
 * reused across blocks, so this only ever grows. */
static int res_ech_reserve(
        res_ech_t *e,
        const len_t ncol,
        const len_t nrow
        )
{
    len_t j;

    if (ncol > e->ncol) {
        uint64_t *nd = (uint64_t *)realloc(
                e->dns, (unsigned long)ncol * sizeof(uint64_t));
        if (nd == NULL) {
            return 1;
        }
        e->dns = nd;
        int32_t *np  = (int32_t *)realloc(
                e->piv, (unsigned long)ncol * sizeof(int32_t));
        if (np == NULL) {
            return 1;
        }
        e->piv  = np;
        const size_t words = ((size_t)ncol + 63) / 64;
        free(e->bits);
        free(e->heap);
        e->bits = calloc(words, sizeof(*e->bits));
        e->heap = malloc(words * sizeof(*e->heap));
        if (e->bits == NULL || e->heap == NULL) {
            return 1;
        }
        e->ncol = ncol;
        memset(e->dns, 0, (unsigned long)ncol * sizeof(uint64_t));
    }
    if (nrow > e->rsz) {
        int32_t *nb = (int32_t *)realloc(
                e->beg, (unsigned long)nrow * sizeof(int32_t));
        if (nb == NULL) {
            return 1;
        }
        e->beg = nb;
        int32_t *ne = (int32_t *)realloc(
                e->end, (unsigned long)nrow * sizeof(int32_t));
        if (ne == NULL) {
            return 1;
        }
        e->end = ne;
        e->rsz = nrow;
    }
    for (j = 0; j < ncol; ++j) {
        e->piv[j] = -1;
    }
    e->nr = 0;
    e->ld = 0;

    return 0;
}

static int res_ech_arena_reserve(
        res_ech_t *e,
        const int64_t want
        )
{
    if (e->ld + want <= e->sz) {
        return 0;
    }
    /* beg[] and end[] index the arena with an int32_t, so that is the
     * ceiling; a single block needing two billion nonzeros is a different
     * problem from the one this file solves. */
    if (e->ld + want > (int64_t)INT32_MAX) {
        fprintf(ERRSTREAM, "A scalar block of the differential is too "
                "large to eliminate.\n");
        return 1;
    }
    int64_t nsz = e->sz > 0 ? e->sz : 1024;
    while (nsz < e->ld + want) {
        nsz *= 2;
    }
    if (nsz > (int64_t)INT32_MAX) {
        nsz = (int64_t)INT32_MAX;
    }
    int32_t *ni  = (int32_t *)realloc(
            e->idx, (unsigned long)nsz * sizeof(int32_t));
    if (ni == NULL) {
        return 1;
    }
    e->idx = ni;
    uint32_t *nv = (uint32_t *)realloc(
            e->val, (unsigned long)nsz * sizeof(uint32_t));
    if (nv == NULL) {
        return 1;
    }
    e->val = nv;
    e->sz  = nsz;

    return 0;
}

/* The rank of the scalar part of d_lev in the degree class the rows share.
 * rows lists the frame elements at (lev, that class), dpos maps a frame
 * element at level lev-1 to its position inside its own class -- which is
 * its column, since every scalar term of a row lands on a generator of the
 * same degree.  bkt is the class of every level lev-1 element, and u the
 * class of the rows, so that a term landing outside can be caught rather
 * than silently written into another column.  Returns -1 on failure. */
static int64_t res_ech_rank(
        res_ech_t *e,
        const res_diff_t * const rd,
        const len_t lev,
        const hl_t u,
        const int32_t * const rows,
        const len_t nrows,
        const int32_t * const dpos,
        const hl_t * const bkt,
        const len_t ncols
        )
{
    len_t r;
    int64_t t;
    int32_t j, jj;

    if (ncols == 0 || nrows == 0) {
        return 0;
    }
    if (res_ech_reserve(e, ncols, nrows)) {
        return -1;
    }

    const res_frame_t * const f = rd->f;
    const ht_t * const ht       = f->ht;
    const uint64_t fc           = (uint64_t)rd->fc;
    int64_t rank                = 0;

    for (r = 0; r < nrows; ++r) {
        const res_dpoly_t * const p = rd->d[lev] + rows[r];
        len_t nh = 0;

        /* scatter the scalar terms; every other term of the row has a ring
         * monomial of positive degree and contributes nothing here */
        for (t = 0; t < p->len; ++t) {
            if (ht->hd[p->mon[t]].deg != 0) {
                continue;
            }
            const int32_t q = p->pos[t];
            if (bkt[q] != u) {
                fprintf(ERRSTREAM, "A constant term of frame element "
                        "(%u,%d) sits in a different degree class than the "
                        "element itself; the input is not homogeneous.\n",
                        (unsigned)lev, rows[r]);
                return -1;
            }
            j        = dpos[q];
            e->dns[j] = p->cf[t] % fc;
            push_column_to_heap(e->heap, &nh, e->bits, j);
        }

        /* reduce against the pivots found so far */
        int32_t lead = -1;
        while (nh != 0) {
            j = (int32_t)pop_column_from_heap(e->heap, &nh, e->bits);
            const uint64_t v = e->dns[j] % fc;
            if (v == 0) {
                e->dns[j] = 0;
                continue;
            }
            if (e->piv[j] < 0) {
                lead = j;
                break;
            }
            /* The pivot is monic. Enqueue only its tail, which lies
             * strictly to the right of the column just removed. */
            const uint64_t mult = fc - v;
            const int32_t pr    = e->piv[j];
            for (jj = e->beg[pr]; jj < e->end[pr]; ++jj) {
                push_column_to_heap(e->heap, &nh, e->bits, e->idx[jj]);
                uint64_t *slot = e->dns + e->idx[jj];
                *slot += mult * (uint64_t)e->val[jj];
                if (*slot >= RES_ACC_LIMIT) {
                    *slot %= fc;
                }
            }
            e->dns[j] = 0;
        }
        if (lead < 0) {
            continue;  /* the row reduced to zero */
        }

        /* a new pivot: normalize and append it to the arena */
        const uint32_t iv = mod_p_inverse_32(
                (int64_t)(e->dns[lead] % fc), (int64_t)fc);
        e->beg[e->nr] = (int32_t)e->ld;
        e->dns[lead] = 0;
        while (nh != 0) {
            j = (int32_t)pop_column_from_heap(e->heap, &nh, e->bits);
            const uint64_t v = e->dns[j] % fc;
            e->dns[j] = 0;
            if (v == 0) {
                continue;
            }
            if (res_ech_arena_reserve(e, 1)) {
                return -1;
            }
            e->idx[e->ld] = j;
            e->val[e->ld] = (uint32_t)((v * (uint64_t)iv) % fc);
            e->ld++;
        }
        e->end[e->nr] = (int32_t)e->ld;
        e->piv[lead]  = (int32_t)e->nr;
        e->nr++;
        rank++;
    }

    return rank;
}

/* --------------------------------------------------------------------- *
 *  The Betti table
 * --------------------------------------------------------------------- */

/* Records the multidegree bucket of every frame element. For a
 * multigraded table, also stores the degree vectors in group order.
 * Returns 0 on success. */
static int res_betti_bucket(
        res_betti_t *b,
        const int multigraded
        )
{
    len_t lev, k;
    hl_t u;
    int ret = 1;

    const res_frame_t * const f = b->f;
    const res_dgrp_t * const g  = f->grp;

    res_dbkt_t *db = res_dbkt_new(g, 64);
    hl_t *perm     = NULL;

    if (db == NULL) {
        return 1;
    }

    for (lev = 0; lev < b->nlv; ++lev) {
        const res_level_t * const lv = f->lv + lev;
        for (k = 0; k < lv->ld; ++k) {
            const hl_t w = res_dbkt_insert(db,
                    res_dpool_at(lv->degs, k));
            if (w == (hl_t)-1) {
                goto cleanup;
            }
            b->bkt[lev][k] = w;
        }
    }

    b->ndeg = db->pool->ld;

    if (multigraded) {
        perm = (hl_t *)malloc(
                (size_t)(b->ndeg > 0 ? b->ndeg : 1) * sizeof(hl_t));
        if (perm == NULL || res_dbkt_sort(db, perm)) {
            goto cleanup;
        }
        for (lev = 0; lev < b->nlv; ++lev) {
            for (k = 0; k < f->lv[lev].ld; ++k) {
                b->bkt[lev][k] = perm[b->bkt[lev][k]];
            }
        }
    }

    if (b->ndeg > 0) {
        if (multigraded) {
            if (b->ndeg > SIZE_MAX / ((size_t)g->len * sizeof(int32_t))) {
                goto cleanup;
            }
            b->mdegs = (int32_t *)calloc(
                    (size_t)b->ndeg * (size_t)g->len, sizeof(int32_t));
            if (b->mdegs == NULL) {
                goto cleanup;
            }
        }
        b->mheft = (deg_t *)calloc((size_t)b->ndeg, sizeof(deg_t));
        if (b->mheft == NULL) {
            goto cleanup;
        }
        for (u = 0; u < b->ndeg; ++u) {
            const res_deg_t d = res_dbkt_at(db, u);
            if (multigraded) {
                memcpy(b->mdegs + (size_t)u * g->len, d.e,
                        (size_t)g->len * sizeof(int32_t));
            }
            b->mheft[u] = g->heft_of(g, d);
        }
    }

    ret = 0;

cleanup:
    free(perm);
    res_dbkt_free(&db);

    return ret;
}

res_betti_t *res_betti_new(
        const res_frame_t * const f,
        const len_t nlv,
        const int compute_ranks,
        const int multigraded
        )
{
    len_t i, lev, k;
    hl_t u;

    if (f == NULL || f->bad || f->grp == NULL || nlv == 0 || nlv > f->nlv) {
        return NULL;
    }

    res_betti_t *b = (res_betti_t *)calloc(1, sizeof(res_betti_t));
    if (b == NULL) {
        return NULL;
    }
    res_frame_t prefix = *f;
    prefix.nlv = nlv;
    b->f      = f;
    b->nlv    = nlv;
    b->maxdeg = res_frame_max_hdeg(&prefix);
    if (b->maxdeg < 0) {
        free(b);
        return NULL;
    }

    const size_t nd = (size_t)b->maxdeg + 1;
    if (nd > SIZE_MAX / sizeof(int32_t)
            || (size_t)b->nlv > SIZE_MAX / (nd * sizeof(int32_t))) {
        res_betti_free(&b);
        return NULL;
    }
    const size_t tab = (size_t)b->nlv * nd;

    b->frame = (int32_t *)calloc(tab, sizeof(int32_t));
    b->hilb  = (int32_t *)calloc(nd, sizeof(int32_t));
    if (b->frame == NULL || b->hilb == NULL
            || res_frame_betti(&prefix, b->frame, b->maxdeg) <= 0) {
        res_betti_free(&b);
        return NULL;
    }

    if (compute_ranks) {
        b->rank  = (int32_t *)calloc(tab, sizeof(int32_t));
        b->betti = (int32_t *)malloc(tab * sizeof(int32_t));
        if (b->rank == NULL || b->betti == NULL) {
            res_betti_free(&b);
            return NULL;
        }
        memcpy(b->betti, b->frame, tab * sizeof(int32_t));
    }

    /* The Hilbert numerator is the alternating sum of either table, and it
     * needs no field arithmetic -- see the file header. */
    for (i = 0; i < b->nlv; ++i) {
        deg_t d;
        for (d = 0; d <= b->maxdeg; ++d) {
            const int32_t c = b->frame[(size_t)i * nd + d];
            b->hilb[d] = (i & 1) ? b->hilb[d] - c : b->hilb[d] + c;
        }
    }

    if (!compute_ranks && !multigraded) {
        return b;
    }

    /* Rank extraction uses the same buckets as the multigraded table. */
    b->bkt = (hl_t **)calloc((size_t)b->nlv, sizeof(hl_t *));
    if (b->bkt == NULL) {
        goto bad;
    }
    for (lev = 0; lev < b->nlv; ++lev) {
        b->bkt[lev] = (hl_t *)calloc(
                (size_t)(f->lv[lev].ld > 0 ? f->lv[lev].ld : 1),
                sizeof(hl_t));
        if (b->bkt[lev] == NULL) {
            goto bad;
        }
    }
    if (res_betti_bucket(b, multigraded)) {
        goto bad;
    }
    if (!multigraded) {
        return b;
    }

    if (b->ndeg > SIZE_MAX / ((size_t)b->nlv * sizeof(int32_t))) {
        goto bad;
    }
    const size_t mtab = (size_t)b->nlv * (size_t)b->ndeg;

    b->mframe = (int32_t *)calloc(mtab, sizeof(int32_t));
    b->mhilb  = (int32_t *)calloc((size_t)b->ndeg, sizeof(int32_t));
    if (b->mframe == NULL || b->mhilb == NULL) {
        goto bad;
    }

    for (lev = 0; lev < b->nlv; ++lev) {
        for (k = 0; k < f->lv[lev].ld; ++k) {
            b->mframe[(size_t)lev * b->ndeg + b->bkt[lev][k]]++;
        }
    }
    for (i = 0; i < b->nlv; ++i) {
        for (u = 0; u < b->ndeg; ++u) {
            const int32_t c = b->mframe[(size_t)i * b->ndeg + u];
            b->mhilb[u] = (i & 1) ? b->mhilb[u] - c : b->mhilb[u] + c;
        }
    }

    if (compute_ranks) {
        b->mrank  = (int32_t *)calloc(mtab, sizeof(int32_t));
        b->mbetti = (int32_t *)malloc(mtab * sizeof(int32_t));
        if (b->mrank == NULL || b->mbetti == NULL) {
            goto bad;
        }
        memcpy(b->mbetti, b->mframe, mtab * sizeof(int32_t));
    }

    return b;

bad:
    res_betti_free(&b);
    return NULL;
}

void res_betti_free(
        res_betti_t **bp
        )
{
    len_t i;
    res_betti_t *b = *bp;

    if (b == NULL) {
        return;
    }
    free(b->frame);
    free(b->rank);
    free(b->betti);
    free(b->hilb);
    free(b->mdegs);
    free(b->mheft);
    free(b->mframe);
    free(b->mrank);
    free(b->mbetti);
    free(b->mhilb);
    if (b->bkt != NULL) {
        for (i = 0; i < b->nlv; ++i) {
            free(b->bkt[i]);
        }
        free(b->bkt);
    }
    free(b);
    *bp = NULL;
}

/* A squarefree quadratic initial ideal is an edge ideal. In a Schreyer
 * block the variables precede the edges. Choosing a variable leaves a
 * Koszul complex on the earlier variables, so count all such branches
 * with binomial coefficients. Choosing an edge leaves the variables,
 * the other endpoints of earlier incident edges, and the earlier edges
 * disjoint from all these variables and the chosen edge. Thus recursion
 * only visits matchings, preserving the original order on the edges. */
static int res_count_edges(
        uint64_t *edges,
        const len_t ne,
        const len_t vars,
        const len_t depth,
        const len_t stride,
        int32_t *counts
        )
{
    int64_t bin = 1;
    for (len_t j = 0; j <= vars; ++j) {
        int32_t *v = counts + (depth+j)*stride + 2*depth+j;
        if (bin > INT32_MAX - *v) {
            return 1;
        }
        *v += (int32_t)bin;
        bin = bin * (vars-j) / (j+1);
    }
    uint64_t *next = edges+ne;
    for (len_t j = 0; j < ne; ++j) {
        const uint64_t m = edges[j];
        uint64_t singles = 0;
        for (len_t i = 0; i < j; ++i) {
            if (edges[i] & m) {
                singles |= edges[i] & ~m;
            }
        }
        len_t n = 0;
        for (len_t i = 0; i < j; ++i) {
            if (!(edges[i] & (m | singles))) {
                next[n++] = edges[i];
            }
        }
        if (res_count_edges(next, n, vars+__builtin_popcountll(singles),
                    depth+1, stride, counts)) {
            return 1;
        }
    }
    return 0;
}

/* Tabulate the entire nonminimal frame without materializing it.
 * Return zero to use ordinary construction and -1 on failure. */
static int64_t res_betti_edges(
        res_betti_t **out,
        const res_frame_t *f,
        const int multigraded
        )
{
    const ht_t *ht = f->ht;
    if (f->ncomp != 1 || !f->grp->simple || f->grp->heft[0] != 1
            || ht->vwt != NULL || ht->nv > 63
            || f->nlv != 2 || !f->lv[1].ld) {
        return 0;
    }
    const len_t n = ht->nv + 1;
    const len_t ne = f->lv[1].ld;
    for (len_t i = 0; i < ne; ++i) {
        const exp_t *e = ht->ev[f->lv[1].elts[i].mono];
        if (e[DEG] != 2 || __builtin_popcountll(variable_mask(e, ht)) != 2) {
            return 0;
        }
    }

    int64_t total = -1;
    uint64_t *edges = malloc((size_t)ne*(n/2+1) * sizeof(*edges));
    int32_t *counts = calloc(n*n, sizeof(*counts));
    res_betti_t *b = calloc(1, sizeof(*b));
    if (edges == NULL || counts == NULL || b == NULL) {
        goto cleanup;
    }
    for (len_t i = 0; i < ne; ++i) {
        edges[i] = variable_mask(ht->ev[f->lv[1].elts[i].mono], ht);
    }
    if (res_count_edges(edges, ne, 0, 0, n, counts)) {
        fprintf(ERRSTREAM, "A frame rank exceeds int32_t.\n");
        goto cleanup;
    }

    b->f = f;
    int32_t seen[64] = {0};
    for (len_t i = 0; i < n; ++i) {
        for (len_t d = 0; d < n; ++d) {
            if (counts[i*n+d]) {
                b->nlv = i+1;
                seen[d] = 1;
            }
        }
    }
    for (len_t d = 0; d < n; ++d) {
        if (seen[d]) {
            b->maxdeg = d;
            ++b->ndeg;
        }
    }
    const len_t nd = b->maxdeg+1;
    b->frame = malloc(b->nlv*nd * sizeof(*b->frame));
    b->hilb = malloc(nd * sizeof(*b->hilb));
    if (b->frame == NULL || b->hilb == NULL) {
        goto cleanup;
    }
    if (multigraded) {
        b->mframe = malloc(b->nlv*b->ndeg * sizeof(*b->mframe));
        b->mheft = malloc(b->ndeg * sizeof(*b->mheft));
        b->mdegs = malloc(b->ndeg * sizeof(*b->mdegs));
        b->mhilb = malloc(b->ndeg * sizeof(*b->mhilb));
        if (!b->mframe || !b->mheft || !b->mdegs || !b->mhilb) {
            goto cleanup;
        }
    }
    total = 0;
    len_t u = 0;
    for (len_t d = 0; d < nd; ++d) {
        int64_t v = 0;
        for (len_t i = 0; i < b->nlv; ++i) {
            const int32_t c = counts[i*n+d];
            b->frame[i*nd+d] = c;
            if (multigraded && seen[d]) {
                b->mframe[i*b->ndeg+u] = c;
            }
            v += (i & 1) ? -c : c;
            total += c;
        }
        if (v < INT32_MIN || v > INT32_MAX) {
            fprintf(ERRSTREAM, "A Hilbert numerator coefficient exceeds int32_t.\n");
            total = -1;
            goto cleanup;
        }
        b->hilb[d] = v;
        if (multigraded && seen[d]) {
            b->mheft[u] = b->mdegs[u] = d;
            b->mhilb[u++] = v;
        }
    }
    *out = b;
    b = NULL;

cleanup:
    res_betti_free(&b);
    free(counts);
    free(edges);
    return total;
}

/* For an ideal generated by r forms, a Hilbert numerator that factors
 * as a product of r factors (1 - t^d) proves height r. The forms are
 * then a regular sequence and the Koszul complex gives the Betti table.
 * The degrees are forced: at the first mismatch in the partial product,
 * the excess coefficient counts the missing factors of that degree.
 * Only try this on a complete frame with a single grading. */
static int res_betti_koszul(
        res_betti_t *b
        )
{
    const len_t r = b->f->ngens;
    if (b->f->ncomp != 1 || !b->f->grp->simple || r == 0
            || r > b->f->ht->nv || r >= b->nlv || b->hilb[0] != 1) {
        return 0;
    }

    const size_t nd = (size_t)b->maxdeg + 1;
    const size_t bytes = b->nlv * nd * sizeof(int32_t);
    memset(b->betti, 0, bytes);
    b->betti[0] = 1;
    len_t n = 0;
    size_t top = 0;
    for (size_t d = 1; d < nd; ++d) {
        int64_t count = -(int64_t)b->hilb[d];
        for (len_t i = 1; i <= n; ++i) {
            const int32_t v = b->betti[i * nd + d];
            count += (i & 1) ? -v : v;
        }
        if (count < 0 || count > r - n || (size_t)count > (nd - 1 - top) / d) {
            goto fallback;
        }
        while (count-- > 0) {
            /* Multiply the bigraded Betti polynomial by 1 + s t^d. */
            for (len_t i = ++n; i > 0; --i) {
                for (size_t j = 0; j <= top; ++j) {
                    const size_t k = i * nd + j + d;
                    const int32_t v = b->betti[(i-1) * nd + j];
                    if (v > b->frame[k] - b->betti[k]) {
                        goto fallback;
                    }
                    b->betti[k] += v;
                }
            }
            top += d;
        }
    }
    if (n != r) {
        goto fallback;
    }
    if (b->mbetti != NULL) {
        for (len_t i = 0; i < b->nlv; ++i) {
            for (hl_t u = 0; u < b->ndeg; ++u) {
                b->mbetti[i * b->ndeg + u] = b->betti[i * nd + b->mheft[u]];
            }
        }
    }
    return 1;

fallback:
    memcpy(b->betti, b->frame, bytes);
    return 0;
}

int res_betti_has_scalar_blocks(
        const res_betti_t * const b
        )
{
    if (b->nlv < 2) {
        return 0;
    }

    /* A scalar term preserves the entire degree. Record the last level
     * plus one for each bucket, so unseen buckets start at zero. */
    len_t *last = (len_t *)calloc((size_t)b->ndeg, sizeof(len_t));
    if (last == NULL) {
        return 1;
    }
    for (len_t lev = 0; lev < b->nlv; ++lev) {
        for (len_t k = 0; k < b->f->lv[lev].ld; ++k) {
            const hl_t u = b->bkt[lev][k];
            if (lev > 0 && last[u] == lev) {
                free(last);
                return 1;
            }
            last[u] = lev + 1;
        }
    }
    free(last);
    return 0;
}

int res_betti_minimalize(
        res_betti_t *b,
        const res_diff_t * const rd
        )
{
    len_t i, k, lev;
    deg_t d;
    int ret = 1;

    if (b == NULL || b->bad || b->rank == NULL || rd == NULL || rd->bad) {
        return 1;
    }
    if (rd->thru < b->nlv - 1) {
        return 1;
    }
    if (rd->f != b->f) {
        fprintf(ERRSTREAM, "The differential belongs to a different frame "
                "than the Betti table.\n");
        return 1;
    }

    const res_frame_t * const f = b->f;
    const len_t nlv             = b->nlv;
    const deg_t maxd            = b->maxdeg;
    const size_t nd             = (size_t)maxd + 1;
    const size_t ndg            = (size_t)b->ndeg;

    /* Per level: the elements listed by bucket, the offsets of each bucket
     * inside that list, and the position of each element inside its own
     * bucket.  One counting sort per level serves every block.
     *
     * Blocking by *multidegree* rather than by heft degree is a strict
     * improvement, not a compromise.  The differential is multihomogeneous,
     * so its scalar part is block diagonal with respect to multidegree: the
     * finer blocks are exactly the diagonal blocks of the coarser ones,
     * their ranks add up to the same heft indexed answer, and eliminating
     * them separately is cheaper.  Under the standard grading the two
     * blockings are the same and nothing changes. */
    int32_t **ord = (int32_t **)calloc((unsigned long)nlv, sizeof(int32_t *));
    int32_t **bof = (int32_t **)calloc((unsigned long)nlv, sizeof(int32_t *));
    int32_t **dps = (int32_t **)calloc((unsigned long)nlv, sizeof(int32_t *));
    res_ech_t ech;
    hl_t u;

    memset(&ech, 0, sizeof(res_ech_t));

    if (ord == NULL || bof == NULL || dps == NULL || b->bkt == NULL) {
        goto cleanup;
    }
    for (lev = 0; lev < nlv; ++lev) {
        const res_level_t * const lv = f->lv + lev;
        const hl_t * const bk        = b->bkt[lev];

        ord[lev] = (int32_t *)malloc(
                (unsigned long)(lv->ld > 0 ? lv->ld : 1) * sizeof(int32_t));
        dps[lev] = (int32_t *)malloc(
                (unsigned long)(lv->ld > 0 ? lv->ld : 1) * sizeof(int32_t));
        bof[lev] = (int32_t *)calloc(ndg + 2, sizeof(int32_t));
        if (ord[lev] == NULL || bof[lev] == NULL || dps[lev] == NULL) {
            goto cleanup;
        }
        for (k = 0; k < lv->ld; ++k) {
            bof[lev][bk[k] + 1]++;
        }
        for (u = 0; u < (hl_t)ndg; ++u) {
            bof[lev][u+1] += bof[lev][u];
        }
        {
            int32_t *ctr = (int32_t *)calloc(ndg + 2, sizeof(int32_t));
            if (ctr == NULL) {
                goto cleanup;
            }
            for (k = 0; k < lv->ld; ++k) {
                const hl_t w = bk[k];
                ord[lev][bof[lev][w] + ctr[w]] = (int32_t)k;
                dps[lev][k] = ctr[w];
                ctr[w]++;
            }
            free(ctr);
        }
    }

    /* Reset the accumulated ranks in case the table is being reused. */
    memset(b->rank, 0, (size_t)nlv * nd * sizeof(int32_t));
    if (b->mrank != NULL) {
        memset(b->mrank, 0, (size_t)nlv * ndg * sizeof(int32_t));
    }

    /* The blocks are mutually independent: (lev, u) reads d_lev and
     * nothing else.  This is the loop a device backend replaces. */
    for (lev = 1; lev < nlv; ++lev) {
        for (u = 0; u < (hl_t)ndg; ++u) {
            const int32_t rb = bof[lev][u];
            const int32_t nr = bof[lev][u+1] - rb;
            const int32_t nc = bof[lev-1][u+1] - bof[lev-1][u];
            if (nr <= 0 || nc <= 0) {
                continue;
            }
            const int64_t rk = res_ech_rank(&ech, rd, lev, u,
                    ord[lev] + rb, (len_t)nr, dps[lev-1], b->bkt[lev-1],
                    (len_t)nc);
            if (rk < 0) {
                goto cleanup;
            }
            if (b->mrank != NULL) {
                b->mrank[(size_t)lev * ndg + u] = (int32_t)rk;
            }
            b->rank[(size_t)lev * nd + b->mheft[u]] += (int32_t)rk;
        }
    }

    /* beta_{i,a} = frame_{i,a} - rank(d_i)_a - rank(d_{i+1})_a, in both
     * indexings; the heft one is the sum of the multigraded one over each
     * fibre, which is why the two agree entry for entry. */
    const hl_t mndeg = b->mrank != NULL ? b->ndeg : 0;
    for (i = 0; i < nlv; ++i) {
        for (u = 0; u < mndeg; ++u) {
            const int32_t up = (i + 1 < nlv)
                ? b->mrank[(size_t)(i+1)*ndg + u] : 0;
            const int32_t v  = b->mframe[(size_t)i*ndg + u]
                - b->mrank[(size_t)i*ndg + u] - up;
            if (v < 0) {
                fprintf(ERRSTREAM, "A minimal Betti number is negative at "
                        "level %u in multidegree bucket %u; the rank "
                        "corrections do not fit inside the frame.\n",
                        (unsigned)i, (unsigned)u);
                goto cleanup;
            }
            b->mbetti[(size_t)i*ndg + u] = v;
        }
        for (d = 0; d <= maxd; ++d) {
            const int32_t up = (i + 1 < nlv) ? b->rank[(size_t)(i+1)*nd + d] : 0;
            const int32_t v  = b->frame[(size_t)i*nd + d]
                - b->rank[(size_t)i*nd + d] - up;
            if (v < 0) {
                fprintf(ERRSTREAM, "A minimal Betti number is negative at "
                        "level %u degree %d; the rank corrections do not "
                        "fit inside the frame.\n", (unsigned)i, d);
                goto cleanup;
            }
            b->betti[(size_t)i*nd + d] = v;
        }
    }

    ret = 0;

cleanup:
    if (ord != NULL) {
        for (i = 0; i < nlv; ++i) {
            free(ord[i]);
        }
        free(ord);
    }
    if (bof != NULL) {
        for (i = 0; i < nlv; ++i) {
            free(bof[i]);
        }
        free(bof);
    }
    if (dps != NULL) {
        for (i = 0; i < nlv; ++i) {
            free(dps[i]);
        }
        free(dps);
    }
    res_ech_clear(&ech);
    b->bad = ret;

    return ret;
}

/* --------------------------------------------------------------------- *
 *  Invariants read straight off the table
 * --------------------------------------------------------------------- */

int32_t res_betti_pdim(
        const res_betti_t * const b
        )
{
    len_t i;
    deg_t d;
    int32_t p = -1;

    if (b == NULL || b->bad) {
        return -1;
    }
    const int32_t *table = b->betti != NULL ? b->betti : b->frame;
    for (i = 0; i < b->nlv; ++i) {
        for (d = 0; d <= b->maxdeg; ++d) {
            if (table[(size_t)i * (b->maxdeg + 1) + d] != 0) {
                p = (int32_t)i;
                break;
            }
        }
    }
    return p;
}

int32_t res_betti_reg(
        const res_betti_t * const b
        )
{
    len_t i;
    deg_t d;
    int32_t r = -1;
    int seen  = 0;

    if (b == NULL || b->bad) {
        return -1;
    }
    const int32_t *table = b->betti != NULL ? b->betti : b->frame;
    for (i = 0; i < b->nlv; ++i) {
        for (d = 0; d <= b->maxdeg; ++d) {
            if (table[(size_t)i * (b->maxdeg + 1) + d] != 0) {
                const int32_t s = d - (int32_t)i;
                if (!seen || s > r) {
                    r    = s;
                    seen = 1;
                }
            }
        }
    }
    return seen ? r : -1;
}

int res_hilbert_invariants(
        const int32_t * const num,
        const len_t len,
        const len_t nv,
        int32_t *dim,
        int64_t *degree
        )
{
    len_t i;
    len_t c   = 0;
    int64_t s = 0;
    int allzero;

    if (num == NULL || len == 0) {
        return 1;
    }

    int64_t *k = (int64_t *)malloc((unsigned long)len * sizeof(int64_t));
    if (k == NULL) {
        return 1;
    }
    allzero = 1;
    for (i = 0; i < len; ++i) {
        k[i] = num[i];
        s   += k[i];
        if (k[i] != 0) {
            allzero = 0;
        }
    }

    /* The zero module: the numerator is identically zero and there is no
     * order of vanishing to read off. */
    if (allzero) {
        free(k);
        if (dim != NULL) {
            *dim = -1;
        }
        if (degree != NULL) {
            *degree = 0;
        }
        return 0;
    }

    /* K(t) = (1-t)^c * G(t) with G(1) != 0, so dim M = nv - c and the
     * degree of M is G(1).  Dividing by (1-t) is the running sum, and it
     * is exact exactly when K(1) = 0.  The order of vanishing cannot
     * exceed the number of variables: the Hilbert series K/(1-t)^nv of a
     * nonzero module has a pole of order dim M >= 0. */
    while (s == 0) {
        if (c >= nv) {
            fprintf(ERRSTREAM, "The Hilbert numerator vanishes to order "
                    "past the number of variables; the resolution it came "
                    "from cannot have been complete.\n");
            free(k);
            return 1;
        }
        for (i = 1; i < len; ++i) {
            k[i] += k[i-1];
        }
        k[len-1] = 0;  /* this slot held K(1), which is what let us divide */
        s = 0;
        for (i = 0; i < len; ++i) {
            s += k[i];
        }
        c++;
    }

    free(k);
    if (dim != NULL) {
        *dim = (int32_t)nv - (int32_t)c;
    }
    if (degree != NULL) {
        *degree = s;
    }

    return 0;
}
