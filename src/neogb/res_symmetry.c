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

/* Betti numbers for an ideal with the symmetries of Plücker coordinates.
 *
 * Try the k-subsets of [n] as variable labels. Each label gives a torus
 * weight, and adjacent transpositions permute the variables up to sign.
 * Check both actions on the actual reduced basis over the input field.
 * The test only needs invariance, not a characterization of the ideal.
 * In particular no characteristic-zero rank formula is used. */

typedef struct {
    len_t n, bits;
    uint64_t unit, high;
    uint64_t var[64];
} res_action_t;

static int res_action_test(
        res_action_t *a,
        const res_diff_t *rd,
        const len_t k,
        const len_t n,
        const int reverse
        )
{
    const res_frame_t *f = rd->f;
    ht_t *ht = f->ht;
    const len_t nv = ht->nv;
    const uint32_t fc = rd->fc;
    const len_t ng = f->lv[1].ld;
    const res_dpoly_t *g = rd->d[1];
    uint32_t label[64], inv[2048];
    uint32_t pivot[64 * 64] = {0};
    a->n = n;
    a->bits = 64 / n;
    a->unit = 0;
    for (len_t j = 0; j < n; ++j) {
        a->unit |= UINT64_C(1) << (a->bits * j);
    }
    a->high = a->unit << (a->bits-1);
    len_t v = 0;
    for (uint32_t x = 0; x < (1u << n); ++x) {
        if ((len_t)__builtin_popcount(x) != k) {
            continue;
        }
        const len_t i = reverse ? nv-1-v : v;
        label[i] = x;
        inv[x] = i;
        a->var[i] = 0;
        for (len_t j = 0; j < n; ++j) {
            a->var[i] |= (uint64_t)((x >> j) & 1) << (a->bits * j);
        }
        ++v;
    }

    /* A squarefree quadratic is specified by the two bits of its
     * support. The frame table numbers the variables from one. */
    update_boolean_masks(ht);
    for (len_t i = 0; i < ng; ++i) {
        uint64_t wt = 0;
        const res_dpoly_t *p = g + i;
        if (!p->len || p->cf[0] != 1) {
            return 0;
        }
        for (len_t t = 0; t < p->len; ++t) {
            const hm_t m = p->mon[t];
            const uint64_t b = ht->bvm[m] >> 1;
            if (ht->ev[m][DEG] != 2 || __builtin_popcountll(b) != 2) {
                return 0;
            }
            const len_t x = __builtin_ctzll(b), y = 63 - __builtin_clzll(b);
            if (t == 0) {
                pivot[x*nv + y] = i + 1;
                wt = a->var[x] + a->var[y];
            } else if (a->var[x] + a->var[y] != wt) {
                return 0;
            }
        }
    }

    /* A transposed quadric belongs to the ideal iff subtracting the
     * basis rows at its pivot monomials leaves zero. The sign changes
     * on a variable precisely when its label contains both indices. */
    for (len_t j = 0; j + 1 < n; ++j) {
        const uint32_t pair = 3u << j;
        len_t perm[64], neg[64];
        for (len_t i = 0; i < nv; ++i) {
            const uint32_t b = label[i] & pair;
            neg[i] = b == pair;
            perm[i] = (b && b != pair) ? inv[label[i] ^ pair] : i;
        }
        for (len_t i = 0; i < ng; ++i) {
            uint32_t row[64 * 64] = {0};
            for (len_t t = 0; t < g[i].len; ++t) {
                const uint64_t b = ht->bvm[g[i].mon[t]] >> 1;
                const len_t x = __builtin_ctzll(b), y = 63 - __builtin_clzll(b);
                const len_t u = perm[x], v = perm[y];
                const len_t h = u < v ? u*nv+v : v*nv+u;
                const uint32_t c = neg[x] == neg[y] ? g[i].cf[t] : fc - g[i].cf[t];
                row[h] = (row[h] + c) % fc;
                if (!pivot[h]) {
                    continue;
                }
                const res_dpoly_t *q = g + pivot[h]-1;
                for (len_t l = 0; l < q->len; ++l) {
                    const uint64_t w = ht->bvm[q->mon[l]] >> 1;
                    const len_t z = __builtin_ctzll(w)*nv + 63 - __builtin_clzll(w);
                    row[z] = (row[z] + (uint64_t)(fc-c) * q->cf[l]) % fc;
                }
            }
            for (len_t h = 0; h < nv*nv; ++h) {
                if (row[h]) {
                    return 0;
                }
            }
        }
    }
    return 1;
}

static int res_action_find(
        res_action_t *a,
        const res_diff_t *rd,
        const deg_t maxdeg
        )
{
    const res_frame_t *f = rd->f;
    const len_t nv = f->ht->nv;
    if (f->ncomp != 1 || !f->grp->simple || !f->lv[1].ld || f->ht->vwt != NULL
            || nv < 6 || nv > 63 || f->lv[1].elts[0].hdeg != 2) {
        return 0;
    }
    /* One guard bit per coordinate allows componentwise subtraction. */
    for (len_t n = 4; n <= 11; ++n) {
        if (maxdeg >= (1 << (64/n - 1))) {
            continue;
        }
        len_t bin = n;
        for (len_t k = 2; 2*k <= n; ++k) {
            bin = bin * (n-k+1) / k;
            if (bin == nv && (res_action_test(a, rd, k, n, 0)
                        || res_action_test(a, rd, k, n, 1))) {
                return 1;
            }
        }
    }
    return 0;
}

/* Certify self-duality, without assuming that a symmetric numerator
 * implies it. If the frame length is the codimension the quotient is
 * Cohen-Macaulay. Check it is a domain on the chart x_0 != 0 below.
 * Its canonical module is then torsion free of rank one. A symmetric
 * h-vector gives it the Hilbert series of a shift of the ring, so any
 * nonzero element of its lowest degree generates it. */
static int res_betti_self_dual(
        const res_betti_t *bt,
        const res_diff_t *rd
        )
{
    const res_frame_t *f = rd->f;
    const ht_t *ht = f->ht;
    const len_t ng = f->lv[1].ld;
    const res_dpoly_t *g = rd->d[1];
    const int32_t codim = bt->nlv - 1;
    const deg_t d = bt->maxdeg;
    int32_t dim;
    if (!res_frame_is_complete(f) || res_hilbert_invariants(bt->hilb,
                d+1, ht->nv, &dim, NULL) || dim != (int32_t)ht->nv - codim) {
        return 0;
    }
    for (deg_t j = 0; j <= d; ++j) {
        const int64_t v = bt->hilb[j];
        if (bt->hilb[d-j] != ((codim & 1) ? -v : v)) {
            return 0;
        }
    }

    /* x_0 divides no initial generator, so localization injects. Use
     * the relations x_0*x_j = ... to solve for each dependent variable.
     * The remaining dim variables generate the localization together
     * with 1/x_0. Dimension forces them to be algebraically independent. */
    const uint64_t x = 2;
    uint64_t dep = 0;
    for (len_t i = 0; i < ng; ++i) {
        if (ht->bvm[g[i].mon[0]] & x) {
            return 0;
        }
        for (len_t t = 1; t < g[i].len; ++t) {
            const uint64_t w = ht->bvm[g[i].mon[t]];
            if (w & x) {
                dep |= w ^ x;
            }
        }
    }
    if (__builtin_popcountll(dep) != codim) {
        return 0;
    }
    while (dep) {
        const uint64_t prev = dep;
        for (len_t i = 0; i < ng; ++i) {
            uint64_t unknown = 0;
            for (len_t t = 0; t < g[i].len; ++t) {
                const uint64_t w = ht->bvm[g[i].mon[t]];
                if (w & dep) {
                    if (unknown || !(w & x)) {
                        unknown = 0;
                        break;
                    }
                    unknown = w ^ x;
                }
            }
            dep &= ~unknown;
        }
        if (prev == dep) {
            return 0;
        }
    }
    return 1;
}

/* Sorting the coordinates gives an orbit key. */
static uint64_t res_weight_key(
        const res_action_t *a,
        uint64_t w
        )
{
    unsigned d[11];
    const unsigned mask = (1u << a->bits)-1;
    for (len_t i = 0; i < a->n; ++i) {
        const unsigned x = w & mask;
        w >>= a->bits;
        len_t j = i;
        while (j > 0 && d[j-1] > x) {
            d[j] = d[j-1];
            --j;
        }
        d[j] = x;
    }
    uint64_t key = 0;
    for (len_t j = 0; j < a->n; ++j) {
        key = (key << a->bits) | d[j];
    }
    return key;
}

static len_t res_orbit_size(
        const res_action_t *a,
        uint64_t key
        )
{
    const unsigned mask = (1u << a->bits)-1;
    unsigned prev = mask;
    len_t m = 1, run = 0;
    for (len_t i = 1; i <= a->n; ++i) {
        const unsigned x = key & mask;
        key >>= a->bits;
        run = x == prev ? run+1 : 1;
        prev = x;
        m = m * i / run;
    }
    return m;
}

typedef struct {
    uint64_t key, wt;
    len_t lev, k;
} res_wrow_t;

static int res_weight_cmp(
        const void *x,
        const void *y,
        void *ctx
        )
{
    const res_wrow_t *a = x, *b = y;
    (void)ctx;
    if (a->key != b->key) {
        return a->key < b->key ? -1 : 1;
    }
    if (a->wt != b->wt) {
        return a->wt < b->wt ? -1 : 1;
    }
    if (a->lev != b->lev) {
        return a->lev < b->lev ? -1 : 1;
    }
    return (a->k > b->k) - (a->k < b->k);
}

typedef struct {
    const res_wrow_t *rows;
    len_t nr, nc, mult;
    deg_t d;
} res_wblock_t;

/* At weight w put A_i = F_i - F_{i-1} + ... for the frame ranks,
 * B_i likewise for the minimal ranks. Then B_i = A_i - rank(d_{i+1}).
 * Only B_i is invariant under permutation of w. Intersect the intervals
 * [A_i - min(F_i,F_{i+1}), A_i] over the orbit. A point interval
 * determines B_i outright. Otherwise one scalar rank suffices. */
static size_t res_orbit_blocks(
        const res_action_t *a,
        const res_wrow_t *row,
        const size_t size,
        const deg_t d,
        const len_t nlv,
        const len_t rlv,
        const size_t nd,
        int64_t *table,
        res_wblock_t *blocks
        )
{
    const len_t mult = res_orbit_size(a, row->key);
    if (size < mult) {
        return 0;
    }
    int64_t lo[64], hi[64], val[64];
    res_wblock_t pick[64] = {{0}};
    len_t nw = 0;
    for (size_t b = 0; b < size; ) {
        size_t e = b;
        while (e < size && row[e].wt == row[b].wt) {
            ++e;
        }
        ++nw;
        size_t j = b;
        int64_t sum = 0;
        len_t nc = 0;
        for (len_t lev = 1; lev <= nlv; ++lev) {
            const size_t start = j;
            while (j < e && row[j].lev == lev) {
                ++j;
            }
            const len_t nr = j - start;
            const int64_t low = sum - (nr < nc ? nr : nc);
            if (nw == 1 || low > lo[lev-1]) {
                lo[lev-1] = low;
            }
            if (nw == 1 || sum < hi[lev-1]) {
                hi[lev-1] = sum;
            }
            if (nw == 1 || nr < pick[lev-1].nr) {
                pick[lev-1] = (res_wblock_t){row+start, nr, nc, mult, d};
                val[lev-1] = sum;
            }
            sum = nr - sum;
            nc = nr;
        }
        b = e;
    }
    /* A missing weight has zero frame ranks at every requested level. */
    if (nw < mult) {
        return 0;
    }
    size_t nb = 0;
    for (len_t i = 1; i < rlv; ++i) {
        int64_t v = hi[i];
        if (lo[i] != hi[i]) {
            blocks[nb++] = pick[i];
            v = val[i];
        }
        table[i*nd + d] += mult*v;
        if (i+1 < rlv) {
            table[(i+1)*nd + d] += mult*v;
        }
    }
    return nb;
}

/* A term of degree d in the ideal has d factors labelled by k-subsets.
 * Each coordinate of its weight therefore lies between 0 and d. This
 * test discards every lower block that cannot feed a requested rank. */
static void res_weight_dependencies(
        const res_action_t *a,
        const res_frame_t *f,
        const res_wrow_t *rows,
        const size_t size,
        const res_wblock_t *blocks,
        const size_t nb,
        uint8_t **needed
        )
{
    for (size_t b = 0; b < size; ) {
        const res_wrow_t *r = rows+b;
        const deg_t d = f->lv[r->lev].elts[r->k].hdeg;
        len_t top = 1;
        for (size_t k = 0; k < nb; ++k) {
            const res_wrow_t *s = blocks[k].rows;
            if (s->lev <= top || d > blocks[k].d) {
                continue;
            }
            if (s->wt == r->wt) {
                top = s->lev;
            } else if (s->lev > top+1) {
                const uint64_t diff = s->wt - r->wt;
                const uint64_t bound = (blocks[k].d - d) * a->unit;
                if (!((diff | (bound-diff)) & a->high)) {
                    top = s->lev-1;
                }
            }
        }
        /* Multiplicative hashing keeps a weight together. Zero denotes
         * a row that can be skipped. */
        const uint64_t h = r->wt * UINT64_C(11400714819323198485);
        const uint8_t id = 1 + (h >> (64-RES_DIFF_BATCH_BITS));
        do {
            if (rows[b].lev <= top) {
                needed[rows[b].lev][rows[b].k] = id;
            }
            ++b;
        } while (b < size && rows[b].wt == r->wt);
    }
}

/* 1 on success, 0 to use ordinary rank extraction, -1 on failure.
 * Only one-shot calls use the partially computed differential. */
static int res_betti_symmetric(
        res_betti_t *bt,
        res_diff_t *rd
        )
{
    const res_frame_t *f = rd->f;
    const size_t nd = (size_t)bt->maxdeg + 1;
    res_action_t a;
    if (bt->nlv < 4 || bt->nlv > 64 || !res_action_find(&a, rd, bt->maxdeg)) {
        return 0;
    }
    const int dual = res_betti_self_dual(bt, rd);
    const len_t rlv = dual ? (bt->nlv-1)/2+1
        : (res_frame_is_complete(f) ? bt->nlv : bt->nlv-1);
    const len_t nlv = rlv < bt->nlv ? rlv+1 : rlv;
    int ret = -1;
    size_t size = 0;
    len_t max = 0;
    for (len_t i = 1; i < nlv; ++i) {
        size += f->lv[i].ld;
        if (max < f->lv[i].ld) {
            max = f->lv[i].ld;
        }
    }
    res_wrow_t *rows = malloc(size * sizeof(*rows));
    res_wblock_t *blocks = NULL;
    size_t capacity = 0;
    uint8_t *needed[64] = {NULL};
    int64_t *table = calloc(nlv*nd, sizeof(*table));
    int32_t *idx = malloc((size_t)max * sizeof(*idx));
    int32_t *pos = malloc((size_t)max * sizeof(*pos));
    res_ech_t ech = {0};
    if (rows == NULL || table == NULL || idx == NULL || pos == NULL) {
        goto cleanup;
    }
    table[0] = 1;
    size_t used = 0;
    for (len_t i = 1; i < nlv; ++i) {
        needed[i] = calloc(f->lv[i].ld, 1);
        if (needed[i] == NULL) {
            goto cleanup;
        }
        for (len_t j = 0; j < f->lv[i].ld; ++j) {
            const hm_t m = f->lv[i].elts[j].total;
            /* Products in this frame are lcms of squarefree initials. */
            if (__builtin_popcountll(f->ht->bvm[m]) != f->lv[i].elts[j].hdeg) {
                ret = 0;
                goto cleanup;
            }
            uint64_t wt = 0;
            for (uint64_t b = f->ht->bvm[m] >> 1; b; b &= b-1) {
                wt += a.var[__builtin_ctzll(b)];
            }
            rows[used++] = (res_wrow_t){res_weight_key(&a, wt), wt, i, j};
        }
    }
    sort_r(rows, size, sizeof(*rows), res_weight_cmp, NULL);
    size_t nb = 0;
    for (size_t b = 0; b < size; ) {
        size_t e = b+1;
        while (e < size && rows[e].key == rows[b].key) {
            ++e;
        }
        const deg_t d = f->lv[rows[b].lev].elts[rows[b].k].hdeg;
        if (nb + nlv > capacity) {
            capacity = 2 * (nb + nlv);
            res_wblock_t *next = realloc(blocks, capacity * sizeof(*blocks));
            if (!next) {
                goto cleanup;
            }
            blocks = next;
        }
        nb += res_orbit_blocks(&a, rows+b, e-b, d, nlv, rlv, nd, table, blocks+nb);
        b = e;
    }
    res_weight_dependencies(&a, f, rows, size, blocks, nb, needed);
    for (size_t i = 0; i < nb; ++i) {
        const res_wblock_t *z = blocks+i;
        for (len_t j = 0; j < z->nr; ++j) {
            const res_wrow_t *r = z->rows+j;
            needed[r->lev][r->k] |= RES_DIFF_KEEP;
        }
    }
    if (nb && res_diff_compute_prefix(rd, nlv-1, 1, needed)) {
        goto cleanup;
    }
    for (size_t i = 0; i < nb; ++i) {
        const res_wblock_t *z = blocks+i;
        const len_t lev = z->rows->lev;
        const res_wrow_t *target = z->rows - z->nc;
        for (len_t j = 0; j < z->nc; ++j) {
            pos[target[j].k] = j;
        }
        for (len_t j = 0; j < z->nr; ++j) {
            idx[j] = z->rows[j].k;
        }
        const int64_t rank = res_ech_rank(&ech, rd, lev, bt->bkt[lev][idx[0]],
                idx, z->nr, pos, bt->bkt[lev-1], z->nc);
        if (rank < 0) {
            goto cleanup;
        }
        const size_t j = lev*nd + z->d;
        table[j-nd] -= z->mult * rank;
        if (lev < rlv) {
            table[j] -= z->mult * rank;
        }
    }
    for (size_t j = 0; j < rlv * nd; ++j) {
        if (table[j] < 0 || table[j] > bt->frame[j]) {
            goto cleanup;
        }
        bt->betti[j] = (int32_t)table[j];
    }
    if (dual) {
        for (size_t j = rlv*nd; j < bt->nlv*nd; ++j) {
            bt->betti[j] = bt->betti[bt->nlv*nd-1-j];
        }
    }
    if (bt->mbetti != NULL) {
        for (len_t i = 0; i < bt->nlv; ++i) {
            for (hl_t u = 0; u < bt->ndeg; ++u) {
                bt->mbetti[i*bt->ndeg + u] = bt->betti[i*nd + bt->mheft[u]];
            }
        }
    }
    ret = 1;
cleanup:
    for (len_t i = 1; i < bt->nlv; ++i) {
        free(needed[i]);
    }
    res_ech_clear(&ech);
    free(idx);
    free(pos);
    free(table);
    free(rows);
    free(blocks);
    return ret;
}
