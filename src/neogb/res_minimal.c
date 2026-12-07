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

/* Keep original frame indices until export. A cancelled generator has
 * negative index; the others receive their new 1-based index at export. */
typedef struct {
    int32_t *index;
    int32_t rank;
} res_minimal_level_t;

typedef struct {
    res_cmap_t map;
    uint32_t *cf;
    size_t capacity;
} res_minimal_work_t;

static int res_minimal_add_term(
        res_minimal_work_t *work,
        const res_diff_t *rd,
        const hm_t mon,
        const int32_t pos,
        const uint64_t cf
        )
{
    int isnew;
    res_cmap_t *map = &work->map;
    const int32_t slot = res_cmap_get(map, rd->f, 0, mon, pos, &isnew);
    if (slot < 0) {
        return 1;
    }
    if ((size_t)slot >= work->capacity) {
        uint32_t *coeffs = realloc(work->cf, (size_t)map->sz * sizeof(*coeffs));
        if (coeffs == NULL) {
            return 1;
        }
        work->cf = coeffs;
        work->capacity = (size_t)map->sz;
    }
    const uint32_t previous = isnew ? 0 : work->cf[slot];
    work->cf[slot] = (uint32_t)((previous + cf) % rd->fc);
    return 0;
}

/* Drop either a single pivot row or all cancelled rows of a level. */
static void res_minimal_delete_rows(
        res_dpoly_t *p,
        const int32_t row,
        const int32_t *index
        )
{
    len_t kept = 0;
    for (len_t t = 0; t < p->len; ++t) {
        if (index != NULL ? index[p->pos[t]] >= 0 : p->pos[t] != row) {
            p->mon[kept] = p->mon[t];
            p->pos[kept] = p->pos[t];
            p->cf[kept] = p->cf[t];
            ++kept;
        }
    }
    p->len = kept;
}

/* Substitute the normalized tails for all pivot rows in this column.
 * Each pivot was itself reduced against all earlier pivots, so a new
 * entry can only require substitution by a later pivot. */
static int res_minimal_substitute(
        res_minimal_work_t *work,
        const res_diff_t *rd,
        const int32_t *index,
        const len_t lev,
        res_dpoly_t *column
        )
{
    ht_t *ht = rd->f->ht;
    res_cmap_t *map = &work->map;
    map->ld = 0;
    memset(map->map, 0, (size_t)map->msz * sizeof(*map->map));
    for (len_t t = 0; t < column->len; ++t) {
        const int32_t i = index[column->pos[t]];
        if (i >= 0) {
            if (res_minimal_add_term(work, rd, column->mon[t],
                        column->pos[t], column->cf[t])) {
                return 1;
            }
            continue;
        }
        const res_dpoly_t *pivot = rd->d[lev] + (-1 - i);
        for (len_t s = 0; s < pivot->len; ++s) {
            res_frame_ht_reserve(ht, 2);
            const hm_t mon = res_frame_mul(ht, column->mon[t],
                    pivot->mon[s]);
            if (mon == 0 || res_minimal_add_term(work, rd, mon,
                        pivot->pos[s], (uint64_t)column->cf[t] * pivot->cf[s])) {
                return 1;
            }
        }
    }

    len_t terms = 0;
    for (int32_t t = 0; t < map->ld; ++t) {
        terms += work->cf[t] != 0;
    }
    if (res_dpoly_alloc(column, terms)) {
        return 1;
    }
    len_t k = 0;
    for (int32_t t = 0; t < map->ld; ++t) {
        if (work->cf[t] != 0) {
            column->mon[k] = map->col[t].mon;
            column->pos[k] = map->col[t].pos;
            column->cf[k] = work->cf[t];
            ++k;
        }
    }
    return 0;
}

static int res_minimal_reduce_column(
        res_minimal_work_t *work,
        const res_diff_t *rd,
        const int32_t *index,
        const len_t lev,
        res_dpoly_t *column
        )
{
    for (len_t t = 0; t < column->len; ) {
        if (index[column->pos[t]] >= 0) {
            ++t;
            continue;
        }
        if (res_minimal_substitute(work, rd, index, lev, column)) {
            return 1;
        }
        t = 0;
    }
    return 0;
}

static int res_minimal_pivot(
        res_diff_t *rd,
        res_minimal_level_t *basis,
        const len_t lev,
        const len_t col,
        const len_t term
        )
{
    res_frame_t *f = rd->f;
    res_dpoly_t *pivot = rd->d[lev] + col;
    const int32_t row = pivot->pos[term];
    const uint32_t u = pivot->cf[term];
    const uint32_t inverse = mod_p_inverse_32(u, rd->fc);
    const res_deg_t source = res_dpool_at(f->lv[lev].degs, col);
    const res_deg_t target = res_dpool_at(f->lv[lev-1].degs, (len_t)row);
    if (f->grp->cmp(f->grp, source, target) != 0
            || (uint64_t)u * inverse % rd->fc != 1) {
        return 1;
    }

    /* The relation u e_row + tail = 0 gives e_row = -tail/u. Store
     * this substitution in the pivot column and index it by its row.
     * Splitting off the two-term summand just deletes the corresponding
     * column below and row above, by d^2 = 0. */
    res_minimal_delete_rows(pivot, row, NULL);
    for (len_t t = 0; t < pivot->len; ++t) {
        pivot->cf[t] = (uint32_t)((uint64_t)pivot->cf[t]
                * (rd->fc - inverse) % rd->fc);
    }
    /* A negative one-based index identifies the substitution. Rows
     * removed by the preceding differential have already been dropped. */
    basis[lev-1].index[row] = -1 - (int32_t)col;
    basis[lev].index[col] = -1;
    --basis[lev-1].rank;
    --basis[lev].rank;
    return 0;
}

/* A complete intersection generated in one degree d has a basis of
 * generators among the degree d elements of the reduced Gröbner basis.
 * The ith Koszul module can use any of the frame slots of degree i*d.
 * Keeping the slots lets verification and export use the usual layout.
 * Return 1 if constructed, 0 to use cancellation, -1 on failure. */
static int res_minimal_koszul(
        res_diff_t *rd,
        res_minimal_level_t *basis
        )
{
    const res_frame_t *f = rd->f;
    const len_t r = f->ngens;
    if (f->ncomp != 1 || !f->grp->simple || r < 2 || r >= 31
            || r > f->ht->nv || r >= f->nlv || f->lv[1].ld <= r) {
        return 0;
    }

    deg_t d = f->lv[1].elts[0].hdeg;
    for (len_t k = 1; k < f->lv[1].ld; ++k) {
        if (f->lv[1].elts[k].hdeg < d) {
            d = f->lv[1].elts[k].hdeg;
        }
    }
    res_betti_t *b = res_betti_new(f, f->nlv, 1, 0);
    if (b == NULL) {
        return 0;
    }
    const size_t nd = (size_t)b->maxdeg + 1;
    const int regular = b->frame[nd+d] == (int32_t)r
        && res_betti_koszul(b) && b->betti[nd+d] == (int32_t)r;
    res_betti_free(&b);
    if (!regular) {
        return 0;
    }

    /* Mask order visits every proper subset before the subset itself. */
    const uint32_t end = UINT32_C(1) << r;
    len_t *slot = malloc((size_t)end * sizeof(*slot));
    len_t next[32] = {0};
    if (slot == NULL) {
        return -1;
    }
    for (len_t lev = 1; lev < f->nlv; ++lev) {
        basis[lev].rank = 0;
        for (len_t k = 0; k < f->lv[lev].ld; ++k) {
            basis[lev].index[k] = -1;
        }
    }
    for (uint32_t mask = 1; mask < end; ++mask) {
        const len_t lev = (len_t)__builtin_popcount(mask);
        const res_level_t *lv = f->lv + lev;
        len_t k = next[lev];
        while (k < lv->ld && lv->elts[k].hdeg != (int64_t)lev * d) {
            ++k;
        }
        if (k == lv->ld) {
            free(slot);
            return -1;
        }
        slot[mask] = k;
        next[lev] = k + 1;
        basis[lev].index[k] = 0;
        ++basis[lev].rank;
        if (lev == 1) {
            continue;
        }

        /* The alternating sum of the faces, each multiplied by the
         * generator indexed by its missing bit. */
        uint64_t len = 0;
        for (uint32_t m = mask; m; m &= m-1) {
            len += rd->d[1][slot[m & -m]].len;
        }
        res_dpoly_t *p = rd->d[lev] + k;
        if (len > INT32_MAX || res_dpoly_alloc(p, (len_t)len)) {
            free(slot);
            return -1;
        }
        len_t t = 0;
        int neg = 0;
        for (uint32_t m = mask; m; m &= m-1) {
            const uint32_t bit = m & -m;
            const res_dpoly_t *g = rd->d[1] + slot[bit];
            for (len_t j = 0; j < g->len; ++j) {
                p->mon[t] = g->mon[j];
                p->pos[t] = (int32_t)slot[mask ^ bit];
                p->cf[t] = neg ? rd->fc - g->cf[j] : g->cf[j];
                ++t;
            }
            neg = !neg;
        }
    }
    free(slot);
    rd->thru = r;
    return 1;
}

static int res_minimal_reduce(
        res_diff_t *rd,
        res_minimal_level_t *basis
        )
{
    if (rd == NULL) {
        return 0;
    }
    const int koszul = res_minimal_koszul(rd, basis);
    if (koszul != 0) {
        return koszul < 0;
    }
    if (res_diff_compute(rd) || res_diff_verify(rd, 0)) {
        return 1;
    }
    const res_frame_t *f = rd->f;
    const hm_t one = f->lv[0].elts[0].total;
    res_minimal_work_t work = {0};
    int failed = res_cmap_init(&work.map, 0);

    /* Substitutions cannot create a scalar in a column without one.
     * Reduce potential pivots first, then finish the surviving columns. */
    for (len_t lev = 1; lev < f->nlv && !failed; ++lev) {
        const len_t ncols = f->lv[lev].ld;
        const int32_t *index = basis[lev-1].index;
        /* The frame groups columns by parent, then by monomial.
         * Pivot first on the tail components to limit fill-in. */
        for (len_t k = 0; k < ncols && !failed; ++k) {
            const len_t col = f->strat.pos == RES_POS_UP ? k : ncols-1-k;
            res_dpoly_t *p = rd->d[lev] + col;
            len_t t = 0;
            while (t < p->len && p->mon[t] != one) {
                ++t;
            }
            if (t == p->len) {
                continue;
            }
            if (res_minimal_reduce_column(&work, rd, index, lev, p)) {
                failed = 1;
                break;
            }
            for (t = 0; t < p->len; ++t) {
                if (p->mon[t] == one) {
                    failed = res_minimal_pivot(rd, basis, lev, col, t);
                    break;
                }
            }
        }
        /* The next differential is first read at the next level. Remove
         * all its cancelled rows in one pass, preserving term order. */
        if (lev + 1 < f->nlv && (len_t)basis[lev].rank < ncols) {
            for (len_t k = 0; k < f->lv[lev+1].ld; ++k) {
                res_minimal_delete_rows(rd->d[lev+1] + k, -1, basis[lev].index);
            }
        }
    }

    /* A column can still disappear at the next level. Defer the
     * remaining substitutions until all survivors are known. */
    for (len_t lev = 1; lev < f->nlv && !failed; ++lev) {
        const len_t ncols = f->lv[lev].ld;
        const int32_t *index = basis[lev-1].index;
        if ((len_t)basis[lev].rank == ncols) {
            continue;
        }
        for (len_t col = 0; col < ncols && !failed; ++col) {
            if (basis[lev].index[col] >= 0) {
                failed = res_minimal_reduce_column(&work, rd, index, lev,
                        rd->d[lev] + col);
            }
        }
        for (len_t col = 0; col < ncols; ++col) {
            if (basis[lev].index[col] < 0) {
                res_dpoly_clear(rd->d[lev] + col);
            }
        }
    }
    free(work.cf);
    res_cmap_clear(&work.map);
    return failed;
}

static int64_t res_minimal_export(
        void *(*mallocp)(size_t),
        int32_t *nlevels,
        void **arrays,
        const res_comp_t *c,
        res_minimal_level_t *basis
        )
{
    const res_frame_t *f = c->f;
    len_t nlv = f->nlv;
    while (nlv > 1 && basis[nlv-1].rank == 0) {
        --nlv;
    }
    const size_t nv = f->ht->nv;
    const len_t glen = f->grp->len;
    int64_t ngens = 0, nterms = 0;
    for (len_t lev = 0; lev < nlv; ++lev) {
        int32_t index = 0;
        ngens += basis[lev].rank;
        for (len_t k = 0; k < f->lv[lev].ld; ++k) {
            if (basis[lev].index[k] < 0) {
                continue;
            }
            basis[lev].index[k] = ++index;
            const res_deg_t degree = res_dpool_at(f->lv[lev].degs, k);
            for (len_t j = 0; j < f->grp->r; ++j) {
                const int64_t d = (int64_t)degree.e[j] + c->mdegshift[j];
                if (d < INT32_MIN || d > INT32_MAX) {
                    fprintf(ERRSTREAM, "A minimal generator degree exceeds int32_t.\n");
                    return 0;
                }
            }
            if (lev > 0) {
                nterms += c->rd->d[lev][k].len;
            }
        }
        if (nterms > INT32_MAX / (int64_t)nv) {
            fprintf(ERRSTREAM, "The minimal resolution is too large for flat arrays.\n");
            return 0;
        }
    }

    if ((uint64_t)ngens > SIZE_MAX / sizeof(int32_t) / glen) {
        fprintf(ERRSTREAM, "The minimal resolution is too large for flat arrays.\n");
        return 0;
    }
    const int64_t ncols = ngens - basis[0].rank;
    const uint64_t counts[] = {nlv, (uint64_t)ngens * glen, (uint64_t)ncols,
        (uint64_t)nterms * nv, (uint64_t)nterms, (uint64_t)nterms};
    size_t sizes[6];
    for (size_t i = 0; i < 6; ++i) {
        if (counts[i] > SIZE_MAX / sizeof(int32_t)) {
            fprintf(ERRSTREAM, "The minimal resolution is too large for flat arrays.\n");
            return 0;
        }
        sizes[i] = (size_t)counts[i] * sizeof(int32_t);
    }
    if (module_alloc_arrays(mallocp, 6, sizes, arrays)) {
        return 0;
    }

    int32_t *ranks = arrays[0], *mdegs = arrays[1], *dlen = arrays[2];
    int32_t *dexp = arrays[3], *dcomp = arrays[4], *dcf = arrays[5];
    for (len_t lev = 0; lev < nlv; ++lev) {
        ranks[lev] = basis[lev].rank;
        for (len_t k = 0; k < f->lv[lev].ld; ++k) {
            if (basis[lev].index[k] < 0) {
                continue;
            }
            const res_deg_t degree = res_dpool_at(f->lv[lev].degs, k);
            for (len_t j = 0; j < glen; ++j) {
                const int64_t d = (int64_t)degree.e[j] + c->mdegshift[j];
                *mdegs++ = j < f->grp->r ? (int32_t)d
                    : res_mod_torsion(d, f->grp->tord[j - f->grp->r]);
            }
            if (lev == 0) {
                continue;
            }
            const res_dpoly_t *p = c->rd->d[lev] + k;
            *dlen++ = (int32_t)p->len;
            for (len_t t = 0; t < p->len; ++t) {
                const exp_t *ev = f->ht->ev[p->mon[t]];
                for (size_t j = 1; j <= nv; ++j) {
                    *dexp++ = (int32_t)ev[j];
                }
                *dcomp++ = basis[lev-1].index[p->pos[t]];
                *dcf++ = (int32_t)p->cf[t];
            }
        }
    }
    *nlevels = (int32_t)nlv;
    return nterms;
}

int64_t export_module_minimal_resolution(
        void *(*mallocp)(size_t),
        int32_t *nlevels,
        int32_t **ranks,
        int32_t **mdegs,
        int32_t **dlen,
        int32_t **dexp,
        int32_t **dcomp,
        void **dcf,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const void *cfs,
        const int32_t *row_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t *strat,
        const res_grading_t *grading,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t verify,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        )
{
    *nlevels = 0;
    *ranks = *mdegs = *dlen = *dexp = *dcomp = NULL;
    *dcf = NULL;

    res_comp_t *c = res_comp_new(lens, exps, comps, cfs, row_degs,
            field_char, mon_order, strat, grading, nr_vars, nr_rows, nr_gens,
            0, ht_size, nr_threads, max_nr_pairs, la_option, info_level);
    if (c == NULL) {
        return 0;
    }

    const len_t nlv = c->f->nlv;
    res_minimal_level_t *basis = NULL;
    void *arrays[6] = {NULL};
    int64_t nterms = 0;
    if (!res_comp_is_complete(c)) {
        goto cleanup;
    }

    basis = calloc((size_t)nlv, sizeof(*basis));
    if (basis == NULL) {
        goto cleanup;
    }
    for (len_t lev = 0; lev < nlv; ++lev) {
        const len_t rank = c->f->lv[lev].ld;
        if (rank > INT32_MAX) {
            fprintf(ERRSTREAM, "A free module has too many generators for flat arrays.\n");
            goto cleanup;
        }
        basis[lev].rank = (int32_t)rank;
        basis[lev].index = calloc((size_t)rank, sizeof(*basis[lev].index));
        if (basis[lev].index == NULL) {
            goto cleanup;
        }
    }
    if (res_minimal_reduce(c->rd, basis)
            || (verify && c->rd != NULL
                && res_diff_verify_thru(c->rd, c->rd->thru, 1, 0))) {
        fprintf(ERRSTREAM, "Could not compute the minimal differential.\n");
        goto cleanup;
    }

    nterms = res_minimal_export(mallocp, nlevels, arrays, c, basis);
    *ranks = arrays[0];
    *mdegs = arrays[1];
    *dlen = arrays[2];
    *dexp = arrays[3];
    *dcomp = arrays[4];
    *dcf = arrays[5];

cleanup:
    if (basis != NULL) {
        for (len_t lev = 0; lev < nlv; ++lev) {
            free(basis[lev].index);
        }
        free(basis);
    }
    res_comp_free(&c);
    return nterms;
}
