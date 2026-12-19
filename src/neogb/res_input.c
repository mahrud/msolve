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

/* One free module and the sparse columns of its outgoing differential.
 * The first differential borrows the caller's matrix; higher levels own
 * their differential arrays. Every level owns its degrees. */
typedef struct res_input_level_t res_input_level_t;
struct res_input_level_t
{
    res_input_level_t *next;
    int32_t rank;
    int64_t nterms;
    int32_t *mdegs;
    const int32_t *lens;
    const int32_t *exps;
    const int32_t *comps;
    const int32_t *cfs;
};

static void res_input_clear_kernel(res_input_level_t *level)
{
    free(level->mdegs);
    free((void *)level->lens);
    free((void *)level->exps);
    free((void *)level->comps);
    free((void *)level->cfs);
}

static int64_t res_input_count_terms(
        const int32_t *lens,
        const int32_t ncols,
        const int32_t nv
        )
{
    if (ncols > 0 && lens == NULL) {
        return -1;
    }
    int64_t count = 0;
    for (int32_t i = 0; i < ncols; ++i) {
        if (lens[i] < 0) {
            return -1;
        }
        count += lens[i];
        if (count > INT32_MAX || (uint64_t)count > SIZE_MAX / nv
                / sizeof(int32_t)) {
            return -1;
        }
    }
    return count;
}

/* An empty presentation also uses this validation, since its zero kernel
 * is known from its shape without running F4. */
static int64_t res_input_check_quotient(
        const res_quot_t *quot,
        const res_dgrp_t *grp,
        const int32_t field_char
        )
{
    if (quot == NULL) {
        return 0;
    }
    if (quot->nr_gens < 1 || quot->exps == NULL || quot->cfs == NULL
            || res_input_count_terms(quot->lens, quot->nr_gens, grp->nv) < 0) {
        return -1;
    }
    const int32_t *cfs = quot->cfs;
    int64_t term = 0;
    for (int32_t i = 0; i < quot->nr_gens; ++i) {
        if (quot->lens[i] == 0) {
            return -1;
        }
        int32_t degree[RES_MTAB_MAXLEN];
        for (int32_t j = 0; j < quot->lens[i]; ++j, ++term) {
            int32_t current[RES_MTAB_MAXLEN];
            int32_t *out = j == 0 ? degree : current;
            const int32_t *exps = quot->exps + term * grp->nv;
            if (cfs[term] % field_char == 0 || !module_term_fits(grp, exps, 0)
                    || module_term_multidegree(grp, out, exps, NULL)
                    || (j > 0 && memcmp(degree, current,
                            grp->len * sizeof(int32_t)) != 0)) {
                return -1;
            }
        }
    }
    return term;
}

/* Keep the caller's coordinates, with canonical torsion representatives. */
static void res_input_copy_degree(
        const res_dgrp_t *grp,
        int32_t *out,
        const int32_t *in
        )
{
    memcpy(out, in, grp->r * sizeof(int32_t));
    for (len_t i = 0; i < grp->nt; ++i) {
        out[grp->r + i] = res_mod_torsion(in[grp->r + i], grp->tord[i]);
    }
}

static int res_input_column_degrees(
        const res_dgrp_t *grp,
        const res_input_level_t *rows,
        res_input_level_t *cols,
        const int32_t *col_degs
        )
{
    if ((size_t)cols->rank > SIZE_MAX / grp->len / sizeof(int32_t)) {
        return 1;
    }
    cols->mdegs = malloc((size_t)cols->rank * grp->len * sizeof(int32_t));
    if (cols->mdegs == NULL) {
        return 1;
    }
    int64_t term = 0;
    for (int32_t i = 0; i < cols->rank; ++i) {
        int32_t *degree = cols->mdegs + (size_t)i * grp->len;
        if (cols->lens[i] == 0) {
            if (col_degs == NULL) {
                fprintf(ERRSTREAM, "Supply a degree for each zero input column.\n");
                return 1;
            }
            res_input_copy_degree(grp, degree, col_degs + (size_t)i * grp->len);
        } else if (module_term_multidegree(grp, degree,
                    cols->exps + term * grp->nv,
                    rows->mdegs + (size_t)(cols->comps[term] - 1) * grp->len)) {
            return 1;
        } else if (col_degs != NULL) {
            int32_t declared[RES_MTAB_MAXLEN];
            res_input_copy_degree(grp, declared, col_degs + (size_t)i * grp->len);
            if (memcmp(declared, degree, grp->len * sizeof(int32_t)) != 0) {
                fprintf(ERRSTREAM, "Input column %d has the wrong degree.\n", i);
                return 1;
            }
        }
        term += cols->lens[i];
    }
    return 0;
}

int64_t export_module_input_resolution(
        void *(*mallocp) (size_t),
        int32_t *nlevels,
        int32_t *is_complete,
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
        const int32_t *col_degs,
        const uint32_t field_char,
        const int32_t mon_order,
        const res_strat_t * const strat,
        const res_grading_t * const grading,
        const res_quot_t * const quot,
        const int32_t nr_vars,
        const int32_t nr_rows,
        const int32_t nr_gens,
        const int32_t max_level,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t la_option,
        const int32_t info_level
        )
{
    *nlevels = *is_complete = 0;
    *ranks = *mdegs = *dlen = *dexp = *dcomp = NULL;
    *dcf = NULL;

    if (max_level < 1 || max_level == INT32_MAX) {
        fprintf(ERRSTREAM, "Supply a positive input resolution level below "
                "INT32_MAX.\n");
        return 0;
    }
    if (nr_vars < 1 || nr_rows < 1 || nr_rows > EXP_MAX || nr_gens < 0) {
        fprintf(ERRSTREAM, "Invalid input resolution dimensions.\n");
        return 0;
    }
    if (mon_order != 0 || (strat != NULL &&
                (strat->base != RES_MORD_POT || strat->pos != RES_POS_DOWN))
            || res_strat_check(strat, 1)) {
        fprintf(ERRSTREAM, "Input resolutions require degree reverse "
                "lexicographic order with smaller components first.\n");
        return 0;
    }
    if (la_option < 0 || la_option > 2) {
        fprintf(ERRSTREAM, "Input resolutions require exact linear algebra "
                "(option 1 or 2, or 0 for the default).\n");
        return 0;
    }
    if (!module_is_prime_field(field_char)) {
        fprintf(ERRSTREAM, "Input resolutions require a prime "
                "characteristic below 2^31.\n");
        return 0;
    }

    const int64_t nt = res_input_count_terms(lens, nr_gens, nr_vars);
    if (nt < 0 || (nt > 0 && (exps == NULL || comps == NULL || cfs == NULL))) {
        fprintf(ERRSTREAM, "Invalid sparse input resolution matrix.\n");
        return 0;
    }
    const int32_t *icf = cfs;
    for (int64_t t = 0; t < nt; ++t) {
        if (comps[t] < 1 || comps[t] > nr_rows || icf[t] % (int32_t)field_char == 0) {
            fprintf(ERRSTREAM, "Invalid component or zero coefficient in "
                    "input resolution term %ld.\n", (long)t);
            return 0;
        }
    }

    res_dgrp_t *grp = res_dgrp_of_grading(grading, nr_vars);
    if (grp == NULL) {
        return 0;
    }
    const size_t degree_size = grp->len * sizeof(int32_t);
    res_input_level_t ambient = {.rank = nr_rows};
    res_input_level_t input = {.rank = nr_gens, .nterms = nt,
        .lens = lens, .exps = exps, .comps = comps, .cfs = cfs};
    int64_t result = 0;
    int32_t nlv = 1;
    int complete = 1;
    int64_t ncols = nr_gens;
    int64_t nterms = nt;

    const int64_t qterms = res_input_check_quotient(quot, grp, (int32_t)field_char);
    if (qterms < 0) {
        fprintf(ERRSTREAM, "A quotient needs nonzero homogeneous relations "
                "in the caller's grading.\n");
        goto cleanup;
    }
    if ((size_t)nr_rows > SIZE_MAX / degree_size) {
        goto cleanup;
    }
    ambient.mdegs = calloc((size_t)nr_rows, degree_size);
    if (ambient.mdegs == NULL) {
        goto cleanup;
    }
    if (row_degs != NULL) {
        for (int32_t i = 0; i < nr_rows; ++i) {
            res_input_copy_degree(grp, ambient.mdegs + (size_t)i * grp->len,
                    row_degs + (size_t)i * grp->len);
        }
    }

    if (nr_gens > 0) {
        if (res_input_column_degrees(grp, &ambient, &input, col_degs)) {
            goto cleanup;
        }
        ambient.next = &input;
        nlv++;
    }
    const res_input_level_t *rows = &ambient;
    for (res_input_level_t *cur = ambient.next; cur != NULL; cur = cur->next) {
        const int64_t graph_terms = cur->nterms + cur->rank + qterms;
        if ((quot != NULL && (int64_t)cur->rank + quot->nr_gens > INT32_MAX)
                || graph_terms > INT32_MAX
                || (uint64_t)graph_terms > SIZE_MAX / nr_vars / sizeof(int32_t)) {
            fprintf(ERRSTREAM, "An input resolution kernel is too large.\n");
            goto cleanup;
        }
        const int at_bound = nlv - 1 == max_level;
        int32_t *dl = NULL, *de = NULL, *dc = NULL;
        void *cf = NULL;
        res_input_level_t kernel = {0};
        kernel.nterms = module_syz_of_input(malloc, NULL, NULL, NULL,
                at_bound ? NULL : &dl, &de, &dc, &cf, cur->lens, cur->exps,
                cur->comps, cur->cfs, rows->mdegs, cur->mdegs, field_char,
                mon_order, strat, grading, NULL, quot, nr_vars, rows->rank,
                cur->rank, ht_size, nr_threads, max_nr_pairs,
                la_option == 0 ? 2 : la_option, info_level, 2,
                0 /* full graph basis */, &kernel.rank);
        kernel.lens = dl;
        kernel.exps = de;
        kernel.comps = dc;
        kernel.cfs = cf;
        if (kernel.rank < 0) {
            res_input_clear_kernel(&kernel);
            goto cleanup;
        }
        if (at_bound || kernel.rank == 0) {
            complete = kernel.rank == 0;
            break;
        }
        if (res_input_column_degrees(grp, cur, &kernel, NULL)) {
            res_input_clear_kernel(&kernel);
            goto cleanup;
        }
        cur->next = malloc(sizeof(res_input_level_t));
        if (cur->next == NULL) {
            res_input_clear_kernel(&kernel);
            goto cleanup;
        }
        *cur->next = kernel;
        rows = cur;
        ncols += kernel.rank;
        nterms += kernel.nterms;
        nlv++;
    }

    if ((uint64_t)nlv > SIZE_MAX / sizeof(int32_t)
            || (uint64_t)(ncols + nr_rows) > SIZE_MAX / degree_size
            || (uint64_t)nterms > SIZE_MAX / nr_vars / sizeof(int32_t)) {
        fprintf(ERRSTREAM, "The input resolution is too large to export.\n");
        goto cleanup;
    }
    const size_t term_size = (size_t)nterms * sizeof(int32_t);
    const size_t sizes[6] = {
        (size_t)nlv * sizeof(int32_t), (size_t)(ncols + nr_rows) * degree_size,
        (size_t)ncols * sizeof(int32_t), term_size * nr_vars, term_size, term_size
    };
    void *arrays[6] = {NULL};
    const int alloc_failed = module_alloc_arrays(mallocp, 6, sizes, arrays);
    *ranks = arrays[0];
    *mdegs = arrays[1];
    *dlen  = arrays[2];
    *dexp  = arrays[3];
    *dcomp = arrays[4];
    *dcf   = arrays[5];
    if (alloc_failed) {
        goto cleanup;
    }

    size_t degree_offset = 0, col_offset = 0, term_offset = 0;
    int32_t level = 0;
    for (const res_input_level_t *cur = &ambient; cur != NULL; cur = cur->next) {
        (*ranks)[level++] = cur->rank;
        memcpy(*mdegs + degree_offset, cur->mdegs, (size_t)cur->rank * degree_size);
        degree_offset += (size_t)cur->rank * grp->len;
        if (cur == &ambient) {
            continue;
        }
        memcpy(*dlen + col_offset, cur->lens, (size_t)cur->rank * sizeof(int32_t));
        col_offset += cur->rank;
        if (cur->nterms > 0) {
            const size_t bytes = (size_t)cur->nterms * sizeof(int32_t);
            memcpy(*dexp + term_offset * nr_vars, cur->exps, bytes * nr_vars);
            memcpy(*dcomp + term_offset, cur->comps, bytes);
            int32_t *out = (int32_t *)*dcf + term_offset;
            if (cur == &input) {
                for (int64_t t = 0; t < cur->nterms; ++t) {
                    out[t] = reduce_signed_coefficient(cur->cfs[t], field_char);
                }
            } else {
                memcpy(out, cur->cfs, bytes);
            }
            term_offset += (size_t)cur->nterms;
        }
    }
    *nlevels = nlv;
    *is_complete = complete;
    result = nterms;

cleanup:
    free(ambient.mdegs);
    free(input.mdegs);
    res_input_level_t *cur = input.next;
    while (cur != NULL) {
        res_input_level_t *next = cur->next;
        res_input_clear_kernel(cur);
        free(cur);
        cur = next;
    }
    res_dgrp_free(&grp);
    return result;
}
