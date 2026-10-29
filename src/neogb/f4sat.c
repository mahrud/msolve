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
 * Jérémy Berthomieu
 * Christian Eder
 * Mohab Safey El Din */


#include "f4sat.h"
#include "../msolve/streams.h"

static inline void free_kernel_coefficients(
        bs_t *kernel
        )
{
    len_t i;

    for (i = 0; i < kernel->ld; ++i) {
        free(kernel->cf_32[i]);
    }
}

static inline int is_pure_power(
        const exp_t * const ev,
        const ht_t * const ht
        )
{
    len_t i;
    len_t ctr = 0;

    const len_t nv  = ht->nv;

    /* count the variables with exponent zero, stepping over the per
     * block degree slots */
    for (len_t b = 0; b < ht->nbl; ++b) {
        for (i = ht->bst[b]+1; i < ht->bst[b+1]; ++i) {
            if (ev[i] == 0) {
                ctr++;
            }
        }
    }

    if (ctr == nv-1) {
        return 1;
    }
    return 0;
}

static inline int is_zero_dimensional(
        const bs_t * const bs,
        const ht_t * const ht
        )
{
    len_t i;

    len_t ctr = 0;

    const len_t nv  = ht->nv;
    const len_t lml = bs->lml;

    /* Counting pure powers is a statement about R/I, and the quotient of a
     * free module is finite dimensional only when every component is.  All
     * this gates is the early exit through is_already_saturated, so a module
     * simply does without it rather than answering a question that was asked
     * about a ring. */
    if (ht->cpos != 0) {
        return 0;
    }

    for (i = 0; i < lml; ++i) {
        if (is_pure_power(ht->ev[bs->hm[bs->lmps[i]][OFFSET]], ht)) {
            ctr ++;
        }
    }

    if (ctr == nv) {
        return 1;
    }
    return 0;
}

static int is_already_saturated(
        bs_t *bs,
        const bs_t * const sat,
        mat_t *mat,
        ht_t **bhtp,
        ht_t **shtp,
        md_t *st
        )
{
    if(st->info_level){
      fprintf(VERBSTREAM, "testing if system is already saturated: ");
    }
    double rrt0, rrt1;
    rrt0  = realtime();

    len_t i;

    /* hi_t *hcm = *hcmp; */
    ht_t *bht = *bhtp;
    ht_t *sht = *shtp;

    /* add phi to basis and generate pairs with phi */
    check_enlarge_basis(bs, 1, st);

    int is_constant = 0;

    /* copy old data from bs to restore after test */
    const bl_t bld  = bs->ld;
    const bl_t blo  = bs->lo;
    const bl_t bsc  = bs->constant;
    const len_t lml = bs->lml;
    sdm_t *lm       = (sdm_t *)malloc((unsigned long)lml * sizeof(sdm_t));
    memcpy(lm, bs->lm, (unsigned long)lml * sizeof(sdm_t));
    bl_t *lmps      = (bl_t *)malloc((unsigned long)lml * sizeof(bl_t));
    memcpy(lmps, bs->lmps, (unsigned long)lml * sizeof(bl_t));
    int8_t *red     = (int8_t *)malloc((unsigned long)bs->sz * sizeof(int8_t));
    memcpy(red, bs->red, (unsigned long)bs->sz * sizeof(int8_t));

    ps_t *ps = st->ps;

    cf32_t *cf  = (cf32_t *)malloc(
            (unsigned long)sat->hm[0][LENGTH] * sizeof(cf32_t));
    memcpy(cf, sat->cf_32[sat->hm[0][COEFFS]],
            (unsigned long)sat->hm[0][LENGTH] * sizeof(cf32_t));
    hm_t *hm  = (hm_t *)malloc(
            (unsigned long)(sat->hm[0][LENGTH]+OFFSET) * sizeof(hm_t));
    memcpy(hm, sat->hm[0],
            (unsigned long)(sat->hm[0][LENGTH]+OFFSET) * sizeof(hm_t));

    bs->cf_32[bs->ld] = cf;
    hm[COEFFS]        = bs->ld;
    bs->hm[bs->ld]    = hm;

    update_basis_f4(ps, bs, bht, st, 1);

    /* suppress infolevel printing in the test step */
    int32_t infolevel = st->info_level;
    st->info_level  = 0;
    while (ps->ld > 0) {

        select_spairs_by_minimal_degree(mat, bs, st);
        /* select_all_spairs(mat, bs, ps, st, sht, bht, NULL); */
        symbolic_preprocessing(mat, bs, st);
        convert_hashes_to_columns(mat, st, sht);
        sort_matrix_rows_decreasing(mat->rr, mat->nru);
        sort_matrix_rows_increasing(mat->tr, mat->nrl);
        /* linear algebra, depending on choice, see set_function_pointers() */
        probabilistic_sparse_linear_algebra_ff_32(mat, bs, bs, st);

        /* columns indices are mapped back to exponent hashes */
        if (mat->np > 0) {
            convert_sparse_matrix_rows_to_basis_elements(
                    -1, mat, bs, bht, sht, st);
        }
        /* all rows in mat are now polynomials in the basis,
         * so we do not need the rows anymore */
        clear_matrix(mat); // does not reset mat->np
        clean_hash_table(sht);

        update_basis_f4(ps, bs, bht, st, mat->np);

        /* if we found a constant we are done, so remove all remaining pairs */
        if (bs->constant  == 1) {
            ps->ld  = 0;
            break;
        }

    }

    is_constant = bs->constant;

    /* reset basis data to state before starting test */
    for (i = bld; i < bs->ld; ++i) {
        free(bs->cf_32[bs->hm[i][COEFFS]]);
        bs->cf_32[bs->hm[i][COEFFS]]  = NULL;
        free(bs->hm[i]);
        bs->hm[i] = NULL;
    }
    bs->ld  = bld;
    bs->lo  = blo;

    bs->constant  = bsc;

    /* reset infolevel */
    st->info_level  = infolevel;

    free(bs->lm);
    bs->lm    = lm;
    free(bs->lmps);
    bs->lmps  = lmps;
    bs->lml   = lml;
    free(bs->red);
    bs->red   = red;

    /* *hcmp = hcm; */
    *bhtp = bht;
    *shtp = sht;

    if (st->info_level){
      if (is_constant == 1) {
        fprintf(VERBSTREAM, "yes.");
      } else {
        fprintf(VERBSTREAM, "no.");
      }
    }

    rrt1 = realtime();
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%40.2f sec\n", rrt1-rrt0);
    }

    return is_constant;
}

static inline unsigned long sum(
        const len_t * const ind,
        const len_t len)
{

    len_t i;
    unsigned long sum = 0;

    for (i = 0; i < len; i++){
        sum += ind[i];
    }
    return sum;
}

static inline len_t generate_new_basis_elements(
        ht_t **htp,
        hm_t *cqb,
        const hm_t * const oqb,
        const len_t oqb_dim,
        const len_t * const ind,
        const bs_t * const bs
        )
{
    len_t i, j;

    ht_t *ht        = *htp;
    const len_t nv  = ht->nv;
    /* the whole vector, not nv+1 slots: on a module table the component
     * sits past the variables and has to be carried along, and writing it
     * through a buffer of nv+1 slots would be writing past the end */
    const len_t evl = ht->evl;
    const deg_t * const vwt = ht->vwt;
    len_t ctr       = 0;
    exp_t *etmp     = calloc((unsigned long)evl, sizeof(exp_t));

    for (i = nv; i > 0; --i) {
        len_t slot, degree_slot;
        ht_variable_slot(ht, i-1, &slot, &degree_slot);
        const exp_t weight = vwt == NULL ? 1 : (exp_t)vwt[slot];
        while (ht->esz - ht->eld < oqb_dim-ind[nv-i]) {
            enlarge_hash_table(ht);
        }
        for (j = ind[nv-i]; j < oqb_dim; ++j) {
            memcpy(etmp, ht->ev[oqb[j]], (unsigned long)evl*sizeof(exp_t));
            if ((uint64_t)etmp[degree_slot] + weight > EXP_MAX) {
                exponent_overflow();
            }
            etmp[slot]++;
            etmp[degree_slot] += weight;
            cqb[ctr]  = check_lm_divisibility_and_insert_in_hash_table(
                            etmp, ht, bs
                            );
            if (cqb[ctr] != 0) {
                ctr++;
            }
        }
    }
    *htp  = ht;
    free(etmp);

    return ctr;
}

static inline void update_indices(
        len_t *ind,
        const hm_t * const qb,
        const len_t oqb_dim,
        const len_t cqb_dim,
        const ht_t * const ht
        )
{
    len_t i, j, k;

    const len_t nv  = ht->nv;
    const len_t dim = oqb_dim + cqb_dim;
    ind[0]  = oqb_dim;

    for (i = nv-1; i > 0; --i) {
        for (j = ind[nv-1-i]; j < dim; ++j) {
            if (ht->ev[qb[j]][ht->dv[i]] == 0) {
                ind[nv-i] = j;
                break;
            }
            for (k = i; k > 0; --k) {
                ind[nv-k] = dim;
            }
        }
    }
}

/* The standard monomials of degree at most max_deg: a basis of the
 * quotient by the lead terms of bs, which is what the saturation step
 * multiplies the saturating polynomial by.
 *
 * On a module table the quotient is that of the free module, so what is
 * enumerated is one standard monomial set per component -- m*e_c is standard
 * exactly when no lead monomial of component c, and no lead monomial of
 * component 0 (the ring, which is where a quotient ring's relations live),
 * divides it.  Each component runs the ring enumeration from its own seed
 * e_c with its own ind bookkeeping, and the answer interleaves them degree
 * by degree rather than concatenating them component by component: the
 * caller matches the multipliers it already has against this list in order
 * (see update_multipliers), so a list that grows anywhere but at its end
 * would throw away every product computed in an earlier round. */
static len_t quotient_basis(
        hm_t **qbp,
        ht_t **htp,
        const bs_t * const bs,
        const deg_t max_deg
        )
{
    if (bs->constant == 1) {
        return 0;
    }

    ht_t *ht        = *htp;
    const len_t nv  = ht->nv;
    const len_t evl = ht->evl;
    /* Seed 0 is the monomial 1 and seed c is e_c; a ring table has only the
     * first of them.  The multiplier 1 stays in the list on a module table
     * too, and for two reasons: update_multipliers matches this list against
     * the multipliers it already holds and the first of those is 1, and over
     * a quotient ring the ring part is not idle -- component 0 is where the
     * relations J live, and a dependency among the multiples of f by ring
     * monomials is an element of J : f^oo, which is in the saturation of the
     * module in every component. */
    const len_t nc  = ht->cpos != 0 ? ht->ncomp + 1 : 1;

    /* Which seeds are worth multiplying out.  Over a polynomial ring nothing
     * of component 0 is ever a lead monomial, so every ring monomial would be
     * standard and the multiples of 1 would be the whole polynomial ring:
     * rows that can never appear in a kernel, since f*g has component 0 and
     * the module has nothing there to reduce it.  The seed 1 is kept, its
     * multiples are not. */
    int ring_lms = ht->cpos == 0;
    if (ht->cpos != 0) {
        for (len_t i = 0; i < bs->lml; ++i) {
            if (ht->ev[bs->hm[bs->lmps[i]][OFFSET]][ht->cpos] == 0) {
                ring_lms = 1;
                break;
            }
        }
    }

    /* the answer */
    hm_t *qb  = NULL;
    len_t qbd = 0;

    /* per component: the standard monomials of that component in the order
     * they were appended to qb, and the ind bookkeeping that keeps
     * generate_new_basis_elements from generating any of them twice */
    hm_t **cqb  = (hm_t **)calloc((unsigned long)nc, sizeof(hm_t *));
    len_t *cqbd = (len_t *)calloc((unsigned long)nc, sizeof(len_t));
    len_t **ind = (len_t **)calloc((unsigned long)nc, sizeof(len_t *));
    hm_t *nqb   = NULL;

    if (cqb == NULL || cqbd == NULL || ind == NULL) {
        free(cqb);
        free(cqbd);
        free(ind);
        return 0;
    }

    exp_t *ev = (exp_t *)calloc((unsigned long)evl, sizeof(exp_t));

    for (len_t c = 0; c < nc; ++c) {
        ind[c] = (len_t *)calloc((unsigned long)nv, sizeof(len_t));
        memset(ev, 0, (unsigned long)evl * sizeof(exp_t));
        if (ht->cpos != 0 && c > 0) {
            /* components are 1-based, and ev[DEG] carries the degree shift
             * of the component, exactly as set_module_exponent_vector
             * writes it on the way in */
            ev[ht->cpos] = (exp_t)c;
            ev[DEG]      = (exp_t)(ht->cshift == NULL ? 0 : ht->cshift[c]);
        }
        if (ht->eld >= ht->esz) {
            enlarge_hash_table(ht);
        }
        const hi_t seed = check_lm_divisibility_and_insert_in_hash_table(
                ev, ht, bs);
        /* e_c itself is a lead monomial, so every multiple of it is one too
         * and this component contributes nothing at any degree */
        if (seed == 0) {
            continue;
        }
        cqb[c]    = (hm_t *)calloc((unsigned long)1, sizeof(hm_t));
        cqb[c][0] = seed;
        cqbd[c]   = 1;
        qb        = realloc(qb, (unsigned long)(qbd+1) * sizeof(hm_t));
        qb[qbd++] = seed;
    }
    free(ev);

    deg_t deg = 0;
    len_t added = 1; /* to enter the loop */

    while (added > 0 && deg < max_deg) {
        added = 0;
        for (len_t c = 0; c < nc; ++c) {
            if (cqbd[c] == 0 || (c == 0 && !ring_lms)) {
                continue;
            }
            nqb = realloc(nqb, (sum(ind[c], nv) + nv) * sizeof(hm_t));
            memset(nqb, 0, (sum(ind[c], nv) + nv) * sizeof(hm_t));
            const len_t nqbd = generate_new_basis_elements(
                    htp, nqb, cqb[c], cqbd[c], ind[c], bs);
            ht = *htp;
            if (nqbd == 0) {
                continue;
            }
            cqb[c] = realloc(cqb[c],
                    (unsigned long)(cqbd[c] + nqbd) * sizeof(hm_t));
            memcpy(cqb[c]+cqbd[c], nqb, (unsigned long)nqbd * sizeof(hm_t));
            update_indices(ind[c], cqb[c], cqbd[c], nqbd, ht);
            cqbd[c] +=  nqbd;
            qb  = realloc(qb, (unsigned long)(qbd + nqbd) * sizeof(hm_t));
            memcpy(qb+qbd, nqb, (unsigned long)nqbd * sizeof(hm_t));
            qbd   +=  nqbd;
            added +=  nqbd;
        }
        deg++;
    }

    for (len_t c = 0; c < nc; ++c) {
        free(cqb[c]);
        free(ind[c]);
    }
    free(cqb);
    free(cqbd);
    free(ind);
    free(nqb);

    free(*qbp);
    *qbp  = qb;
    return qbd;
}

static void update_multipliers(
        hm_t **qdp,
        ht_t **bhtp,
        ht_t **shtp,
        bs_t *sat,
        md_t *st,
        const bs_t *bs,
        const deg_t max_deg
        )
{
    len_t i, j, k;

    len_t qdim  = quotient_basis(qdp, bhtp, bs, max_deg);
    ht_t *bht   = *bhtp;
    ht_t *sht   = *shtp;

    bl_t ctr  = 0;

    check_enlarge_basis(sat, qdim, st);

    hm_t *qb  = *qdp;
    exp_t etmp[bht->evl];
    memset(etmp, 0, (unsigned long)bht->evl * sizeof(exp_t));

    /* remove elements that moved directly to kernel, i.e. monomials
     * added to the basis during the first stage of saturation
     * linear algebra */
    for (i = 0; i < sat->ld; ++i) {
        if (sat->hm[i] != NULL) {
            sat->hm[ctr] = sat->hm[i];
            sat->cf_32[ctr] = sat->cf_32[i];
            sat->hm[ctr][COEFFS]  = ctr;
            ctr++;
        }
    }
    sat->ld = ctr;

    ctr = 0;

    for (i = 0; i < sat->ld; ++i) {
        /* printf("qb[%u] = %u !=! %u (%u)\n", ctr, qb[ctr], i, sat->hm[i][MULT]); */
        while (i < sat->ld && ctr < qdim && qb[ctr] != sat->hm[i][MULT]) {
            free(sat->hm[i]);
            sat->hm[i]    = NULL;
            free(sat->cf_32[i]);
            sat->cf_32[i] = NULL;
            i++;
        }
        if (i < sat->ld) {
            sat->hm[ctr]          = sat->hm[i];
            sat->cf_32[ctr]       = sat->cf_32[i];
            sat->hm[ctr][COEFFS]  = ctr;
            ctr++;
        }
    }
    sat->lo = ctr;

    /* Here we apply the simplify idea from F4:
    * Any of these new elements is a multiple of an element
    * of lower degree already handled. Thus we can use this
    * "divisor" instead of the initial saturation element sat[0]. */
    for (i = ctr; i < qdim; ++i) {
        const hm_t m    = qb[i];
        j = sat->lo-1;
        while (j > 0 && !check_monomial_division(m, sat->hm[j][MULT], bht)) {
            j--;
        }
        for (k = 0; k < bht->evl; ++k) {
            etmp[k] = bht->ev[m][k] - bht->ev[sat->hm[j][MULT]][k];
        }
        const hi_t h      = bht->hd[m].val - bht->hd[sat->hm[j][MULT]].val;
        sat->hm[i]        = multiplied_poly_to_matrix_row(
                sht, bht, h, etmp, sat->hm[j]);
        sat->hm[i][MULT] = qb[i];
        deg_t deg = sht->hd[sat->hm[i][OFFSET]].deg;
        if (sht->nbl > 1) {
            const len_t len = sat->hm[i][LENGTH]+OFFSET;
            for (len_t l = OFFSET+1; l < len; ++l) {
                if (deg < sht->hd[sat->hm[i][l]].deg) {
                    deg = sht->hd[sat->hm[i][l]].deg;
                }
            }
        }
        sat->hm[i][DEG] = deg;
        sat->cf_32[i]    = (cf32_t *)malloc(
                (unsigned long)sat->hm[j][LENGTH] * sizeof(cf32_t));
        memcpy(sat->cf_32[i], sat->cf_32[sat->hm[j][COEFFS]],
                (unsigned long)sat->hm[j][LENGTH] * sizeof(cf32_t));
        sat->hm[i][COEFFS] = i;
    }
    /* AFTER mapping the new sat elements to sht we can map the old ones.
     * New ones may be generated by the old ones, so we have to keep the
     * monomials of the old ones in bht until all new ones are generated! */
    for (i = 0; i < sat->lo; ++i) {
        while (sht->esz - sht->eld < sat->hm[i][LENGTH]) {
            enlarge_hash_table(sht);
        }
        for (j = OFFSET; j < sat->hm[i][LENGTH]+OFFSET; ++j) {
            sat->hm[i][j] = insert_in_hash_table(bht->ev[sat->hm[i][j]], sht);
        }
    }
    /* for (i = 0; i < sht->eld; ++i) {
        printf("sht[%u] = ", i);
        for (j = 0 ; j < sht->evl; ++j) {
            printf("%u ", sht->ev[i][j]);
        }
        printf("\n");
    } */
    sat->ld = qdim;
    st->new_multipliers = sat->ld - sat->lo;

    if (sat->mltdeg < max_deg) {
        sat->mltdeg = max_deg;
    }
    *bhtp = bht;
    *shtp = sht;
}

int core_f4sat(
        bs_t *gbs,
        bs_t *gsat,
        md_t *gmd,
        int32_t*errp
        )
{
    double ct = cputime();
    double rt = realtime();

    bs_t *bs  = gbs;
    ht_t *bht = bs->ht;
    md_t *st  = gmd;

    /* global saturation data */
    len_t sat_test  = 0;
    deg_t next_deg  = 0;
    deg_t sat_deg   = 0;

    /* elements to saturate input ideal with */
    bs_t *sat   = gsat;
    /* initialize multiplier of first element in sat to be the hash of
     * the all-zeroes exponent vector. */
    if (bht->eld >= bht->esz) {
        enlarge_hash_table(bht);
    }
    memset(bht->ev[0], 0, (unsigned long)bht->evl * sizeof(exp_t));
    sat->hm[0][MULT]  = insert_in_hash_table(bht->ev[0], bht);
    sat->ld = 1;

    /* current quotient basis up to max lm degree in intermediate basis */
    hm_t *qb    = NULL;
    /* elements tracking reduction steps of tbr, being
     * added to bs if we find a linear dependency on
     * elements in tbr. They represent the multipliers
     * of the elements we saturate with. */
    /* timings for one round */
    double rrt, crt;

    /* initialize update hash table, symbolic hash table */
    ht_t *sht = initialize_secondary_hash_table(bht, st);
    st->ht    = sht;

    /* matrix holding sparse information generated
     * during symbolic preprocessing */
    mat_t *mat  = (mat_t *)calloc(1, sizeof(mat_t));

    ps_t *ps = initialize_pairset();
    st->ps   = ps;
    st->hcm  = (hi_t *)malloc(sizeof(hi_t));
    /* hashes-to-columns maps for multipliers in saturation step */
    hi_t *hcmm  = (hi_t *)malloc(sizeof(hi_t));

    int32_t round, i, j;

    st->max_gb_degree = INT32_MAX;

    /* elements of kernel in saturation step, to be added to basis bs */
    bs_t *kernel  = initialize_basis(st, NULL);

    /* reset bs->ld for first update process */
    bs->ld  = 0;
    /* move input generators to basis and generate first spairs.
     * always check redundancy since input generators may be redundant
     * even so they are homogeneous. */
    update_basis_f4(ps, bs, bht, st, st->ngens);

    /* a constant input generator spans the whole ring: no round and no
     * saturation step are needed, the latter even fails on a basis
     * without an element of positive degree */
    for (i = 0; i < (int32_t)bs->lml; ++i) {
        const exp_t * const ev = bht->ev[bs->hm[bs->lmps[i]][OFFSET]];
        for (j = 0; j < (int32_t)bht->evl && ev[j] == 0; ++j);
        if (j == (int32_t)bht->evl) {
            bs->constant = 1;
            ps->ld = 0;
            break;
        }
    }

    /* let's start the f4 rounds,  we are done when no more spairs
     * are left in the pairset */
    print_round_information_header(VERBSTREAM, st);
    round = 1;
end_sat_step:
    /* The saturation step below is what makes this f4sat rather than f4, and
     * it sits inside this loop, so a loop entered with an empty pairset would
     * return the input untouched: for (x1*x4^2, x3) : x1^oo the two generators
     * have coprime lead terms, their only S-pair is dropped by Buchberger's
     * first criterion before the first round, and the saturation -- x4^2 --
     * was never looked for.  The loop therefore runs on its own condition and
     * the F4 round is what is guarded by the pairset, so that an input which
     * is already a Gröbner basis still reaches the saturation step; the exit
     * is at the bottom, after that step has had its turn. */
    for (; !bs->constant; ++round) {
      if (ps->ld > 0) {
        rrt = realtime();
        crt = cputime();
        st->max_bht_size  = st->max_bht_size > bht->esz ?
            st->max_bht_size : bht->esz;
        st->current_rd  = round;

        /* preprocess data for next reduction round */
        select_spairs_by_minimal_degree(mat, bs, st);
        symbolic_preprocessing(mat, bs, st);
        convert_hashes_to_columns(mat, st, sht);
        sort_matrix_rows_decreasing(mat->rr, mat->nru);
        sort_matrix_rows_increasing(mat->tr, mat->nrl);
        /* linear algebra, depending on choice, see set_function_pointers() */
        linear_algebra(mat, bs, bs, st);
        /* columns indices are mapped back to exponent hashes */
        if (mat->np > 0) {
            convert_sparse_matrix_rows_to_basis_elements(
                    -1, mat, bs, bht, sht, st);
            sat_test++;
        }
        clean_hash_table(sht);
        /* add lead monomials to trace, stores hashes in basis hash
         * table which is used in all upcoming F4 runs */
        /* if (mat->np > 0) {
         *     add_lms_to_trace(trace, bs, mat->np);
         *     trace->ltd++;
         * } */
        /* all rows in mat are now polynomials in the basis,
         * so we do not need the rows anymore */
        clear_matrix(mat);

        /* check redundancy only if input is not homogeneous */
        update_basis_f4(ps, bs, bht, st, mat->np);

        if (bs->constant  == 1) {
            fprintf(VERBSTREAM, "basis is constant\n");
            ps->ld  = 0;
            break;
        }
        clean_hash_table(sht);
        print_round_timings(VERBSTREAM, st, rrt, crt);
      }

        /* saturation step starts here */
        if ((bs->mltdeg >= sat->hm[0][DEG] && sat_test != 0) || ps->ld == 0) {
        /* if (bs->mltdeg - next_deg == 0 || ps->ld == 0) { */
        /* if (sat_done == 0 && (sat_test % 3 == 0 || ps->ld == 0)) { */
            if (st->nr_kernel_elts > 0 &&
                    ps->ld == 0 &&
                    is_zero_dimensional(bs, bht) &&
                    is_already_saturated(
                        bs, sat, mat, &bht, &sht, st)) {
                break;
            }
            /* check for new elements to be tested for adding saturation
             * information to the intermediate basis */
            if (ps->ld != 0) {
                sat_deg = 2*bs->mltdeg/3;
            } else {
                /* The loop below stops one short of sat_deg, so the final
                 * pass -- the one that has to be complete, the intermediate
                 * ones being there to find what they can early -- reaches the
                 * degree of the heaviest lead monomial and not the degree
                 * below it.  For (y*u+x*v, y^2*v, u*v) : (x+y)^oo the lead
                 * monomials top out at degree 3 and y*v^2, the one element of
                 * the colon ideal that is not already in the input, is of
                 * degree 3: with the quotient basis built only through degree
                 * 2 its row was never in the kernel matrix, and what came back
                 * was the input ideal. */
                sat_deg = bs->mltdeg + 1;
            }
            len_t bld = bs->ld;

            for (deg_t ii = next_deg; ii < sat_deg; ++ii) {
                rrt  = realtime();
                crt  = cputime();
                /* printf("sat->deg %u\n", sat_deg); */
                update_multipliers(&qb, &bht, &sht, sat, st, bs, ii);
                /* check for monomial multiples of elements from saturation list */
                select_saturation(sat, mat, st, sht, bht);

                symbolic_preprocessing(mat, bs, st);

                /* It may happen that there is no reducer at all for the
                 * saturation elements, then nothing has to be done. */
                if (mat->nru > 0) {
                    if (st->info_level > 1) {
                        /* printf("kernel computation "); */
                        fprintf(VERBSTREAM, "%3u  compute kernel", sat_deg);
                    }
                    convert_hashes_to_columns_sat(mat, sat, st, sht);
                    convert_multipliers_to_columns(&hcmm, sat, st, bht);
                    sort_matrix_rows_decreasing(mat->rr, mat->nru);

                    compute_kernel_sat_ff_32(sat, mat, kernel, bs, st);

                    if (st->info_level > 1) {
                        fprintf(VERBSTREAM, "%56d new kernel elements", kernel->ld);
                        fflush(VERBSTREAM);
                    }

                    if (kernel->ld > 0) {
                        if (st->info_level > 1) {
                            fprintf(VERBSTREAM, "\n                                               ");
                        }
                        clear_matrix(mat);
                        /* interreduce kernel */
                        copy_kernel_to_matrix(mat, kernel, sat->ld);
                        /* linear algebra, depending on choice, see set_function_pointers() */
                        probabilistic_sparse_linear_algebra_ff_32(mat, kernel, kernel, st);
                        /* linear_algebra(mat, kernel, st); */
                        /* columns indices are mapped back to exponent hashes */
                        if (mat->np > 0) {
                            /* we need to use the right hcmm */
                            hi_t *tmp = st->hcm;
                            st->hcm = hcmm;
                            convert_sparse_matrix_rows_to_basis_elements_use_sht(
                                    -1, mat, bs, bs->ht, st);
                            st->hcm = tmp;
                        }

                        st->nr_kernel_elts  +=  kernel->ld;
                        sat_test  = 0;
                        free_kernel_coefficients(kernel);
                        update_basis_f4(ps, bs, bht, st, mat->np);
                        kernel->ld  = 0;
                        if (st->info_level > 1) {
                            fprintf(VERBSTREAM, "   ");
                        }
                    }
                    /* all rows in mat are now polynomials in the basis,
                     * so we do not need the rows anymore */
                    convert_columns_to_hashes(sat, st, hcmm);
                    for (i = 0; i < sat->ld; ++i) {
                        bht->hd[hcmm[i]].idx = 0;
                    }
                }
                clear_matrix(mat);

                /* move hashes for sat entries from sht back to bht */
                for (i = 0; i < sat->ld; ++i) {
                    if (sat->hm[i] != NULL) {
                        while (bht->esz - bht->eld < sat->hm[i][LENGTH]) {
                            enlarge_hash_table(bht);
                        }
                        for (j = OFFSET; j < sat->hm[i][LENGTH]+OFFSET; ++j) {
                            sat->hm[i][j] = insert_in_hash_table(
                                    sht->ev[sat->hm[i][j]], bht);
                        }
                        deg_t deg = bht->hd[sat->hm[i][OFFSET]].deg;
                        if (st->nbl > 1) {
                            const len_t len = sat->hm[i][LENGTH]+OFFSET;
                            for (j = OFFSET+1; j < len; ++j) {
                                if (deg < bht->hd[sat->hm[i][j]].deg) {
                                    deg = bht->hd[sat->hm[i][j]].deg;
                                }
                            }
                        }
                        sat->hm[i][DEG] = deg;
                    }
                }
                clean_hash_table(sht);

                print_sat_round_timings(VERBSTREAM, st, rrt, crt);
                if (bld != bs->ld) {
                    next_deg  = ii;
                    goto end_sat_step;
                }
            }
            next_deg  = sat_deg;
        }
        /* the saturation step above adds to the pairset when it finds
         * anything, so an empty one here means there is nothing left to do */
        if (ps->ld == 0) {
            break;
        }
    }
    print_round_information_footer(VERBSTREAM, st);
    /* remove possible redudant elements */
    final_remove_redundant_elements(bs, st, bht);

    /* reduce final basis? */
    if (st->reduce_gb == 1) {
        /* note: bht will become sht, and sht will become NULL,
         * thus we need pointers */
        reduce_basis(bs, mat, st);
    }
    st->f4_rtime = realtime() - rt;
    st->f4_ctime = cputime() - ct;

    get_and_print_final_statistics(VERBSTREAM, st, bs);
/*     printf("basis has  %u elements.\n", bs->lml);
 *
 *     for (i = 0; i < bs->lml; ++i) {
 *         for (j = 0; j < bht->nv; ++j) {
 *             printf("%u ", bht->ev[bs->hm[bs->lmps[i]][OFFSET]][j]);
 *         }
 *         printf("\n");
 *     } */

    /* free and clean up */
    free(hcmm);
    free(qb);

    free_basis_elements(sat);
    free_basis_without_hash_table(&sat);
    free_basis(&kernel);
    /* note that all rows kept from mat during the overall computation are
     * basis elements and thus we do not need to free the rows itself, but
     * just the matrix structure */
    free(mat);
    if (st->ht != NULL) {
        free_hash_table(&st->ht);
    }
    if (st->ps != NULL) {
        free_pairset(&st->ps);
    }

    return 1;
}
