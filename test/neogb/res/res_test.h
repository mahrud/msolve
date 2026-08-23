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

#ifndef RES_TEST_H
#define RES_TEST_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../../src/neogb/f4.h"
#include "../../../src/neogb/res.h"
#include "../../../src/msolve/streams.h"

#define RES_FC 32003
#define RES_STRATEGY(order) (&(const res_strat_t){.base = (order)})

extern int res_test_failures;
#define RES_CHECK(condition, message) do {                             \
    if (!(condition)) {                                                \
        fprintf(ERRSTREAM, "%s:%d: %s\n", __FILE__, __LINE__, message); \
        ++res_test_failures;                                          \
    }                                                                 \
} while (0)

/* --- stopping conditions --------------------------------------------- *
 *
 *  res_stop_t, one field at a time.  The references here are msolve's own
 *  untruncated answers rather than tables, so the tests stay honest if the
 *  corpus examples move; what is hard coded is only the *relation* between
 *  a truncated run and a complete one, which is the contract.
 * --------------------------------------------------------------------- */
typedef struct res_mgb_t res_mgb_t;
struct res_mgb_t
{
    int32_t  bld;
    int32_t *blen;
    int32_t *bexp;
    int32_t *bcomp;
    int32_t *bcf;
    int64_t  nterms;
};

int64_t res_run_module_gb(
        res_mgb_t *g,
        const int32_t *lens,
        const int32_t *exps,
        const int32_t *comps,
        const int32_t *cfs,
        const int32_t *row_degs,
        const int32_t nv,
        const int32_t nrows,
        const int32_t ngens,
        const res_grading_t * const grading,
        const res_stop_t * const stop,
        const res_quot_t * const quot
        );

void res_free_module_gb(
        res_mgb_t *g
        );

int64_t res_gb_offset(
        const res_mgb_t * const g,
        const int32_t k
        );

int res_gb_elements_agree(
        const res_mgb_t * const x,
        const int32_t a,
        const res_mgb_t * const y,
        const int32_t b,
        const int32_t nv
        );

#endif
