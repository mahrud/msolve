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

#endif
