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

/* Module Gröbner bases, syzygies and free resolutions. */

#ifndef GB_RES_H
#define GB_RES_H

#include "data.h"
#include "order.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Grading by a free abelian group with optional cyclic torsion factors.
 * The caller owns these arrays.  NULL selects the standard grading. */
typedef struct res_grading_t res_grading_t;
struct res_grading_t
{
    int32_t r;           /* rank of the free part of A                   */
    int32_t nt;          /* number of torsion factors                    */
    const int32_t *tord; /* nt orders, each >= 2; NULL iff nt == 0       */
    const int32_t *degs; /* (r+nt) x nv, column major: entries
                          * [j*(r+nt), (j+1)*(r+nt)) are deg(x_j), free
                          * part first then torsion residues             */
    const int32_t *heft; /* r entries with heft . deg(x_j) > 0 for every
                          * j; NULL means the all ones vector            */
};

/* The number of int32 slots one degree of this grading occupies, which is
 * how many entries per row the row_degs argument of every entry point
 * carries and how many per generator res_comp_multidegrees writes.  A NULL
 * grading is the standard one and reports 1. */
int32_t res_grading_len(
        const res_grading_t * const g
        );

#define RES_MTAB_MAXLEN 64  /* slots the inline degshift holds */

#ifdef __cplusplus
}
#endif

#endif /* GB_RES_H */
