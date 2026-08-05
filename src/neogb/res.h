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

/* The base order compares terms in the ambient module (POT or TOP).
 * pos selects the direction of the component comparison. Higher levels
 * use the Schreyer order induced by the preceding differential.
 *
 * Frame, Betti and resolution computations with a Schreyer frame also
 * accept RES_MORD_AUTO. For linear presentations of equigenerated modules
 * this can choose TOP when it makes the input interreduced. Otherwise it
 * uses POT. The choice can change the nonminimal ranks and matrices.
 * Ordinary Gröbner bases and syzygies of the input require a fixed order. */
typedef enum {
    RES_POS_DOWN = 0, /* smaller component index is the larger monomial */
    RES_POS_UP   = 1  /* larger component index is the larger monomial  */
} res_mpos_t;

typedef enum {
    RES_LIFT_SCHREYER = 0 /* levels above 0 carry the order level 0 induces */
} res_mlift_t;

typedef struct res_strat_t res_strat_t;
struct res_strat_t
{
    int32_t base; /* res_mord_t  */
    int32_t pos;  /* res_mpos_t  */
    int32_t lift; /* res_mlift_t */
    /* Ignore row shifts in the term order while grading with them. */
    int32_t ungraded_order;
};

/* Default strategy for a NULL argument, with position over term,
 * smaller components first and Schreyer order above level zero. */
res_strat_t res_strat_default(
        void
        );

/* Use the requested base order and the remaining defaults. */
res_strat_t res_strat_of_order(
        const int32_t module_order
        );

/* Check a strategy for a resolution (for_resolution != 0) or a module
 * Gröbner basis. Only the former accepts RES_MORD_AUTO, and only the
 * latter accepts ungraded_order. Returns 0 when the strategy is usable
 * and reports the reason on stderr otherwise. */
int res_strat_check(
        const res_strat_t * const s,
        const int for_resolution
        );

/* Return a strategy name such as "pot-down-schreyer" in static storage. */
const char *res_strat_name(
        const res_strat_t * const s
        );

/* Optional bounds on module bases and input syzygies.
 * max_degree is a multidegree in the caller's grading. Its heft bounds
 * the degrees of homogeneous input generators and S-pairs. Weighted
 * orders must use the same variable weights as the grading heft.
 * syz_limit stops after finding the requested number of input syzygies.
 * syz_rows projects each exported syzygy onto its first syz_rows
 * coordinates and drops zero columns. This projection can have nonzero
 * composite with the corresponding columns of the input matrix.
 * NULL requests the complete result. */
typedef struct res_stop_t res_stop_t;
struct res_stop_t
{
    const int32_t *max_degree; /* res_grading_len entries, or NULL */
    int32_t        syz_limit;  /* <= 0 means no limit  */
    int32_t        syz_rows;   /* <= 0 means all rows  */
};

/* Everything, i.e. what a NULL res_stop_t means. */
res_stop_t res_stop_none(
        void
        );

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
