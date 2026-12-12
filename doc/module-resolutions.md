# Module Gröbner bases and resolutions

The C interface in `msolve/neogb/res.h` accepts a sparse matrix by
columns. Supply one term count per column, one coefficient and component
per term, and one exponent per variable per term. Input components run
from 1 through the number of ambient rows. The columns generate the
submodule. The resolution and Betti routines resolve its cokernel.

| Entry point | Result |
| --- | --- |
| `export_module_f4` | Gröbner basis in the chosen module order |
| `export_module_f4_blocks` | Module basis for a weighted block order |
| `export_module_frame` | Ranks by level and degree of the Schreyer frame |
| `export_module_resolution` | Sparse differentials, or syzygies of the supplied columns |
| `export_module_minimal_resolution` | Sparse matrices of the complete minimal graded resolution |
| `export_module_input_resolution` | Bounded sequence of differentials starting with the supplied matrix |
| `export_module_betti` | Graded Betti numbers and Hilbert invariants |

Pass a null grading for the standard grading. For a grading by a free
abelian group with optional cyclic torsion factors, give the degree of
each variable and the shifts of the ambient rows in the same coordinates.
The heft is an integer linear form on the free part that assigns every
variable a positive weight. A degree limit applies to the heft degree of
homogeneous input, including the row shifts.

The Schreyer frame records leading terms. Its ranks give a nonminimal
Betti table and can extend beyond the number of variables. Request a
minimal table to cancel the ranks of the scalar parts of the
differentials. The Hilbert numerator uses the alternating sum of frame
ranks. In the heft grading the denominator of the Hilbert series is the
product of `1 - t^w` over the variable weights `w`.

For a standard graded ideal with squarefree quadratic initial ideal
in at most 63 variables, full frame and Hilbert queries can count
the branches of the frame without storing the individual generators.

On a one-shot minimal Betti query with verification off, msolve also
tests for the symmetries of Plücker coordinates. It tries variables
indexed by the k-subsets of an n-element set in colexicographic order
or its reverse. The reduced basis must be homogeneous for the subset
weights, and signed adjacent transpositions must preserve the ideal
over the given field. The minimal Betti numbers are then constant on
each orbit of weights, even when the frame ranks differ. This can
reduce many scalar rank computations to one. The ranks are still
computed in the input characteristic. On a complete frame the code
can also use duality if it certifies that the quotient is Gorenstein.
The packed weights require at most 63 variables and enough bits for
each coordinate and a guard bit. If the checks fail, msolve uses the
ordinary rank computation.

The [weight orbit manuscript](weight-orbits/weight-orbits.tex) proves
the rank bounds and works out the first three levels of Gr(3,7) over
the integers. Its [companion program](weight-orbits/verify.py) recovers
the gradings and signed permutations directly from the equations for
Gr(3,7) and two small diagonals in products of projective spaces.
Run it with `python3 doc/weight-orbits/verify.py` (Python 3.9 or later).

Use a positive `max_level` to request an exact prefix of the table.
The Betti computation still needs a frame through the following level.
Requesting the differential matrices or exact verification computes
the corresponding full differentials.

Use `export_module_minimal_resolution` to obtain the matrices of a
minimal resolution over a polynomial ring. It accepts the same
homogeneous sparse presentation as the nonminimal export, with at
least one column and at least one term per column. It computes the full
Schreyer complex, then cancels invertible scalar entries between
generators of the same multidegree. The remaining differentials have entries in the ideal of
the variables. Cancellation can change the basis and rank of the
presentation target `F_0`. The degree array contains the full
multidegree of each surviving generator in the input coordinates, with
torsion coordinates reduced to their canonical residues. Release the
arrays with `free_module_resolution_result_data`. The level count
distinguishes a successful result with zero terms from failure.

Use `res_comp_new` to read several differentials from the same frame
or to query Betti tables with `res_comp_betti`. The handle computes
earlier levels as needed and retains them for subsequent calls. Release the handle with `res_comp_free`, and release
each exported array with its matching result-data function. The public
header specifies the layout and ownership of each result.

Run the Macaulay2 reference examples from the project root with
`M2 --script test/neogb/res/res_reference.m2`.

## Quotient rings and saturation

To compute a basis or input syzygies over `S/J`, pass the generators of
`J` as a `res_quot_t`. They use the same flat coefficient and exponent
arrays as the module input. Each ring relation acts in every component,
so supply it once. The result omits the ring relations themselves. For
example, over `k[x]/(x²)` the single generator `x` has the relation
`x · x = 0`. The frame, resolution-handle and Betti entry points take
input over a polynomial ring.

Use `export_module_input_resolution` to continue taking kernels over
`S/J`. Supply a positive maximum homological level. The first
differential keeps the supplied columns and each subsequent differential
generates the kernel of the previous one. The result reports whether the
last kernel vanishes or the bound cut off a further differential. For
example, resolving the residue field over `k[x]/(x²)` gives one copy of
the ring per level and multiplication by `x` at every step. Pass a null
quotient to use the same procedure over a polynomial ring. The output
keeps full multidegrees in the supplied grading, including row shifts.
Supply the source degrees when the input includes a column with no terms.

For a basis of the saturation `M : f^∞`, pass a single nonzero
polynomial as a `res_sat_t` to `export_module_f4sat`. Its terms have no
component. Saturation uses a single order block and a prime characteristic
strictly between 2^16 and 2^31. An optional quotient describes the ambient
ring in the same way as for a module basis.
