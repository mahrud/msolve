-- Macaulay2 references for the resolution tests over ZZ/32003.
-- Run from the source root with M2 --script test/neogb/res/res_reference.m2.

needsPackage "Complexes";

p = 32003;
R = ZZ/p[x,y,z,w];
Q = ZZ/p[x,y,z];

-- ---------------------------------------------------------------------
-- Frame ranks: what export_module_frame reports, and what the resolution
-- must reproduce level by level and degree by degree.  Macaulay2 prints
-- these with the rows indexed by the slanted degree, degree minus level.
-- ---------------------------------------------------------------------

use Q;
print "-- Koszul (x,y,z): res(..., Nonminimal)";
print betti res(ideal(x,y,z), Strategy => Nonminimal);

scan({ideal(x^2,x*y,y^3), ideal(x*y,x*z,y*z),
      ideal(x^2*y,x*y^2,x*z^2,y^2*z), ideal(x^2+y^2+z^2,x*y+x*z+y*z),
      ideal(x^3+y^3+z^3,x^2*y,x*y^2)}, I -> (
    print I;
    print betti res(I, Strategy => Nonminimal)));

use R;
Itc = ideal(x*z-y^2, x*w-y*z, y*w-z^2);
print "-- twisted cubic";
print betti res(Itc, Strategy => Nonminimal);

use Q;
Jq = ideal(x^2+y*z, y^2+x*z, z^2+x*y);
print "-- three quadrics: minimal is 1,3,3,1 but the frame is 1,6,8,3";
print betti res(Jq, Strategy => Nonminimal);
print betti res Jq;

use R;
A = matrix{{x,y,z},{y,z,w}};
print "-- catalecticant cokernel";
print betti res(coker A, Strategy => Nonminimal);

B = matrix{{x^2, y^2}, {z, w}};
print "-- coker {{x2,y2},{z,w}}, with the second row in degree one";
print betti res(coker(map(R^{0,-1}, R^{-2,-2}, B)), Strategy => Nonminimal);

use Q;
print "-- m^3 in three variables";
print betti res(ideal flatten entries basis(3, Q), Strategy => Nonminimal);

-- ---------------------------------------------------------------------
-- Compare the syzygies of the supplied columns with those of the
-- Gröbner basis. For the twisted cubic the module basis contains
-- one more element than a minimal generating set.
-- ---------------------------------------------------------------------

use Q;
print "-- syz of (x,y,z): the three Koszul relations";
print syz gens ideal(x,y,z);

use R;
print "-- syz of the catalecticant: the signed maximal minors";
print syz A;

print "-- syz of the twisted cubic generators: Macaulay2 gives 2 columns,";
print "-- msolve's graph module gives a Gröbner basis with 3";
print betti syz gens Itc;
print syz gens Itc;

use Q;
print "-- syz of the three quadrics: Macaulay2 gives 3, msolve gives 4";
print betti syz gens Jq;

-- ---------------------------------------------------------------------
-- Minimal Betti numbers and Hilbert information.
--
-- What export_module_betti reports, in the same (level, degree, value)
-- form the frame tables above use.  The interesting rows are the ones
-- where this differs from the frame: three quadrics minimalize 1,6,8,3
-- down to 1,3,3,1 and the catalecticant 2,6,5,1 down to 2,3,1.
--
-- poincare is the numerator of the Hilbert series over (1-T)^nv, which
-- the engine gets from the *frame* alone -- no field arithmetic at all --
-- and which the C test recovers from the minimal table as a check
-- that the rank corrections landed at the right level and degree.
-- ---------------------------------------------------------------------

report = (name, M) -> (
    print("== " | name);
    print("   minimalBetti : " | toString new HashTable from minimalBetti M);
    print("   poincare     : " | toString poincare M);
    print("   pdim         : " | toString pdim M);
    print("   regularity   : " | toString regularity M);
    print("   dim          : " | toString dim M);
    print("   degree       : " | toString degree M);
    );

use Q;
report("koszul (x,y,z)", Q^1/ideal(x,y,z));
report("(x2,xy,y3)", Q^1/ideal(x^2,x*y,y^3));
report("three quadrics", Q^1/Jq);
report("m^3 in 3 vars", Q^1/ideal flatten entries basis(3,Q));
report("degree 4 monomials in x,y", Q^1/ideal(x^4,x^3*y,x^2*y^2,x*y^3,y^4));

use R;
report("twisted cubic", R^1/Itc);
report("catalecticant cokernel", coker A);
report("shifted coker {{x2,y2},{z,w}}",
    coker(map(R^{0,-1}, R^{-2,-2}, B)));

-- Six random cubics in four variables.  Every smaller example has scalar
-- blocks whose pivots are plus or minus one, so the rank extraction gets
-- away without normalizing its pivot rows; this one does not, and is the
-- only check in the resolution tests that catches that.
S = ZZ/p[x_1..x_4];
Icub = ideal(
     3277*x_2*x_3^2 + 10825*x_1*x_2*x_4 + 23704*x_2^2*x_4,
    22284*x_1*x_4^2 + 19561*x_1*x_2*x_3 + 23260*x_1*x_2^2,
    19176*x_1*x_3*x_4 + 20404*x_2*x_3*x_4 + 27057*x_1*x_4^2,
     3298*x_1^2*x_2 + 4024*x_1*x_3^2 + 8445*x_1^2*x_4,
     1838*x_1*x_3^2 + 10295*x_1*x_2*x_3 + 1669*x_1^2*x_4,
    12895*x_3*x_4^2 + 14444*x_1*x_2*x_3 + 10377*x_1^2*x_3);
report("six generic cubics", S^1/Icub);
print("   frame        : " | toString new HashTable from
    betti res(S^1/Icub, Strategy => Nonminimal));

-- ---------------------------------------------------------------------
-- The frame is a *nonminimal* resolution, so Hilbert's syzygy theorem
-- does not bound its length.  Macaulay2 truncates at nv by default, which
-- hides this; raise LengthLimit and both engines agree that the frame of
-- (z, y^2, x^2 y, x^3) reaches level four in three variables.
--
-- The same examples pin down the one free choice in the frame, the order
-- of a block: degree ascending and then monomial order *descending*, per
-- res-f4-computation.cpp's sort(1, -1) and the PreElementSorter of
-- res-schreyer-frame.cpp.  Flipping it gives 1,3,2 for the first ideal
-- below and 1,4,6,4,1 for the third, neither of which is what Macaulay2
-- reports.
-- ---------------------------------------------------------------------

use Q;
for I in {ideal(z^2, y^2*z, y^3),
          ideal(z, y^2, x^2*y, x^3),
          ideal(z, y^3, x*y^2, x^2)} do (
    print("-- " | toString I);
    print betti res(I, Strategy => Nonminimal, LengthLimit => 8);
    );

-- Compare the same resolution computed from opposite ends.
-- A change of module order can change the nonminimal ranks.

needsPackage "Msolve";

-- Compare scalar rank extraction with a minimized complex.
rawM2 = value Core#"private dictionary"#"raw";
rawMsolveMinimalBetti = value Core#"private dictionary"#"rawMsolveMinimalBetti";
unpackMsolveBetti = value Msolve#"private dictionary"#"unpackMsolveBetti";

reportResolution = (name, M) -> (
    C := msolveResolution M;
    n := length C;
    frees := apply(n+1, i -> C_i);
    -- top down, which makes the differential driver fill in a prefix
    diffs := new MutableHashTable;
    scan(reverse toList (1 .. n), j -> diffs#j = C.dd_j);
    -- and again bottom up, which must be identical
    C2 := msolveResolution M;
    sameUpDown := all(1 .. n, j -> diffs#j == C2.dd_j)
        and frees == apply(n+1, i -> C2_i);
    print("-- " | name);
    print("   ranks        : " | toString apply(frees, numgens));
    print("   degrees      : " | toString apply(frees, F -> flatten degrees F));
    print("   d o d = 0    : " | toString all(2 .. n, j -> diffs#(j-1) * diffs#j == 0));
    print("   exact        : " | toString all(2 .. n, j -> ker diffs#(j-1) == image diffs#j));
    print("   resolves M   : " | toString (image diffs#1 == image M));
    print("   order free   : " | toString sameUpDown);
    print("   M2 nonminimal: " | toString new HashTable from
        betti res(coker M, Strategy => Nonminimal, LengthLimit => 8));
    minC := betti minimize complex C;
    print("   minimal      : " | toString new HashTable from minC);
    print("   = M2 minimal : " | toString (minC == minimalBetti coker M));
    print("   = rank extr. : " | toString (minC ==
            unpackMsolveBetti rawMsolveMinimalBetti(rawM2 M, 0, 1, 0)));
    );

use Q;  -- ZZ/p[x,y,z]
reportResolution("(z, y^2, x^2 y, x^3), whose frame runs past nv",
    gens ideal(z, y^2, x^2*y, x^3));
reportResolution("a rank two module with a shifted row",
    map(Q^{0,-1}, Q^{-2,-2}, {{x^2, y^2}, {z, 0}}));

use R;  -- ZZ/p[x,y,z,w]
reportResolution("the twisted cubic",
    gens minors_2 matrix {{x,y,z}, {y,z,w}});

-- LengthLimit truncates the frame, and the differentials below the cut
-- are the same ones the untruncated computation reports
Ctr = msolveResolution(ideal(z, y^2, x^2*y, x^3), LengthLimit => 2);
print("-- truncated at level 2: ranks " | toString apply(1 + length Ctr, i -> numgens Ctr_i));

-- Compare the heft and multigraded tables for the graded C tests.
-- For P^1 x P^1 two multidegrees contribute to the same heft degree.

reportGraded = (name, M) -> (
    C := res M;
    print("-- " | name);
    print("   betti        : " | toString betti C);
    print("   multigraded  : " | toString (multigraded betti C));
    print("   poincare     : " | toString poincare M);
    print("   pdim/reg     : " | toString pdim M | " " | toString regularity M);
    print("   dim/degree   : " | toString dim M | " " | toString degree M);
    );

-- weighted: deg x = 1, deg y = 2, deg z = 3
Rw = ZZ/p[x,y,z, Degrees => {1,2,3}];
reportGraded("weighted (1,2,3), I = (x^2 y, y z, x z)",
    Rw^1/ideal(x^2*y, y*z, x*z));

-- the same ring, but an ideal whose *order* depends on the weights: these
-- two are weighted homogeneous of degrees 8 and 6 and are not homogeneous
-- at all for the standard grading, so the weights decide which term leads
Iw = ideal(y^4 - x^5*z, z^2 - x^2*y^2);
print("-- weighted-homogeneous? " | toString isHomogeneous Iw
    | ", standard-homogeneous? false");
print("   gb lead terms: " | toString leadTerm gens gb Iw);
reportGraded("weighted (1,2,3), I = (y^4 - x^5 z, z^2 - x^2 y^2)", Rw^1/Iw);

-- multigraded: P^1 x P^1
Tm = ZZ/p[a,b,c,d, Degrees => {{1,0},{1,0},{0,1},{0,1}}];
reportGraded("P^1 x P^1, J = (ac, bd, ad)", Tm^1/ideal(a*c, b*d, a*d));
reportGraded("P^1 x P^1, N = coker [ac  bd]", coker matrix{{a*c, b*d}});

-- Torsion has no Macaulay2 counterpart: its degree monoid is ZZ^r with no
-- torsion, so the reference for res_test_torsion_betti is by hand.  With
-- R = k[x,y] graded by ZZ (+) ZZ/2, deg x = (1,0) and deg y = (1,1), the
-- heft ignores the torsion and I = (x^2, xy) has both generators in heft
-- degree 2 -- but in multidegrees (2,0) and (2,1).  The syzygy
-- y*x^2 - x*(xy) sits in (3,1).  The heft table below is what Macaulay2
-- does see, over the ungraded ring, and the multigraded refinement of it
-- is what msolve adds.
use Q;
print("-- torsion reference: ZZ (+) ZZ/2 on k[x,y], I = (x^2, xy)");
print("   heft table (Macaulay2, standard grading): "
    | toString betti res (Q^1/ideal(x^2, x*y)));
print("   multigraded (by hand): level 1 in (2,0) and (2,1), level 2 in (3,1)");
