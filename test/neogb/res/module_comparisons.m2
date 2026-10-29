-- Run with M2 --script test/neogb/res/module_comparisons.m2.
needsPackage "Msolve";
R = ZZ/32003[x,y,z,w];
A = matrix {{x,y,z},{y,z,w}};
G = msolveGB A;
assert(image G == image A);
assert(image leadTerm G == image leadTerm gens gb A);

-- Compare Betti numbers over the Cox ring of a smooth toric threefold.
needsPackage "NormalToricVarieties";
Y = smoothFanoToricVariety(3, 10, CoefficientRing => ZZ/101);
S = ring Y;
N = truncate({4,4,4}, S^2);
nativeTable = minimalBetti N;
setupMsolve();
-- Native minimalBetti stores the heft in its singly graded degree vector.
byHeft = applyKeys(nativeTable, k -> (k#0, first k#1), plus);
engineTable = applyKeys(minimalBetti N, k -> (k#0, k#2), plus);
assert(#engineTable == #byHeft and all(keys byHeft, k ->
    engineTable#?k and engineTable#k == byHeft#k));
