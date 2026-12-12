-- Gr(k,n) is Grassmannian(k-1,n-1) in Macaulay2.
debug Core
needsPackage "Msolve"
debug Msolve

checkBetti = (k,n,p,L) -> (
    I := Grassmannian(k-1,n-1,CoefficientRing => ZZ/p);
    g := raw gens I;
    h := rawMsolvePoincare(g, 1, 0);
    assert(h === raw poincare I);
    b := rawMsolveMinimalBetti(g, L, 1, 0);
    assert(b =!= null);
    unpackMsolveBetti b)

-- The ranks depend on the characteristic, even for the first syzygies.
B = checkBetti(3,7,2,3)
assert(B#(2,{4},4) == 28 and B#(3,{5},5) == 3472)
B = checkBetti(3,7,3,3)
assert(not B#?(2,{4},4) and B#(3,{5},5) == 4039)
B = checkBetti(3,7,32003,4)
assert(B#(3,{5},5) == 3332 and B#(4,{6},6) == 54880)
assert(B == checkBetti(4,7,32003,4))

-- A zero length limit asks for the entire table.
scan({(2,7),(3,6)}, (k,n) -> (
    I := Grassmannian(k-1,n-1,CoefficientRing => ZZ/32003);
    assert(checkBetti(k,n,32003,0) == minimalBetti I)))
