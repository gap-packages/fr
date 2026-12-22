gap> START_TEST("fr:algebra");

# nil elements of a linear algebra
gap> a := GrigorchukThinnedAlgebra(2);;
gap> x := a.1+One(a);;
gap> IsNilElement(x);
true
gap> Nillity(x);
2
gap> STOP_TEST("algebra.tst");
