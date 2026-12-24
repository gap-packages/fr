#############################################################################
##
#W  examples.tst                   FR Package
##
#############################################################################
##
##  This file tests small bugs found by running the manual examples.
##
#############################################################################

gap> START_TEST("fr:examples");

# FRElement with a free group and an integer as initial state
gap> f := FreeGroup("tau","tau1");;
gap> trans := [[One(f),f.1],[One(f),f.1]];;
gap> FRElement(f,trans,[(1,2),()],1) = FRElement(f,trans,[(1,2),()],f.1);
true

# GuessMealyElement for a permutation
gap> x := GrigorchukGroup.2;;
gap> IsPerm(Activity(x,6));
true
gap> GuessMealyElement(Activity(x,6),2,6) = x;
true
gap> GuessMealyElement(Activity(x,5),2,5);
fail

# IsInvertible for monoid and semigroup machines
gap> IsInvertible(FRMachine([[[],[]]],[[1,1]]));
false
gap> f := FreeMonoid(1);;
gap> IsInvertible(FRMachine(f,[[One(f),f.1]],[(1,2)]));
true
gap> f := FreeSemigroup(1);;
gap> IsInvertible(FRMachine(f,[[f.1,f.1]],[[2,2]]));
false

# WordGrowth accepts the documented option "indet"
gap> p := WordGrowth(GrigorchukGroup,rec(limit:=4,indet:=true));;
gap> CoefficientsOfUnivariatePolynomial(p);
[ 1, 4, 6, 12, 17 ]

# Display for VH groups
gap> g := VHGroup([[1,1,-2,-1],[1,2,-3,-2],[2,1,-3,-1],
>                  [2,2,-2,-2],[3,1,-1,-2],[3,2,-1,-1]]);
<VH group on the generators [ a1, a2, a3 | b1, b2 ]>
gap> Display(g);
generators = [ a1, a2, a3, b1, b2 ]
relators = [
 a1*b1*a2^-1*b1^-1,
 a1*b2*a3^-1*b2^-1,
 a2*b1*a3^-1*b1^-1,
 a2*b2*a2^-1*b2^-1,
 a3*b1*a1^-1*b2^-1,
 a3*b2*a1^-1*b1^-1 ]

#
gap> STOP_TEST("examples.tst");
