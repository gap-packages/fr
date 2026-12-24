#############################################################################
##
#W  comparison.tst                 FR Package
##
#############################################################################
##
##  This file tests operations that mix group FR elements and Mealy
##  elements.
##
#############################################################################

gap> START_TEST("fr:comparison");

# comparison of group FR elements with Mealy elements
gap> D := FRGroup("a=(1,2)","b=<a,b>");;
gap> C := FRGroup("t=<,t>[2,1]");;
gap> tau := FRElement([[[D.2,1],[1]]],[()],[1]);;
gap> SetInfoLevel(InfoFR,0); # no messages on converted arguments
gap> x := D.1^tau*D.2^tau;;
gap> x = C.1;
true
gap> x < C.1 or C.1 < x;
false
gap> IsGroupFRElement(x*C.1) and IsOne(C.1^-1*x);
true
gap> IsSubgroup(D,C);
false
gap> IsSubgroup(D^tau,C);
true

# Mealy elements that are not invertible, or compared with a monoid element
gap> m := MealyElement([[1,1]],[[1,1]],1);;
gap> g := AsGroupFRElement(C.1);;
gap> m = g or g = m;
false
gap> s := AsMonoidFRElement(m);;
gap> m = s and s = m;
true
gap> IsOne(m*s) or m*s <> m or s*m <> m;
false

# membership in a bounded group, for words in elements outside of the group
gap> x^2 = C.1^2;
true
gap> List([x,x^2,x^-3,D.1^tau*x*D.1^tau],y->y in C);
[ true, true, true, true ]
gap> List([D.1^tau,D.1^tau*x,tau,D.2],y->y in C);
[ false, false, false, false ]
gap> Index(D^tau,C);
2
gap> SetInfoLevel(InfoFR,1);

#
gap> STOP_TEST("comparison.tst");
