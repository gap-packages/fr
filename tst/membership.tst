#############################################################################
##
#W  membership.tst                 FR Package
##
#############################################################################
##
##  This file tests membership in FR monoids and semigroups, and full
##  self-similar groups, monoids and semigroups.
##
#############################################################################

gap> START_TEST("fr:membership");

# membership in FR monoids and semigroups, and their identity
gap> m := FRMonoid("s=(1,2)","f=<s,f>[1,1]");;
gap> ForAll([m.1,m.2,m.1*m.2,One(m)],x->x in m);
true
gap> s := FRSemigroup("f0=<f0,f0>(1,2)","f1=<f1,f0>[2,2]");;
gap> s.1*s.2 in s;
true
gap> IsOne(One(s));
true
gap> s := FRSemigroup("a=<a,a>[1,1]");;
gap> s.1 in s;
true
gap> One(s);
fail

#
gap> STOP_TEST("membership.tst");
