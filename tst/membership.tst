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

# full self-similar groups, monoids and semigroups
gap> g := FullSCGroup([1..3]);;
gap> IsSubgroup(g,GuptaSidkiGroup);
true
gap> g := FullSCGroup([1..3],Group((1,2,3)));;
gap> IsSubgroup(g,GuptaSidkiGroup);
true
gap> IsSubgroup(g,HanoiGroup(3));
false
gap> IsSubgroup(FullSCGroup([1..2],IsFinitaryFRElement),GrigorchukGroup);
false
gap> g := FullSCMonoid([1..2]);
FullSCMonoid([ 1 .. 2 ])
gap> IsSubset(g,FullSCGroup([1..2]));
true
gap> IsSubset(FullSCGroup([1..2]),g);
false
gap> IsSubset(g,GrigorchukGroup);
true
gap> g := FullSCSemigroup([1..3]);
FullSCSemigroup([ 1 .. 3 ])
gap> h := FullSCSemigroup([1..3],Semigroup(Transformation([1,1,1])));;
gap> Size(h);
1
gap> IsSubset(g,h);
true
gap> IsSubset(h,FullSCGroup([1..3],Group(())));
false
gap> g = FullSCMonoid([1..3]);
true
gap> Size(TopVertexTransformations(FullSCMonoid([1..3])));
27
gap> Size(VertexTransformations(FullSCMonoid([1..3])));
27

#
gap> STOP_TEST("membership.tst");
