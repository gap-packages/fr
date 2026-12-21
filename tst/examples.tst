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

#
gap> STOP_TEST("examples.tst");
