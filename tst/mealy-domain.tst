#############################################################################
##
#W  mealy-domain.tst               FR Package
##
#############################################################################
##
##  This file tests Mealy machines whose alphabet is a domain.
##
#############################################################################

gap> START_TEST("fr:mealy-domain");

# action on sequences over an alphabet given by a domain
gap> g := Group((1,2));;
gap> n := MealyMachine(g,g,\*,\*);;
gap> (1,2)^FRElement(n,(1,2));
()
gap> [(1,2),()]^FRElement(n,());
[ (1,2), (1,2) ]
gap> [(1,2),()]^FRElement(n,(1,2));
[ (), () ]
gap> m := MealyMachine(Domain([[1],[2]]),[[1,2],[2,1]],[[2,1],[1,2]]);;
gap> [1]^FRElement(m,1); # a letter that is a list
[ 2 ]
gap> [[1],[2],[2]]^FRElement(m,1);
[ [ 2 ], [ 1 ], [ 2 ] ]

#
gap> STOP_TEST("mealy-domain.tst");
