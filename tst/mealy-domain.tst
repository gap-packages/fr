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

# permutations as output over an alphabet given by a domain
gap> n := MealyMachine(Domain([11,12]),[[3,2],[3,1],[3,3]],[(1,2),(),()]);;
gap> 11^FRElement(n,1);
12
gap> [11,11,12]^FRElement(n,1);
[ 12, 11, 12 ]
gap> Display(n);
   |  11     12   
---+------+------+
 a | c,12   b,11  
 b | c,11   a,12  
 c | c,11   c,12  
---+------+------+

# Correspondence of a Mealy machine converted to integer format
gap> g := Group((1,2));;
gap> Correspondence(AsIntMealyMachine(MealyMachine(g,g,\*,\*)));
[ 1, 2 ]

#
gap> STOP_TEST("mealy-domain.tst");
