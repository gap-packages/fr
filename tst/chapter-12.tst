#############################################################################
##
#W  chapter-12.tst                 FR Package               Laurent Bartholdi
##
##
#Y  Copyright (C) 2008,  Laurent Bartholdi
##
#############################################################################
##
##  This file tests the helper functions
##
#############################################################################

gap> START_TEST("fr:chapter 12");
gap> 
gap> Info(InfoFR,1,"12.2 Periodic lists");
#I  12.2 Periodic lists
gap> 
gap> Info(InfoFR,1,"12.3 Word growth");
#I  12.3 Word growth
gap> 
gap> Info(InfoFR,1,"12.4 Finding short relations");
#I  12.4 Finding short relations
gap> 
gap> Info(InfoFR,1,"12.5 Braid groups");
#I  12.5 Braid groups
gap> 
gap> Info(InfoFR,1,"12.6 Trans");
#I  12.6 Trans
gap> 
gap> Info(InfoFR,1,"12.9 Dirichlet series");
#I  12.9 Dirichlet series
gap> 
gap> Info(InfoFR,1,"12.10 Projective reps");
#I  12.10 Projective reps
gap> 
gap> Info(InfoFR,1,"Miscellanea: FP Lie algebras");
#I  Miscellanea: FP Lie algebras
gap> f := FreeGroup(4);;
gap> surfacegp := f/[Comm(f.1,f.2)*Comm(f.3,f.4)];;
gap> j := JenningsLieAlgebra(Rationals,surfacegp);
<FP Lie algebra over Rationals>
gap> Zero(Zero(j));
<zero Lie element>

# computing with nonzero elements over the rationals needs NQ;
# GAP before 4.11 does not support #@if
gap> checkJennings := function()
>   local B;
>   B := Basis(Grading(j).hom_components(1));
>   return List([1..4],i->Dimension(Grading(j).hom_components(i))) = [4,5,16,45]
>     and Degree(B[1]*B[2]) = 2 and Degree(B[1]*B[2]+B[3]*B[4]) = infinity;
> end;;
gap> not IsBoundGlobal("NqEpimorphismNilpotentQuotient") or checkJennings();
true
gap> 
gap> STOP_TEST( "chapter-12.tst", 3*10^8 );

