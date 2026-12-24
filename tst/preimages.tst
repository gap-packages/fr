#############################################################################
##
#W  preimages.tst                  FR Package
##
#############################################################################
##
##  This file tests homomorphisms from finitely presented groups to FR
##  groups.
##
#############################################################################

gap> START_TEST("fr:preimages");

# preimages in groups of Gupta-Sidki and Fabrykowski-Gupta type
gap> ForAll([GuptaSidkiGroup,GeneralizedGuptaSidkiGroups(3),FabrykowskiGuptaGroup,
>        HanoiGroup(3)],
>       function(G)
>         local f;
>         f := EpimorphismFromFpGroup(G,1);
>         return ForAll(GeneratorsOfGroup(G),x->PreImagesRepresentative(f,x)^f = x);
>       end);
true
gap> r := ShortGroupRelations(GuptaSidkiGroup,4);;
gap> Length(r);
3
gap> ForAll(r{[2..Length(r)]},w->IsOne(w^r[1]));
true

#
gap> STOP_TEST("preimages.tst");
