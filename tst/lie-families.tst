#############################################################################
##
#W  lie-families.tst               FR Package
##
#############################################################################
##
##  This file tests the families of associative and Lie elements.
##
#############################################################################

gap> START_TEST("fr:lie-families");

# associative and Lie elements, when the Lie element is created first
gap> A := VectorElement(GF(5),[[[[0]],[[1]]],[[[1]],[[0]]]]*Z(5)^0,[Z(5)^0],[Z(5)^0],IsJacobianElement);;
gap> AssociativeObject(A)^2;
<Identity linear element on alphabet GF(5)^2>
gap> LieObject(AssociativeObject(A)) = A;
true

#
gap> STOP_TEST("lie-families.tst");
