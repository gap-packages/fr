This file describes changes in the fr package.

## 2.4.14 (2026-12-24)

- Fix `JenningsLieAlgebra` for fp groups: computing the zero of an element
  or a basis of a homogeneous component raised an error (#73)
- Fix comparing elements of FP Lie algebras with zero components: `=`,
  `IsZero` and `Set` could raise an error, and `<` was inconsistent; the
  order of some elements over the rationals changes (#76)
- Fix `Dimension`, `Size` and membership tests for spaces of FP Lie algebra
  elements whose generators are all zero (#77)
- Correct many typos, stale statements and outdated example outputs in the
  manual (#79)
- Fix broken links in the bibliography and add DOIs (#80)
- Fix LaTeX errors when building the manual (#65), and generate its title
  page from `PackageInfo.g` (#71)
- Drop the unneeded dependency on GAPDoc
- Update Laurent Bartholdi's contact data and add the GAP Team as
  co-maintainer (#74)

## 2.4.13 (2024-01-11)

- Fix `ActivityInt` in GAP versions where `ListPerm` rejects transformations
- Use `PreImagesRepresentativeNC` and `PreImagesNC`, in preparation for GAP
  adding checks to `PreImagesRepresentative` and `PreImages`

## 2.4.12 (2022-12-03)

- Mark the maps returned by `AlgebraHomomorphismByFunction` and
  `AlgebraWithOneHomomorphismByFunction` as algebra homomorphisms
- Allow GAP itself to provide these two operations

## 2.4.11 (2022-10-21)

- Mark the nice monomorphism of a `FullSCGroup` of finite depth as injective
- Fix the link to the PDF manual

## 2.4.10 (2022-08-10)

- `FRGroup`, `FRMonoid`, `FRSemigroup` and `FRAlgebra` no longer create
  temporary global variables while parsing their arguments
- Add a MathJax version of the HTML manual
- Remove a broken download link from the manual
- Update Laurent Bartholdi's address

## 2.4.9 (2022-07-31)

- Fix the type of periodic lists to imply `IsPositionalObjectRep`
- Update links in the manual, including Laurent Bartholdi's homepage

## 2.4.8 (2022-02-15)

- Fix `IsLevelTransitiveFRGroup` checking recurrence at a wrong vertex
- Replace internal GAP functions by documented ones, for compatibility with
  newer GAP versions

## 2.4.7 (2021-04-29)

- Rename `IsLevelTransitive` to `IsLevelTransitiveFRGroup` for groups and
  `IsLevelTransitiveFRElement` for elements; the old name still works
- `IsLevelTransitiveFRGroup` now also tests for recurrence
- `Draw` returns an inline image in Jupyter notebooks
- `Random` for a `FullSCGroup` accepts a random source
- Fix `AsLpGroup` for FR groups
- Fix alphabets sometimes turning from ranges into plain lists

## 2.4.6 (2018-11-03)

- Add the option `act` to `WordGrowth`, to specify the action on points
- Fix an incompatibility with the LOOPS package that broke `FullSCGroup`

## 2.4.5 (2018-03-21)

- Same as 2.4.4, but with the correct version number in `PackageInfo.g`

## 2.4.4 (2017-11-17)

- Remove the info class `InfoFRCP`; use `InfoFR` instead

## 2.4.3 (2017-11-03)

- Require the IO package

## 2.4.2 (2017-08-23)

- Require GAP 4.8
- Add products of FR machines with homomorphisms, and conjugation of FR
  machines by homomorphisms
- Fix `Nillity` and `IsNilElement` for linear elements

## 2.4.1 (2017-02-09)

- Fix broken links to the GAP reference manual

## 2.4.0 (2017-02-04)

- Remove the `configure` script; external programs are now located at runtime
- Fix membership tests in binary kneading groups and in FR semigroups

## 2.3.6 (2016-04-21)

- `Order` returns `fail` for non-invertible FR elements

## 2.3.5 (2016-03-13)

- Suggest the LPRES package instead of NQL

## 2.3.4 (2016-03-03)

## 2.3.3 (2016-02-27)

## 2.3.2 (2016-02-23)

## 2.3.1 (2016-02-23)

- Require GAP 4.7.6
- Add `StrichartzGroup`
- Make `IsTorsionFreeGroup` a synonym for `IsTorsionFree`
- Finite groups are now known to satisfy `IsTorsionGroup`
- Fix an error in `IsSolvableGroup` for infinitely generated free groups

## 2.2.1 (2015-03-27)

- Add algorithms by Thorsten Groth for the conjugacy problem in self-similar
  branch groups

## 2.1.1 (2014-01-09)

- Fix links in the HTML manual

## 2.1.0 (2013-10-06)

- Require GAP 4.7, and replace `Trans` by GAP's new transformations
- Fix wrong results of `IsReversible`

## 2.0.3 (2013-01-23)

- Require GAP 4.6
- Add back `ChangeFRMachineBasis`

## 2.0.2 (2012-11-27)

- Fix `EpimorphismPermGroup` and `EpimorphismGermGroup` calling a membership
  test

## 2.0.1 (2012-11-20)

## 2.0.0 (2012-11-19)

Removed the Hurwitz stuff, now in separate package

## 0.99

added solid IMG code

## 0.857142

Submitted to GAP

## 0.714285

Ready to show around, quite a few algorithms implemented.

## 0.2

Rewrote from scratch. Implements semigroups and monoids. Has Mealy and FR elements as basic objects, groups are simply collections of these.

## 0.1

First version, coded groups as analogs of fp groups
