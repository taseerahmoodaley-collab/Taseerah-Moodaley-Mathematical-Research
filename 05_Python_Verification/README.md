# Fermat-70 v16 finite-field scan

`Fermat70_CRT_Hunter_v16.py` is an exploratory search over selected nonzero
coordinates in \(\mathbb{F}_{281}\). It uses randomized samples to find candidate
weight-bucket relations, then checks selected overlaps by finite-field slices.
The output is diagnostic evidence only; a zero-hit run is not a proof that a
complex surface does not exist.

The `P0_Fib` counter records slices where both specialized candidate polynomials
in `x5` vanish. It is not a complete audit of every parameter branch in the
resultant theorem. Point searches omit zero coordinates and use a finite number
of slices, so boundary strata and unsampled cases are not covered.

`Fermat70_matrix_candidates.py` exhaustively counts full-variable triples of
degree-two/degree-one monomials with a common weight shift. It finds 17 when
all monomial pairs are allowed, 13 in the nondivisible-only subfamily, and 0
when the bottom monomial must divide the top. This is a combinatorial count;
it does not establish containment or non-containment of a determinantal locus
in the Fermat hypersurface.

`Fermat70_Resultant_Audit.tex` records the corrected resultant sign, the
degenerate parameter conditions, and the limitations of the finite-field
search. It intentionally makes no nonexistence or Hodge-conjecture claim.

## Fermat Hodge-class census

`Fermat_HodgeClasses.py` enumerates Galois orbits of candidate Hodge character
tuples and classifies them using its documented pair and triple filters. Its
degree-70 run reports 882 orbits: 843 `pair`, 6 `triples0`, and 33 `residual`,
of which 31 residual orbits are primitive. “Residual” means only that the
tuple did not meet those two filters; it does not mean non-algebraic. These
are orbit classifications, not cycle-class ranks or a proof of the Hodge
conjecture. The filters are specific to this script and should not be equated
with differently defined candidate filters in other research notes.

Run its small exhaustive cross-checks with:

```sh
python 05_Python_Verification/Fermat_HodgeClasses.py selftest
```

Run the degree-70 census with:

```sh
python 05_Python_Verification/Fermat_HodgeClasses.py 70 70
```

## Mersenne candidate classification

`UCM_TEST_03_CANDIDATE_CLASSIFICATION.py` checks that verified factors imply
compositeness, a bounded search with no factor remains unresolved, and the
Lucas–Lehmer test is used for Mersenne primality claims. Its seven built-in
examples pass; this is a test of the classifier, not a result about new
Mersenne primes.

Run the focused checks from the repository root:

```sh
python -m unittest discover -s 05_Python_Verification -p 'test_*.py'
python 05_Python_Verification/UCM_TEST_03_CANDIDATE_CLASSIFICATION.py
```
