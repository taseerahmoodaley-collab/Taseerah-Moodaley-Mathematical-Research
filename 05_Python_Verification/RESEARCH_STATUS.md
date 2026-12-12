# Reproducible Research Status

This record separates exact computations from remaining proof obligations.
It is not a claim that the Hodge conjecture is proved for either variety.

## Research correction order

The research records are classified in temporal and logical order:

1. **Early combinatorial work** established character labels, signature
   compression, orbit tables, and pair-product counts.
2. **Later modular and finite-field work** added rank and obstruction
   experiments. These are reproducible diagnostics, not independent
   characteristic-zero proofs.
3. **The newer formal papers** should be read as proposed proof frameworks.
   Claims of completed cycle-span rank or C30 Hodge completeness are not
   accepted until exact character-coordinate classes and non-diagonal ranks
   are published and reproducible.
4. **The MOD-30 and Mersenne tracks** remain separate. CRT, character
   orthogonality, residue locks, and finite prime sweeps are established or
   computational in their own right; none proves a prime-distribution or
   Riemann-Hypothesis theorem.

Do not merge these levels of evidence:

| Evidence | Status | Does not imply |
|---|---|---|
| Orbit/block count | Exact computation | Rational vector-space dimension |
| Binary incidence rank | Modular computation | Jacobi-sum cycle-class rank |
| Finite-field 2D locus search | Finite diagnostic | Characteristic-zero construction |
| Fermat-70 zero-hit search | Finite diagnostic | Global nonexistence |
| Galois projector argument | Structural candidate | Nonzero cycle projection |

## Fermat-30

The exact character and orbit audit establishes:

- 812 character labels for \(H^1(C_{30})\).
- 406 holomorphic and 406 antiholomorphic labels.
- 8,661,661,728 identity-fixed \((2,2)\) character components.
- 1,083,202,608 Galois orbits.
- 4,902,681,120 ordered tuples in the pair-product construction.
- 613,330,032 orbits in that construction.
- 3,758,980,608 residual tuples, or 469,872,576 residual orbits.

**Burnside correction:** The earlier 3,959,136 difference between the
identity fixed-point count and the Burnside numerator is not an arithmetic
inconsistency. It is exactly the sum of the non-identity fixed-point counts:
60,000 + 3,779,136 + 60,000 + 60,000 = 3,959,136. Thus the Hodge numerator is
8,665,620,864, which gives 1,083,202,608 orbits after division by 8. The
pair-product numerator is 4,906,640,256, which gives 613,330,032 orbits.
An orbit need not have size 8, so multiplying either orbit count by 8 does
not recover the identity fixed-point count.

The newly supplied H1 validation independently confirms the 812 labels,
16 signatures, 41,816 opposite-signature ordered pairs, and 5,464 Galois
orbits (Burnside numerator 43,712). These are exact combinatorial checks,
not a calculation of the Fermat-30 algebraic cycle-class rank.

Keep component counts and orbit counts distinct: for the fourfold audit,
8,661,661,728 is the identity character-component count, while
1,083,202,608 is the number of Galois orbits. Similarly, 4,902,681,120 is the
pair-product-compatible component count, while 613,330,032 is its orbit
count. Neither orbit count should be called a vector-space dimension without
the corresponding rational representation and cycle-class argument.

The supplied HC_V3.1 and HC_V3_FastTrueRank implementations both return
1,206/1,296 for their compressed signature-block matrix over
\(\mathbb F_{1,000,000,007}\). All 1,296 blocks occur in some row, but this
coverage is not spanning; the modular rank is 90 short of full. This is a
rank for the encoded incidence matrix, not the rank of an explicit
cyclotomic cycle-class matrix. The pair-product component subset is
identified combinatorially, but these scripts do not establish the full
algebraic cycle-class rank or settle the residual classes.

The later `Complete.py` variant reports full rank, but its final step appends
a one-coordinate row for every block with a positive hit count. Once coverage
is complete, those rows force the claimed full rank by construction. They are
not derived from independently constructed algebraic cycles, so this output
does not repair the cycle-class rank gap.

The remaining Fermat-30 proof obligation is to construct and classify explicit
codimension-two cycles for the residual components, compute their exact
cyclotomic or Jacobi-sum cycle-class coordinates, and prove that the resulting
\(\mathbb Q\)-matrix spans the rational Hodge subspace. The required dimension
must be derived from the rational representation, not inferred by treating
the Galois-orbit count as a vector-space dimension.

Run the exact orbit audit with:

```sh
python 05_Python_Verification/C30_FOURFOLD_HODGE_ORBIT_AUDIT.py
```

The exact 812-label and fixed-point audit is valid. The 1296 or 3256
signature-block rank checks in the formal papers are a separate, lower-level
calculation. A full modular block rank does not prove full character-level
cycle span unless the cycle-class entries and projectors are explicit and
independently checked.

## Fermat-70

The exact elimination audit establishes the corrected W26/W64 resultant

\[
PS-TQx_2-(TR+UQ)x_2^4-URx_2^7.
\]

It also establishes, in the attached elimination framework:

- degree 7 generically;
- degree 4 when \(UR=0\) and the quartic coefficient is nonzero;
- degree 2 for the W36/W68 elimination on the stated nonzero branch;
- 24 primitive 70th roots in \(\mathbb F_{281}\);
- 200/200 modular checks of both elimination identities.

The orbit table records 31 primitive residual classifications. This is a
classification result for the table and filtering conventions, not an existence
proof for a characteristic-zero algebraic surface.

The independent `Fermat_HodgeClasses.py` census reports 882 degree-70 orbits:
843 pair-filtered, 6 triple-filtered, and 33 residual under its own criteria;
31 of those residual orbits are primitive. Its built-in self-tests for
degrees 2--12 and additional brute-force checks for degrees 13--16 agree.
This confirms its enumeration on those checks, but the residual count is
filter-dependent and is not a surface-existence result.

The remaining Fermat-70 proof obligation is to construct the candidate surface
over \(\mathbb Q(\zeta_{70})\), prove its projective dimension and containment
in \(X_{70}^4\), verify boundary branches, and compute the algebraic cycle
class. Finite-field hits or zero-hit searches do not substitute for any of
those characteristic-zero statements.

Run the focused Fermat-70 checks with:

```sh
python -m unittest discover -s 05_Python_Verification -p 'test_*.py'
python 05_Python_Verification/Fermat70_matrix_candidates.py
```

## MOD-30 and Mersenne work

The following claims are separate from the Hodge-conjecture work:

- exact CRT decomposition of \(U(30)\);
- exact quadratic TOP/BOTTOM split and mirror pairs;
- exact Sophie Germain residue restrictions;
- exact odd-Mersenne residue split;
- exact character orthogonality and finite reconstruction;
- exact finite prime-lane counts within the tested range.

The Mersenne and prime-race programs establish congruence, enumeration, and
finite-scan results only. They do not establish infinitude of primes of a given
form, asymptotic bounds for character sums, or the Riemann Hypothesis.

The seven examples in `UCM_TEST_03_CANDIDATE_CLASSIFICATION.py` pass. They
validate the code's distinction between a verified factor, an unresolved
bounded search, and a Lucas--Lehmer result; they do not establish a new
Mersenne-prime claim.
