# Independent classifier and projection review

Date: 2026-12-04 (Asia/Shanghai).

## Verdict

The classifier implements the stated generic quantum-cohomology membership
test correctly for the supplied finite rational-function matrices. No open
mathematical classification defect was found. One input-validation defect was
reproduced, fixed, and covered by two regression tests. The resulting suite has
24 tests, zero failures and zero errors under SymPy 1.14.0.

This review does not certify completeness of physical cochain data or enumerate
an SO/Sp product image. Those are explicitly retained as caller assertions.

## Exact linear algebra

The implementation checks the displayed complex condition and closure of every
supplied product and candidate. Consequently incoming boundaries and product
columns both lie in the kernel of the outgoing differential.

The following formulas are correct:

```
dim H = middle dimension - rank(incoming Q) - rank(outgoing Q)

dim supplied product image in H
  = rank[incoming Q | supplied products] - rank(incoming Q)

dim H / supplied product image
  = middle dimension - rank(outgoing Q)
    - rank[incoming Q | supplied products].
```

Adjoining a closed candidate without increasing the last concatenated rank is
exactly the membership test modulo boundaries. Checking incoming-boundary
membership first correctly labels a zero class separately from a surviving
monotone class.

Every rational function in hbar has a Laurent expansion at zero with finitely
many negative powers. Thus QQ(hbar) embeds in QQ((hbar)). A nonzero minor remains
nonzero under this field extension, so all implemented ranks and membership
tests agree with the intended Laurent-series calculation for these inputs.
Exact field extension also commutes with cohomology. This does not extend the
input format to arbitrary unspecified formal series or supply a regular
power-series lattice.

## Completeness, torsion and mixed classes

- An explicit `chain_complex_complete=True` assertion is required. The program
  does not claim to prove it from the supplied dimensions or nilpotence check.
- Product closure is checked, but being a genuine protected product is correctly
  left as a physical input assumption.
- An incomplete product list gives a lower bound on the full monotone dimension
  and an upper bound on the full fortuitous quotient dimension. Nonmembership
  is `undetermined`, while established membership stays valid under enlargement
  of the product list.
- If even an incomplete product list spans all cohomology, the full quotient
  must be zero. The implementation correctly recognizes this case.
- Over the localized field, a regular class killed by a power of hbar is zero.
  The classifier correctly reports `zero`; it does not claim to recover its
  torsion exponent or distinguish it from an ordinary boundary in a chosen
  regular lattice.
- For a complete product list, `fortuitous` means a nonzero vector-space
  quotient coset. It includes mixed representatives and does not assert an
  orthogonal complement or a canonical splitting.

## Resolved validation finding

Before the fix, the following exact entries raised an uncaught
`ZeroDivisionError` rather than the public `InputError`:

```
1/((hbar**2-1)/(hbar-1)-(hbar+1))
((hbar**2-1)/(hbar-1)-(hbar+1))**-1
```

The denominator/base is zero in QQ(hbar), although the intermediate SymPy
expression is not syntactically zero. `exact_entry` now converts
`ZeroDivisionError` into `InputError` during both arithmetic evaluation and
field conversion. Two dedicated tests reproduce these cases. The original
defect rejected malformed data by an unexpected exception; it did not produce
an incorrect cohomology dimension or membership result.

## Verification performed

The original 22 tests passed independently before modification. After the fix,
`python test_quantum_classifier.py` passed all 24 tests and regenerated
`quantum_classifier_selftest.json`.

One additional direct boundary-case check used simultaneous nonzero incoming
and outgoing differentials:

```
incoming = (hbar, 0, 0, 0)^T
outgoing = (0, 0, 0, hbar)
products = [(1, hbar**2, 0, 0)^T, (1/hbar, 0, 0, 0)^T].
```

The resulting dimensions were `(cohomology, monotone, fortuitous) = (2, 1, 1)`.
Candidates `(0,1,0,0)^T`, `(0,1,1,0)^T`, and `(1,0,0,0)^T` were respectively
`monotone`, `fortuitous`, and `zero`. This checks the combined treatment of
outgoing constraints, boundaries, a hidden hbar-divisible product, mixing and
torsion. It is an algebra control, not a native SO/Sp calculation.

Reviewed source SHA-256 values after the fix:

```
quantum_classifier.py
88e425588bd9248d22bf52c4b9b44e205a7d5d8f7d8de37e001baa6efa3da86d

test_quantum_classifier.py
ea2bf0c1fcc7c22aafe328c7334390259c31db7300b12f88112ab35a80b727f5
```

## Zero-jet obstruction

The projection argument in `README.md` is valid under its stated protected
product and generator assumptions. The archived supplement supplies the
differential grading in `eq-E-grading`, the product vertex/edge count in
`eq-2-63`, and the physical charges in `eq-E-charges`.

For an order-r product correction, r cubic vertices and 2r physical edges give

```
delta Theta = 3r - 6r = -3r
delta Y     = 3r - 4r = -r.
```

Using the unchanged physical-charge formulas and product charge conservation,

```
0 = delta E = (delta Theta + delta Y)/2 + delta n_plus + delta n_minus
            = -2r + delta n_plus + delta n_minus
0 = 2 delta J_R = delta n_plus - delta n_minus
delta n_plus = delta n_minus = r.
```

All Taylor degrees are nonnegative. Consequently coefficientwise zero-jet
projection sends Q to Q0 and the protected quantum product to the ordinary
product. The selected protected generators must project into the ordinary
graviton generator space, as explicitly assumed in the report.

Laurent coefficients do not change Taylor degrees. In a finite charge block,
any candidate membership identity has finite Laurent poles that can be cleared.
Projecting the identity to zero jets and comparing the coefficient multiplying
the leading candidate would express its classical zero-jet class as an
ordinary graviton product modulo Q0. A classically fortuitous zero-jet class
therefore cannot enter the localized quantum product image.

For an existing closed quantum lift, the same projection proves absence of
hbar-torsion. It does not construct the closed lift; the reported SO3/Sp1
threshold conclusion correctly retains that separate input. No claim about
nonperturbative corrections is proved by this formal argument.

## Brief review of coverage derivation

The arithmetic in `derive_coverage.py` is consistent with the report's
conditional theorems:

- On complete differential-closed levels, it computes d1 rank as half the loss
  from total classical cohomology to E2 and checks equality with classical f.
- The premise that all classical monotones have closed protected-product
  completions then gives `ker d1 = classical monotones`; E2 is exhausted by
  closed products and subsequent differentials vanish.
- The complete Sp3 j24 consequence uses the separate unique fortuitous lift
  and the exact hbar-divisible product relation. It does not invent a complete
  SO7 counterpart.
- The zero-jet threshold lower bound and the classical-f upper bound are kept
  separate from the unresolved SO5/Sp2 saturated product rank.
- The output retains its historical-data assumptions and labels these as
  conditional deductions, rather than regenerated native quantum ranks.

This was a source-level logic review, not an additional native census replay.
