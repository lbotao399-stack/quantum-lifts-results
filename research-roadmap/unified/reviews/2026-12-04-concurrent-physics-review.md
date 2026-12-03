# Independent review of the concurrent scalar-physics awards

Assessment date: **2026-12-04, Asia/Shanghai**. This review changes no
policy, acceptance test, ledger or score. It audits the concurrent
**F-D03, F-D04 and F-D05** awards and recommends retaining them.

## Immutable scope and chronology

| Record | Commit |
|---|---|
| Original acceptance tests and evidence pin | `cde4e5b59cc3a3af8224fe38805447a410c0d26a` |
| Unified policy, with the merger itself worth zero points | `ae0b6e5dad68d84df171d93af43ca415e302dba2` |
| Original scalar rule, unbounded domain and first trial | `8a0b10a6f4e47aba3a861109c16fd41e6d887bf3` |
| Entire replacement trial, unchanged predictor | `56c311f429143cf76844b077e6c97c066af1b0ee` |
| Completed scalar certificates and proofs | `6f94b5de74da751dbb2657552bb816ea07f3f600` |
| Concurrent published main audited here | `4f6206a2e6a214ad55ce36ecc694696fdc956117` |

The auditable evidence is in `algorithms/physics_rule_20261204/` and
`research-roadmap/unified/reviews/2026-12-04-native-progress.json` at the
last commit. Trial 2's registration is byte-identical to its precommit;
the predictor and independent target code match the registered hashes.
The record discloses predictor-side evaluation before registration.
Independent target answers and their certificates are recorded after
registration. The novelty assessment concerns the frozen public inventory
and recorded trial provenance, not unknown private work elsewhere.

## Precisely defined cohomological observable

For each of `SU(4)`, `SU(5)` and `SU(6)`, the registered domain is every
integer `m>=1`, with native `theta=(m,m,m)`, `n_plus=n_minus=0`,
`Y=3m`, `j=6m`, and the complete flavour `SU(3)` singlet.
The output is its complete classical cohomology multiplicity and equal
formal all-order survivor multiplicity.

This is a complete native charge/length/representation sector. It is not
the sum of every native block sharing its physical charges, nor a complete
level census. At the prescribed grades the full relative-jet alphabet
forces scalar cochains. Every classical predecessor has one degree-two
matter fermion and otherwise scalars; their complete image is the
invariant commutator ideal. All finite-colour identities are retained.

The scheme-level restriction theorem used in this reduction is attributed
to Vaccarino, [*Linear representations, symmetric products and the
commuting scheme*, Theorem 3](https://arxiv.org/pdf/math/0602660).
Its characteristic-zero statement is an isomorphism for invariant
functions on the commuting **scheme**, before taking a radical. The
primary theorem matches the use here; the argument does not discard
nilpotent invariant classes by diagonal sampling.

## F-D03: nonconstant rule and complete training domain

The complete training table is:

| Gauge group | m=1 | m=2 | m=3 | m=4 |
|---|---:|---:|---:|---:|
| SU(4) | 0 | 1 | 0 | 1 |
| SU(5) | 0 | 1 | 0 | 2 |
| SU(6) | 0 | 1 | 0 | 4 |

These twelve certified sectors span gauge-algebra ranks 3, 4 and 5 and
four levels. The rule has no per-sector fitted coefficients or answer
lookup. It determines actual quotient multiplicities, not ambient
dimensions or only forbidden-charge zeros.

The inherited scalar quotient and generic protection arguments are
explicitly attributed. The frozen Gram-determinant note determines the
`(2^d)` component of degree `2d`; for three scalar flavours it gives
`m=2`, not the complete all-`m` rectangular-singlet sequences. The new
evaluated series, recurrence and first odd support at `SU(5), m=13`
and `SU(6), m=7` are additional consequences. **Retain F-D03.**

## F-D04: accept trial 2, retain trial 1's rejection

| Gauge group | m=20, j=120 | m=21, j=126 | m=22, j=132 | m=23, j=138 |
|---|---:|---:|---:|---:|
| SU(4) | 1 | 0 | 1 | 0 |
| SU(5) | 28 | 7 | 34 | 10 |
| SU(6) | 1425 | 1464 | 2324 | 2425 |

All twelve trial-2 predictions agree with the independent complete target
certificates. They are distinct sectors at three nonisomorphic gauge
algebras. Changes of scalar degree are not field relabellings or
spacetime/flavour symmetry descendants transporting a known answer.
The frozen acceptance test permits representation-dependent complete
cohomology predictions; it does not require primitive fortuitous classes.

Exactly the four `SU(4)` cases count toward the frontier condition:
each exceeds its frozen endpoint `j=28`, and two have nonzero outcome.
The `SU(5)` and `SU(6)` cases are not counted toward that condition.
No full frontier increase or lower-level census follows from these
isolated complete sectors.

The C++ target receives only the colour number and requested charges.
It enumerates literal monomial multisets, removes the three trace
generators, and extracts the complete flavour singlet. It imports neither
the predictor nor saved expected values, cycle characters or
Jacobi--Trudi determinants. Exact overflow bounds are checked.

Trial 1 had twelve numerically correct outputs but included `SU(4), m=5`
and `SU(6), m=5` within historical census windows. Its registration,
results and novelty rejection remain visible with **zero F-D04 credit**.
Trial 2 replaces all twelve cases and preserves the unchanged rule;
no trial-2 failure or unresolved case is omitted. **Retain F-D04.**

## F-D05: unbounded theorem and physical consequence

The original registration fixes all `m>=1` for all three groups before
the proof. The `SU(4)` and `SU(5)` formulas have direct analytic proofs.
For `SU(6)`, the period-dividing-60 character quasipolynomial has degree
at most 6 by the actual representation-dimension bound. The true series
over `(1-t^60)^7` has numerator degree at most **421**. Agreement of
**422 exact coefficients** therefore proves the rational-series identity;
it is not extrapolation from a finite fit. The exceptional initial range
is included.

Every outgoing quantum target is empty: its total Taylor degree is
`3m-r` while its required length is `3m+1-r`. Every positive-order
incoming source would have dotted degrees `(-r,-r)` and is absent.
The proof thus covers all correction freedom and incoming higher-page
chains, not just a displayed closed continuation. Under the repository's
stated physical operator-comparison hypothesis, the complete surviving
scalar multiplicities have `E=3m`, `R_1=R_2=R_3=m`, `J_L=J_R=0`.
No unconditional finite-coupling or instanton conclusion is added.
**Retain F-D05.**

## Independent checks performed in this review

- Reconstructed all **1,728** saved integer orbit-count terms through
  the eight-term trace subtraction and six-term Weyl sum: twelve training
  sectors, twelve original-trial sectors and twelve trial-2 sectors,
  each with 48 recorded terms. Every multiplicity agrees.
- Verified all **20** physics-artifact byte counts and SHA-256 hashes
  listed by the concurrent decisive review.
- Verified the registered trial-2 bytes, predictor and target pins,
  unchanged target/predictor code since precommit, and the retained
  original-training receipt hash.
- Verified `research-roadmap/unified/source-tests.json` is byte-identical
  to the frozen unified-policy version.
- Read the independent orbit algorithm, complete native quotient proof,
  unbounded series proof, novelty scope and prior Gram theorem. No large
  native calculation was rerun for this read-only review.

## Separate C03 caveat and duplicate-credit boundary

This review does **not** clear L-C03. The concurrent packet explicitly
excludes reconstruction of the larger G2 column, whereas frozen L-C03
requires independent reconstruction of every required minor entry,
including the remaining G2 source entries. Its scope cannot be narrowed
by a new registration. That remaining calculation must finish and pass
its complete independent checks before this gap is closed. L-C09 has
L-C03 as a dependency even when its own engine tests are satisfied.

The separately completed orthogonal theorem and additional common engine
may strengthen already recorded D03/D05/C09 evidence. They do not create
second awards for those gates. Any new B03 award must use its own frozen
complete-panel tests. This document itself earns no points.
