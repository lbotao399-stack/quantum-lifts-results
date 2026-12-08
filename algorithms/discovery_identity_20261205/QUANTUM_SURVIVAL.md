# Complete quantum-survival certificate assembly

This generic component uses the repository's unchanged native weights,
length `Y`, differentials `Q0,Q1,Q2`, and correction coefficients `O0,O1,O2`.
`quantum_survival.py` composes complete classical certificates; it does not
calculate a new quantum kernel. Its conclusion retains the adopted
pagewise Cartan-image theorem, full native kernel/formal comparison,
even highest-weight equivariance, and bounded native Taylor filtration.
The manuscript is pinned to commit
`dce551d92bb68944579064e256fbc07a797deca6`, theorem
`prop-cartan-image-vanishing`.

## Exact required domains and implication

For rank `N>=3`, the declared parent has machine-native weight
`(1,1,2N-1,2,2)` and length `2N+3`. Complete quantum charges require:

| Role | Machine-native weight | Length |
|---|---|---:|
| Only positive incoming source | `(0,0,2N,3,3)` | `2N+3` |
| First residual | `(2,2,2N-2,1,1)` | `2N+3` |
| Second residual | `(3,3,2N-3,0,0)` | `2N+2` |
| First correction | `(2,2,2N-2,1,1)` | `2N+2` |
| Second correction | `(3,3,2N-3,0,0)` | `2N+1` |

The first two rows require independently reviewed **complete** zero
fortuity quotients. Their odd length has zero formal stable cohomology
by `REVIEW_STABLE_REVERSAL.md`; therefore their complete finite
cohomology is zero. A zero fortuity quotient at even length would not
justify this conclusion. Every receipt must match rank, all five
charges, and length, and its independent review must affirm the full
even-highest-weight sector including every fermion degree.

For the second residual, `quantum_target_dimension.py` supplies

```text
finite_H = stable_H + terminal_I - first_I.
```

The first-identity proof and odd all-linear terminal proof apply exactly
at these lengths. A matching exact minor on the **actual finite-rank
Cartan**, independently reconstructed from native cycles, proves its
entire finite cohomology has zero Cartan kernel. Universal Cartan
injectivity alone is never used as finite Cartan injectivity.

The full nilpotence identities and acyclic first residual give

```text
Q0 Q1 O0 = -Q1 Q0 O0 = 0,
Q0 O1 = -Q1 O0,
Q0(Q1 O1 + Q2 O0)
  = -Q1 Q0 O1 + Q0 Q2 O0
  = Q1 Q1 O0 - Q1 Q1 O0 - Q2 Q0 O0
  = 0.
```

The adopted pagewise Cartan-image theorem then makes the second induced
image vanish. All homogeneous first corrections are retained: their
differences contribute first-page images in the same complete Cartan-
faithful target. Thus

```text
Q0 O2 = -Q1 O1 - Q2 O0,
Q(O0 + hbar O1 + hbar^2 O2) = 0.
```

For every outgoing order `r>=3`, the last two flavour counts are
`2-r<0`. For every incoming order `r>=2`, the dotted counts are
`1-r<0`. The only positive incoming source has zero complete classical
cohomology. With a separately established nonzero classical parent,
these are exhaustive exclusions of incoming boundaries and of formal
torsion. Bounded native Taylor filtration gives survival after Laurent
localization; the argument does not use the hbar-adic filtration after
inverting hbar. No classical odd transport is assumed to be a quantum
chain map.

## Input and output contract

`quantum_survival.py --manifest INPUT.json --out RESULT.json` requires
SHA-256 pins for both zero-channel receipts, their independent reviews
and actual quotient packets, the dimension certificate, the actual
finite Cartan certificate and independent literal review, and the four
uniform proof/audit documents. The exact quotient ranks must saturate
the complete identity dimension. The literal Cartan minor must saturate
the separately computed complete finite cohomology dimension. Missing,
unbound, differently graded, or unsaturated evidence raises an error.

`verify_quantum_survival.py --manifest INPUT.json --receipt RESULT.json
--out REVIEW.json` does not import the assembler or producer character
code. It re-enumerates all quantum orders, recomputes the complete
finite/stable character pieces using literal rim strips and ordered
contents, recomputes the stable class character using closed superforms
and logarithmic recurrence, and recomputes the decisive integer
determinant using Bareiss elimination. It authenticates the upstream
native coefficient replays without claiming to repeat them.

The conclusion is conditional formal survival of **every nonzero
classical class** in the specified parent highest-weight sector. This
component does not prove that such a class exists. It does not supply
explicit `O1,O2` coefficient arrays, a physical/nonperturbative result,
quantum product independence, a new discovery, or score points.

## Existing-control registration

`QUANTUM_SURVIVAL_CONTROL_REGISTER.json` freezes only the already
accepted Sp4 parent. Its zero-channel adapter authenticates
`sp4_quantum_checkpoint_20261204/closure-verification.json` and
`final-peer-replay.json`, with their final `SURVIVAL_PROOF.md`. Those
complete final records supersede the intentionally frozen historical
checkpoint README. The adapter is restricted to that exact rank and
the two exact complete channel weights; it cannot certify a new rank.
It does not relabel the old 195-row native reconstruction as a new run.

The new second-target inputs already establish

```text
29 + (228 - 227) - (1455 - 1451) = 26,
rank(actual Sp4 Cartan on complete H10) = 26,
determinant = 95704415696513942849074108340184809472.
```

The registered control also rejects six in-memory invalid input
mutations: missing incoming peer review, historical rank mismatch,
missing full-kernel hypothesis, wrong complete second-target weight,
unsaturated finite Cartan minor, and unbound independent Cartan review.
It performs no new target calculation and does not alter published
evidence. Results are written only after the registration is public.
