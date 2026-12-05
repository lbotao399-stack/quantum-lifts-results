# Sp(4) parent: complete outgoing perturbative obstruction decision

Date: 2026-12-04, Asia/Shanghai.

**Both allowed outgoing obstructions vanish for the parent class of weight
`(7,2,2;1,1)` and length eleven**, under the manuscript's already adopted
pagewise Cartan-image theorem. The first target is exactly acyclic. The
second target has 26 classical cohomology classes, and Cartan restriction
is injective on all of them. All finite trace relations, derivative
distributions and homogeneous correction freedom are retained.

| Residual | Complete highest-weight target | Exact finite result | Decisive independent check |
|---|---|---|---|
| `Q1 O0` | `(6,1,1;2,2)_11` | `13035 - 10491 - 2544 = 0` | Complete formal ranks, literal Pfaffian identities, direct order-2607 native-word minor |
| `Q1 O1 + Q2 O0` | `(5,0,0;3,3)_10` | `1451 - 1198 - 227 = 26`; Cartan injective | All 64009 entries of the combined order-253 minor, separate Python colour/exterior evaluator |

The existing manuscript notation is unchanged: `Q0` is the classical
differential, `Q1,Q2` are the full perturbative coefficients, and
`O0,O1,O2` are the existing correction coefficients. Weights in this text
list flavours first; the machine arrays list dotted entries first.

## Exact closure and its scope

The first residual is classically closed:

```text
Q0 Q1 O0 = -Q1 Q0 O0 = 0.
```

The first target calculation proves it is exact, hence a first correction
exists in the complete `(6,1,1;2,2)_10` space:

```text
Q0 O1 = -Q1 O0.
```

The second residual is then closed by the full differential identities:

```text
Q0(Q1 O1 + Q2 O0)
  = -Q1 Q0 O1 + Q0 Q2 O0
  = Q1 Q1 O0 - Q1 Q1 O0 - Q2 Q0 O0
  = 0.
```

The manuscript's `prop-cartan-image-vanishing` places every induced
perturbative image in the Cartan kernel. The second target's complete
Cartan injectivity first excludes incoming `d1` images there; consequently
its second page is a subspace of the same classical target, still with
injective Cartan restriction. Its induced `d2` image therefore vanishes,
and a second correction exists in the complete `(5,0,0;3,3)_9` space:

```text
Q0 O2 = -Q1 O1 - Q2 O0.
```

This argument retains every homogeneous `Q0`-closed addition to `O1`.
Changing that addition changes the second residual by a `Q1` image, which
is zero in this Cartan-injective target cohomology. No chosen correction
or lower-page direction is frozen.

For every order at least three the flavour components `2-r` are negative,
so the correction and residual spaces are absent. Thus the class admits
a finite fully closed formal perturbative completion through order two.
The result is an exact existence and no-obstruction certificate; explicit
coefficient arrays for `O1` and `O2` have not been constructed here.

The parent **class** is even highest weight by its prior certificate.
Equivariance and exact highest-weight projection place its obstruction
classes in the complete sectors above. The unprojected 47330-term parent
cochain is not asserted to satisfy literal highest-weight equations.
Classical odd transport is not assumed to extend to a quantum symmetry.

The theorem dependency and full-kernel/formal-comparison hypotheses are
the already adopted ones recorded in
[`THEOREM_AUDIT.md`](../quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md),
with manuscript source commit
`dce551d92bb68944579064e256fbc07a797deca6`. This packet does not reconstruct
all quantum graph kernels or promote formal closure to a physical or
nonperturbative claim.

**Full parent survival also requires exclusion of incoming quantum
boundaries.** That is the separate
[`sp4_incoming_20261204`](../sp4_incoming_20261204/) calculation. The present
packet does not by itself award a score gate.

## Evidence

[`FIRST_TARGET_PROOF.md`](FIRST_TARGET_PROOF.md) gives the complete first
target dimensions, formal exact ranks, finite identity intersection,
independent checks and reproduction commands. Its important finite-rank
step is

```text
dim terminal identity space = 63,
actual identity-image rank >= 58,
terminal identities independent modulo formal boundaries >= 5,
58 + 5 = 63.
```

The original bounded sampler did not attain its stronger rank-63 image
goal. That partial result remains visible. The five exact quotient
directions prove the precise intersection dimension 58 and give

```text
rank finite incoming = 10589 - (156 - 58) = 10491,
rank finite outgoing = 2602 - 58 = 2544.
```

[`LAST_TARGET_PROOF.md`](LAST_TARGET_PROOF.md) gives the separate second
target proof, including the inherited exact incoming rank 1198, complete
outgoing rank 227, and combined `Q0`/Cartan rank 253. Its selected minor
has determinant 217073 modulo 1000003. The first target's decisive
combined minor has determinant 457769 modulo the same prime. Nonzero
modular minors give characteristic-zero lower bounds; complete dimensions
and subcomplex relations supply the matching upper bounds.

`FIRST_TARGET_MANIFEST.json` and `LAST_TARGET_MANIFEST.json` pin the
scientific files, exact executed source versions and inherited evidence.
The new basis-only reproduction utility is explicitly separate from the
historical executed basis producer. Temporary native checkpoints are
regenerable and excluded from the Git packet.

## Memory recovery and bounded stages

The first length-ten attempt hit the enforced 3 GiB address-space limit
when SciPy requested a 2.15 GiB dense indexing temporary. Its completed
25890-row basis and failure receipt were preserved. The successful
replacement reconstructs all 25890 complete image polynomials exactly in
13191 target coordinates and allocates exact signature blocks directly.
Its recorded peak RSS is 1160868 KiB; the independent complete coordinate
check uses 176420 KiB.

All construction stages use one worker and explicit 600-second CPU /
3 GiB address-space limits. The largest recorded production RSS is
2605356 KiB. The independent final finite-target replay takes
10.712758770 CPU seconds with 267640 KiB recorded peak RSS. The proof file
distinguishes exact checkpoint timings from complete-process resource
caps and preserves every incomplete or failed attempt.

These are continuation calculations for a known parent, not a
preregistration-dependent discovery or performance claim. Local run plans
are not represented as prior public registrations.
