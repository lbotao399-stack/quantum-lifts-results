# Symplectic parents: complete quantum order bounds and a transport obstruction

Date: 2026-12-04 (Asia/Shanghai).

**Exact result:** the proposed parent charges have only two possible outgoing
quantum orders and only one possible positive incoming order. The classical odd
transport used to construct the Sp(4) parent does **not** commute with the native
one-loop differential. A two-letter counterexample, including a separate literal
symplectic-matrix colour check, rules out that shortcut to outgoing protection.

This package does not claim an Sp(5) class, a uniform primitive family, a quantum
lift, a new protected Sp(4) state, or a score change. No new discovery trial or
task-dependent Sp(5) basis/relation computation was started.

## 1. Complete order inventory

Use the repository's flavour-first weight `lambda`, letter count `Y`, and
`d=(1,1,1;-1,-1)`. The existing Sp(3) and Sp(4) parents suggest the charges

```text
lambda = (2N-1,2,2;1,1),     Y = 2N+3,
E = 2N+5,    R = (2N-1,2,2),    J_L = 1,    J_R = 0,    j = 4N+12.
```

The charge statement below holds for every integer `N>=3`, independently of
whether a classical class exists at those charges. It is not an existence
theorem for the proposed family.

The complete homogeneous correction equations are

```text
Q0 O0 = 0,
Q0 O1 + Q1 O0 = 0,
Q0 O2 + Q1 O1 + Q2 O0 = 0.
```

| Cochain | Weight | Length |
|---|---|---:|
| O0 | `(2N-1,2,2;1,1)` | `2N+3` |
| O1 | `(2N-2,1,1;2,2)` | `2N+2` |
| O2 | `(2N-3,0,0;3,3)` | `2N+1` |
| Order-one residual | `(2N-2,1,1;2,2)` | `2N+3` |
| Order-two residual | `(2N-3,0,0;3,3)` | `2N+2` |

For every `r>=3`, both second and third flavour counts of an order-`r`
coefficient or residual equal `2-r<0`. There is no native cochain with those
counts. This proves termination, rather than truncating an infinite system.

For every displayed correction order `k=0,1,2`, the charge formulas expand to

```text
theta1+theta2+theta3 = 2N+3-3k,
Y = 2N+3-k,             n_plus = n_minus = 1+k,
E = (4N+6-4k)/2 + 2+2k = 2N+5,
R = (2N-1-k,2-k,2-k) - (-2k)/2 * (1,1,1)
  = (2N-1,2,2),
J_L = (-2k+2+2k)/2 = 1,        J_R = 0.
```

An incoming page-`r` differential has source

```text
lambda_source = (2N-1+r,2+r,2+r;1-r,1-r),
Y_source = 2N+2+r.
```

Only `r=1` has nonnegative dotted counts. Its complete source is
`(2N,3,3;0,0)_(2N+3)`. Every `r>=2` has negative dotted counts, hence is absent.
Thus a full all-order decision needs the entire outgoing `d1`, the outgoing
`d2` with **all** first-correction freedom, and the entire incoming `d1` image.
The manifest does not replace any of these maps by a selected state.

For Sp(4), the last correction is `(5,0,0;3,3)_9`. Its exact classical
cohomology is already zero by the published rank-persistence certificate:

```text
2870 - 1672 - 1198 = 0.
```

See [the complete fixed-grading rank proof](../fortuitous_duals_20261123/rank_persistence/README.md).
This excludes an independent last-correction mixing parameter. It does not
show that the **residual target**, which has length ten, is exact.

## 2. Why classical odd transport is insufficient

The letters below are written exactly as the native `(a,b,S)` tuples. Their
parity is `1-|S|` modulo two; they are the existing divided Taylor coefficients.
The forward operator is the existing suspended `theta_0 partial_z_plus`
action in [super_transport.py](../sp4_discovery_20261204/super_transport.py).
It sends `(1,0,empty)` to `(0,0,{0})` and annihilates undifferentiated letters.
It acts as an odd derivation on trace products.

In the archived fundamental trace-dual normalization, the complete two-letter
calculation is

```text
Q1 tr((0,0,{0}) (0,0,{1,2}))
    = -4(N+1) tr((0,1,empty) (1,0,empty)),

theta_0 partial_z_plus tr((0,0,{0}) (0,0,{1,2})) = 0,

theta_0 partial_z_plus tr((0,1,empty) (1,0,empty))
    = -tr((0,0,{0}) (0,1,empty)),

{Q1, theta_0 partial_z_plus} tr((0,0,{0}) (0,0,{1,2}))
    = 4(N+1) tr((0,0,{0}) (0,1,empty)) != 0.
```

The minus sign in the third line comes from passing the odd derivation through
the first, odd, letter. The even scalar may then be moved through the remaining
odd letter in the trace without an additional sign.

The final polynomial is a nonzero finite-colour polynomial. Set its even scalar
matrix to `diag(1,0,...,0,-1,0,...,0)` and its odd matrix to the same matrix
times one Grassmann generator. The coefficient of that generator is
`8(N+1)`, which is nonzero in characteristic zero. No sampled-zero or
trace-independence assumption is used.

### Literal matrix derivation of the colour coefficient

For the fixed symplectic form `J`, write `A^natural=J^{-1} A^t J`. Let `T_C`
and `T^C` be any literal trace-dual bases of `sp(2N)`. The unchanged symplectic
completeness relation gives

```text
sum_C T_C A T^C = (tr(A) identity + A^natural)/2,
sum_C T_C T^C = (2N+1) identity/2,
sum_C T_C X T^C = -X/2                 for X in sp(2N),
sum_C [T_C,[T^C,X]]
    = (2N+1)X - 2(-X/2)
    = 2(N+1)X,
sum_C tr([T_C,X][T^C,Y]) = -2(N+1) tr(XY).
```

The native Berezin pair rule has exactly two terms:
minus the ordered output `(1,0,empty),(0,1,empty)`, plus the reversed output.
Both output coefficients are odd. Reordering them gives the same trace with
the same sign; the two colour contractions therefore give `-4(N+1)`.

`verify_transport.py` constructs independently the full matrix basis
`[[A,B],[C,-A^t]]`, with symmetric `B,C`, and its exact trace dual. It verifies
all pairwise trace-duality equations before contracting the commutators.
At ranks three through six the exact native residual coefficients are
`16,20,24,28`; the literal nonzero Grassmann evaluations are `32,40,48,56`.
The native implementation and this matrix calculation share no Fierz code.

The input of this counterexample need not be a classical cocycle. The result
rules out a literal **uncorrected cochain chain-map** identity. It does not rule
out a quantum-corrected symmetry, an identity modulo classical homotopy, or a
closed completion of the particular Sp(4) parent. Those require additional
terms or complete equations; none is inferred here.

## 3. Reproduction and provenance

Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python3 algorithms/symplectic_family_20261204/verify_transport.py
python3 algorithms/symplectic_family_20261204/charge_manifest.py
```

The two small native quantum files are exact copies of the allowlisted public
source at `9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`. Their existing source
manifest, byte counts and hashes are retained in `native_inputs/MANIFEST.json`
and checked before execution. All current local code inputs are hashed by the
verification receipt. No private or quarantined material is used.

The generic charge manifest supplies exhaustive allowed **sectors**, not their
bases or a quantum answer. A future Sp(5) Pro-budget trial still requires its
own prospective disclosure, complete candidate-free algorithm and complete
resource accounting. **Zero score points are claimed by this package.**
