# A new classical primitive Sp(4) fortuitous seed

**Result:** the registered `Sp(4)=USp(8)` construction produces an explicit
primitive fortuitous class at
`lambda=(7,2,2;1,1), Y=11`, with `E=13, J_L=1, J_R=0, R=(7,2,2)` and
`j=2(E+J_L)=28`. Its complete native trace representative has **47,330 terms**.
The declared domain has one member: rank four at these charges.

The notation is the repository's existing flavour-first
`lambda=(theta_1,theta_2,theta_3;n_plus,n_minus)`, letter count `Y`, classical
differential `Q0`, and physical charges `E,J_L,J_R,R_I`. Machine files label
the same weight dotted-first as `(1,1,7,2,2)`. The defining trace,
divided-Taylor letters and normalization are unchanged.

[Composite certificate](PRIMITIVE_CERTIFICATE.json) ·
[Complete primitive proof](PRIMITIVE_EXCLUSION.md) ·
[Independent decisive review](INDEPENDENT_REVIEW.md) ·
[Frozen novelty review](NOVELTY_INDEPENDENT_REVIEW.md).

## 1. Complete classical cohomology

The construction starts in the prospectively registered even-highest
sector `lambda=(7,0,0;3,3), Y=11`, called omega in this packet. Its charges
are `E=15, J_L=1, J_R=0, R=(9,2,2), j=32`. Every native derivative
distribution and every finite trace identity is included.

| Length | Formal dimension | Sp(4) dimension | Identity dimension |
|---:|---:|---:|---:|
| 10 | 11419 | 11352 | 67 |
| 11 | 11627 | 11439 | 188 |
| 12 | 5699 | 5516 | 183 |

The exact ranks give

```text
formal cohomology:       11627 - 6940 - 4687 = 0
closed source identities:          188 - 121 = 67
finite incoming rank:            6940 - 67 = 6873
finite cohomology:      11439 - 6873 - 4565 = 1
stable specialization image:                     0
fortuitous quotient:                       1 - 0 = 1
```

The [complete classical packet](certificates/sp4_classical_20261204/README.md)
contains the full adjacent complexes, all 188 source identities, the
6,171-term omega representative, and the complete 55-word outgoing
separating functional. Its pairing with the representative's differential
is one and its pairing with every differential of a source identity is
zero. Formal acyclicity excludes a stable closed lift. These are exact
rational statements; finite zero identities use explicit coefficient
bounds and enough Chinese-remainder primes to prove zero over the integers.

The independent verifier reconstructs **93,245,228 native frame entries**,
**23,046 complete literal differential columns** and their nilpotence,
**2,740,108 bounded-CRT zero coordinates**, and **217,903 native word checks**.
It verifies the complete formal minors, the rational identity-image rank
121, the complete finite outgoing minor of order 4565, and every dual
pairing. [Passed receipt](independent_certificates/verification.json) ·
[Authenticated execution record](independent_certificates/MANIFEST.json).

## 2. Registered parent and exact return

The parent is obtained by the four odd actions in
[the prospective transport registration](PARENT_TRANSPORT_REGISTER.json),
with the already registered native suspension sign in
[the convention correction](PARENT_TRANSPORT_CONVENTION_CORRECTION.json).
All eight intermediate polynomials are retained, without compression of
their mathematical support:

```text
6171 -> 16788 -> 26501 -> 50494 -> 47330
47330 -> 50494 -> 26501 -> 16788 -> 6171
```

The final polynomial equals **72 times the original omega, coefficient by
coefficient**. The full detector pairing is `1` before transport and `72`
after the return. Native odd chain-map identities and preservation of the
finite trace ideal establish parent closure. A parent boundary or a
stable closed lift would return a boundary or a stable closed lift of
omega, contradicting its complete certificate.

The actual quadratic Casimir pairing is `-37`, selecting the covariant
coordinate diagram `(4,4,1,1,1,1,1)` from the three possible diagrams with
Casimir values `-77,-55,-37`. Its odd-first highest weight is the parent
weight `(1,1,7,2,2)`. The parent **cohomology class** is highest weight;
literal highest-weight equations for the unprojected parent cochain and
a full census of its entire native weight block are not asserted.

[Parent packet](parent_certificates/README.md) ·
[Full 47,330-term representative](parent_certificates/step_04_parent.jsonl.gz) ·
[Independent matrix-unit replay](parent_independent.json).
The independent action uses general supermatrix units rather than the
constructor's transport implementation, compares every intermediate
coefficient and recomputes the complete source differential.

## 3. Complete joint product and descendant exclusion

[PRIMITIVE_EXCLUSION.md](PRIMITIVE_EXCLUSION.md) proves completeness of
the native quotient using covariant polynomial representations in
characteristic zero. It treats all native positive residual generators,
all proper products and the previous-family quotient. It does not assume
semisimplicity of arbitrary rational supergroup representations.

For the five coordinate translations, the complete Pieri inventory has
exactly two predecessor modules. Their terminal identity spaces are
saturated by actual identity differentials and explicit identities with
independent stable cohomology images:

| Predecessor weight, dotted-first | Terminal dimension | Differential rank | Independent stable directions |
|---|---:|---:|---:|
| `(1,0,7,2,2)` | 9 | 8 | 1 |
| `(1,1,6,2,2)` | 13 | 10 | 3 |

```text
first predecessor:   9 - 8 - 1 = 0
second predecessor: 13 - 10 - 3 = 0
```

The differential minors have exact determinants `-497664` and
`2548039680`. For the second predecessor the three stable separators have
the full pairing matrix

```text
              -6             0             0
      7747159296   -3593045760   -2500599168
        65746944     -41001984     -38403072
```

Its exact determinant is **-212726807662952448**. The first row is a
six-trace coefficient; the other two are literal symplectic Cartan
evaluations. All three functionals annihilate every stable boundary.
Both cubic-Pfaffian identities are supplied as complete polynomials;
independent replay checks all their highest equations, their literal
differentials and all 103 active construction recipes.

All proper factors have length at least two. Except for the split `2+9`,
absence of finite trace identities through length nine implies that every
closed factor lifts to a stable closed factor. For the remaining split,
the degree-ten first identity has an injective five-trace projection,
and the only possible degree-eleven factor diagrams lie in the complete
old Sp(4) sector with

```text
2870 - 1672 - 1198 = 0.
```

Thus every admissible proper product and descendant has zero fortuitous
component in the parent highest module. The proof separates the parent
from their **joint linear span**, including combinations of products and
descendants, rather than checking a selected list of examples.

The separator is defined on the **entire parent weight space**. After the
four reverse actions, apply the exact dotted `SL2` singlet projection

```text
[144 - 108(E10 E01) + 20(E10 E01)^2 - (E10 E01)^3] / 144,
```

then `Q0` and the complete 55-word detector. Here `E10,E01` are the
existing dotted supermatrix units. At returned dotted weight `(3,3)`,
`E10 E01` has possible eigenvalues `0,2,6,12`; the displayed polynomial
is one at zero and zero at the other three eigenvalues. This projection
commutes with `Q0`, preserves finite identities and is the identity on
omega, so the full separator still pairs to **72**. It removes the need
to assume that an arbitrary parent-sector cochain is literally highest
weight.

[Descendant certificates](descendant_certificates/README.md) ·
[Exact saturation](descendant_certificates/saturation.json) ·
[Independent cubic identities](descendant_certificates/independent_cubic_stable_witnesses.json).

## 4. Frozen public novelty and scope

The [novelty receipt](novelty_review.json) authenticates all **764 public
document occurrences**, **7,374 reachable references**, **247 semantic
claims** and **552 indexed native inputs** in the frozen project inventory.
There are zero missing references. All 71 occurrences of the parent
tuple are retained and compared by group and construction; none is an
accepted Sp(4) parent family. The linked external fortuity manuscript is
checked at its exact saved commit and blob hash. The separate
[independent review](NOVELTY_INDEPENDENT_REVIEW.md) reads the original
claims, including the old rank-window construction and possible uniform
Sp families. Novelty is relative to this frozen public baseline.

The initial target registration was published at
[`b9590b6a79b47e9daff278690afb510bd0b6a8bb`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/b9590b6a79b47e9daff278690afb510bd0b6a8bb),
before target basis, differential, identity or representative generation.
The parent transport was registered separately at
[`48571ed47fe260869bb64fd2e13e8098553f4ed7`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/48571ed47fe260869bb64fd2e13e8098553f4ed7).
Dimension-only feasibility work was explicitly disclosed in advance.

This one-member result supplies **F-C04 only**. Quantum lifting,
all-order survival, physical protection, an unbounded Sp family, a
complete charge frontier, and a Pro-budget or measured-speedup claim
remain outside this certificate. The original incorrect expectation
`12+1=13` is retained: the actual second-predecessor calculation is
`10+3=13`. Interrupted and failed construction attempts also remain in
the provenance records.

## 5. Reproduction

Use the versions in [requirements.txt](requirements.txt). The complete
classical verifier is independent of the constructor's optimized native
frame evaluator. From the repository root:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B algorithms/sp4_discovery_20261204/verify_complete.py --workdir algorithms/sp4_discovery_20261204/certificates/sp4_classical_20261204
```

This fresh invocation recomputes every verification stage. The optional
`--reuse-independent-checkpoints` flag accepts only the independent
verifier's own hash-authenticated completed stages; it does not replace
them with constructor receipts.

For the independent full parent replay, choose a new output path:

```bash
python -B algorithms/sp4_discovery_20261204/verify_parent_matrix_units.py --directory algorithms/sp4_discovery_20261204/parent_certificates --quotient algorithms/sp4_discovery_20261204/certificates/sp4_classical_20261204/quotient.json.gz --casimir algorithms/sp4_discovery_20261204/parent_certificates/casimir_representation.json --construction-receipt algorithms/sp4_discovery_20261204/certificates/sp4_classical_20261204/receipt.json --out NEW_PARENT_REPLAY.json
```

The descendant packet gives the exact commands for the full source,
recipe, minor, stable-identity and representation checks. The classical
and parent packet READMEs also give construction commands that start in
empty output directories. Every scientific packet has file hashes and
saved exit-status receipts. The composite certificate binds the exact
packets to the complete primitive proof and independent final decision.
