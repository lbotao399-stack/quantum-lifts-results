# Independent review: quantum channels and the prospective trial boundary

Date: 2026-12-05, Asia/Shanghai.

**Status:** uniform proof review and implementation requirements. No new
Sp(5) dimension, identity, rank, representative, differential, or survival
calculation was performed. No new gate is certified. The Sp(4) numerical
equalities below are inherited public evidence, not new computations.

The notation is unchanged. `Q0`, `Qr`, `O0`, `O1`, `O2`, `r`, `Y`,
`theta1,theta2,theta3`, `n_+,n_-`, and `lambda` have their manuscript
meanings. `C`, `I`, and `C/I` are the existing universal trace complex,
finite-colour identity subcomplex, and finite quotient; subscripts denote
letter length. `rho0` is the manuscript's restriction of classical
cohomology to the actual gauge group's Cartan subalgebra. No trace or
differential normalization is changed.

## 1. Uniform, exhaustive charge cutoffs

The pinned manuscript states

```text
Qr : (theta1,theta2,theta3;n_+,n_-)_Y
  -> (theta1-r,theta2-r,theta3-r;n_++r,n_-+r)_(Y+1-r).
```

The transfer homotopies may preserve the native derivative gradings. The
induced order-r differential therefore has this same charge and length
shift. The correction coefficient at order r has length `Y-r`, one less
than its residual. Every native occupation is nonnegative. Consequently,

```text
possible outgoing orders: 1 <= r <= min(theta1,theta2,theta3),
possible incoming orders: 1 <= r <= min(n_+,n_-).
```

These are necessary bounds; exact relative-letter constraints can remove
additional blocks. They do not assert that any permitted map is nonzero.

For any parent class in `(theta1,2,2;1,1)_Y`, with `theta1 >= 2`, the
complete list is:

| Role | Flavour-first native block |
|---|---|
| First residual `Q1 O0` | `(theta1-1,1,1;2,2)_Y` |
| First correction `O1` | `(theta1-1,1,1;2,2)_(Y-1)` |
| Second residual `Q1 O1 + Q2 O0` | `(theta1-2,0,0;3,3)_(Y-1)` |
| Second correction `O2` | `(theta1-2,0,0;3,3)_(Y-2)` |
| Only possible positive incoming source | `(theta1+1,3,3;0,0)_Y` |

For outgoing `r >= 3`, the second and third flavour occupations are
`2-r < 0`. For incoming `r >= 2`, both derivative occupations would be
`1-r < 0`. The list is exhaustive independently of the symplectic rank.
It proves no classical dimension or quantum result at a new rank.

The last residual target has two zero flavour occupations. It has no
positive outgoing differential. Its incoming lower-page images must
still be treated, rather than discarded by that outgoing cutoff.

## 2. What the uniform Cartan theorem actually supplies

The primary input is `prop-cartan-image-vanishing` in the pinned
`All-loop-holomorphic-kernels/main.tex`. It is a theorem about the full
induced maps and their full page quotients, not a theorem that a bare
`Qr` is zero. Its proof uses all of the following:

1. The classical scalar-discriminant localization lemma in the stated
   multitrace complex.
2. The complete marked-product Leibniz identity and the induced page
   product.
3. Fully closed marked-product completions of single-graviton products.
4. The discriminant's nonzero even Cartan polynomial, which is a
   non-zero-divisor in the Cartan super-polynomial algebra.
5. The same complete native quantum differential and comparison
   hypotheses used in the accepted repository audit.

The result says that Cartan restriction descends to every page and kills
every induced perturbative image. For `Sp(n)` the multitrace complex is
the entire gauge-invariant polynomial complex. There is no even-
orthogonal Pfaffian-sector restriction in this case.

This theorem does **not** assert any of the following:

- Cartan restriction is injective on a new classical block.
- The stable or finite classical cohomology of a new block is zero.
- Every Cartan-null class is fortuitous.
- A classically exact product has a full quantum primitive.
- A classical odd transport intertwines the quantum differential.
- Formal perturbative survival supplies an untwisted physical operator
  dictionary or a nonperturbative result.

The smaller-domain excess-two Ward theorem cannot replace this theorem
outside its proved domain. No kernel theorem is extrapolated here.

### Complete finite Cartan injectivity is a sufficient outgoing certificate

On an entire finite target block, compute a simultaneous map consisting
of the full native `Q0` image and Cartan restriction. Its kernel contains
every incoming classical boundary, because both components kill that
boundary. If a nonzero modular minor attains

```text
dim(C/I)_Y - rank(Q0 : (C/I)_(Y-1) -> (C/I)_Y),
```

then complete dimensions give the reverse upper bound. Its rational
kernel is exactly the incoming boundary space. Cartan restriction is
therefore injective on the entire target cohomology.

Every Cartan coordinate in this finite-target argument must evaluate the
actual finite gauge group: it must annihilate its finite identities. A
higher-rank Cartan evaluation of a universal trace word is not a
well-defined map on this finite quotient.

Injectivity and the uniform theorem exclude every incoming first-page
image in the target. Restriction to a later outgoing kernel preserves
injectivity. Thus no induced second-page image can land there. The
argument retains all homogeneous first corrections; changing `O1` by an
arbitrary allowed classical cocycle changes its second residual by a
first-page image, already zero in the target.

For the two-order parent pattern above, sufficient complete evidence is:

- First residual target is acyclic, or its entire Cartan restriction is
  injective under the same theorem.
- Second residual target has entire Cartan-injective cohomology.
- The sole incoming source has no map into the parent, by one of the
  complete criteria in section 4.

Under these inputs, the equations

```text
Q0 O1 = -Q1 O0,
Q0 O2 = -Q1 O1 - Q2 O0
```

have solutions in the complete correction spaces. Full nilpotence gives

```text
Q0(Q1 O1 + Q2 O0)
  = -Q1 Q0 O1 + Q0 Q2 O0
  = Q1 Q1 O0 - Q1 Q1 O0 - Q2 Q0 O0
  = 0.
```

All equations at orders three and above have absent residual spaces.
This proves existence of a finite closed completion. It does not claim
explicit correction coefficients unless they have also been constructed.

## 3. Identity-complex reductions and their exact limits

For complete native complexes, specialization gives

```text
0 -> I -> C -> C/I -> 0.
```

Taking the stated even highest-weight multiplicities is exact over the
rationals. If complete evidence proves `H_Y(C)=0`, the existing
connecting-map description is

```text
H_Y(C/I) = (I_(Y+1) intersect Q0(C_Y)) / Q0(I_Y).
```

No assumption `H_(Y+1)(C)=0` is made. If `H_Y(C)` is not zero, the same
quotient describes the finite fortuitous quotient by the stable image;
it is not the whole finite cohomology. In particular, a zero fortuitous
quotient alone does not prove an acyclic quantum incoming source.

### Two independent ways to certify the required intersection

The exact formal-map route projects the complete target identity space
against the complete formal boundary space, retaining the full residual
in its formal quotient. Rational reconstruction is followed by equality
of every native coefficient. A kernel of that complete projection gives
the intersection, not merely closed identity cohomology.

The joint-functional route applies `Q0` functionals and universal Cartan
functionals to the same identity vectors in `I_(Y+1)`. These universal
Cartan evaluations may use a larger symplectic rank: they are maps on
`C`, not on `C/I`. They annihilate every universal classical boundary.
All image components and all functionals must belong to one joint matrix.
If independent lower bounds give

```text
rank(Q0 on I_Y) + rank(joint map on I_(Y+1)) = dim I_(Y+1),
```

then nilpotence and boundary annihilation force the joint kernel to be
exactly `Q0(I_Y)`. Every universal boundary in `I_(Y+1)` lies in that
kernel; the required intersection therefore equals `Q0(I_Y)`.

Neither route requires the identity complex to be acyclic. Neither
permits adding ranks of separately projected fermion components. Fixed
integer functionals can compress the full images for a lower-bound
minor; an unsaturated minor provides no upper-bound conclusion.

### Formal stable-cohomology exclusion remains an actual obligation

Sp(4)'s first residual target had a complete rational equality

```text
13191 - 10589 - 2602 = 0.
```

Its incoming quantum source had the separate equality

```text
9521 - 3767 - 5754 = 0.
```

Those were complete formal-map certificates at their own charges. The
uniform Cartan-image theorem does not extend these equalities to any
other charge. A future task needs either its own complete adjacent
formal-map ranks, or a separately proved uniform contracting/spanning
theorem whose stated domain includes that task. A character count of
cochains, a vanishing evaluation, or a rank pattern at adjacent gauge
ranks cannot replace this obligation.

## 4. Incoming exclusion: acceptable alternatives

For the unique positive incoming channel, any one of the following is
sufficient if certified on the complete source and applicable quotient:

1. Its entire finite classical cohomology is zero. This can be proved
   by complete finite ranks, or by formal acyclicity plus the identity
   intersection criterion above.
2. Its entire finite classical cohomology is spanned by products of
   single-graviton classes. The adopted all-order completion theorem
   then makes its outgoing first differential zero. A stable-image
   surjectivity certificate needs an explicit bridge identifying that
   stable image with this completed multigraviton span; it must not be
   silently relabelled as a complete spanning proof.
3. Compute the complete first-page map into the parent and show that
   its image does not contain the parent class, using the full joint
   quotient and an independent exact separating certificate.

Closed completion by itself is not incoming exclusion. Before inverting
`hbar`, a nonzero closed class can be torsion; after inversion it can
vanish. All-order survival in this gate requires both outgoing and
incoming decisions under the exhaustive charge cutoff.

## 5. What the existing Sp(4) evidence actually establishes

The first target's finite acyclicity follows from explicit complementary
identity and formal-quotient witnesses, not a guessed identity rank:

```text
dim I12 = 63,
rank Q0(I11) >= 58,
independent classes of I12 modulo formal boundaries >= 5,
58 + 5 = 63,
finite incoming rank = 10589 - (156 - 58) = 10491,
finite outgoing rank = 2602 - 58 = 2544,
13035 - 10491 - 2544 = 0.
```

The second target has

```text
1451 - 1198 - 227 = 26,
rank(Q0, finite Cartan) = 253 = 1451 - 1198.
```

This establishes Cartan injectivity on all 26 classes. Its cochain
Cartan rank 31 is not a cohomology dimension.

For the incoming source, the independently supported boundary rank is
116 and the packet-root final review accepts the independently replayed
joint rank 195. They imply

```text
116 + 195 = 311,
finite incoming rank = 3767 - (132 - 116) = 3751,
finite outgoing rank = 5754 - 116 = 5638,
9389 - 3751 - 5638 = 0.
```

The packet-root `FINAL_RESULTS.md`, `SURVIVAL_PROOF.md` and
`FINAL_REVIEW.md` supersede the preserved historical README's pending
status. The known Sp(4) parent consequently has the complete formal
survival decision under the stated manuscript hypotheses. This review
inherits that accepted result; it did not rerun the 195-row calculation.
The result earns no new discovery or Pro-budget point.

## 6. Required generic routines before a discovery-and-lift trial

These are scientific output contracts. Existing code can implement a
contract, but its existence alone does not certify a new task.

| Routine | Required complete output | Existing starting point or missing bridge |
|---|---|---|
| Native sector compiler | Every allowed letter, derivative distribution, length, parity component and even highest-weight equation | Current complete mixed/native compiler; preserve literal conventions |
| Independent characters | Stable and finite dimensions, by all coupled components, and full identity dimensions | Character engines exist; target-dependent evaluations belong to trial |
| Literal identity generator | Rational Pfaffian identities with complete signs and reproducible recipes | New generic `pfaffian.py`; independent convention review still required |
| Identity completeness | Nonzero native-coordinate minor reaching the exact character deficit | Must fail as unknown when unsaturated |
| Highest-weight identity restriction | Complete simultaneous raising kernel with a valid rational lift from modular coordinates | Unit-minor/good-reduction certificate, not unproved residue-vector highest weight |
| Identity differential | Full coupled `Q0` on identities, nilpotence, image minors, exact saturation decisions | Identity engine under construction |
| Formal boundary/cohomology solver | Complete adjacent rational ranks or an applicable proved uniform contraction; all terminal stable classes retained | Existing formal builder and `identity_quotient.py` are starting points; generic low-cost replacement is not yet proved |
| Positive connecting representative | Actual rational preimage of a nontrivial identity defect, closure modulo exact identities, exact non-exactness detector | Zero-only identity saturation does not supply it |
| Primitive and novelty quotient | Complete proper products, descendants and accepted-family span, reduced jointly | Generalize Sp(4) proof by actual character/representation inventories; no copied absence claim |
| Quantum channel compiler | All incoming and outgoing orders from original gradings, with each excluded block justified | Section 1 supplies a uniform proof; specialization belongs to trial |
| Finite Cartan certificate | Actual finite-group joint `Q0`/Cartan minor with complete upper bound | Existing last-target method; no higher-rank evaluations substituted |
| Incoming decision | One complete alternative in section 4 | No generic automatic bridge currently supplied by this review |
| Quantum fallback | If theorem-based certificates fail, all allowed `Qr`, full correction solve, all homogeneous freedom and complete lower-page quotient | Bare `Q2`, one chosen correction or a nonzero raw residual is insufficient |
| Independent replay | Independently reconstructed decisive identities, native images, minors and detector equations | New wrapper around the same implementation is insufficient |
| Budgeted runner | Fresh inputs, all attempts, wall and total process CPU, aggregate memory, disk, agent/tool/human log, verified output inside limits | Must be ready before task disclosure/fresh attempt |

For the modular highest-weight step: character dimensions plus a unit
minor must identify the full identity lattice over rationals with
denominators prime to the chosen prime. The raising rank modulo that
prime must attain its known rational rank. Only then does its modular
kernel lift to a complete rational highest-weight basis. Modular `Q0`
minors on this kernel are valid rational lower bounds. Integer residue
combinations must not be called exact highest-weight polynomials without
rational reconstruction and full coefficient checks.

## 7. Honest task-disclosure accounting

The immutable protocol requires a frozen engine, dependencies and allowed
input manifest before disclosure. The clock runs from disclosure to
completed independent verification. All agents share the resource pool;
target-dependent reasoning, code edits, retries and mathematical work
belong to the trial history. Absence of a numerical computation does not
by itself permit resetting a clock after target-specific preparation.

During the current strategy discussion, the Sp(5) group and suggested
parent/companion charges were explicitly discussed before the new generic
engine was frozen. They must not later be described as first disclosed at
registration. This review generated no Sp(5) task-specific answer data.
The uniform proofs here are parameterized statements, not a certified
Sp(5) result.

The same original protocol explicitly permits a later fresh B06 attempt,
provided earlier attempts remain visible and no case-specific outputs
are reused. Therefore the discussion does not permanently disqualify the
candidate window. Two honest options remain:

- After freezing the generic engine, disclose an as-yet undisclosed
  complete task/window and start its first trial with empty task data.
- Record the earlier candidate-specific preparation and perform an
  explicitly fresh later attempt, with the permitted generic inputs
  frozen, no prior task-specific output imported, and every new
  specialization and independent verification inside the new budget.

The latter is not a claim that the earlier work was inside the new clock.
Any target-specific certificate or code disguised as a generic input
invalidates that boundary. B07's stricter frozen three-task no-repair
batch rule must not be silently substituted for B06's explicit retry
rule, nor used to weaken B06's no-answer-input requirement.

The unchanged inclusive bounds are 3600 wall seconds, 14400 total CPU
seconds, four cores, 17179869184 aggregate memory bytes, and 10737418240
task-data bytes. An incomplete, interrupted or over-budget attempt earns
no partial credit and stays in the history.

## Primary source pins

Results repository: `lbotao399-stack/quantum-lifts-results`, commit
`b53ba0259fe795481ed40c8c46ebc3ec53b5b7df`.

- `research-roadmap/unified/MILESTONES.md`, F-B06 and its source protocols.
- Original `research-roadmap/lbt-gpt-benchmark/README.md`, commit
  `cde4e5b59cc3a3af8224fe38805447a410c0d26a`, Pro-trial resource boundary
  and explicit later-fresh-attempt clause.
- `algorithms/sp4_outgoing_20261204/FIRST_TARGET_PROOF.md`, blob
  `52bec13779fbae85915d6cc123cd9340a96ae5ad`.
- `algorithms/sp4_outgoing_20261204/LAST_TARGET_PROOF.md`, blob
  `69a7232f2a4438ba4ceba1f39a78f664f683bab0`.
- `algorithms/sp4_incoming_completion_20261205/README.md`, blob
  `98f55cb59b0ca6b7f777a470e758be2190bcacfc`.
- `algorithms/sp4_quantum_checkpoint_20261204/FINAL_RESULTS.md`, blob
  `559c59f7b31ae9a39bd5730e3baa46971874e5a3`.
- `algorithms/sp4_quantum_checkpoint_20261204/SURVIVAL_PROOF.md`, blob
  `36d7f5e72cbce3a6076f28987a6b09152e5ec896`.
- `algorithms/sp4_quantum_checkpoint_20261204/FINAL_REVIEW.md`, blob
  `0ad8133e127d05503a426ecf87694090b972ee71`.
- `research-roadmap/unified/reviews/2026-12-04-sp4-incoming-identity-criterion.md`.
- `research-roadmap/unified/reviews/2026-12-04-sp4-augmented-incoming-review.md`.
- `algorithms/quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md`, blob
  `bedc5b1a3fb2b19421211f48ed2192b0bf109376`.
- `algorithms/sp4_discovery_20261204/NOVELTY_INDEPENDENT_REVIEW.md`.

Primary manuscript: `lbotao399-stack/All-loop-holomorphic-kernels`,
commit `dce551d92bb68944579064e256fbc07a797deca6`, `main.tex` blob
`ffa0f071313c32d7dd05d53165c4a2b81ee61b29`. Relevant original labels:
`b-00094`, `b-00630`, `prop-ch8-transfer-validity`,
`prop-ch9-subspace-certificate`, `cor-ch9-fortuitous-bound`,
`prop-cartan-image-vanishing`, and `ch9-rescaling-cohomology`.
