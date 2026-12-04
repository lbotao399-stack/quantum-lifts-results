# Complete Sp(4) first-residual target: exact finite acyclicity

Date: 2026-12-04, Asia/Shanghai.

**Result:** the complete native flavour-highest, dotted-spin-singlet sector
`(6,1,1;2,2)_11` has classical cohomology dimension **zero**. Its exact finite
incoming and outgoing ranks are **10491** and **2544**:

```text
13035 - 10491 - 2544 = 0.
```

This rules out the first outgoing quantum obstruction for the Sp(4) parent
class of weight `(7,2,2;1,1)` and length eleven. The second target and the
incoming quantum channel are separate calculations. No explicit first or
second quantum correction polynomial is claimed here.

The manuscript's trace, derivative basis and normalization are unchanged.
Native arrays list dotted entries first, so the machine weight is
`(2,2,6,1,1)`. Below, “formal” means the universal trace algebra with its
graded cyclic and symplectic reversal relations; “finite” means its actual
Sp(4), eight-colour quotient. “Identity space” means the exact kernel of
that quotient map at the indicated length. These are existing native
spaces, including every derivative distribution and homogeneous direction.

## 1. Complete dimensions

The native character calculation gives the following complete highest-weight
dimensions. Rank six is stable through length twelve: its first symplectic
Pfaffian identity has length fourteen.

| Letter length | Formal dimension | Finite Sp(4) dimension | Identity dimension |
|---:|---:|---:|---:|
| 10 | 25890 | 25785 | 105 |
| 11 | 13191 | 13035 | 156 |
| 12 | 2620 | 2557 | 63 |

At length eleven the finite fermion-degree dimensions are 9245 and 3790,
for degrees three and five. Both source degrees contribute to the same
length-twelve fermion-degree-four space and are retained jointly. The
source dimensions at length ten are 11568, 13149 and 1068 for degrees two,
four and six. Their sum is 25785.

Every length-twelve letter has total dotted-plus-flavour degree one.
Its classical differential is zero, so this is the terminal space in the
fixed weight. The corresponding stable terminal cohomology dimension is
`2620 - 2602 = 18`; it is not zero.

## 2. Complete formal acyclicity

`first_target_formal.py` constructs all 13191 formal highest-weight rows
at length eleven and the complete outgoing map. Its exact native-word
minor has order 2602 and determinant

```text
522490 modulo 1000003.
```

The complete length-ten basis contains 25890 rows. Every length-eleven
basis row has an actual nonzero native word absent from all other basis
rows. `first_target_coordinates.py` uses those private words to extract
rational coordinates, then reconstructs the **entire** differential
polynomial of each of the 25890 source rows. Equality is checked on all
words, not only the private coordinates.

The differential preserves each trace's total dotted degree and total
flavour degree. These trace-total signatures give 159 complete independent
matrix blocks. Direct FLINT allocation of those blocks yields exact
nonzero minors of total order 10589. This decomposition does not separate
overlapping images merely by source fermion degree.

All differentiated columns square to zero. Consequently the two exact
rank lower bounds exhaust the complete middle dimension:

```text
rank(formal Q0: length10 -> length11) >= 10589,
rank(formal Q0: length11 -> length12) >= 2602,
10589 + 2602 = 13191.
```

Both ranks are therefore equalities, and formal cohomology at length
eleven vanishes.

The independent `verify_first_coordinates.py` applies the separate literal
differential, chooses private coordinates independently, checks all three
raising equations and nilpotence, reconstructs every full polynomial, and
compares every production coefficient. It verifies all 25890 rows.
`verify_first_formal_minors.py` then independently replays all 159 incoming
minors and all 13191 outgoing literal columns, reproducing the order-2602
determinant above. Its receipt records formal cohomology dimension zero.

## 3. Exact finite identities and their complete intersection with boundaries

Formal acyclicity alone does not imply finite acyclicity. The finite trace
identities have to be included in both adjacent spaces.

### 3.1 Actual classical images of finite identities

`first_target_identities.py` constructs full polarized rank-eight
symplectic Pfaffian identities at length eleven. Each is a sum of all 945
signed matchings of ten marked tensor indices, with the remaining vertex
in the complete complementary path pattern. It uses the established exact
highest-weight projector, preserving the existing primitive representative.
Every retained source obeys all three raising equations; its complete
literal classical image squares to zero.

The bounded run retained **58 independent images**, with native-word minor

```text
determinant = 363477 modulo 1000003.
```

It finished after 416 attempts: 217 projected sources were zero, five had
zero image, 136 images were dependent, and 58 were retained. Its original
goal of spanning all 63 terminal identities was not met. The receipt keeps
`terminal_identity_saturated: false`; it is not relabelled as a rank-63
success. At this stage 58 is only a proved lower bound.

### 3.2 Five terminal identities independent modulo all formal boundaries

`first_target_terminal_quotient.py` is a separate exact continuation. It
uses all three complete complementary Pfaffian patterns at length twelve
and projects each full identity into the same highest-weight sector.

It constructs **five** terminal finite identities whose classes are
independent modulo the complete formal boundary space. The ordinary
native-word matrix consisting of 2602 already certified independent
formal boundaries and these five identities has a nonzero square minor:

```text
minor order = 2607,
determinant = 457769 modulo 1000003.
```

The stored order-five Schur complement has determinant 998467 and obeys

```text
522490 * 998467 modulo 1000003 = 457769.
```

The public certificate contains the actual 2602 boundary source indices,
all 2607 native coordinate words, all five complete projected identity
polynomials, and their full Pfaffian recipes. Its decisive assertion is
the ordinary nonzero order-2607 minor; an independent verifier can rebuild
that matrix directly without trusting the Schur-complement implementation.

That independent replay is complete. `verify_first_identity_images.py`
reconstructs all 58 source identities from a separate perfect-matching
enumeration and crossing-sign implementation, applies the rational
highest-weight projector rather than the production integer recurrence,
and applies the native differential rather than the production literal
differential. Every source and image coefficient agrees.
`finalize_first_identity_images.py` authenticates all 116 portable
polynomials and reproduces the determinant 363477 with separate
standard-library modular elimination. Its complete receipt is
`first_target_work/independent-identity-minor.json`; the earlier unused
rank-63 completion flag is preserved as historical provenance.

`verify_first_terminal_quotient.py` independently expands all five
length-twelve Pfaffian recipes, checks exact highest weight and closure,
reconstructs all 2602 boundary polynomials, and directly evaluates the
order-2607 determinant 457769. It does not use the production Schur
complement. `first_target_work/independent-terminal-quotient.json` records
the complete finite rank conclusion and pins all its inputs.

There were 18 attempts, with nine zero projections, four dependent classes
and five accepted classes. Accepted patterns are two, zero, two, zero and
two. No random zero is used to assert a polynomial identity. The identities
are literal Pfaffian tensor identities; randomness only selects explicit
recipes for nonzero minors.

### 3.3 The two lower bounds determine the exact intersection

The full length-twelve identity space has dimension 63. The five classes
above prove that its intersection with formal boundaries has dimension
at most

```text
63 - 5 = 58.
```

The 58 actual differentials of length-eleven identities lie in that
intersection. Therefore

```text
dimension(formal length12 boundaries intersect finite length12 identities) = 58,
rank(Q0 on the complete length11 identity space) = 58.
```

The second equality follows without claiming that the sampled 58 source
identities span the 156-dimensional source identity space: their images
already exhaust the entire allowed intersection.

## 4. The finite ranks and cohomology

Formal length-eleven cohomology is zero, so every formal closed
length-eleven cochain is a formal incoming boundary. The intersection of
the formal incoming image with the complete length-eleven identity space
is exactly the kernel of `Q0` on that identity space. Its dimension is

```text
156 - 58 = 98.
```

Quotienting the full maps by the finite identities therefore gives

```text
rank(finite Q0: length10 -> length11) = 10589 - 98 = 10491,
rank(finite Q0: length11 -> length12) = 2602 - 58 = 2544,
dim finite H11 = 13035 - 10491 - 2544 = 0,
dim finite H12 = 2557 - 2544 = 13.
```

Equivalently, the five-dimensional terminal cohomology of the identity
complex injects into the eighteen-dimensional formal terminal cohomology;
its kernel is zero. Requiring the identity complex itself to be acyclic
would have been an unnecessarily strong condition and is false here.

Finite evaluation intertwines `Q0`, so identities form a subcomplex.
Taking even highest-weight multiplicities is exact in these finite
characteristic-zero modules. Thus the quotient argument applies to the
complete stated highest-weight sector, with no omitted finite relations.

## 5. Quantum scope

The full differential is equivariant for the even flavour and dotted-spin
actions. The parent **class** is highest weight by its existing proof;
the original 47330-term cochain need not itself be literally highest.
An equivariant representative projection places its first residual in
the complete sector just proved acyclic.

From the existing perturbative equations,

```text
Q0 O0 = 0,
Q0 Q1 O0 = -Q1 Q0 O0 = 0,
Q0 O1 = -Q1 O0.
```

The last equation has a solution because every closed first residual in
this complete finite target is exact. Every homogeneous `Q0`-closed
addition to `O1` remains allowed. No particular correction was frozen,
and the classical odd transport was not assumed to be a quantum symmetry.

The separate `LAST_TARGET_PROOF.md` proves injectivity of Cartan
restriction on all 26 cohomology classes in the second residual target.
Under the manuscript's adopted pagewise Cartan-image theorem, that result
removes the second obstruction while retaining all first-correction
freedom. Complete exclusion of incoming quantum boundaries for the parent
belongs to the separate incoming calculation.

This is a formal perturbative existence and rank certificate. It does not
claim explicit quantum correction coefficient arrays, a new physical
operator comparison, an instanton result, or a score increment by itself.

## 6. Bounded execution and preserved failure

Every construction stage uses one CPU worker, a 3 GiB address-space cap,
and a 600-second CPU soft limit with a 601-second hard limit. The
independent formal minor verifier uses a tighter 2 GiB address-space cap.

The first length-ten rank attempt failed in SciPy's dense advanced-index
path, requesting a 2.15 GiB temporary after saving the complete basis.
`FIRST_TARGET_FAILED_ATTEMPT.json` preserves the exact source hash, failure,
basis hash and known stage timing. Its total CPU time is explicitly null
because it was not measured. The replacement retained all native rows and
reconstructed all complete polynomials before using the smaller exact
coordinate matrices.

| Stage | Recorded CPU seconds | Recorded peak RSS, KiB |
|---|---:|---:|
| Formal outgoing construction | 51.820748249 | 1035624 |
| Complete lossless incoming recovery | 110.124490528 | 1160868 |
| Independent full coordinate replay | 83.536443143 | 176420 |
| Independent formal-minor replay | 28.514964075 | 312392 |
| 58-image stage, before final export | 541.924327176 | 2605356 |
| Five terminal quotient classes, before final minor/export | 36.653155595 | 2555756 |
| Independent 58 source/image coefficient replay | 179.153858160 | 420508 |
| Independent portable-polynomial authentication and order-58 minor | 39.230856761 | 457988 |
| Independent five identities and direct order-2607 minor | 10.712758770 | 267640 |

The two explicitly labelled partial-stage timings are the precisely stored checkpoint intervals, not
invented whole-process measurements; their complete executions exited
successfully under the stated hard resource limits. RSS values are those
recorded when assembling the receipts. They are not claims of a separate
external process monitor.

The constructor's log word `registered` refers only to locally fixed
run parameters and complete target inventory. These calculations were not
publicly preregistered and do not claim a preregistration-dependent
discovery or performance gate.

## 7. Reproduce

From the repository root, use a fresh work directory. The basis-only
utility regenerates the same complete row order without deliberately
repeating the documented failed dense-rank path. It records its own fresh
source provenance; it does not impersonate the historical checkpoint.

```sh
python -B algorithms/sp4_outgoing_20261204/first_target_basis_only.py --work NEW_FIRST_TARGET
python -B algorithms/sp4_outgoing_20261204/first_target_formal.py --length 11 --work NEW_FIRST_TARGET
python -B algorithms/sp4_outgoing_20261204/first_target_coordinates.py --work NEW_FIRST_TARGET
python -B algorithms/sp4_outgoing_20261204/verify_first_coordinates.py --work NEW_FIRST_TARGET --output NEW_FIRST_TARGET/independent-coordinates.json
python -B algorithms/sp4_outgoing_20261204/verify_first_formal_minors.py --work NEW_FIRST_TARGET --output NEW_FIRST_TARGET/independent-formal-minors.json
python -B algorithms/sp4_outgoing_20261204/first_target_identities.py --work NEW_FIRST_TARGET
python -B algorithms/sp4_outgoing_20261204/first_target_terminal_quotient.py --work NEW_FIRST_TARGET
```

For the frozen identity coefficient checker, use a staging directory that
contains only the checkpoint. This avoids its obsolete whole-JSON loading
path; the separate finalizer authenticates the complete portable export
one polynomial at a time. No source or polynomial content is changed.

```sh
mkdir NEW_IDENTITY_REPLAY
cp NEW_FIRST_TARGET/first-target-identity-images.pkl.gz NEW_IDENTITY_REPLAY/
python -B algorithms/sp4_outgoing_20261204/verify_first_identity_images.py --work NEW_IDENTITY_REPLAY --output NEW_FIRST_TARGET/independent-identity-images.json
python -B algorithms/sp4_outgoing_20261204/finalize_first_identity_images.py --work NEW_FIRST_TARGET --output NEW_FIRST_TARGET/independent-identity-minor.json
python -B algorithms/sp4_outgoing_20261204/verify_first_terminal_quotient.py --work NEW_FIRST_TARGET --output NEW_FIRST_TARGET/independent-terminal-quotient.json
```

The bounded identity sampler can stop at a different attempt count on
another host. Its actual achieved rank is retained in its receipt and read
by the subsequent quotient calculation. Scientific rank claims require
the two complementary lower bounds to sum to the complete identity
dimension, followed by independent decisive replay.
