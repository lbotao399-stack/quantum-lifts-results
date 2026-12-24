# Independent acceptance of the five complete second-page zero maps

**Accepted:** all five remaining routed ordinary-charge orbits have zero
induced second-page map, at every source length and in both conjugation
parities. The original two-prime requirement is satisfied. The canonical
score change is **zero**: this is a complete negative decision and does not
satisfy the positive second-differential gate.

The separate [machine audit](review_five_orbit_acceptance.json) authenticates
the native receipts, independently rebuilds every saturation equation and
the full target-character test, and reconstructs the four exact integer
Cartan minors from their complete coefficient packets. Its
[implementation](review_five_orbit_acceptance.py) uses no production bounds
aggregator. All **98** records in the previously published
[manifest](PUBLICATION_PACKET_20261213.json) still have their original size
and SHA-256. That manifest has not been extended or overwritten.
The separate completion manifest's **22** files and its **226** inherited
input pins also verify exactly. Its earlier review-pending statement is
preserved as a historical checkpoint; this acceptance is a separate file.

## 1. Complete native dimensions and rational saturation

The complete ordinary rotation-highest weight is `(6,5,1,0,0)`. The
independent finite-colour character calculation counts both conjugation
parities and all trace identities. The complete adjacent differential ranks
and Cartan-kernel dimensions are:

| Letter length | Complete cochains | Incoming rank | Outgoing rank | Joint rank with Cartan | Classical cohomology | Cartan kernel |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2 | 2 | 0 | 2 | 2 | 0 | 0 |
| 3 | 44 | 2 | 42 | 42 | 0 | 0 |
| 4 | 488 | 42 | 442 | 446 | 4 | 0 |
| 5 | 2166 | 442 | 1722 | 1724 | 2 | 0 |
| 6 | 5292 | 1722 | 3551 | 3570 | 19 | 0 |
| 7 | 7379 | 3551 | 3820 | 3828 | 8 | 0 |
| 8 | 6006 | 3820 | 2180 | 2186 | 6 | 0 |
| 9 | 2832 | 2180 | 652 | 652 | 0 | 0 |
| 10 | 744 | 652 | 92 | 92 | 0 | 0 |
| 11 | 98 | 92 | 6 | 6 | 0 | 0 |
| 12 | 6 | 6 | 0 | 0 | 0 | 0 |

The native determinants initially prove rational **lower bounds**. A
finite-field rank is never used as a rational upper bound. Every displayed
equality follows from the full cochain dimension, the complex identity,
and either a zero cohomology upper bound or the independent closed classes.

For a complete cochain space, the incoming classical image lies in the
kernel of the outgoing map and also in the kernel of Cartan evaluation.
Thus subtracting the incoming rank and joint rank from its dimension gives
the dimension of the Cartan kernel on classical cohomology. The second
subtraction below additionally includes the independently closed Cartan
classes:

```text
488  - 42   - 446          = 0
2166 - 442  - (1722 + 2)   = 0
5292 - 1722 - (3551 + 19)  = 0
7379 - 3551 - (3820 + 8)   = 0
6006 - 3820 - (2180 + 6)   = 0
2832 - 2180 - 652          = 0
744  - 652  - 92           = 0
98   - 92   - 6            = 0
6    - 6    - 0            = 0
```

The length-four dimension requires an adjacent-degree argument. The two
explicit closed classes at length five give

```text
rank(outgoing classical map at length four)
  <= 2166 - 1722 - 2
   = 442.
```

Its native minor proves the reverse inequality. The length-three equality
`44 - 2 - 42 = 0` fixes its outgoing rank at 42. Hence length-four
cohomology is exactly `488 - 42 - 442 = 4`. A separate four-class product
witness is unnecessary. In particular this conclusion does not infer an
upper bound from the residue 442.

For lengths nine through twelve the adjacent-rank equalities already prove
zero classical cohomology. This independent acceptance does not need to
infer their cohomology from the separate exterior-support calculation.

## 2. Two primes and the complete source behind the selected minor

The registered primes are **1000003** and **1000033**. The audit handles
each prime separately and obtains every row of the table at both primes.
It does not combine complementary incomplete prime runs into a completed
replay.

The last length-eight calculation constructs and certifies **all 6006
source coordinates**. It evaluates literal outgoing entries on **3180
specified original columns**, and finds a minor of order **2180**. Its two
residues are **570788** and **95008**. The determinant columns are sorted
indices in the original 6006-coordinate source. Both calculations use
2534 actual functionals from five of the seven target skeletons. Their
remaining functional sweep is explicitly incomplete; it is not needed
once this lower bound saturates the independent cohomology bound.

The [selected-column review](REVIEW_MINOR_COLUMNS.md) establishes that each
entry is a literal submatrix entry of the original map. It checked all
1872 entries in the independent small control and its full-coordinate
minor determinant 341572. The final input-only adaptation retains all
2174 old pivots and the five smallest source skeletons in full, without
changing native arithmetic or source construction. The
[streaming review](../su3_native_continuation_20261213/REVIEW_STREAMING.md)
checks rational rank lifting, finite-colour basis completeness, insertion
order, determinant signs and the integer overflow bound, including exact
integer determinant controls. The deliberately partial joint control has
rank 32 rather than 42 and correctly leaves a nonzero kernel upper bound.

The large 2180-order determinant is an authenticated native input, not a
claim that this final audit independently expanded all of its entries.
The independent decisive checks are the literal small-matrix arithmetic,
complete domain characters, explicit closed-class coefficients and exact
saturation. The second native prime is the separately registered additional
acceptance gate.

## 3. Independent closed classes and their precise closure statements

| Length | Independent closed Cartan classes | Exact integer determinant |
|---:|---:|---:|
| 5 | 2 | −663552 |
| 6 | 19 | −84495767949234467194240606666752 |
| 7 | 8 | 369768517790072832 |
| 8 | 6 | 8358844170240 |

The final audit reconstructs every displayed small matrix from all stored
Cartan coefficients and recomputes each determinant with integer Bareiss
elimination. The earlier independent three-colour evaluation reproduces all
64 entries of the length-seven matrix and all 36 entries of the
length-eight matrix directly from complete trace representatives, without
using either prior Cartan evaluator.

The length-five, length-six and length-eight classes have zero complete
free-trace classical and dotted-raising residuals. At length seven, six
products have that property. The other two classes are Taylor descendants
of the inherited 229-term finite-colour primitive. Their free-trace
residuals are **not zero**. The full operator intertwining residuals are
zero, and the inherited primitive closes in the full finite-colour
algebra. Derivations preserve its exact trace identities. Their highest
classes admit highest representatives by exactness for the ordinary
rotation group. These are the explicit closure hypotheses in
[CLOSED_SEVEN.md](../su3_native_continuation_20261213/CLOSED_SEVEN.md).

The unsuccessful eight-product attempt remains archived: it has Cartan
rank six and two exact dependencies. It is not silently promoted to an
eight-class proof. The deterministic gzip primitive packet retains every
coefficient, with both compressed and decompressed hashes authenticated.

## 4. Why the auxiliary weight detects every target copy

This step uses the complete **polarized symmetric-group coefficient
module**, not an assertion that an arbitrary category of representations
of a Lie superalgebra is semisimple.

At fixed Taylor degree, label every Taylor slot distinctly. Relabelling
commutes with the native classical differential, finite-colour identities,
charge conjugation and Cartan restriction. Consequently the polarized
kernel and cohomology are representations of a finite symmetric group in
characteristic zero. That representation is completely reducible. Each
partition has its entire multiplicity space, and recovering the two even
and three odd Taylor labels preserves the exact sequences. This is the
inherited full polynomial tensor setting; no smaller cochain space or
preferred cohomology complement is constructed.

The new audit evaluates the supersymmetric Jacobi--Trudi character by a
subset determinant recurrence on **all 76 degree-twelve hook diagrams**.
It computes both ordinary coefficients `(6,5,1,0,0)` and `(7,4,1,0,0)`
and takes their difference to count the ordinary dotted-highest type.
Exactly three diagrams have a nonzero difference:

| Complete Taylor diagram | Rotation-highest multiplicity |
|---|---:|
| `(7,5)` | 1 |
| `(6,6)` | 1 |
| `(6,5,1)` | 1 |

This independently verifies the one-box branching statement used by the
native calculation. If the Cartan kernel contained any multiplicity copy
of one of these polarized summands, the complete detected rotation type
would contain a nonzero kernel. The entire detected type has zero kernel,
so every copy is excluded. Distinct diagrams cannot cancel one another in
this equivariant kernel argument. Both conjugation parities are retained.

The auxiliary weight has physical level 35. Its purpose is to detect these
entire finite Taylor modules. It is not a declaration that the entire
physical-level-35 census is complete.

## 5. Exact Ward scope and all possible source lengths

The source has total Taylor degree 14; the second-page target has degree
12 and one fewer letter. At source length `L`, the active bounds are:

| Required identity domain | Complete active-slot bound |
|---|---:|
| Second-order source triples | `14 - (L - 3) = 17 - L` |
| Pairs in an arbitrary first correction | `13 - ((L - 1) - 2) = 16 - L` |
| Incoming first-page boundaries of the source | `15 - (L - 2) = 17 - L` |
| Incoming first-page boundaries of the target | `13 - ((L - 1) - 2) = 16 - L` |

For every `L >= 5`, all these bounds are at most twelve. They depend on
total degree and length, not on an ordinary weight or a physical-level
cutoff. They therefore hold throughout each full Taylor module used in
the selection argument.

The second reverse Ward certificate covers every symbol through twelve
active slots. The new exact degrees 11 and 12 contribute **7457512**
rational equations in the two implementations, all with zero defects.
The faithful universal colour tensors cover every colour coefficient;
the connected-symbol argument excludes omitted higher arity. The complete
first reverse Ward certificate through twelve slots is compatible with
the same coefficient packet. These are inherited exact operator results,
authenticated here rather than rerun in this final receipt audit.

The largest odd flavour multiplicity gives minimum source length five
for three orbits and four for `(2,0,4,4,4)` and `(1,1,4,4,4)`. At length
four all four letters in those two orbits must be field-strength jets.
The full classical field-strength/commutator argument forces all
field-strength polynomial derivatives to vanish; the nonzero charge
excludes a constant. The previous independent review checked all 36
isolated native coefficients and eight commutators spanning the full
traceless colour algebra. Thus these complete classical kernels vanish,
including finite-colour relations and both parities. A thirteen-slot Ward
identity is not used to discard them.

There are no shorter source lengths. Source length is at most fourteen
because every letter has a positive Taylor degree. At length fourteen the
degree-twelve target would have thirteen letters and is empty. All actual
nonempty targets therefore occur in the twelve-length native certificate.

## 6. Full possible image and the earlier-page quotients

Independent enumeration of all **130** degree-fourteen hook diagrams
gives exactly five compatible source-target pairs for the registered
second-order shift. The two width-three source diagrams
`(3,3,3,3,2)` and `(3,3,3,3,1,1)` are generated, in every multiplicity
copy, by exact forward Taylor operations on the complete derivative-free
classes. Those classes have closed perturbative completions, so these two
restrictions of the actual outgoing page map are zero. This uses the
complete derivative-free source theorem, not selected tested weights.

The remaining possible pairs are precisely

```text
(5,3,3,3)   -> (7,5)
(4,4,3,3)   -> (6,6)
(4,3,3,3,1) -> (6,5,1).
```

All three target modules are Cartan-injective in every length by the
complete-domain proof above.

For arbitrary invariant source and first correction, the full reverse
Ward descent is the inherited exact identity

\[
Q_2\bar P_0O_0+Q_1(\bar P_1O_0+\bar P_0O_1)
=-\bar P_0(Q_2O_0+Q_1O_1)-Q_0\bar P_1O_1,
\]

with `Q0 O0 = 0` and `Q1 O0 + Q0 O1 = 0`. Its gauge remainder vanishes
on invariant polynomials. Exact finite-colour trace identities are zero
polynomials, and all these operators preserve them. The slot bounds above
also cover the complete incoming first-page quotient on the source and
target. Thus the induced map, including those quotients, has the stated
Taylor covariance.

The inherited [pagewise Cartan theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)
uses classical discriminant localization, the closed graviton completions
and the formal quantum product. Multiplication by the nonzero Cartan
discriminant is injective on each exterior coefficient, and the page
product differential is a derivation. Therefore every incoming
perturbative image has zero Cartan restriction, and restriction descends
through every earlier page. These formal-product hypotheses are retained.
No claim about instantons follows.

On each certified target module, an incoming first-page image must
therefore already vanish in classical cohomology. The first-page
survivors form a subspace with the same Cartan injectivity. Any second-page
image has zero Cartan restriction, hence is zero in that target. Outgoing
first differentials have not been discarded: they determine this survivor
subspace.

Adding **any** homogeneous classical cycle to a first correction changes
its second obstruction by a first-page image, which is zero in the full
second-page quotient. The argument therefore holds for every first
correction and its full homogeneous freedom. It does not choose a section
of the correction equations or establish only a bare second-order zero.

## 7. Accepted complete ordinary-charge orbits

| Physical level | Dotted-first source | Dotted-first target | Raw arrows | Complete induced rank |
|---:|---|---|---:|---:|
| 29 | `(1,0,5,4,4)` | `(3,2,3,2,2)` | 6 | 0 |
| 30 | `(2,0,5,4,3)` | `(4,2,3,2,1)` | 12 | 0 |
| 30 | `(2,0,4,4,4)` | `(4,2,2,2,2)` | 2 | 0 |
| 30 | `(1,1,5,4,3)` | `(3,3,3,2,1)` | 6 | 0 |
| 30 | `(1,1,4,4,4)` | `(3,3,2,2,2)` | 1 | 0 |

The independent permutation count is `6 + 12 + 2 + 6 + 1 = 27` raw
arrows. These are exactly the five unresolved routed orbits after PR21.
Earlier exclusions remain unchanged. The acceptance concerns these
complete second-page maps; it does not determine every classical source
dimension, every higher differential, or a positive lifting example.

Reproduce the bounded receipt and exact-character audit from the repository
root:

```sh
python -B algorithms/su3_remaining_orbits_20261213/review_five_orbit_acceptance.py --verify algorithms/su3_remaining_orbits_20261213/review_five_orbit_acceptance.json
```
