# Independent decisive review: F-D03 and F-D05

## Review boundary

This review applies the verbatim tests in
`research-roadmap/unified/source-tests.json`, frozen at commit
`ae0b6e5dad68d84df171d93af43ca415e302dba2`. It does not change a test, weight,
dependency, normalization, or score. The new theorem and the review's
supplementary exact algebra are in
[UNBOUNDED_SUPPORT_PROOF.md](UNBOUNDED_SUPPORT_PROOF.md).

**Verdict:** the mathematical evidence supports F-D03 and F-D05 in the scopes
below. The separate fresh direct SO11/SO14 full-image verification has also
completed. The review does not replace that autonomous-solver requirement
with an unproved symmetry assertion.

## F-D03: what the nonconstant observable actually is

The object is the identified family of **complete target cohomology classes
`d1[O0]`**, where O0 is the already specified orthogonal Pfaffian source and
its original reversal primitive. The rule describes the support of that
image family. It is not a rule for a raw coefficient, ambient dimension,
forbidden charge, or the first nonzero page in a sector whose later pages
have not all been classified.

The finite training domain is exactly
`r=3; 6<=p<=11; N=p+7 or N=p+8`. The proposed law is its unbounded extension
to `p>=6`: the complete image is nonzero except at `p=6,N=14`, where the
whole image is zero. The exception is the single low boundary of the second
rank branch, equivalently `p=r+3` and `N=p+2r+2` on this fixed r=3 slice;
it is not an arbitrary list of fitted sectors.

| p | N | Algebra rank | j | Selected coefficient | Complete d1 class |
|---|---|---|---|---|---|
| 6 | 13 | 6 | 36 | -45 | Nonzero |
| 6 | 14 | 7 | 36 | 0 | Zero in all 257 coordinates |
| 7 | 14 | 7 | 42 | -135 | Nonzero |
| 7 | 15 | 7 | 42 | -45 | Nonzero |
| 8 | 15 | 7 | 48 | -180 | Nonzero |
| 8 | 16 | 8 | 48 | -90 | Nonzero |
| 9 | 16 | 8 | 54 | -150 | Nonzero |
| 9 | 17 | 8 | 54 | -90 | Nonzero |
| 10 | 17 | 8 | 60 | -90 | Nonzero |
| 10 | 18 | 9 | 60 | -60 | Nonzero |
| 11 | 18 | 9 | 66 | -42 | Nonzero |
| 11 | 19 | 9 | 66 | -30 | Nonzero |

This supplies twelve certified sectors, four actual algebra ranks, and six
levels. All eleven positive entries are promoted from a selected coordinate
to a **complete cohomological nonzero** by the full-target finite-relation
bound. The zero entry uses the independent full 257-coordinate affine-in-N
identity, not its one vanishing coefficient. Its source is nonexact by the
source-length injectivity argument and a stable derivative coefficient 540.

The exact output is determined without a sector table:

\[
\frac{45\,2^{p-7}}{(p-6)!}(2N-3p-10),
\qquad
2N-3p-10=
\begin{cases}
4-p,&N=p+7,\\
6-p,&N=p+8.
\end{cases}
\]

The complete zero certificate is additionally essential at the second
branch's boundary. The mechanism is the interaction of an extremal
finite-colour source relation with a target weight whose fermionic
occupation forbids every possible determinant relation. Thus a
nonzero stable target coordinate survives the **entire** finite quotient.

The twelve cases are training data. No held-out F-D04 claim is made.
The separate 24 public controls validate old known cases and native
normalization; they are not counted as new discoveries. The broader
registration's r=5 and r=7 zero-corner conjectures remain explicitly
unresolved, and neither is substituted into this certified table.

## F-D05: the original unbounded positive domain is proved

The proof covers every odd r at
`N=p+2r+1, p>=r+3` and
`N=p+2r+2, p>=r+4`, including the low cases in these domains.
This includes the positive domain in the original pre-computation
registration. It does not replace that registered domain by a convenient
finite set or claim proof of its separately marked speculative zero corners.

The decisive checks were:

1. **Complete relation ideal.** The orthogonal second fundamental theorem
   applies to all endpoint contractions. Projection to skew adjoints and
   the required bosonic/exterior letter symmetries is exact in characteristic
   zero. The ghost-path bound yields `N<=p+2r` for any target relation;
   therefore the target is injective at the two relevant ranks.
2. **Complete classical boundaries.** The target has jet excess zero. All
   Q0 predecessors have exactly one second jet, whose native image is an
   adjacent graded commutator. Every finite reflection-even predecessor
   lifts by the first fundamental theorem. A boundary cannot be hidden in
   another colour or symmetry direction.
3. **Universal coefficient.** The 19 local orientations exhaust the
   selected bilinear coordinate by trace-factor counting. The mixed and
   five-scalar identities are checked as full auxiliary polynomials
   **before** scalar projection, so they hold at every marker order.
   The determinant differential and quadratic/Wick identities give the
   scalar factorial multiplier for all odd r. Neither r nor p is inferred
   by fitting finitely many results.
4. **Independent p audit.** The review's `uniform_r3_review.py` performs an
   exact symbolic occupancy calculation with zero finite p samples. Its
   three contributions reproduce the uniform r=3 formula term by term.
5. **All corrections.** A nonzero full d1 class makes `Q0 O1=-Q1 O0`
   unsolvable. Adding any homogeneous correction or changing the leading
   representative by a boundary cannot alter its cohomology class. Higher
   bare quantum terms cannot change an order-one obstruction.
6. **Physical consequence.** With the explicitly stated native-to-physical
   operator and filtration comparison, and the unitary adjoint/inner-product
   hypothesis for interpreting recombination, the source at
   `E=3p-1/2, R_I=p-1/2, J_L=1/2, J_R=0` maps nontrivially to the target at
   `E=3p, R_I=p, J_L=J_R=0`. Both have `j=6p`. The prescribed direction
   cannot first lift at a later page. This is a uniform no-go consequence,
   not a finite failed search or an anomalous-dimension estimate.

The theorem concerns the specified leading class. Adding a different leading
cohomology class changes the question and may permit cancellations; the
proof neither asserts full-sector acyclicity nor claims a full map rank.

## Novelty and nonclaims

The source template, native quantum kernel, r=1 theorem, and isolated r=3
examples were already public. They receive no new discovery credit here.
The new result is the uniform support/rank-wall mechanism and its
cohomological first-hit consequence at higher marker order, together with
the complete nonconstant r=3 training rule. No independent primitive-family
credit is requested.

The obvious r=1 dressing does not inherit the new rule at these ranks.
Matching the r=3 ancestor weights would require the r=1 parameter `p-2`
and three scalar-bilinear factors. That r=1 expression has Pfaffian degree
`p+3`, below both `N=p+7` and `N=p+8`, and is not the finite-colour relation
that closes this source. More directly, the same endpoint argument at
that r=1 relation's weight permits a finite relation only if `N<=p+2`.
Its nonzero stable derivative therefore remains nonzero at the new ranks.
This excludes that particular inherited-product shortcut, without asserting
that every possible product decomposition has been classified.

The exact SO14 outgoing closed continuation is not a proof of a nonzero
permanent cohomology class. Incoming quantum differentials from
jet-excess-two source spaces remain unresolved. No protected SO14 state,
new primitive generator, frontier improvement, or positive N4 d2/d4 lift
is inferred.

## B03 covariance issue kept separate

The chosen native reversal primitive is not automatically equivariant
modulo Q0 boundaries. Its composite terminal first image was reconstructed
from ten joint highest-weight probes, but an explicit local covariance
proof was not supplied. Agreement with known coordinates does not by
itself prove that omitted coordinates vanish for a new autonomous run.

The accepted resolution is `full_first_native.py`: enumerate all 1,972
ordered target words, all 181,596 native inverse parents, and every one of
the 257 quotient coordinates directly. The completed receipt has
`complete:true`, `processed_parent_count:181596`, and
`omission_theorem_used:false`. It took `1285.4232530259997` seconds.
The independent review then compared **all** coordinates, not just the
number of nonzero entries. SO11 agrees with the separate reconstruction in
every coordinate and has 122 nonzero entries; SO14 agrees with both the
separate reconstruction and independent affine-in-N calculation in all
257 coordinates, all zero. The full target bases also agree. Exact hashes
and comparison results are retained in
[independent-full-first-review.json](independent-full-first-review.json).
Thus the covariance omission gap is closed by direct computation, without
asserting a theorem about h that has not been proved.

The SO11 panel's singlet source metadata is separately justified by the
explicit [whole-chain projection](SINGLET_CHAIN_PROJECTION.md), its complete
representation spectrum, and the executable native projector. It is a
deliberate representative change applied to every chain coefficient and
fixes S^6 exactly. It does not assert that h is equivariant or that its
projected source equals its unprojected source in cohomology. The F-D03/F-D05
family reviewed above remains the originally prescribed unprojected h(R)
family in the complete charge weight.
