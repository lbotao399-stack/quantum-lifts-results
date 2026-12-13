# Independent review of the degree-twelve Ward continuation

Reviewed scientific commit: `828828aa0ea3551f6edbafabb0b9edd7ba6d918a`.
Reviewed archival commit: `b8e9d896e97bfe01d2b9591e25e8103d516b0cf4` (PR21).

**Conclusion.** The nine additional complete second-map exclusions and the
two length-four classical-kernel exclusions follow from the declared inherited
inputs and the checks below. They leave exactly five routed charge orbits.
They establish no positive second differential and earn no new score gate.
The canonical score remains 76/100.

## Checks independent of the production endpoint algorithms

`review_pr21_exact.py` reconstructs the endpoint characters from the
supersymmetric Jacobi--Trudi determinant. Its complete symmetric functions
have generating function

\[
\frac{(1+y_1t)(1+y_2t)(1+y_3t)}{(1-x_1t)(1-x_2t)}.
\]

The two `x` variables record dotted labels; the three `y` variables record
odd Taylor labels. All five variables in this character calculation are
commuting weight counters. The determinant is expanded over permutations,
and each required coefficient is computed by exact integer convolution.
Neither the production cell-filling algorithm nor its strip-removal
comparison is imported.

The independent calculation finds all 130 degree-fourteen polynomial source
diagrams and exactly the same five source/target pairs. All **210** source and
target weight coefficients in the 21 routed orbits agree with the archived
receipt. This checks each of the six additional closed-source exclusions,
the three additional endpoint exclusions, and the five remaining compatible
orbits. It does not infer an actual nonzero differential from compatibility.

The same verifier independently builds literal traceless three-by-three
matrices. It reproduces the complete faithful tree determinants **128** and
**−9** used by the two Ward implementations. These are exact nonzero
determinants on the whole six-dimensional universal tree span. Repeated
input or output labels only impose graded symmetries inside that span; a
zero polynomial coefficient supplies its complete polarized value. The
universal triangle reduction and the exhaustive connected colour-graph
inventory remain the stated inputs from
`su3_second_reverse_ward_20261207/UNIVERSAL_COLOUR.md`.

## Length-four classical kernel

For each of the six dotted multi-indices of total degree at most two, the
verifier reads the authenticated native `Q_letter` action on the
field-strength letter. It compares all **36** pairs of source and fermion
jet indices. The coefficient of the ordered scalar/fermion pair is −1 when
the indices agree and zero otherwise; its reverse ordering has coefficient
+1. These give exactly minus the scalar--fermion matrix commutator.

The verifier also checks eight independently chosen nonzero commutators
spanning the entire traceless matrix algebra. For an arbitrary polynomial
in the even field-strength jets, classical closure therefore forces its
derivative with respect to every native field-strength coordinate to vanish.
Independence of the scalar and fermion coordinate monomials prevents
cancellation between different jet indices. In characteristic zero the
polynomial is constant. The two nonzero source charges exclude that constant.

This proves the complete length-four source kernel is zero at
`(2,0,4,4,4)` and `(1,1,4,4,4)`, in both conjugation parities. Every
finite-colour trace relation is already a polynomial identity in these
native matrix coordinates. There is no residual trace-space assumption.

## Earlier-page quotients and all correction freedom

At source degree fourteen and length `L`, the largest active triple has
`17−L` Taylor slots. The first-correction pair bound is `16−L`.
The incoming first-page source boundaries have degree fifteen and pair
bound `17−L`; the corresponding target-page bounds are no larger.
The authenticated first-order packet and the new second-order checks through
twelve slots therefore cover the entire relevant quotient for every
`L≥5`. The separate length-four argument supplies the only missing source
columns; no degree-thirteen Ward identity is presumed.

The displayed descent equation in the PR20 packet holds for an arbitrary
first correction. A homogeneous change of that correction changes the next
residual by the corresponding first-page image, which is zero in the
complete target second-page quotient. This is why the proof must retain
that quotient; a chosen correction alone would not suffice.

For source diagrams `(3,3,3,3,2)` and `(3,3,3,3,1,1)`, the argument uses the
previous complete degree-fourteen derivative-free census and the exact
forward Taylor operations, as explicitly recorded in
`su_full_jet_census_20261206/README.md` under “Two source diagrams for the
three-colour second differential” and in
`su3_second_reverse_ward_20261207/README.md` under “Exact scope for future
length blocks.” These inputs supply closed completions for every copy of
both source diagrams. Their outgoing map is identically zero. The review
does not replace that all-copies theorem by a weight count or a selected
representative, and does not claim to recompute the inherited complete
derivative-free native census.

The remaining three source/target diagram pairs are retained unchanged:

| Source | Target |
|---|---|
| `(5,3,3,3)` | `(7,5)` |
| `(4,4,3,3)` | `(6,6)` |
| `(4,3,3,3,1)` | `(6,5,1)` |

## Corrected command-line failure behaviour

The review found a genuine validation defect in both PR21 native drivers:
their command-line guards rejected only `incomplete`, so a preserved
`nonzero_native_defect` incorrectly returned exit status zero. Both guards
now reject every status other than `complete_zero`. The four existing
degree-eleven/twelve receipts explicitly say `complete_zero`; this defect
does not alter their mathematical outcomes.

`review_negative_controls.py` exercises each real command-line entry point
on the entire degree-seven control domain. The negative control doubles
only the native two-loop Grassmann coefficient in memory. No pinned source
file or first-order coefficient is edited. The resulting nonzero residual,
source, and all four separate composites are archived.

| Driver | Unchanged control | Altered native coefficient |
|---|---|---|
| Production | 12,144 rational equations; `complete_zero`; exit 0 | `nonzero_native_defect`; exit 1 |
| Independent matrices | 6,342 rational equations; `complete_zero`; exit 0 | `nonzero_native_defect`; exit 1 |

An initial degree-five doubling attempt remained zero because its two
two-loop composites vanish identically; it did not exercise the failure
path. That development limitation is preserved in the control receipt.
The degree-seven domain contains nonzero two-loop composites and supplies
the required negative control.

## Reproduction and inherited execution evidence

From the repository root:

```sh
python -B algorithms/su3_remaining_orbits_20261213/review_pr21_exact.py \
  --verify algorithms/su3_remaining_orbits_20261213/review_pr21_exact.json
python -B algorithms/su3_remaining_orbits_20261213/review_negative_controls.py \
  --output /tmp/ward-cli-review.json
```

The full degree-eleven/twelve native evaluation remains the four immutable
`complete_zero` receipts in `su3_ward_next_20261213/native_receipts.json`,
from workflow run `49104871143`, rather than a fresh duplicate production
run by this reviewer. They report 7,457,512 exact rational equations and
zero defects. The full coefficient hashes and unchanged packet are
preserved. The root agent separately verified that public repository
workflows `49116543949` and `49116543933` passed on the exact archival head.
Those workflow statuses are execution evidence, not a substitute for the
mathematical checks above. A new publication must check its own head.

No claim is made about physical energies, instantons, chaos, complete
frontier coverage, the five remaining second maps, or the F4 higher-page
extension.
