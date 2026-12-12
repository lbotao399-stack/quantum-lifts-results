# Independent acceptance of the complete Schur product window

**Decision: accept unchanged gate L-F05 for the registered SU(4) window.**
This review independently checked the scientific argument and reran the
native contraction reviewer on the packet at
`ee4585bc41bc4fd8e2e06567b2e6139b019ab47a`. It does not change the ledger.
The prospective registration is commit
`ca24e177ba511dc069f24ebbb59e200e9e6b4dca`.

The subject is [the Schur product packet](../schur_products_20261212/README.md),
with every scalar count from 0 through 6 and every positive dotted-gaugino
count from 0 through 3. The nonscalar generators are the unrescaled
defining traces

\[
\operatorname{Tr}(\lambda_+\gamma^1),\qquad
\operatorname{Tr}(\lambda_+(\gamma^1)^2),\qquad
\operatorname{Tr}(\lambda_+(\gamma^1)^3).
\]

The three scalar traces of degrees 2, 3 and 4 are retained, together with
every product in the rectangular window. The saved letters `A`, `B`, `C`
and digits `2`, `3`, `4` are the upstream export labels. No generator or
physical normalization is changed by this review.

## Native reconstruction

The executed `review.py` imports no production code. It independently
constructs the SU(4) colour contractions by trace joining and splitting,
enumerates all source columns, and computes an adjoint Weyl character for
the full finite-colour upper bound. Our replay reproduced the committed
scientific output byte for byte:

| Exact quantity | Reproduced value |
|---|---:|
| Complete charge blocks | 28 |
| Graded-cyclic trace expressions | 169 |
| Independent finite cochains | 116 |
| Finite-colour identities | 53 |
| Native source columns | 358 |
| Independent incoming boundaries | 86 |
| Survivor classes | 30 |
| Full raw radial matrix entries | 3,697 |
| Ordered binary products | 151 |
| Nonzero ordered binary products | 127 |
| Ordered triple products | 454 |
| Nonzero ordered triple products | 329 |
| Product pairings against all allowed bras | 1,148 |

The reviewer checks the raw product vectors directly against every
incoming boundary. Each pairing vanishes. Positive boundary and product
determinants saturate the independent character dimensions. No operation
that projects an ambient state onto a chosen subspace is used in this
review.

The additional [verify.py](verify.py) was written separately from both
upstream implementations. It reconstructs all basis words from the
three polynomial and three exterior generators, enumerates every ordered
product and triple, and reproduces the complete tables. It also evaluates
the diagonal determinant as an integer polynomial after imposing the
traceless constraint. The determinant of the three rows of differences
of powers of scalar eigenvalues is exactly minus the four-variable
Vandermonde. The exported polynomial has 18 nonzero coefficients. This
checks the characteristic-zero independence argument without sampling
eigenvalues or fitting a polynomial.

## The physical comparison meets the missing obligation

The previous SO gluino table left an interacting composite conversion
undetermined. The present packet fixes a different, explicit physical
observable prospectively: the separated four-dimensional chiral product
in the complete Schur frame transported by the physical conformal
perturbation connection along a fixed weak-coupling ray.

Three ingredients close its comparison.

1. **Complete physical charges.** The full native charge equations force
   the two omitted nonnegative degrees to satisfy their sum equal to zero.
   Both degrees therefore vanish. At the target length every letter is
   the chosen scalar or positive dotted gaugino. The only preceding
   degree-two letters give the two recorded native boundary insertions.
   Consequently the calculation includes every competing leading
   physical direction at these charges, including all finite-colour
   relations. This is a charge consequence, not a restriction to selected
   representatives.

2. **Physical existence before using nonrenormalization.** Independent
   scalar parents have nonzero polynomial restrictions on ordinary
   commuting scalar vacua. Acting by the stated exact supersymmetries
   gives the exterior gaugino rows on that diagonal. The Vandermonde
   calculation proves their independence. These descendants saturate the
   upper bound from the complete leading physical charge and its adjoint.
   Thus the 30 weak-limit vectors correspond to actual protected states;
   preservation of the native formal differential alone is not used to
   infer that fact. The exact superconformal algebra and unlifted scalar
   vacua are the physical assumptions already stated in the packet.

3. **Complete tensor and metric transport.** The charges obey the Schur
   conditions and the Hall–Littlewood anti-chiral condition. Beem et al.
   identify this ring in Section 3.1.1 and establish nonrenormalization
   of Schur three-point functions in Section 3.4.2, equation (3.66).
   Baggio, de Boer and Papadodimas, Section 2.1, formulate the result
   covariantly with the full operator-mixing connection. Transporting
   all input and output indices therefore fixes the separated product
   tensor and the physical radial matrix in the registered frame.
   Extremal R-spin and dotted-spin couplings select the required
   four-dimensional product coefficient. This is the regular chiral
   product, not an unqualified two-dimensional normal-ordering rule.

The matching calculation retains off-diagonal matrix elements. For the
complete output basis labelled `2AB,BC`, it gives

\[
\begin{pmatrix}30240&-12600\\-12600&9450\end{pmatrix},
\qquad
30240\cdot9450-12600^2=127008000,
\]

\[
\frac{1}{127008000}
\begin{pmatrix}9450&12600\\12600&30240\end{pmatrix}
\binom{-12600}{9450}=\binom01.
\]

Our separate exact arithmetic reproduces both the determinant and this
coefficient vector. The full native review verifies the corresponding
pairings in every other output block.

The marked-product field bound excludes positive-order internal and
cross-factor graphs on every input in this subalgebra. All partial
products stay in the registered window. Hence the complete two
bracketings agree literally, with a zero associativity primitive. This
exclusion supplements the physical nonrenormalization theorem; neither
ordinary multiplication alone nor native outgoing closure would suffice.

## Predictions and unchanged acceptance conditions

All three prospectively fixed pair products are nonzero and have no
positive first incoming order. The triple is also nonzero in both
bracketings. Their exact squared norms are respectively

\[
720,\qquad1260,\qquad9450,\qquad75600.
\]

The charge argument excludes every higher formal incoming order,
including source terms outside the rectangle and all homogeneous
corrections. The independent physical state and tensor arguments above
give their interacting interpretation on the registered perturbative
ray. All induced finite-window relations are therefore precisely those
of the listed polynomial-exterior algebra.

This meets the three original L-F05 requirements: matched quantum
products, complete relations and first incoming decisions, and three
independent native product predictions. The acceptance text does not
require a positive product-lifting differential. No positive differential
or new primitive family is claimed by this review.

The separate prospective claim that at least one raw product would lose
squared norm after accounting for classical boundaries is **false**.
Every loss entry is zero. The raw boundary orthogonality calculation and
the cross-term cancellation in the packet explain that outcome. This
failure remains in both output receipts; it is not a fifth successful
prediction and earns no separate credit.

## Reproduction and primary references

From the repository root:

```sh
python -B algorithms/physical_products_20261212/verify.py
```

The script authenticates every upstream receipt pin, runs the independent
native reviewer with assertions enabled, and writes
[native-review.json](native-review.json) and [review.json](review.json).
The latter records the exact input and reviewer hashes, exit status,
resource measurements, the complete auxiliary polynomial and all
separate finite-window checks. Timing values vary between executions.

- Beem et al., [Infinite Chiral Symmetry in Four Dimensions](https://arxiv.org/pdf/1312.5344v3),
  Sections 2.3, 3.1.1 and 3.4.2: physical Schur conditions,
  Hall–Littlewood anti-chiral ring, protected three-point tensor.
- Baggio, de Boer and Papadodimas,
  [A non-renormalization theorem for chiral primary 3-point functions](https://arxiv.org/pdf/1203.1036v2),
  Section 2.1: operator bundles, regularized separated insertions and
  covariant nonrenormalization.
- Chang and Yin, [1/16 BPS States in N=4 SYM](https://arxiv.org/pdf/1305.6314v2),
  Section 2: the physical charge and letter convention.

Acceptance is confined to the complete registered SU(4) window and its
fixed physical frame. The unfinished SO composite conversion and the
instanton programme retain their existing statuses.
