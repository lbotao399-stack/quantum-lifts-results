# Direct marked product: an explicit rational boundary to the archived correction

Date: 2026-12-04, Asia/Shanghai.

## Certified result

The direct one-loop marked contraction in the parent audit has 15,122 canonical trace terms. Its native rational highest-weight projection has 17,471 terms. The archived formal Ward-equation correction, independently reconstructed here and checked against the fresh replay, has 6,711 terms.

The complete difference between the **projected direct correction** and the archived correction is explicitly a formal classical boundary:

```text
Q0(boundary_primitive) = highest_weight(P1_marked) - P1_archived
```

| Exact quantity | Value |
|---|---:|
| Difference trace coefficients | 17,342 |
| Difference common denominator | 102,060 |
| Nonzero trace-degree blocks | 21 |
| Primitive trace coefficients | 9,638 |
| Primitive common denominator | 408,240 |
| Full rational residual coefficients | 0 |

Every rational coefficient is retained in `direct_boundary.json.gz`. The primitive is checked against the complete canonical trace dictionary separately in each block and globally. Modular pivots only select rows for reconstruction; they are not the acceptance criterion. The displayed boundary certificate does not require inferring equality from a modular zero or from a cohomology-dimension count.

Certificate SHA-256:

```text
7c03569c2c5bdb78650db9aa9c3096fa45b8b5ea55dcdd194c963dc764c43b11
```

Native source snapshot: `lbotao399-stack/quantum-lifts-results`, commit `9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`. The parent audit provides the direct marked graph evaluation and its input provenance. This directory supplies the explicit cohomological bridge, using the unchanged native classical differential and trace convention.

## Why the projection is explicit

The first attempt tried to put the raw difference in the archived highest-weight boundary space. That restricted solve failed. It does not prove that the raw difference is non-exact in the full weight space.

The actual distinction is visible before solving:

| Cochain | Flavour first raising image | Flavour second raising image | Dotted-spin raising image |
|---|---:|---:|---:|
| Classical product | 0 | 0 | 0 |
| Raw direct one-loop correction | 4,960 | 7,309 | 0 |
| Archived formal correction | 0 | 0 | 0 |
| Projected direct correction | 0 | 0 | 0 |

These entries are numbers of nonzero rational trace coefficients in the raising images. The raw correction is not a vector in the highest-weight complex. Consequently the archived vanishing theorem for that complex cannot be applied directly to it.

The native `full_extremal.project` is applied over the rationals, in the original physical sector `(2,2,12,6,6)`. It fixes the classical product and leaves the full 6,056-coefficient Ward identity unchanged. The resulting difference is in the correct highest-weight complex and admits the explicit primitive above. This is a symmetry projection, with no operator rescaling.

The unsuccessful restricted attempt is retained in `raw_hw_attempt.log`; `raising_diagnostic.json` records the distinction. An unrestricted primitive for the raw first-order difference is not claimed here.

## Covariance and the full quantum class

The complete 1,101-monomial recipe was independently raised as a polynomial in the graded-commuting protected generators. All three raising images vanish exactly. In addition, `check_covariance.py` checks both simple flavour roots on a nonzero direct binary marked correction and verifies, coefficient by coefficient,

```text
raising(product1(A,B))
  = product1(raising(A),B) + product1(A,raising(B)).
```

Both controls have nonzero two-term outputs and zero rational residual. Their input graviton descriptors and complete counts are in `covariance_receipt.json`.

The raw ordered cochain product need not implement graded commutativity strictly. The manuscript proves graded commutativity and associativity in quantum cohomology. Assuming that theorem and equivariance for the full protected multiplets, evaluation of a polynomial in graded-commuting generators defines an equivariant algebra map into quantum cohomology. A highest-weight polynomial therefore maps to a highest-weight quantum class. Its exact highest-weight projection represents the same full quantum class.

This argument identifies the raw and projected **full quantum product classes** under the stated ring and symmetry theorems. It is distinct from the explicit first-order boundary proved in this directory. Dividing their equality by `hbar` preserves equality in Laurent quantum cohomology; regular divided classes could differ by `hbar`-torsion.

Thus the projection suffices for the proposed localized product-membership test. It also states the representation-space condition missing from a bare appeal to highest-weight formal acyclicity. The native finite-rank comparison with `-112 omega_low` and the incoming-survival certificate are separate parts of the parent audit.

## Reproduction

The source tree supplied to `--repo` must contain the pinned native Python modules. Reconstruct the direct rows with the parent `marked_product_audit.py`, and reconstruct the cached formal rows with the parent certificate audit. Then run:

```sh
python direct_boundary/prove_direct_boundary.py --project-highest-weight
python direct_boundary/prove_direct_boundary.py --verify-only
python direct_boundary/check_covariance.py
```

The first command constructs the explicit primitive. The second reads the saved rational trace polynomials, recomputes the native highest-weight projection, recomputes the complete classical image of the primitive, and compares every coefficient without basis enumeration or an image solve. Its receipt is `replay_receipt.json`.

The code accepts `--repo`, `--direct`, `--formal`, and `--out` to locate a separately materialized source tree and input rows. The no-solve replay needs only the pinned native modules and `direct_boundary.json.gz`; it does not need the intermediate pickle inputs. No score change or complete SO/Sp census follows from this boundary certificate.
