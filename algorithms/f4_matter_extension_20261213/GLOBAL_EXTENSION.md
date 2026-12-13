# Direct route from the spectator coordinates to the complete third-order test

The complete 202-copy spectator basis applies to **every one of the 190
scalar types and every marked output**. It is not specific to output
(1,0,0,6). The cube highest seed changes with the scalar type; the adjoint
coupling changes with the marked output. The spectator tensors and their
native inverse are reused unchanged.

The ten-type output is a complete block of the full equation. A rank for
that block would not decide the third differential. The complete test
still has **30112+2=30114 coefficients**, all matter equations, both old
homogeneous changes, and both composed source-compatibility rows.

## Exact global incidence and construction sizes

`global_spectator_plan.py` and `global_spectator_plan.cpp` reproduce
`global-spectator-plan.json`. They use the complete 1152-term Weyl
alternant, full native adjoint highest presentations, and literal exterior
weight counts. These are exact planning dimensions, not ranks of missing
operators.

| Complete set | Scalar types | Scalar copies | Raw cube seeds | Coupled highest columns |
|---|---:|---:|---:|---:|
| Every scalar type | 190 | 16151 | 748700 | 159737 |
| Types with nonzero certified ghost partner | 97 | 12892 | 523867 | 126002 |
| Current ten-type block | 10 | 525 | 16576 | 5208 |

The full ghost pairing keeps all **30112 variables**. Zero ghost
multiplicities remain explicit in the 190-type inventory. The largest
scalar input is **(1,0,1,2)**: its complete 5351-column highest domain has
537 scalar copies. Every individual exterior-cube weight space has at most
236 coordinates; the large object is the collection of all couplings and
spectator copies.

The complete adjoint incidence has **190 possible output labels, 1897
input/output pairs, and 2029 coupling multiplicities**. In 93 output
labels, the entire complementary exterior-four weight space is zero.
Their native ghost factors are literally zero. The other 97 labels have
1330 input/output pairs and 1428 coupling multiplicities. Being
weight-feasible does not prove an actual factor is nonzero: every such
factor must still be constructed and checked.

| Output | Original variables incident to it | Scalar factor columns, including all couplings | Complete spectator coordinate capacity | Complete four-ghost weight coordinates |
|---|---:|---:|---:|---:|
| (1,0,0,6) | 1117 | 525 | 2414 | 1 |
| (1,0,2,1) | 19568 | 7854 | 32574 | 312 |
| (1,1,0,2) | 18165 | 7061 | 36160 | 225 |
| (1,0,1,1) | 9041 | 5697 | 66397 | 1196 |

Thus the general problem requires shared elimination in the original
30112-coordinate domain. Independent ranks of isolated outputs cannot be
added. For output (1,0,1,1), a redundant Cartesian coordinate expansion
would already have **66397×1196=79410812 rows**. The two complete factor
spaces must be kept separately, with exact row-space identities or exact
factorized matrix operations retaining all original columns and every
cross-type cancellation.

## Reusable complete operators

1. Construct the full scalar kernel for each type using all spectator
   copies, all cube highest seeds, and every remaining-transfer row.
   Keep all 190 records. For the 97 nonzero ghost types, this supplies the
   complete 12892 scalar copies paired with all 182 ghost columns.

2. Generalize the already checked ghost coordinate matching to every
   input/output pair. Recover every original contraction in all 52
   colours. Retain the entire inverse Gram matrix when the adjoint
   coupling has multiplicity greater than one. The current output has
   multiplicity one on every route; the global problem does not.

3. For every marked output, run the literal scalar bracket on the third
   cube in the full 202-copy spectator coordinates. Retain every adjoint
   coupling index. In the full equation, the products of scalar and ghost
   factors are **summed over that coupling index**; it does not create an
   independent new original coefficient. The exact native invariant
   pairing and its normalization are those of
   `../f4_seventh_extension_20261212/TENSORS.md`.

4. Form the scalar-bracket matter restriction in the same coordinates.
   Its local operation brackets two slots of the third cube and retains
   the remaining scalar slot, both complete spectator triples, and both
   four-ghost legs. Use the literal native `Q0` flavour coefficients and
   exterior signs. The complete seven-scalar matter flavour module is
   represented by its full canonical embedding in the spectator tensor
   one scalar; no extra flavour sector may be silently identified with it.

5. Construct the inhomogeneous functional from the old six-scalar dual
   tensors by the literal native `Q1`. This is especially compatible with
   the spectator coordinates: the old six scalars already form the same
   complete (2,2,2) spectator. Keep the five old exact dual columns, their
   three independent scalar-bracket values, and the entire two-dimensional
   homogeneous freedom. Their numerical native coefficients and the
   `Q1` insertion signs must be computed, not inferred from dimensions.

## Full original equations and the right-hand side

Use the existing notation `lambda`, `eta`, and `widehat h` from the
second-page proof. It supplies

\[
\lambda Q_1=\eta Q_0,
\qquad
\eta Q_1=\widehat h Q_0,
\qquad
\lambda(S^7)=-194893931232000.
\]

For every admissible incoming third-order chain, the full original
equations are

\[
Q_0X_0=0,
\qquad Q_0X_1=-Q_1X_0,
\qquad Q_0X_2=-Q_1X_1.
\]

The source and successive correction dimensions are respectively
**5584247, 663400, 23895**. The bare higher operations vanish on these
complete one-second-jet spaces, as proved in
`../f4_higher_inventory_20261212/README.md`. The target pairing is exactly

\[
\lambda(d_3[X_0])=\widehat h Q_1X_0.
\]

Let `Delta widehat h` range over **both** old homogeneous dual directions.
It annihilates the preceding classical map. On every source admitting
the first correction,

\[
\Delta\widehat h\,Q_1X_0
=-\Delta\widehat h\,Q_0X_1=0.
\]

The sufficient full dual-extension equation is

\[
\boxed{
(\text{new terminal covector})\,Q_0
=(\widehat h+\Delta\widehat h)\,Q_1
}
\]

on **every one of the 5584247 source coordinates**. In the exact complete
coordinates already constructed, the new terminal covector has 30112
coefficients. The two homogeneous parameters are additional coefficients.
Both composed compatibility rows are retained; their rank is not assumed
to be two.

Write `D` and `k` for the same native differentiated-scalar and
scalar-bracket restrictions as in the previous proof, now at the
nine-scalar degree. The full equation splits into

\[
D(\text{new terminal covector})=0,
\qquad
k(\text{new terminal covector})
=\bigl((\widehat h+\Delta\widehat h)Q_1\bigr)|_{\mathrm{matter}}.
\]

The complete pure-ghost and dotted-spin conditions are already included
in the 30112-coordinate domain. The native source inventory has exactly
the matter, differentiated-scalar, and second-ghost possibilities for its
unique second jet. `Q1` vanishes on the latter two by flavour support.
Thus checking these complete restrictions with the exact original source
classification checks the entire boxed identity. Checking only matter,
only selected marked outputs, or only a chosen Taylor family would not.

This is the augmented **(658486+2) by 5584247** membership problem stated
in the native higher-order inventory. No arbitrary fixed old dual column
may replace the full old homogeneous freedom.

## Three full witnesses can prove survival without a global kernel basis

There are three independent old scalar-bracket values: the old five-column
solution space modulo its complete two-dimensional homogeneous subspace.
Choose exact representatives of a basis of those three values. For each
representative, an explicitly constructed new terminal covector and a
combination of both old homogeneous directions satisfying the boxed
identity on **every original row** would be sufficient.

Indeed every admissible old value is a linear combination of those three
representatives, plus an old homogeneous direction. Linearity gives the
corresponding full identity. For every admissible source,

\[
\lambda(d_3[X_0])
=(\text{new terminal covector})Q_0X_0
-\Delta\widehat h\,Q_1X_0
=0-0=0.
\]

This proof does **not** require a basis of every homogeneous solution of
the new extension problem. For the particular target, one complete
witness for its actual old functional, modulo both old homogeneous
directions, already suffices. Three full witnesses prove the stronger
uniform statement for all three old values.

These are sufficient conditions, not asserted achievements. Failure to
find three uniform witnesses would not prove a positive third
differential. A positive conclusion would require the actual target
functional, the complete compatibility conditions, and a native source
class surviving all required earlier quotients.

After a survival proof, the complete new homogeneous solution space must
remain free for the fourth-order question. It may initially remain
specified by its full exact homogeneous equations, but it cannot be set
to zero or replaced by the span of the three witnesses. The fourth-order
test still requires all resulting compatibility conditions and the full
**16449134-dimensional** incoming source. The three-witness proof alone
does not decide that page.

## Prospective acceleration of the remaining transfer

The column transfers on the complete three-exterior-column space form
the ordinary column `GL(3)` action. At column degrees (3,3,3), the complete
column Casimir minus 27 preserves the full
(2,2,2)-spectator tensor exterior-cube domain. On that domain the
first-pair transfer and its adjoint already vanish. In the positive
compact-real-form inner product, the remaining operator is twice the
sum of the transpose squares of the first-to-third and second-to-third
transfers. Its kernel is exactly the full remaining-transfer kernel.

The complete exterior Pieri decomposition has the following four shapes:

| Full colour shape | Column highest weight | Column Casimir | Casimir minus 27 |
|---|---|---:|---:|
| (3,3,3) | (3,3,3) | 27 | 0 |
| (3,3,2,1) | (4,3,2) | 33 | 6 |
| (3,2,2,1,1) | (5,3,1) | 43 | 16 |
| (2,2,2,1,1,1) | (6,3,0) | 57 | 30 |

Solving the full zero equation of this endomorphism would keep every
highest seed while avoiding the very large transfer codomain. The
ordinary `F4` Casimir cannot do this: these full colour shapes can share
the same `F4` irreducible type. The compact native matrix, the precise
normalization of both transfer adjoints, and an independent complete
control are still required before replacing the current literal transfer
checks. No spectral selection is constructed or used here.

## Measured costs and planning estimates

The current exact generator used **169.06656 user CPU seconds** for the
296-column (0,0,0,6) highest domain and
**677.0841280000001 user CPU seconds** for the 1276-column (0,1,0,4)
domain, as reported by their operating-system receipts. The latter used
1817252 KiB of measured peak resident memory. Its row selection took
244.365729 user CPU seconds, and its rational kernel stage took
23.40306099999998 user CPU seconds.

If user CPU time per highest column were unchanged, the two
generation-only planning extrapolations to 126002 active highest columns
would be

\[
\left\lceil\frac{126002\cdot169.06656}{296}\right\rceil=71969,
\qquad
\left\lceil\frac{126002\cdot677.0841280000001}{1276}\right\rceil=66861
\]

user CPU seconds. These are **planning estimates only**, not measured
global costs or bounds. They exclude row selection, rational kernels,
full transfer verification, ghost coupling, and the augmented solve.
Larger weight spaces can change both time and memory scaling. A global
run needs a separately registered resource profile and either smaller
complete batches or the independently controlled compact transfer
endomorphism. No performance gate is inferred from this extrapolation.

Reproduce the exact planning data from the repository root:

```sh
python -B algorithms/f4_matter_extension_20261213/global_spectator_plan.py --work /tmp/f4-global-plan
```
