# Independent complete Pfaffian-marker reconstruction

This package closes the independent marker-reconstruction gap identified in
the [December 4 glueball-product results](../glueball_products_20261204/RESULTS.md).
It does not close the physical normal-product comparison, and awards no
research points.

`verify_markers.py` uses only the Python standard library. It imports no
native word enumerator, trace canonicalizer, Pfaffian coefficient routine,
exterior algebra, differential, or homotopy implementation. Each complete
cyclic/reversal trace inventory is independently generated before its
coefficients are compared with the existing source certificate.

Every coordinate agrees over the rationals:

| Power | Independent trace coordinates | Nonzero marker coefficients | Exact zero coefficients |
|---:|---:|---:|---:|
| 4 | 1,403 | 1,219 | 184 |
| 5 | 8,861 | 6,492 | 2,369 |
| 6 | 50,840 | 33,482 | 17,358 |
| Total | 61,104 | 41,193 | 19,911 |

The complete comparison includes all three relation banks, rather than
sampling entries or checking only the eventual glueball coefficient.

## Exact algorithm

The unchanged source is the determinant-order-one coefficient of the
original auxiliary Pfaffian. There are three distinct scalar markers,
three plus-gaugino markers, three minus-gaugino markers, and `p-4`
unmarked mixed double paths. The auxiliary matrices remain exactly

\[
H=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
E=\begin{pmatrix}0&1\\0&0\end{pmatrix},\qquad
F=\begin{pmatrix}0&0\\1&0\end{pmatrix}.
\]

These are the auxiliary matrices already used in the native source;
they do not change any physical field normalization.

For every circular colour trace, the verifier enumerates every disjoint
matching of adjacent opposite gauginos. It includes the edge from the
last occurrence to the first occurrence. Each chosen edge is the original
unmarked mixed double path; its orientation is positive for plus/minus
and negative for minus/plus. All uncovered occurrences receive explicit
`H`, `E`, or `F` assignments. The three scalar assignments are distinct,
and each gaugino species receives distinct odd markers. Products of the
two-by-two matrices are evaluated by their two possible index paths.
The odd-marker sign is the inversion parity of their actual occurrence
order.

For a trace of length `l`, let `d` be the number of selected double paths
and let the number of tiles be `l-d`. In the trace-log expansion the
weight of an oriented linear tiling is

\[
\frac{(-1)^{l-d+1}}{2(l-d)}.
\]

A circular matching has exactly `l-d` cuts between tiles. Reversal
provides its other orientation. The cuts and orientations cancel the
denominator `2(l-d)`. Dividing by the dihedral stabilizer leaves the
coefficient used by the independent circular-matching implementation:

\[
\frac{(-1)^{l-d+1}}
 {2l/\#\{\text{distinct rotations and reversals of the colour word}\}}.
\]

For the edge crossing the end of the displayed colour word, moving its
last odd occurrence to the beginning additionally contributes
`(-1)^(f-1)`, where `f` is the number of odd occurrences in that trace.
This sign is retained explicitly; omitting the wrap edge or this sign
does not reproduce the full source.

Reversal is compatible with this reduction. It contributes the colour
sign `(-1)^(l+f(f-1)/2)`, the reversal sign of the uncovered odd markers,
one minus sign per reversed mixed pair, and the transpose sign of every
uncovered auxiliary matrix. Their product is positive. Thus the two
orientations contribute equally, including traces with odd parity.

For multiple traces the verifier reorders all six odd markers explicitly,
contracts the scalar marker assignments with the determinant sign, and
divides by the factorial of every repeated trace multiplicity. Moving
the six single odd markers in front of their six odd colour matrices
contributes the original sign

\[
(-1)^{5+4+3+2+1}=-1.
\]

No expected source coefficient enters this reconstruction. The independent
inventory contains zero coefficients as well as nonzero coefficients;
the comparison therefore detects both missing terms and false additional
terms.

## Completeness

The first-family relation has exactly one occurrence of each scalar and
`p-1` occurrences of each gaugino. The verifier enumerates every submultiset
of this content and every word beginning with its least letter. Graded
cyclicity and antisymmetric-matrix reversal identify the full dihedral
orbit. Opposite signs on the same canonical trace kill that trace.

Every trace product is then generated in increasing trace order. An odd
trace cannot be repeated. At every recursive step the first trace must
begin with the least remaining letter; this is forced by the increasing
order and loses no word. The recursion ends only when every prescribed
letter is used. This proves completeness of the formal cyclic/reversal
coordinate inventory, independently of the native enumerator.

The claim is a complete expansion of the named Pfaffian relation in this
formal trace coordinate system. It is not a new assertion that these
coordinates are linearly independent as finite-colour invariant functions,
and it does not exclude other physical mixing sectors.

## Reproduction and acceptance

Run each power in a fresh process from the repository root:

```bash
python3 algorithms/glueball_independent_completion_20261204/verify_markers.py --power 4 --out algorithms/glueball_independent_completion_20261204/results/p4.json
python3 algorithms/glueball_independent_completion_20261204/verify_markers.py --power 5 --out algorithms/glueball_independent_completion_20261204/results/p5.json
python3 algorithms/glueball_independent_completion_20261204/verify_markers.py --power 6 --out algorithms/glueball_independent_completion_20261204/results/p6.json
```

The receipts retain the original source hash, checker hash, exact
coordinate counts, comparison digest, CPU and memory usage, and three
deliberately corrupted comparisons: changed nonzero coefficient, deleted
nonzero coefficient, and an inserted coefficient on a zero coordinate.
All must be rejected. No timing comparison or speedup gate is claimed.

The remaining physical issue is analyzed in
[PHYSICAL_BRIDGE_AUDIT.md](PHYSICAL_BRIDGE_AUDIT.md). It cannot be removed
by the success of this independent algebraic calculation.
