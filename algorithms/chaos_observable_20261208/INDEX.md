# Complete conserved-charge-line index

The physical block has `E=9`, `R=(3,2,2)`, `J_L=1`, `J_R=0`, flavour
Dynkin labels `(1,0)`, and dotted spin zero. The chosen supercharge preserves
`R_i+J_L=(4,3,3)` and `J_R=0`. All native weights with these conserved charges
are

\[
(t,t;4-t,3-t,3-t),\qquad t=0,1,2,3.
\]

Every native letter has positive total native weight. The total weight in
the displayed sector is `10-t`, so all allowed lengths occur in the finite
list `0,...,10-t`. The calculation includes every such length. The physical
`E=9` slice alone has length `8-t` and is insufficient for an index test.

| t | Nonzero native lengths | Complete dimensions | Signed sum |
|---:|---|---|---:|
| 0 | 4,5,6,7,8,9,10 | 6,20,74,162,149,48,3 | 2 |
| 1 | 3,4,5,6,7,8,9 | 4,74,267,600,605,263,33 | −28 |
| 2 | 2,3,4,5,6,7,8 | 2,13,126,307,379,182,26 | 31 |
| 3 | 2,3,4,5,6,7 | 1,3,22,35,18,1 | −2 |

The sign of a native word is its physical fermion parity. For a letter
with flavour-index set `S`, that parity is `1-|S|` modulo two. It is
retained separately in every entry of [index.json](index.json). Therefore
the entire conserved-charge-line coefficient is exactly

\[
\boxed{2-28+31-2=3.}
\]

These are dimensions of the complete cochain spaces and their Euler
coefficient. They are not new differential ranks or cohomology dimensions.
The result does **not** prove that any of the23 physical harmonic states
lifts. It proves that an absolute-index-equals-23 saturation argument
cannot establish survival of that entire block. Protected states at other
energies and spins can cancel in an index. A stronger physical-survival
argument is still required for L-G01.

## Two exact implementations

[index.py](index.py) retains the original native letter-content enumeration
and symmetric/exterior cycle-index method. It uses the eight C2 roots,
two adjoint zero weights, and the full Weyl denominator divided by8.
The exact public source files are preserved as inert text in
[vendored_index](vendored_index/MANIFEST.json), with original Git blob IDs,
byte counts, and SHA-256 hashes at commit
`f211a54107d2d44128538bf445f293837640762a`. No historical runtime is imported.

[index_independent.py](index_independent.py) imports neither that script
nor its cycle-index functions. It independently enumerates native
occupancies, forms symmetric and exterior characters by multiplying the
ten individual adjoint-weight factors, and uses the positive-root Weyl
denominator. The dimensions of its intermediate adjoint powers are
checked against their exact binomial values. It reconstructs all38
weight/length entries, including11 zeros, and compares every51 nonzero
fermion-refined multiplicities. The full independent receipt is
[index-independent.json](index-independent.json).

Weyl-character coefficient extraction here is a numerical multiplicity
calculation. No state, cochain, or observable is constructed with a
projection operator.

## Clean reproduction

Only Python's standard library is needed. From the repository root:

```sh
python algorithms/chaos_observable_20261208/index.py
python algorithms/chaos_observable_20261208/index_independent.py
```

Both output files contain deterministic mathematical data. The commands
print fresh process-time receipts separately. No score changes follow
from this complete index calculation.
