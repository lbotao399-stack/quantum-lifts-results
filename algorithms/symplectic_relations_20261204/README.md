# Direct symplectic relations and complete classical quotients

The direct Pfaffian construction now supplies every finite-colour relation in
the complete registered Sp(3) and Sp(4) native blocks. It gives the known Sp(3)
control and a complete one-dimensional Sp(4) classical fortuitous quotient.
The [independent verifier](../symplectic_independent_20261204/README.md)
reconstructs the tensor signs, character dimensions, differential and quotient.
The [Sp(4) continuation](../primitive_search_continuation_20261204/README.md)
handles parent transport, products and the remaining primitive-family questions.

All weights below use the existing dotted-first order
`(dotted_plus,dotted_minus,theta1,theta2,theta3)`; `Y` is native word length.
No letter, trace or physical operator normalization is changed.

## Complete spaces and exact results

| Group and weight | Y | Universal trace dimension | Finite dimension | Complete identity dimension |
|---|---:|---:|---:|---:|
| Sp(3), `(3,3,5,0,0)` | 8 | 2624 | 2559 | 65 |
| Sp(3), `(3,3,5,0,0)` | 9 | 2870 | 2689 | 181 |
| Sp(3), `(3,3,5,0,0)` | 10 | 1455 | 1281 | 174 |
| Sp(4), `(3,3,7,0,0)` | 10 | 11419 | 11352 | 67 |
| Sp(4), `(3,3,7,0,0)` | 11 | 11627 | 11439 | 188 |
| Sp(4), `(3,3,7,0,0)` | 12 | 5699 | 5516 | 183 |

Every relation is an exact polynomial zero, obtained by contracting the
symplectic Pfaffian rank identity. A nonzero minor in the full native trace
coordinates proves its bank independent over the rationals. Independently
computed character deficits prove that each bank is complete. Random recipe
selection affects running time only; neither completeness nor vanishing is
inferred statistically.

Exact universal ranks and nilpotence give

```text
Sp(3), Y9:  1672 + 1198 = 2870, universal middle H = 0.
Sp(4), Y11: 6940 + 4687 = 11627, universal middle H = 0.
```

The complete connecting-map calculation then gives:

| Result | Sp(3), Y9 | Sp(4), Y11 |
|---|---:|---:|
| Target identities lying in the full universal Q0 image | 117 | 122 |
| Q0 image of all middle identities | 116 | 121 |
| Complete finite cohomology | `117-116=1` | `122-121=1` |
| Complete fortuitous quotient | 1 | 1 |
| Terms in the selected explicit representative | 3361 | 14487 |
| Exact separating-dual pairing | 1 | 1 |

The outgoing stable cohomology is retained. In particular, Sp(4) has 75 stable
target classes; treating every closed target identity as universally exact
would be invalid. The actual residual map has rank 61, so the intersection has
dimension `183-61=122`.

The [proof](../symplectic_independent_20261204/PROOF.md) explains the full
connecting-map isomorphism and independent upper/lower rank bounds. The stored
data include every derivative distribution and every identity, rather than a
selected product or derivative-free subspace.

## Construction and lossless compression

`pfaffian.py` converts symmetric tensors `J X` into native trace relations. It
retains the Pfaffian matching sign, the orientation of each inverse symplectic
form, and the Grassmann permutation sign. At the audited lengths the complete
complementary graphs have zero, one or two unmarked vertices: a path insertion,
two path insertions, or a separate two-vertex trace. The dotted singlet
projection is the exact integer polynomial

```text
(2-FE)(6-FE)(12-FE) = 144 - 108 FE + 20 (FE)^2 - (FE)^3.
```

`generate.py` samples recipes across all permitted letter contents.
`generate_blocks.py` saturates the independently known identity dimension in
every jet-type block. Both retain the full polynomial of every accepted row and
an actual native-coordinate determinant. Neither uses a colour projector or an
assumed injective evaluation frame.

`compressed_quotient.py` retains the entire intersection kernel in coordinates
of the complete target identity basis. It also retains the image of **every**
middle identity. Only the final quotient representatives are expanded into
trace polynomials. Thus Sp(4) retains all 122 kernel vectors and all 188
homogeneous identity directions while expanding one final representative.

All coordinate reconstructions are verified over the rationals in every trace
coordinate. Bounded integer sparse products have explicit signed-64-bit bounds;
larger products use arbitrary-precision arithmetic. A supplied projection cache
is declared in the receipt and checked both by its full exact equations and by
vanishing on the complete outgoing pivot coordinates. Cache use is never counted
as a cold run.

`generate_hashed.py` is an experimental independence selector. Independence of
its fixed integer feature images implies independence of the retained full
polynomials; injectivity of the feature map is never assumed. The final minor
is still in actual trace coordinates. Its development trial did not improve the
blocked trial's CPU time, so this package makes no speedup claim for it.

## Reproduction

Run from the repository root with Python, python-flint, NumPy and SciPy installed.
The existing authenticated definition-only native runtime is part of the
repository. Set the numerical libraries to one worker:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python algorithms/symplectic_relations_20261204/run.py --work /tmp/complete-sp3-pfaffian
```

The output directory must be empty. This regenerates the full three-term
complex, all three identity banks and the expanded complete quotient. The
independent verification commands and archived complete packets are in
[the independent package](../symplectic_independent_20261204/README.md).

To reconstruct the compressed Sp(3) quotient from that archived full run:

```sh
python algorithms/symplectic_relations_20261204/compressed_quotient.py \
  --work algorithms/symplectic_independent_20261204/inputs/sp3-final/formal \
  --middle algorithms/symplectic_independent_20261204/inputs/sp3-final/identities-9.json.gz \
  --target algorithms/symplectic_independent_20261204/inputs/sp3-final/identities-10.json.gz \
  --projection algorithms/symplectic_independent_20261204/inputs/sp3-final/quotient/identity-projection.pkl.gz \
  --centre 9 --rank 3 --output /tmp/compressed-sp3-pfaffian
```

The same command with the archived Sp(4) formal directory, length-11/12 banks,
projection checkpoint, `--centre 11 --rank 4` produces the Sp(4) quotient.
Omitting `--projection` computes that full projection again. Python pickle
checkpoints are repository-produced data and must only be loaded from trusted,
hash-verified inputs.

The complete small complementary factor census is regenerated by:

```sh
python algorithms/symplectic_relations_20261204/factor_census.py \
  --output /tmp/sp4-length-two-factor-census.json
```

It includes every one-flavour length-two sector of coordinate degrees two and
three. There are seven nonzero cohomology channels. A degree-four complementary
factor leaves a degree-nine, length-nine factor, whose letters all have degree
one and therefore have identically zero universal Q0; those cases lift stably
without any factor-map computation. The provisional eighth
length-nine complement `(3,0,7,0,0)` is unnecessary: its length-two factor has
one source direction and Q0 rank one, hence zero cohomology. The Sp(4) product
calculation independently checked the larger eight-channel overcover as well.

## Development receipts and limits

The [complete cold Sp(3) construction receipt](../symplectic_independent_20261204/inputs/sp3-final/execution.json)
records 237900653982 elapsed nanoseconds, 227.20406 child CPU seconds and
486384 KiB maximum child RSS. Independent verification is a separate mandatory
stage. These measurements are development data, not an end-to-end acceptance
comparison against the fastest valid references.

The [additional compressed validation](results/sp3-compressed-validation/result.json)
checks all projection-cache equations and pivots, retaining the same 117 kernel
directions, 181 homogeneous source directions and 3361-term representative.
[The initial working implementation](source_snapshots/compressed_quotient_initial.py)
preserves the code used for the earlier compressed Sp(3)/Sp(4) packets. The
current implementation adds explicit cache-pivot validation and input/code pins.

The [development ledger](development/relation-development-ledger.json), logs,
profile and the retained `Fraction`/FLINT interoperability failure are included.
The latter was fixed by explicit rational conversion; the complete successful
certificates were constructed afterwards. The profiler is not an uninstrumented
baseline, and the hashed selector trial is not an accepted improvement.

This package establishes the displayed classical cohomologies and an exact
reusable relation/quotient method. Complete descendant and old-family exclusion,
quantum-lift decisions, and the unchanged full performance gates remain separate
requirements. This release by itself awards **zero new score points**.
