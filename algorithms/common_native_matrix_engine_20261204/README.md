# Common native classical engine: SU(3), SO(7), G2

Principal completion test: unified **L-C09**, subject to its independent **L-C03** prerequisite. The scientific tasks were fixed in [REGISTER.json](REGISTER.json) before execution. No score is changed by this package.

One engine constructs the complete invariant cochains, finite-representation relations, native classical differential, kernels, images and cohomology in both registered charge blocks. The gauge-dependent file contains only matrix realizations, Cartan/root data and their exact construction checks. The engine contains no SU3/SO7/G2 branch, stored differential, or expected cohomology answer.

## Native conventions and complete spaces

The existing letter `(a,b,S)` is the Taylor coefficient used in `fortuity.full.letters`: `a,b` are dotted derivative degrees and `S` is the ordered subset of `{0,1,2}`. A letter is odd exactly when `len(S)` is even. The constant ghost `(0,0,())` is excluded. All coefficients of the native `Q_letter` formula are preserved.

The source block has total theta degrees `(1,1,1)` and dotted degrees `(0,0)`. Its entire content list is:

| Length | Native letter content |
|---:|---|
| 1 | `(0,0,(0,1,2))` |
| 2 | `(0,0,(0))`, `(0,0,(1,2))` |
| 2 | `(0,0,(0,1))`, `(0,0,(2))` |
| 2 | `(0,0,(0,2))`, `(0,0,(1))` |
| 3 | `(0,0,(0))`, `(0,0,(1))`, `(0,0,(2))` |

The other block has theta degrees `(0,0,0)`, dotted degrees `(1,1)`, and precisely the contents `(1,1,())` at length one and `(0,1,()),(1,0,())` at length two. No further derivative or length is compatible with these exact charges. Traces of one adjoint letter vanish because every realization is traceless. Products containing such a trace vanish as well.

All trace words are generated from the native contents. Their complete color-component polynomials are evaluated exactly. Candidate rank is compared against the independent integer Weyl constant term, including symmetric/exterior cycle signs if a letter repeats. An incomplete trace span raises an error; it is never accepted as the full invariant space.

The root data used by the character calculation are checked against the matrix realization itself: every joint adjoint root space is solved exactly, every nonzero root has multiplicity one, and the common zero-weight space has dimension equal to the rank. The checks cover all 8, 21 and 14 adjoint directions respectively. This prevents a dimension formula for a different representation from certifying the generated basis.

## Exact matrices and cohomology

In this paragraph `phi1`, `phi2`, `phi3`, `psi1`, `psi2`, `psi3` are the existing repository names for the corresponding native tuples above; the ordered-theta sign convention of `psi2` is retained. The length-two basis is, in order,

```text
Tr(phi1 psi1), Tr(psi3 phi3), Tr(psi2 phi2).
```

The length-three candidate order is

```text
Tr(phi1 phi2 phi3), Tr(phi1 phi3 phi2).
```

The full native expansion is

```text
Q0 psi1 = phi2 phi3 - phi3 phi2
Q0 psi3 = phi1 phi2 - phi2 phi1
Q0 psi2 = phi1 phi3 - phi3 phi1

Q0 Tr(phi1 psi1) = Tr(phi1 phi2 phi3) - Tr(phi1 phi3 phi2)
Q0 Tr(psi3 phi3) = Tr(phi1 phi2 phi3) - Tr(phi1 phi3 phi2)
Q0 Tr(psi2 phi2) = -Tr(phi1 phi2 phi3) + Tr(phi1 phi3 phi2).
```

For SU(3), the two cubic tensors are independent and the exact matrix is

```text
[[ 1,  1, -1],
 [-1, -1,  1]].
```

For SO(7) and G2, the exact finite-representation relation is

```text
Tr(phi1 phi2 phi3) + Tr(phi1 phi3 phi2) = 0.
```

The surviving first cubic trace is kept with its original coefficient, so the exact matrix is

```text
[[2, 2, -2]].
```

In every group the two independent length-two classes are represented by

```text
-Tr(phi1 psi1) + Tr(psi3 phi3),
 Tr(phi1 psi1) + Tr(psi2 phi2).
```

Their images are respectively `-(1,-1)+(1,-1)=0` and `(1,-1)+(-1,1)=0` before the finite-representation quotient. The invariant length-one space is zero, so neither class is an incoming boundary. In SU(3), the dual `(1,1)` kills the cubic boundary `(1,-1)` and evaluates to one on the first cubic trace. For SO(7) and G2 the cubic trace is the boundary of `Tr(phi1 psi1)/2`.

| Group | Complete dimensions at lengths 1,2,3 | Differential rank | Cohomology dimensions at lengths 1,2,3 |
|---|---|---:|---|
| SU(3) | 0, 3, 2 | 1 | 0, 2, 1 |
| SO(7) | 0, 3, 1 | 1 | 0, 2, 0 |
| G2 | 0, 3, 1 | 1 | 0, 2, 0 |

In the second charge block the invariant dimensions at lengths one and two are `0,1`; the classical differential vanishes, and the cohomology dimensions are `0,1` in all three groups. The repository's canonical trace order represents its generator as `Tr((0,1,()) (1,0,()))`. Fermionic cyclicity gives the minus sign on reversing this order.

## Independent checks and scope

The primary differential acts on full color-component polynomials using the exact commutator structure constants. A separate trace-product implementation applies the same native letter rule before evaluating the traces. Both agree on every invariant basis element. The runner also imports the unchanged repository `Q_multi` and compares **all six trace candidates per group**, including the finite-relation candidate.

All component letter nilpotence checks pass: 80 for SU(3), 210 for SO(7), and 140 for G2 across the two blocks. Gauge covariance is checked on every retained tensor against every adjoint generator. Native nilpotence extends to products because the implemented action is an odd derivation. Exact adjacent matrix products vanish, and all incoming images and homogeneous kernels are retained.

The superfield formula for Q0 and the representation-theoretic Weyl identity are inherited mathematical inputs. The color algebra, root-space certification, complete invariant frames, finite relations and cohomology are rebuilt in this implementation. These are small, complete classical blocks; the result is not a full-level census or a new fortuitous family. It gives no Q1 coefficient, quantum-lift decision or physical energy claim. A G2 Q1 extension remains unassigned until its existing invariant-form normalization is pinned.

For another compact semisimple group, supply a faithful traceless realization, a nondegenerate trace form, a Cartan subalgebra with its verified adjoint weights, and the Weyl data. The engine must certify Lie closure, the entire weight decomposition and equality between generated invariant rank and the character dimension. A group or degree requiring invariant tensors absent from the supplied trace span is rejected. No completeness claim is made for a rejected input.

## Reproduction

Dependency: Python and `python-flint==0.9.0`. The reference checkout must contain the repository's pinned public native runtime. From a checkout containing this package:

```sh
python3 algorithms/common_native_matrix_engine_20261204/run.py \
  --reference-root . \
  --output /tmp/common-native-engine-results.json
```

The saved [results.json](results.json) contains every native basis, complete finite relation, differential matrix, kernel and cohomology representative, plus all code/reference hashes and resource receipts. The initial complete three-group run used 3,464,637,362 elapsed nanoseconds and a peak resident size of 32,036 KiB. This timing is a receipt for these registered tasks, not a speedup claim against a production calculation.

### Pinned original inputs

- [Native Taylor letters and Q0](https://github.com/lbotao399-stack/quantum-lifts-results/blob/cde4e5b59cc3a3af8224fe38805447a410c0d26a/algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/letters.py).
- [Native graded trace differential](https://github.com/lbotao399-stack/quantum-lifts-results/blob/cde4e5b59cc3a3af8224fe38805447a410c0d26a/algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/words.py).
- [Existing exact G2 realization](https://github.com/lbotao399-stack/quantum-lifts-results/blob/cde4e5b59cc3a3af8224fe38805447a410c0d26a/algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync/g2_full_classical_screen_v1.py).
- [Existing Weyl constant-term conventions](https://github.com/lbotao399-stack/quantum-lifts-results/blob/cde4e5b59cc3a3af8224fe38805447a410c0d26a/algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync/lie_root_dimension_v1.py).
