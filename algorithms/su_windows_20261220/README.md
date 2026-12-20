# Complete three- and four-colour relative jet windows

[Proof and rational witnesses](PROOF.md) · [Four-colour kernel](FOUR.md) · [Reproduction receipt](receipt.txt) · [Independent checks](checks)

At dotted-first weight $(n_+,n_-;\theta_1,\theta_2,\theta_3)$ use $j=3(n_++n_-)+2(\theta_1+\theta_2+\theta_3)$. The [original block list](../su_full_jet_census_20261206/README.md) includes both charge-conjugation signs at every letter number from zero through the sum of the five entries. The computation keeps both derivatives, all finite-colour identities and the vacuum.

| Exact count including the vacuum where present | [$SU(3)$ through 30](data/su3-levels.csv) | [$SU(4)$ through 28](data/su4-levels.csv) |
|---|---:|---:|
| Transposed Taylor diagrams | 424 | 325 |
| Distinct charges | 7,364 | 5,543 |
| Charges with nonzero cohomology | 7,341 | 5,522 |
| Charge, letter number and conjugation blocks | 172,270 | 121,682 |
| Blocks with zero finite cochains | 77,010 | 54,781 |
| Blocks with nonzero cohomology | 40,052 | 29,684 |
| Classical cohomology dimension | 15,945,940 | 18,092,279 |
| Stable cohomology image | 15,945,499 | 18,092,273 |
| Proper products | 15,941,603 | 18,085,838 |
| Total dotted derivatives | 6,758,135 | 6,521,313 |
| Derivatives in proper products | 6,754,215 | 6,515,111 |
| Derivatives in the stable image | 6,758,006 | 6,521,313 |
| Quotient by the stable image | 441 | 6 |
| Quotient by products and derivatives | 417 | 239 |
| Quotient by stable image, products and derivatives | 312 | 6 |

For example at three colours the last two counts are
$$
15945940-15941603-6758135+6754215=417,\qquad
441-(6758135-6758006)=312.
$$
The first includes the unit and the connected stable classes left after removing products and derivatives. Products lie in the stable image throughout these windows. The six four-colour components are one copy of the diagram $(4,2,2,2,2)$ at length nine. The highest component was [already known](../../README.md#notes). The new result is the uniform complete census, including the full product and descendant quotients. No individual discovery credit is claimed.

## Reading the certificates

* The [three-colour](data/su3.csv.gz) and [four-colour](data/su4.csv.gz) compressed CSV files start with the twelve archived native columns. The next entries are the incoming and outgoing boundary ranks, cohomology, stable image, proper products, dotted translations, the two intersections with translations and the three indicated quotients. At each position `classical = finite_cochains - Q0_in - Q0_out`. Zero blocks stay in place.
* The corresponding [three-colour](data/su3.json.gz) and [four-colour](data/su4.json.gz) JSON arrays give the full multiplicity problem before weight expansion. At diagram `t` and letter number `Y`, `C` gives both cochain counts, `ranks` the outgoing rank, `H` the classical dimension. `routes` gives parent columns and digests. Each parent record gives the parent shape, translation or multiplication, invariant index and chosen columns. The extra directions have `complement` records containing the reduced representative and dual in every signature. The [unit-minor prescription](PROOF.md#rational-ranks-and-stable-columns) lifts these choices and all stable columns over the rationals. The terminal scalar quotient also has a direct diagonal basis.
* The cochain and product proofs use [native colour and Taylor frames](../g2_d2_20261219/FRAMES.md), [finite characters](characters.py), the [split and transpose](chain.py), [rank and evaluation certificates](classical.py) and [weight expansion](aggregate.py). The integer Euler bounds and the two exceptional-rank arguments in the proof are necessary. Agreement modulo two primes on its own would not certify characteristic zero.
* Under the [specified relative-supercharge hypotheses](PROOF.md#perturbative-consequence-within-the-relative-complex) these dimensions survive to the final formal page. The statement makes no physical energy or instanton inference. The two windows cover only a subset of the [eleven-group census](../../research-roadmap/SCOPE.md).

## Replay

Run from this directory with assertions enabled. Use Python, NumPy, python-flint, a C++17 compiler and Accelerate on macOS or OpenBLAS on Linux. Each cold invocation makes and removes a private temporary directory. The reference host and measurements are in the receipt. Allow 12 GB of free scratch space for the sequential primary runs.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=3
python3 -B verify.py --colours 3
python3 -B verify.py --colours 4
python3 -B checks/alternate.py --colours 3
python3 -B checks/alternate.py --colours 4
python3 -B checks/alternate.py --extra
```

An optional `--scratch DIRECTORY` on any of those commands chooses the temporary parent. The default verifies the checked-in data. `--record` is for generation. To inspect the stored witnesses and repeat the separate combinatorial checks without recomputing the large matrices run

```sh
python3 -B -S review.py
python3 -B -S checks/windows.py
python3 -B -S checks/alternate.py --compare
python3 -B -S checks/alternate.py --extra --compare
python3 -B -S checks/relations.py
python3 -B -S checks/relations.py --alternate
```

[review.py](review.py) independently expands the characters by permutation cycles, checks all block positions, Euler bounds, parity, witness pairings, routes and descendant arithmetic. [checks/windows.py](checks/windows.py) compares every previously classified positive charge, 6,013 at three colours and 4,402 at four. [checks/relations.py](checks/relations.py) uses both a cycle character and direct tableau weight counts for the four-colour stable kernel.

[checks/alternate.py](checks/alternate.py) reconstructs the full differentials on downward-closed sets at 239 with reversed incoming colour edges. It tests boundary ranks and generated classes by dense elimination without the primary filtered algorithm, saved product choices or its boundary complement. The two passes at four colours overlap. They are separate tests, not disjoint contributions to the census. This check shares the Chevalley construction, split signs, Taylor frames and multiplication formula with the primary run. The archived cochain count, independent weight expansion and rational arguments control these shared inputs. All 749 diagrams are covered by the primary proof. The additional runs are independent checks at the decisive diagrams.
