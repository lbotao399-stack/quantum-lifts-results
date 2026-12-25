# Reproducing the growing window

[Result](README.md) · [Rank proof](PROOF.md) · [Scalar restriction](../support/README.md) · [Runner](../replay.py)

From the repository root use Python 3.11 or later with assertions, python-flint, SymPy, a C++20 compiler, `patch` and Accelerate on macOS or OpenBLAS on Linux. Run

```sh
cd algorithms/duality_20261225
python3 -Bu replay.py
python3 -Bu replay.py --matrices
```

The first command compares the output of sixteen separate processes with [the main checks](checks.txt), [the plane calculations](planes.txt) and [the support tests](../support/checks.txt). The second rebuilds all 1,361 new split slices at 251 and 239 and compares the dimensions, ranks and matrix digests byte for byte with [minors.csv](minors.csv). Use `--full` for both. The large rebuild is serial. It uses temporary files and does not modify tracked tables. Run the scripts with their own `--write` option only when deliberately regenerating a table.

The first command passed from a clean export of the committed code and inputs at `6f156d9` with randomized Python hashes. The output SHA-256 checks are
```text
window/checks.txt  1c4782d8a1aaa8cbaa4413acb7a36b2a75a986c8a3bf55d21f36e4fc8bcfeeac
window/planes.txt  35b85b6ea92cd711a138ffdbc8a43c55172fbef7d828f469984f3fe1a1df0fc6
support/checks.txt 91bfb0ee9ccc64687df1f918206dc142d97105b7a6d0b3d980f35e3da67a1916
```

## What is checked

| Files | Calculation |
|---|---|
| [charges.py](charges.py), [prefixes.py](prefixes.py) | Weyl numerator, endpoint characters, ordinary and graded strip counts, 3,672 successive checks on skew shapes |
| [matrices.py](matrices.py), [minors.csv](minors.csv) | The full two-section split calculation on 351 changing diagrams, with a second elimination of the signed entries using FLINT |
| [resolution.py](resolution.py), [lengths.csv](lengths.csv) | Assemble the identity complexes, the exact initial split tests and the adjacent-rank reductions at the terminal magnetic weight |
| [forcing.py](forcing.py), [collision.py](collision.py) | Compare upper bounds before specifying the unknown incoming ranks, including the extra five-row inequality |
| [scalars.py](scalars.py), [four_rows.py](four_rows.py), [primitive.py](primitive.py) | Scalar generation, the four-row multiplicity and the symbolic determinant on proper products |
| [jets.py](jets.py), [sparse.cpp](sparse.cpp) | Two complete calculations on occupied planes and generated columns using different hook choices and fields |
| [spectrum.py](spectrum.py), [spins.csv](spins.csv) | Every spin at the final level, at both magnetic weights and compact highest weights |
| [range_check.py](range_check.py), [lower.csv](lower.csv) | All lower levels and compact weights, inverse character checks, direct comparison of 3,393 compact rows at the final level, product ancestors and polynomial totals |
| [positions.py](positions.py) | Distinct ordered magnetic positions, their multiplicities and the separate full compact sums |
| [character.py](../support/character.py), [planes.py](../support/planes.py), [lifts.py](../support/lifts.py) | Highest multiplicities, the joint three-plane conditions in both fields and all possible positive-order corrections to the lowest copy |

### Reading the tables

* In `spins.csv` the level is $4r+14$. The entries `first,second,third,JR` are the three conserved charges and right spin or its magnetic weight according to `kind`. In `lower.csv` those four labels are **doubled** to include odd levels. The lower table retains nonzero rows beginning at $4r+4$. Below this the universal spectrum is unchanged. In both files `excess` is $2J_L$.
* `B_in` and `B_out` count the two ends of the first state maps in the given row. Subtract both from `B_classical` to obtain `C_classical_and_survivors`. Then subtract `outside_products` to get the common Laurent rank. Subtract `C_simple` once more to get the symplectic leading product rank. At a compact row all entries are multiplicities before multiplying by the representation dimension.
* In `lengths.csv` the letters `A,B,C,...` encode transposed row sizes $1,2,3,\ldots$. `Y` is the number of letters of the cochain. `dots` is the number of each dotted label at the last magnetic weight. `copies` is the multiplicity there. Each loss, outside or map column is per copy. The first state map preserves $Y$. A first product remainder lowers it by one.

The rank arguments use modular minors as lower bounds. They require the [character and containment proofs](PROOF.md#forcing-equality) and the [diagonal argument](PLANES.md). Agreement of two primes alone would be insufficient. Inputs include the [rank-three](../../so7_sp3_window_20261221/README.md#replay), [rank-four](../../so9_sp4_window_20261221/README.md), [orthogonal rank-five](../../so11_window_20261220/README.md) and [previous magnetic](../../so_sp_magnetic_20261223/REVIEW.md) results. Their larger censuses have separate replays. The [weak-ray assumptions](WEAK.md#inputs) are physical hypotheses.

## Clean runs

With one local worker, the sixteen checks took 920.52 seconds and the separate rebuild took 15,206.30 seconds, with a maximum resident size of 1,305,903,104 bytes for the latter. The [matrix table](minors.csv) agreed on all 1,361 slices, SHA-256 `9ba5f854cec5686145e8481353a99fbb8f54bcf2142c958ed96979f1bfd0161b`.

The additional command `python3 -Bu verify_products.py --full` in the parent directory passed from an export of `caa135f` in 4,303.51 seconds with a maximum resident size of 1,754,300,416 bytes. It covers the [two adjacent maps](../descent/README.md), [scalar restrictions](../scalar/README.md) and [mixed products](../mixed/README.md). These measurements refer to the individual invocations on the development machine.
