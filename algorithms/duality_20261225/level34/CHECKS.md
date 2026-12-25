# Reproducing level 34

[All counts](README.md) · [State proof](RANKS.md) · [Products](MARKED.md) · [Weak rays](WEAK.md) · [Additional check](review34.txt)

Use a checkout containing the sibling calculations, Python 3.11 or later with assertions, python-flint, a C++20 compiler, `patch`, zlib and Accelerate on macOS or OpenBLAS on Linux. Run from this directory. The first command reads the saved large ranks, the second also rebuilds the rational propagation and two sets of relation calculations, and the last adds the full degree-seventeen build.

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -Bu verify.py --short
python3 -Bu verify.py
python3 -Bu verify.py --matrices
```

[verify.py](verify.py) compares each subprocess output to the corresponding text file byte for byte. The scripts also compare the decoded tables. All builds use fresh scratch storage. Reserve substantial temporary disk space and allow several hours for the last command. Regenerating CSV files is separate from the tests.

## Checks and inputs

| Program | Test |
|---|---|
| [matrices34.py](matrices34.py) with [setup34.py](setup34.py) | Two character counts, all 33 split matrices in each field, the lower sections used by the hook tests, the triple trace, the spectator and the two paired sections |
| [arrows12.py](arrows12.py) | Rational propagation from the two first images, retaining every intermediate shape on a route to a new target |
| [open34.py](open34.py), [states34.py](states34.py) | Hook decomposition and cancellations, long exact sequence, incoming and outgoing state ranks, adjacent and higher targets |
| [relations34.py](relations34.py) | Seven-plane input coordinates, four-plane kernels, lower relations and deletions to three planes, at 251 and 239 |
| [weakrelations.py](weakrelations.py), [contour34.py](contour34.py) | Restricted parent relations and rational overlap of dotted and undotted strips |
| [marked34.py](marked34.py), [physical34.py](physical34.py) | Exhaustion by input and output, all potential physical partners with unrestricted change in dotted degrees |
| [weights34.py](weights34.py) | All 163,254 allowed Taylor weight and length rows through 34 including zeros, then magnetic sums and Weyl subtraction |
| [review34.py](review34.py) | Direct two-letter skew characters, dimensions, interlacing back to magnetic rows, independent enumeration of allowed positions and the signed differences at 6,882 index labels |

The [matrix receipt](matrices34.txt) records on each `e2` line the triples (dimension, outgoing rank, remaining dimension) for increasing open excess, before adjoining the positive closed hooks. The hook tests use the corresponding lower sections. The modular computations certify lower bounds using unit minors. The upper bounds and the lifting of the sections are in [the rank argument](RANKS.md). In particular a zero at both primes alone supplies no upper bound.

Earlier inputs include the [degree-sixteen bound and first ranks](../../so9_odd_20261222/README.md), the [symplectic calculation at 34](../../so9_odd_20261222/symplectic/README.md), the [complete lower comparison](../../so9_sp4_marked_20261221/README.md) and the [three-plane kernels](../../sp3_window_20261221/level30/RING.md). Their original large resolutions have separate tests. For the mixed columns run `python3 -Bu verify_products.py --full` from [the parent directory](../). The scripts test the algebraic deductions. They do not verify the physical hypotheses.

## Tables

* [new.csv](data/new.csv) contains the 344 nonempty diagram and length rows of minimum level 34. The letters `A,B,...` encode transposed row lengths $1,2,\ldots$. `Y` is the letter count. `input` is the dimension before finite identities. The two `leading` columns are measured after state losses. `simple` and `double` are gains on the **receiving** row. `marked_by_input` and `kernel_by_input` group by the original recipe. Thus `SO9_after` minus `SO9_leading` and the two orthogonal gains on that row gives `SO9_outside`. Subtracting `marked_by_input` there would mix lengths.
* [gains.csv](data/gains.csv) joins inputs to outputs. Each row has its Taylor multiplicity, components at each physical level 28 through 34, and their sum. The two ends of a shift have identical physical weights.
* [physical.csv.gz](data/physical.csv.gz) contains every allowed magnetic position at level 34. The [state](../../so9_sp4_33_20261221/data/physical.csv.gz) and [product](../../so9_sp4_marked_20261221/data/physical.csv.gz) tables give the lower positions. `first_out` and `first_in` belong to the orthogonal group. `mixed_outside` counts the quotient products with the level-30 primitive. `outside_all` removes those products as well, retaining translation descendants.
* [compact.csv](data/compact.csv) has the 544 nonempty highest rows at 34 before weighting by the flavour and right-spin dimensions. The three displayed highest charges are $2R_i+2J_L$. These are conserved under the chosen supercharge. The magnetic table instead lists $2R_i$.
* [levels.csv](data/levels.csv) adds all components separately at each level. `positions` includes zeros and `support` counts positions with survivors. The three mismatch columns count positions where ranks differ. The last four columns concern the relative elementary divisors of the marked lattices, oriented from orthogonal to symplectic.

At `603f561` a clean export passed the nine tests preceding the independent character review, including both relation builds, in 492.68 seconds with peak resident size 714,817,536 bytes. The [weight transcript](weights34.txt) includes SHA-256 digests of all five decoded data files.
