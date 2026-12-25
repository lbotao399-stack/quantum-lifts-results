# Reproducing the all-spin result at $4r+12$

[Result](FAMILY.md) · [Spin table](spins.csv) · [Kernel](KERNEL.md) · [New transcripts](spin-checks.txt)

Use Python 3.11 or later with python-flint and assertions enabled. For the older split calculations also use a C++20 compiler, patch and Accelerate or OpenBLAS. From this directory run

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B terminal5.py
python3 -B family.py
python3 -B occupied.py
python3 -B occupied.py --independent
python3 -Bu ../so_sp_magnetic_20261223/verify.py --matrices
```

In the first four outputs each line can be compared directly with [spin-checks.txt](spin-checks.txt), separated there by command. The SHA-256 digests of the individual outputs in order are

```text
9197eb3849358277bf5e221fcbdc8c6a85327f119e6ef9a685dbe1df3a948efb
34e969531cc0e4a5410ff9e725d917c6efb8292309d2298bc71a3ad18b7a25dc
dd8aacfb449936a8ec95a6bbcf44de1f99448bb34aa68477d5e27b80a0205087
a18c47d9365c397238789b41f78fb08f9c045b6a5177dffc7b5dd5b44af44cf7
626658bac17586de65f9c9d2ca97e4457ad320ac06495d84ca1147889d6e962e
```

A clean archive of `2bb4015bbca7eef83525c36ae41e1cde9af04eff` passed all five commands with random Python hash seed and no project path in `PYTHONPATH`. The last digest belongs to the [earlier proof](../so_sp_magnetic_20261223/REVIEW.md). It rebuilds both sections of the 95 changing identity complexes and the commuting-symbol tests, and verifies the earlier first-map checks. It uses the previously proved small-rank and base colour tables. Those larger base resolutions are not rerun by these commands.

* [terminal5.py](terminal5.py) evaluates the six surviving contractions, compares their full marker polynomial with the determinant-square expression, and evaluates the deleted pairings through rank twelve. The argument for every rank is the [nonzero polynomial norm](TERMINAL.md).
* [family.py](family.py) checks the correction at every Taylor multiplicity, including the exceptional symplectic product. It reads the two small windows, inverts the Weyl subtraction by interlacing and checks both incident ranks separately. The [integer series](series.py) is checked against direct multiplication of the hook characters at four charges, including nonzero right spin. The table is read back byte for byte. Use `--write` only to regenerate it.
* [occupied.py](occupied.py) compares the resulting 32 bounds with the finite-identity calculation, once by merging the colliding factors, once by expanding raw jets and marking a single plane. The second run reverses the hook choices too. These are independent lower bounds on ranks. The [containment argument](KERNEL.md#the-rank-bounds) supplies the other inequality over the rationals.

The [physical conclusion](PHYSICAL.md) is a deduction under the stated hypotheses. The computations test algebraic ranks and cannot validate the interacting spectral hypotheses.
