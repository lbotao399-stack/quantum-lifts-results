# Complete Sp4 incoming identity map: sixteen Cartan points

This continuation reconstructs the entire literal native Q0 image for each selected Pfaffian identity and appends sixteen fixed stable Cartan functionals. It preserves all 384 earlier full-image functionals and the first four Cartan assignments. No source, finite-colour identity or homogeneous direction is discarded.

The prior continuation recorded an uncommitted rank195 result. Its source directory and certificate are absent from the public branch. This run starts from the authenticated published rank184 recipe bank and the 69-source literal checkpoint, without treating rank195 as verified evidence.

The frozen test is `REGISTER.json`. A successful lower bound gives only what the complete exact-sequence argument supports. Rank195 with boundary rank115 implies at most one incoming class; it does not prove vanishing. No score is awarded for this intermediate calculation.

Run from the repository root after reconstructing the archive documented in `../sp4_incoming_20261204/FROZEN_INPUTS_ARCHIVE.json`:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/sp4_incoming_frame_20261205/run.py --old-work /path/to/authenticated-inputs --out /path/to/sixteen-point.json --soft-cpu 500
```

The atomic checkpoint contains every selected native recipe, every full feature row, all Cartan assignments and the current determinant. Repeating the same command resumes its seeded trial with unchanged inputs and code.
