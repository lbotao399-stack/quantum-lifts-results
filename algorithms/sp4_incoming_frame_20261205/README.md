# Complete Sp4 incoming identity map: sixteen Cartan points

This continuation reconstructs the entire literal native Q0 image for each selected Pfaffian identity and appends sixteen fixed stable Cartan functionals. It preserves all 384 earlier full-image functionals and the first four Cartan assignments. No source, finite-colour identity or homogeneous direction is discarded.

The prior continuation recorded an uncommitted rank195 result. Its source directory and certificate are absent from the public branch. This run starts from the authenticated published rank184 recipe bank and the 69-source literal checkpoint, without treating rank195 as verified evidence.

The frozen test is `REGISTER.json`. A successful lower bound gives only what the complete exact-sequence argument supports. Rank195 with boundary rank115 implies at most one incoming class; it does not prove vanishing. No score is awarded for this intermediate calculation.

Run from the repository root after reconstructing the archive documented in `../sp4_incoming_20261204/FROZEN_INPUTS_ARCHIVE.json`:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/sp4_incoming_frame_20261205/run.py --old-work /path/to/authenticated-inputs --out /path/to/sixteen-point.json --soft-cpu 500
```

The atomic checkpoint contains every selected native recipe, every full feature row, all Cartan assignments and the current determinant. Repeating the same command resumes its seeded trial with unchanged inputs and code.

## Recovered public input and stopping the superseded trial

During this run, concurrent commit `0d2d6f200b3770e6fdf99155acb521e09a3cda25` published the formerly absent sixteen-point rank-195 candidate and its independent replay code. The bounded reconstruction here stopped normally after 502.001826908 CPU seconds at rank 194, determinant 367144 modulo 1000003, with 505745408-byte peak RSS. `RECOVERY_ATTEMPT.json`, the compressed complete checkpoint and the raw log preserve that actual result. It is not an independently accepted rank-195 certificate.

Separately, the new independently verified boundary-rank116 certificate implies that the joint map has rank at most `311-116=195`. The original registered goal196 is therefore impossible. Do not resume this old goal. The decisive continuation is the complete independent replay of the concurrently recovered195 certificate, followed by the unchanged exact-sequence argument with `116+195=311`.
