# Dependency provenance: exact scope and remaining assumption

The frozen source manifest records the installed package versions and
SHA-256 hashes of their module-origin files:

| Module | Distribution | Recorded version |
|---|---|---|
| `numpy` | `numpy` | `2.3.5` |
| `scipy` | `scipy` | `1.17.0` |
| `flint` | `python-flint` | `0.9.0` |
| `psutil` | `psutil` | `7.2.2` |

The separately declared installed-package root is
`/home/agent/.local/lib/python3.12/site-packages`. Other runtime-installed
packages are covered by the wrapper's system/dependency locations. The
original worker input policy permits reads under those admitted locations.

The frozen `resource_envelope.py` verifies the exact project source and
compiled-library entries in `source_pins`. Its `source_map()` reads the
declared `dependency_roots`, but does **not** revalidate the manifest's
`dependency_versions` or module-origin hashes. It also does not constitute
a per-file digest of every installed dependency and all of its native
shared libraries.

Accordingly, the original `source_files_unchanged: true` establishes the
recorded project-source and compiled-library pins. It must not be expanded
into a claim that every installed dependency byte was verified unchanged
during the trial. Unchanged installed dependencies remain an explicit
environment assumption. No dependency alteration or unexpected package
input was demonstrated in this attempt.

This provenance limitation is separate from the deterministic allocation
obstruction and the interrupted mathematical stage. It is not evidence of
a mathematical discrepancy. The attempt already earns no discovery credit
because it produced no complete accepted scientific result and its original
resource envelope did not finalize the mathematical stage.

## Possible controls for a future source version

A future registration could freeze a complete package-file manifest or a
verified environment image, verify it before disclosure, and expose the
dependency installation read-only during execution. The actual loaded
Python modules and native libraries should be identified. Verification
costs, writable caches and operating-system dependencies must be specified
without giving the mathematical worker access to unrelated case data.

These are proposals only. They were not added to the active source, and no
claim is made that they retroactively strengthen this trial's receipt.
