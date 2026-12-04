# Independent resumed review of the two accepted calibration gates

Date: 2026-12-04, Asia/Shanghai.

**Decision: retain L-G01 and L-G02 as met.** Their unchanged source tests
justify the existing score **57/100** on `d90f8520d4e4c8cf2b22d7e35a000015288166fd`.
Main `f211a54107d2d44128538bf445f293837640762a` records 55/100 and lacks
those two accepted gates. This resumed review earns no additional point,
does not claim 60 or 65, and changes no policy, dependency or scientific test.

The reviewer read the verbatim `L-G01`/`L-G02` source tests, both physical
and numerical proofs, their implementation and registration, and the
earlier independent reviews. The decisive arithmetic checks below were
rerun in fresh processes. Ledger arithmetic was not used as mathematical
evidence. No prospective physical target spectrum was inspected.

## 1. L-G01: physical definition and exact protected control

The intrinsic-endomorphism alternative is expressly allowed by the frozen
test. The separated quadratic scalar insertion is Q-closed, so its product
maps closed states to closed states and exact states to exact states before
the radial metric is used. The scalar sphere average retains the selected
left highest magnetic weight. The BPS inequality makes every radial OPE
power nonnegative. OPE norm convergence at a fixed radius dominates the
smaller-radius terms and gives the regular zero-power limit. Positive
supercharge-anticommutator eigenspaces are exact; the zero eigenspace carries
the physical cohomology form. These statements use the explicitly declared
unitary N=4 SCFT framework and do not establish that framework constructively.

The complete physical source and target blocks are specified by charges,
including both target flavour representations and every mixing direction.
Their dimensions remain unknown. This is compatible with the definition
gate and incompatible with treating this packet as a computed target block.
Taking the adjoint only after descent gives the charge-preserving Hermitian
map with the fixed ordered flavour sum. Under changes of complete source
and target bases, its matrix transforms by source similarity; a freely
chosen coefficient metric is never substituted for the physical form.

Fresh independent radial/tensor, literal Wick and flavour replays agree:

```text
G = [[46080, 1920], [1920, 6800]],
G_product = [[5160960, 215040], [215040, 277760]],
G^(-1) G_product = [[112, 3], [0, 40]],
det(G) = 309657600,
characteristic polynomial = x^2 - 152 x + 4480,
eigenvalues = 40, 112.
```

The radial implementation accounts for all 720 contraction pairings and
imports neither production Wick code nor its colour matrices. The flavour
test checks all 36 entries and the six charge channels. The exact two-state
protected control supplies zero spacing triples; it is not a substitute
for the registered genuine one-sixteenth-BPS target. The physical simplicity,
normalization and prospective hypotheses satisfy the other L-G01 clauses.

## 2. L-G02: immutable registration and complete numerical controls

All seven registration files were retrieved through the GitHub connector at
the original public commit `d3ebe5f92d9f894bef66c04be552cb4787c9cba7`.
Their returned Git blob hashes equal the independently calculated local
blob hashes. Their SHA256 values also equal the complete result's recorded
registration hashes. The local checkout did not contain the historical
path in its local Git object graph; this was resolved by reading the pinned
remote files, not by assuming a local `git show` succeeded.

| File | Pinned Git blob |
|---|---|
| `PLAN.json` | `f69bd4850e7bef9fb61f157d288768d80edf54a8` |
| `SEEDS.json` | `765fa49c2069812783075ddaa3edb1d7b9929285` |
| `README.md` | `b359826869908d3038f60128a98857dcdf65d8d1` |
| `NUMERICAL_PROOF.md` | `425d1722ea15668034f358049a16f14d96fd5bd0` |
| `numeric_certificate.py` | `7c4bb51dc45259fb0ccaf3309aa44de5552131b7` |
| `run.py` | `92ed1647b3d8b50198455668b02cdc68fc5792ba` |
| `independent_statistics.py` | `21839f5d6016b193a894527b61b793c1660405dc` |

The extracted complete result SHA256 is
`65ebaf5ec977853c5e1dace3cb2669bda2e11f562eb0a650857d5eb7347aef6d`.
Fresh rational replay checks all **256 spectra, 32768 eigenvalues and 32256
gap ratios**. It retains **1/128 false positives and 0/128 misses**. Both
registered binomial inequalities pass; no threshold, seed or denominator
was changed.

The full residual/orthogonality proof was inspected. Its polar-factor bound
encloses every ordered eigenvalue of each actual symmetric dyadic input.
The independent integer audit freshly recomputes **262144 residual and
orthogonality entries**, and all **254** spanning-tree couplings for the
two reference families. It accepts their exact margins and the complete
physical generalized determinant

```text
309657600*x^2 - 47067955200*x + 1387266048000
  = 309657600*(x - 40)*(x - 112).
```

The integer audit used **1.260985264 process CPU seconds** and **77288 KiB
peak RSS** on this execution. This is a verification-stage receipt, not an
end-to-end performance result. Its first attempt stopped at a missing
`python-flint` import; rerunning with the already available dependency
completed successfully. No mathematical source was changed to make it pass.

Fresh commands, each exiting zero on its completed run, were:

```sh
python3 -B algorithms/physical_diagnostic_20261204/check_half_bps.py --out WICK.json
python3 -B algorithms/physical_diagnostic_20261204/check_radial_algebra.py --out RADIAL.json
python3 -B algorithms/physical_diagnostic_20261204/check_flavour.py --out FLAVOUR.json
python3 -B algorithms/chaos_calibration_20261204/independent_statistics.py RESULTS.json --out STATISTICS.json
python3 -B algorithms/chaos_calibration_20261204/exact_residual_audit.py RESULTS.json --out RESIDUALS.json
```

The integer audit uses the frozen generator and NumPy eigenvectors; its
independence concerns the decisive exact arithmetic, not an independently
generated ensemble. Its conclusion concerns the stated finite seed model,
not continuous GOE/Poisson equality or a physical chaos result.

## 3. Remaining gate boundaries

L-G03 requires two full simple-probe matrices and the physical metric on
the prospectively fixed complete exact survivor block. The historical 69
leading zero modes are not an exact survivor count. L-G04 additionally
requires a predeclared long-range diagnostic and physical control at the
spectral scale, or an explicitly justified fixed-rank weak-coupling limit.
The two-state protected control satisfies neither later gate.

L-F05 is a closer finite-data route than these target-chaos gates. Its
registered glueball window already has 46 ordered products, 65 ordered
associativity triples, complete native first-incoming identities, and an
independent reconstruction of the source markers. The remaining obligation
is the physical composite-product comparison in
`algorithms/glueball_independent_completion_20261204/PHYSICAL_BRIDGE_AUDIT.md`:
control every same-charge mixing slot and identify the separated physical
product with the renormalized composites in the generalized-Konishi
identities. An isolated anomaly coefficient or a zero bare Pfaffian is
insufficient. This review does not supply that proof or award L-F05.

There is no evidence in the reviewed packets for eight further whole gates
or an honest promotion of the current score to 65. Accepted partial
mathematical advances should remain recorded without changing the tests.
