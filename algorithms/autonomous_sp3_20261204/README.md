# Autonomous construction of the complete Sp(3) fortuitous quotient

This is the Sp3 member of the frozen `F-B03` three-task panel. It starts with
the gauge group and complete native sector and constructs the finite spaces,
all source identities, a closed representative, and a rational quotient
detector. The known omega vector, its dual, the historical frame selections
and all saved rank data are excluded from the inputs. This member alone does
not close `F-B03`.

`REGISTER.json` records the task before construction. The native weight is
`(3,3,5,0,0)`, in dotted-plus, dotted-minus, theta1, theta2, theta3 order; the
middle length is nine. Both dotted and flavour highest-weight equations are
imposed on every allowed full-jet cochain. The level is

```text
3(3+3) + 2(5+0+0) = 28.
```

The divided Taylor jets, defining trace, graded reversal and `Q(Psi)=Psi^2`
conventions are the pinned native conventions. No physical inner product,
coupling, supercharge or cochain normalization is changed. The solver fixes a
free coordinate in its own exact kernel calculation; it does not assert that
the resulting representative equals the previously printed omega vector.

## Complete construction

The trace enumerator lists every admissible content and every trace partition
at lengths eight, nine and ten. Exact integer raising kernels provide the
stable highest-weight bases. A separate symplectic invariant-character
calculation gives the finite dimensions; newly generated integer matrix
samples are selected until their ranks saturate those dimensions.

| Length | Stable basis | Sp(3) character dimension | Fermion degree |
|---:|---:|---:|---:|
| 8 | 2,624 | 2,559 | 3 |
| 9 | 2,870 | 2,689 | 4 |
| 10 | 1,455 | 1,281 | 5 |

The complete literal differential squares to zero. The two newly evaluated
stable map ranks give

```text
2,870 - 1,672 - 1,198 = 0.
```

Thus the entire stable closed image in the finite classical cohomology is
zero. No selected list of gravitons is used for this conclusion.

Every middle-space trace identity is reconstructed rationally from the fresh
finite frame. Independence follows from an identity block on the free formal
coordinates. Completeness follows from the exact character dimension:

```text
2,870 - 2,689 = 181.
```

The same integer Sp(3) matrices, with entries in `[-2,2]`, are used at every
CRT prime. For a word of length `Y` with `degree` odd letters, each selected
exterior coefficient has absolute value at most

```text
factorial(degree) * 12**Y.
```

Multiplying this by the full coefficient L1 norm of a cleared rational
identity bounds its integer evaluation. The program adds primes until their
product exceeds twice that bound. Zero residues then prove exact integer
zeros on the entire character-injective frame, not merely finite-field
identities. `relation_proof.json` records every bound and residue count.

The extraction first selects a complete basis for the stable outgoing image.
It computes the complete kernel of its finite evaluation, retaining every
homogeneous direction. It then divides by the complete differential image of
the 181 source identities. A representative and rational detector are solved
from these new matrices. Neither is an input. The exact rational detector
annihilates every source-identity image and scores the new representative's
formal derivative as one; composing it with the native differential gives a
functional on the complete finite source quotient which also kills every
classical boundary.

The autonomous solve gives

```text
1,198 - 1,081 = 117                complete finite kernel inside the stable image
117 - 116 = 1                     quotient by all source-identity images
2,689 - 1,607 - 1,081 = 1         complete finite classical cohomology
```

The selected 1,607 literal incoming images together with the newly extracted
cycle form a complete basis of the 1,608-dimensional finite classical kernel.
Their independence is witnessed by the incoming minor and the separating
functional; their dimension equals the kernel dimension. Thus every omitted
stable cycle and every homogeneous classical direction is accounted for.
The extracted representative has 819 basis coefficients and 4,264 trace terms;
its stable derivative has 4,502 terms. The computed detector has 40 terms.

The numerical quotient conclusions and the complete explicit representative
are written to `result.json` and `certificate.json.gz` only after this
calculation succeeds. All ranks used as rational equalities have both a
character/nilpotence upper proof and a nonzero exact or modular minor lower
proof, or are calculated directly over the integers.

## Independent verification

`independent.py` imports no construction algebra, native differential, native
matrix evaluator, wedge table, character program, or kernel solver. It
reimplements graded cyclicity, Sp trace reversal and the divided-jet
differential. It differentiates every printed basis vector and checks its
full printed image and nilpotence.

It then differentiates the complete newly extracted representative and
checks its finite closure at every coordinate of the 1,281-dimensional target
frame, using literal integer exterior matrices. Each word evaluation is
bounded below the signed-int64 limit; coefficients of the cleared rational
source are accumulated as unbounded Python integers. This check uses no
modular reconstruction or C++ evaluator. The detector's exact relation and
boundary annihilation equations are checked again with this independent
differential.

## Replay and input boundary

Dependencies: Python, a C++17 compiler, NumPy, SciPy and `python-flint==0.9.0`.
Run from a repository checkout containing the pinned historical Git objects:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B \
  algorithms/autonomous_sp3_20261204/run.py \
  --repo . --work /tmp/autonomous-sp3-fresh \
  --group Sp3 --charges '[3,3,5,0,0]' --output fortuitous_quotient
```

The work directory must be empty. `bootstrap.py` materializes only source
files with suffix `.py`, `.cpp`, `.hpp` or `.h` from the immutable native
commits. The execution imports these copied sources, so no historical
scientific data files are present on its native input path. Every source file
has its Git object and SHA256 recorded in `source_manifest.json`.

The program writes the complete printed bases and maps, finite frame
recipes, source identities, cycle, detector, decisive rank certificates,
bounded-CRT receipts and an independent verification receipt. It checks that
the solver source did not change during the run. `execution_receipt.json`
marks overall completion only after the independent checker succeeds.

`--stage build` and `--stage extract` support development checkpoints created
by this program in the current work directory. Such a continuation is
explicitly labelled `fresh_construction: false`; a published complete replay
uses the default `--stage all` or the common panel entry point.

This computes an autonomous exact representative of the known fortuitous
sector. It does not claim a new primitive family, a quantum differential,
an all-order physical BPS identification, a performance improvement, or a
Pro-budget new discovery.
