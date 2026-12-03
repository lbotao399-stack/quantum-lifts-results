# Complete native certificates and one gauge-independent classical engine

This release addresses the unchanged unified gates **L-C03** and **L-C09**.
The tasks were registered at `f1412a96cadfe3df621dba826cba853faad2cf40`.
The SU(3) import scope was clarified, before its import, at
`0995a99d2c1a706c8e22efe92ff86fe0b0308a1c`.
The original registration and its transparent addendum are both retained.

The added result is a common, complete native construction and verification
interface. The physical cohomology values used as controls were already known.
No new fortuitous family, higher differential, or physical energy shift is
claimed.

## 1. The same native engine for SU(3), SO(7), and G2

`engine.py` takes only a gauge-data record. The native letter rules,
normalizations, complete word enumeration, simultaneous flavour-raising
equations, differential, relation construction, exact linear algebra, and
verification do not change with the gauge group.

The complete registered native charge is `(2,2,2;0,0)`, with level12. All
lengths occur in the output, including empty ones. Both dotted degrees are
zero in the actual native charge; derivative directions of a larger block
have not been discarded. In the existing BMN labels the spin runs from0
through6, and the length is `6 - spin`.

| Group | Spin | Native dimension | Incoming rank | Outgoing rank | Cohomology |
|---|---:|---:|---:|---:|---:|
| SU(3) | 0 | 3 | 3 | 0 | 0 |
| SU(3) | 1 | 4 | 1 | 3 | 0 |
| SU(3) | 2 | 3 | 2 | 1 | 0 |
| SU(3) | 3 | 3 | 1 | 2 | 0 |
| SU(3) | 4 | 1 | 0 | 1 | 0 |
| SO(7) | 0 | 5 | 4 | 0 | 1 |
| SO(7) | 1 | 4 | 0 | 4 | 0 |
| SO(7) | 2 | 0 | 0 | 0 | 0 |
| SO(7) | 3 | 1 | 1 | 0 | 0 |
| SO(7) | 4 | 1 | 0 | 1 | 0 |
| G2 | 0 | 4 | 3 | 0 | 1 |
| G2 | 1 | 3 | 0 | 3 | 0 |
| G2 | 2 | 0 | 0 | 0 | 0 |
| G2 | 3 | 1 | 1 | 0 | 0 |
| G2 | 4 | 1 | 0 | 1 | 0 |

Spins5 and6 are empty for every group. The stable oriented highest-weight
dimensions at spins0 through4 are `5,5,3,3,1`. The complete finite-colour
relation dimensions are respectively `2,1,0,0,0` for SU(3), `0,1,3,2,0`
for SO(7), and `1,2,3,2,0` for G2.

Every printed cohomology class includes an explicit cycle and a full
rational dual. The latter annihilates every incoming cochain and pairs to
one on its chosen cycle. The ordinary repository letter normalization is
unchanged; choosing dual coordinates does not rescale an operator.

### Completeness argument

The oriented trace enumeration includes every multitrace of every allowed
letter content, before imposing gauge-dependent identities. Taking the
simultaneous exact kernel of the two flavour-raising equations gives the
complete formal highest-weight space. The finite calculation does not assume
that this trace space generates every invariant of an exceptional group.

Separately, the Weyl-character calculation counts the entire gauge-invariant
highest-weight space in each fermion degree. Each letter is in the adjoint;
bosonic copies use symmetric powers and fermionic copies exterior powers.
The engine evaluates the formal highest-weight polynomials on actual integer
Lie-algebra matrices and independent Grassmann generators. All arithmetic in
this step is over the integers and rational numbers.

When the exact evaluation rank equals the independently determined full
character dimension, two conclusions follow. The selected trace polynomials
span the entire native space, and the selected evaluation coordinates are
injective on that entire space. Therefore the exact kernel of evaluation on
the formal basis is the full finite-colour relation space. A zero arising
only modulo a prime is never used to prove a rational identity.

The classical differential and the flavour actions commute. A differentiated
highest-weight polynomial therefore lies in the complete target already
certified above. Solving its coordinates in the injective rational frame
gives the exact native map. Both literal formal nilpotence and full finite-map
nilpotence are checked. Exact incoming/outgoing ranks and the full duals then
give the complete cohomology, including all zero blocks.

### Independent implementation

`independent_review.py` imports neither `engine.py` nor the vendored algebra.
It reconstructs the entire oriented enumeration, raising equations and
classical differential. Its character calculation uses direct symmetric- and
exterior-power weight enumeration, rather than the construction's cycle
index. Its trace evaluator explicitly antisymmetrizes every odd slot and
then multiplies ordinary integer colour matrices, rather than using the
construction's exterior-algebra multiplication. It uses standard-library
`Fraction` elimination for the coordinate and cohomology checks.

It also proves that the fourteen G2 matrices span the full stabilizer of the
stated alternating three-form inside `so(7)`, checking all4,802 components.
The fresh receipt checks132 independent frame entries,70 map coordinates,
all17 complete finite-colour relations, and51 literal stable nilpotence
identities. It rejects incompatible fields, wrong charges, missing native
lengths, a wrong frame entry, and a wrong differential entry.

### Adding another compact gauge group

Supply a faithful defining matrix realization of its complexified Lie algebra,
its adjoint roots with zero-weight multiplicity equal to rank, and its Weyl
group order. The matrices must satisfy the claimed Lie-algebra equations, and
the trace used must be the intended native trace. No gauge-specific solver
is permitted. The engine fails if its trace candidates do not saturate the
full character count. In that case additional invariant-tensor input is
required; an incomplete trace span is never reported as the entire cochain
space. This release establishes the interface on the registered finite
blocks, and makes no all-charge claim about trace generation.

## 2. Three imports in one exact certificate format

`adapters.py` preserves the original native bases and normalization while
exporting `common-exact-complex-v1`. `verify_common.py` uses the same exact
rank, row-coverage, nilpotence, cycle, full-dual and frame checks for all imports.
The format is documented in [SCHEMA.md](SCHEMA.md).

| Import | Complete native dimensions | Adjacent ranks | Distinguished cohomology |
|---|---:|---:|---:|
| SU(3), full classical jet block at level30 | 1169,1896,1588 | 825,1037 | 34 |
| SO(11), full scalar relation complex | 21,17,0 | 16,0 | 1 |
| G2, full spin9 endpoint and spin8 target | 0,10,82 | 0,10 | 0 |

### SU(3)

The complete length6/7/8 spaces, all54 finite-colour frames, both native
maps, and all9,038 finite-colour relations are regenerated by the published
native driver. The common import supplies all34 classical cycles and all34
full duals, and verifies them directly against the entire native maps.

Thirty-three of these explicit polynomials appeared in the old packet as
proper products. Here they are used only as printed cochains whose closure
and independence are checked in full. Their proper-product classification,
the one-dimensional primitive quotient, and the114 historical factor-sector
matrices are explicitly outside this import. No claim about those untouched
minor entries is made.

### SO(11)

All21 signed Gram predecessors and the three specified terminal circuits are
regenerated. Character counts give relation dimensions21 and17. The complete
rational source and target coefficient frames are invertible, and the
21-by-17 native relation map has rank16. The common adapter transports this
map by the exact inverse target frame and supplies the full terminal dual.

This is the entire scalar relation calculation before the six odd returns.
It is not a new classification of the larger post-return charge block.

### G2: the missing source entries are reconstructed

The designated public import is the complete spin9 block at highest weight
`(5,5,5)`, together with its complete spin8 target. The incoming spin10 block
vanishes by the full native content/character count. All ten rational source
recipes are reconstructed, differentiated, and checked for literal `Q0^2=0`.

All100 entries of the archived outgoing minor are independently rebuilt by
the dense Python trace evaluator; the production derivative evaluator is
written in C++ and is not used for this step. The determinant is935153 modulo
1000003. This is a complete source-minor reconstruction, rather than a probe
test.

The complete target basis contains the ten exact images and72 complementary
native recipes. All15,580 coordinates are regenerated. Its82-by-82 minor has
determinant950189 modulo1000003, matching the full character dimension82.
An additional integer/rational82-by-82 frame is constructed with a nonzero
481-digit determinant. This separate rational frame makes the finite-colour
coordinate oracle exact; the modular test supplies only an independence
witness. There are no unverified finite-colour directions in these declared
native spaces.

Other source minors in the larger G2 column are not imported or claimed to
have been reconstructed.

After the complete native rebuild, every required decisive frame entry is
also reconstructed by a second implementation:

| Import | Independent reconstruction | Complete checked entries |
|---|---|---:|
| SU(3) | Distinct NumPy colour/exterior evaluator, with unbounded integer polynomial combinations | 873,523 signed integer entries in all54 minors |
| SO(11) | Independently written Fraction scalar/matter projector, trace canonicalizer and differential | 441 source,289 target,357 native-map entries |
| G2 | Explicit odd-slot permutations and ordinary integer matrices; independent character count | 6,724 rational target-frame entries and820 native-map coordinates |

The G2 archived100-entry source minor is also regenerated by a Python
evaluator distinct from the production C++ derivative evaluator. The
SU(3)/SO(11) generation kernels and the SO(11) signed Gram endpoint emitter
remain explicitly shared native inputs; their outputs are evaluated by the
separate implementations above. The independent receipts are content-addressed
inputs to the common certificates, and the verifier requires their complete
coverage fields. It cannot accept a probe-only or missing independent receipt.

## Reproduction

Python3, `numpy`, `scipy`, `sympy`, `python-flint`, a C++17 compiler, and Node.js
are needed for the combined native rebuild. The common small engine and its
independent verifier require fewer dependencies.

From the repository root:

```bash
python algorithms/su3_generator_20261124/assemble_artifacts.py
python algorithms/common_native_engine_20261204/engine.py --group SU3
python algorithms/common_native_engine_20261204/engine.py --group SO7
python algorithms/common_native_engine_20261204/engine.py --group G2
python algorithms/common_native_engine_20261204/independent_review.py
python algorithms/common_native_engine_20261204/import_g2.py
python algorithms/common_native_engine_20261204/independent_g2_import.py
python algorithms/common_native_engine_20261204/independent_su3_frames.py
python algorithms/common_native_engine_20261204/verify_common.py --self-test
```

The SO(11) second implementation requires the freshly regenerated endpoint
banks, and is run by the full driver below:

```bash
python algorithms/common_native_engine_20261204/reproduce.py /tmp/common-native-fresh
```

`reproduce.py` runs the complete fresh SU(3), SO(11), and G2 reconstruction
and adapters in an empty supplied work directory, followed by the common
and independent verifiers. It first reassembles the unchanged SU(3) certificate
from its hash-verified published chunks, so a fresh clone needs no unrecorded
local artifacts. The SO(11) legacy driver fetches immutable public
source objects from the repository. Source commits and content hashes are
retained in its native replay receipt.

The common verifier rejects different coefficient fields, mismatched native
frames, incompatible gradings, and incomplete row coverage. Successful
verification of a saved matrix is distinguished from the native reconstruction
receipts; both are supplied here.

## Retained rejected simplification

An exploratory SU(3) shortcut tried to replace the proper-closed-product
quotient with the annihilator of all decomposable multitrace cochains.
The latter span all1,896 finite cochain directions at both primes1000003
and1000033, so that replacement cannot isolate the primitive class.
`rejected-multitrace-shortcut.json` retains the failed check. It earns no
point and is not used to certify the common classical import. The
complete proper-product classification remains explicitly outside that import.
