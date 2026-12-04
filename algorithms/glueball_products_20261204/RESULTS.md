# Exact native source and compact anomaly results

## Scientific decision

**L-F05 remains open. No point is claimed.** Registration was committed at
`6534ef7caf4ddb7131a484bcefbcf8e43635e040` before these calculations ran.
The source coefficients were historical training inputs. The full source
polynomials, their complete images and homotopies, and the independent
compact-colour reconstructions below were generated in this attempt.

The exact calculation establishes the formal first-incoming identities

\[
\begin{aligned}
 SO(7):&\quad Q_1O_0+Q_0O_1=-3S^4,\\
 SO(8):&\quad Q_1O_0+Q_0O_1=-9S^5,\\
 SO(9):&\quad Q_1O_0+Q_0O_1=-3S^5,\\
 SO(9):&\quad Q_1O_0+Q_0O_1=-12S^6.
\end{aligned}
\]

Here S and every trace, letter, and differential retain the repository's
original convention. Every source has component degree three and every
O1 has component degree zero. The registered graph grading then makes the
native higher corrections on these displayed primitives zero. This yields
the corresponding formal hbar-torsion identities. The calculation does
not identify formal hbar-torsion with physical finite-coupling cohomology.

## Complete polynomials

| Power | Orthogonal relation basis | Nonzero Pfaffian terms | Complete O0 terms | Matter fermion | Scalar derivative | Gaugino derivative |
|---|---:|---:|---:|---:|---:|---:|
| 4 | 1,403 | 1,219 | 4,434 | 348 | 1,870 | 2,216 |
| 5 | 8,861 | 6,492 | 33,988 | 1,656 | 12,344 | 19,988 |
| 6 | 50,840 | 33,482 | 219,381 | 7,054 | 67,543 | 144,784 |

`construct.py` enumerates every trace product of the prescribed first-jet
content, extracts its coefficient from the original polarized Pfaffian,
and applies the original odd-trace primitive. It verifies the complete
formal equality `Q0 O0 = R`; it never supplies the expected target
coefficient. The finite-colour vanishing of R uses its original Pfaffian
degree `p+5>N`. No source term is discarded on the basis of its eventual
contribution to one selected pairing.

| Group and power | Complete first-image terms | Complete O1 terms | Original ordered S-power coefficient |
|---|---:|---:|---:|
| SO7, 4 | 13 | 15 | −3 |
| SO8, 5 | 47 | 61 | −9 |
| SO9, 5 | 48 | 62 | −3 |
| SO9, 6 | 120 | 225 | −12 |

Every first-image term is retained before terminal reduction. The exact
tree primitive of its difference from the S-power section is retained
and differentiated back. Every correction word is checked to have zero
component degree and zero native Q1 image. The compressed files
`results/source_p4.json.gz`, `source_p5.json.gz`, and `source_p6.json.gz`
contain all relation, source, variation, image, and correction terms as
literal rational trace polynomials.

The arithmetic-stage times recorded in the certificates are 6.638,
83.083, and 456.521 seconds, before compression and final file output.
These are development observations, not paired
benchmarks or a computational performance claim.

## Literal generalized-Konishi variations

For each matter term the code rotates its unique native matter fermion
to the beginning of its trace and places that trace before the spectator
traces. It includes both cyclic and inter-trace Koszul signs. The remaining
open matrix word and spectator traces are the literal adjoint variation.
There is exactly one complementary scalar in each variation. It may lie
inside the open matrix word or in a spectator trace.

The full source is reconstructed exactly from these extracted variations
and the retained derivative terms. The existing native-to-physical
matter-component sign `(-1)^i` is recorded separately. No change of the
glueball trace normalization occurs.

| Power | Flavour 1 variations | Flavour 2 variations | Flavour 3 variations |
|---|---:|---:|---:|
| 4 | 128 | 110 | 110 |
| 5 | 552 | 552 | 552 |
| 6 | 2,390 | 2,332 | 2,332 |

The source primitive need not be manifestly flavour symmetric; its
particular odd-trace reversal prescription explains unequal individual
term counts. Every term, including spectator-trace derivatives, enters
the comparison.

## Independent compact-colour Jacobian

`independent_anomaly.py` imports none of the native pair rule, Fierz
reconnection, quantum action, tree homotopy, or trace canonicalizer. It
checks the actual compact defining generators at N=7,8,9:

\[
 T_{ab}=\frac{i}{\sqrt2}(E_{ab}-E_{ba}),\qquad
 \operatorname{Tr}(T_AT_B)=\delta_{AB},
\]

\[
 \sum_A(T_A)_{ij}(T_A)_{kl}
 =\frac12(\delta_{il}\delta_{jk}-\delta_{ik}\delta_{jl}),
\qquad
 \sum_A[T_A,[T_A,T_B]]=(N-2)T_B.
\]

For each literal variation, it inserts the two generator commutators of
the adjoint Jacobian, expands every commutator term, imposes the two
Kronecker-delta contractions by explicit matrix-index identification, and
reads every remaining colour loop. A separately written canonicalizer
computes the cyclic, reversal, and inter-trace Grassmann signs from the
distinct field occurrences. Empty loops contribute exactly N.

The result is exactly one half of the original raw-trace native Q1 image,
as required by the compact completeness relation. The independent complete
anomalies contain 13, 47, 48, and 120 terms in the four cases above.
`verify_anomaly_columns.py` additionally compares **every individual
variation column before summing**, in every flavour and at each N.
The number of tested columns is

\[
348+1656+1656+7054=10714.
\]

The generalized Konishi identity used for this proposed physical channel
is the chiral operator identity of
[Cachazo--Douglas--Seiberg--Witten, hep-th/0211170, equation 3.14](https://arxiv.org/abs/hep-th/0211170),
with the adjoint projection and all spectator factors retained. Its
kinematic commutator relations are equations 2.4 and 2.5 of that source.
The independent calculation verifies the complete local colour/Jacobian
part. It does not replace the additional physical normal-product proof
described below.

Changing one actual variation coefficient makes the full compact anomaly
disagree with the native image. Changing one nonzero native image sign
also makes that equality fail. Both corruptions are actually applied and
rejected by the verifier; they are not assumed from a nonzero final
pairing.

## Complete formal product rows

`results/product_table.json` lists all 46 ordered positive products and
all 65 ordered positive associativity triples in the registered windows.
It checks the original trace signs with two canonicalizers, verifies
native tree and first-order outgoing closure on every pure power, and
retains the all-order negative component-degree argument:

\[
 3n-3(2n)=-3n<0\quad(n\ge1),
\]

\[
 3n-3(2n+1)=-3n-3<0\quad(n\ge0).
\]

These exclude every positive marked-product graph and every
double-marked associativity-homotopy graph, including cross-factor
contractions. The arguments use the published operation definitions
pinned in `PROOF_PROPOSAL.md`. A deliberately removed table row is
rejected by complete set comparison.

The lower-power exclusions still require the full induced-page
Cartan-image theorem, and the first classical zero requires the full
SO(N) chiral-ring theorem of
[Witten, hep-th/0302194](https://arxiv.org/abs/hep-th/0302194).
No pure-letter incoming scan substitutes for either theorem.

## Why L-F05 is still open

The physical anti-chiral Ward identity defines a regular separated
product. It does not on its own prove that every coincident, polarized
Pfaffian identity in the native normal-ordering scheme is the identical
physical separated-product relation after all composite counterterms.
The generalized Konishi calculation above would give the desired direct
physical relation **if** this special-channel normal-product bridge were
proved. This conditional step is not removed by the exact local anomaly.

The current public companion manuscript also retains a separate
quantization/composite-operator identification hypothesis; its precise
commit and statement are audited in `PROOF_PROPOSAL.md`. Thus this lane
does not assert an all-order physical ring, a general twist-quantization
theorem, or a new physical protection result. A separate independent
reconstruction of every Pfaffian marker coefficient also remains part of
the registered native acceptance conditions.

## Reproduction

Run with Python, NumPy, SciPy, and python-flint and with the checked-in
native runtime in its original repository layout. The scripts locate that
runtime automatically.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python algorithms/glueball_products_20261204/construct.py --power 4 --colours 7 --out algorithms/glueball_products_20261204/results/source_p4.json.gz
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python algorithms/glueball_products_20261204/construct.py --power 5 --colours 8 9 --out algorithms/glueball_products_20261204/results/source_p5.json.gz
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python algorithms/glueball_products_20261204/construct.py --power 6 --colours 9 --out algorithms/glueball_products_20261204/results/source_p6.json.gz
```

For each power, pass the corresponding source file to
`independent_anomaly.py --source FILE --out ANOMALY_JSON` and
`verify_anomaly_columns.py --source FILE --out COLUMN_JSON`.
Run `product_table.py --out TABLE_JSON` for the complete formal table.
No stored target coefficient is read by the constructor.
