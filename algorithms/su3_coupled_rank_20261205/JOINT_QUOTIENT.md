# The 27 simultaneous conditions on a first correction

For the level-30 $SU(3)$ representative R-007, the direct source $Q_2O_0$ vanishes on second-order target profiles 12, 28 and 29. A first correction $y$ admits a single second correction $z$ on these profiles precisely when $Q_1y$ belongs to the joint image of $Q_0z$. All ranks in the table are rational. [Original source profiles](SOURCES.md) · [Classical chart](data/joint-quotient/classical.json) · [Coupled chart](data/joint-quotient/coupled.json)

| Second target | Target dimension | Rank of $Q_0$ | Rank of $(Q_1,Q_0)$ | Classical cokernel |
|---|---:|---:|---:|---:|
| 12 | 414 | 411 | 414 | 3 |
| 28 | 594 | 583 | 594 | 11 |
| 29 | 594 | 583 | 594 | 11 |
| All three together | 1602 | 1575 | 1602 | 27 |

Of the $411+583+583=1577$ local classical pivot equations, 1565 use a pivot variable confined to one target. The remaining 12 equations share variables. Ten independent rows have determinant 48 modulo 1000033. Two primitive integer covectors annihilate every rational row. Each column identifies a target and its zero-based local pivot position. [Joint classical minor and chart](data/joint-quotient/classical-chart.json.gz)

| 28/579 | 28/580 | 28/581 | 28/582 | 29/575 | 29/576 | 29/577 | 29/578 | 29/579 | 29/580 | 29/581 | 29/582 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $-1$ | 0 | $-6$ | 0 | 0 | 0 | 0 | 1 | 0 | 6 | 0 | 0 |
| 1 | $-6$ | 0 | $-3$ | 0 | 0 | 0 | $-1$ | 6 | 0 | $-6$ | 3 |

Thus the joint classical rank is $1565+10=1575$. The coupled image has an order-1602 minor with determinant 390150 modulo 1000033. The quantum image fills the entire classical cokernel. Its ordered 27-dimensional minor has determinant 47304 at that prime. The 27 conditions on $y$ consist of the $3+11+11=25$ single-profile conditions and the two rows above. [Original classical and coupled substitutions](data/joint-quotient/coupled-review.json) · [Classical determinant](data/joint-quotient/classical-review.json) · [Quantum minor and native variable indices](data/joint-quotient/joint-quotient.json)

Of the 28311 first-correction variables, 3732 occur in these targets. Of the 49328 second-correction variables, 6024 occur. The space of incident first assignments that extend has dimension $3732-27=3705$. Each has $6024-1575=4449$ incident second freedoms. Including the variables outside the three targets gives

$$
(28311-27)+(49328-1575)=76037=77639-1602.
$$

For each covector the computation solves its defining equations on an original native evaluation minor over the rationals, then directly multiplies it into the original classical and quantum actions. All $6024\cdot27=162648$ classical pairings vanish. The exact packet gives the action of all 27 covectors on every incident first variable. [Exact calculation](joint_quantum.py) · [Rational covectors and coefficients](data/joint-quotient/joint-quotient.json.gz)

At prime 1000033, imposing the thirteen first-order target equations successively in production order leaves condition ranks

$$
27,27,27,27,26,26,26,16,15,14,0,0,0.
$$

After the eleventh first target the covectors vanish on the entire affine solution of that prefix. The direct check on the complete first equation covers $10308\cdot27=278316$ homogeneous pairings and 27 particular pairings. Over the rationals, every solution of the complete first equation extends by the [full correction theorem](README.md#every-first-correction-extends). [Independent native computation](check_joint_quantum.py) · [Residual ranks](data/joint-quotient/native-review.json)

To reproduce, use the [original rational action commands](PROJECTIONS.md) on second targets 12, 28 and 29. Run `eliminate.py` both with and without `--classical-only` on each target. Join the three classical charts using `shared_targets.py --charts … --folder … build --classical-only` and the three coupled charts using `build`. Run `joint_quantum.py` with the three local charts in the displayed order, the joined classical chart, the original action directory and the pinned production checkout. Run `check_joint_quantum.py` on these results and the [thirteen first-equation stages](NATIVE_STAGES.md).

## Which first-order sources extend

Prescribe $Q_0y$ on all thirteen first targets. On second targets 12, 28 and 29 prescribe $Q_1y+Q_0z$. Two choices of $y$ for the same first source differ by an element of $\ker Q_0$. Its $Q_1$ image is a classical boundary by the rational extension theorem. Thus the class of the three components of $Q_1y$ modulo the joint image of $Q_0z$ depends only on the first source. The prescribed second source must have precisely this class. [Extension theorem](README.md#every-first-correction-extends)

On the 18003 independent columns of the first image, 1879 have nonzero pairing with at least one of the 27 conditions. The packet identifies 27 of these columns whose rational pairing matrix has determinant $47304$. Multiplication by its rational inverse gives 27 explicit first sources with the individual unit obstructions. At zero prescribed second source, the extendible first sources therefore have dimension

$$
18003-27=17976.
$$

For each first source the admissible second sources form a translate of the 1575-dimensional classical image. The joint rank, homogeneous dimension and cokernel dimension in the actual cochain spaces are respectively

$$
18003+1575=19578,\qquad
77639-19578=58061,\qquad
34430+1602-19578=16454.
$$

The independent rational calculation checks all $18003\cdot27=486081$ basis pairings and all $27^2=729$ entries of the section identity. In the original evaluation frames modulo 1000033, applying the transferred covectors directly to 53 first and 24 second action blocks checks 764397 and 2096253 pairings. Their first-variable values coincide and all second-variable values vanish on the classical image. [Rational section](data/source-transfer/rational.json.gz) · [Native covectors](data/source-transfer/evaluations.npz) · [Independent verification](data/source-transfer/independent.json)

Starting with the 13 reconstructed first stages and the native actions on second targets 12, 28 and 29, the following commands regenerate both forms of the certificate.

~~~sh
python -B source_response.py --repository "$production" --native "$scratch/native" \
  --exact "$scratch/exact" --charts "$scratch/recovered" --cache "$scratch/inverses" \
  --out "$scratch/first-response" --count 13
python -B source_transfer.py --repository "$production" --native "$scratch/native" \
  --exact "$scratch/exact" --charts "$scratch/recovered" --cache "$scratch/inverses" \
  --quotient data/joint-quotient --out "$scratch/transfer"
python -B check_source_transfer.py --repository "$production" --native "$scratch/native" \
  --exact "$scratch/exact" --quotient data/joint-quotient --folder "$scratch/transfer" \
  --out "$scratch/transfer-check.json"
~~~
