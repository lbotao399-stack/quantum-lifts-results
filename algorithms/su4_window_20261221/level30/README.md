# Two new four-colour generators at level 30

[Prediction](../TEST.md) · [Proof of ranks](RANKS.md) · [Native blocks](data/su4-30.csv.gz) · [Physical charges](data/physical-su4.csv.gz) · [Replay](receipt.txt)

In undeformed $\mathcal N=4$ SYM with gauge group $SU(4)$, use the [relative Taylor complex](../../su_windows_20261220/PROOF.md). The level is $j=2(E+J_L)$ for energy $E$ and left spin component $J_L$. In a transposed Taylor diagram $A=1,B=2,\ldots$ are row lengths and the subscript $Y$ counts letters. The sign $C$ is charge conjugation by minus transpose.

The new classical generators are $BBBBBB_9$ and $EBBBB_{10}$. Each gives one Taylor copy. Both survive the ordered differential and both stay outside the marked product algebra after inverting the loop variable under the [marked specialization and Ward hypotheses](../../su_quantum_20261221/SATURATION.md). These are two new tests of whether a classical generator can become a divided product.

| Generator | $C$ | Flavour rows | Dotted degrees | Components at 30 | Only possible leading relation |
|---|---:|---|---|---:|---|
| $BBBBBB_9$ | $-1$ | $(2,2,2)$ | $(3,3)$ | 1 | $DDDB_{11}$ at order two |
| $EBBBB_{10}$ | $+1$ | $(5,2,2)$ | $(2,2)$ | 10 | $GDD_{12}$ at order two |

The corresponding relations have no independent input left after the lower relations and universal identities are removed. For the first generator the count is $120-103-17=0$. For the second it is $362-310-52=0$. This verifies the [prediction](../TEST.md), including the finite ranks 75 and 52 at $GDD$.

## What is counted

Of the 119 new components outside the stable span at this level, eleven come from these two generators. All the others come from $DBBBB_9$, the [level-28 generator](../../su_windows_20261220/FOUR.md).

| Taylor type | Origin | At 28 | At 29 | At 30 |
|---|---|---:|---:|---:|
| $DBBBB_9$ | Same Taylor representation | 6 | 36 | 90 |
| $DCBBB_9$ | Translation of $DBBBB_9$ | 0 | 0 | 8 |
| $EBBBB_9$ | Translation of $DBBBB_9$ | 0 | 0 | 10 |
| $BBBBBB_9$ | New | 0 | 0 | 1 |
| $EBBBB_{10}$ | New | 0 | 0 | 10 |

For $DBBBB_9$ at level 30 the two dotted degrees $(4,2),(3,3),(2,4)$ contribute $18+54+18=90$. At its minimum level each of the other four types has equal dotted degrees. The dimensions of the flavour representations are respectively
$$
\frac{2\cdot2\cdot4}{2}=8,\quad
\frac{4\cdot1\cdot5}{2}=10,\quad
1,\quad
\frac{4\cdot1\cdot5}{2}=10 .
$$
The cumulative count is $6+36+119=161$. Counting independent Taylor generators gives three through this level.

## Complete window

The [integer ledger](data/su4-30-summary.json) includes the unit. The native blocks separate the two signs and every letter number before taking derivatives out.

| Count | At 30 | Through 30 |
|---|---:|---:|
| Native charges | 981 | 7,364 |
| Signed length blocks | 27,740 | 172,270 |
| Nonzero cohomology blocks | 6,653 | 42,001 |
| Finite cochains | 4,011,680,966 | 7,529,646,121 |
| Classical and perturbatively surviving dimensions | 21,109,790 | 51,790,921 |
| Stable image | 21,109,671 | 51,790,760 |
| Proper products | 21,109,063 | 51,783,105 |
| Quotient by proper products and dotted translations | 119 | 394 |
| Outside the marked Laurent image | 119 | 161 |

Every stable class has an ordered closed completion. On an excess type $t$ an outgoing order $r\ge1$ requires $t_3\ge r+2$ by the [Taylor Ward identities](../../n4_d2_20261219/WARD.md). All five types have $t_3=2$. Thus there is no first nonzero state differential at any order, including one entering an excess space or arising from a different choice of lower homogeneous corrections.

For the [physical test](../../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts) include negative and zero shifts as well. At the first level and order of a possible physical action the compact highest components suffice by the forward and reverse Ward identities. In the [complete list](data/partners.csv), the nonempty targets from excess spaces are $ECCB_{11}, EEE_{13}, EDCB_{11}, FCCB_{11}, FCCB_{12}$. Their dimensions $10,2,102,112,18$ equal their independent diagonal ranks. The [separated-insertion argument](../../su3_window_20261221/PHYSICAL.md#two-separated-insertions) therefore excludes all these images. The magnetic and compact tables give respectively 35,442 and 4,488 nonempty spaces with 21,102 and 2,794 adjacent matrices. Vanishing of the physical matrices uses the current, weak-cusp and Ward assumptions. Extension to charge one uses the [additional insertion assumptions](../../instanton_current_20261220/INSERTION.md#physical-inputs-and-chirality). Finite-coupling continuation remains open.

## Verification

Run in this directory with Python, NumPy, python-flint, C++20, patch and Accelerate or OpenBLAS. Keep assertions enabled.

~~~sh
python3 -Bu verify.py
python3 -Bu replay.py smoke
python3 -Bu replay.py generators
python3 -Bu replay.py columns
python3 -Bu replay.py products
python3 -Bu replay.py signed
~~~

The first command checks both signed rank tables, the native dimensions from independent Weyl traces, the [through-29 rows](../README.md) and both physical decompositions. The short split replay covers both new generators. The next three commands check the explicit cycles and duals, the stable images missed by diagonal restriction and the relation bounds. The last command recomputes all 66 new diagrams in both signs and both fields. It is the expensive part. The files store the individual signed ranks, so the full replay can be divided by diagram.
