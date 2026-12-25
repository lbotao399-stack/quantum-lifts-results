# A rank-one first differential in $SU(3)$ at level 36

Use the [relative divided jets and ordered kernels](../n4_d2_20261219/WARD.md). Write a weight as the two dotted counts followed by three flavour degrees. Both operators have eleven letters and charge-conjugation sign $C=-1$. At physical level $j=36$ the map on rotation and flavour singlets is
$$
(0,0;6,6,6)\ \xrightarrow{\ d_1=[Q_1]\ }\ (1,1;5,5,5),
\qquad
\boxed{\dim\ker d_1=1,\quad \operatorname{rank}d_1=1,\quad \dim\operatorname{coker}d_1=10}
$$
on the indicated Taylor multiplicity spaces. Under the [physical comparison](PHYSICAL.md) this gives a positive **two-loop energy coefficient**. The [positive second differential requiring $Q_2$](../g2_d2_20261219/README.md) has the same initial weight and a different group and length.

## Complete spaces

Use the [finite traceless colour and Taylor frames](../su_windows_20261220/PROOF.md#complete-character-and-finite-relations) in the signed construction of [tables.py](../frontier_20261220/tables.py). Each row length of a transposed Taylor diagram is encoded by its position in the alphabet. Thus $S=(6,6,6)$ is FFF and $V=(5,5,5,2)$ is EEEB. Test each length on the full complex. The flavour rectangle $(6,6,6)$ is the only zero-dot singlet. By the [reverse Taylor identity](../n4_d2_20261219/WARD.md) the first map on cohomology intertwines both shears as well as the even rotations. Its dotted-first highest weight changes from $(3,3;4,4,4)$ to $(4,4;3,3,3)$, so its only target is $V$. Conversely only $S$ can contribute to this copy of $V$. The [highest-weight and strip argument](../g2_d2_20261219/README.md#complete-taylor-routing) is independent of colour. Projection onto $V$ commutes with $Q_0$.

For each length $Y$ the incoming split is $Q_0$ at $Y-1$ and the outgoing split is $Q_0$ at $Y$. These are lower bounds before the rational saturation step. Each of the two prime runs gives the same table.

| Diagram | $Y$ | Full cochains | Incoming | Outgoing | Cohomology upper bound |
|---|---:|---:|---:|---:|---:|
| $S$ | 10 | 2142 | 485 | 1657 | 0 |
| $S$ | 11 | 4785 | 1657 | 3126 | 2 |
| $S$ | 12 | 6582 | 3126 | 3456 | 0 |
| $V$ | 10 | 48245 | 17333 | 30911 | 1 |
| $V$ | 11 | 63895 | 30911 | 32973 | 11 |
| $V$ | 12 | 55279 | 32973 | 22306 | 0 |

At $S$ the adjacent zeros force both ranks at eleven over the rationals. At $V$ the length-twelve zero fixes the outgoing rank at eleven. For the other rank use the [earlier signed diagrams](../su3_window_20261221/data/su3-33.json.gz). At $(5,4,4,2)$, length ten, the full dimension is 26. Of these, 25 are stable of positive sign and one has negative sign. Each one-box predecessor has zero quotient by stable classes. [Taylor lowering](../su_windows_20261220/PROOF.md#taylor-lowering) in this quotient makes the vertical strip to $(5,5,5,2)$ injective. Thus
$$
1\le \dim H^{10}(V)_{-}\le 48245-17333-30911=1 .
$$
Both bounds entering this subtraction are equalities. In particular the denominator of the first obstruction has dimension exactly 30911. There are $48245-30911=17334$ homogeneous solutions in that correction space before dividing by classical boundaries.

At $(6,5,5)$, length eleven, the unique class is stable, of negative sign, and all its one-box predecessors have zero cohomology there. Its vertical strip to $S$ gives a nonzero stable line in the two-dimensional source. Under the [stable completion hypotheses](../su3_window_20261221/RANKS.md#formal-differentials) the line is killed by $d_1$. Equivalently at first order, the two-letter action on a product is a sum of actions on pairs of factors and single factors. The product of any two translated scalar generators has third row at most two by the hook rule and the Littlewood–Richardson inequality. A first image needs at least three boxes there. This proves the upper bound one.

## The two columns and all corrections

[check.cpp](check.cpp) first finds kernel vectors of the outgoing split at $S$ using increasingly large sets of letter sizes. The singletons are implicit. For instance BBBCC has three size-two letters, two size-three letters and six singletons. Each trial is reduced against the full incoming image.

| Last included packet | Trial width | Closed | Independent modulo boundaries |
|---|---:|---:|---:|
| BBBBBBB | 566 | 64 | 0 |
| BBBBBC | 2747 | 604 | 1 |
| BBBCC | 4532 | 1467 | 2 |
| BCCC | 4785 | 1659 | 2 |

The first two independent trial columns at width 4532 are numbers 597 and 1123, starting at zero. For a rational representative of either column take its residues at 251 in the free positions of the **full** outgoing split, lifted to centred integers. Solve the pivot equations with the same unit minor over the rationals. The [finite path frames](../frontier_20261220/G2.md#exactness-over-the-rationals) lift using the same unit pivots, with the signed type-$A$ colours here. The exact rational rank ensures every other row. A lift may use the last packet. The [ordered calculation](COMPONENTS.md) includes all five types of active input.

On adjoining both images to the incoming split at $V$ the [elimination with extra columns](../su3_window_20261221/level34/RANKS.md#the-two-images) has rank 30912 at both primes. In a separate elimination at 251 construct 25 left functionals and reapply them by transposition to **all** original columns. The functional with free row 6992 of BBBBBB gives the following residues after removing the common nonzero Taylor and colour factor.

| Trial | $1,2$ | $1,3$ | $2,2$ | $2,3$ | $3,3$ | Sum modulo 251 |
|---|---:|---:|---:|---:|---:|---:|
| 597 | 150 | 120 | 61 | 172 | 0 | 1 |
| 1123 | 26 | 107 | 244 | 118 | 205 | 198 |

Indeed $503=2\cdot251+1$ and $700=2\cdot251+198$. The left functional also lifts by the unit pivot equations since the rational incoming rank is fixed. Thus the projected class of the first rational column is nonzero. No component of an arbitrary first correction in another diagram can change it. This proves the rank. The one-dimensional remaining source is exactly the stable line, hence has vanishing second differential. The equality $198=-53\bmod 251$ is a residue and does not specify the rational ratio of the two images.

The associated Taylor copy has [64 components in 54 weights](../g2_d2_20261219/README.md#rank-on-the-whole-taylor-multiplet). Exactly one of them is at level 36. The kernel at $S$ and the ten-dimensional cokernel at $V$ here refer to this map alone.

## Reproduction

From this directory use Python 3.11 or later, NumPy, python-flint, C++17 and Accelerate or OpenBLAS.

```sh
python3 -B -u verify.py
```

The [receipt](receipt.txt) records the two independent field runs, the transpose test, direct ordered components, colour contraction, and hashes of all trial and image arrays. No external precomputed matrix is required.
