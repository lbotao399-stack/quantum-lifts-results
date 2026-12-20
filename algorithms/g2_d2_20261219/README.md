# A nonzero second differential in undeformed four-dimensional $\mathcal N=4$ SYM

For gauge algebra $\mathfrak g_2$ at $j=36$, the length-thirteen BMN singlet has

$$
\boxed{d_1[O_0]=0,\qquad
d_2[O_0]=[Q_2O_0+Q_1O_1]\ne0.}
$$

This is a rank-one map of multiplicity spaces in the relative holomorphic jet complex. In the dotted-first Taylor notation its source and target diagrams are $(3,3,3,3,3,3)$ and $(5,5,3,3)$. The singlet component, in the order $(n_+,n_-;\theta_1,\theta_2,\theta_3)$, runs through the following spaces. $Y$ counts letters.

| Operation | Weight | $Y$ |
|---|---|---:|
| $O_0$ | $(0,0;6,6,6)$ | 13 |
| $Q_1O_0$ | $(1,1;5,5,5)$ | 13 |
| $O_1$ | $(1,1;5,5,5)$ | 12 |
| $Q_2O_0+Q_1O_1$ | $(2,2;4,4,4)$ | 12 |
| Possible $O_2$ | $(2,2;4,4,4)$ | 11 |

The grading $j=3(n_++n_-)+2(\theta_1+\theta_2+\theta_3)$ is constant. The direct and iterated terms in the second obstruction are both essential for this representative. Separately their classical differentials have 41,313 nonzero coordinates each after reduction modulo 251. Together the differentials cancel exactly. On a dual annihilating **all** admissible lower images, after removing the common nonzero factor derived in [KERNEL.md](KERNEL.md), the two contributions are

$$
\begin{aligned}
Q_2 O_0 &: -\frac{672}{5}\,29 \equiv 18,\\
Q_1 O_1 &: -121\equiv 130,\\
Q_2 O_0+Q_1 O_1 &: 148\pmod{251}.
\end{aligned}
$$

The actual characteristic-zero chain and dual are specified below by unit-minor inverses. The finite-field values are reductions of rational pairings.

## Scope and fixed inputs

The [prospective search](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ee068e2bd04597ee2036ec837dd522723e528009/algorithms/n4_d2_20261219/REGISTRATION.md) includes mixed targets through total input Taylor degree 22, all lengths and $G_2$. This source has degree 18 and excess five over its length. The [earlier level-36 exclusion](../../RESEARCH_DISCUSSION.md#g2-codex-cross36--2026-11-22--codex--classical-vanishing-at-the-second-target) concerned **length fifteen**. The other candidate singlet at length eleven has $17\,549-4\,919-12\,630=0$ classical multiplicity by [the adjacent ranks](RANKS.md#the-source). The length-thirteen singlet has classical multiplicity one and is lifted on the second page. Novelty concerns the project's frozen public inventory.

Use the [native divided jets and kernel hashes](https://github.com/lbotao399-stack/quantum-lifts-results/blob/1ab48ec1e5bd34b0bbb972916d674199e4464318/algorithms/su3_second_reverse_ward_20261207/second_reverse_ward.py), with the invariant adjoint contraction of $\mathfrak g_2$. The three operations are the bracket split $Q_0$, the two-input kernel $Q_1$, and the three-input kernel $Q_2$ of the [ordered fan](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L4547). The [reverse Ward calculation](../n4_d2_20261219/WARD.md) proves the filtered action, including all derivatives, and nilpotence through the order needed here. It only uses the invariant pairing and Jacobi for colour. In particular it gives, on invariants in the relative complex,

$$
Q_0^2=0,\quad
\{Q_0,Q_1\}=0,\quad
\{Q_0,Q_2\}=-Q_1^2,\quad
\{Q_0,Q_3\}=-\{Q_1,Q_2\}.
$$

Here braces denote the odd anticommutator. Using the fan action as the perturbative local-operator differential assumes the project's holomorphic comparison, including the specified normalization, filtration and absence of extra cohomologically inequivalent counterterms. The order-two result concerns this supercharge filtration. No identification of the first nonzero untwisted energy coefficient, instanton contribution or large-charge limit is used.

## Complete Taylor routing

Write $S,V,W$ for the **transposed** Taylor diagrams $(6,6,6),(5,5,5,2),(4,4,4,2,2)$ respectively, in the order of this chain. A block of $k$ Taylor slots is exterior in this convention. The three flavours are even and the two dotted labels are odd in the transposed slot space. [FRAMES.md](FRAMES.md) gives all the cochain spaces and their finite-colour bases.

The charge-zero even symmetries allow projection to the $SL(3)\times SL(2)$ singlet throughout. Indeed each equation is equivariant, and averaging a solution over the compact forms would still solve it. On $S,V,W$ the needed flavour diagrams are $(6,6,6),(5,5,5),(4,4,4)$. Removing them leaves $\varnothing,(2),(2,2)$ respectively. Transposing the remainder for the dotted labels gives the trivial, determinant and determinant-squared representations. Each indicated line occurs once.

On the first page the dotted-first highest weight of the source is $(3,3;4,4,4)$. The Ward identity implies that a nonzero $d_1$ on this diagram would have highest weight $(4,4;3,3,3)$, hence transpose $V$. In detail, the reverse shears and even raising operators annihilate the image of a highest vector. Their common highest weights label the covariant Schur summands. The forward shears and even lowerings generate the summand from the highest line. Thus the vanishing of the $V$ obstruction class below implies existence of $O_1$ in the **whole** relative complex.

The projection of the second residual onto $W$ only needs the $V$ part of $O_1$. At the cochain level a $Q_1$ path contracts a vertical triple of flavour slots and inserts a horizontal pair of dotted slots. This follows from the three odd differences and the dotted determinant in [KERNEL.md](KERNEL.md). Starting at $S$ leaves $(5,5,5)$ before insertion. The possible intermediate diagrams are
$$
(7,5,5),\qquad(6,5,5,1),\qquad(5,5,5,2).
$$
The first two cannot reach a diagram whose first row has length four on the next contraction. The classical differential preserves diagrams. We may therefore solve their first equations independently. The direct kernel contracts two triples and inserts both pairs, as computed in [two.py](two.py).

For arbitrary homogeneous corrections, a nonzero $d_1$ into $W$ requires the dotted-first highest weight $(4,4;3,3,3)$ by the same Ward identity, since $W$ has highest weight $(5,5;2,2,2)$. There is only one such covariant diagram, $V$. Equivalently, a contributing singlet must contain $(5,5,5)$ and have first row at most five. Of the remaining possibilities $(5,5,5,1,1)$ has dotted type $(2)$, which has no singlet. This deals also with homogeneous terms whose diagrams do not occur in $Q_1O_0$.

## Classical matrices and the first equation

Denote the multiplicity-space classical matrix at diagram $t$ from $Y$ to $Y+1$ by $D_Y(t)$, with the single colour factor of the bracket transpose extracted as in [KERNEL.md](KERNEL.md). Denote its domain by $C_Y(t)$. In the tables a string lists the sizes of letters of order at least two, with the remaining letters all singles. For example `22223` means four pairs and one triple. The [character check](characters.py) counts each signature independently.

| Diagram | $Y$ | $\dim C_Y$ | Certified rank lower bound for $D_Y$ |
|---|---:|---:|---:|
| $S$ | 12 | 34,070 | 21,437 |
| $S$ | 13 | 44,798 | 23,360 |
| $S$ | 14 | 39,069 | 15,709 |
| $V$ | 11 | 244,320 | 149,060 |
| $V$ | 12 | 296,789 | 147,710 |
| $V$ | 13 | 239,390 | 91,680 |
| $W$ | 10 | 303,806 | 180,719 |
| $W$ | 11 | 347,938 | 167,213 |
| $W$ | 12 | 262,452 | 95,235 |

A unit minor means a square minor with determinant nonzero modulo 251, hence invertible over the local ring of rationals with denominator prime to 251. See [RANKS.md](RANKS.md) for the individual minors, extra columns and exact arithmetic. Nilpotence and the first six rows give

$$
\begin{aligned}
23\,360+15\,709&=39\,069,&
\dim H^{13}(S)&\le44\,798-21\,437-23\,360=1,\\
147\,710+91\,680&=239\,390,&
H^{13}(V)&=0.
\end{aligned}
$$

In fact the subcomplex with only singles and pairs suffices for the displayed representatives. Only pairs can split there. At $S$ the two adjacent pure ranks add to $13\,860+12\,508=26\,368$, the pure dimension at length fourteen. At $V$ they add to $73\,341+67\,694=141\,035$, the pure dimension at length thirteen. Each is exact by nilpotence over either field.

For any matrix $A$ of established rank with a full-rank unit minor on rows $I$ and columns $J$, use the right inverse on its image
$$
b\longmapsto \iota_J(A_{I,J})^{-1} b_I .
$$
Here $b_I$ selects the indicated entries, and $\iota_J$ inserts entries at $J$ with zeros elsewhere. Write this map as $R_A$. Choose the indicated pure minors in [minors.npz](minors.npz). Let $x,v$ be the integer representatives of `source` and `correction` in [witness.npz](witness.npz). With $A$ the pure $D_{13}(S)$, $B$ the pure $D_{12}(V)$ and $U$ the first matrix from $S$ into $V$ of [first_order.py](first_order.py), take

$$
O_0=x-R_AAx,\qquad v_{\mathbb Q}=v-R_B(Bv+UO_0).
$$

All entries refer to the rational lifts of the frames described in [FRAMES.md](FRAMES.md). Both corrections to the integer representatives vanish modulo 251. The argument of $R_B$ is in the image of $B$ by the pure rank equality and $\{Q_0,Q_1\}=0$. The $V$ part of $O_1$ is $\alpha\lambda v_{\mathbb Q}/(2\mu)$ with the native factors in [KERNEL.md](KERNEL.md). For each other first-equation component choose $-R_{Q_0}Q_1O_0$ there, using any maximal rational minor. These components never enter the tested projection. No lifting of an arbitrary modular cycle is assumed.

## The homogeneous corrections

On the entire $V$ space the kernel at length twelve has dimension $296\,789-147\,710=149\,079$. [products.py](products.py) builds 56 columns from the invariant quadratic in two singles by multiplying and translating. They are closed. Modulo the 149,060 exhibited boundary directions they add 19 independent directions, since the middle and pure signatures add seven and twelve. Consequently

$$
\ker D_{12}(V)=\operatorname{im}D_{11}(V)+
\operatorname{span}\{\text{the 56 product columns}\}
$$

over the rationals as well as modulo 251. The equality needs no assertion that all 19 directions survive every other boundary.

A translated quadratic has Taylor types in $(2)$ tensored with an exterior power. The translation derivations anticommute, as follows by appending the two slots in opposite orders. Thus the second row has length at most one. For any two such factors the Littlewood–Richardson inequality bounds the third row of the product by $1+1=2$. But the dotted-first highest weight of a $d_1$ source requires at least one of each flavour, so the third row of the transposed diagram must have length at least three. Hence $Q_1$ on any one factor or pair of factors is $Q_0$-exact. For more factors, group the two active inputs of $Q_1$ by the factors containing them. With the Koszul signs for moving the chosen factors to the front, take the sum of the pair actions times the remaining factors, subtracting the one-factor actions $m-2$ times on a product of $m\ge2$ factors. All spectators are closed. This derivation uses the actual differential order two of $Q_1$. Translations on products distribute by the graded derivation rule, and the Taylor projections stay in the span of those products.

Finally $Q_1$ on a boundary is a boundary by the first anticommutator. Thus the projected lower-image freedom is precisely classical boundaries. This eliminates the full freedom $Q_1\ker Q_0$.

## The characteristic-zero target test

The [saturation proof](RANKS.md#the-target-over-the-rationals) establishes $\operatorname{rank}_{\mathbb Q}D_{11}(W)=167\,213$, equal to its rank modulo 251. In particular it rules out a characteristic-zero boundary hidden by a factor of 251. For $A=D_{11}(W)$ and the integer representative $\ell$ of the first recorded dual, the rational dual is
$$
\ell_{\mathbb Q}=\ell-\ell A R_A .
$$
Take the lexicographically first independent columns modulo 251, then the first independent rows of those columns, in [the frame order](FRAMES.md). Equivalently use any full-rank unit minor. Since $\ell A\equiv0$, the reduction stays $\ell$. The same construction applies to each of the four duals. The rational duals vanish on all lower images by the preceding proof.

After extraction of $\alpha\beta\lambda^2/(4\mu)$ the projected second residual is the second one-interaction matrix applied to $v_{\mathbb Q}$ minus $672/5$ times the three-input matrix applied to $O_0$. The four duals give the column
$$
(-103,-85,-51,-64)^{\mathsf T}\pmod{251}.
$$
The superscript here denotes transpose. Its first entry is nonzero. A different first correction adds a lower image. A different representative $O_0+Q_0X$ allows $O_1+Q_1 X$, changing the residual by $-Q_0 Q_2X$. There is no incoming $d_1$ at zero dotted degrees. Thus $[O_0]$ is nonzero and $\dim H^{13}(S)=1$.

Writing $Z=Q_2O_0+Q_1O_1$ in the **full** complex, nilpotence gives
$$
Q_0 Z=-Q_1(Q_1O_0+Q_0O_1)=0,\qquad
Q_1 Z=-Q_0(Q_3O_0+Q_2O_1).
$$
This proves outgoing first-page closure. The surviving projection is nonzero modulo every incoming first-page image. Both endpoints are nonzero on the second page. For the specified representative, any other first correction has the same $Q_0 Q_1 O_1$ by anticommutation. Its nonzero reduction proves that omitting $Q_2$ cannot even produce a closed residual.

## Rank on the whole Taylor multiplet

The arrow on multiplicities gives **64 lifted components in 54 different weights**, with a single component at $j=36$. This counts one source multiplet. It makes no claim about additional multiplets at the same weights.

Indeed each transposed diagram $S,V,W$ contains the rectangle $(2,2,2)$. In their order let $h=0,1,2$. Write $x_i$ for the flavour weight variables and $z_+,z_-$ for the dotted ones. Their ordinary weight characters are
$$
 (x_1 x_2 x_3)^{4-h}(z_+z_-)^h
 \prod_{\substack{1\le i\le3\\\mathrm{flavours}}}
 (x_i+z_+)(x_i+z_-).
$$
One can verify the formula without assuming a character factorization. Remove a vertical strip for each dotted variable, then a horizontal strip for each flavour. Each strip contributes the corresponding variable to the power of the number removed. The recursion ends with coefficient one at the empty diagram and zero otherwise. [multiplet.py](checks/multiplet.py) compares this recursion with all six binary choices in the product.

The page maps commute in the graded sense with both directions of the odd Taylor shears and with the traceless even action, by the [filtered identity](../n4_d2_20261219/WARD.md). Their shifts on diagonal weights are fixed. Thus the kernel of the second map on the source copy is a Taylor submodule. The first map vanishes there and no first map can land there, since its image in that irreducible would contain the zero-dotted line. The second map is nonzero on that line, hence injective on the irreducible. The target copy is shifted by $(2,2;-2,-2,-2)$. Extracting weights gives

| Physical level | 36 | 37 | 38 | 39 | 40 | 41 | 42 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Distinct source weights | 1 | 6 | 12 | 16 | 12 | 6 | 1 |
| Rank on the source copy | 1 | 6 | 15 | 20 | 15 | 6 | 1 |

Of these weights, 46 have multiplicity one, six have multiplicity two and two have multiplicity three.

## Replay

Use Python 3.13 with `numpy==2.3.2` and `python-flint==0.9.0`, a C++17 compiler, and either Accelerate on macOS or conventional FP32 OpenBLAS with CBLAS headers on Linux. Run from this directory.

~~~sh
VECLIB_MAXIMUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 -B -u verify.py
VECLIB_MAXIMUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 -B -u checks/run.py
~~~

Each command starts in an empty temporary directory. For the first command, `--scratch PATH` selects its parent. The optional `--quick` runs the arithmetic, two quantum implementations and all four transpose checks. It omits the rank proofs. The [receipt](receipt.txt) records the input hashes and outputs.

* [review.py](review.py) uses the same declared cochain coordinates as [native.py](native.py). It reconstructs the operations with full adjoint tensors and permutations of individual tableau slots and checks every coordinate of the first equation and of the two second-order terms.
* [checks/run.py](checks/run.py) compares the native coefficient formula to the strip calculation on 1,932 inputs with exact rational arithmetic in [components.py](checks/components.py). Then [dual.py](checks/dual.py) tests all four duals on all 347,938 columns a second time, using expanded tableaux, explicit split positions and adjoint contractions. Both implementations share the finite-colour and Taylor basis definitions.
* The second command also runs [source11.py](checks/source11.py) for the adjacent classical ranks at the separate length-eleven source and [multiplet.py](checks/multiplet.py) for every weight of the three diagrams.
