# A three-colour two-loop lift at level 72

[Classical extension](SOURCE.md) · [First image](FIRST.md) · [Exact diagonal test](DIAGONAL.md) · [Page ranks](RANK.md) · [Registered question](TEST.md)

In the ordered relative complex of undeformed four-dimensional $\mathcal N=4$ $SU(3)$ Yang–Mills, the following second differential has **rank one in charge conjugation $C=+1$**:
$$
 (20,8,8;0,0)_{23}\ \xrightarrow{\ d_2\ }\ (18,6,6;2,2)_{22},
 \qquad j=72.
$$
The three flavour counts come first, the two dotted orders next and the length $Y$ is the subscript. The level $j$ is twice the sum of all five counts plus the two dotted orders. The [formal supercharge and marked product hypotheses](../su3_window_20261221/RANKS.md#formal-differentials) are unchanged.

The source restricts to $t^{10}w^2 O_1$ in classical cohomology. Here $t$ multiplies $\operatorname{diag}(1,1,-2)$ in the first scalar, $w=(w_2)^1$ is the simple-block graviton and $O_1$ is the [first excited primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary). The simple part is the [level-52 two-graviton class](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) with permuted flavours. All ten additional letters are ordinary scalar spectators in this restriction.

## Three pages

For every $k\ge10$ replace $20,23$ by $10+k,13+k$ and use the sign $C=(-1)^k$ of minus transpose. In that entire sign sector the [source dimensions](RANK.md) are
$$
 \dim E_1=125,\quad
 \operatorname{rank}d_1=34,\quad
 \dim E_2=91,\quad
 \operatorname{rank}d_2=1,\quad
 \dim E_3=90 .
$$
The pages are classical cohomology, cohomology after the first differential, and cohomology after the second. The 90 threshold directions follow from the two three-colour inputs at levels 30 and 32. At $k\ge17$ the [earlier proof](../su3_lower_20261224/README.md) already gives the same second rank including both signs.

For the unit block coefficient and any first correction $X$ with $Q_0X=-Q_1 U$, the [transported detector](../su3_collision_20261224/REVIEW.md#two-equations-in-three-colours) in fundamental trace gives
$$
 \Lambda Q_2U=0,\qquad
 \Lambda Q_1X=1981808640 .
$$
It annihilates the entire ambiguity of the second equation. The first equality concerns one functional. It does not imply that the direct contribution is absent.

## Every positive excitation

With $m\ge1$ the excitation, put $b=6+2m$. The class with restriction $t^k w^2 O_m$ exists and lifts at second order for every $k\ge 2b-6$. It gives
$$
 (k+b+2,b,b;0,0)_{k+b+5}
 \ \xrightarrow{\ d_2\ }\
 (k+b,b-2,b-2;2,2)_{k+b+4},\qquad
 j=40+12m+2k .
$$
The first levels of this construction are $72,92,112,\ldots$ for successive $m$. At equality the [one-dimensional obstruction at the scalar origin](SOURCE.md) is removed by the preceding diagonal class, leaving the required block class unchanged. The [Taylor descendant calculation](FIRST.md) excludes the remaining first image. Above equality use [the previous extension](../collision_multiplets_20261224/ORIGIN.md). In every case the [published second image](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) detects the class after all first images have been divided out.

The [flavour and translation proof](../collision_multiplets_20261224/FLAVOUR.md) therefore starts at spectator degree $10$ for $m=1$. It gives the following lower bounds on independent second images across the undotted source weights and lengths.

| $j$ | Without odd translations | Including all odd translations |
|---:|---:|---:|
| 72 | 91 | 91 |
| 74 | 105 | 378 |
| 76 | 546 | 1134 |
| 78 | 630 | 2674 |

At $j=72$ one of the 91 weights is the fully balanced $(12,12,12;0,0)_{23}$. At $j=76$ there are at least **six** images at
$(13,13,12;0,0)_{25}\to(11,11,10;2,2)_{24}$.
The normalized binomial matrix from the [six graviton flavours](../collision_multiplets_20261224/FLAVOUR.md#independent-spectator-flavours) has determinant 7986. Multiplying by [the dotted singlet](../collision_multiplets_20261224/JETS.md#a-small-right-spin-singlet) gives
$$
 (20,10,10;1,1)_{27}\ \xrightarrow{\ d_2\ }\ (18,8,8;3,3)_{26},
 \qquad j=86 ,
$$
even after quotienting by both total derivatives.

## A product requiring the direct term at level 80

For the same $m$ take $k=2b-2$. Apply [the source lemma](SOURCE.md) with residual counts $b-2,b-2$ to obtain a classical cycle $V$ with
$$
 \rho[V]=t^{k-6}O_m,\qquad
 \theta_1=(k-6)+(b-2)=3(b-2)-4 .
$$
For the first scalar $\Phi$ write $p=\operatorname{Tr}\Phi^2/2,\ q=\operatorname{Tr}\Phi^3/3$. Use the [length-five dressing](../su3_lower_20261224/DIRECT.md#a-smaller-dressing)
$$
 D_5=pL_3L_2q-\tfrac32qL_3L_2p-\tfrac12(L_3p)(L_2q),\qquad U=D_5^2 V .
$$
Here $L_i$ appends flavour $i$ as an odd translation. The [product proof](../collision_multiplets_20261224/PRODUCT.md) needs only the extension of $V$ and the first-image injection at $k\ge2b-5$, which still holds. The coefficient of $t^k$ with no other central letters is $81w^2O_m$. At $m=1$ one obtains

| Source | $j$ | Counts and length | First nonzero differential |
|---|---:|---|---|
| $V$ | 52 | $(14,6,6;0,0)_{17}$ | $d_1$ |
| $D_5V$ | 66 | $(19,7,7;0,0)_{22}$ | $d_1$ |
| $D_5^2 V$ | 80 | $(24,8,8;0,0)_{27}$ | $d_2$ |

The second target in the last row is $(22,6,6;2,2)_{26}$. The [isolated two-jet calculation](../su3_lower_20261224/DIRECT.md#an-isolated-component) gives, for every such $V$ and every first correction $X$,
$$
 Q_0Q_2U=-Q_1^2U\ne0,\qquad
 Q_0(Q_2U+Q_1X)=0,\qquad
 \Lambda Q_1X=160526499840 .
$$
Thus $Q_2$ is required for closure on these product representatives. The same construction works at $80+20(m-1)$ with the [excitation-dependent detector](../collision_multiplets_20261224/PRODUCT.md#direct-contribution-and-numerical-detector). The dotted singlet on this product gives a further example at level 94 by [the spectator calculation](../collision_multiplets_20261224/JETS.md#the-direct-term-with-spectators).

The counts measure independent page images. Primitivity, the minimum possible level and a physical anomalous dimension are separate questions.

## Replay

Use Python 3.11 or later, NumPy and python-flint, with assertions enabled. From the repository root run

~~~sh
python3 -B algorithms/su3_residue_20261224/check.py
~~~

The [source checks](source.py) read the existing three-colour census and saved level-30 pairing. The [modular rank calculation](diagonal.py) and [independent integer rotation and determinant checks](verify.py) certify the finite diagonal step. The [threshold and flavour counts](threshold.py) use the existing block character and the two lower three-colour inputs. The run also repeats the two direct cubic routes and the two base lengths for graph interpolation. Earlier block inputs remain pinned in [the previous manifest](../su3_collision_20261224/inputs.sha256).
