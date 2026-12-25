# A two-graviton second differential in $SU(3)$

[Prospective test](TEST.md) · [Polynomial extension](POLYNOMIAL.md) · [All lower images](WALLS.md) · [Dual verification](REVIEW.md) · [Receipt](receipt.txt)

In the ordered relative complex of undeformed four-dimensional $\mathcal N=4$ Yang–Mills theory, take any integer $k\ge24$. The three flavour counts come first, followed by the two dotted orders. The subscript is the number $Y$ of letters. On the **full weight spaces**, including both charge conjugations, the induced map is
$$
\boxed{
 (10+k,8,8;0,0)_{13+k}
 \xrightarrow{\ d_2\ }
 (8+k,6,6;2,2)_{12+k},\qquad
 j=52+2k,\qquad \operatorname{rank}d_2=1 .
}
$$
The level is $j=2(E+J_L)$ for energy $E$ and left spin component $J_L$. At $k=24$ the source has the following dimensions on $E_1=H(Q_0)$, $E_2=H(E_1,d_1)$ and $E_3=H(E_2,d_2)$. Here $Q_0$ is the classical split and $d_1,d_2$ are the first and second induced differentials.

| Charge conjugation | $E_1$ | Outgoing first rank | $E_2$ | Outgoing second rank | $E_3$ |
|---|---:|---:|---:|---:|---:|
| $+1$ | 125 | 34 | 91 | 1 | 90 |
| $-1$ | 2,619 | 0 | 2,619 | 0 | 2,619 |
| Both | 2,744 | 34 | 2,710 | 1 | 2,709 |

Positive-order incoming maps to these sources are absent. The bound gives level **100** as an explicit example. It leaves the minimum open. The source is a product. The calculation establishes neither a new primitive generator nor an untwisted energy coefficient.

## The idea

Use the [published level-52 block calculation](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) and the [ordered divided jets](../n4_d2_20261219/WARD.md) with fundamental trace pairing. Assume the [formal supercharge and marked product identities](../su3_window_20261221/RANKS.md#formal-differentials). On the first two colours keep the traceless block and set the scalar on the commuting line to $t\,\operatorname{diag}(1,1,-2)$. The other central letters are free. The block restriction $\rho$ commutes with the classical split. At higher orders use the [filtered chain map with this leading term](../centralizer_20261222/RANK.md). Plain substitution on individual higher kernels need not commute.

The fundamental three-colour graviton also creates central excitations. To select its traceless part, take two odd translations of the discriminant of the first scalar $\Phi=x_1$. Write $p=\operatorname{Tr}\Phi^2/2$ and $q=\operatorname{Tr}\Phi^3/3$. The exterior translation $L_i$ appends index $i$ with the sign of sorting, or gives zero on a repeat. Set
$$
 D=L_3L_2(4p^3-27q^2).
$$
This class has charges $(6,1,1;0,0)_6$ and level 16. It admits a closed completion by translation of the marked scalar polynomial.

Here $O_1$ denotes the [first excited two-colour primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary). It has charges $(6,6,6;0,0)_9$. Choose the three-colour polynomial $V$ of charges $(k-2,6,6;0,0)_{k+1}$ satisfying
$$
 Q_0 V=0,\qquad \rho[V]=t^{k-8}[O_1] .
$$
Such a class exists by the [polynomial comparison](POLYNOMIAL.md#returning-to-the-origin). The block has odd length nine and zero Cartan restriction. This supplies the required Weyl compatibility. A rational representative selection is given below.

For the traceless part $\phi'$ of $\Phi$ in the block put $s=\operatorname{tr}(\phi')^2/2$. Then
$$
\begin{aligned}
 \rho(4p^3-27q^2)&=4s(9t^2-s)^2,\\
 L_3L_2s&=\operatorname{tr}(x_1 x_{123}+x_{13}x_{12})=(w_2)^1,\\
 \rho D&=324t^4(w_2)^1\pmod{(s,L_2s,L_3s)} .
\end{aligned}
$$
The middle line uses only traceless block letters. All other terms in $\rho D$ have a factor of $s,L_2s$ or $L_3s$. Multiplication of $O_1$ by any of these gives a class of length eleven and total flavour count 20 or 21. In the [complete block basis](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md) at this length the count is $20+2m+\text{number of translations}$ for excitation $m$. Thus only the completed threshold $m=0$ occurs. The other factors in the remainder are central or translated scalar traces, so these remainders stay protected under further multiplication.

The resulting three-colour sequence is
$$
\begin{array}{c|c|c|c}
 \text{source} & j & \text{block term modulo completed classes} & d_1\\ \hline
 V & 20+2k & t^{k-8}O_1 & \ne0\\
 D V & 36+2k & 324t^{k-4}(w_2)^1O_1 & \ne0\\
 D^2V & 52+2k & 324^2t^k((w_2)^1)^2O_1 & 0
\end{array}
$$
The first two nonvanishings follow by restriction and the [first block differential](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md). For the last zero one needs injectivity on the **first image** in three colours. This is proved for these polynomial weights in [WALLS.md](WALLS.md#injectivity-on-the-second-target). Denote the last source by $U=D^2V$. The coefficient of $t^k$ with no other central letter in $\rho[U]$ is precisely $324^2[((w_2)^1)^2O_1]$. Differentiating $t$ creates a different letter and every higher power of $s$ in the discriminant has fewer powers of $t$.

## Full source and both incident first maps

Charge conjugation $C$ acts by minus transpose. It is inner on the simple two-colour factor and gives a minus sign on every central letter. In length $Y=13+k$, the simple odd lengths therefore have $C=(-1)^k$. Each such class vanishes on diagonal substitution by the simple Weyl reflection. By [polynomial extension and injectivity](WALLS.md), restriction identifies this entire sign with the odd block classes including the allowed central monomials.

For excitation $m$, take graviton multiplicities $r_1,r_2,r_3$ with total $r$ and translation indicators $u_i\in\{0,1\}$. The block length is $7+2m+2r$ and its $i$th charge is $4+2m+r+r_i+u_i$. Fill the remaining charges and length with the central letters $t,x_2,x_3,x_{23},x_{12},x_{13},x_{123}$. Each two-index central exponent is zero or one. These formulas give the full count by [enumeration and a separate product series](counts.py).

| $m$ | $r=0$ | $r=1$ | $r=2$ | $r=3$ | $r=4$ |
|---|---:|---:|---:|---:|---:|
| 0 | 20 | 28 | 27 | 14 | 1 |
| 1 | 19 | 14 | **1** | 0 | 0 |
| 2 | 1 | 0 | 0 | 0 | 0 |

The positive fans have connected colour and act only on the simple factor. Use the central monomial as a spectator in each column. The block first map is injective on the combined $m>0,\ r\le1$ span and zero elsewhere. The restricted images determine the actual map uniquely since the full first target injects. Its rank is $19+14+1=34$. All 90 threshold restrictions have closed completions in the block. Among positive excitations with $r\ge2$, the two charges eight force $m=1,r_1=2,r_2=r_3=0,u_2=u_3=0$. The remaining length and first charge force $u_1=0$ and the sole spectator $t^k$.

The opposite sign has even simple length. All these block classes are completed products by the [even spectrum](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md#quantum-consequences). Their first maps vanish by the same injection. For either sign an incoming first map would require dotted orders $(-1,-1)$. On the second page both the even classes and the 90 threshold classes have zero image by [injectivity after quotienting every first image](WALLS.md#injectivity-on-the-second-target). This gives an upper bound of one on the complete second rank. The [source dimension and independent indices](DIMENSIONS.md) include the opposite sign at each $k$.

## Representatives and correction freedom

Here is one finite rational specification, requiring no choice of basis in a formal completion. In each charge space order the jet species by dotted orders and then by the binary flavour mask in order $1,2,3$ with index one the low bit. Use matrix entries in row order with the last diagonal entry eliminated by tracelessness. Order exponent vectors lexicographically, putting odd factors in the indicated slot order. Restrict to the common kernel of infinitesimal conjugation by the off-diagonal matrix units. Use reduced row echelon equations and free coordinates in order for every kernel basis. These are actual colour polynomials, so trace identities impose no additional quotient.

For $V$ solve $Q_0V=0$ and $\rho V-Q'_0 H=t^{k-8}O_1$ in the undotted block, with primed operations on the block. Use the preceding block length for $H$. Take $V$ coordinates first and set free coordinates of the combined reduced system to zero. Project $V$ to $C=(-1)^k$ by the ordinary sign projector, preserving the required class. The polynomial comparison proves consistency. Equivalently use any solution with that sign. This specifies a representative by linear equations without expanding its large coefficient vector.

For $U$ the first image has charges $(k+9,7,7;1,1)_{k+13}$ and the correction has the same charges at length $k+12$. On the full split from that correction space choose the first independent columns, then the first independent rows on those columns. Let $S$ restrict to these rows, invert the resulting square and insert on the chosen columns with all other entries zero. Use the zero section for an empty minor. Since $d_1[U]=0$, $Q_0S Q_1U=Q_1U$. Every solution is
$$
 X=-S Q_1U+Z,\qquad Q_0 Z=0 .
$$
There is no symmetry cut on $Z$. For the second image let
$$
 F=Q_2U+Q_1X,\qquad
 Q_0 F=-Q_1^2U-Q_1Q_0X=0,\qquad
 Q_1F=-Q_0(Q_3U+Q_2 X).
$$
The last equality uses the [ordered identities through order three](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map). Changing $U$ by $Q_0H$ changes $X$ by $Q_1H$ up to a cycle, hence changes $F$ by $-Q_0Q_2 H$ up to a first image.

## A nonzero second image

Apply block restriction, retain only $t^k$ with no other central letter, and cycle flavour one to three. On pages this sends $[U]$ to $324^2[((w_2)^3)^2O_1]$. The [two-colour theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) detects the second differential on this class. Naturality proves that the target contains a nonzero class after the full quotient and saturates the rank bound.

Independently, the [pulled coefficient functional](REVIEW.md#two-equations-in-three-colours) on the three-colour target annihilates every classical boundary and every $Q_1Z$ with $Q_0Z=0$. In the repository's divided jets and trace units it gives
$$
 \boxed{\Lambda(Q_2 U)=0,\qquad
 \Lambda(Q_1 X)=8\cdot324^2\cdot247726080=208042343792640.}
$$
This separates the two terms for the stated representatives. The first equality uses the derivative support of this functional. It does not imply $Q_2U=0$, or that $Q_1 X$ alone defines a class. The nonzero second differential also excludes $U$ from protected products.

## Replay

Use Python 3.11 or later with `python-flint` and assertions enabled. From the repository root run

~~~sh
python3 -B algorithms/su3_collision_20261224/check.py
~~~

[Checks and external inputs](REVIEW.md) · [Output and file digests](receipt.txt) · [Previous zero at level 38](../su_higher_20261223/README.md)
