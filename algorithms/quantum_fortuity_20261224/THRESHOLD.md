# An exact family of quantum fortuitous directions in three colours

[Rank definition](RANK.md) · [Direct brane coefficient](BRANE.md) · [All brane representatives](THREE.md) · [Higher ranks](SURVIVORS.md) · [Finite checks](threshold.py) · [Execution record](receipt.txt)

## What the projection measures

In $SU(3)$ take the subspace at
$$
 (E;R_1,R_2,R_3;J_L,J_R)=
 (19/2+k;3/2+k,3/2,3/2;5/2,0),\qquad j=24+2k,\qquad k\ge0 .
$$
Discard terms with any dotted index. The remaining leading charge is $(4+k,4,4;0,0)_{7+k}$ in flavour-first order with length as subscript. Take classical cohomology on the result, modulo the classical stable image. This defines a map from the **full quantum fortuitous quotient**. The split $Q_0$ preserves the two dotted counts. Every positive-order differential and every positive-order correction to the marked product raises both counts. Thus a boundary has exact projection and every Laurent combination of marked products has stable projection. This last assertion includes cancellations followed by arbitrarily many divisions.

The dimension of the projected quotient is exactly
$$
 \begin{cases}
 0 & k=0,1,2,\\
 1 & k\ge3 .
 \end{cases}
$$
Its charge conjugation is $(-1)^k$. The full quantum quotient can be bigger. For instance at $k=4$ it also has two dimensions with leading dotted counts $(1,1)$.

Evaluate on a double eigenvalue of $x_1$ and retain just the undifferentiated central scalar $t$ in $\operatorname{diag}(t,t,-2t)$, leaving the simple block unaltered. Read the coefficient of the [two-colour threshold $O_0$](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md). This identifies the projected quotient over all $k$ with
$$
 t^3\,\mathbb C((\hbar))[t]\,O_0,\qquad
 p=\tfrac12\operatorname{Tr}x_1^2\ \mapsto\ 3t^2,\qquad
 q=\tfrac13\operatorname{Tr}x_1^3\ \mapsto\ -2t^3 .
$$
In particular $4p^3-27q^2$ annihilates the projection. It takes **two** generators over the scalar invariant ring, at levels 30 and 32, since quotienting by $(p,q)$ leaves exactly $t^3O_0,t^4O_0$. This is a statement about scalar generation in this projection only.

## Lower bound to all orders

The [level-30 cycle R-007](../../nonperturbative-lift/contributions/dot-r007-exact-input/README.md) gives a nonzero multiple of $t^3 O_0$ with pairing $31104\,i$. In the [level-32 variation](../su3_residue_20261224/SOURCE.md#a-nonzero-residue-at-four-units-of-each-remaining-flavour) the coefficient becomes $2\cdot4-3=5$ times the old one on $t^4 O_0$. Both admit closed completions by the [full differential calculation](../su3_window_20261221/level36/README.md). Multiplication by $p$ supplies every subsequent power, since the traceless scalar square kills $O_0$ on this projection by the odd block basis. Every restricted stable class is a combination of central letters and translated simple traces and has zero such coefficient. Hence the lower bound survives Laurent saturation.

## Two sources of a possible excess

For the upper bound it suffices to calculate the **classical** quotient at zero dots. Put $d=\theta_1=4+k$ in this proof, $Y=d+3$ and $h=Y-d$. The two other flavour counts are four each. The [signed polynomial census](../su3_window_20261221/level36/data/su3-36.csv.gz) covers $4\le d\le10$ and already gives the stated dimensions. Take $d\ge11$.

Use the [three-colour comparison](../su3_collision_20261224/POLYNOMIAL.md) over $A=\mathbb C[p,q]$. Write $G$ for the full classical invariant complex, $L$ for its restriction to the simple block and centre, $H$ for the diagonal polynomial algebra, $\delta$ for restriction to the diagonal, $W=S_3$ for the permutation group and $W'=S_2$ for the transposition in that block. The comparison cone $F$ is equivalent to $G$ off the origin $(p,q)=0$.

First, $H^3(G)\to H^3(F)$ is injective in these degrees. The kernel of restriction to the punctured base is a quotient of the first cohomology of the termwise Laurent quotient by the two single opens. Its column one after constant cancellations has shifts at most $15$. Indeed the [nilpotent-fibre calculation](../su3_residue_20261224/SOURCE.md#column-two-at-the-origin) at $b=4$ bounds columns zero and one before the Lie duals by $16,13$. The total bound for one is $\max(16-1,13)=15$. In that column there is no incoming arrow in the [other order](../su3_lower_20261224/ORIGIN.md#computing-lie-algebra-cohomology-first). The negative powers of both $p,q$ subtract at least five. Thus the kernel vanishes above $d=10$. This use of the open comparison only requires injectivity of $G$ into its own open cohomology.

Second, the preceding diagonal quotient
$$
 (H^{W'})^2\big/\big((H^W)^2+\delta H^2(L)\big)
$$
vanishes for $d\ge9$. The superscripts $2,3$ refer to $h$. We also need the identical spanning statement in degree three for $d\ge6$. Here are the finite tests for both statements.

| $h$ | $d$ | Species lists | Remaining rows | Cyclic columns | Rational rank |
|---:|---:|---:|---:|---:|---:|
| 2 | 9 | 12 | 103 | 194 | 103 |
| 2 | 10 | 12 | 103 | 227 | 103 |
| 3 | 6 | 13 | 92 | 175 | 92 |
| 3 | 7 | 13 | 92 | 216 | 92 |

[threshold.py](threshold.py) enumerates the multisets of letters other than $x_1$. Two copies of an exterior letter give the determinant and a third vanishes. On the two directions $t,a$ of the diagonal entries $t+a,t-a,-2t$, use the [quadratic pairs and triangular order](../su3_lower_20261224/WALLS.md#leading-diagonal-products). For $m$ traceless slots with $l$ disjoint permitted pairs it leaves exponents of $a$ strictly below $m-2l$ with the required parity. At each listed base degree the largest such exponent fits in the available scalar degree, checked list by list. [Both Weyl matrices](../su3_lower_20261224/walls.py) are rebuilt, once in three-cycle eigenvectors modulo $1000003$ and once in the original coordinates with rational rank. For a fixed list the missing exponents are unchanged after adding two to the degree. Multiplication by $p=3t^2+a^2$ acts triangularly on them with diagonal three and preserves both available spans. This gives the two assertions in all higher degrees.

The exact sequence of $F$ now injects $H^3(G)$ into the block classes whose diagonal is $W$ invariant. For odd simple length the [block basis](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md) leaves only $t^k O_0$. Every excitation, graviton or second or third translation exceeds a residual charge. The first translation would decrease $h$ by one, and extra first scalar letters cannot restore it. For even simple length the [diagonal map is injective](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/chart.md). It remains to show that every compatible diagonal is stable.

## Exhausting the even block by products

In degree $h=3$ write $U_d$ for the intersection of $H^W$ and $\delta H^3(L)$ inside $H^{W'}$ at first degree $d$. The preceding spanning calculation gives
$$
 \dim U_d=\dim(H^W)^3_d-\operatorname{codim}_{(H^{W'})^3_d}\delta H^3(L)_d,\qquad d\ge6 .
$$
The codimension is $78$. In the [leading block chart](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/chart.md#leading-cartan-monomials) omit each even-length traceless monomial with fewer scalars than the total number of fermions and field strengths. Also omit one of the three diagonal scalar–fermion pairings when it is the whole traceless word. The central letters are free. With the central first scalar suppressed, these omitted words have minimum first degrees $2,3,4,5$ with counts $10,40,24,4$. The exponent of the traceless first scalar in the inequality case is at most two, since there are at most four fermions and field strengths together on that line and the length is even. Restoring the central first scalar gives the stated codimension.

The three traces on all diagonal words, in order of the identity, transposition and three-cycle, are
$$
 264d-544,\quad 0,\quad c_d,\qquad (c_0,c_1,c_2)=(5,-4,-1),\quad c_{d+3}=c_d .
$$
Here the $c_i$ denote the periodic sequence. On a fixed species list the first scalar has symmetric degree $d+3-n$ for $n$ remaining letters. It contributes the three traces $d+4-n$, the indicator that $d+3-n$ is even, and the periodic sequence $(1,-1,0)$ in that degree. This proves the formula from the first six checks. The dimensions for $d=6,\ldots,14$ are
$$
 \dim U_d=(264d-544+2c_d)/6-78
 =97,\ 138,\ 183,\ 229,\ 270,\ 315,\ 361,\ 402,\ 447
$$
in the indicated order. The first five are attained by the [three-colour Cartan minors](../su3_window_20261221/level36/data/su3-36-cartan.jsonl.gz), summed with interlacing weight multiplicities.

For $d\ge11$ the dimension formula obeys
$$
 \dim U_d=\dim U_{d-2}+\dim U_{d-3}-\dim U_{d-5},\qquad
 pU_{d-2}\cap qU_{d-3}=pqU_{d-5}.
$$
For the second identity both ambient submodules are free over $A$. For $H^W$ this follows from the diagonal coinvariant decomposition. For the block image, first use the traceless scalar square $s=a^2$. The traceless diagonal image is a finite torsion-free graded module over $\mathbb C[s]$, hence free. The independent centre adjoins $t$ and the remaining central letters. At fixed residual counts and $h$ this is a finite direct sum over assignments to the centre. Finally $\mathbb C[t,s]$ is free over $A$ with basis $1,t,t^2$. A common value $pu=qv$ therefore yields $u=qw,v=pw$ in each submodule, with the same $w$ by injection into the ambient polynomials.

Consequently $pU_{d-2}+qU_{d-3}=U_d$. Induction from the five minors gives all compatible diagonal words by stable products. This exhausts the even block. Together with the odd line and its two completed inputs this gives the exact projected quotient, including both signs and all allowed incoming states.
