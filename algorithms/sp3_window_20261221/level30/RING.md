# Which classical generators remain outside the quantum product span?

[Overview](README.md) · [Classical dimensions](RANKS.md) · [Comparison through 29](../../so7_sp3_29_20261221/RING.md) · [All shifts](data/orders.csv)

Take the marked polynomial algebra on polarized even defining traces and their translated hooks in the [ordered relative complex](../../so7_sp3_window_20261221/MOMENTS.md). We use its cohomological product, the current identities and the [quartic action](../../so7_sp3_29_20261221/RING.md#why-the-quartic-current-preserves-constant-relations). Work in the regular cohomology over $\mathbb Q[[\hbar]]$, where $\hbar$ is the loop parameter. All state differentials vanish in this window. Reduction gives the full classical cohomology. The valuation of a marked relation is the first nonzero order of its value.

For a transposed Taylor type $t$ and letter number $Y$, the order-$r$ coefficient after the previous coefficients vanish can only reach
$$
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y-r},
\qquad t_3\ge r+2 .
$$
The [enumeration](marked.py) uses the entire target in every case, including targets already in the leading image. There are 41 tests on 36 inputs with nonzero diagonal kernel. Every other kernel is constant since its leading rank equals its diagonal rank and no positive destination is available.

## Simple zeros from earlier products

At length ten the first coefficient on $FCC$ generates $EBBB_9$ by [the explicit evaluation](../../so7_sp3_window_20261221/SATURATION.md#the-four-simple-zero-rows). Translating the relation gives one copy at each admissible vertical extension. These give the ten inputs
$$
FCC,\ FCCA,\ FDC,\ GCC,\ FCCAA,\ FDCA,\ FDD,\ GCCA,\ GDC,\ GDD .
$$
At level 30 they give $1\,935-225=1\,710$ components.

At length twelve the earlier four inputs $FDCA,GCCA,GDC,HCC$ still give one each. Multiplying a relation by a quadratic hook multiplies its first coefficient by the classical hook. By [joint deletion](RANKS.md#restriction-and-products) this gives the following new full odd targets, in Taylor multiplicities.

| Input | Target | Rank |
|---|---|---:|
| $FED$ | $EDCB$ | 1 |
| $GDD$ | $FCCB$ | 2 |
| $GEC$ | $FDBB$ | 2 |
| $HDC$ | $GCBB$ | 3 |
| $ICC$ | $HBBB$ | 1 |

## From an identity cycle to a first coefficient

Write $Q_i$ for the order-$i$ supercharge, $C$ for the universal trace complex and $I$ for its specialization ideal. For a marked polynomial $P$ with leading representative $P_0=A_0+Q_0 K$, where $A_0$ is a cycle of $I$, one has
$$
Q_0(P_1-Q_1K)=-Q_1 A_0 .
$$
This is the connecting class of its first finite coefficient. The target connecting map at length eleven is injective because $H^{11}(C)=0$. Conversely $H^{12}(C)$ is spanned by the marked inputs. A class of $H^{12}(I)$ mapping to zero in $H^{12}(C)$ is itself the connecting image of a finite class of length eleven. Its $Q_1$ class vanishes by naturality up to sign and the zero finite first differential. This last check is necessary at $EDCB$ and $FCCB$, where the finite length-eleven dimensions at the **source** are one and two.

The [full two-pair calculation](relations.py) gives the following minors on the kernel of the source $Q_0$ modulo the image of the target $Q_0$. At each prime the full anticommutator vanishes. The two targets have dimension one.

| Input | Target | Kernel | Cokernel | Minor at 251 | Minor at 239 |
|---|---|---:|---:|---:|---:|
| $EDCB_{12}$ | $DCBBB_{11}$ | 18,339 | 420 | $-110$ | $-104$ |
| $FCCB_{12}$ | $EBBBB_{11}$ | 12,318 | 198 | $-123$ | $113$ |

The targets are products with $CBBBB_9$, which is itself outside the marked span. Both products belong to that span after one division.

## The three-pair test

At $FFC_{12}$ the homomorphism $H^{12}(I)\to H^{12}(C)$ has rank 45. There are 85 universal classes and 40 finite ones. At $EEBB_{11}$ a single new copy survives modulo products and translations. The [signed contraction](third.patch) adds the excess-three packets of three pairs, a triple and a pair, and one four-slot letter. For $Q_0$ keep all of them. For $Q_1$ it suffices to find a first minor on the three-pair columns.

| Map on $I$ | Source | Target | Rank |
|---|---:|---:|---:|
| $Q_0$ on $FFC_{12}$ | 14,584 | 14,157 | 8,492 |
| $Q_0$ on $FFC_{13}$ | 14,157 | 7,042 | 5,665 |
| $Q_0$ on $EEBB_{11}$ | 12,725 | 12,508 | 7,527 |
| $Q_0$ on $EEBB_{12}$ | 12,508 | 6,132 | 4,945 |

The two squares vanish. On the 11,833 three-pair columns the [calculation](remainder.cpp) verifies $Q_0Q_1+Q_1Q_0=0$. It finds a kernel of size 4,224 in each residue field. The full target cokernel has dimension $12\,508-7\,527=4\,981$. At zero-based row 1,724 and column 1,872 the first remainder is $-11$ at 251 and $116$ at 239. Hence the rational rank is one.

For the lift of this minor extend the tested modular cycle by zeros. The **full** source matrix has certified rank 8,492 over the rationals and modulo the prime. A unit minor solves for the pivot slots with arbitrary lifts of the other coordinates. The extra packet coordinates of the lifted cycle can be nonzero multiples of the prime. They do not affect the tested residue. The same unit-minor argument lifts the annihilator of the full target image. This proof needs no rational rank claim about the restricted kernel.

## Excluding further coefficients

Use [two evaluations](planes.py) of identical recipes. Six planes reach the universal dimensions at every input used, and three reach the [diagonal ranks](data/cartan.txt). Propagate constant relations by the [two Taylor operations and quartic current](../../so7_sp3_29_20261221/RING.md#common-columns). At each step the pivot columns at six planes give the universal coordinates. At three planes require the rank of the same columns to be the entire diagonal rank. Products and current actions on earlier constant relations are again constant. A nonzero minor in these propagated columns lifts because earlier kernels are solved on minors of their proved ranks.

The [span check](span.py) compares this lower bound on constant relations with the input dimension minus the leading rank and the simple rank. At the three new direct tests it gives
$$
69-13-1=55,\qquad 77-19-1=57,\qquad 85-40-1=44.
$$
It gives equality at all 36 inputs in both fields. For example $GDD_{12}$ has two first directions and a possible second destination of dimension 15 at $EBBBB_{10}$. The 49 propagated relations exhaust $103-52-2=49$, so even the second component into that earlier image is absent on the first kernel.

Choose leading columns and add the simple columns divided once. Their reductions are independent at each physical charge. Their total number plus the dimension of the constant kernel equals the input dimension. Consequently they span the saturation of the marked image, meaning the intersection of the regular lattice with the Laurent span. The regular quotient has free rank 870 and 5,963 summands $\mathbb Q[[\hbar]]/(\hbar)$. At level 30 the 549 missing directions are
$$
\begin{aligned}
Y=9:\quad &45+36+45+90+1+8=225
&& (CBBBB,CBBBBA,CCBBB,DBBBB,CCCBB,DCBBB),\\
Y=10:\quad &270+24+30=324
&& (ECCAA,EDCAA,FCCAA).
\end{aligned}
$$

## Allowing arbitrary positive factors

The saturated marked subalgebra is closed under the regular current derivations. The regular quotient by it is free and is a module over that subalgebra. Its lowest level is 26, at $CBBBB_9$. A positive factor has level at least four. Through 30, the only possible action of positive level on the quotient is therefore multiplication of this copy by the quadratic $B_2$. The two leading outputs $DCBBB_{11},EBBBB_{11}$ already lie in the reduction of the saturation. Their dimensions $8+10=18$ exhaust the tensor product of three and six components at this level.

For a first nonzero positive coefficient of that module action the derivation identity gives classical Taylor equivariance. All lower action coefficients vanish in the quotient, so the corrections to the derivations drop out. This argument may be applied before taking the level slice. In the horizontal two-strip product with $CBBBB$ every third row has length at most two by interlacing. No positive shift can start. Thus multiplication by unmarked factors adds no further Laurent direction through 30. This last comparison includes the unit and the protected single traces on both sides.
