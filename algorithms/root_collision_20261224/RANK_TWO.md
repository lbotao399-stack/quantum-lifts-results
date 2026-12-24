# Two images in the same weight pair

[Results](README.md) · [Degree calculation](DEGREES.md) · [Diagonal tests](dihedral.py) · [Odd degrees](ODD.md)

Let $m$ be the Coxeter number, four for $SO(5)$ and $Sp(2)$, six for $G_2$. Keep the [complete weight pair](README.md) with $j=52+2k$. Here is the result for even $k$.

| Group | First positive example here | Two independent images | Exact full rank two |
|---|---:|---|---|
| $SO(5),Sp(2)$ | $j=92$ | $k\ge20$ even | $k\ge24$ even |
| $G_2$ | $j=124$ | $k\ge36$ even | $k\ge40$ even |

The classical source has dimension 250, with 125 classes from each wall type. The first rank is 68, leaving 182 classes. The exact second rank leaves 180 classes at that page. There are no positive-order inputs into these undotted sources. The [smaller $G_2$ example](../g2_d2_20261219/README.md) is in a different weight pair.

## Two branches at the origin

Use the first scalar invariant ring $A$ with degrees $2,m$. The Weyl group $W$ is dihedral of order $2m$, acting on the Cartan plane. Choose one short and one long simple root as orbit representatives. For each such $\alpha$ take the [rank-one Levi complex](TRANSFER.md#the-whole-detected-module) $L_\alpha$ and the diagonal polynomial algebra $H$ of all Cartan letters. Write $N_\alpha$ for the stabilizer of the root hyperplane. It has order four and contains $-1$. On Levi invariants its reflection in the wall acts trivially, and the other generator changes sign on every central letter. Every automorphism on the simple factor is inner.

Compare the original polynomial complex $G$ with
$$
 F^h=(H^W)^h\oplus
 \bigoplus_{\substack{\alpha\\\mathrm{two\ wall\ types}}}
 \left((L_\alpha^{N_\alpha})^h\oplus (H^{N_\alpha})^{h-1}\right),
 \qquad d(b,l_\alpha,c_\alpha)=(0,Q_0l_\alpha,\delta l_\alpha-b),
$$
with $\delta$ the diagonal restriction. The map sends a cochain to its diagonal, both restrictions and zero in the last slots. The same symbol $Q_0$ denotes the classical split in the indicated factor. Use cochain degree $h=Y-\theta_1$.

This comparison is a quasi-isomorphism off the origin of $A$. At a regular orbit all the rank-one complexes map isomorphically on cohomology to their diagonal branches. At a nonzero wall there is just one singular branch after completing at the orbit. Namely the finite Cartan quotient by the wall reflection splits into points labelled by the choices modulo that reflection. Only the choices placing the scalar on that wall have singular simple block. They form one orbit of the normalizer modulo the reflection. This action on those choices is free at a nonzero point of the wall. On their invariant summand both $G\to L_\alpha^{N_\alpha}$ on cohomology and $H^W\to H^{N_\alpha}$ are isomorphisms to that completed branch by [restriction to the centralizer](SLICE.md#page-maps-and-fibres). On every other branch $L_\alpha\to H$ is a quasi-isomorphism since the simple scalar is regular. Cancel the corresponding pairs in $F$. This argument retains the nonsemisimple characteristic fibres.

On the whole polynomial base the cone sequence gives a surjection from $H^h(F)$ onto the block classes with a common $W$-invariant diagonal. Its kernel is the quotient of the preceding two diagonal spaces by the common $W$ term and by the two classical Levi images. The [degree test](DEGREES.md) supplies the needed injections or surjections for $G\to F$. The next calculation controls the diagonal quotient itself.

## Simultaneous interpolation on the two orbits

At even $k$, source and first image both have odd length $Y=k+13$. The only choices one degree earlier have $Y=k+12$. In the notation of [the diagonal construction](../su3_lower_20261224/WALLS.md), $u,h$ there equal $(0,2)$ before the source and $(1,3)$ before the first image. We show that every pair of $N_\alpha$-invariant polynomials is a common $W$ polynomial plus restrictions of completed block products in these weights for every even $Y\ge8m$.

All leading product rules used in the three-colour construction apply unchanged in the simple factor. Pairing two traceless letters removes two required scalar powers. The central degree is even since total length and simple length are even. Thus every correcting product is normalizer invariant or can be averaged without changing its leading data. Order by the number of nonscalar slots and the two singleton counts as in that proof. Only the original three pair rules are needed.

Use orthonormal frames in the real Cartan plane, related by the rotation through $\pi/m$ taking the first wall to a neighbouring wall of the other type. The reflection acts by negating the traceless coordinate. Diagonalize rotations over $\mathbb C$ by the sum and difference of the central coordinate and $i$ times the traceless coordinate, with $i^2=-1$. For each symmetric power of degree $s$ let $x$ count the minus eigenvector. For a column write $D$ for the sum of the symmetric degrees and $X$ for the total minus count across scalar and other slots. Determinant factors are invariant under rotations. Invariance under the rotation through $2\pi/m$ requires $D-2X$ divisible by $m$. In the second wall frame this column has the extra sign $(-1)^{(D-2X)/m}$. Reflection averaging preserves every required row including determinant signs.

Thus the sum and difference of the two requested data sets are **two independent linear problems**. They use respectively the residues zero and $m$ of $2X-D$ modulo $2m$. The individual factors of a row with traceless exponent $y$ are
$$
 [z^y]\,(1+z)^{s-x}(1-z)^x
$$
after removing the common nonzero row factor. For the preliminary tensor test one can skip a summand with $n$ nonscalar slots and $j$ determinant factors when
$$
 Y\ge m n-(m-2)j-m-1,\qquad Y-n\ge n-2j .
$$
Indeed the [graph argument](../su3_collision_20261224/WALLS.md#simultaneous-interpolation) now has $m$ distinct points. With remaining symmetric degree $r=n-2j$ and jet order $M=r+j-1$, the first interpolation inequality is $Y-n+r\ge mM-1$ and subsequent steps are weaker. Additional determinants also weaken it.

The [finite matrices](dihedral.py) use all 12 and 726 species lists at $Y=8m$. First split off the singleton slots by polarization. On a list left undecided, use the actual species and all disjoint pairs. The following rows count the refined tests.

| $m$ | $u$ | Matrices for sum, difference | Independent rows for sum, difference |
|---:|---:|---:|---:|
| 4 | 0 | 3, 1 | 318, 36 |
| 4 | 1 | 138, 83 | 40,762, 18,288 |
| 6 | 0 | 3, 0 | 318, 0 |
| 6 | 1 | 132, 8 | 40,046, 4,156 |

All tests exhibit full row rank modulo $1000003$, proving surjectivity over the rationals in rational frames by change of basis. At larger even lengths multiplication by the invariant quadratic acts triangularly on the same missing rows with nonzero diagonal on each wall. The missing rows no longer grow since $Y-n\ge n$ in both spaces. This proves the claim for every stated length.

## Counting all maps

At even $k\ge8m-12$, the [degree comparison](DEGREES.md) is bijective from $G$ to $F$ on the classical source and injective on the first image in spin zero. All undotted inputs have this right spin. Odd length forces the diagonal to be zero and the simple length to be odd. Each wall contributes independently. The [complete two-colour count with one free line](../su3_collision_20261224/README.md#full-source-and-both-incident-first-maps) gives 125 classes per wall. The central number is automatically even. In each copy 34 lift at first order, 90 are completed in the block, and one is the positive excitation with two gravitons times the central scalar power $t^k$. Hence
$$
 \dim E_1=250,\qquad \operatorname{rank}d_1=68,\qquad \dim E_2=182 .
$$
The two independent delayed images follow by restriction to their respective blocks. The target quotient is the full one by naturality.

At $k\ge8m-8$ even the polynomial comparison also injects on the second image and surjects onto the required first corrections. The second image has even length. Its preceding diagonal term has odd length and is zero because $-1\in N_\alpha$. To prove injectivity modulo first images, take any two block primitives at the first differential, averaged in spin zero and over the normalizer. Their diagonals can be made a common $W$ polynomial by subtracting completed products using the preceding-first-image calculation. They then lift jointly. Subtract their first differential and use classical injectivity on the second image. This proves injectivity on $E_2$ at that target, so the 180 threshold restrictions give no further images. Both ranks are on the **whole** weight spaces.

## Explicit product directions

For each wall choose the perpendicular coroot $H$ lying in it and write $tH$ for the central scalar. In simple coroot coordinates with the short root first take $(1,2)$ for the short wall and $(1,1)$ or $(2,3)$ for the long wall at $m=4,6$ respectively. Let $V_\alpha$ be any polynomial lift of $t^{k-2(m-2)}O_1$ on just that wall and zero on the other. The [undressed degree test](DEGREES.md) gives the lift. The class is Weyl compatible by odd simple length. With $D_{\mathcal O}$ the [translated orbit discriminant](TRANSFER.md#explicit-origins-of-the-polynomial-images), take $U_\alpha=D_{\mathcal O}^2 V_\alpha$. Its detected coefficient is the square of
$$
 c=4\prod_{\substack{\beta\in\mathcal O^+\setminus\{\alpha\}\\\mathrm{other\ orbit\ roots}}}\beta(H)^2 .
$$
The two values of $c$ are $16,16$ at $m=4$ and $4,324$ at $m=6$. In fundamental two-colour trace units the detector matrix has diagonal $c^2\cdot1981808640$ and zero off the diagonal. For the inherited form multiply the respective diagonal by $a^{-2}$ with $a$ as in the [form comparison](TRANSFER.md). For every solution of $Q_0 X=-Q_1U_\alpha$ the direct term is [needed for closure](TRANSFER.md#closure-on-the-product-representatives). Only the iterated term contributes to these two detectors.
