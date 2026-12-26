# Detecting a first image that vanishes on a block

[Level 70](README.md) · [Simple calculation](BLOCK.md) · [Classical cone](../../su3_collision_20261224/POLYNOMIAL.md) · [Integer test](cone.py)

## The class in the preceding diagonal

Use the filtered maps $\rho=\rho_0+\hbar\rho_1+\cdots$ from the three-colour complex to the Levi and $\delta=\delta_0+\hbar\delta_1+\cdots$ from the Levi to the Cartan. Here $\hbar$ is the formal parameter. Denote the two supercharges by $Q$ and $q$, with orders written as subscripts. The diagonal supercharge is zero. The free centre is a spectator in $\delta$. The separating scalar is in the simple factor and every interaction with a central letter vanishes.

On a **classical** cycle $U$ the polynomial
$$
 (\delta_1\rho_0+\delta_0\rho_1)U
$$
is invariant under the full Weyl group $W=S_3$. Indeed the homotopies comparing the composite and direct maps and comparing separating directions in the [constant-term proof](../../centralizer_20261222/RANK.md#two-independent-scalar-directions) can be taken to start at order one. At order zero the maps in each shifted comparison already agree. The [successive contraction](../../centralizer_20261222/CHAIN.md#solving-the-map-equation) of the difference starts with that difference's first nonzero order. Thus at order one the homotopy applied to a classical cycle gives zero in the abelian target. Conjugating the separating direction by a Weyl element proves the assertion. This also proves flavour covariance on such cycles. The same reasoning for the first shifted identity gives the translation formula at order one on classical cycles. In particular no negative background powers remain there. Taking constant terms of the [product homotopy](../../centralizer_20261222/CHAIN.md#marked-multiplication) therefore gives the first-order product identity on classical cycles even when one factor has a nonzero first image. In that identity the contact term in the source product must be retained.

Suppose $Q_0 U=0$, $\rho_0 U=v+q_0 K$ and $q_0 X=-q_1 v$ in the Levi. The map identities give
$$
 \begin{aligned}
 \rho_0 Q_1 U &=q_0 S,\qquad S=\rho_1 U-X-q_1 K,\\
 \delta_0 S &=(\delta_1\rho_0+\delta_0\rho_1)U-(\delta_0 X+\delta_1 v).
 \end{aligned}
$$
In the [polynomial comparison](../../su3_collision_20261224/POLYNOMIAL.md#restriction-and-the-three-eigenvalue-choices) the image of $Q_1U$ is $(q_0 S,0,0)$, since ordinary diagonal restriction is already zero. Subtract the cone boundary of $(S,0,0)$. The result is represented by
$$
 [\delta_0 X+\delta_1 v]\ \in\
 \frac{H^{W'}}{H^W+\delta_0 H(q_0,L)},\qquad W'=S_2 .
$$
Here $H$ is the algebra of diagonal jets, $L$ the Levi complex, and the row has one fewer letter than $Q_1 U$. Changing $X$ adds a classical restriction. Changing $v$ by $q_0 B$ and $X$ by $q_1 B$ adds zero since $\delta_0 q_1+\delta_1 q_0=0$. For zero block class choose $v=X=0$. Hence the formula kills every source in the kernel of classical block restriction.

## Injectivity for the first target

At $b=6+2m$ and $k=2b-7$ the first target has counts $(3b-6,b-1,b-1;1,1)$, length $3b-2$ and sign minus. For $h=Y-\theta_1$ the target column is four. It suffices to inject polynomial cohomology into its own punctured version since the comparison is an isomorphism there. Thus we need only column two of the reduced gauge complex. The [sign calculation](../../su3_lower_20261224/ORIGIN.md#computing-the-linear-split-first) makes the contribution with the ordinary sign positive. In the negative eigenspace the only possible incoming arrow is from Lie degree one in column zero.

In that column every nonscalar slot contains the first flavour. Let $n$ count these slots, $\omega$ their maximum principal weight and $c$ the cost of one slot in the other four counts. A weight $u$ contributes $2+u-2c\le0$ if $c\ge2$. The two cost-one exterior species have positive weights $2,1,1$ each. Their excess is at most eight in total. The two dotted first scalars contribute at most four. Thus
$$
 2n+\omega\le 4b+12,\qquad
 n+\lfloor\omega/2\rfloor-1\le2b+5\le 3b-2=\theta_1+4 .
$$
Apply the [first Lie cohomology estimate](../../su3_lower_20261224/ORIGIN.md#computing-lie-algebra-cohomology-first). A Laurent error would require at least $\theta_1+5$ from the two invariant degrees two and three. This proves injection. In particular the preceding diagonal test is sufficient in the entire sign, without imposing any highest conditions.

## The 90 threshold inputs

For $b=8$ the preceding row of the first target has weight $(18,7,7;1,1)_{21}$. The [odd block list](../../su3_collision_20261224/counts.py) with $k=9$ gives 125 source restrictions, all polynomial by [extension](../../su3_edge_20261224/EXTENSION.md). The 34 excited restrictions with fewer than two gravitons have independent first images on the Levi by [the first theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md). The remaining excitation is $t^9w^2O_1$. The other 90 are central monomials times gravitons times translates of $O_0$.

For each of the 90 inputs take the [46-term first value](THRESHOLD.md) of $O_0$, apply the same simple translations and multiply by the ordinary diagonal factors. The [component check](check.py) verifies the restriction formula on all eight translates directly. The corresponding corrections are obtained by translating the first equation with the same odd operators. They anticommute with the split and with the first fan on these inputs. Further products use the first-order product identity above. Every contribution from the correction of a multiplier contains the ordinary diagonal of the threshold, which vanishes. All these polynomials are right-spin singlets. For the correction from [correction.txt.gz](correction.txt.gz) this also follows by direct spin exchange, since the only orders are $(1,1)$.

Use the [word order and triangular products](../../su3_residue_20261224/DIAGONAL.md#word-order-and-quadratic-products) at length 21. Take the quotient by all Weyl polynomials, the specified one translated-quadratic product per matched simple word with its central factor, and the specified dot-symmetric words. The last are in spin one. Vanishing in this quotient is sufficient on a singlet by projecting to spin zero, since the full denominator of the preceding comparison is invariant under spin rotations. No flavour descents or additional swap relations are included.

| Lists | Reflected rows | Unmatched nonsymmetric | Free before compatibility | Compatibility rank | Dimension |
|---:|---:|---:|---:|---:|---:|
| 726 | 498,208 | 97,699 | 68 | 10 | 58 |

The [Weyl column elimination](../../su3_edge_20261224/preceding.py) at prime $18\,000\,041$ gives the rational upper bound $68-10=58$. For each proposed dual value on a row with $s$ simple letters, take the centred representative after multiplication by $126\cdot 3^{9-s/2}$. The largest absolute integer is $8\,447\,712$. The resulting 58 rows are independent by a diagonal minor. To prove that they annihilate the stated columns, [cone.py](cone.py) checks the following equations with integers.

* On the 398,639 product rows the simple length is constant in each relation. All the remainders are evaluated. The 6,932 spin rows are also killed.
* Undo the variable part of the scale by multiplying by $3^{s/2}$. Use the [integer rotation](../../su3_residue_20261224/DIAGONAL.md#independent-integer-equations) $(t,a)\mapsto(-(t+a)/2,(3t-a)/2)$, independently of the cyclic eigenvectors used in elimination. There are 153,452 rows with some nonzero value in 676 lists. The other lists pair to zero identically.

This proves the basis assertion over the rationals. The threshold polynomials have 9,392 terms in total. All $90\cdot58=5\,220$ pairings vanish. By the [lowering argument](BLOCK.md#undoing-the-odd-translations) the exceptional part for $w^2O_1$ is a linear combination of these same threshold inputs. Thus every class restricting to the 91-dimensional first kernel on the block is also first-closed globally. The formula for zero block restriction covers possible extra classes. This proves **rank 34** on the entire negative-sign source. It does not require injectivity on that source.
