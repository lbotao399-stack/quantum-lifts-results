# The first obstruction at the new threshold

[Examples](README.md) · [Source proof](SOURCE.md) · [The ten-dimensional calculation](DIAGONAL.md)

Let $m\ge1$ be the excitation of the [published block primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary), $b=6+2m$ and $k=2b-6$. Write $w=(w_2)^1$ for the first graviton. The [source lemma](SOURCE.md) supplies a polynomial three-colour class with
$$
 \rho[U]=t^k w^2 O_m,\qquad
 (\theta_1,\theta_2,\theta_3;n_+,n_-)_{Y}
 =(3b-4,b,b;0,0)_{3b-1}.
$$
The block diagonal is zero by odd simple length. Choose $C=+1$, since $k$ is even. The restriction is a highest vector for the flavour order $1,2,3$. Both $t$ and $w$ are first components of triplets, up to determinant factors, and $O_m$ is a flavour singlet. Choose the source highest as well. Indeed restriction on the full finite undotted flavour representation has an equivariant splitting onto its image by compact averaging.

## Which part of the first target is needed

The first image has $(3b-5,b-1,b-1;1,1)_{3b-1}$. It vanishes in Levi cohomology by the [two-graviton first theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md) and [filtered restriction](../centralizer_20261222/RANK.md). It is a right-spin singlet and is killed by flavour raising. It is also killed on the classical page by all six replacements of a dot by a flavour. Indeed the leading reverse shear kills an undotted word and its [corrected chain action](../n4_d2_20261219/WARD.md#the-line-integral) anticommutes with the supercharge. The order-one commutator of the leading shear with $Q_1$ on a classical cycle is a $Q_0$ boundary.

The [comparison with the cone](../su3_collision_20261224/POLYNOMIAL.md) is injective in this first image. The cochain column is $h=Y-\theta_1=4$, so injection at the scalar origin uses shifts in column two. Since $C=+1\ne(-1)^Y$, only the [incoming Lie cohomology estimate](../su3_lower_20261224/ORIGIN.md#computing-lie-algebra-cohomology-first) is needed. The [uniform bound](../collision_multiplets_20261224/ORIGIN.md#a-uniform-bound-for-the-incoming-lie-cohomology) is
$$
 \lfloor(5b+8)/2\rfloor-1\le 3b-1=\theta_1+4 .
$$
The cone shifts are at most $2b+6\le3b-1$. The comparison on the two opens is an isomorphism. Thus the only remaining possibility is a class in
$$
 \frac{H^{W'}}{H^W+\delta H(Q_0,L)}
 \quad\text{at}\quad
 (3b-5,b-1,b-1;1,1)_{3b-2}.
$$
Here $H$ consists of diagonal words, $W=S_3$ permutes the three colours, $W'=S_2$ exchanges the first two, and $\delta$ denotes diagonal restriction from the Levi complex $L$.

Keep the **polynomial** cone at all weights and grade it by length when applying Taylor replacements. Its connecting injection from this quotient commutes with the even replacements and with the odd ones up to the shift sign. This follows directly by applying the replacement to the three entries of the cone, with the parity shift on the last one. Thus the putative quotient class has all the annihilations just proved. No equivariance of scalar localization under substitutions changing the scalar is needed.

Give a divided jet of total Taylor degree $d$ and orders $(p,q)$ squared norm $(d-1)!/(p!q!)$ in orthogonal labels. Use a positive form in colour and the induced tensor product on symmetric and exterior powers. Flavour reversals are adjoints, as are dot-to-flavour and flavour-to-dot replacements. For the latter the same exterior sign occurs in both directions and the increase of a dotted order has coefficient $p+1$, cancelled by its factorial. The denominator is preserved by both members of each pair by the classical derivation rule and colour restriction. Its orthogonal complement therefore represents the quotient with these adjunctions. In particular a highest vector there is orthogonal to the images of all opposite replacements. It is enough to span the reflected words by the denominator, dot-symmetric terms and images of the following replacements:
$$
 1\to2,\quad 1\to3,\quad 2\to3,\qquad
 2\to+,\quad 2\to-,\quad 3\to+,\quad 3\to- .
$$
Here the arrows replace Taylor slots on a whole word by the graded Leibniz rule. For dot-symmetric terms we use only the two dotted first scalars in the same Cartan component with every other letter undotted. They belong to right spin one.

## Multiplication between the diagonal quotients

For this argument allow **all** integers $b\ge8$ at the displayed diagonal weights. Write $S_b$ for the span of Weyl polynomials, free central letters times products of translated simple quadratic traces as in [the leading products](../su3_lower_20261224/WALLS.md#leading-diagonal-products), and the indicated dot-symmetric terms. Let $A_b$ be the quotient of the reflected words by $S_b$. This auxiliary quotient can be larger than the required one. Let $D_3=L_3L_2q$ for the cubic $q=\operatorname{Tr}\Phi^3/3$ and odd translations $L_i$. Multiplication by its diagonal sends $S_b$ into $S_{b+1}$. Indeed $D_3$ is Weyl invariant, its block restriction is obtained by translating $-2t^3+2ts$ with $s$ the simple scalar square, and it has no dots.

**Claim.** Multiplication by $D_3$ maps $A_b$ onto $A_{b+1}$.

Use the [local polynomial argument on the orthogonality graph](../collision_multiplets_20261224/WALLS.md#species-and-taylor-data). Separate the $D$ copies of the first scalar and $r$ copies of the ordinary field strength $x_{123}$ from a species list. The other slots are fixed as $b$ increases by one. Indeed the second and third counts away from ordinary field strengths are each at most seven, from two copies of the relevant odd species with index one, three slots without one, and two dotted slots. Increasing $b$ adds one field strength and two first scalars. At $b=8$ there are 726 lists, each with nonscalar count $n\le12$ and $D=22-n\ge n-2$.

For each fixed assignment of the other slots let $p$ count its traceless positions and $P(l)$ count the maximum disjoint allowed pairs with $l$ traceless field strengths added. Use the pair rules including the extra dotted rule of [the lower-degree calculation](../su3_lower_20261224/WALLS.md#the-last-thirteen-lists). As in that proof it is enough to match the jets of order less than
$$
 M_l=\max(0,p+l-2P(l)-1),\qquad M_{l+1}\le M_l+1 ,
$$
in the allowed parity at the three walls. On the graph take the field strength perpendicular to the scalar. The restricted data use orders below $M_r$. Subtraction of matching graph data permits division by the scalar–field-strength pairing with the prescribed bounds for degree $r-1$ by [local division](../collision_multiplets_20261224/WALLS.md#local-division-check).

First recall that the leading data are spanned without any Taylor lowering at lengths $Y\ge3b-1$ for every integer $b\ge8$. For $b=8$ this is the two-parity [matrix test](../su3_lower_20261224/WALLS.md). For the step from $(D,r)$ to $(D+2,r+1)$, interpolate graph values of order zero at the three distinct projective points and average over $W$. The graph degree is $D+r+3\ge2$. The remaining graph jets divide by the cubic with simple zeros at those points. Its determinant character accounts for the extra field strength. The old graph test at $Y$ supplies the quotient. Lift the graph form and divide the remaining local data by the pairing. Now the degrees are $(D+1,r)$, using the old test at $Y+1$. This proves the assertion also for the intermediate odd $b$.

At the shorter length $Y=3b-2$, the same step uses **arbitrary reflected old data** in place of the old graph test. The leading part of $D_3$ has one field strength with central and traceless coordinates $T,A$. For scalar entries $t+a,t-a,-2t$, its value and graph restriction are
$$
 \begin{aligned}
  (-6t^2+2a^2)T+4ta A
  \ \big|_{(T,A)=(-a/3,t)}
   =\tfrac23 a(9t^2-a^2).
 \end{aligned}
$$
The right side has precisely the three required simple zeros. After interpolating the order-zero values, supply the divided graph jets at the reference wall by old reflected monomials. One may use only the all-traceless field-strength coefficient in the local chart, since $D\ge n-2$ and the prescribed scalar powers have exponent at most $n-2$. Multiplying by $D_3$ restores those jets. The remaining division by the pairing uses the old test at $Y+1=3b-1$, just proved. Dot-symmetric rows remain omitted throughout. Terms of $D_3$ with two nonscalar slots have higher nonscalar count than its one-slot part. The product reductions at fixed count have the same triangular order as in the earlier proof. Iteration in increasing nonscalar count therefore terminates. This proves surjectivity.

## Why descendants still span at higher excitation

Let $E_i$ be the indicated lowering acting on the preimage $P_i$ in [the list of ten](DIAGONAL.md#ten-descendants). Write $X_i=E_iP_i$. The exact calculation gives the following two facts.

* The ten $X_i$ span $A_8$.
* Modulo $S_9$, each $(E_iD_3)P_i$ is a linear combination of the $D_3 X_j$. If $M$ is the matrix of those rows, then
$$
 \det(1+r M)=\frac{(r+5)(r+6)(r+7)}{210}.
$$

Set $r=b-8$. For $r=0$ the first assertion suffices. For $r\ge1$ the actual descendants are
$$
 E_i(D_3^r P_i)=D_3^r X_i+rD_3^{r-1}(E_iD_3)P_i .
$$
The correction is necessary since the cubic need not be killed by a lowering. Its matrix in the spanning list $D_3^r X_j$ is included in $1+rM$, invertible at every nonnegative integer. Thus descendants span $A_b$ by the preceding surjectivity. This argument allows relations among the spanning list.

There is no highest right-spin singlet of the required weight in the preceding diagonal quotient. The first image of $U$ is zero. The [second-differential detector](../collision_multiplets_20261224/PRODUCT.md#direct-contribution-and-numerical-detector) on its pure central coefficient now applies on the full second page. In particular no choice of first correction removes the second obstruction.
