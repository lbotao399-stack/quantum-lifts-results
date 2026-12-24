# Nonzero second differentials at every unitary rank

[Prospective question](../su3_collision_20261224/RANK_TEST.md) · [Three colours](../su3_collision_20261224/README.md) · [Polynomial construction](TRANSFER.md) · [Checks](REVIEW.md) · [Receipt](receipt.txt)

Consider the same [ordered supercharge](../n4_d2_20261219/WARD.md) and [marked product assumptions](../su3_window_20261221/RANKS.md#formal-differentials) in undeformed four-dimensional $\mathcal N=4$ Yang–Mills. At $SU(N)$ let $r_N(k)$ be the rank of the second differential on the complete weight pair
$$
 (10+k,8,8;0,0)_{13+k}\longrightarrow
 (8+k,6,6;2,2)_{12+k},\qquad j=52+2k .
$$
The first three counts are flavours, the other two are dotted orders and the subscript counts letters. Both charge conjugations are included. For $N=3$ the [polynomial comparison](../su3_collision_20261224/POLYNOMIAL.md) and [coefficient functional](../su3_collision_20261224/REVIEW.md) give $r_3(k)=1$ for every $k\ge24$.

For **every $N\ge4$** the following bound holds in polynomial cohomology at zero background. Let $p_m(d)$ count partitions of $d$ with parts from $1$ to $m$, with $p_m(0)=1$ and zero for $d<0$.
$$
 \boxed{r_N(k)\ \ge\ p_{N-2}\big(k-80(N-2)\big).}
$$
In particular the second differential is nonzero at every even level from $52+160(N-2)$ in the stated family. These are sufficient levels. The bound makes no minimality claim.

| Group | First level guaranteed here | Further example |
|---|---:|---|
| $SU(4)$ | 372 | At 392 the rank is at least 6. |
| $SU(5)$ | 532 | At 552 the rank is at least 14. |
| $SU(6)$ | 692 | At 712 the rank is at least 23. |

There is also an eventual formula. On each residue class modulo $\operatorname{lcm}(1,\ldots,N)$, for all sufficiently large $k$,
$$
 r_N(k)=\frac{k^{N-3}}{(N-2)!\,(N-3)!}
       +\text{a polynomial in }k\text{ of degree at most }N-4 .
$$
The lower coefficients can depend on the residue class. The proof identifies the contribution of a generic double eigenvalue. It permits additional relations and images at multiple collisions.

## The image as a module over scalar polynomials

Let $\Phi=x_1$ be the first scalar. Let $A$ be the invariant ring of $\Phi$, the polynomial ring on the coefficients of its traceless characteristic polynomial in degrees $2,\ldots,N$. Scalar classes are permanent cycles. On the pages $E_1=H(Q_0)$ and $E_2=H(E_1,d_1)$, multiplication by them is ordinary multiplication of leading terms and both induced differentials are $A$-linear. This follows by the marked chain Leibniz identity. No $A$-linearity of an individual positive fan on cochains is assumed.

Fix the other four charges and $h=Y-\theta_1$, allowing the first charge to vary. The cochains are finite over $A$. There are only finitely many choices of the other letters since each uses one of the fixed indices. In polarized trace invariants, Cayley–Hamilton bounds each string of $\Phi$ between them, and pure scalar traces belong to $A$. Thus all kernels, quotients and images on these pages are finite over $A$. Let $M$ be the image of $d_2$ here, graded by the source degree $k=\theta_1-10$, including any negative degrees. Its degree-$k$ dimension is $r_N(k)$. The [regular scalar calculation](../so_sp_product_map_20261221/LOCALIZATION.md) or the separated-root argument below gives zero image off the discriminant $\Delta$. The discriminant is irreducible in $A$. In ordered eigenvalues each squared difference occurs once. Symmetry forces equal exponents on all differences in any factor and a single Vandermonde is alternating.

## Retaining one pair

Write the two selected eigenvalues as $t+a,t-a$ and the rest as $\lambda_3,\ldots,\lambda_N$, with $2t+\lambda_3+\cdots+\lambda_N=0$. The traceless two-colour block has quadratic invariant $s=a^2$. In the centralizer retaining this block and all other eigenlines, the scalar ring is
$$
 B'=\mathbb Q[s,\lambda_3,\ldots,\lambda_N].
$$
Restriction to this Lie algebra is the leading term of the [polynomial filtered map](../centralizer_20261222/RANK.md). For the simple block the invariant form is the same fundamental trace. The other $N-2$ directions are central. Every connected fan acts only on the simple factor, so the full page maps tensor with the free central jets.

Let $v=((w_2)^1)^2 O_1$ be the [two-graviton input](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) after cycling the flavours. Here $O_1$ is the first excited primary. In the given family the **entire** second image in the smaller theory is
$$
 (B'/(s))\,d_2[v] .
$$
Indeed even simple lengths and the threshold multiplet have completed representatives. Positive excitations with zero or one graviton have injective first map, including all translations. The central spectator monomials separate these maps. For excitation $m\ge1$ with $r\ge2$ gravitons the second and third charges are each at least $4+2m+r$. Both must equal eight, forcing $m=1,r=2$, all gravitons in flavour one and no translations of flavours two or three. The first translation would reduce $h=3$ to two. There is no remaining spectator of positive cost to restore it. This leaves just $v$ times scalar monomials in the central directions. The factor $s O_1$ has length eleven and total flavour degree 20, so lies in the completed threshold span by the [block spectrum](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md). Hence $s\,d_2[v]=0$. No nonzero central scalar polynomial kills it since the central factor is free and the [block pairing](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md#four-input-coefficients) is nonzero after the full quotient.

On restricting a three- or higher-colour image the coefficient of this vector must be invariant under permutations of the residual lines, already on representatives at order zero. This gives a homogeneous $A$-linear map
$$
 M \xrightarrow{\ \psi\ } B_0,\qquad
 B_0=\mathbb Q[\lambda_3,\ldots,\lambda_N]^{S_{N-2}} ,
$$
where $A$ acts by setting the first two eigenvalues equal. In a fixed monomial of the central scalars one may use the same [two-row functional](../su3_collision_20261224/REVIEW.md#two-equations-in-three-colours) to detect the coefficient. The direct term again gives zero on this functional by its two differentiated letters.

## Multiplicity along the discriminant

Take the distinct cross differences between the chosen two roots and the other roots, and all differences among those other roots. Invert their product in $B'$. This separates the quadratic factor and all singleton factors. The map $A\to B'$ is finite free. Indeed the full ordered root ring is free over its symmetric invariants by the coinvariant decomposition, also after imposing trace zero. Taking the first transposition invariants gives a graded direct summand, free by homogeneous lifting over the positively graded polynomial base. Equivalently the symmetric parameters form a regular sequence on this summand.

After this flat extension and localization, classical restriction from the original complex induces an isomorphism. The coprime factors split the scalar by their Bézout idempotents. On frames of those summands, restriction to block letters contracts every off-block letter against its partner with the first index inserted. The inverse multiplier is the inverse of the scalar commutator between separated blocks. All other splits increase the number of non-first letters, which is bounded. This is the [slice proof](../su3_collision_20261224/POLYNOMIAL.md#restriction-and-the-three-eigenvalue-choices) with any number of singletons. It also works with all factors linear, proving the regular-open assertion above. Only the classical comparison uses this change of coordinates. Naturality and scalar linearity on the pages identify $d_1$, then $E_2$ and $d_2$ after the flat extension. In particular
$$
 M\otimes_A B'_{(s)} = (B'_{(s)}/(s))\,d_2[v].
$$
The discriminant in $B'_{(s)}$ is $s$ times a unit. The contraction of $(s)$ to $A$ is $(\Delta)$ since the generic double root lies on no other component. This flat local extension preserves length of finite-length modules, by taking a composition series and observing that the residue field extends to the residue field. Thus $M_{(\Delta)}$ has length one.

The map $\psi$ is nonzero at this generic point by the same comparison. Also $B_0$ is finite and birational over $A/(\Delta)$. At a generic double root the monic greatest common divisor of the characteristic polynomial and its derivative is linear, recovering $t$. Division by the squared linear factor recovers the remaining symmetric coefficients. Hence $\ker\psi$ and $\operatorname{coker}\psi$ are supported in dimension at most $N-3$. This permits components invisible at a generic collision.

The Hilbert series of $B_0$ is $1/\prod_{i=1}^{N-2}(1-z^i)$, with $i$ indexing the degrees of the elementary symmetric polynomials. The two error modules have eventual quasipolynomial coefficients of degree at most $N-4$ by graded Hilbert–Serre, of period dividing $\operatorname{lcm}(1,\ldots,N)$. One can pass to the common-degree Veronese ring by taking the requisite powers of each generator of $A$. At $z=1$ the pole of the displayed series has order $N-2$ with coefficient $1/(N-2)!$ in powers of $1-z$. At other roots of unity the order is smaller. This proves the stated leading term.

## From existence to explicit levels

The generic argument alone gives no onset. The [polynomial transfer](TRANSFER.md) proves the following stronger inclusion with $t=-(\lambda_3+\cdots+\lambda_N)/2$:
$$
 \left(\prod_{\substack{3\le i\le N\\\mathrm{residual\ eigenlines}}}(t-\lambda_i)^{80}\right) B_0
 \ \subseteq\ \psi(M).
$$
The factor is homogeneous of degree $80(N-2)$ and nonzero. Distinct monomials in the elementary symmetric generators of $B_0$ give independent images in every degree. This proves the numerical lower bound on the full polynomial quotient. It makes no assertion about the rank of the direct kernel by itself, the physical energy shift or survival under instantons.
