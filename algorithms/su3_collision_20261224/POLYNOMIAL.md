# From a two-colour block to polynomial classes of $SU(3)$

[Result](README.md) · [Diagonal interpolation](WALLS.md) · [Independent checks](REVIEW.md)

Here $Q_0$ is the classical bracket split on invariant polynomials in all relative jets. It kills the undifferentiated first scalar $\Phi=x_1$. We use complexified colour algebras. All the linear equations descend to the rationals in matrix coordinates. Write
$$
 p=\tfrac12\operatorname{Tr}\Phi^2,\qquad
 q=\tfrac13\operatorname{Tr}\Phi^3,\qquad
 A=\mathbb Q[p,q].
$$
Their degrees in the first flavour are two and three. Keep the other four charges fixed and denote their sum by $P=\theta_2+\theta_3+n_++n_-$. Use internal degree $\theta_1$ and cochain degree $h=Y-\theta_1$ for length $Y$. The split preserves the first and raises the second by one. Each letter besides $\Phi$ costs at least one unit of $P$ since the constant ghost is absent. There are at most $P$ of these letters and $0\le h\le P$.

## Restriction and the three eigenvalue choices

Let $G$ be the relative invariant complex for $\mathfrak{sl}_3$, and $L$ the corresponding complex for the block algebra $\mathfrak l=\mathfrak{sl}_2\oplus\mathbb C$. Denote ordinary restriction by $\rho:G\to L$. In the block write
$$
 \Phi=t\,\operatorname{diag}(1,1,-2)+\phi',\qquad
 s=\tfrac12\operatorname{tr}(\phi')^2,\qquad
 p=3t^2+s,\qquad q=-2t^3+2ts .
$$
Here $\phi'$ is traceless on the two by two block, with zero last row and column, and $\operatorname{tr}$ takes the block trace. The scalar ring of $L$ is free with basis $1,t,t^2$ over $A$, by $8t^3-2pt+q=0$ and $s=p-3t^2$.

Let $H$ denote the polynomial algebra on all diagonal traceless letters, with the same gradings. Its differential is zero. The Weyl group $W=S_3$ permutes the diagonal positions, and $W'=S_2$ exchanges the first two. Denote restriction to $H$ by $\delta$. Compare $G$ with the complex
$$
 F^h=L^h\oplus (H^W)^h\oplus(H^{W'})^{h-1},\qquad
 d(l,b,c)=(Q_0l,0,\delta l-b).
$$
The map $G\to F$ is $(\rho,\delta,0)$. In particular the long exact sequence gives
$$
\begin{aligned}
0\longrightarrow&
 \frac{(H^{W'})^{h-1}}{(H^W)^{h-1}+\delta H^{h-1}(L)}
 \longrightarrow H^h(F)\\
 \longrightarrow&
 \{\alpha\in H^h(L):\delta\alpha\in H^W\}\longrightarrow0 .
\end{aligned}
$$
Cohomology in this file is classical. The left quotient matters even when the class being tested has zero diagonal.

We first prove the comparison is a quasi-isomorphism over the union $p\ne0$ or $q\ne0$. It suffices to check at the completed local rings of closed points there after extension to $\mathbb C$. The terms are finite over $A$ by the bounds below, and completion of a Noetherian local ring is faithfully flat.

At every such point the cubic $\lambda^3-p\lambda-q$ has a simple root. Lift it uniquely in the complete local base. Its separation from the quadratic factor gives complementary idempotents by Bézout, applied to $\Phi$. Their images have ranks one and two even on the non-semisimple part of the double-root fibre. In frames of these summands, $\Phi$ is block diagonal and the other letters are still arbitrary three-colour matrices. Changing the frames acts by the block group. Invariants on this slice are precisely restrictions of the original invariants. Indeed transporting a slice polynomial by the frames gives the inverse, regular on every frame chart and identical on intersections. One may use $GL$ frames since the common scalar acts trivially. Base change commutes with invariants by the rational isotypic decomposition.

Filter on the slice by the number of non-$\Phi$ letters. The part of $Q_0$ preserving this number pairs each off-block letter containing index one with the same jet with one removed, with multiplier $\operatorname{ad}\Phi$ up to the exterior sign and the fixed split coefficient. The omitted constant ghost and the fixed off-block first scalar constitute the omitted pair. On off-block matrices this multiplier is invertible since the two characteristic factors are coprime. Use its signed inverse in the reverse direction, zero in the forward direction, and extend by odd derivation. Its anticommutator with the preserving differential counts off-block factors. The neutral part of the preserving differential commutes in the graded sense with this inverse. Divide by the positive count on the kernel of restriction. The contraction is block equivariant. Remaining splits strictly increase the filtration index, bounded by $P$. This proves the quasi-isomorphism with the chosen simple-root block, including all differentiated ghosts. With two distinct block roots the same proof restricts $L$ to diagonal letters, after splitting the roots by a faithfully flat étale extension if necessary.

The finite scalar algebra of $L$ splits over the completed base by the **distinct** choices of singleton eigenvalue $-2t$. The same decomposition applies to $H^{W'}$.

* For three distinct roots each $L$ branch maps quasi-isomorphically to its diagonal branch. The original complex similarly restricts to $H^W$.
* For a double root and a simple root, $G$ maps quasi-isomorphically to the branch with the simple singleton by the preceding slice proof. On this branch $H^W\to H^{W'}$ is an isomorphism. Indeed the ordered diagonal cover splits by the position of the simple root, with three components induced from the stabilizer $W'$. On the other branch the two roots **in the block** are distinct, so $L\to H^{W'}$ there is a quasi-isomorphism. This holds over the entire ramified branch. Only the difference of the two block roots has been inverted.

Deleting the isomorphic pairs in the defining cone of $F$ proves the comparison on the punctured base. This argument uses completion to test an algebraic map of finite modules. It retains the nilpotent fibres.

## Bounds on polynomial generators

Each cochain term is finite graded free over $A$. Here are the bounds on the shifts needed to recover polynomial cohomology.

For $G$, $p,q$ are a regular sequence on the scalar polynomial ring. The nondegenerate quadratic is irreducible and the cubic is nonzero modulo it. Tensor with the fixed finite space of other letters, and take invariants, an exact functor in characteristic zero. In particular reduction modulo $p,q$ commutes with taking invariants and the regular sequence property persists. To bound the degrees modulo this sequence, the nilpotent cone of $\mathfrak{sl}_3$ is reduced with dense orbit of
$$
 e=E_{12}+E_{23},
$$
where $E_{ij}$ has its sole unit entry in row $i$, column $j$. Indeed the Jordan types give orbit dimensions $6,4,0$, the smaller types occurring in the closure by diagonal degenerations. The differentials of $p,q$ at $e$ are represented by $e,e^2$ under the trace pairing and independent. The complete intersection is generically reduced with no embedded primes. Thus evaluation at $e$ detects every nonzero reduced covariant. A homogeneous one of scalar degree $d$ has weight $d$ up to duality under $\operatorname{diag}(z,1,z^{-1})$ since this matrix scales $e$ by $z$. The adjoint weights are symmetric. A finite bound on the weight gives a finite homogeneous basis modulo $p,q$. Lift this basis in order of degree. It generates by degree induction and is free by the Hilbert series identity for the two nonzero divisors.

For a monomial with $n$ other letters, its internal degree is $d+n-h$. Let $\omega$ be the maximum weight of their tensor space. Assume $n_+=n_-=u$. For each of these letters of cost $c$ and weight $w$ count $2(1+w)-3c$. This is nonpositive for $c\ge2$. For $c=1$ there are the following possibilities.

* At most $h$ letters without index one, each contributing at most three.
* At most $2u$ first scalar jets of dotted order one, each contributing at most three.
* The odd letters $x_{12},x_{13}$. The positive weights of one adjoint are $2,1,1$, so exterior powers contribute at most $3+1+1=5$ for each species.

Consequently $2(n+\omega)\le3P+3h+6u+10$. The shifts in $G^h$ are bounded by
$$
 \left\lfloor(3P+h+6u+10)/2\right\rfloor .
$$

For $L$ use its scalar ring $\mathbb Q[t,s]$ first. The same regular-sequence argument uses $t$ and the nondegenerate block quadratic. The traceless nilpotent cone is the irreducible quadric with dense nonzero orbit. A block diagonal conjugation scaling $E_{12}$ with weight one has maximum adjoint weight one, giving $d\le n$ for reduced covariants. The two odd species at cost one now have four colour components each. Hence $2n\le P+h+2u+8$. Including the shift two for the scalar basis over $A$ gives shifts at most $P+2u+10$. For $H$ write the scalar eigenvalues as $t+a,t-a,-2t$. Adjoining $a$ with $a^2=s$ gives shifts at most three over $A$. Taking Weyl invariants preserves freeness by the same regular-sequence argument, with shifts at most $P+3$. These bounds also apply in the shifted summand of $F$ since that estimate is independent of $h$.

## Returning to the origin

For a free generator of shift $b$, the two-open Čech complex of the punctured base has ordinary sections equal to its polynomial multiples. Its degree-one cohomology is spanned by $p^{-i}q^{-j}$ times the generator, $i,j\ge1$, with degrees at most $b-5$. Write $C$ for either complex and $C_1$ for this termwise degree-one cohomology. The quotient of the Čech total complex by $C$ has only this row, in Čech degree one. Thus the comparison from polynomial to punctured cohomology in degree $h$ has kernel a quotient of $H^{h-2}(C_1)$ and cokernel contained in $H^{h-1}(C_1)$. Both vanish if the shifts in degrees $h-2,h-1$ are at most $\theta_1+4$.

The following bounds use both degrees. The second column lists $(\theta_2,\theta_3;n_+,n_-)$.

| Space | Other charges | $h$ | $\theta_1$ | $G$ shift bound | $F$ shift bound |
|---|---|---:|---:|---:|---:|
| Undressed class | $(6,6;0,0)$ | 3 | $k-2$ | 24 | 22 |
| Source | $(8,8;0,0)$ | 3 | $k+10$ | 30 | 26 |
| First image | $(7,7;1,1)$ | 4 | $k+9$ | 33 | 28 |
| First correction | $(7,7;1,1)$ | 3 | $k+9$ | 33 | 28 |
| Second image | $(6,6;2,2)$ | 4 | $k+8$ | 36 | 30 |

For $k\ge24$ all five maps $H^h(G)\to H^h(F)$ are isomorphisms in the indicated weights. In particular every block class with Weyl-compatible diagonal lifts to a polynomial class. The [diagonal calculation](WALLS.md) removes the preceding quotients where injectivity is needed.
