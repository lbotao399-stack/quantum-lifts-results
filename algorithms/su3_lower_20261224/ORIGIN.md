# Degrees at the scalar origin

[Result](README.md) · [Original comparison](../su3_collision_20261224/POLYNOMIAL.md) · [Independent checks](shifts.py)

Take the first scalar $\Phi=x_1$ and its invariant ring $A=\mathbb Q[p,q]$ with generators $p=\operatorname{Tr}\Phi^2/2$, $q=\operatorname{Tr}\Phi^3/3$. For fixed remaining charges $(b,b;u,u)$ use the first charge $\theta_1$ for internal degree and $h=Y-\theta_1$ for cochain degree, where $Y$ counts letters. We work at $b+u=8$ and take right-spin singlets. This last operation is exact. The undotted sources have only this spin, and the differentials commute with right rotations.

Write $G$ for the polynomial three-colour complex. The [two-open comparison](../su3_collision_20261224/POLYNOMIAL.md#returning-to-the-origin) recovers its cohomology from the open set $p\ne0$ or $q\ne0$. In degree $h$ its kernel is a quotient of a cohomology group in cochain degree $h-2$ and its cokernel is contained in one in degree $h-1$. For either bound a free generator of shift $d$ in the indicated degree contributes only at $\theta_1\le d-5$, through negative powers of both generators.

## Cancel first

One may cancel every nonzero constant pivot **before** estimating shifts. A constant unit pairs two generators of the same internal degree. Homogeneous elimination splits off an isomorphic pair, contractible also on both opens and their intersection. Work equivariantly for charge conjugation $C$ acting by minus transpose, allowing $C(p,q)=(p,-q)$. Choose generators by homogeneous lifting in the $C$ eigenspaces and the pivots between equal signs. The remaining shifts in degree $h$ are exactly the degrees in
$$
 H^h(G/(p,q)G).
$$
A generator in degree $d$ with sign $(-1)^{d+h}$ contributes **only** sign $(-1)^{\theta_1+h}$ after multiplying by any Laurent monomial of $A$.

## The reduced differential

Use the regular nilpotent $e=E_{12}+E_{23}$, with $E_{ij}$ the elementary matrix in row $i$, column $j$. The [nilpotent fibre](../su3_collision_20261224/POLYNOMIAL.md#bounds-on-polynomial-generators) is reduced and a complete intersection. Its regular orbit is smooth with complement of codimension two. The fibre is therefore normal by Serre's criterion. In particular evaluation at $e$ identifies the reduced covariants with **all** invariants of its stabilizer in the space of remaining letters. Indeed a stabilizer-fixed value gives the equivariant regular function on the homogeneous orbit, and its coordinates extend uniquely across codimension two. The scalar centre acts trivially. The stabilizer modulo this centre is the exponential of the commuting plane
$$
 \mathfrak z=\langle e,e^2\rangle .
$$
This follows by applying a commuting matrix to a cyclic vector of $e$. A scalar degree is the weight under $\operatorname{diag}(z,1,z^{-1})$, which sends $e$ to $ze$. In particular the weights of $e,e^2$ are one and two. The reduction may be checked over the complex numbers since ranks do not change on field extension.

Filter by the number $n$ of letters other than $\Phi$. This is bounded by $2b+2u=16$. The split either preserves $n$ or increases it. On the associated graded, each residual species occurs as two slots differing by the presence of flavour one. The differential sends the slot with one to the slot without by the adjoint action of $e$ up to the exterior sign, and is zero on the latter. The trace identifies the adjoint with its dual. There is no slot for the constant ghost. Write $M$ for this graded complex **before** taking $\mathfrak z$ invariants and $\partial$ for its linear differential. A tensor of principal weight $w$ with $n-h$ slots containing one has internal degree $w+n-h$. This includes negative weights on the auxiliary complex. The differential raises $w$ and $h$ together.

To bound $H^h(M^{\mathfrak z},\partial)$ use the double complex of $\partial$ and the Lie algebra cochains of $\mathfrak z$. The latter are $M$ tensored with the exterior powers of the two dual generators, of weights $-1,-2$. The two actions commute with $\partial$. Use the ordinary double-complex sign.

### Computing the linear split first

On a slot containing one the kernel is spanned by $e,e^2$, with weights $1,2$. On a slot without one the cokernel is represented by the opposite nilpotent $e^{\mathsf T}$ and its square, of weights $-1,-2$. The latter pair is dual to the kernel under the trace up to nonzero constants. The cohomology of polynomial and exterior powers follows by contracting the remaining two-term pairs, or by the exact symmetric-group projections. A species with an even number of flavour indices is exterior, irrespective of dotted orders.

The maximum internal degrees before including the two Lie algebra cochain generators are given below. For the spin-zero columns subtract the character at dotted orders $(u+1,u-1)$ from that at $(u,u)$ degree by degree when $u>0$. This subtracts exactly the nontrivial integer spins.

| $b,u$ | All at $h=0,1,2,3$ as needed | Right-spin zero | Bound on total cohomology at $h=1,2,3$ as needed |
|---|---|---|---|
| $8,0$ | $28,25,23$ | $28,25,23$ | $27,25$ |
| $7,1$ | $31,28,26,23$ | $30,27,25,22$ | $29,27,24$ |
| $6,2$ | $34,31,29,26$ | $32,29,27,24$ | $31,29,26$ |

The last column takes the maximum of the spin-zero entries in columns $h,h-1,h-2$ with subtractions $0,1,3$, dropping negative column numbers. In particular at $(6,2)$ and total degree two the bound is $\max(27,29-1,32-3)=29$. The last summand is essential.

All these total cohomology contributions have sign $(-1)^{d+h}$ in internal degree $d$ and total degree $h$. To see this, compose minus transpose with conjugation by the antidiagonal matrix with entries $1,-1,1$. It fixes $e$ and $e^{\mathsf T}$, negates their squares, and preserves the principal weights. On each surviving slot of weight $w$ the sign is $(-1)^{w-1}$. Its internal degree is $w+1$ for a slot containing one and $w$ otherwise. Its cochain degree is zero or one respectively. The two dual generators obey the same sign law for internal degrees $-1,-2$ and cochain degree one. Signs multiply. The inner conjugation does not change $C$ on invariants.

### Computing Lie algebra cohomology first

Row zero on the second page is the desired $H^h(M^{\mathfrak z},\partial)$. It has no outgoing arrows. To use the total bounds one must also bound the possible incoming arrows from column $h-2$ in row one and column $h-3$ in row two.

For a colour representation of $SL(3)$ with Dynkin labels $(i,j)$ the largest possible principal weight of its first $\mathfrak z$ cohomology is at most $\min(i,j)-1$. Here are details. Use the symmetric algebra on one defining and one dual vector, with generators $X_1,X_2,X_3$ and $Z_1,Z_2,Z_3$. On these generators $e$ sends $X_3\mapsto X_2\mapsto X_1\mapsto0$ and $Z_1\mapsto-Z_2,\ Z_2\mapsto-Z_3,\ Z_3\mapsto0$. Its matrix square acts in the dual by negative transpose. The simultaneous invariants are freely generated by
$$
 X_1,\quad Z_3,\quad X_1 Z_2+X_2 Z_3,\quad
 X_1Z_1+X_2Z_2+X_3Z_3 .
$$
Indeed on $X_1\ne0$ use the two unipotent parameters to make $X_2,X_3$ zero, solving uniquely. This gives the stated ring with $X_1$ inverted. On $Z_3\ne0$ instead make $Z_2,Z_1$ zero. The two localized polynomial rings intersect in the claimed polynomial ring. The displayed four invariants have independent values on the first slice.

In bidegree $(i,j)$ the quotient by the last invariant is the irreducible of labels $(i,j)$. The highest monomial $X_1^i Z_3^j$ survives, and subtracting dimensions for $(i-1,j-1)$ gives the Weyl dimension of this summand. The quotient splits before taking $\mathfrak z$ invariants by complete reducibility for $SL(3)$. Its invariant weights are thus $i+j-l$ for $0\le l\le\min(i,j)$, each once.

Let $x$ count deficit from the highest weight $i+j$. The character with this grading is
$$
 \frac{(1-x^{i+1})(1-x^{j+1})(1-x^{i+j+2})}{(1-x)^2(1-x^2)} .
$$
It follows by the same subtraction of symmetric bidegrees or the principal Weyl specialization. Multiply by $(1-x)(1-x^2)$ for the Euler trace of the two Lie algebra directions. At weight $d\ge0$ the result is
$$
 \mathbf1_{d\ge\max(i,j)}-\mathbf1_{d<\min(i,j)} .
$$
The second cohomology has weights at most $-3$, since quotienting just by the raising action of $e$ already leaves only lowest principal weights and the two duals cost three. Subtracting the invariant character proves the row-one bound. [A separate check](shifts.py) expands the symmetric algebra multiplicities directly.

In an $n$-slot tensor of maximum principal weight $\omega$ we have $\min(i,j)\le\lfloor\omega/2\rfloor$. In cochain column $c$ the row-one bound is therefore
$$
 n-c+\lfloor\omega/2\rfloor-1 .
$$
Use the eight weights $2,1,1,0,0,-1,-1,-2$ once each for every odd species, with unrestricted repetitions for an even species. The [finite maximization](shifts.py) gives $19,21,23$ for $b=8,7,6$ respectively in column zero and $21,23$ at $b=7,6$ in column one. In row two, $n-c-3\le13$ suffices. These estimates use even the nonsinglets.

Thus the total bounds in the table apply to the desired invariants as well. At the **opposite sign** $C\ne(-1)^{d+h}$ only the incoming bounds are needed. In cochain degree one there are no such incoming arrows. Finally all subsequent pages for the filtration by $n$ are subquotients preserving internal degree, spin and sign. This proves the bounds on the shifts after cancellation for the full split.
