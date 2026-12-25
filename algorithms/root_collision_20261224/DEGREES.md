# Recovering the rank-two polynomial spaces

[Rank calculation](RANK_TWO.md) · [Finite checks](degrees.py) · [Three-colour method](../su3_lower_20261224/ORIGIN.md)

Take $m=4$ or $6$, the number of positive roots and the Coxeter number. For an invariant scalar ring with degrees $2,m$ the only higher termwise cohomology of the punctured two-open cover comes from Laurent monomials with both powers negative. Its largest contribution on a generator of shift $d$ has first charge $d-2-m$. Thus at cochain degree $h=Y-\theta_1$, injection into the open calculation requires a shift bound $\theta_1+m+1$ in column $h-2$, and surjectivity requires it in column $h-1$. We use the [same cancellation of constant pivots](../su3_lower_20261224/ORIGIN.md#cancel-first).

## Upper bounds for the target of the comparison

The block and diagonal terms of the [comparison complex](RANK_TWO.md#two-branches-at-the-origin) are free over the scalar ring. On the diagonal, scalar shifts before invariants are at most $m$ by the coinvariant Hilbert polynomial. In the block use the scalar polynomial ring in degrees one and two before descending to the common base. Its relative shifts are at most $m-1$. For $P=2b+2u$ residual charges $(b,b;u,u)$ at most $n$ slots other than the first scalar occur, where
$$
 2n\le P+h+2u+8 .
$$
Indeed at cost one, the slots without index one cost at most $h$ in count, the dotted first scalars at most $2u$, and the two odd species with first index have four components each. A block adjoint slot has largest principal weight one, so reduced scalar degree at most $n$. Adding the $n-h$ slots with first index gives a total block bound $P+2u+8+m-1$. The diagonal bound is $P+m$. Normalizer invariants preserve these bounds. Even the larger estimates fit every usage below. The earliest first charges for the undressed source are 22 and 34 at $m=4,6$ respectively.

## Reduced three-term calculation

For the original algebra use the regular nilpotent $e$ in a principal triple. The nilpotent cone is normal, with complement of the regular orbit of codimension at least two. Its invariant covariants are the invariants of the centralizer at $e$ by extension from the regular orbit. These are the standard [Kostant properties](SLICE.md#ordinary-polynomials) of the adjoint quotient. The regular nilpotent centralizer in the adjoint group is connected unipotent, with abelian Lie algebra of principal weights $1,m-1$. The weights also follow from the adjoint under the principal triple. Its positive weights are the positive root heights, one each from 1 to $m-1$ with an extra one at height 1.

Apply the [linear split and centralizer double complex](../su3_lower_20261224/ORIGIN.md#the-reduced-differential). On a slot containing the first index the reduced kernel has weights $1,m-1$. A slot lacking that index has cokernel weights $-1,1-m$. Add one internal unit per slot containing the first index. Enumerate symmetric and exterior powers at the given charges and subtract adjacent right weights for the spin-zero multiplicity. Write $u_0,u_1,u_2$ for the resulting maximal internal degrees in columns zero through two. Including the exterior powers of the dual centralizer gives bounds
$$
 \max(u_1,u_0-1),\qquad \max(u_2,u_1-1,u_0-m)
$$
in total degrees one and two. We must still include the possible incoming arrow in the second calculation from column zero in Lie algebra cohomology degree one.

### Independent bound on the incoming arrow

For an irreducible colour module of highest weight $\lambda$ let $D$ be its highest principal weight, i.e. the sum of its simple-root coordinates. Only root-lattice weights occur. It suffices to use $D\le16(m-1)$. Let $z$ count principal weight in the Lie algebra cohomology and polynomial degree in the invariants. The invariant polynomial $H_0(z)$ for the centralizer has coefficients
$$
 [z^d]H_0=
 \sum_{\substack{w\in W\\\mathrm{Weyl\ elements}}}
 \det(w)\,P_d(w(\lambda+\rho)-\rho),
$$
where $\rho$ is half the sum of positive roots and $P_d$ counts decompositions into $d$ positive roots with multiplicities and without order.

For a derivation, the invariant character on the nilpotent cone is the constant term of the colour character times
$$
 \frac{(1-z^2)(1-z^m)}{(1-z)^2 |W|}
 \prod_{\substack{\beta\\\mathrm{all\ roots}}}
 \frac{1-X^\beta}{1-zX^\beta},
$$
where $X^\beta$ is the Cartan character of weight $\beta$. This is Weyl integration after removing the two nonzero divisors. The Weyl sum of the positive-root products of $(1-zX^\beta)/(1-X^\beta)$ is $(1-z^2)(1-z^m)/(1-z)^2$. Indeed the opposite terms at each reflection divisor cancel the possible simple pole. The resulting Laurent polynomial is bounded along generic one-parameter subgroups in either direction, hence constant in the Cartan variables. Taking a chamber limit gives the length polynomial $1+2z+\cdots+2z^{m-1}+z^m$ of the dihedral group. Inserting this sum and using Weyl invariance leaves just the negative-root product in the constant term. The Weyl character formula now gives the displayed partition formula.

Write $v_d$ for the multiplicity of principal weight $d$ in the colour module. It is the signed sum over the same shifted orbit of the coefficients at degree $\mathrm{ht}(w(\lambda+\rho)-\rho)-d$ in
$$
 \prod_{\substack{\beta>0\\\mathrm{positive\ roots}}}(1-z^{\mathrm{ht}(\beta)})^{-1}.
$$
This is the principal specialization of the character formula. The second centralizer cohomology has strictly negative weights by the quotient by $e$ and the dual weights. For $d\ge0$ the first cohomology therefore has multiplicity
$$
 [z^d]H_0-v_d+v_{d+1}+v_{d+m-1}-v_{d+m}.
$$
The [integer calculation](degrees.py) checks vanishing for $2d>D$ over every eligible highest weight. In short-root-first coordinates $(a,b)$ these satisfy $2a-(m/2)b\ge0$, $2b-a\ge0$, $a+b\le16(m-1)$. There are 217 and 238 cases. The code verifies the full shifted Weyl orbits by both simple reflections.

For a tensor of $n$ slots in column zero with highest principal weight $\omega$, this gives shift at most $n+\lfloor\omega/2\rfloor$. The code bounds this by half the sum of the maximal unreduced shift $n+\omega$ and $P$, rounded down. This uses every spin.

## Results

| $m$ | $b,u$ | $u_0,u_1,u_2$ | Incoming bound | Column one | Column two |
|---:|---|---|---:|---:|---:|
| 4 | 6,0 | 28,25,22 | 21 | 27 | 24 |
| 4 | 8,0 | 36,33,30 | 27 | 35 | 32 |
| 4 | 7,1 | 38,35,32 | 29 | 37 | 34 |
| 4 | 6,2 | 40,37,34 | 31 | 39 | 36 |
| 6 | 6,0 | 42,37,34 | 30 | 41 | 36 |
| 6 | 8,0 | 54,49,46 | 38 | 53 | 48 |
| 6 | 7,1 | 56,53,48 | 41 | 55 | 52 |
| 6 | 6,2 | 60,55,52 | 44 | 59 | 54 |

The incoming terms are smaller than the degree-two bounds in every row. For $k\ge8m-12$ use the following comparisons.

* The undressed source has $h=3$, $\theta_1=k+6-2(m-2)$. Only surjectivity is required, so use column two of the first row for that $m$.
* At the dressed source $h=3$, $\theta_1=k+10$, use both columns. At the first image $h=4$, $\theta_1=k+9$, use column two for injection. At the first correction $h=3$, $\theta_1=k+9$, use column two for surjection.
* For the second image $h=4$, $\theta_1=k+8$, use column two for injection when $k\ge8m-9$. At the endpoint the bounds meet exactly, $36=23+8+5$ and $54=39+8+7$.

These are comparisons to the cone. Any kernel from the preceding diagonal row still has to be treated, as done separately at [even](RANK_TWO.md) and [odd](ODD.md) first shifts.
