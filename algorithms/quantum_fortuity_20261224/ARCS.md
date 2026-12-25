# Orders along every curve through the enhanced point

[Four-colour obstruction](DIRECTIONS.md) · [Three-colour product](RELATION.md) · [Polynomial data](arcs.json.gz) · [Check](arcs.py)

## One order in the potential and two in the loop expansion

Consider any formal curve $q(t),h(t)$ in the [Leigh–Strassler potential](LEIGH.md) through $q=1,h=0$. Keep the loop parameter $\hbar$ independent of $t$. Denote by $\operatorname{ord}$ the lowest nonzero power of $t$, with order infinity for zero. Put $a=1-q$, $D=a^3+h^3$ and first take $hD$ nonzero as a series. Use the orders
$$
 m=\min(\operatorname{ord} a,\operatorname{ord}h),\qquad
 \mu=\max\big(\operatorname{ord}h,\ \max_{\xi^3=1}\operatorname{ord}(h+\xi a)\big).
$$
The four linear forms cut out the lines with restored currents. At most one form has order above $m$, since two independent linear forms determine $a,h$. Thus $\operatorname{ord}(hD)=3m+\mu$.

* At four colours the limiting state of $U_+(q(t),h(t))/t^{3m}$ has a universal, regular-in-colour continuation through order $\mu-1$ and none through order $\mu$. Its finite-colour continuation is exact.
* At three colours the [primary product $P=3A-B$](RELATION.md#the-two-products-in-three-colours) satisfies
$$
 \boxed{\quad
 \operatorname{Ann}_{\mathbb C[[t,\hbar]]}[P]
   =(\hbar^2 t^{m+2\mu}).
 \quad}
$$
The ideal lists the coefficients for which the product is a boundary in the complex restricted to the curve. Both obstructions involve the same contact order with the current locus. In fact the [four by four matrix](DIRECTIONS.md#the-missing-equation) on this curve has elementary divisors of orders $m,m,m,\mu$. Its first three determinantal orders are $m,2m,3m$ by the triangular minors and the fourth is $3m+\mu$. The three-colour order requires a separate calculation.

| Curve | $m$ | $\mu$ | Four-colour first failure | Three-colour power multiplying $\hbar^2$ |
|---|---:|---:|---:|---:|
| $q=1,\ h=t$ | 1 | 1 | 1 | $t^3$ |
| $q=1+t,\ h=t^2$ | 1 | 2 | 2 | $t^5$ |
| $q=1+t,\ h=t^3$ | 1 | 3 | 3 | $t^7$ |
| $q=1+t^2,\ h=t^3$ | 2 | 3 | 3 | $t^8$ |

A generic straight line has $m=\mu=1$. Substituting the curve into the [plane annihilator](RELATION.md#annihilator-over-the-coupling-plane) gives order $6m+2\mu$, higher by $5m$. The extra preimages exist only after restricting the allowed deformations. This is a statement about scalar coefficients of boundary equations. The orders in $t$ do not give energy shifts.

## Four colours with arbitrary corrections

The four cubic coefficients are independent in cohomology, so $U_+/t^{3m}$ has a nonzero limiting class. In universal words at colour parameter four its variation is exactly
$$
 -6i\,t^{-3m} hD(C_Y-C_Z).
$$
It has order $\mu$. Multiplying each $k$-trace profile by $(4/z)^k$ at variable colour dimension $z$ extends the classical calculation before trace identities. This choice is regular at four. The one-loop cancellations hold separately for each profile by [directions.py](directions.py), and higher loops have negative scalar degree. This proves existence through order $\mu-1$.

Suppose any universal continuation of the same initial class existed through order $\mu$. Take its row with no minus dots at the specialized colour parameter four, still before imposing finite trace identities. The initial row can be made identical to the one above by subtracting a full boundary. There are no length-four identities and no incoming positive loop shifts. The difference is now divisible by $t$.

Choose the line of maximal order. Use the corresponding [five-entry diagonal evaluation](CUBIC.md#why-the-polynomial-factor-is-necessary) with the projection denominator kept at four. The unprojected $F$ terms vanish when the parameters lie on that line. Since they are linear in $a,h$ on commuting fields, their values on the curve are divisible by $t^\mu$. The gauge commutators vanish identically. Thus the variation of the difference vanishes modulo $t^{\mu+1}$. Yet the value of $C_Y-C_Z$ there is either $4$ or $12(\omega^2-\omega)$ with $\omega$ a primitive cube root of unity. This detects the nonzero coefficient at order $\mu$ and gives a contradiction. The test allows earlier homogeneous corrections at every order.

## Three colours, upper bound

Use the three source rows and the triangular matrix of [the two-loop calculation](RELATION.md#the-upper-bounds), with relative loop powers removed. First let $\operatorname{ord}h=m$. Write $q=1+\alpha h$, so $\alpha$ is a regular series. In the independent polynomial variables $\alpha,h$ the [6,880-coefficient preimage](arcs.json.gz) has output
$$
 \big(0,0,\ h^3(1-\alpha^3)^2(2+\alpha h)^2 P\big).
$$
The replay checks each monomial modulo all finite trace relations at ranks $327,201,1$. The last coefficient equals $(1+q)^2(hD)^2/h^5$ in this chart. Its order is $2(3m+\mu)-5m=m+2\mu$. Reinstating the original constants and loop powers gives the required boundary.

If $\operatorname{ord}h>m$, use the [Fourier change of scalar flavours](RELATION.md#the-lower-bounds). The new cubic coefficient before rescaling is $3(a+h)$, of order $m$. The coefficient of the commutator is a unit at the enhanced point. This change and the diagonal phases permute the four singular lines, up to units. They preserve $m,\mu$ and act by an invertible matrix on the three copies of $P$. All copies have the same bound by cyclic symmetry. The invertible overall factor in the potential may be absorbed in the scalar variables with the dual transformation on matter fermions, using a cube root of a unit. The product targets then change by units as well.

## Three colours, lower bound

Use $d=q-1$. For the entire three-row matrix there is a polynomial functional which kills every column and all finite trace identities modulo the ideal $h^2(d,h)^3$, with values
$$
 P\longmapsto d^2(1+q+q^2)^2,\qquad T\longmapsto0 .
$$
To reproduce it, multiply the [test modulo $h^2$](RELATION.md#the-lower-bounds) by $d^2$ and add the 1,509 correction coefficients in [arcs.json.gz](arcs.json.gz). In the correction list the two exponents refer to $d,h$. In the preimage list they refer to $\alpha,h$. The word ordering and denominators are those in [the plane calculation](RELATION.md#how-to-check-the-matrices). [arcs.py](arcs.py) tests the full matrix over the rationals. The value on $P$ has coefficients $9,18,15,6,1$ at degrees two through six in $d$.

By the same invertible flavour changes, arrange $\operatorname{ord}h=\mu$ and $\operatorname{ord}d=m$. If $\mu=m$ the second equality may fail in the original chart when the leading direction has $d=0$. The Fourier transform then makes both orders equal to $m$. When $\mu>m$, send the unique tangent line to the beta line $h=0$.

For any coefficient $f(t)$ giving output $(0,0,fP)$, the test forces
$$
 \operatorname{ord} f+2m\ \ge\ 2\mu+3m.
$$
The image respects the discrete charge decomposition. In particular a relation on a transformed flavour vector applies separately to any component with unit coefficient. This proves the lower bound for each coefficient of $\hbar^k$ with $k\ge2$. The [first-order functional](RELATION.md#the-lower-bounds) has unit value $1+q$ near this point and excludes the two remaining powers. The asserted annihilator follows.

If $hD$ is identically zero on a nonconstant curve, the normalized four-colour polynomial extends universally and the last three-colour product survives after inverting both parameters by the [singular-line tests](RELATION.md#every-exceptional-fibre). Its annihilator is then zero. At the constant undeformed point the unnormalized $U_+$ vanishes and $P$ survives.
