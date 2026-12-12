# Complete invariant probes with one higher trace coordinate

Use the stable ordered quotient, where the generators are the even-length
traces of scalar and dotted first jets in graded order. Pair a linear
functional with
$$
 \exp\!\left(\operatorname{Tr}_N W(x,U,V)\right),
 \qquad B=\exp(2W)-1.
$$
Here $x$ is the column of three scalar markers. The two dotted markers
$U,V$ anticommute, and coefficients are placed on the left with matching
parity so the generating series is even. $W$ has positive even lengths
only. The independent entries are formal markers. The change of
coordinates is invertible with $W=\log(1+B)/2$. Its factorial
coefficient pairing is nondegenerate in each finite Taylor weight.
Thus upper bounds obtained by listing possible invariant polynomials in
$B$ apply to all probes of ordered vectors.

Write
$$
 B_2=x^t Cx+(D_+^t x)U+(D_-^t x)V+R UV.
$$
The two triples $D_+,D_-$ are exterior. Denote by $H_{mg}$ the part
of $B_m$ of dotted degree $g$, with $m\ge4$ even and $0\le g\le2$.
It has $m-g$ symmetric scalar slots and exterior dotted slots. At weight
$(p-t,p-t;t,t,t)$ with $t$ even, a scalar and dotted singlet probe has
character $\det^t$ on the scalar variables. The fixed shape with $e$
copies of $D$, and one $H_{mg}$, has a further factor
$$
 R^{p-t-(e+g)/2}.
$$
Discard the shape if this exponent is negative or nonintegral. These
counts concern independent $B$ coordinates. In particular substituting
a nontrivial quadratic expression for $R$ can make a small $e$
contribute to a high exterior degree. Such terms must be retained.

## A polynomiality test

Work first at $C=I$ over the complex numbers. Extending scalars does not
alter rational ranks. The probe on this section is invariant under
$O(3)$ and the dotted $SL_2$. It determines the probe on the invertible
chart by congruence and multiplication by the determinant character.
Pairwise contractions for $O(3)$ extend using $C^{-1}$ and the common
factor $\det(C)^{t/2}$. This gives rational expressions with only powers
of $\det C$ in the denominator. Equivalently this follows by orthogonal
tensor invariant theory after polarizing all coefficient slots.

In a basis where $C=\operatorname{diag}(1,1,z^2)$, a component with
$m_3$ scalar indices equal to the third axis acquires $z^{t-m_3}$.
Reflection ensures $m_3$ even. Thus a polynomial probe has no monomial
with $m_3>t$ on the section. Conversely that condition suffices. Every
rank-two symmetric form is congruent to
$\operatorname{diag}(1,1,0)$, and these forms are dense in the irreducible
determinant hypersurface. If a denominator remained, after cancelling
common factors some numerator would be nonzero at a generic such form.
Transporting the auxiliary tensors by a constant change of basis and
approaching along this diagonal family would give a negative exponent.
This proves the stated test.

## Multiplicities

For $m=4$, the following entries give dimensions in increasing order
$t=2,4,6,8$, before the condition on the exponent of $R$.

| $e$ | one $H_{40}$ | one $H_{41}$ | one $H_{42}$ |
|---:|:---:|:---:|:---:|
|0|0,1,1,1|0,0,0,0|1,1,1,1|
|1|0,0,0,0|0,1,1,1|0,0,0,0|
|2|0,1,2,2|0,0,0,0|1,2,2,2|
|3|0,0,0,0|0,1,1,1|0,0,0,0|
|4|0,1,2,2|0,0,0,0|1,2,2,2|
|5|0,0,0,0|0,1,1,1|0,0,0,0|
|6|0,0,1,1|0,0,0,0|0,1,1,1|

Here is a derivation valid at any even $m\ge4$.

* Without an $H$, there is one invariant for each $e=0,2,4,6$
  when $t\ge2$, generated on the section by
  $(D_+^t D_-)^{e/2}$. For $t=0$ only $e=0$ is allowed.
* For even $g$, let $l=m-g$. At $e=0$ there is one dimension
  for $t\ge l$ and zero below. At $e=6$ there is one dimension
  for $t\ge l+2$ and zero below. Indeed the only tensor is the full
  trace of the symmetric tensor multiplied by the unique exterior
  invariant. It contains the all-third-axis component of the
  symmetric tensor. The exterior factor contributes no third-axis
  index for $e=0$ and exactly two for $e=6$.
* For even $g$ and $e=2,4$, the dimensions for $t<l$, $t=l$ and
  $t\ge l+2$ are respectively $0,1,2$. In degree two the dotted
  singlet in the exterior power is the symmetric square of the
  scalar vector representation. In degree four it is its dual by
  exterior complementation, with trivial determinant twist on $O(3)$.
  Pair with the trace and traceless symmetric-square components of
  the rank-$l$ tensor. Both occur once by harmonic decomposition.
  There are at most $l+2$ third-axis indices. Terms with $l+2$ are
  proportional to the all-third-axis tensor times the unique
  transverse invariant with both third-axis exterior entries present.
  This gives exactly one condition, since the product of the full
  trace and $(D_+^t D_-)^{e/2}$ has a nonzero such term.
  Requiring fewer than $l$ indices kills every component containing
  the all-third-axis tensor. Its rotations span the symmetric power,
  proving vanishing.
* For $g=1$ only odd $e$ contribute. The dotted doublet part for
  $e=1,5$ is a scalar vector, using exterior complementation for
  $e=5$. For $e=3$ its scalar representation is the Young type
  $(2,1)$ by exterior Cauchy. As an $SO(3)$ representation it is
  the tensor product of the vector with its second exterior power
  after removing the third exterior power. It has spins one and two.
  The odd symmetric tensor of rank $l=m-1$ contains spin one once
  and no spin two. The resulting single invariant is permitted by
  simultaneous inversion. At most $l+2$ indices can be along the
  third axis and their number is even, hence at most $l+1$.
  For $t<l+1$ the all-third-axis tensor must disappear. Its rotations
  again span the entire symmetric power. This proves multiplicity one
  precisely for $t\ge m$.

The argument bounds probes on any selection of input rows using at most
one higher coordinate. If the substitution can create products of higher
coordinates, those separate shapes require their own tests.
