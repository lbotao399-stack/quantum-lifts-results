# A dual functional on the determinant relations

Fix the minor size $D=N+1$. Polarize the skew scalar matrices first.
Each occurrence has an ordered pair of distinct slots, joined by its field
edge and carrying its scalar label. A formal generator consists of an ordered
minor $[A\mid B]$ of the symmetric pairing matrix, with $D$ slots on each
side, and an unordered pairing of the remaining slots. Only these ordinary
pairings, and **not** the minor, are drawn as edges together with the field
edges. This leaves $D$ open paths and possibly closed components. Every path
has at least one field edge, since its endpoint is a slot of a scalar.
These conventions apply before identifying equal scalar labels. The proof
below checks the static Young relations and the linear cofactor syzygies.
Their completeness is a separate presentation statement.

## Coefficient pairing and signs

Use commuting variables $x$ for the scalar labels. The auxiliary series has
no constant term and satisfies
$$
 M(-x)^t=-M(x).
$$
Thus an odd-length coefficient is symmetric and an even-length coefficient
is skew. Take a polynomial $P$ homogeneous of degree $D$ in the independent
entries of the series coefficients. Only finitely many coefficients occur.
Assume the following identities for $P$.

* Under constant $g$, $P(gMg^t)=\det(g)^D P(M)$.
* For every nonconstant monomial $h(x)$ and every constant two-by-two
  matrix $E$, put $g(x)=1+t h(x) E$. The coefficient of $t$ in
  $P(g(x)M(x)g(-x)^t)$ is zero, identically in $M$. This includes the
  scalar part of $E$ at positive degree.

Give the endpoints in $A$ colour 1 and those in $B$ colour 2. Write
$e_1,e_2$ for the two coordinate columns. Orient each open path arbitrarily.
For a path from colour $a$ to colour $b$ with field monomial $u$ of degree
$m$, the coefficient direction is
$$
 H_{ab}(u)=u\big(e_a e_b^t+(-1)^{m+1}e_b e_a^t\big).
$$
Assign zero if there is a closed component. Otherwise evaluate
$$
 [t_1\cdots t_D]\;P\!\left(\sum_{s=1}^D t_s H_{a_s b_s}(u_s)\right)
$$
times the following two signs.

1. Take the sign of the permutation from the ordered endpoint list
   $(A,B)$ to the list of oriented path endpoints written in successive
   pairs, start then end.
2. Multiply by $-1$ for each field traversed against its ordered slots.
   An ordinary pairing has no orientation sign.

Permuting path pairs is even. Reversing one path contributes $-1$ from
its endpoint permutation, $(-1)^m$ from the skew fields, and
$(-1)^{m+1}$ from the direction. Their product is $1$. Swapping the
slots of one field changes the answer by the required minus sign.
Permuting equally labelled scalar occurrences preserves the answer.
Only the order **inside each path's monomial** has been forgotten.
This gives a linear detector and does not assert that noncommuting
matrix words themselves are equal.

The displayed coefficient is the mixed derivative at zero. In independent
upper-triangular entry coordinates, each repeated variable of multiplicity
$k$ contributes $k!$ to its matching monomial. An odd diagonal path has
$H_{aa}(u)=2u e_a e_a^t$ and contributes a factor of two. An even diagonal
path contributes zero. A reversed off-diagonal direction carries the
transpose sign already displayed. Thus no extra division by multiplicities
or by the orders of groups of equal paths occurs. All endpoint occurrences
are counted separately even when their colours and field monomials agree.

## Static two-column identities

Permuting either ordered list changes the endpoint sign by the
permutation sign. Interchanging the two lists gives $(-1)^{D^2}$ from
the endpoint order and $(-1)^D$ from the colour swap, with product $1$.
For the straightening relation write $U=(u_0,\ldots,u_D)$,
$V=(v_1,\ldots,v_{D-1})$ for endpoint lists. Colour $U$ by 1 and $V$
by 2, using the order $(U,V)$ in the same coefficient prescription.
The constant infinitesimal matrix $e_2 e_1^t$ recolours each occurrence
of 1 to 2 in turn. The sum vanishes by constant covariance. Moving the
recoloured $u_j$ to the first position of the second list has sign
$(-1)^{D-j}$. Hence the detector annihilates
$$
 \sum_{j=0}^D(-1)^j [U\setminus u_j\mid u_j,V].
$$
This is the alternating two-column straightening relation. Equivalently,
the auxiliary tensor in the unpaired slots transforms by $\det^D$.
The alternating endpoint order transposes its two-row shape $(D,D)$
to the minor shape $(2^D)$. No sum of dimension-dependent multiplicity
is needed to evaluate the displayed generator.

## The positive-mode identity

For $q=\deg h>0$, $E=e_c e_d^t$ and any path direction, direct
multiplication gives
$$
\begin{aligned}
 h E H_{ab}(u)+(-1)^q h H_{ab}(u) E^t
 &=hu\left(
 \delta_{ad}e_c e_b^t+(-1)^{m+1}\delta_{bd}e_c e_a^t
 +(-1)^q\delta_{bd}e_a e_c^t
 +(-1)^{m+q+1}\delta_{ad}e_b e_c^t\right)\\
 &=\delta_{ad} H_{cb}(hu)+(-1)^q\delta_{bd} H_{ac}(hu).
\end{aligned}
$$
Insert $M=\sum t_s H_s$ and extract $t_1\cdots t_D$ in the
infinitesimal identity. The result is a sum over **endpoints** of
colour $d$. Each term recolours one endpoint to $c$ and multiplies
that path monomial by $h$. It has additional sign $(-1)^q$ if that
endpoint is the end of the oriented path, and $+1$ at the start.
This identity also applies when a starting direction is zero. In
that case its two endpoint contributions cancel before insertion.

## Cofactor expansions with an ordinary edge

Use disjoint lists $A=(a_0,\ldots,a_D)$, $B=(b_0,\ldots,b_D)$,
and any further paired slots. Write $g_{ab}$ here for the ordinary
pairing of slots $a,b$. The row expansion at $p=a_i$ is
$$
 L_i=\sum_{j=0}^D(-1)^{i+j} g_{p b_j}
 [A\setminus p\mid B\setminus b_j].
$$
The difference of two expansions is a formal syzygy. An individual
expansion represents a larger minor and need not be zero as a formal
polynomial. We prove the stronger fact that the detector kills
**each** expansion.

Draw just the field edges and the further paired slots. An existing
closed component persists in every term and gives zero. Otherwise the
path ending at $p$ starts at some endpoint $v$, has monomial $h$ and
positive length $q$. Orient it from $v$ to $p$. Remove this path and
delete $p,v$ from $(A,B)$, preserving the order of all other endpoints.
There are now exactly $D$ paths. Use their inherited colours and choose
$d=2$, $c=\operatorname{colour}(v)$ in the positive-mode identity.
If $v$ is a row endpoint the two colour counts before applying the
identity are $(D-1,D+1)$. If $v$ is a column endpoint they are $(D,D)$.
The identity is valid on both lists.

If $b_j=v$, the pairing closes the removed path into a trace and the
term is zero. Otherwise the ordinary edge joins that path to the path
at $b_j$. For a path starting at $b_j$, the new path starts at $v$ and
follows $v$ to $p$, crosses the pairing, then continues as before.
For a path ending at $b_j$, the removed path must be traversed backwards,
giving the additional $(-1)^q$. The field sign for the fixed orientation
$v$ to $p$ is common to the whole sum. These are exactly the two terms
of the positive-mode identity.

For the remaining permutation sign, let $s$ be the zero-based position
of $v$ in $(A,B)$ with $p$ deleted. In this same list $b_j$ is at
position $D+j$. To compare the reduced list with the list in the
cofactor, replace $b_j$ by $v$ at that path endpoint and move it across
the intervening positions. The sign is
$$
 (-1)^{|D+j-s|-1}.
$$
Multiplication by the cofactor sign yields
$(-1)^{i+j+|D+j-s|-1}=(-1)^{i+D-s-1}$, independent of $j$.
The detector on $L_i$ is therefore one common sign times the
positive-mode identity, hence zero. Column expansions follow by
interchanging the lists. This argument allows any extra paired slots,
including chains attached to the removed path. It neither deletes
trace spectators from a nonzero answer nor treats an empty segment
as a positive-degree path. Configurations with a closed trace are
annihilated by the definition of the detector.

## The commutator image and trace multiples

In a variation into an undifferentiated all-scalar sector, a native
one-fermion substitution of the form $\psi\mapsto [X,Y]$ replaces the
marked field edge by the two successive skew scalar edges $X,Y$ with
one ordinary pairing between them, minus the same replacement in reverse
order. The determinant endpoints do not change. Both replacements give
the same path monomial and the same traversal sign, including when the
old edge is traversed backwards, since reversing two skew fields gives
$(-1)^2$. A closed component stays closed. Hence the detector vanishes
on each such variation separately, for every matching and every choice of
the two lists, even when additional scalar occurrences have the same
species. This works for every common coefficient in the native variation.

Multiplying a marked relation by an unmarked positive-length scalar
trace polynomial adds at least one closed component to every summand,
so the detector also vanishes on all those multiples. These checks
concern the indicated image and products. Any use for a larger class
of relations or products requires showing that the class has this form.
