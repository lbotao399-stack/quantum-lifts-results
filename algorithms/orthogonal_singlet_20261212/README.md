# A nonzero fourth differential in the SO(19) relative complex

Use the reflection-even holomorphic complex and native $Q_0,Q_1$.
The page statements are conditional on the common formal applicability
and nilpotence hypotheses. No energy-loop order is assigned.

The grade $s$ first-jet weight at $p=10$ is $(10-s,10-s;s,s,s)$.
The one-excess source has $s=6$, weight $(4,4;6,6,6)$ and length 25.
Its fourth-page target has $s=2$, weight $(8,8;2,2,2)$ and length 22.
The physical level is 60. Take the scalar and dotted singlet projection
on every displayed vector. This commutes with both differentials.
Exactness of taking singlets excludes contributions from other types.

The inputs are the orthogonal [Wick map](../orthogonal_wick_20261212/WICK.md),
the [Pfaffian transfer](../orthogonal_wick_20261212/TRANSFER.md),
the [relation proof](NORMAL_FORM.md) and the
[ordered coordinate proof](MOMENTS.md). The [witness](witness.txt)
has 22 leading terms, seven grade-five terms and one grade-four term.
The [verifier](check.py) evaluates them and the entire earlier
relation test over the rational numbers.

## Row prescription

Write the column of scalar variables as $x$, with entries $x,y,z$
in the code, and $U,V$ for the native ghosts. Put
$$
 Q=\begin{pmatrix}0&0&1\\0&1&0\\1&0&0\end{pmatrix},
 \qquad x^t Qx=2xz+y^2.
$$
In native auxiliary directions $H,E,F$ take the linear traceless
matrix $i y H+x E-2z F$. Its determinant is $2xz+y^2$, and the
determinant of the scalar direction matrix $M$ in row convention is
$2i$. Use odd triples $D_+,D_-$ to make the shift
$x\mapsto x+Q^{-1}(D_+ U+D_- V)/2$ in this linear matrix only.
Include the mixed slot $w(UV-VU)1/4$. Thus $w=4z_{\rm native}$
in the Pfaffian transfer. At the ordered level its generating trace
polynomial is $\exp(\operatorname{Tr}_N W)$ with
$$
 B=e^{2W}-1=x^tQx+(D_+^t x)U+(D_-^t x)V+
      (w-D_+^tQ^{-1}D_-/2)UV .
$$

Each line lists a rational multiplier, $s$ and comma-separated strings
of five digits giving the exponents of $x,y,z,U,V$ in this order.

* Degree-two strings select entries of $D_+,D_-$ by ordinary
  coefficient extraction in the displayed order.
* Each higher string denotes a monomial $T$ of degree $m$ and dotted
  degree $g$. Put $a=m-g$. Use
  $$
    C_T=\frac{\Delta_Q T}{a(a+1)},\qquad
    W_T=\frac{Q^{-1}\partial_x T}{2a}-\frac{x C_T}{2},\qquad
    \mathcal O_T=W_T\cdot\partial_x+\tfrac12\operatorname{Tr}_N C_T.
  $$
  Here $\Delta_Q=2\partial_x\partial_z+\partial_y^2$.
  On physical traces take the graded symmetrization of monomials,
  apply the derivative by field substitution and multiply by the
  closed trace in the second term. Both operations preserve defining
  identities. An odd operation uses an odd parameter on the left.
  For signs the row is specified by pullback. Start with the displayed
  $B$ and apply $B\mapsto B+\epsilon(C_T(1+B)+W_T\cdot\partial_x B)$
  in string order. Extract each new parameter on the left, starting
  with the last operation, then extract the original $D$ markers.

For $e$ linear ghost markers let
$$
 j=(e+\sum g)/2,\qquad r=\sum(m-2),\qquad q_s=10-s-j .
$$
Use scalar degree $3s-r+\sum g$ and $[w^{q_s}]$ in the original
Pfaffian. The linear count is $3s-r+2j$ and the Pfaffian degree is
$$
 k=3s-r+2j+q_s=10+2s+j-r .
$$
The test $k\ge20$ is $3+r-j\le2s-7$. Call the left side the defect.
All listed rows pass. Multiply each row by $q_s!/(-4i)^s$ in addition
to its displayed rational multiplier. This gives rational vectors.
Every nonzero auxiliary trace has equally many $E,F$ letters. Since
the linear count has parity $s$, so does its $H$ count, and the row
multiplier removes the imaginary unit.

## Transfer

The displayed operators obey
$$
 \operatorname{div} W_T=\frac{\Delta_Q T}{2a}
      -\frac{(3+a-2)C_T}{2}=0,\qquad
 2x^tQ W_T+(x^tQx)C_T=T .
$$
A homogeneous divergence-free polynomial vector field is a linear
combination of shears $u(v^t x)^b$ with $v^t u=0$ and the indicated
ghost monomial. In the dual tensor space the annihilator vanishes
on $u\cdot v=0$, hence is divisible by its irreducible equation.
This is precisely the image of the transpose of divergence.
Each shear changes one scalar by a polynomial of a distinct fixed
scalar and the diagonal ghosts. Wick evaluation commutes with it by
choosing that fixed scalar as the diagonal direction. For spectators
use multiplicativity. The symmetrized closed trace is unchanged by
Wick since it is polarized from powers of one even linear combination
of scalars and odd multiples of ghosts. Choose that scalar combination
as diagonal. These steps use scalar-axis independence and
multiplicativity of the Wick map.

In the transfer identity there are $3t-r+2j$ remaining linear entries
at output grade $t$. The power of the auxiliary constant in the
classical product equals
$$
 \frac{N}{2}-q_t-\frac{3t-r+2j}{2}=\frac{N-20-t+r}{2}.
$$
Before row scaling the transfer factor is therefore
$$
 (-2\det M)^{s-t}\frac{q_t!}{q_s!}
 \sum_{i=0}^{s-t}2^i\binom{N-20-t+r}{i}\binom{10-s-j}{s-t-i}.
$$
This includes the factor of four from $w=4z_{\rm native}$. After the
indicated row multiplier and testing the output by probes multiplied
by $(-4i)^t$, only the binomial sum and $q_t![w^{q_t}]$ remain.
This is the verifier formula. Only even $t$ occurs.

## Completeness of the earlier quotient

Write $I$ for defining trace identities. By the Wick kernel
construction the earlier ambiguity is the matched image of all
$I_s$ at $s=5,4,3,2$. A $Q_0$ variation of a predecessor identity
can be moved down one grade by the Ward identity since $Q_1$
preserves finite identities. It suffices to generate the quotient
of $I_s$ by such variations at each grade, keeping all subsequent
grades. The [triangular congruence](NORMAL_FORM.md) eliminates closed
spectators and at the largest nonzero $k$ gives positive traceless
congruence invariance.

In the invertible linear chart the only variables needed by such a
functional, apart from the linear slots, are the mixed skew slot modulo
the ideal of the three entries of the linear matrix, and the higher
even homogeneous parts $f_m$ of the determinant of the open-path series.
Indeed positive odd congruence removes the other skew slots. At each
successive odd path degree $m-1$ the contribution to $f_m$ involving
that degree is twice its pairing with the linear part. The rotations
give kernel quotient exactly that scalar polynomial, by the Koszul
argument in the relation proof. Each monomial here has at least two
scalar entries after stripping the dotted markers. Euler differentiation
gives the required section. For nonzero odd linear markers use the
translation $x\mapsto x+Q^{-1}(D_+U+D_-V)/2$. The argument is polynomial
in the higher coefficients on this chart.

The initial series has all $f_m=0$ for $m\ge4$, because the mixed skew
coefficient squares to zero inside one path. At fixed maximal $k$,
multiplying by $\operatorname{Tr} C_T/2$ is insertion of $C_T/2$ times
the path series, modulo higher Pfaffian degrees by scalar congruence.
Substitution gives $W_T\cdot\partial_x$ on the series. They preserve
the linear and residual mixed entries. On the higher determinant
variables their leading increment is exactly $T$ at $D_+=D_-=0$ by
the identity above. Other terms contain a linear ghost marker or an
existing higher determinant variable.

If a nonzero functional killed the tested generators, choose its
largest $k$ and then its smallest nonzero number of higher determinant
factors. At that count take smallest linear ghost degree. Products of
the displayed operators test exactly these coefficients. A collision
differentiating a previously inserted factor involves fewer higher
factors and has already vanished. A term containing an extra linear
ghost marker would require smaller linear ghost degree in the functional.
The leading test is therefore graded symmetric polarization of the
$f_m$ variables and linear ghost markers, with nonzero multiplicity.
The coefficients at $Q$ are invariant under simultaneous connected
orthogonal and dotted rotations. The code takes a complete set of
coefficient pivots of those singlets using the two raising equations
below, with no pole restriction on this input side. This contradicts
nonvanishing. Frame change and polynomiality restore the full scalar
determinant type. Thus the selected rows span modulo subsequent grades.

There are no rows at $s=2,3$, three rows at $s=4$ and 28 at $s=5$.
Their defect multiplicities are $(1,2)$ and $(1,2,7,18)$ respectively.
The length cutoff is exhaustive since $m\ge10$ alone costs at least
seven units of defect. The positive witness uses no completeness
assumption at $s=6$.

## Ordered coefficient verification

Apply [the polynomiality test](MOMENTS.md) in the split chart $2xz+y^2$.
On each tensor-factor list take the monomials of zero simultaneous
weights, so total $x,z$ counts coincide and total $U,V$ counts coincide.
Kill coefficients of $y\partial_x-z\partial_y$ and $U\partial_V$.
Each is a simple root of its own rank-one group. On weight zero the
kernels are the invariant components. At even output grade the scalar
parity also gives invariance under reflection. Delete monomials with
more than $t$ occurrences of $y$, by varying the middle entry of $Q$.
The test space is thus exactly the restriction of all polynomial probes.
Take the residual mixed marker $R$ with its factorial denominator.

If a scalar quadratic matrix $C$ changes $Q$, hold the chart fixed by
subtracting $(Gx)\cdot\partial B$ where $G=Q^{-1} C/2$. Restore
$t\operatorname{tr}G$ from the determinant character. Subsequent
directions $(C',W')$ acquire the derivative
$(-(Gx)\cdot\partial C', G W'-(Gx)\cdot\partial W')$ by the inverse
coordinate change. This is the correction in the routine named
**rotate**. The ordinary product rule on unnormalized derivative
lists gives **dOne**, with the sign of moving an odd coefficient to
the front and sorting the new list. For the initial shift the three
possible $D_+D_-$ pairs are disjoint. Selecting a subset in the
residual $R$ gives $(-1/2)$ per pair with the reordering sign.

## Endpoint and chains

Run from this directory with assertions enabled.

~~~sh
python3 -B check.py
~~~

The combination vanishes against every ordered coordinate at grades
six and four. At grade two it has precisely two nonzero entries $1/8$
and $1/4$ in the verifier probes with respective factor lists empty
and two linear dotted entries. Grade zero has the entry $7/408$.
Truncate at grade two for the fourth differential. The complete earlier
31-row matrix has rank 23 through grade four and 26 through grade two.
Appending the proposed image leaves 23 through grade four and gives
27 through grade two. This excludes cancellation by every earlier
matched combination, retaining the full kernel of earlier choices.

Form the identity series $B_6+\hbar B_5+\hbar^2 B_4$ from the witness
with the coefficients above. In this paragraph $B_s$ denotes identity
vectors. At the lowest order take the ordered adjacent-swap primitive
of its stable coefficient, using the first adjacent inversion in the
order $x,y,z,U,V$. Eliminate repeated ghosts by the native square
split. Eliminate an odd sorted trace by half the difference from
graded reversal. Lift each interchange by its native second jet with
the preceding Koszul sign. Subtract the full $Q_0+\hbar Q_1$ image of
the primitive multiplied by that order of $\hbar$ and continue through
order three. This gives all four chain coefficients by finite sums.
Their required ordered projections vanish by the calculation and the
Wick Ward identity. On specialization the identity vectors disappear.
The negative of the remaining ordered coefficient at order four is
the fourth-page image. Stable homogeneous choices have zero Wick
image by the same Ward argument. Finite homogeneous choices give
precisely the earlier ambiguity already tested. An earlier boundary
source would have zero fourth-page image by the complex identities.
Thus the nonzero quotient proves both endpoints on that page.

## Separate pure endpoint exclusion through grade six

For the original pure endpoint $S^{10}$, the [dual table](dual19.txt)
and [verifier](bound.py) use the same coordinate calculation. Run

~~~sh
python3 -B bound.py
~~~

Each table row gives $t$, a rational coefficient, and a product of
ordered marker entries in the same five-digit notation. The dash is the
empty product. Multiply by $R^b/b!$, where $b=10-t$ minus the total
number of $U$ markers in the product. As in the fourth-page test the
column scaling is $(-4i)^t$. All 2372 coefficients satisfy every raising
equation over the rationals, and the middle-axis bound is checked
separately on every term. Thus this is an honest linear functional on
the entire ordered target. Its value on $S^{10}$ is $2^{10}$, since
at scalar grade zero $B=wUV$ yields the generating series
$\exp(w S/2)$ and the table gives $w^{10}/10!$.

At grade six the additional input multiplicities, by increasing defect,
are $1,2,5,18,37,151$. The verifier uses the prime $2^{61}-1$ only for
choosing spanning input probes. If an integral raising system had a
nonzero rational null vector vanishing on those selected entries, clear
denominators and divide by the common divisor of all components.
Its reduction modulo the prime would still be nonzero, contradicting
the coefficient pivots. The actual 245 transfer pairings are evaluated
in exact rational arithmetic. All vanish. Consequently the pure
endpoint cannot be hit through grade six. Together with the explicit
grade-seven chain in the transfer proof, this gives first hit seven.

## Common check of all three pure targets

The same script also reads [the SO(25) dual](dual25.txt) and
[the SO(26) dual](dual26.txt). Use the row construction above with
general $p,N$. The parameters become
$$
 \begin{aligned}
 q_s&=p-s-j, & k&=p+2s+j-r,\\
 3+r-j&\le p+2s+2-N, &
 \text{binomial sum}&=\sum_{i=0}^{s-t}2^i
      \binom{N-2p-t+r}{i}\binom{p-s-j}{s-t-i}.
 \end{aligned}
$$
Negative upper entries mean the power-series binomial coefficients.
The probe factor is $R^b/b!$ with $b=p-t$ minus the listed number of
$U$ markers. The defect never exceeds six in the tests, so length
eight in the higher monomials still suffices. The table gives all
nonempty input lists by grade. Each entry is a count of tested
generators and need not be their independent rank.

| $N,p$ | Grade 4 | Grade 5 | Grade 6 | Grade 7 | Grade 8 | Rational dual coefficients | Total zero pairings |
|---|---:|---:|---:|---:|---:|---:|---:|
|19,10|3|28|214|outside test|outside test|2372|245|
|25,13|0|1|10|93|809|12407|913|
|26,14|0|1|10|97|858|12415|966|

Every earlier grade has an empty input list. The normalized target
responses are all one, meaning that the dual functional takes value
$2^p$ on $S^p$. With the nonzero higher chains from the
[transfer calculation](../orthogonal_wick_20261212/TRANSFER.md),
the exact first-hit orders are respectively **7, 9 and 9**.

For completeness, the incoming kinematic ceiling follows from the
native charge equations without any auxiliary Taylor symmetry. A
predecessor of order $s$ has weight $(p-s,p-s;s,s,s)$ and length
$2p+s-1$. Both dotted counts must be nonnegative, giving ceilings
10, 13 and 14, respectively. Equality has zero dotted counts and
positive scalar counts, and a classical one-excess input can have
one two-flavour jet and all remaining slots scalar. Thus these are
the maximal orders allowed by charge and length. The earlier
decisive hits remove the respective targets before those ceilings.
Throughout, the one-excess inequality $k+2<3k$ for $k\ge2$ removes
all higher bare kernels on all permitted correction terms, as in
the Wick proof.

The selected input lists are [rows19.txt](rows19.txt),
[rows25.txt](rows25.txt) and [rows26.txt](rows26.txt). Each line gives
the grade and the comma-separated five-digit monomial strings of the
row prescription above. A dash is the empty list. The verifier
regenerates these lists from the raising equations and checks every
line in order.
