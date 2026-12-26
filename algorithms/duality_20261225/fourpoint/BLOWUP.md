# Two adjoint mass derivatives from the blowup equation

[Question](../BLOWUP_TEST.md) · [Flux calculation](FLUX.md) · [Four-dimensional comparison](GEOMETRY.md) · [Finite checks](blowup.txt)

There is a second route to the integrated four-point function for **all simple algebras**. It gives a finite-circle answer first. It uses the zero-background coroot-lattice unity equation for five-dimensional Yang–Mills with an adjoint hypermultiplet. We solve the two relevant linearizations without a choice of class on singular instantons. No input about the four-dimensional duality transformation, the value of any residue, the order of any pole or the charge where it first occurs is needed.

The physical inputs are specified below. The blowup equation for the general adjoint theory is a proposal in the cited works. The result here is an implication, including for the exceptional groups. The discrete-theta theory called $(C_r)_\pi$ there uses a different flux sum and is excluded.

## Inputs and mass conventions

Work at circle radius one. Write $E,F$ for the two rotations, $u$ for the Coulomb parameter and $\mu$ for the equivariant adjoint mass. Set $M=\mu-(E+F)/2$. Use the fugacity $Q$ for unit instanton charge. Remove the electrically neutral coefficient by dividing the instanton series by its value as all positive simple-root fugacities tend to zero. Denote the resulting series by $H(E,F,u,M)$, with term one at $Q^0$. We assume the following.

1. $H$ is Weyl invariant and even in $\mu$. At each charge it and the mass derivatives used below are rational functions of the root fugacities, bounded at generic infinity in each Weyl chamber. At generic independent rotations they are regular at the two mass values in question, as functions over the Coulomb field. The only allowed Coulomb poles are
$$
 1-e^{-\alpha\cdot u-pE-qF}=0,\qquad
 \alpha\in\Delta,\quad p,q>0\text{ integers}.
\tag{32}
$$
   It suffices to assume these conditions for the values and first derivatives at $M=0,-F$. Boundedness follows from an expansion in nonnegative simple-root degrees at the chosen chamber and Weyl invariance. The allowed walls have a geometric explanation in [the fixed-locus calculation](ORBITS.md) and [its circle version](CIRCLE.md). In particular equivariant indices pushed from a proper model over the framed instanton space have this restriction by torus concentration. An arbitrary proposed physical series must still meet the conditions.
2. Use [Duan–Lee–Nahmgoong–Wang, `3, (3.10)–(3.18)](https://arxiv.org/abs/2103.06044) with zero background for the gauge group and flavour flux $-1/2$. Use the untwisted coroot sum in that equation, including for the non-simply-laced gauge algebras. We give the factors explicitly to disambiguate exponential signs. Only the equation and its first derivatives at the stated masses are needed.

Let $\nu$ range over the coroot lattice, $\rho$ be half the positive-root sum, and $d(\nu)$ be the basic quadratic form on fluxes, with $d(\alpha^\vee)=n_\alpha$, the long squared length over the squared length of $\alpha$. In particular
$$
 d(\nu-p\alpha^\vee)=d(\nu)+n_\alpha p(p-\alpha\cdot\nu).
$$
The two patch arguments are
$$
 S=(E-F,F,u+F\nu,M),\qquad N=(E,F-E,u+E\nu,M).
$$
In terms of $\mu$ the mass shifts are $-F/2,-E/2$. In terms of $M$ there is no shift. The normalized equation is
$$
 \left(\sum_{\nu\in Q^\vee} Q^{d(\nu)}e^{-M\rho\cdot\nu}\right) H
 =
 \sum_{\nu\in Q^\vee} Q^{d(\nu)}e^{-M\rho\cdot\nu}
 A_\nu(M) H(S)H(N).
\tag{33}
$$
Here $Q^\vee$ denotes the coroot lattice. All flux sums at a fixed coefficient are finite. The neutral series cancels by taking the charged constant term of the same equation.

For each positive root $\beta$ put $x=e^{-\beta\cdot u}$, $a=\beta\cdot\nu$, $X=e^{-E}$, $Y=e^{-F}$, $Z=e^M$. Omit $a=0$. For $\sigma=\operatorname{sign}(a)$ the factor of $A_\nu$ is
$$
 \prod_{\substack{i,j\ge0\\i+j<|a|}}
 \frac{1-x Z^\sigma X^{\sigma i}Y^{\sigma j}}
      {1-x X^{\sigma i}Y^{\sigma j}}
 \prod_{\substack{i,j\ge1\\i+j\le |a|}}
 \frac{1-x Z^{-\sigma} X^{\sigma i}Y^{\sigma j}}
      {1-x X^{\sigma i}Y^{\sigma j}} .
\tag{34}
$$
These finite factors follow from the perturbative single-particle coefficient
$$
 P(X,Y,Z)=\frac{Z+XY/Z-1-XY}{(1-X)(1-Y)}.
$$
Indeed the coefficient for the ratio of the patches to the original plane is
$Y^a P(X/Y,Y,Z)+X^a P(X,Y/X,Z)-P(X,Y,Z)$. Summing the two finite geometric triangles in (34) gives exactly this Laurent polynomial in the logarithm at degree one in $x$. At degree $m$ substitute the $m$th powers of all variables and divide by $m$. This proves the edge formula without an infinite-product prescription.

The polynomial part of the one-loop logarithm in (3.11) is $-M(M+E+F)\rho\cdot u/(EF)$. The two patches minus the original give **$-M\rho\cdot\nu$**, fixing the exponential in (33) in these conventions. This agrees with the power of $Q_m/\sqrt{q_1q_2}$ in (3.21) when $Q_m=e^{-\mu}$ and $q_i$ are $e^{-E},e^{-F}$. The opposite exponential displayed in (3.17) with the same additive shifts would fail the mass-zero Weyl identity below. The sign here uses (3.11) and the ordinary, unshifted spin trace.

## Answer

Write $[x]=2\sinh(x/2)$ and let $R(u)=\prod_{\beta>0}[\beta\cdot u]$ be the Weyl denominator. For $v=\alpha\cdot u$, $s=pE$, $t=qF$ and $h=s+t$ define
$$
 W_\alpha^{\rm circ}(s)=
 \prod_{\substack{\beta>0\\\beta\ne\pm\alpha}}
 \frac{[\beta\cdot u+s\,\beta\cdot\alpha^\vee]}{[\beta\cdot u]} .
$$
When a constant is subtracted below it always means the limit in the positive chamber. Both $H(0)$ and $H(-F)$ are one, suppressing the other arguments. At $k>0$ the two coefficients of $\partial_M\log H$ are the sums of the following entries over all signed roots and all ordered positive pairs with $k=n_\alpha pq$, after subtraction of the constant of the sum.

| Mass | Term |
|---|---|
| $M=0$ | $\displaystyle \frac{1}{1-e^{-v-h}}$ |
| $M=-F$ | $\displaystyle \frac{[t-s]}{[s+t]}\frac{W_\alpha^{\rm circ}(s)}{1-e^{-v-h}}$ |

Equivalently the second term can be taken as
$$
 \frac{R(u+s\alpha^\vee)}{R(u)}
 \frac{1}{1-e^{-v-h}}.
\tag{35}
$$
Indeed $[v+2s]/[v]=[t-s]/[s+t]$ on that wall, by continuation on the character torus. In the summed expressions unshifted poles are at most simple and cancel by reflection. This includes the components of a nonprimitive root on a covering torus. All terms are bounded at generic chamber infinity. A Laurent polynomial bounded along all generic rays is constant. Thus matching residues suffices. In (35) the subtracted constant per positive root is $e^{s\rho\cdot\alpha^\vee}$ and negative roots contribute zero at infinity.

## Why the equations force this answer

At $M=0$, $A_\nu=1$. Thus $H=1$ is a solution for the mass value. At $M=-F$, (34) telescopes to
$$
 A_\nu(-F)=e^{-F\rho\cdot\nu}\frac{R(u+F\nu)}{R(u)}.
$$
The $N$ mass is minus the sum of its rotations, equivalent by mass reflection to zero. The $S$ mass is again minus the second rotation. With unit patch values the remaining identity is
$$
 \sum_{\nu\in Q^\vee} Q^{d(\nu)} R(u+F\nu)
 =
 R(u) \sum_{\nu\in Q^\vee} Q^{d(\nu)} e^{F\rho\cdot\nu}.
$$
This follows by expanding the Weyl denominator and changing the flux by the same Weyl element in each term. In particular it uses no physical duality transformation.

For uniqueness work in order of increasing instanton charge. A first difference at the zero mass value must obey
$$
 f(E,F,u)=f(E-F,F,u)+f(E,F-E,u).
\tag{36}
$$
Only zero flux can involve the unknown coefficient. At $-F$ the second term on the right is already fixed by the result at zero. The same reasoning applies first to the derivatives at zero, then to the derivatives at $-F$, since the derivative on the $N$ patch is the **negative** of the zero-mass derivative there. All lower terms and all derivatives of known factors cancel in a difference.

If $f$ has a pole (32), choose one with largest $p+q$. To contribute there a patch must have labels $(p,p+q)$ or $(p+q,q)$ before substitution. Each sum is strictly larger. The rotations are independent, so a different root line cannot supply the pole. This contradicts (36), with either one or both terms present. Thus $f$ is a Laurent polynomial, bounded in every chamber, with zero positive-chamber constant. It vanishes. This argument places no a priori bound on the largest label or the order of a pole.

It remains to verify existence for these linearizations. [The flux proof](FLUX.md) matches all poles, including the axes, using (34). It shows where the selection $k=n_\alpha pq$ enters. This is a solution to the two mass problems, without asserting existence or uniqueness for the full nonlinear equation at arbitrary mass.

## Four dimensions

Restore a circle parameter $b>0$ by multiplying $E,F,u,M$ in the exponential formulas by $b$. In differentiating with respect to the **unscaled** $M$ there is an extra $b$. At generic fixed parameters,
$$
 \lim_{b\to0}
 \frac{b}{1-e^{-b(v+h)}}=\frac1{v+h},\qquad
 \lim_{b\to0}\frac{[b(t-s)]}{[bh]}=\frac{t-s}{h}.
$$
The ratios of the other brackets tend to the linear factors in [the discriminant](SHORT.md). A charged constant can be dropped before taking this limit. With $E=1+e,\ F=1-e$, multiplying the first derivative at $M=-F$ by $-1/e$ gives exactly [(23)](ALL.md) up to a constant. If the charged four-dimensional series is regular at the round point, the two zeros at $M=-E,-F$ give the physical second derivative by $\mu=i m$ as in [(27)](GEOMETRY.md). The [sphere calculation](UNITARY.md#reduction-to-one-coordinate) then gives all the proposed modes. This route needs the stated blowup inputs, dimensional reduction and the sphere prescription. It is independent of the Chern class extension.

## Direct substitution

With Python 3.11 or later, python-flint and assertions enabled, run

~~~sh
set -eo pipefail
python3 -Bu blowup.py | diff -u blowup.txt -
~~~

[The program](blowup.py) enumerates the full coroot lattice inside each charge ball by exact completion of squares. It uses the finite triangles at both masses and checks the value and two derivatives of (33), including normalization at infinity. It uses the root product in the table, independently of the shifted-denominator simplification (35). Rational evaluations include $G_2$ through nine and $F_4$ through four. Two additional finite-field evaluations include $G_2$ through fifteen, $F_4$ through six and all three exceptional simply laced groups. The proof for unbounded charges is algebraic.
