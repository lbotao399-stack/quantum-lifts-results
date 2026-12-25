# Four-dimensional spins of the first operators at each charge

[Orientation projection](README.md) · [Small character calculation](CHECKS.md) · [Mode proof](../tower/PROOF.md)

Use the Schur energy $E$, $SU(2)_R$ weight $R$, spins $j_1,j_2$, charge $r=j_2-j_1$ and weight $h=E-R=R+j_1+j_2$ of [Beem et al., (3.1)–(3.7) and table 1](https://arxiv.org/abs/1312.5344). The Macdonald index counts Schur operators with sign $(-1)^F$ for fermion number $F$ and fugacities
$$
 q^{h-R-r}t^{R+r}=q^{2j_1}t^{R+r}.
$$
The [orientation projection](README.md#why-the-sign-is-fixed) separates the signs using an exact internal symmetry. Thus a vanishing coefficient in one orientation parity excludes an operator of that parity.

## Two bounds on R

For the $m=n-2$ flavours the single half-hyper and vector characters before gauge integration are [Gadde et al., (4.3)–(4.4)](https://arxiv.org/abs/1110.3740)
$$
 \frac{\sqrt t}{1-q},\qquad -\frac{t+q}{1-q}.
$$
Only quarks carry flavour boxes. A finite irreducible representation with diagram $\lambda$ of $|\lambda|$ boxes needs at least $|\lambda|$ quarks. This remains true with a reflection in the colour trace. Every term therefore has $t$ power at least $|\lambda|/2$. Apply the same argument to the conjugate state, which reverses $r$, interchanges spins and preserves the flavour type. With the absence of cancellations this gives a bound on every physical Schur state,
$$
 \boxed{R\ \ge\ \frac{|\lambda|}{2}+|r|.}
$$

For the other direction the $SU(2)_R$ tensor rule bounds $R$ of each Schur coefficient by the sum of the two input weights. Twisted translation rotates the input multiplet and spacetime differentiation does not increase $R$. This is the selection rule in [the twisted product (2.29)–(2.32)](https://arxiv.org/abs/1312.5344). Each $B_\pm$ has $R=(m+1)/2$. Every component of the polarized top $v_p$ therefore has $R\le p(m+1)/2$, including each possible $R$ component of a superposition. We do not assume that all flavour current modules are graded by $R$.

## Extremal charges

At $r=p/2>0$ the [unique first top](../tower/README.md#the-full-space) has $|\lambda|=mp$. The two bounds agree. Using $h=p(n+p-1)/2$ gives
$$
 \boxed{\begin{aligned}
 R&=\frac{p(n-1)}2,& E&=\frac{p(2n+p-2)}2,\\
 j_1&=\frac{p(p-1)}4,& j_2&=\frac{p(p+1)}4 .
 \end{aligned}}
$$
At $r=-p/2$ interchange $j_1$ and $j_2$. This holds for all $p\ge1$ in $SO(n)$ and all positive even $p$ in $O(n)$. Each state is a conformal primary since a Schur translation would have a parent with the same $r$ and smaller $h$.

For a partition $\nu$ with at most $m$ rows, acting by $|\nu|$ mode-minus-one currents in the [maximal-box component](../tower/README.md#holding-the-old-flavour-representation-fixed) gives the same pair of spins at flavour $2\nu+(p^m)$. Both bounds increase by $|\nu|$. The weight increases by $|\nu|$ and the energy by $2|\nu|$. There is no translation from lower weight at this charge and flavour, again by the maximal-box bound.

## The neutral top

Take the flavour type $(2^m)$ at $h=m+3$. The neutral polarized top has $m\le R\le m+1$. The possible values are integral, since $h-R=2j_1$ is integral at $r=0$. To exclude mixing, the [character computation](CHECKS.md#four-copies-at-the-smallest-t-power) gives
$$
 [q^3t^m\,\chi_{(2^m)}]\,\mathcal I_{O(n)}=4 .
$$
Here brackets select the coefficient of the indicated powers and irreducible flavour character in the Macdonald index $\mathcal I$. Only charges $-1,0,1$ can occur at this weight. The charge $+1$ copy has $R+r=m+2$ and the charge $-1$ copy has $R+r=m$. Thus there are exactly **three neutral copies at $R=m$**.

These three copies all come from currents. Use the positive-half meson matrix $M=Q^tQ$ of the [current calculation](../tower/OPE.md), where $Q$ is the quark matrix restricted to its positive flavour columns. In the following determinant use scalar variables $u_0,u_1,u_2,u_3$ to distinguish derivative orders,
$$
 \det\left(u_0 M+u_1\partial M
                 +u_2\frac{\partial^2 M}{2!}
                 +u_3\frac{\partial^3 M}{3!}\right).
$$
Extract the coefficients of $u_0^{m-1}u_3$, $u_0^{m-2}u_2u_1$ and $u_0^{m-3}u_1^3$. They are highest vectors in the doubled rectangle by covariance under changes of positive flavour frame. The positive-half currents commute. The upper bound is $R\le m$ by the $m$ factors and the lower bound is $R\ge m$.

Their [matrix of pairings with three diagonal probes](CHECKS.md#the-three-current-probes) is
$$
 \frac{2^m n!}{6}
 \begin{pmatrix}
  2(n+3)&-2(n-3)&0\\
  -2&2(n+6)&-2(n-4)\\
  0&-12&36
 \end{pmatrix}.
$$
The integer matrix has determinant $48(n+5)(2n+15)$. This proves independence at every $n\ge5$. The probes may be projected to the dual flavour type because the kets already have the indicated type.

The neutral top is affine primary, hence orthogonal to all these probes. Two-point functions between different $R$ vanish by the four-dimensional $SU(2)_R$ selection rule. The three probes detect the whole neutral $R=m$ subspace of this flavour type. Therefore **the neutral top has pure $R=m+1$**. This step is necessary because a two-dimensional primary need not a priori have definite four-dimensional $R$.

## Which short multiplets?

All three affine primaries at $p=2$ are Virasoro primary by the Sugawara relation. They are four-dimensional conformal primaries in the Schur sector, since the sole Schur translation and its adjoint act as $L_{-1},L_1$. Each is a supersymmetry descendant. In the notation of [Beem et al., table 1](https://arxiv.org/abs/1312.5344), $\widehat{\mathcal C}$ is the short multiplet whose Schur representative is obtained by one supercharge of each chirality. Its subscript gives the $SU(2)_R$ weight and spins of the **superconformal primary**.

| $r$ | $E$ | $R$ | $(j_1,j_2)$ of the Schur operator | Parent multiplet |
|---:|---:|---:|---:|---|
| $1$ | $2n$ | $n-1$ | $(1/2,3/2)$ | $\widehat{\mathcal C}_{n-2(0,1)}$ |
| $0$ | $2n$ | $n-1$ | $(1,1)$ | $\widehat{\mathcal C}_{n-2(1/2,1/2)}$ |
| $-1$ | $2n$ | $n-1$ | $(3/2,1/2)$ | $\widehat{\mathcal C}_{n-2(1,0)}$ |

In particular projecting old current words onto definite four-dimensional $R$ at this weight still gives zero pairing against the neutral top. This excludes a spurious neutral direction obtained by separating the $R$ components of those words. It does not impose a comparison on unrelated multiplicity spaces.
