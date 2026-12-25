# A first incoming sixth differential

[Examples](README.md) · [Question](EVEN.md) · [Word calculation](CUTS.md) · [Replay](sixth.py)

Let $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ as in the [terminal relative complex](../so_d4_20261220/PROOF.md#terminal-complex). Under its formal hypotheses, for $d\ge3$ take
$$
 N=20+d,\qquad p=10+d,\qquad N-p-2=8,\qquad 2p-N=d .
$$
The first incoming order for $[S^p]$ is **six**. The previous unmarked bound is seven. In $SO(23)$, with the source specified below, the map at level 78 is
$$
 d_6:\ (6,6,6;7,7)_{31}\longrightarrow(0,0,0;13,13)_{26},
 \qquad d_6[V]=\tfrac{2}{65}[S^{13}].
$$
This chain uses only $Q_0,Q_1$. The [transfer to $SO(25)$](#a-representative-requiring-the-direct-sixth-action) gives a product on which the direct $Q_6$ is indispensable for closure.

## The finite identities

Use the [six-marker Pfaffian](../orthogonal_descent_20261219/NINTH.md#the-one-possible-grade-eight-kernel) with $L=\lambda_+$, $M=\lambda_-$, $K=LM$. In the $H$ column put $X_H=U_H+\eta_H L+\xi_H M$ and substitute
$$
 X_H \longmapsto X_H+wX_H K+sX_H^3+\delta X_H^3 K .
$$
Here $\delta$ is the mixed cubic marker called $d$ in that construction and in the code. Take the skew projection on each path before any exchanges. A gaugino moves freely within a trace modulo the terminal equations. Thus all four displayed terms have their indicated coefficients. No correction in a scalar exchange within $X_H^3$ is needed.

Allow $k=0,1$ in dimension $N+2k$. For a row at grade $j$ extract the displayed marker monomial, the six original markers in their original order and the mixed power $t^m$. If there are $i$ copies of $w$, $l$ copies of $s$ and $b$ copies of $\delta$, then
$$
 m=p-j-3-i-b,\qquad e=i+2l+3b .
$$
Apply $\det(\partial_X)^j\partial_{1E}^k\partial_{1F}^k$ at zero. The pencil degree $p+2j+3+2k-e$ exceeds $N+2k$ in every row. These are actual finite identities. Divide each derivative by its [pairing](PLANES.md#two-new-slots-per-free-plane) $D_{j,k}=j!(j+1)!(j+2k+2)!/(2k+2)!$. Keep the ordinary marker coefficients, including their factorials.

With $z=d^2+7d+9$, multiply the rows by $\hbar^{6-j}$ and the following coefficients.

| $j$ | Marker monomial | Coefficient |
|---:|---|---:|
| 4 | $1$ | $d(d+1)(d+3)(3d^3+59d^2+266d+180)/(64z)$ |
| 5 | $1$ | $-3d(d+1)(5d^2+35d+36)/(32z)$ |
| 5 | $w$ | $-3d(d+1)/4$ |
| 5 | $w^2$ | $-d(3d+19)/2$ |
| 5 | $s$ | $d(d+1)/16$ |
| 6 | $w^4$ | $24(d+5)/(d-1)$ |
| 6 | $w^3$ | $-72/(d-1)$ |
| 6 | $w^2s$ | $-1$ |
| 6 | $w\delta$ | $1$ |

The [full trace reduction](CUTS.md) gives for $k=0$ the ordered sum
$$
 -\hbar^6\,\frac{2^{d-1}}{(d-1)!}
 \frac{d(d-2)(d+1)(d+9)}{240z}\,S^p. \tag{1}
$$
For the chain, subtract this entire value from the weighted identities. At each power of $\hbar$ take the [symmetric sorting primitive](../so_d4_20261220/PROOF.md#corrections-and-the-page-quotient) of the current coefficient and subtract its full $Q_0+\hbar Q_1$ variation. This terminates at order six. The leading primitive is $V$. On finite specialization all identities disappear, so the residual is the **negative** of (1) with the factor $\hbar^6$ removed. The chain has one second jet throughout. The positive actions of order $j\ge2$ require $3j$ flavours on inputs carrying at most $j+2$ Taylor slots.

## All earlier images

By the [full finite-identity argument](../orthogonal_descent_20261219/RELATIONS.md), a hit through order five would give a pure value from the sixfold shifted identities through grade five, modulo derivatives of one-second-jet identities. Such a derivative goes down one grade and all those lower relations are included. The upper defect is $2j-8$. Thus grades below four are absent. Grade four has at most one direction. Grade five has at most $1+1+3=5$ by the [contraction count through defect two](../power_rule_20261220/MARKED.md#exclusion-of-every-earlier-image).

At grade five take the unmarked rows with $b=0,1,2$ closed spectators $S$ and mixed exponent $d+2-b$, the $w^2$ row, and the unmarked row with the closed shifted spectator $G=\operatorname{Tr}_N(X_H^2)$. The last uses two fewer linear paths and mixed exponent $d+2$. They belong to the sixfold image by the [two determinant factors from the scalar shifts](../so_d4_20261220/PROOF.md#all-earlier-images). For this comparison multiply each divided row by $m!i!/2^m$ as in the [marked formula](../power_rule_20261220/MARKED.md#full-columns-and-the-native-primitive).

Use the classical six-marker factor at grade four. Write $g=\tau_K((1-U_H^2-U_EU_F)^{-1})$ on the ordered scalar variables, with $\tau_K$ the defining trace with $K$ appended. Let $J$ count the $H$ column of the $K$ half trace-log. Set $S=1$ by homogeneity. The first three ordered rows in grade four have factors
$$
 (d+6-3b)\,g^{d+3-b},\qquad b=0,1,2 .
$$
The fourth has factor $g^{d+3}(d(J/g)^2-2J/g)$. These follow by taking the coefficient of $x$ in the marked formula. The last row has multiplier $d+2$ and the same $g^{d+3}$ as the first, with $G$ kept **inside** the six shifts. Indeed the spectator is independent of the spectral variable and reduces the excess pencil degree by two. These factors multiply the common unmarked Pfaffian.

To see independence, set the scalar second moments to the unit form, both single-gaugino moments to zero and the $K$ second moments to a variable symmetric form $Y$. First turn off all higher moments. Put $B$ equal to the native auxiliary half-trace form, so that $q=\operatorname{tr}(X^{\mathsf T} X B)$ and $q_Y=\operatorname{tr}(X^{\mathsf T}Y X B)$. Here $g=1+q_Y$, $J=-(X^{\mathsf T}Y X)_{HH}$. The constant marker factor is nonzero times $\exp(-q/2)$. After removing the three nonzero multipliers the three consecutive powers of $g$ have successive leading tests $1,q_Y,q_Y^2$ by taking differences. Averaging $J$ in the auxiliary orthogonal group gives $-q_Y/3$, so its linear contribution in the fourth row is in the same span.

For the fourth-degree determinant derivative divide the Gaussian pairing only for this comparison by its constant value $1/46080$ before the marker factor. The linear test on $Y=1$ gives $-12$. The quadratic tests are
$$
 \begin{array}{c|rr}
 Y&q_Y^2&J^2\\ \hline
 1&120&8\\
 \operatorname{diag}(1,0,0)&8&8/5
 \end{array}
 \qquad 120\cdot8/5-8\cdot8=128 .
$$
For the first column vary the scalar form by $tY$. The Gaussian pairing changes by $\det(1+tY)^2$, so the second derivative times four gives the answer. For $J^2$ vary the $H$ coefficient alone for $Y=1$. For rank one the ratio is $1/5$ by the fourth moment of a component of a unit vector in dimension three. The [replay](sixth.py) differentiates the nine entries directly.

Finally set $Y=0$ and allow the ordinary scalar quartic with only its first-flavour component nonzero. Its log insertion is $-q_{\operatorname{diag}(1,0,0)}^2/4$, of nonzero pairing. The $G$ row inserts $(X^{\mathsf T}X)_{HH}-2$, since two shifts on the spectator give $-2\eta_H\xi_H S$. For an auxiliary-invariant insertion of degree $l=0,4$, its ratio to the unmarked row after dropping the stated multipliers is
$$
 -(12-l)/3-2 .
$$
Indeed $H$ averaging gives $q/3$, and varying the Gaussian scale gives $-(12-l)$. These two ratios differ. At $Y=0$ the first three rows coincide after rescaling and the fourth is zero. This proves the fifth row independent.

The grade-four unmarked row has exactly the same leading column as the first grade-five row after division by $d+6$. Hence there is only one remaining combination. Its grade-two coefficient, using the [unmarked residue](../orthogonal_descent_20261219/RESOLVENT.md#native-determinant-extraction), is
$$
 [x^3](1+2x)^2(1+x)^{d+2}
 -(d+6)[x^2](1+x)^{d+3}
 =-\frac{(d+2)z}{3}.
$$
The common grade-two column has constant test $1/384$. No pure nonzero value is left. This excludes **all** earlier primitives. The terminal target has no outgoing map. The constructed source cannot already be a boundary since its nonzero image would then be an earlier target image.

## A representative requiring the direct sixth action

For $k=1$ let $\Phi$ be the retained first scalar and use the same $S$ in the larger defining dimension. In place of (1) the stable value has its $S^p$ replaced by
$$
 -\frac12\left(\operatorname{Tr}(\Phi^2) S^p+
 2\operatorname{Tr}(\Phi L)\operatorname{Tr}(\Phi M) S^{p-1}\right)
 +(d+12)\operatorname{Tr}(\Phi^2 K)S^{p-1}. \tag{2}
$$
The [filtered free-plane coefficient](PLANES.md#the-surviving-coefficient) of the squared free scalar $t_c^2$ is $-S^p$ in the original block. This proves first order six also for (2). Now take $d=3$, and write $V$ for the new leading primitive. Multiply the chain by six copies of $D=\operatorname{Tr}(\Phi f+x_{13}x_{12})$ using the marked product. The field strength $f=x_{123}$ on the free plane has coordinate $f_c$. The map at level 130 in $SO(25)$ is
$$
 \begin{aligned}
 (20,12,12;7,7)_{45}&\xrightarrow{d_6}(14,6,6;13,13)_{40},\\
 [t_c^8 f_c^6]\, d_6[D^6 V]&=-\frac{128}{65}[S^{13}]\ne0 .
 \end{aligned}
$$
The [mixed-input test](SHORTER.md) applies since $25-2(13-6)=11$. Thus $Q_0Q_6(D^6V)\ne0$ and the direct term is forced independently of every earlier correction to this leading polynomial.
