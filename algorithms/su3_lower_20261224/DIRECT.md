# A direct term necessary for closure

[Lower-level result](README.md) · [Colour and path checks](direct.py) · [Coefficient detector](../su3_collision_20261224/REVIEW.md#two-equations-in-three-colours)

In the same $SU(3)$ setting one can require the direct action $Q_2$ in the second equation. The following statement is about a family of **representatives**. It holds for every choice of the undressed polynomial described below and for every solution $X$ of the first equation. It does not exclude removing the property by an arbitrary classical boundary added to the final product.

## A smaller dressing

With $\Phi=x_1$, $p=\operatorname{Tr}\Phi^2/2$, $q=\operatorname{Tr}\Phi^3/3$ and $L_i$ the exterior translations, take
$$
 D_5=p L_3L_2 q-\tfrac32 q L_3L_2 p-\tfrac12(L_3p)(L_2q),\qquad
 D_6=L_3L_2(4p^3-27q^2).
$$
Both have marked closed completions. The subscripts are the lengths. For $l=5,6$ put $a_l=2l-4$. Use the [polynomial extension at the origin](ORIGIN.md) to take a classical cycle $V$ of charges $(k+6-a_l,6,6;0,0)_{k+9-a_l}$ with
$$
 \rho[V]=t^{k-a_l}[O_1],\qquad C V=(-1)^k V .
$$
Here $O_1$ is the [first excited primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary). It has zero diagonal by odd simple length. In the undressed comparison the linear-split shifts at $h=0,1,2$ are $22,19,17$. Hence the bound for extending this class is $\max(17,19-1,22-3,15)=19$ in degree $h-1=2$. The block shifts needed for injection are at most 16. Thus first charge at least 15 suffices. This is $k\ge15$ for $D_5$ and $k\ge17$ for $D_6$.

Write $s=\operatorname{tr}(\phi')^2/2$ for the scalar square in the traceless block, $w=L_3L_2s=(w_2)^1$, $c_{1i}=L_i t$ and $c_{123}=L_3L_2t$. Using $p=3t^2+s$ and $q=-2t^3+2ts$, reduce the restrictions modulo $(s,L_2s,L_3s)$:
$$
\begin{aligned}
 \rho L_3L_2 p&=w+6t c_{123}+6c_{13}c_{12},\\
 \rho L_3L_2 q&=2t w-6t^2 c_{123}-12t c_{13}c_{12},\\
 \rho (L_3p)(L_2q)&=-36t^3 c_{13}c_{12},\\
 \rho D_5&=9t^3 w,\qquad \rho D_6=324t^4 w .
\end{aligned}
$$
As in the [earlier discriminant argument](../su3_collision_20261224/README.md#the-idea), multiplying $O_1$ by a discarded factor leaves only completed threshold products. The other factors of each remainder are central or completed scalar translates. For $U=D_l^2 V$ the coefficient of $t^k$ with no other central letters is exactly $9^2 w^2 O_1$ or $324^2 w^2 O_1$ in block cohomology. In fact a power of $s$ in a remaining term costs two powers of $t$, and a translation on $t$ creates another central letter. The first image vanishes by block injectivity in [the chosen sign](README.md#lifting-the-source-directly), and the second image is nonzero by the same detector.

At $k=15$ the shorter construction gives
$$
\begin{array}{c|c|c|c}
 &j&\text{charges with length}&\text{first nonzero differential}\\\hline
 V&54&(15,6,6;0,0)_{18}&d_1\\
 D_5V&68&(20,7,7;0,0)_{23}&d_1\\
 D_5^2 V&82&(25,8,8;0,0)_{28}&d_2
\end{array}
$$
The first two images are nonzero already on restriction by the [zero- and one-graviton calculation](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md). With $\Lambda$ the coefficient functional and $Q_0X=-Q_1U$ the last line obeys
$$
 \Lambda Q_2U=0,\qquad \Lambda Q_1X=9^2\cdot8\cdot247726080=160526499840 .
$$
We next show why dropping the direct term would invalidate this calculation.

## An isolated component

Write $f=x_{123}$ for the field strength. Select in $Q_2$ the two divided jets consisting of the empty flavour set at dotted orders $(2,0)$ and the field strength at $(0,2)$, in this order, with every other letter undotted. The three selected inputs must carry nine odd indices, hence all three are $f$. For a colour matrix $H$ put $R_H A=[A,H]$ and $f_H=\operatorname{Tr}(Hf)$. The coefficient on $f_H^3$ with the two output colours evaluated at $A,B$ is
$$
 -4\operatorname{Tr}((R_H^3 A) B).
$$
Indeed the [ordered path](../n4_d2_20261219/WARD.md#the-ordered-integral) gives $-1/12$ with labelled reversals. The two divided factorials give four. The two complementary placements have signs $1,-1$ by the [odd difference rule](../su3_collision_20261224/bridge.py). The reversed colour pairing gives another minus by skewness. Thus $6(-1/12)4(1+1)=-4$. Polarizing, on arbitrary polynomials this is the constant-coefficient differential operator with symbol $-\tfrac23 R_H^3$ under the trace pairing. The factor $3!$ has been accounted for.

Apply the classical split and keep two **first** plus derivatives of ghosts, of colours $A,B$, together with the second minus derivative of $f$, of colour $Z$. The two first derivatives can only come from splitting the double-plus ghost, so this component on $f_H^3$ is
$$
 -4\operatorname{Tr}\big((R_H^3[A,B])Z\big).
$$
The two ghost orders are antisymmetrized, cancelling the half in the split. Since brackets span the simple algebra this detects any nonzero value of the previous two-jet operator. Terms with other flavour assignments cannot cancel this component.

## Why it is nonzero on every displayed product

Take the largest degree $m$ in the even field $f$ in $V$, with coefficient polynomial $V_m$ homogeneous of degree $m$ in that field. Then $m\ge1$. Otherwise the central coefficient of degree $k-a_l$ in the block, with no other central letter, would be a closed representative of $O_1$ without $f$. Its length is nine and its total flavour degree is eighteen. It would have to be the product of all nine two-index fermion components. That top exterior element is not closed. Splitting any one of those components gives a nonzero coordinate of a scalar commutator multiplying a distinct eight-fermion monomial.

The highest $f$-degree part of $U$ is exactly
$$
 \big(\operatorname{Tr}(Hf)\big)^2 V_m ,
 \qquad
 H=\begin{cases}
 p\big(\Phi^2-\tfrac23p\,\mathbf1\big)-\tfrac32q\Phi & (l=5),\\
 12p^2\Phi-54q\big(\Phi^2-\tfrac23p\,\mathbf1\big) & (l=6).
 \end{cases}
$$
There is no contraction of the odd spectator coefficients in this component. Work separately on each exterior coefficient. The matrix $H$ is a regular diagonal matrix with real eigenvalues on a dense set up to conjugation. At $\Phi=\operatorname{diag}(1,2,-3)$ the two values are $\operatorname{diag}(-50,40,10)/3$ and $\operatorname{diag}(-600,960,-360)$.

At any such $H$ the derivative of the symbol without its constant factor,
$$
 K\ \longmapsto\ R_H^2 R_K+R_H R_K R_H+R_K R_H^2,
$$
is injective. Between eigenspaces of $R_H$ of eigenvalues $\mu,\nu$ it multiplies each matrix entry of $R_K$ by $\mu^2+\mu\nu+\nu^2$. For real eigenvalues this is positive unless both vanish. Consequently a kernel element commutes with every off-diagonal matrix unit, and tracelessness forces $K=0$.

Set $\ell=\operatorname{Tr}(Hf)$. If the cubic differential killed $\ell^2 V_m$, its restriction to $\ell=0$ would be twice the derivative just displayed applied to the trace gradient of $V_m$ there, up to the nonzero common factor $-2/3$. This follows by distributing the three derivatives over the two linear factors and the polynomial. Injectivity forces that gradient to vanish on $\ell=0$. Euler's identity in $f$ and $m>0$ imply that $V_m$ vanishes on the hyperplane. Now write the nonzero exterior coefficient as $\ell^r P$ with $r\ge3$ maximal. Modulo $\ell^{r-2}$ the cubic gives, before the common factor,
$$
 r(r-1)(r-2)\ell^{r-3}P\, R_H^3\ne0 .
$$
This contradicts vanishing. One can specialize $\Phi$ to a generic real regular spectrum and the other even spectators to keep the chosen coefficient nonzero. Smaller degrees in $f$ cannot cancel the resulting highest degree. This proves
$$
 \boxed{Q_0 Q_2 U=-Q_1^2 U\ne0,\qquad
 Q_0 Q_1 X=Q_1^2 U\ne0 .}
$$
These identities are unchanged on replacing $X$ by $X+Z$ with $Q_0 Z=0$. Only the sum $Q_2 U+Q_1 X$ is closed. In particular the coefficient multiplying the native $Q_2$ is forced to be one if the ordered $Q_0,Q_1$ and this representative are kept fixed.

## Independent calculation with two first fans

The same three jets can be computed without a three-input fan. On $f_H^3$ the first operation must leave a plus ghost and a minus derivative of $f$. Its two oriented placements give twice the same coefficient. The second fan takes this latter letter and the remaining $f$. The input derivative lands on the second endpoint with moment $1/3$ or on the first with moment $2/3$, by the [triangle integrals](../n4_d2_20261219/WARD.md#the-ordered-integral). Include the second derivative factorial, the sign from passing the ghost and the three choices of the first pair. With $R=R_H$ the resulting colour before pairing with $Z$ is
$$
 -4R[B,R^2 A]-8[RB,R^2 A]-(A\leftrightarrow B).
$$
The derivation rule for $R$ reduces this to $4R^3[A,B]$. This is exactly the opposite of the double-plus split of the direct term. The [matrix-unit replay](direct.py) checks the gradients and both routes for the cubes of sums of one, two and three basis elements. Polarization tests the full symmetric cube. The calculation uses only the three-colour algebra.
