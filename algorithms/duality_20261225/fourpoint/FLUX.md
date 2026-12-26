# Partition of fluxes at a Coulomb wall

[Blowup equation and notation](BLOWUP.md) · [Finite verification](blowup.py)

Let $D$ and $L$ be the charged logarithmic derivatives at $M=0$ and $M=-F$ respectively in the [table](BLOWUP.md#answer). In this calculation $R$ is the Weyl denominator. Let $C_\nu^0,C_\nu^-$ be the two values of $\partial_M\log A_\nu$, with $A_\nu$ the product of [(34)](BLOWUP.md). Denote the flux sums of $Q^{d(\nu)}$ and $Q^{d(\nu)} e^{F\rho\cdot\nu}$ by $\Theta_0,\Theta_F$. Since the charged partition functions at the two masses are one, differentiating (33) requires
$$
\begin{aligned}
 \Theta_0 D
 &=\sum_{\nu\in Q^\vee}Q^{d(\nu)}
 (C_\nu^0+D(S)+D(N)),\\
 \Theta_F R(u)L
 &=\sum_{\nu\in Q^\vee}Q^{d(\nu)}
 \left\{R(u+F\nu)\big(C_\nu^- -\rho\cdot\nu+L(S)-D(N)\big)
 +R(u)(\rho\cdot\nu)e^{F\rho\cdot\nu}\right\}.
\end{aligned}
\tag{37}
$$
The patch notation on a response specifies its two rotations and shifted Coulomb argument. In the second line the north mass is reflected to zero. We keep the minus sign from that reflection.

## Edge terms

For each positive $\alpha$, set $v=\alpha\cdot u$, $a=\alpha\cdot\nu$. Expand the logarithmic derivative in positive powers of $x=e^{-v}$. The coefficients at $x^m$, $m>0$, are the following Laurent polynomials evaluated at $X=e^{-mE},Y=e^{-mF}$,
$$
\begin{aligned}
 c_a^0(X,Y)&=\frac{X^{a+1}-Y^{a+1}}{X-Y}-1
 +\frac{X(X^a-1)}{1-X}+\frac{Y(Y^a-1)}{1-Y},\\
 c_a^-(X,Y)&=\frac{X(X^a-Y^a)}{Y-X}
 +\frac{Y(Y^a-1)}{1-Y}-\frac{X(X^a-1)}{1-X}.
\end{aligned}
\tag{38}
$$
These follow by differentiating the patch difference of $P$ in [the edge calculation](BLOWUP.md#inputs-and-mass-conventions). The factor $m$ cancels the logarithmic denominator. A monomial $X^pY^q$ with coefficient one gives $1/(e^{v+pE+qF}-1)$ after summing over $m$. Its residue in the additive coordinate $v+pE+qF$ is one. For nonzero integers $p,q$, the only terms are at $a=p+q$ with $p,q$ of the same sign. The coefficients are respectively $\operatorname{sign}(p)$ and $-\operatorname{sign}(p)$.

Both sides of (37) are Weyl invariant after division by the exterior $R(u)$ in the second line. For the edge and flux terms this can be checked on a simple reflection. Both polynomials obey $c_{-a}(X^{-1},Y^{-1})=-c_a(X,Y)$ and $c_a(1,1)=-a$. Under reversal of the corresponding positive root, use $z/(1-z)+z^{-1}/(1-z^{-1})=-1$. The change of its resummed edge is $-a$. This cancels the change of $-\rho\cdot\nu$ after reflecting the flux. In the first line this last flux term sums to zero and can be inserted freely. The other roots are permuted.

## Interior and mixed signs

Fix $p,q$ both nonzero, of either sign, and take the wall $v=-pE-qF$ modulo the exponential period. Work on the additive cover with this equality. All final ratios are functions of the root fugacities. Define
$$
 r=p+q-\alpha\cdot\nu,\qquad U=u+pE\alpha^\vee.
$$
For the south patch the ordered labels required to obtain this pole are $(p,r)$, since $p(E-F)+rF+F\alpha\cdot\nu=pE+qF$. For the north patch they are $(r,q)$. A negative pair uses the opposite signed root and the residue in the chosen coordinate acquires a minus sign. Each patch contributes only when its two entries have the same strict sign. Write $n=n_\alpha$. In the two terms the charge exponents complete squares,
$$
\begin{aligned}
 d(\nu)+npr&=npq+d(\nu-p\alpha^\vee),\\
 d(\nu)+nrq&=npq+d(\nu-q\alpha^\vee).
\end{aligned}
$$

For the south term change variables to $\eta=\nu-p\alpha^\vee$. In the first line of (37) the residue of the response is $\operatorname{sign}(p)$. Including the exterior denominator in the second line gives the same sign times
$$
 R(u+F\nu+p(E-F)\alpha^\vee)=R(U+F\eta)
$$
by [(35)](BLOWUP.md). The condition when $p>0$ is $\alpha\cdot\eta<q-p$, reversed when $p<0$.

For the north term set $\eta=s_\alpha(\nu-q\alpha^\vee)$ where $s_\alpha$ is the root reflection. In the first line the residue is $\operatorname{sign}(q)$. On the wall $s_\alpha U=u+qF\alpha^\vee$. Thus in the second line
$$
 -R(u+F\nu)=R(U+F\eta).
$$
The condition when $q>0$ is $\alpha\cdot\eta>q-p$, reversed when $q<0$.

* For opposite signs the regions coincide and contributions have opposite signs. They cancel, with no edge.
* For equal signs the regions are complementary except for $\alpha\cdot\eta=q-p$. Exactly this slice comes from the edge at $\alpha\cdot\nu=p+q$. Both changes of variable coincide there. The coefficients in (38), the minus sign in the reflection of $R$ and $d(\nu)=npq+d(\eta)$ give precisely the same signed summand on this slice.

The resulting sums for equal signs are
$$
 \operatorname{sign}(p)\,Q^{npq}\Theta_0,\qquad
 \operatorname{sign}(p)\,Q^{npq}\Theta_F R(U),
$$
using the Weyl identity from [the mass values](BLOWUP.md#why-the-equations-force-this-answer). These are the required two left residues. This computation used all charges at once, with each coefficient finite.

## Axes and constant

It suffices by reflection to take the nonzero label positive. At $p=0,q>0$ only the north patch contributes. Its transformed region is $\alpha\cdot\eta>q$ and $U=u$. In (38) the coefficient of $Y^q$ is $-1$ for $a>q$ in the first line and for $a\ge q$ in the second. In the latter the equality term multiplies $R(u+F\nu)=0$ on the wall. The edge therefore cancels the patch exactly.

At $q=0,p>0$ only the south patch contributes. Its region is $\alpha\cdot\eta<-p$. Reflect once more to make this $>p$. Now $U=s_\alpha u$, so the second residue changes sign. The two coefficients of $X^p$ in (38) for $a>p$ are $-1,+1$ respectively, zero otherwise. Again the edge cancels the patch.

Finally there is at most a simple unshifted pole in either equation after dividing by $R(u)$ where appropriate. For the second equation (38) has zero constant monomial in $X,Y$, so the only possible such pole comes from $R(u)$ in the denominator. Reflection removes all simple unshifted poles. Every term remains bounded at generic chamber infinity. The difference is therefore a constant in $u$. In the positive chamber all normalized responses and both edge derivatives tend to zero. The two remaining flux terms in the second equation cancel there because $R(u+F\nu)/R(u)$ tends to $e^{F\rho\cdot\nu}$. This proves (37).
