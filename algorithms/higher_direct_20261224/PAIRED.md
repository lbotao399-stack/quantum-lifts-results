# A cubic path and two odd quadratic paths

[Seventh differential](SEVENTH.md) · [Paired resolvents](../orthogonal_descent_20261219/RESOLVENT.md) · [Polynomial checks](paired.py)

Use $L=\lambda_+$, $M=\lambda_-$, $K=LM$ and the [original pencil](../power_rule_20261220/MARKED.md#marked-rows) with its six shifts. In the shifted column $X_H=U_H+\eta_H L+\xi_H M$ make the change
$$
 X_H\longmapsto X_H+\rho X_H K+\alpha X_H^2L+\beta X_H^2M+\delta X_H^3K .
$$
Apply the skew projection before exchanges. Here $\alpha,\beta$ are odd, in that order, and $\rho,\delta$ are even. Take the **sum** of the $\alpha\beta$ and $\delta$ coefficients. The two odd paths replace four scalar entries and one mixed entry by two. The cubic replaces three scalar entries and one mixed entry by one. The decrease in pencil size is three in both cases.

At spectral argument $v$ let $T(v)$ be this sum after extracting the six shifts divided by the same six-shift coefficient without the new paths. Set the mixed and $\rho$ markers to zero in the ratio. Their exponential multiplies numerator and denominator equally, since two copies of the same gaugino vanish in a trace. Use the [paired variables](../power_rule_20261220/MARKED.md#the-even-variation)
$$
 \zeta=\hbar\det X,\quad z=-\zeta,\quad
 v=u+2\zeta a,\quad w=-u+2\zeta a,\quad x=\zeta a/u,
 \qquad g_v=a(u+\zeta a),\quad g_w=a(-u+\zeta a).
$$
Here $X$ is the scalar marker matrix, $g_v$ the mixed resolvent and $a$ even in $u$. With $J$ the $H$ count of the mixed half trace-log, $b=J/(u^2a)+x+2x^2/3$ is even and starts at two $H$ slots. We prove
$$
 \boxed{\displaystyle
 \frac{T(v)}{u^4a}=C-9b^2-4x^2+14x^2 b-\frac{10}3x^4
                       +14xb-\frac{25}3x^3 .} \tag{1}
$$
The remainder $C$ is even in $u$ and starts at **six** $H$ slots. The count includes one such slot in each $\zeta$. All transverse terms are retained. The temporary ratios are formal series with $S=\operatorname{Tr}_N(K)$ inverted. Clearing the localization is valid by stable freeness.

## Single resolvents with an axial insertion

In the [Pauli basis of the cut equation](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators) use $H=\sigma_1$, $A=V_1=-U_H$, $Z=H A-E U_E-F U_F$, $R_v=(v-Z)^{-1}$. Write $\tau_K$ for the defining trace with $K$ appended and $\langle\,\rangle$ for the auxiliary half trace. For a temporary constant shift $A\mapsto A+\epsilon\,1$ in all occurrences including $Z$, use a dot for the derivative at zero at fixed spectral argument. Define
$$
 F_n(v)=\tau_K(R_v A^n),\qquad
 f_n(v)=\langle F_n(v)\rangle,\qquad
 l_n(v)=\langle H F_n(v)\rangle .
$$
At zero shift $F_0=g_v1_2$, $f_n=0$ for odd $n$ and $l_n=0$ for even $n$ by skew reversal and auxiliary symplectic transpose. In particular $l_1=-J$. Here $\Delta$ subtracts the value at $w$ from that at $v$.

The following identity holds also with the constant shift.
$$
 f_{n+1}=v l_n+
 z\sum_{\substack{i+j=n-1\\\mathrm{splits\ of\ the\ axial\ power}}}
 (f_i f_j-l_i l_j). \tag{2}
$$
Indeed $2A=ZH+HZ$. Cycling the factors gives the first term and half the trace of $H R_v[A^n,Z]$. In the commutator cut only $R_v$ can contain a complementary letter. The auxiliary contraction
$$
 \sum_{\substack{j,k=1,2,3\\\mathrm{Pauli\ directions}}}
 \epsilon_{j1k}\sigma_k B\sigma_j
 =2\mathrm i(\langle B\rangle H-\langle HB\rangle1_2)
$$
gives the displayed products.

For independent $v,w$, write $B(v,w)=v^2-w^2+4z(g_v-g_w)$. Without the shift,
$$
 B(v,w)\tau_K(R_v H R_w A^n)
 =(v-w)(H F_n(w)+F_n(v)H)-2\Delta F_{n+1}. \tag{3}
$$
Insert $2[Z,A]=[Z^2,H]$ between the resolvents. Use $Z^2R_v=v^2R_v-v-Z$ and the axial anticommutator. Cutting the two resolvents instead gives the term with $4z(g_v-g_w)$ on the left. For a constant shift in any Pauli direction the additional term on the right is
$$
 4z\,\Delta l_0\,\tau_K(R_v R_w A^n),
$$
where $g_v$ in $B$ is then the scalar part $f_0(v)$. This follows from the second term of the same Pauli contraction. A shift in either other direction leaves the axial power fixed. Constant shifts preserve the splitting equation by substitution.

At the pair $B=0$, the first variation of $f_0$ under any constant shift is zero by reversal. The first variation of the traceless part of $F_0$ has equal values at the two spectral arguments. Indeed the variation of a trace by a constant shift has opposite reversal parity and obeys exactly the single-gaugino cut equation by the product rule. The [antisymmetric Pauli contraction](../orthogonal_descent_20261219/RESOLVENT.md#resolvents) gives $2\mathrm i(v-w)$ times the difference of each component at $B=0$, hence zero. This applies both to a constant shift and to replacing $\tau_K$ infinitesimally by $\tau_L$ or $\tau_M$. Thus (3) at the pair holds unchanged through first order for all these variations.

Use $\Delta F_{n+1}=u(H F_n(w)+F_n(v)H)$ there. For any such variation, written here with a dot, (2) gives $\dot f_1=v\dot l_0$. Consequently
$$
 \Delta l_1=2\zeta a^2u,\quad
 \Delta l_3=u(f_2(v)+f_2(w)),\quad
 \Delta\dot l_2=4\zeta a u\dot l_0,\quad
 \Delta\dot l_4=u(\dot f_3(v)+\dot f_3(w)). \tag{4}
$$
For a trace variation the dot acts only on the trace functional. The last equation will be used for the axial shift.

## Two insertions

For nonnegative powers $p,q$ let
$$
 D_{pq}=\tau_K\langle H A^p R_v H A^q R_v\rangle,\qquad
 \beta_q=-\partial_v l_q .
$$
Divide (3) by $v-w$ before setting $w=v$. Its $H$ component is
$$
 \beta_{q+1}=(v+2z\partial_v g_v)D_{0q}-f_q .
$$
Moving a single axial factor between the two powers gives
$$
 D_{p+1,q}-D_{p,q+1}
 =2z(D_{0q}\beta_p-\beta_q D_{0p}).
$$
Indeed $[A,R_v]=-R_v[Z,A]R_v$. Cuts in the two adjacent resolvents cancel, having equal arguments. The third resolvent splits the trace into $\tau_K(R_v H A^q R_v)$ and $\tau_K(R_v H A^p R_v)$ with the Pauli contraction in reverse order. Their half traces are $\beta_q,\beta_p$ and their $H$ components $D_{0q},D_{0p}$. In particular
$$
 D_{22}=D_{04}+2z(D_{02}\beta_1-D_{00}\beta_3)
       =D_{04}+2z(f_2D_{00}-g_vD_{02}).
$$
The spectral derivatives cancel. With the axial shift put $P=\dot l_0=D_{00}$ and $Q=\dot l_2=D_{02}+2l_1$. The direct cubic contributes $-l_3$. The two odd variations in the same trace contribute $D_{22}$. Together their entry in the exponent is
$$
 U=D_{22}-l_3
 =\dot l_4-5l_3+2z\{f_2P-g_v(Q-2l_1)\}. \tag{5}
$$


## All eight odd markers

Before extracting the markers, the first derivatives of the ordinary half trace-log in odd directions use $\tau_L,\tau_M$. The coefficients of one plus and one minus marker in the exponent are the negative second derivatives of the $K$ half trace-log. This sign comes from moving a marker through its preceding gaugino. The basic $H,H$ entry is $P$, the $H,\alpha$ or $H,\beta$ cross entry $Q$ with the plus marker written first, and the new diagonal entry $U$ after adding the cubic. Adding the cubic to this entry works because putting the new pair after the six markers costs an even permutation. This description follows by expanding the trace-log, with the constant shifts made inside the quadratic paths as well. It retains arbitrary products of the odd first derivatives.

In the fourth plus and minus directions subtract $2\zeta a u$ times the corresponding $H$ shift direction. These triangular operations have determinant one on the two exterior triples extended by one marker each. The first derivatives and all cross entries are now even by (4), including the two transverse derivatives. The original constant-shift block and its first derivatives are even by the same variation argument following (3). The changed fourth diagonal entry is
$$
 U-4\zeta a u Q+4\zeta^2a^2u^2P .
$$
Its odd part gives exactly the odd part of $T$ since it multiplies the unaltered six-marker extraction. Write $\bar l_1,\bar Q$ for the two arithmetic means at $v,w$. Equations (2) and (4) give
$$
\begin{aligned}
 f_2&=v l_1+zg_v^2, &
 \dot f_3&=v Q+2zP(vg_v-l_1),\\
 \Delta l_3&=4\zeta a u\bar l_1-2\zeta^3a^4u, &
 \Delta \dot l_4&=4\zeta a u\bar Q+4\zeta P\bar l_1 u-8\zeta^3a^3uP .
\end{aligned}
$$
Substitution in (5) yields
$$
 \Delta U=8\zeta a u\bar Q-28\zeta a u\bar l_1+2\zeta^3 a^4u.
$$
Using $\bar l_1=u^2a(-b+2x^2/3)$ gives the odd part $14xb-25x^3/3$ in (1).

## The six-slot bound

For this calculation discard degrees at least six in the $H$ column, including one for every $\zeta$. Negating both $u$ and the column takes $Z$ to $-HZH$ and $v$ to $-v$. In particular $x$ changes sign and $b$ does not. The even part of the diagonal entry has even column degrees. The changed first derivatives in the fourth direction have odd column degrees and start at degree at least three. Indeed before the subtraction they have at least two axial factors. The subtracted $H$ first derivative has at least one, since $\tau_D\langle H R_v\rangle$ vanishes with $A=0$ for $D=L,M$ when $\zeta=0$. At $A=0$ the two diagonal resolvents have equal traces by cyclicity. The transverse cross entries with the new direction are also odd in the column and start at least at three, since the original cross entries use at least two axial factors and the $H$-transverse entries vanish at degree zero.

The changed cross entry with $H$ is $\bar Q$ and starts at degree two. At degree zero $P=a$, since $R_u H R_u=H/(u^2-Z^2)$ when $A=0$ and $\zeta=0$. The $H$ pair then separates in the six-marker extraction. Hence through degree four the only extra even contribution beyond the changed diagonal is $-\bar Q^2/a$, from interchanging the two minus markers. No assumption of commuting odd first derivatives enters this step.

For the remaining short expansion write $y=P/a$ and $q=\bar Q/(u^2a)$. Then $y-1,q$ start at degree two. Upon differentiating the explicit axial powers,
$$
 \dot f_3=3 f_2+\tau_K\langle R_v H R_v A^3\rangle,\qquad
 \dot f_5=5 f_4+\tau_K\langle R_v H R_v A^5\rangle.
$$
The remainders have at least three and five slots respectively. In $\dot f_3-3 f_2$ the degree-two part after division by $u^3a$ is $[q+3b-2x^2]_2$, so $[q]_2=[-3b+2x^2]_2$. Equation (2) gives
$$
 l_3=\frac{f_4-z(2g_v f_2-l_1^2)}v,\qquad
 \dot l_4=\frac{\dot f_5-2z(g_v\dot f_3+v f_2 P-P l_3-l_1 Q)}v .
$$
In (5) the $5 f_4/v$ terms cancel. All remaining occurrences of $f_4$ cost at least five slots. Substituting $v=u(1+2x)$ and keeping even degrees through four gives
$$
 \left[\frac{U(v)+U(w)}{2u^4 a}\right]_{\le4}
 =\left[8b x^2+2q x^2-\frac{10}3 x^4+4x^2(y-1)\right]_{\le4}.
$$
Here $[\,]_{\le4}$ keeps at most four axial slots. Subtract $4x^2 y+q^2$ for the shift of the fourth diagonal and the cross term. The result is $-9 b^2-4x^2+14x^2b-10x^4/3$ through degree four. Evenness excludes degree five. This proves (1).

The [scalar replay](paired.py) verifies the two differences and the degree-four expansion. The [independent trace replay](seventh.py) checks the same pair of odd paths and the cubic by reducing the original trace-log in two word sections without using (1).
