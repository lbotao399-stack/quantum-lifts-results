# The orthogonal trace identity at every order

Use the [Pfaffian and native jet conventions](FIRST.md). All identities below take place **modulo the images of the actual one-second-jet equations** in stable defining traces with empty trace $N$. They survive finite specialization. No division by $\hbar$ occurs. We first work with formal Laurent series at infinity. At every fixed marker weight the construction takes finitely many trace operations.

## The equations and multiplication by spectators

Let $K=LM$ in this order, where $L,M$ are the two first gauginos. The classical differential of the second jet merging a gaugino and another first jet is their graded commutator, with the divided square rule for equal odd letters. Every positive kernel vanishes on that primitive by scalar count. Hence $L,M$ move through any first jets with the graded signs and $L^2=M^2=0$ in a trace. In particular $LM-ML=2K$ there.

With one second jet, a positive kernel can only be $Q_1$ on a scalar-pair jet and the complementary scalar. All other letters are first jets. If the two selected letters are in different traces, each opened trace contains a commutator with a gaugino after cyclic rotation. Moving it around the remaining word gives zero by the preceding exact exchanges, also with any spectators. Thus the space of equations is an ideal for ordinary multiplication by first-jet trace polynomials. This argument is confined to this terminal problem.

Write $\tau,\tau_L,\tau_M,\tau_K$ for the ordinary defining trace of a scalar word, respectively with no insertion or with the indicated insertion appended. For the scalar marker matrix $X$ in [the first calculation](FIRST.md), call the three column combinations of the scalars $U_H,U_E,U_F$. Use the three auxiliary Pauli matrices
$$
 \sigma_1=H,\qquad \sigma_2=E+F,\qquad
 \sigma_3=-\mathrm i(E-F).
$$
In this calculation use
$$
 Z=-H U_H-E U_E-F U_F
   =\sum_{\substack{1\le i\le3\\\mathrm{auxiliary}}}\sigma_i V_i,
 \qquad z=-\hbar\det X .
$$
Thus $v-Z$ has exactly the **plus** sign of the original pencil. The change from $U$ to $V$ has determinant $-1/(2\mathrm i)$. Temporary complex coefficients disappear on returning to the native basis. Write $\epsilon_{ijk}$ for orientation in this order, with $\epsilon_{123}=1$.

In a trace with $[V_i,V_j]$ first, cut the rest $w$ at each complementary scalar $w=A V_k B$. Sum the following entries over all such cuts with multiplier $\mathrm i z\epsilon_{ijk}$. This is the full value of the trace with that commutator.
$$
\begin{array}{c|l}
\text{insertion}&\text{entry at the cut}\\ \hline
 K&\tau_K(A)\tau_K(B)\\
 L\text{ or }M,\ \text{denoted by }D&
 \tau_K(A)\tau_D(B)+\tau_D(A)\tau_K(B)\\
 1&\tau_K(A)\tau(B)+\tau(A)\tau_K(B)
 -\tau_L(A)\tau_M(B)+\tau_M(A)\tau_L(B)
 -4(-1)^{|A|}\tau_K(A^{\rm rev}B).
\end{array}
$$
Here $|A|$ is the number of scalar letters, and $\mathrm{rev}$ reverses them. Indeed the [native completeness calculation](THIRD.md) gives the matrix between the two positions, after taking out $-2\hbar$ in the original scalar order,
$$
 -\tau_L(A)M+\tau_M(A)L+\tau_K(A)1+\tau(A)K
 -4(-1)^{|A|}A^{\rm rev}K .
$$
Multiply by $B$ and the desired insertion. For instance with $L$ appended the first term gives $+\tau_L(A)\tau_K(B)$. Contraction with the scalar determinant gives the multiplier above.

## Resolvents

Denote half the auxiliary trace by $\langle\ \rangle$, and set $R_v=(v-Z)^{-1}$. The scalar traces are cyclic. For either $D=L,M$ the trace $\tau_D$ on scalar words is still cyclic. Under word reversal the signs of $\tau,\tau_K$ are $(-1)^{|w|}$ and that of $\tau_D$ is the opposite. The auxiliary symplectic transpose negates each $\sigma_i$ and reverses products. Thus $\tau_K(R_v)=g_v1_2$ and $\tau(R_v)=f_v1_2$, defining two scalars. In contrast $\tau_D(R_v)$ is traceless. Its component along $\sigma_i$ is $b_{D,i}(v)=\tau_D\langle\sigma_i R_v\rangle$.

For any one of these trace operations $\tau_J$ put
$$
 T_J(v,w)=\sum_{\substack{1\le i\le3\\\mathrm{auxiliary}}}
  \tau_J\langle \sigma_i R_v\sigma_i R_w\rangle,
 \qquad T=T_K .
$$
Throughout, $w$ as a spectral variable is independent of $v$ until the indicated substitution. Put
$$
 A_{J,qi}=\tau_J\langle\sigma_q R_v[Z,V_i]R_w\rangle .
$$
Since $\{Z,\sigma_i\}=2V_i$, we have $[Z,V_i]=[Z^2,\sigma_i]/2$. Using $Z^2R_v=v^2R_v-v-Z$ and $\sum_{\substack{i=1,2,3\\\mathrm{auxiliary}}}\sigma_i Z\sigma_i=-Z$ gives
$$
 2\sum_{\substack{i=1,2,3\\\mathrm{auxiliary}}}A_{J,ii}
 =(v^2-w^2)T_J-(v-3w)g_{J,v}-(3v-w)g_{J,w},
 \qquad g_{J,v}=\tau_J\langle R_v\rangle .
$$

On the other hand cut in $R_v$ or in $R_w$ using the table. At a cut the auxiliary series is replaced by $R_v\sigma_k R_v$ or $R_w\sigma_k R_w$, respectively, with the two sides evaluated by the two trace operations. For fixed $i$ the identities are
$$
 \sum_{\substack{j,k=1,2,3\\\mathrm{auxiliary}}}
 \epsilon_{jik}\sigma_k B\sigma_j
 =2\mathrm i\big(\langle B\rangle\sigma_i-\langle \sigma_i B\rangle1_2\big),
 \qquad
 \sum_{\substack{j,k=1,2,3\\\mathrm{auxiliary}}}
 \epsilon_{jik}\sigma_j B\sigma_k
 =-2\mathrm i\big(\langle B\rangle\sigma_i-\langle \sigma_i B\rangle1_2\big).
$$
For $K$ the cut adjacent to the commutator therefore supplies $-2zg_v$ and $2zg_w$ multiplying the same two-resolvent trace. Put $B(v,w)=v^2-w^2+4z(g_v-g_w)$. We obtain
$$
 \boxed{B(v,w)T(v,w)=(v-3w)g_v+(3v-w)g_w.} \tag{1}
$$

Choose $v,w$ with difference $2u$ and $B(v,w)=0$. There is a unique solution $v=u-2za,\ w=-u-2za$, where $a=(g_v-g_w)/(2u)$ is found recursively at infinity, starting with $S/u^2$. The recursion is unchanged under $u\mapsto-u$ with the two values interchanged. Thus $a$ is even in $u$. Equation (1) gives
$$
 g_v=a(u-za),\qquad g_w=-a(u+za).
$$
Here and below products such as $a(u-za)$ mean multiplication by $u-za$ with $a$ evaluated at $u$.

The components with a single gaugino satisfy $b_{D,i}(v)=b_{D,i}(w)$ at these two values. To see this, use $A_{D,qi}$ with the antisymmetric contraction $\epsilon_{qi\ell}$. The cuts where the adjacent factor has $D$ leave $\tau_K\langle\sigma_q R_v R_w\rangle=0$, since $R_vR_w=(R_v-R_w)/(w-v)$. The other cuts give the same multiples as above. On the commutator side use
$$
 \sum_{\substack{q,i=1,2,3\\\mathrm{auxiliary}}}
 \epsilon_{qi\ell}\sigma_q Z\sigma_i=-2\mathrm i V_\ell,
 \qquad \tau_D\langle V_\ell R_v\rangle=v b_{D,\ell}(v).
$$
The last equality follows by cyclicity and $\{Z,\sigma_\ell\}=2V_\ell$. This gives
$$
 B(v,w)\sum_{\substack{q,i=1,2,3\\\mathrm{auxiliary}}}
 \epsilon_{qi\ell}\tau_D\langle \sigma_q R_v\sigma_i R_w\rangle
 +2\mathrm i(v-w)(b_{D,\ell}(v)-b_{D,\ell}(w))=0 .
$$

## The orthogonal reversal term

Now use the unmarked trace. Besides the terms proportional to $g_v-g_w$, the first two products in its cut rule give $-2z(f_v-f_w)T$. In the two terms containing single gauginos, each separated trace through the other resolvents is a component
$$
 \tau_D\langle \sigma_i R_vR_w\rangle
 =\frac{b_{D,i}(v)-b_{D,i}(w)}{w-v}=0
$$
at our pair. This is where the single-gaugino equation is needed.

In the remaining term, signed reversal of the cut segment changes the auxiliary matrix on that segment into its symplectic transpose $\widetilde R=2\langle R\rangle1_2-R$. In the first cut the segment between $[V_j,V_i]$ and $V_k$ comes from the end of $R_v$. In the second it comes from the start of $R_w$. The cut rule uses
$$
 \sum_{\substack{j,k=1,2,3\\\mathrm{auxiliary}}}
 \epsilon_{jik}\sigma_k\widetilde R\sigma_j
 =\mathrm i\{\sigma_i,R\}.
$$
Consequently the remaining contribution to the sum of $A_{1,ii}$ is $4z$ times
$$
\begin{aligned}
 W &=
 \sum_{\substack{i=1,2,3\\\mathrm{auxiliary}}}
 \tau_K\langle\sigma_i R_v\{\sigma_i,R_v-R_w\} R_w\rangle\\
 &=\frac{T(v,v)+T(w,w)-2T(v,w)}{w-v}
   +(\partial_w-\partial_v)T(v,w).
\end{aligned}
$$
For the second line use $R_vR_w=(R_v-R_w)/(w-v)$ and $\partial_v R_v=-R_v^2$ before specializing. We have proved at the pair
$$
 (v-3w-4zT) f_v+(3v-w+4zT)f_w=-8zW. \tag{2}
$$

With primes denoting $u$ derivatives, set $b=a'$ and $c=a''$. Differentiating (1) before evaluating, at a zero of $B$ the first $v$ derivative gives
$$
 T=\frac{g_v+3g_w+(v-3w)\partial_v g_v}{2v+4z\partial_v g_v}.
$$
At the diagonal use the same formula with $w=v$. At the chosen pair use $\partial_v g_v=(a+vb)/v'$ and $\partial_w g_w=(-a+wb)/w'$. A second differentiation gives
$$
\begin{aligned}
 T(v,w)&=a+2ub,& T(v,v)&=T(w,w)=a-ub,\\
 \partial_v T(v,w)&=\frac{6zb^2-3b-2uc}{2(2zb-1)},&
 \partial_w T(v,w)&=-\frac{6zb^2+3b+2uc}{2(2zb+1)},\\
 W&=-\frac{2uc}{1-4z^2b^2}.
\end{aligned}
$$
These divisions have invertible leading coefficients in Laurent series at infinity. Substitution in (2) gives
$$
 v'f_v-w'f_w=\frac{4zc}{1-4z^2b^2}
 =\frac{d}{du}\log\frac{-w'}{v'}.
$$
At zero mixed and single markers the logarithmic derivative of the Pfaffian $P(v)$ equals $f_v$. Its leading term is $v^N$. Therefore
$$
 v'P(v)=(-1)^N(-w')P(w).
$$

Restore the six exterior markers, ordered as the three $L$ then the three $M$ markers. The forward Taylor shifts of the scalars by odd multiples of $L,M$ commute with the equations by the [forward shear identity](../n4_d2_20261219/WARD.md). Equivalently the additional scalar replacements by gauginos cannot be active on a scalar triple, and a shifted commutator has the shifted second-jet primitive. These substitutions leave $g_v$ fixed because a second copy of either gaugino multiplies $K$. One may invert the marker matrix $X$ to make the six shifts independent. Equality descends to polynomials by clearing denominators, since multiplication by a scalar marker polynomial is injective in formal marker coefficients. Let $H(u)$ in this calculation denote the series $v'P(v)$ with the six markers restored but the mixed variable $t=0$. We obtain
$$
 H(-u)=(-1)^N H(u),\qquad
 P(v,\eta,\xi,t)\,dv=H(u)\exp(2t g_v)\,du. \tag{3}
$$
Indeed a mixed insertion in a trace is $2K$, and terms with any other gaugino in that trace vanish. These equations apply to the entire trace polynomial and keep all spectators.

## Native determinant extraction

Let $r$ now be any nonnegative integer with $m=p-r-3\ge0$. Write $R_r$ for the original coefficient with all six single markers, $t^m$ and scalar determinant derivative of order $r$ at zero and $v=1$. For even $r$ this is simply a relation row, with no odd primitive assumed. Its Pfaffian degree is $3r+m+6=p+2r+3$. Put
$$
 \delta=p+2r+2-N,\qquad
 D_r=\left.\det(\partial_X)^r(\det X)^r\right|_{X=0}
 =\frac{r!(r+1)!(r+2)!}{2}.
$$
For $\delta\ge0$ the coefficient vanishes in the finite colour space. It is the coefficient of $v^{-1}$ after multiplication by $v^\delta$. Extract this coefficient by the formal change of variable (3). Since $z=-\hbar\det X$, the factor in the new residue is
$$
 v^\delta\frac{(2g_v)^m}{m!}
 =\frac{2^m}{m!}a^m u^{\delta+m}
 (1+2x)^\delta(1+x)^m,\qquad
 x=\hbar(\det X)a/u .
$$
Here a residue means the coefficient of inverse first power, with the same convention in the two variables. By the determinant derivative pairing a factor $(\det X)^{r-s}$ changes the derivative order from $r$ to $s$ with multiplier $D_r/D_s$. Terms with $s<0$ vanish. Define the common remaining trace coefficient, with the derivatives evaluated at zero, by
$$
 C_s=\frac1{D_s}\det(\partial_X)^s
 [u^{-1}\eta_1\eta_2\eta_3\xi_1\xi_2\xi_3]\,
 H(u)a^{p-s-3}u^{2p+s-1-N}.
$$
It is independent of the starting grade $r$. Equation (3) and evenness of $a$ give $C_s=0$ for odd $s$. At zero scalar markers $a=S/u^2$. The six single markers give $-\det g S^3/u^6$ using the trace form $g$ of the **original** $H,E,F$ basis in [the third calculation](THIRD.md), namely $S^3/(4u^6)$. Thus $C_0=S^p/4$.

The resulting relation in stable traces modulo the terminal equations is
$$
 \boxed{
 \frac{m!}{2^m D_r} R_r
 =\sum_{\substack{0\le s\le r\\s\ \mathrm{even\ remaining\ grade}}}
  \hbar^{r-s} [x^{r-s}](1+2x)^\delta(1+x)^m C_s .} \tag{4}
$$
The prefactor is row arithmetic on unaltered native coefficients. For a fixed $s$, $C_s$ can itself contain higher corrections. Eliminating its entire column eliminates all of them. This is why no truncation to pure or bilinear trace coordinates is used here.
