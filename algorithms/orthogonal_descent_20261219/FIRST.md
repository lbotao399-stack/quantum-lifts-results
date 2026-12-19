# The full orthogonal first image

Fix the [native Pfaffian prescription](../orthogonal_extremal_first_20261203/native_inputs/orthogonal_glueball_first_pair.py) with odd determinant order $r$, glueball exponent $p\ge r+3$, defining dimension $N$ and $m=p-r-3$ unmarked mixed paths. Write $R$ for its first-jet relation and $h$ for the native odd-trace primitive, so $Q_0h(R)=R$ before specialization. Use $\pi$ for the stable ordered quotient by adjacent graded commutators. It includes the relations from two identical odd letters. Define $R_{54}$ by the same six single markers and $m$ unmarked paths, scalar determinant order $r-1$ and **one further separately marked mixed path**, as in [the native row list](../orthogonal_extremal_first_20261203/native_inputs/orthogonal_glueball_second_sources.py).

The [previously proposed multiplier](../higher_lifts_20261211/NATIVE_FIRST_IMAGE_METHOD.md) is exact on the entire ordered quotient.
$$
\boxed{\displaystyle
 \pi Q_1h(R)=\frac{r(r+1)(r+2)}2(2N-3p-3r-1)\,\pi R_{54}.}
$$
The identity is between stable trace polynomials with the colour-loop value $N$. It applies also when either coefficient is not a finite-colour relation. When the Pfaffian degree $p+2r+3$ exceeds $N$, $h(R)$ is a finite-colour cycle. The marked row has degree $p+2r+1$.

## A trace identity from root derivatives

Use $L=\lambda_+$, $M=\lambda_-$ for the two first gauginos, with $S=\operatorname{Tr}_N(LM)$ in that order. Temporarily take the defining dimension arbitrarily large and even, and work over the complex numbers. In a dual isotropic basis the symmetric form pairs indices $s,-s$. A Cartan element has opposite entries at these indices. In this calculation $x_{i,s}$ is the diagonal entry of scalar $\phi^i$, $i=1,2,3$, and $l_s,b_s$ are the odd entries of $L,M$. For $s\ne\pm t$ a root $\alpha$ evaluates on a diagonal matrix by taking entry $s$ minus entry $t$. The ordered pairs $(s,t)$ and $(-t,-s)$ give the same root. With $E_{st}$ the matrix unit put
$$
 E=E_{st}-E_{-t,-s},\qquad F=E_{ts}-E_{-s,-t},\qquad
 \operatorname{Tr}_N(EF)=2 .
$$
Let $u_i=x_{i,s}-x_{i,t}$, $l_\alpha=l_s-l_t$, $b_\alpha=b_s-b_t$. Work modulo the ideal $(l_\alpha,b_\alpha)$ until multiplication by $l_\alpha b_\alpha$, which kills that ideal. Denote directional differentiation in scalar $\phi^i$ by $D_i$ with the direction in parentheses. Form the normalized Hessian
$$
 J_{ij}=\frac{D_i(E)D_j(F)R}{\operatorname{Tr}_N(EF)}
$$
at the Cartan point. For each cyclic order $(i,j,k)$ of $(1,2,3)$ the identity is
$$
 \frac{J_{ij}-J_{ji}}2=u_k f_\alpha,\qquad
 (Q_1h(R))\big|_{\rm Cartan}=
 4\sum_{\substack{\alpha\in\Phi\\\mathrm{roots}}} l_\alpha b_\alpha f_\alpha .
$$
Here $\Phi$ comprises both signs of every root. The next calculation defines $f_\alpha$ polynomially and proves that the same scalar occurs for all three choices.

Write the part of $h(R)$ involving the two-scalar jet with variation $[\phi^i,\phi^j]$ as $\operatorname{Tr}_N(\Psi_{ij} C_k)$, with the jet first. Here $\Psi_{ij}$ is the oriented native jet and $C_k$ is its trace gradient projected onto the skew algebra. All spectator traces are included in $C_k$. This is possible by using cyclicity with the odd sign and the defining trace pairing. Each $C_k$ is even and equivariant. The other jets vary into commutators involving at least one gaugino. Their scalar Hessians vanish modulo $(l_\alpha,b_\alpha)$, since a varied commutator has a root gaugino difference and an unvaried one vanishes. Their first quantum images are zero by flavour count.

On the Cartan, equivariance gives diagonal $C_k$ and
$$
 D_j(E)C_k=A^+_{kj}E,\qquad D_j(F)C_k=A^-_{kj}F .
$$
For either sign the infinitesimal gauge rotation gives
$$
 A^\pm_{k1}u_1+A^\pm_{k2}u_2+A^\pm_{k3}u_3=\alpha(C_k).
$$
Differentiating $\operatorname{Tr}_N([\phi^i,\phi^j]C_k)$ and the other two cyclic terms gives, for instance,
$$
\begin{aligned}
 J_{12}&=\alpha(C_3)-u_2 A^-_{32}-u_1 A^+_{31}
                         +u_3(A^-_{22}+A^+_{11}),\\
 J_{21}&=-\alpha(C_3)+u_1 A^-_{31}+u_2 A^+_{32}
                         -u_3(A^-_{11}+A^+_{22}).
\end{aligned}
$$
Thus $f_\alpha=(\operatorname{tr}A^++\operatorname{tr}A^-)/2$. No regularity assumption on the Cartan point is needed.

For the first quantum action the native pair on $\Psi_{ij},\phi^k$ has signs $-1,+1$ in dotted orders $(+,-),(-,+)$. In the completeness tensor the root term for $E,F$ has coefficient $2/\operatorname{Tr}_N(EF)$, since the native completeness tensor is twice the skew projector. Its two commutators give $[E,L]=-l_\alpha E$, $[F,M]=b_\alpha F$. The antisymmetric pair contributes twice the same sign. The remaining trace is $\operatorname{Tr}_N(E D_k(F) C_k)$, cancelling the trace denominator. Cartan directions contribute zero. Averaging the two root signs gives exactly $4 l_\alpha b_\alpha f_\alpha$ per root. The Hessian therefore accounts for every position of the complementary scalar, including possible spectator joins. As a normalization test, $\operatorname{Tr}_N([\phi^1,\phi^2]\phi^3)$ has $f_\alpha=1$ and gives $4(N-2)S$.

## Pfaffian Hessian

Let $H,E,F$ now denote the three **auxiliary** matrices of the source in that order, the diagonal $(1,-1)$ and the two matrix units in positions $(1,2),(2,1)$. The root matrices above are no longer needed except as derivative directions. Write $A_i$ for the linear combination with coefficients in row $i$ of the scalar marker matrix $X$. Similarly let $B_+,B_-$ carry the six ordered exterior markers $\eta$. For cyclic $(i,j,k)$,
$\operatorname{tr}_2(A_k A_i A_j)=\det X$. Introduce a scalar $v$ on the identity for homogeneous differentiation and the original unmarked mixed variable $t$. The Pfaffian generating series is
$$
 P=\exp\left(\tfrac12\operatorname{Tr}_{2N}\log\left[
 v\,1+\sum_{\substack{1\le i\le3\\\mathrm{flavours}}}A_i\otimes\phi^i
 +B_+\otimes L+B_-\otimes M
 +t\,1_2\otimes(LM-ML)\right]\right).
$$
The order of odd markers and colour letters is the native order. At $v=1$ this is the normalized Pfaffian. Define at each signed defining weight $s$
$$
 K_s=l_s b_s,\qquad d_s=v+2tK_s,\qquad
 B_s=\sum_{\substack{1\le i\le3\\\mathrm{flavours}}} A_i x_{i,s}
          +B_+ l_s+B_- b_s,\qquad
 D_s=d_s^2-\tfrac12\operatorname{tr}_2 B_s^2 .
$$
The inverse block is $G_s=(d_s-B_s)/D_s$. Opposite weights have $B_{-s}=-B_s$, $D_{-s}=D_s$. On the diagonal $P$ is the product of $D_s$ over one representative per pair.

In the following root calculation use signed indices $s,j'$ to distinguish the second weight from the variable $t$. Both first variations vanish off the diagonal. The normalized mixed second derivative of $P$ is
$$
 -\frac{P}{4}\operatorname{tr}_2
 \left(G_s A_i G_{j'} A_j+G_{-j'} A_i G_{-s} A_j\right).
$$
The terms with zero or two $B$ factors are symmetric in $i,j$, by the trace identity for four traceless two-by-two matrices. Modulo the two root gaugino differences $d_s=d_{j'}$ and
$B_s-B_{j'}=A_1u_1+A_2u_2+A_3u_3$. The terms with one $B$ therefore give
$$
 f_\alpha=\frac{P\,\det X}{2}\frac{d_s}{D_sD_{j'}}.
$$
This calculation uses only the antisymmetric Hessian of the generating series. Extracting the prescribed odd total length commutes with taking it. Only the extracted component needs to be a classical boundary to apply the preceding trace identity.

## Root sum and the mixed-path coefficient

All sums over signed weights below use the defining representation, with both members of each pair. Put
$$
 A=\sum_{\substack{s\\\mathrm{weights}}}K_s/D_s,\qquad
 B=\sum_{\substack{s\\\mathrm{weights}}}1/D_s,\qquad
 C=\sum_{\substack{s\\\mathrm{weights}}}K_s/D_s^2 .
$$
By the double counting of roots the generating expression for the first action, divided formally by $P\det X$ before extraction, is
$$
\begin{aligned}
 &\sum_{\substack{s,j'\ \mathrm{weights}\\s\ne\pm j'}}
  \frac{(l_s-l_{j'})(b_s-b_{j'})d_s}{D_sD_{j'}}\\
 &=v(2AB-4C)+2t A^2 .
\end{aligned}
$$
Indeed the unrestricted cross sums vanish by opposite weights. The equal pair vanishes, and the opposite pair gives $4vK_s/D_s^2$. In the term with $2tK_s$ only $K_sK_{j'}$ remains. Dropping this term changes the answer for repeated mixed paths.

At $v=1$ use the exact derivatives
$$
 P_t=2vPA,\qquad P_v=P(vB+2tA),\qquad A_v=-2vC,\qquad A_t=0 .
$$
The right side times $P$ is precisely
$$
 (P_{vt}-P_t-\tfrac12 tP_{tt})\big|_{v=1}.
$$
In particular the term $-P_t$ comes from differentiating the explicit $v$ in $2vPA$.

Pair $\det X$ against the original order-$r$ determinant derivative. In the coefficient pairing multiplication by $\det X$ is adjoint to $\det(\partial_X)$. The Cayley identity gives $r(r+1)(r+2)\det(X)^{r-1}$. The remaining extraction has $3r-3$ scalar markers, six single markers, $m$ unmarked mixed paths and the one path marked by $\partial_t$. Its total Pfaffian degree is $3r+m+4$. Homogeneity in $v$ therefore gives
$$
 N-(3r+m+4)-1-\tfrac m2
 =\tfrac12(2N-3p-3r-1).
$$
This proves the coefficient with the original factorials.

For fixed $p,r$ the ordered trace expressions can be tested on arbitrarily many independent diagonal planes. Assign a distinct plane to each trace factor. The terms with maximal occupied-plane count separate the supermonomials, since repeated odd factors vanish and repeated even factors have nonzero factorials. Descend in occupied-plane count. This proves injectivity at sufficiently large test dimension. Empty colour traces contribute polynomials in $N$. The identity on all sufficiently large even dimensions thus proves the stable polynomial identity in $N$, including odd dimension and all finite specializations. This passage is essential because restriction to the single physical Cartan can kill the entire answer.

## The original SO(19) source

For $N=19,p=10,r=5,m=2$ the coefficient is
$$
 5\cdot6\cdot7\,(19-21-1-1)=-840 .
$$
The [exact ordered relation table](../higher_lifts_20261211/README.md) and the preceding theorem give all 59169 coordinates, of which 37945 are nonzero. In the old numbering,
$$
 \pi Q_1h(R)=-840\pi R_{54}
 =1050\pi R_1-420\pi R_9-1260\pi R_{18}.
$$
The 53 independent homogeneous relations in that table are retained. The separately marked row has Pfaffian degree $21>19$ and vanishes at the physical colour. The stable vector $Q_1h(R)+840R_{54}$ is consequently in the kernel of ordering. A primitive is obtained by sorting within each trace, replacing every adjacent interchange by its divided second jet with the native Koszul sign. For an identical odd pair use the native square variation. The negative of this primitive is a first correction. Any classical cycle may be added.

For the second equation the bare $Q_2$ needs six flavour slots on three letters with at most four slots. Every remaining term has 23 first jets. A reflection-even product of odd total length has an odd trace, which is a boundary by graded reversal. Hence the second residual admits the negative odd-trace primitive for every first correction. This proves solvability through order two for this source. It does not decide the third or fifth map, the leading source's final page, or L-D05.
