# Three first orders from a marked Pfaffian

Use $S=\operatorname{Tr}_N(LM)$, $c=N-p-2$ and $d=2p-N$ in the [same relative terminal complex](RULE.md), with the same assumptions. The first nonzero incoming orders are
$$
\begin{array}{c|c|c|c}
 c &d &p&\text{first order}\\ \hline
 6&d\ge1&N-8&5\\
 7&d\ge3&N-9&5\\
 9&d\ge3&N-11&7
\end{array}
$$
The three [registered pairs](REGISTRATION.md) occur respectively at $d=37,44,51$. We give small native witnesses, then exclude every earlier image in the full complex. A marked submatrix alone would give only an upper bound.

## Marked rows

Use the [original defining pencil and marker order](../so_d4_20261220/PROOF.md#finite-relations). The traceless auxiliary basis $H,E,F$ consists of $\operatorname{diag}(1,-1)$ and the two matrix units in positions $(1,2),(2,1)$. The scalar columns $U_H,U_E,U_F$ use the coefficient matrix $X$. Each auxiliary matrix multiplies its own column with odd increments $\eta_i L+\xi_i M$ for $i=H,E,F$, markers on the left. The scalar auxiliary part is the spectral variable $v$ plus $t(LM-ML)$. Write $P$ for the Pfaffian, with leading term $v^N$. In the $H$ column add
$$
 \rho (U_H LM-MLU_H)/2.
$$
This path is skew before performing any exchanges, and equals $\rho U_H K$ afterwards with $K=LM$. For a nonnegative number $w$ of marked paths put
$$
 m=p-r-3-w,\qquad \delta=2r-c-w .
$$
Keep $w\le r$ and $m,\delta\ge0$. Define $W_{r,w}$ by applying the determinant derivative $\det(\partial_X)^r$ at zero and extracting $\rho^w t^m$ and the six markers in the order $\eta_H,\eta_E,\eta_F,\xi_H,\xi_E,\xi_F$ at $v=1$. Use ordinary coefficients, with no extra factorial. The degree in pencil entries is
$$
 3r+6+m=N+1+\delta.
$$
Hence these are finite identities. The mixed paths have exactly $w+m$ gaugino pairs in addition to the three pairs of single markers. They give precisely the required grade-$r$ weight.

With $\langle\cdot\rangle$ the auxiliary half trace, denote the $K$-inserted log by
$$
 \mathcal L(v)=\tau_K\left\langle
 \log\left(v+H U_H+E U_E+F U_F\right)\right\rangle ,
 \qquad g_v=\partial_v\mathcal L(v).
$$
Here $\tau_K$ is the defining trace with $K$ appended. Write $J$ for the variation of $\mathcal L$ counting the $U_H$ occurrences at fixed $v$. The extra path gives precisely $J$ in the log, by cyclicity and the exact gaugino exchanges. No two mixed paths, or one mixed path and another gaugino, survive in a single trace. Thus the ordinary extracting factors from the marked and unmarked paths are
$$
 J^w/w!,\qquad (2g_v)^m/m! .
$$

## The even variation

Use the [paired resolvent identity](../orthogonal_descent_20261219/RESOLVENT.md#native-determinant-extraction), with the positive variable $\zeta=\hbar\det X$. It gives
$$
 v=u+2\zeta a,\qquad g_v=a(u+\zeta a),\qquad a(-u)=a(u),\qquad x=\zeta a/u .
$$
The function $H(u)$ in that identity is $v' P(v,\eta,\xi,0)$ with both mixed markers set to zero. It satisfies $H(-u)=(-1)^N H(u)$, and the prime denotes a derivative in $u$.

Let $D$ count the $H$ column less one third of the count of all scalar columns. It preserves the determinant. The traceless part $J_{\rm tr}$ of the variation equals $D\mathcal L(v)$ with $v$ held fixed. Apply $D$ at fixed $u$ to the paired equation for $g_v$, using $Dv=2\zeta Da$. Then
$$
\begin{aligned}
 \frac{d}{du}J_{\rm tr}
 &= v'(Dg)_v\\
 &=\left((1+2\zeta a')(u+2\zeta a)
       -2\zeta\{a+(u+2\zeta a)a'\}\right)Da\\
 &=u\,Da .
\end{aligned}
$$
The right side is odd. The log variation has only negative Laurent powers, so $J_{\rm tr}$ is even. The count of all scalar columns gives $S-vg_v$. Consequently the following shifted expression is even in $u$:
$$
 A=J_{\rm tr}+(S-u^2a)/3
   =J+u^2a(x+2x^2/3).
$$

There is a second constraint. With the $H$ column absent, put
$$
 T=\tau_K\left((1-U_EU_F/u^2)^{-1}\right).
$$
At this order in the column $v=u$ and $a=T/u^2$. The term of $J$ with exactly one $H$ is
$$
 \frac12\sum_{\substack{k\ge1\\\mathrm{alternating\ transverse\ words}}}
 v^{-2k-1}\tau_K\!\left(
 U_H\big((U_EU_F)^k-(U_FU_E)^k\big)\right)
 =-\frac{\zeta}{u^3}T^2 .
$$
Indeed telescope the difference. In each term the only complementary letter for the commutator is the single $U_H$. The [native cut](../so_d4_20261220/PROOF.md#the-three-marked-paths) gives $-2\zeta$ times the two mixed traces of the arcs. Their geometric series are exactly $T^2$, since $v$ can be replaced by $u$ at this column degree. The term $u^2ax=\zeta u a^2$ supplies $+\zeta T^2/u^3$. Thus $A$ has at least two $H$ slots. The temporary ratio
$$
 b=A/(u^2 a)
$$
is even and starts at two such slots. It can be read after adjoining $S^{-1}$ in the stable space. Every use below has enough factors of $a$ to clear the ratio.

## Full columns and the native primitive

The determinant pairing is $D_r=r!(r+1)!(r+2)!/2$. Put
$$
 C_{s,i}=\frac1{D_s}\det(\partial_X)^s
 [u^{-1}\eta_H\eta_E\eta_F\xi_H\xi_E\xi_F]\,
 H(u) a^{p-s-3}u^{d+s-1} b^i
$$
with the derivatives evaluated at zero. The change of variable in the formal residue of $v^\delta P(v)\,dv$ gives
$$
 v^\delta g_v^m J^w
 =a^{p-r-3}u^{d+r-1}
   (1+2x)^\delta(1+x)^m(b-x-2x^2/3)^w .
$$
Taking $x^{r-s}$ supplies $(\hbar\det X)^{r-s}(a/u)^{r-s}$. The derivative pairing changes by $D_r/D_s$. At odd $s$ the Laurent coefficient vanishes by parity since $N+d=2p$. At $2i>s$ the $H$ count is impossible. For a contributing term $p-s-3\ge w\ge i$. This proves the exact equality in the stable terminal equations
$$
 \frac{w!m!}{2^mD_r}W_{r,w}
 =\sum_{\substack{0\le s\le r,\ s\ \mathrm{even}\\
              0\le i\le s/2,\ s+i\le p-3\\
              \mathrm{remaining\ determinant\ and\ variation\ degrees}}}
 \hbar^{r-s} C_{s,i}\,
 [x^{r-s}b^i](1+2x)^\delta(1+x)^m(b-x-2x^2/3)^w .
 \tag{1}
$$
In particular $C_{0,0}=S^p/4$ by the determinant $-1/4$ of the auxiliary half trace form. Each $C_{s,i}$ may have further quantum terms. The elimination in (1) cancels **entire** columns.

Write $R$ for the proposed first order in the table. Use rows $(r,w)$ in increasing lexicographic order through $R$, with the column set in (1) at $r=R$, also in lexicographic order. Let $B$ be the following square minor. Use every allowed row at the indicated smallest $d$, omitting $(7,0)$ for $c=9$. Keep this same list at larger $d$.

| $c$ | Smallest $d$ | Rows of $B$, grouped by $r$ | Size | $\det B$ at the smallest $d$ |
|---:|---:|---|---:|---:|
| 6 | 1 | $3:0$, $4:0,1,2$, $5:0,1$ | 6 | 4 |
| 7 | 3 | $4:0,1$, $5:0,1,2,3$ | 6 | $-440$ |
| 9 | 3 | $5:0,1$, $6:0,1,2,3$, $7:1,2,3,4$ | 10 | $-9360$ |

An entry has polynomial degree at most $r-s-w+i$ in $d$, by the binomial coefficient of $(1+x)^m$. For a determinant term add the row values $r-w$ and subtract the column values $s-i$. This bounds the degrees by $9,9,15$. For $d$ equal to the smallest value plus a nonnegative integer $n$, expand the determinant in $\binom{n}{k}$. Its coefficients are the forward differences at zero. In increasing order of $k$ they are

```text
6     4 356 4554 23066 61712 97792 95488 56672 18816 2688
7    -440 -3016 -9068 -15276 -15456 -9360 -3136 -448 0 0
9    -9360 -53424 -2116624 -28397616 -180436848 -678877520
     -1673852640 -2843322496 -3401619200 -2870996352 -1677742080
     -647302656 -148549632 -15375360 0 0
```

These small integer calculations can be reproduced by [binomial coefficients and elimination](marked.py) or by [direct multiplication and exterior products](review.py). All nonzero coefficients of each row have the same sign and the constant is nonzero. This proves nonsingularity throughout each indicated range.

For row $(r,w)$ let $\alpha_{r,w}$ be its cofactor in the first column divided by $\det B$. Form the actual native relation
$$
 \sum_{\substack{(r,w)\,\mathrm{rows\ of}\ B}}
   \hbar^{R-r}\alpha_{r,w}\frac{w!\,m!}{2^m D_r}\,W_{r,w}.
 \tag{2}
$$
By (1) its stable ordered value is $\hbar^R S^p/4$. Subtract that value in stable traces. Take the [sorting primitive at each coefficient](../so_d4_20261220/PROOF.md#corrections-and-the-page-quotient), beginning at order zero. For each adjacent exchange use the one-second-jet primitive in the ordered trace with the graded prefix sign. Subtract its full $Q_0+\hbar Q_1$ variation before treating the next coefficient. This constructs the source $O_0$ and every successive $O_k$. At the last order any remaining pure-gaugino exchange is removed by the same operation with zero $Q_1$. In the finite algebra (2) vanishes identically, so
$$
 Q_0 O_0=0,\qquad
 Q_0O_k+Q_1O_{k-1}=0\quad(1\le k<R),\qquad
 Q_0O_R+Q_1O_{R-1}=-S^p/4.
$$
The [native coefficients](tests.json) give (2) without changing the normalization of $S$ or of any kernel.

## Exclusion of every earlier image

Apply the [six forward and six corrected reverse shifts](../orthogonal_descent_20261219/RELATIONS.md#which-taylor-components-are-needed) to a putative primitive before lifting to stable words. The pure coefficient is multiplied by a nonzero scalar. The positive reverse terms on that coefficient would have negative flavour counts. They are kept on the primitive. Thus for exclusion it suffices to bound the sixfold image of singlets at every grade, modulo $Q_0$ of finite identities with one second jet. Such a derivative reduces to a relation one grade lower by the [finite-colour argument](RULE.md#why-a-fixed-number-of-slots-suffices). All lower grades are kept.

For a determinant of size $D\ge N+1$, the [defect](../orthogonal_descent_20261219/RELATIONS.md#the-path-filtration) is $e=p+2r+3-D$, with $0\le e\le2r-c$. The only even grades to bound below the claimed orders are $4,4,6$ respectively. At these grades the largest defects are $2,1,3$.

In the [full-rank scalar chart](../orthogonal_descent_20261219/RELATIONS.md#bounding-the-entire-quotient-from-above), a higher tensor with $n$ scalar slots and $g=0,1,2$ gauginos has cost $n+g/2-2$, where $n+g\ge4$ is even. Up to cost three the even tensors that can occur are a symmetric two-tensor with two gauginos, a symmetric four-tensor without them, and a symmetric four-tensor with both. The odd tensors must occur in pairs, so only a pair of symmetric cubics is possible. Contraction counts give the following upper bounds.

| $e$ | Possibilities | Bound |
|---:|---|---:|
| 0 | No higher tensors | 1 |
| 1 | Trace of the two-tensor | 1 |
| 2 | Double trace of a quartic, two contractions of a pair of two-tensors | 3 |
| 3 | Double trace of the mixed quartic, two contractions of a quartic with a two-tensor, two contractions of the cubic pair, three contractions of three two-tensors | 8 |

For example the last three contractions are indexed by the cycle partitions of three. Only the two-tensor contributes a trace or a traceless quadratic. A cubic has a trace vector and a traceless cubic, each allowing one pairing with the other dotted component. Closed spectators and all internal path exchanges are included in the congruence argument.

The [ordered plane test](../orthogonal_descent_20261219/RELATIONS.md#independent-ordered-lower-bound-at-even-grades) attains all these bounds. Here are the exact small multiplicities. Set $m_0=p-r-3$. In the shape $((r+2)^3,2^{m_0})$ remove the even quadratic-label shape with $m_0-b$ rows of size two after the first three. The higher labels consume $b$ pairs. In the first three rows take the rotated complement $\lambda$ displayed below. Each of the first three removed rows has at least two boxes, so this skew character is $s_\lambda s_{(2^b)}$ with disjoint components. Vanishing rows of $\lambda$ are suppressed. Each allowed $m_0$ is at least $b$.

| $e$ | Higher label lengths | $b$ | $\lambda$ | Multiplicities |
|---:|---|---:|---|---|
| 0 | none | 0 | empty | 1 |
| 1 | 4 | 1 | $(2)$ | 1 |
| 2 | 4 | 0 | $(4)$ | 1 |
| 2 | 4,4 | 2 | $(4),(2,2)$ | 1,1 |
| 3 | 4,4 | 1 | $(6),(4,2)$ | 2,2 |
| 3 | 4,4,4 | 3 | $(6),(4,2),(2,2,2)$ | 1,1,1 |
| 3 | 6 | 1 | $(4)$ | 1 |

For $k$ labels of length $\ell$ these are the multiplicities of $s_\lambda\otimes s_{(2^b)}$ in the restriction of $\operatorname{Sym}^k\operatorname{Sym}^{\ell}$ to dimensions three and $b$. To compute them directly enumerate all unordered $k$-tuples of degree-$\ell$ monomials in $3+b$ variables, multiply the character by both Weyl alternants and take the indicated highest coefficient after the two Weyl shifts. [review.py](review.py) implements this computation. [The other check](marked.py) uses a power-sum expansion and rim-hook removal on the unshortened skew diagram.

Ordering is therefore injective on the even relation quotients of dimensions $5,2,13$. At the highest even grade of an earlier chain its positive-grade ordered value must be zero. The entire relation there can be pushed down. This argument removes **only** the top even grade in each of the three cases.

For $c=7$ there is nothing left. For $c=6$ only grade three remains, with defect zero. For $c=9$ only grade five remains, with defect zero or one. Their dimensions are bounded above by one and two, respectively. Use $W_{r,0}(p)$ at defect zero of the filtration (largest determinant), and also $S W_{r,0}(p-1)$ for $c=9$. The latter uses $c+1,d-2$ at the same $N$. Both are in the required shifted image by the [two determinant factors in the six shifts](../so_d4_20261220/PROOF.md#all-earlier-images). The positive-grade multipliers in (1) at $s=r-1$ are
$$
\begin{array}{c|c|c}
 c&r&[x](1+2x)^\delta(1+x)^m\\ \hline
 6&3&d+2\\
 9&5&d+5,\ d+2 .
\end{array}
$$
For independence use just the classical term of these columns. Set $S=1$, the scalar second moments to the identity, the $K$ second moments to $y$ times that identity, and all single-gaugino moments and higher moments to zero. With $B_0$ the auxiliary half trace form and $q=\operatorname{tr}(X^{\mathsf T}X B_0)$, the [six-marker determinant](../so_d4_20261220/PROOF.md#what-the-grade-two-calculation-must-retain) at mixed exponent $k$ gives
$$
 \tfrac14 e^{-q/2}(1+(k+5)yq)\pmod {y^2}.
$$
For $s=2,4$ the constant term after the divided determinant derivative is respectively $1/384,1/184320$. Indeed expanding the ordinary determinant power on nine entries and multiplying each even exponent $2j$ by $(2j)!/((-2)^j j!)$, with odd exponents discarded, gives $-6,360$ for the identity form. Multiply by $(\det B_0)^{s/2}/(4D_s)$ with $\det B_0=-1/4$. The ratio of the linear to the constant term is $-3s(k+5)$ by expanding the exponential. The two exponents for $c=9$ differ by one. The leading tests thus have full rank, attain the odd upper bounds and rule out any earlier pure image.

All remaining grades have negative maximum defect. This proves the first orders. In particular $[O_0]$ and $[S^p]$ survive to the asserted page. An earlier boundary for $[O_0]$ would, by filtered nilpotence, put the nonzero residual in the excluded earlier target image. All homogeneous corrections are covered by the same exclusion. Thus the primitive in (2) satisfies
$$
 d_R[O_0]=-\tfrac14[S^p]\ne0 .
$$
The coefficient belongs to this explicitly weighted primitive. The statements concern the supercharge filtration in the specified complex.
