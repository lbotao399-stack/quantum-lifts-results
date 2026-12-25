# Recovering every rectangle from row residues

[Unitary integral](UNITARY.md) · [Direct fixed points](DIAGRAMS.md) · [Question](../RECTANGLE_TEST.md)

We prove (1) of [the integral calculation](UNITARY.md) at arbitrary positive instanton charge $k$. The inputs are the equivariant fixed-point formula of [Chester et al., (B.1)–(B.3)](https://arxiv.org/abs/1912.13365) and the generic simple-pole theorem of [Sysoeva and Bykov, (3.1)–(3.5)](https://arxiv.org/abs/2209.14949). We do not assume the conjectured remaining contour for general rectangles, or the lattice formula.

## A path to the mass derivative

Let $Z_k$ be the instanton coefficient in the adjoint convention of the residue theorem. Write $\epsilon_1=1+e,\ \epsilon_2=1-e$, and $M=-1+\mu$ for its adjoint mass. In (2.8) of the residue reference, the two tangent weights of a box are $E$ and $2-E$, with the mass added to both. Thus the sphere prescription in (B.1) sets $\mu=\pm i m$. The Coulomb differences are those of $u_i=ia_i$.

At generic Coulomb parameters the full coefficient is regular near $e=\mu=0$. Here is the localization justification for specializing the two rotation parameters together. Use the smooth framed instanton resolution with tangent character as in [Nakajima–Yoshioka, §3, Theorem 3.2](https://arxiv.org/abs/math/0311058). First localize for the framing torus and the **diagonal** rotation. Framing weights split the sheaf into rank-one framed ideals. Their finite supports are invariant under simultaneous dilation, hence lie at the origin. For fixed lengths this fixed locus is closed in a product of punctual Hilbert schemes, which are projective by the Hilbert–Chow morphism. Its moving normal Euler factors are invertible for generic framing weights at equal nonzero rotations. The adjoint numerator is an equivariant Euler class polynomial in $M$. Further localization on these compact components recovers the isolated diagram sum, so spurious poles in $e$ cancel in the sum. This argument is coefficientwise in instanton number.

For $k>0$ every diagram tuple contains an occupied colour with a corner box whose two self weights are $\epsilon_1,\epsilon_2$. Consequently

$$
Z_k=(\mu^2-e^2)\,H_k(e,\mu,u),
$$

with $H_k$ regular at generic $u$. The divisibility follows from the two distinct vanishing lines and regularity. Instead of taking two mass derivatives in a singular diagram expansion we may therefore use

$$
\left.\partial_m^2 Z_k\right|_{e=m=0}
=-\tfrac14 [e^2]\,Z_k\big|_{M=\epsilon_1-2\epsilon_2}.
\tag{7}
$$

Indeed $\mu=3e$ on this line, producing $8e^2 H_k(0,0,u)$ at order two, whereas $\mu=i m$ gives $-2 H_k(0,0,u)$ after differentiation.

## Which poles survive?

Work at generic $e$ and fix a colour pair. Use $v=u_i-u_j$ and hold their midpoint and all other colours fixed. Put $x_\ell=(u_i+u_j)/2-u_\ell$ for a spectator $\ell$. The positive simple poles of the residue theorem are at $v=m_1\epsilon_1+m_2\epsilon_2$ with $m_1,m_2>0$ and $m_1m_2\le k$. Their residues are a scalar times a spectator product times $Z_{k-m_1m_2}$ at the same midpoint and separation $m_1\epsilon_1-m_2\epsilon_2$. We may reverse the latter sign by Weyl symmetry. In the theorem the scalar is

$$
\frac{\displaystyle\prod_{i'=-m_1}^{m_1-1}\prod_{j'=-m_2}^{m_2-1}
 (i'\epsilon_1+j'\epsilon_2-M)}
{\displaystyle\prod_{\substack{-m_1\le i'<m_1,\ -m_2\le j'<m_2\\(i',j')\ne(0,0)}}
 (i'\epsilon_1+j'\epsilon_2)} .
$$

On the line in (7) the factor $(i',j')=(1,-2)$ vanishes whenever both sides exceed one. The dual point has opposite-sign integer labels and is regular at generic $e$, so this zero is exact. Only rows and columns remain.

For an integer $h>2$ the two surviving poles approaching $v=h$ have $(m_1,m_2)=(h-1,1)$ and $(1,h-1)$, indexed respectively by $\sigma=+1,-1$. Their locations and the dual separations are exactly

$$
v=h+\sigma(h-2)e,\qquad \widehat v=h-2+\sigma h e.
$$

For $h=2$ there is only the pole $v=2$ with dual separation $2e$. The two cases $h>2$ are exchanged under $e\mapsto-e$ since the full expression is even in $\mu$ and symmetric in $\epsilon_1,\epsilon_2$.

## Row factors through the required order

For each nonnegative integer $d<h$ write

$$
P(t)=\prod_{\ell\ne i,j}(x_\ell^2-t^2/4),\qquad
S_{h,d}=P(d)/P(h),\qquad L_t=P'(t)/P(t).
$$

For $h>2$ put $s=h-1$. For the positive sign the two numerator strings of the scalar are $i'\epsilon_1-\epsilon_2-M$ and $i'\epsilon_1-M$, $-s\le i'\le s-1$. The zero factors are $-2e,-4e$ and the denominator has $2e$. The remaining constant ratio is $(s-1)/(s+1)$ by factorial cancellation. The regular logarithmic derivative, after removing these factors, is

$$
\begin{aligned}
&\sum_{\substack{-s\le i'<s\\ i'\ne 0}}\frac{i'-2}{i'}
+\sum_{\substack{-s\le i'<s\\ i'\ne-1}}\frac{i'-3}{i'+1}
-\sum_{\substack{-s\le i'<s\\ i'\ne 0}}1
-\sum_{\substack{-s\le i'<s\\ i'\ne 1}}\frac{i'+1}{i'-1}\\
&=\frac{2}{s-1}+\frac{2}{s+1}.
\end{aligned}
$$

The spectator factors for each $x=x_\ell$ are

$$
\prod_{a=1}^s
\frac{(a\epsilon_1+\epsilon_2-v/2+M)^2-x^2}
{(a\epsilon_1+\epsilon_2-v/2)^2-x^2}.
$$

At $e=0$ the arguments in the numerator are $a-h/2$ with opposite pairs. The first-order change of $M$ drops out. The constant ratio telescopes. With $l(t)=2t/(t^2-x^2)$, the logarithmic derivative is

$$
\sum_{\substack{a=1,\dots,s\\{\rm row\ factors}}}
(a-h/2)[l(a-h/2)-l(a+1-h/2)]
=\tfrac h2 l((h-2)/2)-\tfrac{h-2}2 l(h/2).
$$

Together the scalar and spectator factors, modulo $e^3$, are

$$
\sigma e\,\frac{4(h-2)}h S_{h,h-2}
\left[1+\sigma e\left(\frac2{h-2}+\frac2h
+hL_{h-2}-(h-2)L_h\right)\right].
\tag{8}
$$

For the single $h=2$ pole the direct product gives $4e^2 S_{2,0}$ modulo $e^3$.

## Collision recursion

At a positive charge the part of $Z_k$ holomorphic near a fixed separation after subtracting the local principal parts is divisible by $e^2$ there. To see this, take a fixed small circle containing only the specified cluster, with generic spectators. The full function is divisible by $e^2$ uniformly on that circle by (7) and regularity. Its Cauchy integral with the evaluation kernel inside gives precisely the holomorphic part. Thus when (8) is multiplied by a lower positive charge, only poles in the cluster at $h-2$ matter through order two. The separation to its two poles is exactly $e[\sigma h-\rho(h-4)]$ for their sign $\rho$. For $h-2=2$ there is just one denominator $\sigma he$. For $h-2<2$ there is no cluster. The recursion ends with $Z_0=1$.

It follows that the residue through order two can be nonzero only at charges

$$
k=(h-1)+(h-3)+\cdots+(h-2p+1)=p(h-p),\qquad 1\le p\le h/2.
$$

These are precisely the factor pairs $p\le q$, $h=p+q$, with final separation $d=h-2p=q-p$. There is at most one such pair per $k,h$.

For $d>0$ the residue of the full $Z_k$ at sign $\sigma$, modulo $e^3$, is

$$
\sigma e\, A_{h,d} S_{h,d}(1+\sigma e B_{h,d}),
\quad
A_{h,d}=\frac{4d^2}{h(h-2)},\qquad
B_{h,d}=\frac{4k(h-2)}{h d^2}+(h-2)\left(\frac hd L_d-L_h\right).
\tag{9}
$$

For $p=1$ this is (8). At the induction step, $h\ge5$, the two relevant sums over the inner signs are

$$
\sum_{\rho\in\{1,-1\}}\frac{\rho}{\sigma h-\rho(h-4)}
=\frac{h-4}{4(h-2)},\qquad
\sum_{\rho\in\{1,-1\}}\frac{1}{\sigma h-\rho(h-4)}
=\frac{\sigma h}{4(h-2)} .
$$

The products in $S$ telescope. Thus $A_{h,d}=(h-4)A_{h-2,d}/h$ and
$B_{h,d}=B_{h,h-2}+h B_{h-2,d}/(h-4)$,
where the second term uses the lower charge $k-h+1$. These give (9) directly. The induction controls remainders since each denominator of order $e$ is multiplied by a row factor divisible by $e$.

For $d=0$ the last $h=2$ residue is $4e^2 S_{2,0}$. At $h=4$ division by the single separation and multiplication by (8) gives $2e^2 S_{4,0}$ at each sign. For larger even $h$ the second sign sum above multiplies the leading factor in (8) to give one. Thus each sign continues to have $2e^2 S_{h,0}$.

## Identification of the rational function

For $d>0$ expand the two shifted denominators in $e$ and apply (7). With $v$ near $h$ the principal part is

$$
-S_{h,d}\left[
\frac{2d^2}{h(v-h)^2}
+\left(\frac{8k}{h^2}+\frac{2d^2}{h}\left(\frac hd L_d-L_h\right)\right)\frac1{v-h}
\right].
$$

For $d=0$ it is $-S_{h,0}/(v-h)$. Negative poles follow by swapping the two colours. These are exactly the principal parts of (1), because $T$ has principal part $-k^2 S_{h,d}/[h^2(v-h)]$ and $\partial_h d=h/d$ at fixed $k$ away from the square. Its unshifted poles cancel by permutation symmetry.

It remains to fix the constant. At generic common infinity, all cross-colour factors in the fixed-point formula tend to one. Taking the $e,\mu$ coefficients commutes with this limit, for example by taking their Cauchy integrals at small fixed generic radii before sending the separations to infinity. The resulting product is the $N$th power of the rank-one partition function. By [Carlsson–Okounkov, Corollary 1 and §2.1.1](https://arxiv.org/abs/0801.2565) on $\mathbb C^2$ it is

$$
\prod_{j\ge1}(1-e^{2\pi i j\tau})^{-N(M+\epsilon_1)(M+\epsilon_2)/(\epsilon_1\epsilon_2)} .
$$

Indeed the equivariant canonical weight is $-\epsilon_1-\epsilon_2$ and the Euler number is one. Its second sphere mass derivative at charge $k$ is $-2N\sum_{j\mid k,\ j>0}1/j$. In (1) the constant $-Nk/h$ gives $-2Nh/[k(1+\delta_{pq})]$ for each pair, with exactly the same sum. The rational difference is regular on every divisor and has zero generic limit at infinity, so it vanishes.

## Relation to the remaining contour

In (3.48)–(3.50) of the first reference, put $z=i(\xi+1)$, $X=\xi+u_j$. The box product for this colour telescopes to
$(X+p)(X+q)/(X(X+h))=1+k/[X(X+h)]$.
At fixed $k$ its logarithmic derivative in $h$ is $-k/[(X+h)(X+p)(X+q)]$. The remaining contour is minus the sum of residues at $\xi=-u_i$. Thus its two terms give precisely (1). This establishes the value of the **sum** of the proposed contours from the generic residue theorem, independently of any combinatorial proof by partial transpositions.
