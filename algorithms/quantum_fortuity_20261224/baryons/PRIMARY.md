# A new neutral primary at every positive derivative order

[Current test](README.md) · [Exact jet algebra](JETS.md) · [Projected currents](PROJECTION.md) · [Physical subtraction](GRAM.md) · [Two-point tests](primary.py)

In the two old blocks of size $N$ take the flavour of $P=\det M$, namely the determinant in the first block times the inverse determinant in the second. A Schur operator with these charges at the minimal $SU(2)_R$ weight $R=N$ and derivative order $k$ has
$$
 (E,R,j_1,j_2,r)=(2N+k,N,k/2,k/2,0).
$$
These results use the [interacting Schur inputs](CURRENTS.md#physical-inputs).

## Counting the comparison image

Write $p_N(k)$ for the number of partitions of $k$ into at most $N$ parts. In the meson jets, contracting the two flavour volume tensors with $N$ matrix entries is symmetric in those entries. Assign $k$ derivatives to the $N$ positions, up to permutation. These $p_N(k)$ polynomials are independent by their diagonal monomials and span by the uniqueness of the alternating tensor in each block.

At $N$ colours also use $b_i=\partial^i b/i!$ and $\widetilde b_i=\partial^i\widetilde b/i!$, the two divided baryon derivatives. The $k+1$ products $b_i\widetilde b_{k-i}$ have a single relation modulo the meson space,
$$
 \sum_{\substack{0\le i\le k\\\text{derivative placements}}}
 b_i\widetilde b_{k-i}=\partial^k P/k!.
$$
The [jet presentation](JETS.md#no-hidden-relations) proves completeness. Equivalently, the current mode $J_1$ on a linear combination with coefficients $c_i$ gives
$$
 N\sum_{\substack{0\le i<k\\\text{derivative placements}}}
 (c_{i+1}-c_i)b_i\widetilde b_{k-1-i}.
$$
The monomials are independent before dividing by mesons, since the two baryon series can be prescribed independently on the invertible locus. Thus the mode has rank $k$. It kills precisely the sum on this span.

At every larger colour dimension only the $p_N(k)$ meson expressions remain. The finite answer is $p_N(k)+k$. Translation on these positive-weight spaces is injective by the four-dimensional radial norm. Therefore for $k\ge1$ the primary multiplicities are
$$
 p_N(k)-p_N(k-1)+1,\qquad p_N(k)-p_N(k-1)
$$
at $N$ and at every larger colour dimension, respectively. Even a comparison with unspecified action on the meson multiplicities leaves at least one independent direction outside its image modulo translations, provided it preserves these charges and intertwines translations. The comparison fixing meson expressions attains the bound.

## The operator

Write $(N)_i=N(N+1)\cdots(N+i-1)$ with $(N)_0=1$. With the coefficient of $b_k\widetilde b$ fixed to one, the relative derivative primary is
$$
 X_k=\sum_{\substack{0\le i\le k\\\text{derivative placements}}}
 \frac{(-1)^{k-i}(N)_k}{(N)_i(N)_{k-i}}\,b_i\widetilde b_{k-i}.
$$
Indeed the holomorphic special conformal generator $L_1$ sends $b_i$ to $(N+i-1)b_{i-1}$ for $i>0$ and kills $b_0$. The regular products allow its ordinary product rule here. The coefficients obey
$$
 (N+i)c_{i+1}+(N+k-i-1)c_i=0\qquad(0\le i<k).
$$
Thus $L_1 X_k=0$. At the bound only the holomorphic translation and its adjoint connect highest Schur components. All other special conformal actions from the highest component would violate a bound or the spin condition. This gives a conformal primary. For $k>0$ the coefficients are nonconstant, so $J_1 X_k\ne0$. In the multiplet notation of [Beem et al., table 1](https://arxiv.org/abs/1312.5344) the parent is $\widehat{\mathcal C}_{N-1((k-1)/2,(k-1)/2)}$. Each $X_k$ is a sum of products of derivatives of two lower operators.

## Two-point calculation

For the dual components use the antibaryon of the first block and baryon of the second, in that order. A superscript $\vee$ below denotes precisely these choices, with derivative placements kept unchanged. The ratio uses the invariant chiral pairing, with its sign.

The four-point function of $b,\widetilde b,b^\vee,\widetilde b^\vee$ is the product of the two matching two-point functions. Indeed a same-charge pair has weight at least $N$ in its output by [the two current channels](CURRENTS.md#lowering-by-either-baryon). A disjoint opposite-charge pair is regular by the extremal flavour bound. Thus each coordinate has only the matching pole, of order at most $N$, and decays at infinity at least as the inverse $N$th power. The leading pole fixes the whole function.

For divided orders $i,j$ on the two ends of a single propagator the coefficient after differentiation is
$$
 \frac{\partial_z^i\partial_w^j}{i!j!}(z-w)^{-N}
   =(-1)^i\frac{(N)_{i+j}}{i!j!}(z-w)^{-N-i-j}.
$$
For a primary, inversion gives the common sign $(-1)^k$ relative to the radial coefficient. In the two holomorphic lowest-weight modules the divided translation at order $i$ has relative radial norm $(N)_i/i!$. Equivalently, send the opposite primary to infinity and use the factorized two-point functions. With $c_i$ as above,
$$
\begin{aligned}
 \frac{z^{2k}\langle X_k(z)X_k^\vee(0)\rangle}
      {\langle P(z)P^\vee(0)\rangle}
 &=(-1)^k\sum_{\substack{0\le i\le k\\\text{derivative placements}}}
 c_i^2\frac{(N)_i(N)_{k-i}}{i!(k-i)!}\\
 &=(-1)^k\sum_{\substack{0\le i\le k\\\text{derivative placements}}}
 \binom{N+k-1}{i}\binom{N+k-1}{k-i}\\
 &=\boxed{(-1)^k\binom{2N+2k-2}{k}} .
\end{aligned}
$$
The [independent check](primary.py) first differentiates both propagators at finite separation, retaining every cross term, then compares to the radial sum.

## Why projection and change of rank do not commute

Let $X=X_1$ and $H=J_{-1}P$. Use $H^\vee=J_{-1}P^\vee$ with the same current. At the original colour dimension the matrix of chiral pairings of $(X,H)$ with $(X^\vee,H^\vee)$, divided by the $P,P^\vee$ pairing at unit separation, is
$$
 \begin{pmatrix}
 -2N&2N\\
 -2N&-2N^2
 \end{pmatrix}.
$$
The off-diagonal terms follow by differentiating the baryon Ward identity on the two opposite charges. For instance, the factor $N/(w-z_1)-N/(w-z_2)$ differentiated by $\partial_{z_1}-\partial_{z_2}$ at $z_1=z_2$ gives $2N/(w-z_1)^2$. The bottom-right term is the central term of $J$. The determinant is $4N^2(N+1)$.

The combination $X+H/N$ has zero pairing with $H^\vee$ and relative pairing $-2(N+1)$ against $X^\vee-H^\vee/N$. It is the neutral [affine primary](AFFINE.md#constructing-the-primaries) with $p=2$. The pure four-dimensional operator $X$ is a different linear combination. To see this, let $\Pi_{R=N}$ project to the indicated $SU(2)_R$ weight. The mode commutator gives $L_1 H=J_0P=0$, and $L_1$ preserves $R$. The finite primary space at this $R$ is one-dimensional. Distinct $R$ weights are orthogonal, so the matrix gives
$$
 \Pi_{R=N}(J_{-1}P)=X .
$$
The other possible $R$ component of $H$ has $R=N+1$. At every larger colour dimension the primary space at $R=N$ in this old determinant flavour is zero. With the baryon current of that theory and the same old meson determinant one obtains
$$
 \Pi_{R=N}(J_{-1}P)=0 .
$$
Consequently comparison of a two-dimensional current word followed by projection at the smaller rank can manufacture a purported ancestor from a sector that was zero upstairs. The extension test must be performed on the physical charge spaces that one intends to compare. The [all-orders current calculation](PROJECTION.md) gives the exact dimension of this effect at every derivative degree.
