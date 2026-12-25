# How much of the primary is visible to larger ranks?

[Split primary](PRIMARY.md) · [Projected currents](PROJECTION.md) · [Two exact calculations](gram.py)

Keep the determinant flavour, $R=N$ and the $k$ derivatives of [the split baryon pair](PRIMARY.md#the-operator). Use the radial pairing divided by the norm squared of $P=b\widetilde b$. Equivalently use the chiral pairing with the dual at infinity and the common inversion sign removed. At each fixed set of four-dimensional charges this pairing measures the same orthogonal projections by the [unitary Schur correspondence](CURRENTS.md#physical-inputs).

For $k\ge1$ write $\widehat X_k$ for the primary $X_k$ after orthogonally subtracting every extending meson. The meson subspace is preserved by holomorphic translation and special conformal transformation. The subtraction preserves primarity. It vanishes for **every odd** $k$ and is nonzero for **every even** $k$. At order two the exact fraction removed is
$$
 1-\frac{\|\widehat X_2\|^2}{\|X_2\|^2}
   =\boxed{\frac{N-1}{N(N+1)(2N+7)}} .
$$

## Measuring the overlap

For a partition $\lambda$ of $k$ padded to $N$ entries let $D_\lambda$ be the determinant contraction of $N$ mesons with the respective divided derivative orders $\lambda_i$. Use the polarized determinant, symmetric in the entries and equal to $\det M$ when all entries are $M$. The placement $i$ on the split side means $b_i\widetilde b_{k-i}$, with $b_i=\partial^i b/i!$ and the same convention on $\widetilde b$. The cross pairing is
$$
 T_{\lambda i}=[t^i]\prod_{j=1}^N(1+t+\cdots+t^{\lambda_j}).
$$
To derive it, each meson of order $\lambda_j$ at infinity brings a dual off-diagonal current mode of number $\lambda_j+1$. Commute the modes onto the two baryons at $z,w$. The generators on the two opposite insertions of the invariant volume pairing have opposite signs. All the off-diagonal generators on this side commute. Thus the only position dependence is
$$
 \frac{\prod_{j=1}^N(z^{\lambda_j+1}-w^{\lambda_j+1})}{(z-w)^N}.
$$
The constant is fixed by the case $\lambda=0$, where both operators reduce to $P$. Extracting $z^i w^{k-i}$ gives the rule.

The row of $T$ is symmetric under $i\mapsto k-i$. The coefficients $c_i$ of $X_k$ have exchange parity $(-1)^k$. At odd order all overlaps vanish. At even order it already suffices to take the meson with one excited entry. Its pairing is
$$
 \langle D_{(k)},X_k\rangle
 =\sum_{\substack{0\le i\le k\\\text{derivative placements}}}
 (-1)^{k-i}\frac{\binom{2N+k-2}{N-1+i}}{\binom{2N+k-2}{N-1}}
 =\frac{(1+(-1)^k)(N-1)}{2N+k-2}.
$$
The last evaluation follows by splitting the numerator binomial into its two Pascal terms. Nonzero $J_1 X_k$ [excludes full containment](PRIMARY.md#the-operator) at every positive $k$.

## The full subtraction

Use $C$ for the meson Gram matrix and $G$ for the split Gram matrix at this order. The latter is diagonal with
$$
 G_{ii}=\binom{N+i-1}i\binom{N+k-i-1}{k-i}.
$$
The labels $i$ and $\lambda$ enumerate states. The labels in $G,C,T$ are row and column labels of pairing tables. To compute $C$, write $o(\mu)$ for the number of distinct permutations of $\mu$. For $\sigma$ in the permutation group $S_N$ let $\ell(\sigma)$ count cycles, including fixed points. Splitting each derivative order of the first determinant between the quark and antiquark gives
$$
 C_{\lambda\mu}
 =\frac{1}{N!\,o(\mu)}
 \sum_{\substack{\alpha+\beta=\lambda\\\text{nonnegative derivative placements}}}
 \sum_{\substack{\sigma\in S_N\\\text{relative permutations}}}
 \operatorname{sgn}(\sigma)N^{\ell(\sigma)}
 \mathbf 1_{\operatorname{sort}(\alpha+\sigma\beta)=\mu}.
$$
Here the indicator requires the indicated decreasing rearrangement. This computation uses a free realization **only for correlators of flavour currents**. The affine levels and vacuum determine those correlators uniquely by the Ward identity. In a realization by $N$ copies of symplectic bosons, each divided quark derivative must meet a matching dual derivative at infinity. The two volume tensors give the sign of the relative permutation. Its cycles are the closed colour sums. The average over the second placement gives the factor $1/o(\mu)$. The remaining denominator is fixed at zero derivatives by the signed cycle sum $N(N-1)\cdots1=N!$.

In matrix notation, with $c$ the column of coefficients of $X_k$, the answer is
$$
 \widehat X_k=X_k-
 \sum_{\substack{\lambda\vdash k\\\text{at most } N\text{ parts}}}
 (C^{-1}Tc)_\lambda D_\lambda,\qquad
 \|\widehat X_k\|^2=c^{\mathsf T}(G-T^{\mathsf T}C^{-1}T)c.
$$
The complete split matrix after subtraction has rank $k$. Its only zero corresponds to the total derivative of $P$ of order $k$.

At $k=2$ take the placements $(2),(1,1)$ in this order. The matrices and coefficient column are
$$
 C=\begin{pmatrix}
 1+2/N&-2/N\\
 -2/N&12/(N(N-1))
 \end{pmatrix},\qquad
 T=\begin{pmatrix}1&1&1\\1&2&1\end{pmatrix},\qquad
 c=\begin{pmatrix}1\\-(N+1)/N\\1\end{pmatrix}.
$$
Thus
$$
 \widehat X_2=X_2-\frac{N-1}{2(2N+7)}
 (4D_{(2)}-3D_{(1,1)}),\qquad
 \|\widehat X_2\|^2=\frac{(2N+1)^2(N^2+4N+1)}{N(2N+7)} .
$$
The unsubtracted norm squared is $(2N+1)(N+1)$. The removed fraction at three colours is $1/78$ at order two, $1/760$ at order four and $1013/3830190$ at order six.

## The current that selects the orthogonal primary

The projection $\Pi_{R=N}J_{-1}^k P$ is primary since $[L_1,J_{-1}]=J_0$ and all factors are neutral. It is orthogonal to all mesons by [moving one mode](PROJECTION.md#all-neutral-extremal-charges). This leaves exactly the line of $\widehat X_k$. Pairing against $X_k^\vee$ fixes the coefficient. Moving the $k$ modes gives $N^k(-1)^{k-i}\binom ki$ on placement $i$ of the dual split pair. Since
$$
 G_{ii}c_i=(-1)^{k-i}\binom ki\binom{N+k-1}k ,
$$
one obtains
$$
 \boxed{\Pi_{R=N}J_{-1}^kP
 =\frac{N^k}{\binom{N+k-1}k}
   \frac{\|X_k\|^2}{\|\widehat X_k\|^2}\,\widehat X_k .}
$$
At any larger colour dimension the left hand side is zero. For odd $k$ the norm ratio is one. For even $k$ keeping the same ratio would give an incorrect physical coefficient.

[The verifier](gram.py) recomputes $C$ by commuting positive modes through negative modes at level $-N$ using matrix units of $\mathfrak{gl}_{2N}$. It also changes the projected form to a basis of divided translations of every lower primary, tests the translation norms and checks all $k$ current probes of the [projection test](PROJECTION.md#an-explicit-basis-at-determinant-flavour).
