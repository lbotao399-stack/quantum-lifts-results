# Restriction without a background

[Fluctuation calculation](CHAIN.md) · [Centralizer at a collision](VACUA.md) · [First-order application](../so9_sp4_marked_20261221/common/DELETION.md)

Let $\mathfrak l$ be a semisimple element's centralizer in $\mathfrak g$ with the induced form. For the [chain map](CHAIN.md#solving-the-map-equation) $R_t$ on fluctuations about $t\theta_1 J$ and the translation $T_t$ of polynomial inputs, take the coefficient
$$
\mathcal R_{\mathfrak g,\mathfrak l}=[t^0]R_t T_t .
$$
This is a filtered chain map on the undeformed relative complexes with ordinary restriction at order zero. At order $n$ a term from $R_n$ of power $t^{-k}$ has length change $k-n$. Translation contributing $t^k$ removes $k$ letters. The total change is $-n$ and $k$ is bounded by the original length. The Taylor degrees change by the same two dotted gains and three flavour losses per loop as for the marked product. In fact $s$ extracts one extra input flavour compensated by one background power. The constant term has the original physical charges.

For polynomial representatives with finite sums of homogeneous terms we prove the following identities on **regular** cohomology, including classes killed by powers of $\hbar$,
$$
\begin{aligned}
[R_t T_t]&=T'_t[\mathcal R_{\mathfrak g,\mathfrak l}],\\
[\mathcal R_{\mathfrak g,\mathfrak k}]
&=[\mathcal R_{\mathfrak l,\mathfrak k}]
  [\mathcal R_{\mathfrak g,\mathfrak l}].
\end{aligned}
$$
Here the brackets denote induced maps. In the second line $\mathfrak k$ is a further centralizer in $\mathfrak l$. The map is independent of the separating element $J$ and scalar direction. It preserves marked multiplication. No inverse of the loop parameter is used.

## Two independent scalar directions

Choose a semisimple $K$ in the centre of $\mathfrak k$ with centralizer exactly $\mathfrak k$ in $\mathfrak g$ and in $\mathfrak l$. Indeed if $\mathfrak k$ is the centralizer in $\mathfrak l$ of $H$, a generic linear combination of $J,H$ works by avoiding a finite set of root hyperplanes. For $\mathfrak k=\mathfrak l$ take any other separating element of its centre. Let $T_u$ translate by $u\theta_0 K$ and $R_u$ use the contraction in flavour zero. A superscript on a map indicates its source and target where needed.

First work on the source with **both** shifts. The maps
$$
 R_u^{\mathfrak l,\mathfrak k} R_t^{\mathfrak g,\mathfrak l},
 \qquad R_u^{\mathfrak g,\mathfrak k}
$$
both intertwine the source with $\mathbf Q^{\mathfrak k}$. For the first map the term linear in $u$ passes through $R_t$ by the [unused-flavour intertwining](CHAIN.md#which-kernels-contract). For the second map the term linear in $t$ passes to zero since $J$ is central in $\mathfrak k$. Their difference vanishes on pure $\mathfrak k$ tests. It is annihilated by the weight sum in flavour two for $K$, and is equivariant and horizontal for $\mathfrak k$. The preserving part of the classical map differential is $u A_0^K+t A_1^J$, where the superscript indicates the element supplying the weights. Contract by $u^{-1}s$ in flavour zero using the $K$-weights. It anticommutes with the other term because the two elements commute and the flavours differ. The full subtraction of [the chain calculation](CHAIN.md#solving-the-map-equation) makes the displayed maps chain homotopic. At fixed loop order their length differences are bounded below, and each subtraction increases the lower bound. The identity map is used for equal source and target.

Second, as maps from the source shifted by $t$ alone to $\mathfrak l$ shifted by $u$, compare
$$
 R_t^{\mathfrak g,\mathfrak l} T_u,\qquad
 T'_u R_t^{\mathfrak g,\mathfrak l}.
$$
Both are chain maps by the same intertwining. Their difference vanishes on pure $\mathfrak l$ lists and is killed by the $J$-weight sum for flavour two. Translation by $K$ only deletes $J$-neutral tests. Equivariance and ghost contraction are needed only for $\mathfrak k$, which centralizes both shifts. The first property of [the kernel argument](CHAIN.md#which-kernels-contract) still uses the full set of pure $\mathfrak l$ lists. Filter by length difference **plus degree in $u$**. Translation preserves this filtration degree. The target term linear in $u$ raises it by one, just as the unshifted splits do. Contract its preserving part $t A_1^J$ using the $J$-weights in flavour one. This gives the second chain homotopy.

Precompose the first comparison with $T_u T_t$. In the second comparison precompose with $T_t$ and postcompose with $R_u^{\mathfrak l,\mathfrak k}$. Taking $[t^0]$ gives, on classes,
$$
[R_u^{\mathfrak g,\mathfrak k}T_u]
=[R_u^{\mathfrak l,\mathfrak k} T'_u]\,
 [\mathcal R_{\mathfrak g,\mathfrak l}] .
$$
For the first comparison the direct map has no $t$ dependence before precomposition. In the second comparison the filtered degree at fixed loop order fixes the negative power of $t$, so $[t^0]$ after translation involves only finitely many subtraction steps. Each such step involves finitely many powers of $u$ on a polynomial input. At fixed $u$ exponent the final composition is consequently finite as well. Thus these are coefficientwise homotopies in the ordinary relative spaces, including for regular classes with nonzero annihilator. One extends by linearity and the loop filtration.

Take $\mathfrak k=\mathfrak l$. The right side is just translation in the central variables of the smaller theory after constant restriction. This proves the first identity, with the two directions interchanged, and the independence of the constant map by taking $[u^0]$. Any two independent scalar directions can be used in a flavour frame of determinant one. For parallel directions compare each with a common independent direction. Taking $[u^0]$ for general $\mathfrak k$ proves transitivity.

## Products and divisibility

The shifted map preserves products on cohomology by the [marked homotopy](CHAIN.md#marked-multiplication). Before taking constant terms the powers in either factor are bounded above by the number of translated letters. Their negative coefficients vanish on classes by the first identity. Consequently the constant term of a product is the product of the constant terms on cohomology. This proves the ring assertion, also after inversion of $\hbar$. On every marked expression apply ordinary block substitution to the [single generators](CHAIN.md#values-on-single-traces) and use the target marked product.

In particular restriction preserves relations, state torsion, and divisibility by each $\hbar^n$, also in the quotient by state torsion. The same holds for each scalar background coefficient. If a proposed relation has a nonzero descendant it cannot vanish upstairs. The converse does not follow.

## Removing a plane or a line

For $SO(2r+1)$ and $Sp(r)=USp(2r)$ take $J$ with one eigenvalue pair $1,-1$ and zeros on the retained space. In the centralizer the remaining one-dimensional factor is free. Its positive jets may be set to zero since every interacting colour bracket with it vanishes. A defining symmetric trace of even degree $2m$ on the selected scalar then restricts to
$$
\operatorname{Tr}((\Phi')^{2m})+2t^{2m}.
$$
On a polarized direction $v$ the second term is $2(t v_1)^{2m}$, and its positive simultaneous translations vanish. In a product, $[t^2]$ is twice the sum over deletions of one selected quadratic trace. This gives the [quadratic rule](../so9_sp4_marked_20261221/common/DELETION.md#effect-on-protected-inputs) at every loop order, with the higher coefficients obtained by ordinary polynomial expansion.

For $SU(N)$ use the traceless $J$ with $N-1$ eigenvalues $1$ and the last $1-N$. On the smaller simple block and after setting the free fluctuations to zero, the trace of the $m$th power becomes
$$
\sum_{\substack{0\le i\le m\\\mathrm{binomial\ terms}}}
\binom mi t^{m-i}\operatorname{Tr}((\Phi')^i)
+((1-N)t)^m,\qquad
\operatorname{Tr}(\mathbf1)=N-1,\quad \operatorname{Tr}(\Phi')=0 .
$$
Polarization and simultaneous translations act on this identity. In particular the first coefficient for $m\ge3$ is $m\operatorname{Tr}((\Phi')^{m-1})$ and the second coefficient for $m=2$ is $N(N-1)$. The shifted smaller block has trace $(N-1)t$, cancelled by the last entry.
