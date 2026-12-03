# Quantum fortuity at two weak-coupling cusps

## One graviton product at two cusps

In the rank-three pair $\mathrm{SO}(7)$ and $\mathrm{USp}(6)$, let $P(\hbar)$ be the same sum of marked quantum products of gravitons, evaluated in each theory. The loop parameter $\hbar$ orders the supercharge $\mathbf Q=Q_0+\hbar Q_1+\cdots$. Its tree differential is $Q_0$. Brackets denote a cohomology class.

$$
P(\hbar)=P_0+\hbar P_1+\cdots,\qquad \mathbf QP(\hbar)=0.
$$

### At the orthogonal cusp

The tree polynomial $P_0$ is closed before imposing trace identities. It vanishes on the rank-three Cartan, the commuting diagonal fields. Appending it to the $\mathrm{SO}(7)$ boundary matrix raises the rank.

$$
\operatorname{rank}(Q_0\mid P_0)-\operatorname{rank}Q_0
=1152-1151=1.
$$

### At the symplectic cusp

There is a nine-letter cochain $K$ with $Q_0K=P_0$. Subtract its quantum boundary and divide the resulting series by $\hbar$.

$$
\begin{aligned}
\frac{P(\hbar)-\mathbf QK}{\hbar}\bigg|_{\hbar=0}
 &=P_1-Q_1K,\\
[P_1-Q_1K]&=-112[\omega_{\mathrm{low}}]\ne0 .
\end{aligned}
$$

Here $\omega_{\mathrm{low}}$ is the repository’s lowered nine-letter representative. Its finite-rank tree cohomology has dimension $7294-4336-2957=1$. Before imposing rank-three identities the same space has dimension $7760-4492-3268=0$. The first nonzero symplectic coefficient is classically fortuitous.

[Graviton recipe and rational boundary](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/README.md) · [Integer-frame certificate](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/relative_verified.json)

## What changes in the full charge block?

Fix energy $E$, R-charges $R_1,R_2,R_3$, and spins $J_L,J_R$ at

$$
(E;R_1,R_2,R_3;J_L,J_R)=(11;5,2,2;1,0).
$$

The level is $j=2(E+J_L)=24$. The Taylor derivative counts $n_+,n_-$ agree in this block. The table groups the classes by that count and by the number $Y$ of letters. The arrows run from tree cohomology to the associated graded of perturbative survivors.

$$
\begin{array}{c|c|c|c}
n_+=n_-&Y& \mathrm{SO}(7)&\mathrm{USp}(6)\\ \hline
0&10&21\longrightarrow21&20\longrightarrow20\\
1&9&0\longrightarrow0&1\longrightarrow1\\
2&8&130\longrightarrow129&129\longrightarrow129\\
3&7&0\longrightarrow0&0\longrightarrow0\\ \hline
\text{total}&&151\longrightarrow150&150\longrightarrow150
\end{array}
$$

At zero derivatives the product dimensions are $1837-1151-665=21$ and $1832-1149-663=20$. The two-derivative slice contributes 129 surviving products at either cusp. The additional orthogonal tree class there has nonzero first differential.

$$
\begin{aligned}
\dim(\text{surviving tree-monotone directions})_{\mathrm{SO}(7)}
 &=21+129=150,\\
\dim(\text{surviving tree-monotone directions})_{\mathrm{USp}(6)}
 &=20+129=149 .
\end{aligned}
$$

An isomorphism of these two 150-dimensional survivor spaces must take some orthogonal direction outside the symplectic tree-monotone subspace. Applying this to an exact interacting state requires its survival and a physical transport identifying the two cusp limits. The formal product above supplies an operator to test for that identification.

[Full charge-block audit](https://github.com/lbotao399-stack/quantum-lifts-results/blob/39a31d7542ae66760a46e1b9bfee4d7c44a287f8/algorithms/dual_singlets_20261118/l24-so7-sp3/README.md) · [Classical SO/Sp comparison](https://arxiv.org/abs/2510.24008)

## An explicit finite-rank chain map

In the native trace alphabet, $\Psi_{(r,s,S)}$ is the superfield letter with Taylor degrees $r,s$ in $z_+,z_-$ and ordered odd-coordinate labels $S\subseteq\{0,1,2\}$. Take the two-letter trace $X$ below. Write $\partial_\pm\Psi$ for the first $z_\pm$ derivatives at the origin.

$$
X=\operatorname{Tr}\!\left(\Psi_{(0,0,\{0\})}
                       \Psi_{(0,0,\{1,2\})}\right).
$$

In the ordered target basis $\bigl(Q_0X,\operatorname{Tr}(\partial_-\Psi\,\partial_+\Psi)\bigr)$, the first coordinate of $\mathbf QX$ is 1. Its second coordinate is $\hbar$ times the entry below, using each family's native trace convention.

$$
\begin{array}{c|rrr}
\text{gauge rank }N&2&3&4\\ \hline
\mathrm{SO}(2N+1)&-12&-20&-28\\
\mathrm{USp}(2N)&-12&-16&-20
\end{array}
$$

One colour contraction splits the two-letter trace into two arcs. At most one is empty, so the coefficient is affine in the defining dimension. The rows therefore give $-4(2N-1)$ and $-4(N+1)$. Keep $X\mapsto X$. From rank $M$ to $N<M$ the corrected target maps are

$$
\underset{\mathrm{SO}}{\begin{pmatrix}1&0\\8(M-N)\hbar&1\end{pmatrix}}
\qquad
\underset{\mathrm{USp}}{\begin{pmatrix}1&0\\4(M-N)\hbar&1\end{pmatrix}} .
$$

The chain equation for $\mathrm{SO}(9)\to \mathrm{SO}(7)$ reads

$$
\begin{pmatrix}1&0\\8\hbar&1\end{pmatrix}
\binom{1}{-28\hbar}=\binom{1}{-20\hbar}.
$$

The maps compose because rank differences add. Both target words are quantum closed. Order two needs three input letters and six odd labels. $X$ has two letters and $Q_0X$ has three odd labels. The maps are exact to all orders on this subcomplex.

[Native trace differential](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/trace_descent.py)

## A chain map for the trace sector

For each of the two families, take the stable trace complex $C_\infty$ before finite-rank identities. Keep the defining dimension $N_F$ as a polynomial variable. In a coloured graph every empty colour loop contributes $N_F$. For a polynomial $f$ and trace word $w$, specialize at rank $N$ by

$$
\begin{aligned}
\pi_N:\ C_\infty[N_F][[\hbar]]&\longrightarrow C_N[[\hbar]],\\
 f(N_F)w&\longmapsto
 \begin{cases}
 f(2N+1)\,w|_{\mathrm{SO}(2N+1)},\\
 f(2N)\,w|_{\mathrm{USp}(2N)} .
 \end{cases}
\end{aligned}
$$

Here $C_N$ is the finite-colour trace complex. Contracting a given graph and then evaluating its colour loops gives its finite-colour action word by word. At each order and fixed charge, a coefficient of $\mathbf Q^2$ is a polynomial vanishing at every sufficiently large rank, where the trace words are independent after universal identities. Consequently

$$
\mathbf Q^2=0,\qquad \pi_N\mathbf Q=\mathbf Q_N\pi_N .
$$

On page $E_1=H(Q_0)$ and each subsequent page $E_{n+1}=H(E_n,d_n)$, $d_n$ is the $n$-th supercharge differential. The map induces the commuting square

$$
\begin{array}{ccc}
E_n(C_\infty[N_F])&\xrightarrow{\ d_n\ }&E_n(C_\infty[N_F])\\
\scriptstyle E_n(\pi_N)\downarrow&&\downarrow\scriptstyle E_n(\pi_N)\\
E_n(C_N)&\xrightarrow{\ d_{n,N}\ }&E_n(C_N).
\end{array}
$$

At fixed page take the image as the monotone subspace and the target modulo that image as the fortuitous quotient. After completion use the image of $H(\pi_N)$ on power-series cohomology. Specialization gives one map to each rank. For $\mathrm{USp}(2N)$ its kernel on scalars is the ideal generated by $N_F-2N$. These ideals are incomparable at distinct ranks.

[Colour contractions](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/supplement/supplement.tex#L260) · [Chang–Lin covering](https://arxiv.org/html/2402.10129v3#S2.SS2)

## When does ordinary restriction lift?

For physical ranks $M>N$ in the same family, write $\pi_0:C_M\to C_N$ for ordinary block restriction. A correction $\pi(\hbar)=\pi_0+\hbar\pi_1+\cdots$ must satisfy

$$
Q_{0,N}\pi_1-\pi_1Q_{0,M}
=\pi_0Q_{1,M}-Q_{1,N}\pi_0 .
$$

The right side induces $H(\pi_0)d_{1,M}-d_{1,N}H(\pi_0)$ on tree cohomology. Its vanishing is necessary and sufficient at first order. Indeed a map of complexes over $\mathbb Q$ that induces zero on cohomology is null-homotopic, by splitting both complexes into cohomology representatives and pairs consisting of a cochain and its boundary.

### A construction from a stable rank

Take $M$ large enough in the degrees under study that its tree cohomology has a basis of universal graviton products. Choose cochains $l$ complementary to the tree cycles, so the $Q_{0,M}l$ form a boundary basis. For every chosen product use the same marked recipe $P(\hbar)$ at both ranks. Set

$$
\begin{aligned}
l&\longmapsto\pi_0 l,\\
\mathbf Q_M l&\longmapsto\mathbf Q_N\pi_0 l,\\
P_M(\hbar)&\longmapsto P_N(\hbar).
\end{aligned}
$$

The entries on the left reduce to a tree cochain basis, hence form a power-series basis. On the first row the chain equation is the second row. On the other two rows both compositions vanish by nilpotence and product closure. This extends $\pi_0$ to all orders on the stated stable-source complex. The choices of product representatives and complements enter this map. For two unstable ranks the obstruction above must be tested.

[Cochain splittings](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/supplement/supplement.tex#L293) · [All-order graviton products](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L4695)

## The symplectic quotient has length one

Write $\mathcal H_N^{\mathrm{BPS}}$ for the cohomology over regular power series $\mathbb Q[[\hbar]]$ in this block, and $\mathcal H_N^{\mathrm{mon}}=\operatorname{im}H(\pi_N)$. In $\mathrm{USp}(6)$ take the closed cochain

$$
\mathcal O=\frac{P(\hbar)-\mathbf QK}{\hbar},
\qquad \hbar[\mathcal O]=[P(\hbar)]\in\mathcal H_N^{\mathrm{mon}} .
$$

If $[\mathcal O]$ had a regular stable preimage, its constant term would give a stable tree preimage of $-112[\omega_{\mathrm{low}}]$. The stable nine-letter cohomology is zero. Thus its coset is nonzero and one power of $\hbar$ kills it in the quotient.

The 149 regular product classes and $[\mathcal O]$ reduce to a basis of all 150 symplectic tree classes. They generate the completed cohomology by successively subtracting the leading term. In $\mathrm{SO}(7)$ the 150 surviving products already exhaust the possible leading terms. Hence for this entire block

$$
\mathcal H_N^{\mathrm{BPS}}/\mathcal H_N^{\mathrm{mon}}
\ \cong\
\begin{cases}
0 & \mathrm{SO}(7),\\
\mathbb Q[[\hbar]]/(\hbar) & \mathrm{USp}(6).
\end{cases}
$$

The symplectic image therefore has 149 unit diagonal entries and one entry $\hbar$ in suitable power-series bases. Allowing Laurent series $\mathbb Q((\hbar))$ makes $\hbar$ invertible. The quotient then vanishes at both cusps. The state $[\mathcal O]$ itself survives.

[Finite-colour product relation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/README.md#the-first-quantum-product-relation-in-this-sector) · [Full charge-block audit](https://github.com/lbotao399-stack/quantum-lifts-results/blob/39a31d7542ae66760a46e1b9bfee4d7c44a287f8/algorithms/dual_singlets_20261118/l24-so7-sp3/README.md)

## An interacting-point definition

At coupling $\tau$ on the conformal manifold, one can propose a definition using the exact ring of $Q$-closed local operators modulo $Q$-exact ones. Take all $Q$-cohomology classes in half-BPS multiplets, including their protected descendants. This choice uses superconformal multiplets and allows mixing between operators with the same charges.

Let $\mathcal H_N^{\mathrm{mon}}(\tau)$ be the subalgebra generated by those classes under the exact protected product, if that product is defined. The proposed exact fortuitous quotient is

$$
\mathcal H_N^{\mathrm{BPS}}(\tau)\big/\mathcal H_N^{\mathrm{mon}}(\tau)
\qquad\text{as a vector space}.
$$

Let $S$ be the physical duality map, taking $\tau$ to the dual coupling $S\tau$. If $S$ intertwines the chosen supercharge up to a nonzero scalar and preserves the protected product, it sends half-BPS multiplets to half-BPS multiplets. Acting on products of their classes gives one inclusion. Applying $S^{-1}$ gives the other.

$$
S\!\left(\mathcal H_{\mathrm{SO}(2N+1)}^{\mathrm{mon}}(\tau)\right)
=\mathcal H_{\mathrm{USp}(2N)}^{\mathrm{mon}}(S\tau).
$$

For this definition duality preserves the exact label. Path independence from a common interior point also requires the chosen transport to preserve this subspace. A leading tree term can change type where the regular product becomes divisible by $\hbar$. Identifying the transported rank-three state requires its operator mixing or a protected correlator. The coefficient $-112$ fixes the symplectic weak-coupling test.

[Protected primary product](https://arxiv.org/html/2509.16737#S4.SS3.SSS1) · [Tree-level duality comparison](https://arxiv.org/abs/2510.24008)

## The second differential of a dressed class

Take a product $AB$, with $Q_0A=Q_0B=0$, and let $\widehat B$ be a quantum-closed completion of $B$. Choose $C=Q_1A$ with $[C]\ne0$. When $[CB]=0$ at this rank, take a finite-rank primitive $K$ with $Q_0K=CB$.

The marked quantum product $\star$ obeys the graded Leibniz identity. Write $[\hbar]$ for the coefficient of the first power of $\hbar$. Since $\mathbf Q\widehat B=0$,

$$
\begin{aligned}
\mathbf Q(A\star\widehat B)&=(\mathbf QA)\star\widehat B,\\
Q_1(AB)+Q_0\bigl([\hbar](A\star\widehat B)\bigr)&=CB .
\end{aligned}
$$

The finite-rank primitive supplies the first correction to $AB$.

$$
\begin{aligned}
\mathcal O_1&=[\hbar](A\star\widehat B)-K,\\
Q_1(AB)+Q_0\mathcal O_1&=CB-Q_0K=0 .
\end{aligned}
$$

If $[AB]$ also survives the incoming first differential, the next test is

$$
d_2[AB]=\big[\,Q_2(AB)+Q_1\mathcal O_1\,\big]_{E_2}.
$$

Changing $\mathcal O_1$ by a tree cocycle changes the residual by a first differential, which vanishes in $E_2$. This computes the second-page test even though $[A]$ has disappeared. To certify fortuity on that page, one must also show that $[AB]$ lies outside the full image of $E_2(\pi_N)$.

[Marked-product Leibniz identity](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L3387) · [Page and boundary algorithm](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/supplement/supplement.tex#L291)

## The obstruction inside the trace identities

The specialization above is surjective on cochains. For a finite-colour cocycle $\mathcal O$ choose a cochain preimage $\widetilde{\mathcal O}$. The connecting map of the short exact sequence is

$$
\begin{gathered}
0\longrightarrow\ker\pi_N\longrightarrow C_\infty[N_F][[\hbar]]
\xrightarrow{\pi_N} C_N[[\hbar]]\longrightarrow0,\\
\delta_N[\mathcal O]=[\mathbf Q\widetilde{\mathcal O}]
\in H^{\bullet+1}(\ker\pi_N),\qquad
\ker\delta_N=\operatorname{im}H(\pi_N).
\end{gathered}
$$

Changing the preimage adds a boundary inside $\ker\pi_N$. If the connecting class is zero, subtracting its primitive in that kernel produces a closed preimage. For the symplectic class above, choose the universal closed marked product $\widetilde P$ and any cochain preimage $\widetilde K$ of the finite-colour primitive. Then

$$
\begin{aligned}
\widetilde P-\mathbf Q\widetilde K-\hbar\widetilde{\mathcal O}
&\in\ker\pi_N,\\
\mathbf Q(\widetilde P-\mathbf Q\widetilde K-\hbar\widetilde{\mathcal O})
&=-\hbar\,\mathbf Q\widetilde{\mathcal O}.
\end{aligned}
$$

This gives a primitive in the trace-identity complex for $\hbar\,\delta_N[\mathcal O]$, whereas $\delta_N[\mathcal O]\ne0$ by the stable tree calculation. Over $\mathbb Q[N_F][[\hbar]]$ the stable-source basis construction applies whenever the tree generators in the required degrees are spanned by universal products. Each such product has a polynomial-colour completion, and the tree splitting is independent of $N_F$. The resulting cohomology is free over the coefficient ring in those degrees. Thus these source families extend to large ranks.

Reducing the **map between completed cohomology modules** modulo $\hbar^{n+1}$ gives the rational image dimensions

$$
\begin{aligned}
\mathrm{SO}(7)&:\quad 150(n+1),\\
\mathrm{USp}(6)&:\quad 149(n+1)+n=150(n+1)-1 .
\end{aligned}
$$

Here $n\ge0$ is the retained power of $\hbar$. A truncation at the level of cochains can also produce end-of-filtration cycles. The displayed calculation uses the diagonal entries of the completed image.

For an adjacent-rank map, after a choice of lower corrections, the order-$n$ extension equation is

$$
Q_{0,N}\pi_n-\pi_nQ_{0,M}
=\sum_{\substack{1\le k\le n\\\text{supercharge orders}}}
\bigl(\pi_{n-k}Q_{k,M}-Q_{k,N}\pi_{n-k}\bigr).
$$

The right side is a closed degree-one map by the lower equations and nilpotence. Its map on tree cohomology must vanish for this choice of lower corrections. The displayed three-cochain examples solve every order because their only positive differential coefficient is $Q_1$.

The two-letter calculation retains the one-loop trace engines verbatim. The symplectic engine uses the two completeness terms with coefficients of magnitude $1/2$. The archived orthogonal engine uses magnitude $1$. Each rank map compares two members of a single family. [Orthogonal colour contraction](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/q1.py#L130) · [Symplectic colour contraction](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/so7_cartan_target_20261118/native/q1_sp.py#L179)

## Reproduction and physical scope

The compact replay uses two public commits in this repository and requires Python 3.10 or later. From a checkout of this note run

    git fetch origin review/n4-lift-methods-20261118 dot/l24-two-cusp-audit
    python3 notes/quantum-fortuity/verify.py

The script computes the six native two-letter coefficients, runs the rational tree-representative replay, and checks the pinned rank, coefficient and full-block records. The full native replays of the product reconstruction, the 1,832-coordinate symplectic primitive and the 2,689-coordinate returned boundary were also run for this note. They reproduce the archived receipts byte for byte. The full-block survivor count uses the cited audit, including its identification of the nonzero orthogonal descendant differential. [Product and primitive replay commands](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/README.md#replay) · [Full-block argument and representatives](https://github.com/lbotao399-stack/quantum-lifts-results/blob/39a31d7542ae66760a46e1b9bfee4d7c44a287f8/algorithms/dual_singlets_20261118/l24-so7-sp3/README.md)

For the operator-level S-duality question, the remaining observable is the projection of the physically transported $\mathrm{SO}(7)$ product onto the $\mathrm{USp}(6)$ nine-letter quotient after fixing regular cusp representatives. The value $-112$ is the coefficient for the same **formal product recipe** in the symplectic trace complex. The protected-correlator dictionary and exact survival at finite coupling remain open for this comparison. [Operator-level S-duality milestone F06](https://github.com/lbotao399-stack/quantum-lifts-results/blob/8f546baf1b60121e15b0806ef87f02aeee190068/research-roadmap/MILESTONES.md#f06)
