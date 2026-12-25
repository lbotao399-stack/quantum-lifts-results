# A chain map at a semisimple scalar

[Two-loop necessity](TWO.md) · [Regular restriction](RANK.md) · [Local equivalence](VACUA.md)

Work with the [ordered relative differential](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) $\mathbf Q=\sum_{\substack{n\ge0\\\mathrm{loop\ orders}}}\hbar^n Q_n$ on holomorphic jets in undeformed $\mathcal N=4$ SYM. For multiplication use the [marked-edge identity](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L2924-L2968) and associative cohomology under its QME hypotheses. The construction for the differential alone uses no product theorem.

## Fluctuations

Take a semisimple $J$ in the colour algebra $\mathfrak g$ and its centralizer $\mathfrak l$, with the restricted invariant form $\kappa$. Work over a splitting field of characteristic zero. The eigenspace construction descends since its formulas commute with field automorphisms. Primes indicate $\mathfrak l$. Use the odd Taylor field $\Psi(Z)$ at $Z=(z^+,z^-,\theta_0,\theta_1,\theta_2)$, with the last three variables odd. Include the constant ghost initially. Translate by
$$
(T_t O)(\Psi)=O(\Psi+t\theta_1 J),\qquad
\mathbf Q_t=T_t\mathbf Q T_{-t}.
$$
The new $\Psi$ denotes the fluctuation. The classical rule $Q_0\Psi=[\Psi,\Psi]/2$ gives, for $\Psi_X=\kappa(X,\Psi)$ with $[J,X]=\lambda X$,
$$
(Q_{0,t}-Q_0)\Psi_X=-t\lambda\theta_1\Psi_X .
$$
Both surviving letters of a positive [ordered path](../n4_d2_20261219/WARD.md#the-ordered-integral) have positive dotted order. Translating the two letters adds zero and translating the spectators cancels against the inverse translation. Thus $Q_{n,t}=Q_n$ for $n>0$. The same argument for multiplication is given below. In the target $J$ is central, so the differential is independent of $t$. Ordinary restriction $\rho$ in fluctuation variables intertwines $Q_{0,t}$ and $Q'_0$.

For a homogeneous linear map $B$ to the target let $|B|$ be its parity. Its kernel is its value on an ordered product of test fields at independent arguments. Use the graded extension over the argument variables. The classical map differential is
$$
D B=Q'_0 B-(-1)^{|B|}B Q_{0,t}
     =D_0 B+t A_1 B,\qquad
A_f=\sum_{\substack{i\\\mathrm{input\ slots}}}\lambda_i\theta_{i,f}.
$$
Here $D_0$ denotes this differential at zero background, $\lambda_i$ is the eigenvalue on test $i$, and $A_f$ acts by left multiplication. The derivation sign cancels when $\theta_{i,1}$ passes the preceding odd fields. Crossing $B$ supplies the remaining $(-1)^{|B|}$. The same formula holds for several input lists with the tensor differential.

## Which kernels contract

Use $\mathfrak l$-equivariant kernels with the following properties.

1. They vanish on a list consisting entirely of tests in $\mathfrak l$.
2. They are annihilated by $A_f$ for each flavour in a fixed nonempty subset of $\{0,2\}$.
3. For $H\in\mathfrak l$, they obey $i'_H B=(-1)^{|B|}B i_H$, where $i_H$ differentiates the constant ghost in direction $H$.

For the third condition, the anticommutator of the differential with ghost contraction is infinitesimal colour rotation, with the same sign on both sides. Indeed only the classical split has an undifferentiated ghost output. The background commutes with $H$. Thus the condition is preserved by the map differential. It permits restriction to invariant positive jets without projecting away any term in the argument.

For the second condition consider the odd derivation with value $-\lambda\theta_f\Psi_X$ on one test field. It anticommutes with every $Q_n$. At order zero use Jacobi, or the term linear in a background along $\theta_f J$ in $Q_{0,t}^2$. At positive order each path carries all three differences along every edge. Modulo those factors the odd arguments of its inputs and of its two affine outputs coincide. The sums of their colour weights agree by invariance of the bracket. This proves the derivation assertion with the graded signs, including spectators. Postcomposition by the target differential also preserves the annihilators.

For the first condition apply a source path to pure centralizer tests. Its two outputs have weights summing to zero. If they are neutral all tests remain in $\mathfrak l$. Otherwise the kernel on the resulting list is killed by $\lambda(\theta_{i,f}-\theta_{j,f})$ for a nonzero $\lambda$ and an unused flavour $f$. It is divisible by this difference, since multiplication by one exterior generator has kernel its principal ideal. The two arguments agree for a split. For a positive path their difference is a linear combination of edge differences and the path already contains every such factor. Hence both contributions vanish. For $\rho Q_n-Q'_n\rho$ the neutral part cancels instead, since restricting a nested bracket of centralizer elements gives precisely the smaller bracket.

On a list with $m>0$ charged tests use the left derivative
$$
s=\frac1m\sum_{\substack{i:\lambda_i\ne0\\\mathrm{charged\ slots}}}
\lambda_i^{-1}\partial_{\theta_{i,1}} .
$$
Set it to zero on pure centralizer lists. The exterior rules give
$$
s A_1+A_1s=1,\qquad s A_f+A_fs=0\quad(f=0,2)
$$
on the stated kernel space. Averaging respects exchange, and $s$ commutes with the centralizer action. Contraction of a constant ghost in $\mathfrak l$ deletes only a neutral slot, leaving $s$ unchanged on the others. The left derivative crosses $i'_H$ with a minus sign. Thus all three conditions persist.

One refinement will be used for nested restrictions. For any semisimple $H\in\mathfrak l$ the derivation in flavour $f\ne1$ with $H$ in place of $J$ is intertwined in the graded sense if the initial kernel intertwines it. Indeed $H$ preserves every $J$-weight space. The contraction acts on a different flavour and commutes with the colour operation. The preceding argument with edge differences works for $H$ on both source and target. In particular the two unused conditions hold for **every** direction in the centre of $\mathfrak l$ when constructing the map from $\rho$.

## Solving the map equation

Seek an even $R=\rho+\sum_{\substack{n\ge1\\\mathrm{loop\ orders}}}\hbar^n R_n$ intertwining $\mathbf Q_t$ and $\mathbf Q'$. Set $R_0=\rho$. At order $n>0$ solve
$$
D R_n=
\sum_{\substack{1\le i\le n\\\mathrm{loop\ orders}}}
(R_{n-i}Q_i-Q'_i R_{n-i}).
$$
The right side is closed since the full map differential squares to zero and all lower defects vanish. It has the three properties above, for **both** unused flavours. Filter by output letter number minus input letter number. The term $t A_1$ preserves this difference and $D_0$ raises it by one. For the lowest remaining piece $F$ of a closed defect one has $A_1F=0$. Subtract $D(t^{-1}sF)$ and repeat in the next degree. The remainder stays closed. Every step increases the lowest remaining difference.

At order $n$ the lower bound for this difference in $R_n$ is $1-n$, by induction from the shift $1-i$ for $Q_i$. All terms of $R_n$ have strictly negative powers of $t$. For an individual term with difference $b$ the power is $-n-b$, since $D_0$ raises length, $s$ preserves it and each division lowers the power once. Thus for fixed order, input and output lengths the procedure is finite. Equivalently each map preserves the sum of length, power of $\hbar$ and degree in the background. The completed target permits increasing fluctuation degree. A fixed coefficient involves finitely many jets, since the only additions to dotted degree are the two orders contributed per loop.

The identical subtraction contracts any closed defect for the **full** map differential with these properties and lower bounds at each order. First cancel its lowest loop order, then proceed by induction. For additional commuting scalar shifts in other flavours the preserving part is the sum of the corresponding weighted multiplications. The same $t^{-1}s$ anticommutes to the identity there as well. When $R$ already intertwines these additional terms, its formula is unchanged.

## Marked multiplication

Let $\mu$ denote the marked product. For the cubic interaction the [product forests](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3690-L3711) at order $n$ have $n$ interaction vertices and $2n$ physical edges. Each tree meets both insertions and retains one field, at a vertex of degree two. That field has a dotted derivative. Without its source the two incident resistances enter the conserved currents only by their sum. Opposite variations at fixed sum kill the top current form, also with polynomial edge displacements, as in the [current proof](../so_sp_product_map_20261221/SHEAR.md#the-current-and-its-first-moment). This proves scalar translation covariance and the ghost-contraction rule. Uncontracted insertion fields are spectators, possibly translated in the dotted arguments.

The colour of each surviving field is an iterated bracket of the spoke colours. The product of odd edge differences identifies the argument at the surviving field with those at its incident input tests. This can be checked before the odd integrations by adjoining an independent argument at each test. Multiplication by the difference along any tree path then gives zero by telescoping. Thus the unused derivations intertwine $\mu$, and on pure centralizer tests $\mu$ has only centralizer outputs with exactly the smaller coefficients. The order-$n$ length change is $3n-2(2n)=-n$.

The two-list defect
$$
R\mu-\mu'(R\otimes R)
$$
is closed by the chain Leibniz identity, vanishes on pure lists and obeys the other two conditions. The full contraction gives a homotopy to zero. It follows that $R$ induces a unital algebra map on cohomology. The argument applies to all relative classes, including state torsion.

## Values on single traces

For an invariant symmetric trace polarize its differentiated slots from a common direction $v$ at a common argument $Z$. In the [ordinary polarization](../g2_d2_20261219/KERNEL.md#signs-and-ordinary-polarization) use independent odd parameters $\xi_i$, so the arguments are $Z+\xi_i v$ with odd coefficients in $v$ for the dotted entries. On a charged list the two independent exterior forms $A_0,A_2$ both annihilate the correction kernel. It is divisible by their product. Equivariance forces the total weight to vanish. Under this substitution the two forms become
$$
v_0\sum_{\substack{i\\\mathrm{slots}}}\lambda_i\xi_i,\qquad
v_2\sum_{\substack{i\\\mathrm{slots}}}\lambda_i\xi_i.
$$
Their product is zero. The same holds on pure lists by construction. Taking the multilinear coefficient, polarizing and simultaneously translating proves that every correction vanishes on a single trace. Background entries are neutral constants and do not affect the argument. For a marked product of traces the preceding homotopy gives ordinary restriction of the generators followed by the **target marked product** on classes.
