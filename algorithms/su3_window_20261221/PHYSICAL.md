# Physical charge through $j=33$ for $SU(3)$ and $j=28$ for $SU(4)$

Use $Q=Q^4_-$ with radial adjoint $S_4^-$ and $\Delta=2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3$. Here $E$ denotes the radial energy, $J_L$ the selected left weight and $R_i$ the internal charges. Assume the [physical operator and Ward inputs](../su3_primary_20261220/WARD.md), including homogeneity, unitarity, the nonanomalous superconformal identities and the usual weak-coupling expansion, in each simple theory. The instanton calculation additionally uses the [microscopic local action principle and weak-cusp sector expansion](../instanton_current_20261220/INSERTION.md#physical-inputs-and-chirality). The perturbative argument below uses the first interacting current on the free face. It makes no identification of higher physical currents with the relative kernels.

## Complete harmonic spaces

Use [the covariant coefficients of $(4\pi/g_{\rm YM})\Psi(2z,\theta)$](../su3_primary_20261220/CHANNEL.md#complete-cochains). A letter with dotted degrees $p,q$, ordered flavour subset $I$ and degree $k=p+q+|I|>0$ has radial weight $(k-1)!/(p!q!)$ times the defining colour form and parity $1+|I|$ modulo two. The omitted singleton components have strictly positive free $\Delta$. The equations of motion eliminate traces and antisymmetric derivative pairs as in the linked calculation. In particular the first interacting action is $g_{\rm YM} Q_0/(4\pi)$ on all singlets. The spin exclusion of two-to-one replacements there is independent of the colour rank.

For total dotted degrees $n_+,n_-$, flavour degrees $\theta_i$, total degree $d$ and length $Y$, the dotted magnetic weight $J_R$ and the other charges satisfy
$$
2J_R=n_+-n_-,\qquad
2J_L=d-Y,\qquad
2(R_i+J_L)=2\theta_i+n_++n_-,\qquad
j=2(E+J_L)=2d+n_++n_-.
$$
$Q$ preserves $j$, the three $R_i+J_L$, dotted spin and charge conjugation $C$. It decreases $2J_L$ by one. Sum **all** native lengths and dotted degrees at the specified physical charges.

Here is a column prescription for the matrices. At each native charge use lexicographic order on $(p,q,I)$, canonical cyclic words with the Koszul signs, then ordered products of traces. Project to the stated $C$ by minus transpose. Form the full radial Wick matrix with the above weights and the traceless defining contraction (exchange minus $1/N$ times the trace contraction for $SU(N)$). Keep successive independent columns, equivalently the first nonzero leading extensions of principal Gram minors. This factors out all and only the free nulls, including finite-trace relations. Take the free coordinates of the simultaneous kernel of $Q_0$ and its radial adjoint in increasing order in reduced row echelon form. Retain the induced Gram matrix, with no additional rescaling. This gives a rational basis prescription using only the physical inputs. For compact highest columns also impose the two flavour and one dotted raising equations. The same prescription with the centralizer lowerings imposed gives the lowest states if desired. The vanishing below holds on the entire harmonic space before that restriction.

Use the [renormalized endpoint and current prescription](../su3_primary_20261220/WARD.md#construction-of-the-physical-operators), including subdivergences, evanescent terms and all local mixings. Denote the full radial form by $G$ and the divided charge by $q=(4\pi/g_{\rm YM})Q$ in the following mixing equations. Thus $q(0)=Q_0$ and $q^\dagger=G^{-1}\overline q^{\,t}G$, with the inverse on the input. Take the [invariant graph](../su3_primary_20261220/WARD.md#the-finite-mixing-equations) of $2\{q,q^\dagger\}$ over the free harmonic columns. With block entries $A,B,C,D$ in harmonic-first order its lower matrix $Z$ solves
$$
C+DZ=Z(A+BZ),\qquad Z(0)=0 .
$$
Here $C$ in this equation is a matrix block. At each order the new coefficient is fixed by $D(0)^{-1}$ on the full orthogonal complement. There is no small-eigenvalue inversion on the graph. The charge, its adjoint and commuting symmetries preserve the graph. Its complementary complex is contractible. In the graph frame with induced form $H$, the transport $F(0)=1,\ 2HF'=-H'F$ along real $g_{\rm YM}$ preserves the given free norms and all cross pairings. The identities below decide this entire graph without choosing an unmixed continuation for any individual bare product.

## Two separated insertions

Take the first nonzero perturbative coefficient of the graph charge at a fixed level. The [separated short-factor identity](../su3_primary_20261220/WARD.md#two-separated-ward-tests) kills its stable sources. Indeed the bra of $q^\dagger w$ vanishes on a separated product of short factors for every graph vector $w$ of the target. At the free end the selected energy gives the radial pairing with the ordinary product. No contraction of these chiral letters at separated points contributes. The stable minor remains invertible. Thus the rank of the graph charge over the series field at any shifted source is bounded by the source dimension outside the stable image. This rank statement holds even above the two cutoffs. For four colours keep the **whole** half-BPS scalar space through degree four, including both $\operatorname{Tr}(X^4)$ and $\operatorname{Tr}(X^2)^2$ and their possible mixing, with $X=\gamma^1$ the first scalar. Exact scalar primaries can be chosen with the specified free limits. Their polarizations and centralizer translates generate the stable image by the connected hook and Cayley–Hamilton.

Next let $M$ stand for a specified sequence of scalar insertions on distinct nested spheres, each with the [normalized uniform measure](../physical_diagnostic_20261204/README.md#3-physical-multiplication-without-a-coincident-product-convention). For a graph source $v$ and a shifted target bra $w$ use
$$
\langle w|M q|v\rangle=\langle q^\dagger w|M|v\rangle .
$$
If the first image has nonzero classical restriction to diagonal jets, then multiplying it by distinct monomials in the independent traces $\operatorname{Tr}(X^i)$, $2\le i\le N$, at one added degree gives linearly independent classes. Boundaries restrict to zero. A nonzero scalar polynomial is a non-zero-divisor also after exterior generators are adjoined. The first nonzero coefficient on the left consequently has independent columns for those sequences $M$.

For three colours the right side has uniformly bounded rank by [localization](../su3_primary_20261220/WARD.md#a-uniform-bound-at-large-r_1), while degree $6m$ has $m+1$ monomials for $m\ge0$. For four colours the fixed transverse cost is $\theta_2+\theta_3+n_++n_-$. At this cost every letter other than $X$ consumes at least one unit. Traces of words in the finitely many remaining letters have strings of $X$ of length at most three by Cayley–Hamilton over the polynomial ring in traces of degrees $2,3,4$. Kernels, cohomology and the quotient by stable classes are finite modules over this ring.

Invert the discriminant $\prod_{i<l}(x_i-x_l)^2$ of degree twelve for the four eigenvalues of $X$. On the ordered diagonal cover the split of an off-diagonal jet with flavour one has leading coefficient $\pm(x_i-x_l)$ on the corresponding jet without flavour one. All other products have smaller transverse costs on each factor. The [triangular pair contraction](../su3_primary_20261220/WARD.md#a-uniform-bound-at-large-r_1) applies entry by entry. For a traceless diagonal jet the four Vandermonde rows $1,x_i,x_i^2,x_i^3$ recover the entries from the trace zero and three traces against powers of $X$. Translating the three scalar traces gives the terms with all translations on one slot with coefficients $2p!q!,3p!q!,4p!q!$ up to the fixed right signs. For a jet lacking flavour one, polarize one slot first. Terms distributed among slots use only earlier transverse costs. Descent under the permutations proves that the localized cohomology is generated by stable classes. Thus a common power $K$ of the discriminant kills the finite quotient at each fixed transverse cost.

For each homogeneous generator the relative Hilbert series is bounded coefficientwise by
$$
\frac{1-z^{12K}}{(1-z^2)(1-z^3)(1-z^4)}
=\frac{1+z^2+\cdots+z^{12K-2}}{(1-z^3)(1-z^4)} .
$$
For $K>0$ its coefficient at nonnegative degree $n$ is at most $6K(1+\lfloor n/12\rfloor)$ by counting solutions of $3i+4l=n-2h$ for $0\le h<6K$. For $K=0$ the quotient vanishes. The finitely many generator shifts give a linear bound. At added degree $12m$ take trace exponents $6i,4l,3k$ with $i+l+k=m$. There are $(m+1)(m+2)/2$ such columns. For sufficiently large finite $m$ they outnumber the possible rank on the right. This contradiction proves that the leading image restricts to zero in either group.

## All physical partner shifts

Take the least level admitting a nonzero graph action and then its first nonzero coefficient there. It commutes with the leading compact action. A flavour-to-dot substitution raises the level by one. Every such image from below is killed, and every reverse substitution kills the output, by the [centralizer Ward equations](../su3_primary_20261220/CHANNEL.md). This argument permits level-dependent perturbative orders.

For every source outside the stable image the transposed diagram $t$ contains the $3$ by $2$ rectangle. In the quotient by substitutions from lower levels the compact highest weight has $\theta_i=t_i$ for $i=1,2,3$. Its dotted degrees are the number of rows below the first three and the number of twos among those rows. To see completeness, the polynomial tensor space is the direct sum of the hook Schur modules by signed Schur–Weyl duality. In each irreducible summand the highest vector generates by compact lowering and flavour-to-dot substitutions. Order the latter to the left by the Lie superalgebra relations. The quotient is therefore exactly the compact representation generated with no substitution, and its orthogonal dual is the simultaneous reverse kernel. The same argument for an arbitrary destination gives third flavour row at most one if it lacks the rectangle, in which case the second dotted degree is zero. Conservation would then require a nonpositive shift and could not decrease the source's third row.

If both dotted degrees increase by an integer $r$, charge conservation subtracts $r$ from all three flavour rows and leaves the number of ones in the tail unchanged. The number of twos increases by $r$. Since $d'=d-r$ and $2J_L'=2J_L-1$,
$$
-n_-\le r\le t_3-2,\qquad Y'=Y+1-r .
$$
This includes **negative and zero shifts**. Each destination sign and multiplicity in [partners.csv](data/partners.csv) uses these physical charges. A second enumeration matches the compact top of every diagram and every length directly by the four conserved weights and the adjacent left spin. The test retains every source copy outside the stable space even when it is already a translate. Distinct shifts have distinct bare degrees. Restriction to diagonal jets respects the Taylor decomposition and the compact highest components.

| Group | Extra source positions | Candidate shifts | Nonempty sign-matched targets | Targets with Cartan kernel |
|---|---:|---:|---:|---:|
| $SU(3)$ | 19 | 61 | 23 | 0 |
| $SU(4)$ | 1 | 3 | 1 | 0 |

For $SU(4)$ the only extra position is $(4,2,2,2,2)$ at $Y=9,C=-1$. Its shifts $-2,-1,0$ give dimensions $0,10,0$. At $(5,3,3,2),Y=11$ [s4.py](s4.py) constructs all five representations of the Weyl group from permutations, the action on pair partitions and sign. Their character inner products give the identity. Every admitted tensor edge by the reflection representation has multiplicity one. A nonzero column of the Reynolds sum on the intertwiner space supplies its inclusion. The program checks each intertwining identity and solves the exchanges over the rationals before reduction. The independent cycle traces give the cochain counts.

Use all scalar invariant columns by the [multisymmetric trace calculation](../su_windows_20261220/PROOF.md#terminal-scalar-quotient). Translate and multiply in [s4.cpp](s4.cpp). The difference $d-Y$ never decreases, so only differences through two are needed. At the target the two quartic columns on $(3,3,2,1),Y=7$ and the cubic on $(3,3,2,2),Y=8$ give the successive [ranks](data/four-columns.txt)
$$
0\longrightarrow5\longrightarrow9\longrightarrow10 .
$$
The Cartan minor attains the full dimension ten. In three colours the [Cartan columns](data/su3-33-cartan.jsonl.gz) give all 23 equalities. The first image would therefore have to vanish. This proves perturbative survival in both windows.

## Charge one

Apply the [microscopic chiral insertion](../instanton_current_20261220/INSERTION.md) on these entire spaces. Its local subtraction, displaced cutoff, lifted modes, action and measure variations, size faces and current contact calculation use the same chiral variation of the action in each simple theory. For four colours all adjoint contractions and the orientation integral use $SU(4)$. The cancellation precedes the integration over those variables. The two group-dependent requirements in the local current step are the absence of a decoupled singlet and uniqueness of the stress tensor multiplet. Both hold for the simple interacting factors under the stated physical inputs.

In the notation of the [evaluated insertion](../instanton_current_20261220/INSERTION.md#evaluating-the-sum), let $M=GQ$ now denote the current correlator, $U$ the bulk form variation, $B$ the bra variation, $A$ the ket connection and $c$ the remaining current coefficient. Then
$$
\begin{aligned}
\partial_\tau M&=BM+MA_{\rm in}+UQ+cM,\\
\partial_\tau G&=BG+GA_{\rm out}+U,\\
\partial_\tau Q&=QA_{\rm in}-A_{\rm out}Q+cQ .
\end{aligned}
$$
Here $\tau=\theta/(2\pi)+4\pi i/g_{\rm YM}^2$. On perturbative cohomology the coefficient of $e^{2\pi i\tau}$ with anti-instanton order zero induces $d$ in the [transfer equation](../instanton_current_20261220/README.md#the-charge-one-equation). In particular the transferred insertion includes the inverse-form subtraction $(G^{(0)})^{-1}(M^{(1)}-G^{(1)}Q^{(0)})$. Terms containing $Q^{(0)}$ on either end vanish after transfer. In the regular perturbative frame,
$$
(2\pi i+\partial_\tau)d=d A_{\rm in}^{(0)}-A_{\rm out}^{(0)}d+c^{(0)}d .
$$
The perturbative connection and current coefficient start at power at least two of $g_{\rm YM}$. The coefficient derivative raises the power by two as well. At the lowest putative Laurent power with log polynomial $P$, $2\pi iP=0$. Hence the entire charge-one matrix is zero, including off-diagonal mixing. Its radial adjoint is zero in the conjugate sector.

[physical.py](physical.py) reconstructs every native summand, multiplies the magnetic counts by both compact Weyl denominators and inverts by Gelfand–Tsetlin branching. The [three-colour](data/physical-su3.csv.gz) and [four-colour](data/physical-su4.csv.gz) files give each nonempty harmonic space, both neighbouring dimensions, ranks, kernels and cokernels. The last field lists $[n_+,n_-,\theta_1,\theta_2,\theta_3,Y,\dim]$ for all participating native summands. A missing space has dimension zero. Each adjacent rectangle of the given shape has every entry zero in the prescribed bases.

| Group | Magnetic spaces | Adjacent pairs | Matrix entries | Compact highest spaces | Adjacent pairs | Matrix entries |
|---|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 53047 | 33231 | 810833837582 | 5873 | 3663 | 542925833 |
| $SU(4)$ | 25624 | 14645 | 98029276893 | 3302 | 1982 | 94013932 |

These are two descriptions of the same maps. Compact highest multiplicities retain centralizer descendants. No quotient by descendants is used to reduce the matrix domain.
