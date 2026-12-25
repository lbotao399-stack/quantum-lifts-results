# Clearing the inverse restriction at finite level

[All-rank result](README.md) · [Checks](REVIEW.md)

Keep the scalar ring $A$ and the first-flavour grading of the [rank calculation](README.md). Choose an unordered pair of roots and leave the rest unordered. For ordered eigenvalues $\lambda_1,\ldots,\lambda_N$ of sum zero let
$$
 B=\mathbb Q[\lambda_1,\ldots,\lambda_N]^{S_2\times S_{N-2}}/
 (\lambda_1+\cdots+\lambda_N),\qquad
 R=\prod_{\substack{i=1,2\\\mathrm{selected\ roots}}}
   \prod_{\substack{3\le j\le N\\\mathrm{remaining\ roots}}}(\lambda_i-\lambda_j).
$$
Thus $R$ is the resultant of the two characteristic factors. The scalar ring $B$ is finite free over $A$ by the same coinvariant argument as for $B'$ in the main proof. It is polynomial in the two sets of elementary symmetric functions after eliminating one degree-one generator. The cross differences are distinct linear primes in the ordered ring and form a single orbit up to sign under the block permutations. Thus $R$ is prime in $B$.

## Cochains on a slice

Write $G$ for the three- or higher-colour relative invariant complex and $G_B=G\otimes_A B$. Use $L$ for the relative complex retaining **both full blocks**, of sizes two and $N-2$, subject to tracelessness. Its scalar ring is $B$. Between them put the slice complex $S$ with $\Phi$ block diagonal, all other letters unrestricted, and invariants under the block group. Both classical maps
$$
 G_B\longrightarrow S\longrightarrow L
$$
are substitution of polynomials. On the first map identify the factor variables with the two block characteristic polynomials. On the second map discard the off-block letters. The split on relative polynomials is computed with the constant ghost deleted. It squares to zero also on the slice, since the Lie algebra of positive Taylor terms is closed under brackets and $Q_0\Phi=0$.

After inverting $R$, the first map is a cochain isomorphism by splitting $\Phi$ and using frames of its two projectors. It is injective already over $B$. In fact $G_B$ is free in each fixed set of residual charges and cochain degree. Here are details used also to control poles.

The scalar invariants of degrees two through $N$ have common zero fibre the nilpotent cone of traceless matrices. A regular nilpotent has centralizer dimension $N-1$ in $\mathfrak{sl}_N$, and degenerations to all Jordan types are obtained by setting selected superdiagonal entries to zero. Thus the fibre has the expected codimension and these invariants form a regular sequence in the polynomial ring. All characteristic fibres are reduced with a dense regular orbit. Each has finitely many Jordan types, with one block per eigenvalue in the regular type, and the other types obtained by the same degeneration within each eigenvalue. The equations give a complete intersection and the trace-power differentials are independent at a regular matrix, since its minimal polynomial has degree $N$. This gives generic reducedness and excludes embedded components. Exactness of reductive invariants on the scalar ring tensored with the finite space of other slots gives the regular sequence on cochains. Finite generation follows by the trace argument of the main proof. Lifting a homogeneous basis modulo the sequence and comparing Hilbert series gives freeness. In particular specialization to a characteristic fibre is computed by invariant covariants on that fibre. All these statements persist on scalar extension to $B$ and to its residue fields.

## A uniform pole bound

Let $h=Y-\theta_1$ and let the two dotted orders be $u,u$. Let $P$ be the sum of the last four charges. For every slice cochain in this degree,
$$
 R^{\lfloor(P+h+2+2u)/2\rfloor} S^h\ \subseteq\ G_B^h
$$
under the first injection. The exponent concerns the slice as cochains, with no cohomology assumption.

To prove it, take the inverse after inverting $R$. Its only possible pole over $B$ lies at $(R)$. Pass to ordered roots near a generic point where just one selected root $\lambda_i$ coincides with one complementary root $\lambda_j$. The extension has local parameter $\lambda_i-\lambda_j$ since the roots inside either block are distinct. On the diagonal scalar, a slice cochain is a polynomial in the other letters of total torus weight zero. Evaluate its rational extension on
$$
 \operatorname{diag}(\lambda_1,\ldots,\lambda_N)+E_{ij}.
$$
Off the crossing this uses conjugation by $1+E_{ij}/(\lambda_j-\lambda_i)$ or its inverse on the other letters. Each power of the inverse difference applies the corresponding power of the root derivation divided by its factorial. For the diagonal torus with exponents $1,-1$ in positions $i,j$ that derivation changes weight by two, up to sign. Thus the pole order is bounded by half the maximum weight of the other letters.

For a letter of residual cost $c$ the maximum weight is two, so a positive excess of weight over $c$ requires $c=1$. At most $h$ of these slots lack index one and at most $2u$ are dotted first scalars. The other two types $x_{12},x_{13}$ are odd. In each there is only **one** weight-two component, so their combined excess is at most two, independent of rank. This proves the weight bound $P+h+2+2u$.

If a higher pole in a free coefficient remained, clear its minimal power of $R$. The resulting element would be nonzero modulo $R$ over the generic residue field. It must be detected on the indicated matrix with arbitrary remaining letters since that matrix is regular also at the crossing, with a single double Jordan block. The weight estimate gives zero there after this excessive clearing, a contradiction. This proves the stated inclusion on the whole affine base.

## A polynomial annihilator on the second map

Filter $S$ by the number $n$ of letters other than $\Phi$. In the kernel of $S\to L$ every term has at least one off-block letter. The preserving split pairs the two versions of each off-block letter, with and without the first index, by the commutator between the two diagonal blocks. Its determinant on each off-block direction is $R$ up to sign. The inverse multiplied by $R$ is its polynomial adjugate with that sign. Include the exterior sign of the original pairing, extend in the reverse direction by odd derivation, and divide by the count of off-block slots. The preserving split anticommutes with this homotopy to multiplication by $R$ on the kernel. This calculation is equivariant and the missing ghost and scalar are omitted as a pair. Neutral slots give zero in the anticommutator.

If a closed kernel element starts at $n=n_0$, multiply by $R$ and subtract the full differential of the homotopy on its lowest part. The result is closed and begins at least at $n_0+1$. Since $n\le P$, the kernel class is killed by $R^{P-n_0+1}$. This counts actual filtration steps, separately from the pole bound for returning from $S$ to $G_B$.

For the source $(10,8,8;0,0)_{13}$ with arbitrary added first scalars take the block cycle $v=((w_2)^1)^2O_1$ on the chosen pair. Use its ordinary extension to $S$ which ignores the off-block entries. The preserving split commutes with this extension since the bracket with a block-diagonal scalar preserves the blocks. The **difference** between the full differential on this extension and the neutral extension of the block differential consists entirely of splits producing two off-block letters. Each such split increases $n$ by one, since $\Phi$ is block diagonal. As every monomial of $v$ has $n\ge8$, the defect starts at $n\ge9$.

* Here $P=16$. Multiplication by $R^{16-9+1}=R^8$ and the preceding subtraction lift $R^8 v$ to a closed cochain in $S$. The pole bound at $h=3,u=0$ is ten. Hence $R^{18}[v]$ lifts from $L$ to a class $\alpha$ in $H(G_B)$.
* The first differential of $\alpha$ restricts to zero in $H(L)$ by [the block calculation](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md). This uses $H(G_B)=H(G)\otimes_A B$ and $d_1\otimes1$ on that module. The restriction is $B$-linear and commutes with $d_1$ by naturality on $G$ and the scalar product law on $L$. In the first image take a representing cocycle, pass to $S$ and subtract a differential extending any block primitive. Now the closed kernel element has $n\ge7$ by the two flavour charges seven. The kernel exponent is at most $16-7+1=10$. A resulting primitive on $S$ has $h=3,u=1$, so its pole bound is eleven. Therefore $R^{21}d_1\alpha=0$ in $H(G_B)$.

Thus $\beta=R^{21}\alpha$ is a first-page survivor in $E_2(G)\otimes_A B$ whose restriction in $E_2(L)$ is $R^{39}[v]$. All steps are homogeneous. The inverse commutator lowers first degree by one and inserts one first index. After clearing its denominator the net scalar degree gained is precisely $\deg R$. There are no incoming positive orders on these undotted sources.

## Forgetting the selected pair

For a polynomial $f\in B_0$ use its expression in the complementary elementary symmetric functions as a lift to $B$. Apply the $A$-linear trace of the finite free algebra $B$ on the second tensor factor:
$$
 U_f=(1\otimes\operatorname{Tr}_{B/A})(R f\,\beta)\in E_2(G).
$$
This trace sums over all unordered choices of the selected pair. The equality holds at distinct roots by separability and hence polynomially everywhere. We compute the coefficient of $d_2[v]$ after retaining the first two colours and the remaining eigenlines as in the [definition of $\psi$](README.md#retaining-one-pair). For this coefficient scalar polynomials are evaluated at $\lambda_1=\lambda_2=t$ since $s\,d_2[v]=0$.

To justify the evaluation term by term, write $\beta$ as a finite sum of tensors of original first-page survivors with elements of $B$. Apply $d_2$ on the original factor, then the coefficient map $\psi$. The trace acts on the second factor, and its evaluation is the sum of polynomial evaluations over all pair choices. Now separate three cases.

1. For the chosen pair $\{1,2\}$ the coefficient is $R^{40}f$ evaluated at $s=0$ by the construction of $\beta$.
2. For a pair meeting it in exactly one index, the extra $R$ in the trace contains the vanishing difference. This removes every such term **without** dividing by it.
3. For a disjoint pair use the equality for $\beta$ with that pair selected, retaining its complementary block. Restrict further to the first two colours and the remaining individual lines, including the two lines of the selected disjoint pair. This is a further centralizer. The chosen $v$ has zero Cartan restriction by its odd traceless length. Naturality therefore gives zero also on the second image. On the original factors the composed leading map is the same ordinary substitution. The coefficients from $B$ are symmetric in the complement, in particular in the first two roots. They act on the detected image by setting $s=0$. Hence this entire disjoint-pair contribution is zero.

It follows that
$$
 \psi(d_2 U_f)=
 \left(\prod_{\substack{3\le j\le N\\\mathrm{complement}}}
 (t-\lambda_j)^{80}\right) f .
$$
The factors are nonzero polynomials. A homogeneous $f$ of degree $d$ gives $k=80(N-2)+d$. All divisions were removed before taking the scalar trace. Neither a background expectation value nor a localized equation is part of the resulting class.
