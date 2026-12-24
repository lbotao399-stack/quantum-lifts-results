# A polynomial comparison at a root subsystem

[Results](README.md) · [Transfer back to the origin](TRANSFER.md) · [Two simultaneous collisions](TWO_STRATA.md)

Use a complex simple algebra $\mathfrak g$ with Cartan $\mathfrak h$, positive roots $\Phi^+$ and Weyl group $W$. Write $x_1$ for the first scalar. In this file $\Phi^+$ is a root set, not a scalar. Fix the other two flavours and both dotted orders, of total cost $P$. At most $P$ letters are different from $x_1$. Use first charge as the grading over the scalar invariant ring $A=\mathbb C[\mathfrak h]^W$ and $h=Y-\theta_1$ as the classical cochain degree. The following proof uses Chevalley restriction and the classical Kostant theorems on the adjoint quotient, in characteristic zero. The descended ranks also hold over any defining field of characteristic zero.

## Ordinary polynomials

Let $\mathfrak l$ be a Levi subalgebra obtained as the centralizer of a semisimple scalar. Choose positives so it is standard. Write $W_L$ for its Weyl group and
$$
 B=\mathbb C[\mathfrak h]^{W_L},\qquad
 R=\prod_{\substack{\beta\in\Phi^+\setminus\Phi_L^+\\\mathrm{positive\ complementary\ roots}}}\beta .
$$
The positive complementary spaces are permuted by $W_L$ at the root level. Thus $R\in B$. The scalar extension $A\to B$ is finite free by the coinvariant decomposition for reflection groups and homogeneous lifting for a graded direct summand. The centralizer may have a free centre.

Let $G$ and $L$ denote the relative invariant complexes, and $S$ the complex where only $x_1$ is restricted to $\mathfrak l$, the other letters still varying in $\mathfrak g$, with Levi invariance. All substitutions below are for the classical split. Since $Q_0 x_1=0$ the substitutions give
$$
 G\otimes_A B\ \longrightarrow\ S\ \longrightarrow\ L .
$$
Each term is finite free over $B$. Indeed the space of other letters is a finite representation, and harmonic separation of the polynomial ring on the adjoint representation gives freeness of the covariants. Equivalently one uses the regular sequence of basic invariants, exactness of reductive invariants and finite generation. We also use that each characteristic fibre is reduced with a dense regular orbit. These standard adjoint-quotient results can be found in B. Kostant, [Lie group representations on polynomial rings](https://doi.org/10.2307/2373130), American Journal of Mathematics 85 (1963), 327–404. For the reductive Levi the centre is a polynomial factor. In particular evaluating on any regular matrix of the fibre detects its covariants, with arbitrary other letters. This last assertion applies to exterior coefficients separately.

## Denominators of the first map

The first map is injective and is an isomorphism after inverting $R$. We give the argument also for its pole bound, without assuming diagonalizability at a repeated root.

Over a generic ordered Cartan element the covariants on either side are determined by their values in the zero-weight subspace of the remaining letter representation. The orbit has stabilizer the Cartan torus, and a torus-fixed value extends to a regular equivariant function on this orbit. After passing from the generic scalar field to the ordered field the two spaces are thus identical. This proves the generic isomorphism and freeness gives injectivity.

Express the inverse of a slice covariant in a free basis on the left. A pole over a prime of height one would be detected on a regular point of the corresponding characteristic fibre. Indeed, clearing just the minimal pole power leaves a nonzero coefficient vector in that residue field. This remains nonzero on field extension, and evaluation on the dense regular orbit is injective. One may therefore work over ordered roots at a generic point above the prime, using orders of vanishing there. Away from root hyperplanes the diagonal element suffices. At a generic point of the hyperplane for $\beta$ use instead
$$
 x_1=H+E_\beta,\qquad H\in\mathfrak h,
$$
where $E_\beta$ is any nonzero root vector. At the crossing this is regular, with principal nilpotent part in the single root factor. If $\beta$ belongs to the Levi the matrix already lies in the slice and the value has no pole. This also treats ramification on the ordered cover. For a complementary root, the extension from $B$ to ordered roots is unramified at this generic hyperplane since the reflection is outside $W_L$. The local parameter is $\beta(H)$ and $R$ has order one.

Before the crossing, conjugation of $H$ by $\exp(-E_\beta/\beta(H))$ gives $H+E_\beta$. The remaining slots transform by the corresponding exponential action on their covariant value. The coefficient of an inverse power $j$ uses the root action $j$ times on a weight-zero vector. Each step increases the coroot weight by two. Thus if $w$ bounds the largest coroot weight in the remaining letter space, multiplying by $R^{\lfloor w/2\rfloor}$ removes the pole. Applying the argument at every height-one prime suffices, since $B$ is polynomial and the source is free. This proves the claim and the cochain inclusion
$$
 R^{\lfloor w/2\rfloor}S^h\ \subseteq\ (G\otimes_A B)^h .
$$

## The second map

Filter by the number $n$ of non-first letters. Here a non-first letter means every jet except the undifferentiated $x_1$. The part of the split preserving $n$ pairs the two jets differing by insertion of the first index, using the scalar adjoint action up to the exterior sign. The omitted constant ghost and the scalar form the omitted pair. The positive and negative complementary spaces are Levi modules. On the positive space the determinant of the scalar action is $R$ by evaluation on the Cartan, and on the negative it is $R$ up to a sign. Use their signed adjugates in the reverse direction of the split, include the exterior sign and extend by odd derivation. The anticommutator with the preserving part is $R$ times the number of complementary slots. The operation preserves Levi invariance. Divide by this positive count on the kernel of $S\to L$.

For a closed kernel element starting at $n=n_0$, multiply by $R$ and subtract the full differential of the resulting homotopy on the lowest part. The closed remainder starts at $n_0+1$ or later. Hence $R^{P-n_0+1}$ kills the kernel cohomology in this filtration range. The map to $L$ is onto on cochains by extension constant along the complement. Consequently ordinary restriction is a classical quasi-isomorphism after the scalar extension and inversion of $R$. The argument retains differentiated ghosts and all homogeneous correction directions.

## Page maps and fibres

The [filtered chain map](../centralizer_20261222/RANK.md) has ordinary restriction at order zero. On $E_1$ and $E_2$ the induced operations commute with scalar multiplication, in the sense of linearity over $A$ or $B$ in the respective theories. Indeed scalar invariant polynomials have closed representatives by slot count, and their marked chain product has ordinary leading term. The classical comparison therefore identifies the first differential after the flat base change, then the second page and the second differential. No nonpolynomial scalar coefficient has to be inserted into a bare fan.

For later use take a Cartan element $H$ with centralizer precisely $\mathfrak l$. The completed local rings of $\mathfrak h/W$ at its orbit and of $\mathfrak h/W_L$ at its $W_L$ orbit are identical. This follows by splitting the completion of the finite ordered cover into points of the orbit and taking stabilizer invariants. The stabilizer is $W_L$. Here $R(H)\ne0$, so the preceding comparison applies on this whole completed base. For a generic point of a collision stratum the same argument works after extension of its residue field to label the orbit. Equivalently localize $B$ at the prime of the selected lift, where $R$ is a unit. The extension is étale there, so a finite-length module retains its length. These statements concern the scalar base of the page modules and use only flat base changes.
