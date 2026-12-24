# Extension in rank

[Examples and interpretation](README.md) · [How quantum corrections can change the quotient](CHANGE.md) · [One rank step](ONE_STEP.md) · [Universal trace families](TRACE.md) · [Arbitrary orders](BLOCKS.md) · [Other theories](GAUGING.md)

## The criterion

Take the [ordered relative complex](../n4_d2_20261219/WARD.md) with its [marked multiplication](../centralizer_20261222/CHAIN.md#marked-multiplication). Keep the inherited invariant forms, all jet orders, all finite-colour identities and the complete incoming and outgoing spaces. Use the relative loop parameter $\hbar$ over characteristic zero. Write $H$ for cohomology of $\mathbf Q=Q_0+\hbar Q_1+\hbar^2 Q_2+\cdots$ over power series and $H_{\rm fr}$ for $H$ modulo classes annihilated by a power of $\hbar$. The generic fibre allows Laurent series. The subscript on a complex or cohomology group specifies the gauge group.

Fix the physical charges including the level $j=2(E+J_L)$, where $E$ is the radial energy and $J_L$ the left spin component. Along each of
$$
SU(N),\qquad SO(2r+1),\qquad Sp(r)=USp(2r)
$$
use the following map to the preceding rank. Separate a colour line or a pair of opposite colour lines with a semisimple expectation value of one scalar. Take the [corrected centralizer restriction](../centralizer_20261222/RANK.md) and set all jets of the new free abelian factor to zero. Use rank here as the position in the indicated family. In $SU(N)$ the step is $N\to N-1$.

**A nonzero generic class is monotone exactly when it extends at the same charges to arbitrarily large rank.** Extension means belonging to the image of the successive restriction maps. One can equivalently require a compatible family. The fortuitous space is the quotient by this image. In these families the image is exactly the [proposed product span](../quantum_ring_strict_audit_20261204/QUANTUM_FORTUITY_PROPOSAL.md) for the prescribed completed trace multiplets. The proof also identifies the integral image, before adjoining negative powers of $\hbar$.

## Constructing the cover

Write $T_t$ for translation by the scalar background of strength $t$, $R_t$ for the chain map in fluctuations, and $\mathcal R$ for the constant term $[t^0]R_tT_t$ followed by free-factor evaluation. The [homotopy in two independent scalar directions](../centralizer_20261222/RANK.md#two-independent-scalar-directions) gives the induced multiplicative map on regular cohomology. Evaluation of the free factor is a chain map and multiplicative since every interacting kernel uses connected colour brackets. At order $n$ the length changes by $-n$, each of the three flavour counts decreases by $n$, and each dotted count increases by $n$. Thus the map preserves physical charges. At order zero it is ordinary block restriction. On each polarized defining trace with simultaneous translations it is ordinary restriction even in cohomology at all orders. In particular it carries the marked product into the same recipe in the smaller theory. The ordinary cochain restriction alone has the [nonzero second-order defect](../centralizer_20261222/TWO.md).

At order zero this map of invariant cochains is surjective. For $SU(N)$ lift any product of cyclic traces of traceless adjoint letters by writing the same product in the larger matrices. The first fundamental theorem gives spanning, since paired volume tensors reduce to permutations. For the signed families use matchings of defining endpoints. An odd orthogonal volume tensor cannot occur alone on an even number of endpoints. The same lift works for every matching after projection to adjoints. Projecting tensor slots to the required graded symmetries preserves surjectivity in characteristic zero. At a fixed charge lift a cochain successively in powers of $\hbar$, or invert a full row minor with nonzero constant term.

For letter number $Y$ and Taylor degree $d$, every nonconstant letter uses at least one Taylor slot, so $Y\le d\le\lfloor j/2\rfloor$. At $N$ or $r$ at least $\lfloor j/2\rfloor$ the invariant spaces have stabilized. For $SU(N)$ permutations on $Y$ tensor factors are independent at $N\ge Y$. Projecting each factor to traceless matrices removes the singleton traces. For the other families, pairings on $2Y$ endpoints are independent for $r\ge Y$, as one sees by assigning a separate dual pair to each edge. The adjoint projections, exchanges of letters and jet symmetries on these pairings are independent of the rank. Thus at successive stable ranks the leading surjection is square. Its regular inverse is a chain map. This argument includes the two neighbours under $\mathbf Q$ since the level is conserved.

Take the inverse limit at each charge, then the direct sum over charges. Projection to finite rank is surjective on cochains and its kernels are nested with zero intersection. Strict inclusion across a step holds on the whole graded sum. The determinant on $N+1$ colours vanishes on $N$ colours, while for a signed step the coefficient of degree $2r+2$ in the next characteristic polynomial $\det(1+u x_1)$ vanishes at rank $r$. Here $x_1$ is the first scalar and $u$ a polynomial variable. These scalar polynomials have no positive correction to restriction. This gives strictness in [Chang–Lin, Definitions 1–2](https://arxiv.org/abs/2402.10129) for the formal relative complexes. On a single charge the kernels eventually coincide with zero. The claim does not provide a covering of the full interacting Hilbert spaces.

## Why this gives protected products

The inverse limit at a fixed charge is isomorphic as a complex to any term in the stable range. The stable classical cohomology is the graded symmetric algebra of translated polarized traces, by the [cyclic calculation](../su_windows_20261220/PROOF.md#rational-ranks-and-stable-columns) and its [reflection projection](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations). Retain lengths at least two in the unitary family and even lengths in the two signed families. Every basis element has a closed marked lift. The scalar trace and its simultaneous translations give the single inputs, and the marked chain identity closes their products.

Subtract a linear combination of these lifts and a full boundary from a regular cycle to remove its constant term. Divide by $\hbar$ and iterate. If $\mathbf Q K$ is divisible by $\hbar$, the leading term of $K$ is closed. Subtract a lift and a full boundary from $K$ to make $K$ divisible as well. This proves freeness and independence of the lifted basis in the stable range. Restriction of that basis gives *all* finite marked products. Higher traces can be eliminated by the scalar characteristic identities, polarization and simultaneous translation, as in the [regular product proof](../su_quantum_20261221/SATURATION.md#the-two-complexes).

Consequently, writing $M$ for the regular marked image in the finite $H_{\rm fr}$, one has
$$
\begin{aligned}
M
&=\operatorname{im}\big(H_{\rm stable}\longrightarrow H_{\rm fr}\big),\\
\operatorname{sat} M
&=\{x\in H_{\rm fr}:\ \hbar^k x\in M\text{ for some }k\ge0\}\\
&=H_{\rm fr}\cap \operatorname{im}\big(H_{\rm stable}[\hbar^{-1}]
                       \longrightarrow H_{\rm fr}[\hbar^{-1}]\big).
\end{aligned}
$$
In the first line stable means any sufficiently large **finite** rank with the corrected maps. No interchange of cohomology with an infinite derived limit is needed. Every stable lift extends uniquely further up the stable tail. A generic family on the tail has a single denominator bound since every tail map has a regular inverse.

For a specified regular $x$ with nonzero reduction, the least $k$ above is the least pole order of an ancestor. Indeed multiplying an ancestor by $\hbar^k$ clears that pole. Conversely divide a regular ancestor of $\hbar^k x$ by $\hbar^k$. If no $k$ works, the class has a nonzero fortuitous coset. Finiteness of $k$ is intrinsic on the generic fibre for this family. Its value uses the cusp and regular lattices. The quotient admits no preferred complement until a positive metric is supplied.

Any other system of filtered chain maps with the same leading restrictions and the same induced action on marked generators and their products gives the same stable image, since the proof uses only that action in the stable range. The adjacent images can require separate calculations.
