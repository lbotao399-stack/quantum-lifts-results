# Projection of the degree-six scalar

Use the [classical differential and divided letters](../n4_d2_20261219/WARD.md). At flavour-first weight $(2,2,2;0,0)$ and length $Y=6$ the energy is six, both spins are zero and the physical level is $j=12$. Every letter is a scalar. The flavour determinant transforms by the square of the determinant character of $GL_3$. It is an $SL_3$ singlet.

## All boundaries

The defining matrices for $SU(N),SO(2n+1),Sp(n)$ are traceless. Invariant contractions of the six matrices are products of traces. For the unitary group, two opposite volume tensors reduce to permutations. For the symplectic and orthogonal groups, pairing fundamental indices joins a path with a possible transpose. Transpose with respect to the defining form acts by minus one on the algebra. For odd orthogonal dimension the twelve slots require an even number of volume tensors, which again reduce to pairings.

At length five there is one double-flavour letter. Its $Q_0$ image is a commutator of two scalar letters, with the order fixed by their two flavours. Conversely a commutator inside a trace is such an image. The remaining four scalars have zero image. Thus adjacent interchanges inside an individual trace generate the entire subspace to be removed. Projection to invariant colour and flavour singlets commutes with this quotient.

The two alternating flavour tensors each use three slots. Modulo commutators, any trace containing two slots of the same alternating tensor vanishes after alternation. Each surviving trace must therefore have length two with one slot of each kind. The only remaining contraction is $\det T$. Restrict to three linearly independent Cartan elements with nondegenerate Gram matrix. This functional kills all boundaries and is nonzero on $\det T$ at every rank in the table. This proves the one-dimensional quotient directly. It is also the degree-six case of [the commuting-scheme calculation](../../notes/Gram_determinants_commuting_schemes.tex).

## A five-dimensional calculation before quotienting

Use the defining trace for $B$ in this computation. The result in the [table](README.md) is invariant under rescaling it. For clarity the following digits label slots in the file. Give slots $1,2,3$ the three scalars in an order $\sigma$ and slots $4,5,6$ the scalars in an independent order $\pi$. A group of digits denotes one trace in the indicated order. Apply

$$
\frac1{3!}
\sum_{\substack{\sigma,\pi\in S_3\\\text{flavour permutations}}}
\operatorname{sgn}(\sigma)\operatorname{sgn}(\pi)
$$

to the trace expression. This expansion makes the first word exactly $\det T$, fixing the factor for the whole list.

| Position | Traces | Image after imposing commutativity |
|---:|---|---|
| 1 | `14.25.36` | $\det T$ |
| 2 | `1245.36` | $0$ |
| 3 | `123.456` | $0$ |
| 4 | `123456` | $0$ |
| 5 | `124356` | $0$ |

[radial.py](radial.py) takes the $6!$ slot permutations for each cycle type $(2,2,2),(4,2),(3,3),(6)$. Alternating, ordering trace factors, applying cyclicity and, in types $B,C$, applying signed reversal, gives five spanning columns by rational elimination. These linear reductions are formal. The Gram determinants below establish independence in the actual colour spaces. Consequently positions two through five span all boundaries. The [expanded polynomials](results.json) use digits $1,2,3$ for the actual scalar flavours.

## Wick calculation

With the common propagator removed, the colour projector in the matrix trace metric acts on a defining matrix $X$. Write $J$ for the standard symplectic form in paired coordinates, $J^2=-1$, and $X^{\mathsf T}$ for the ordinary matrix transpose. The three projections are

$$
\begin{aligned}
SU(N)&:\quad X-\frac{\operatorname{Tr}X}{N}\,1,\\
SO(2n+1)&:\quad \frac{X-X^{\mathsf T}}2,\\
Sp(n)&:\quad \frac{X+JX^{\mathsf T}J}2.
\end{aligned}
$$

Reverse every trace at the adjoint insertion. There are $2^3$ Wick bijections and $2^6$ terms from the projections per pair of monomials. A closed colour path contributes its defining dimension. A symplectic path with an odd number of $J$ insertions vanishes. With $2k$ such insertions it has the further factor $(-1)^k$, with one additional minus sign for each reversal of the form. This counts every colour sum in `wires`. The check for raw position one, with $D$ the dimension of the gauge algebra, is

$$
\|\det T\|_{\rm raw}^2=24D(D-1)(D-2),\qquad
\|T_{11}\|_0^2=2D.
$$

These formulas omit the same scalar covariance for each contraction. In the [rank-three coordinate convention](../so7_sp3_protected_pairings/README.md#native-contractions) that covariance is two, so the quadratic coefficient there is $2^2(2\cdot21)=168$.

Write $G$ for the resulting five-by-five Gram matrix, and $G_{\partial}$ for positions two through five. For $SO(7)$, for example,

$$
4G=
\begin{pmatrix}
766080&-95760&-15120&-15120&-2520\\
-95760&44100&18900&11340&-4410\\
-15120&18900&226800&45360&-1890\\
-15120&11340&45360&15120&1890\\
-2520&-4410&-1890&1890&11025
\end{pmatrix}.
$$

Orthogonality to the last four positions fixes the following representatives in the order above.

| Group | Harmonic coefficient row |
|---|---|
| $SO(7)$ | $(1,111/40,11/40,-17/8,7/4)$ |
| $Sp(3)$ | $(1,201/118,1/59,16/59,152/59)$ |
| $SU(4)$ | $(1,45/26,1/13,-4/13,16/13)$ |

For arbitrary rank the first determinant in each family is

$$
\begin{aligned}
\det G_{SO(2n+1)}
&=\tfrac{27}2 n^5(n-2)(n-1)^4(n+1)^2(2n-3)^2
(2n-1)^5(2n+1)^6(2n+3)^4(2n+5),\\
\det G_{Sp(n)}
&=864n^6(n-2)(n-1)^4(n+1)^5(n+2)^2(2n-1)^2
(2n+1)^5(2n+3)^4(2n+5),\\
\det G_{SU(N)}
&=6912N^6(N-3)^2(N-2)^4(N-1)^6(N+1)^6(N+2)^4(N+3)^2 .
\end{aligned}
$$

The [symbolic matrices](results.json) include both determinants, the harmonic coefficient column and all their specialisations at the first ranks. `A` uses $n=N$ as the file variable. The check expands each determinant about the first rank and verifies nonnegative coefficients and a positive constant term. The desired ratio follows by eliminating the boundary block,

$$
\frac{\|[\det T]\|_0^2}{\|T_{11}\|_0^6}
=
\frac{G_{11}-G_{1,\partial}G_{\partial}^{-1}G_{\partial,1}}{(2D)^3}
=\frac{\det G}{(2D)^3\det G_{\partial}} .
$$

The comparison at rank three is therefore sensitive to a projection that would disappear if one kept only the common value $D=21$.
