# $Q_2$ on the free radial representative of the $G_2$ singlet

At $j=36$ take the length-thirteen class at dotted-first weight $(0,0;6,6,6)$ of the [second differential calculation](../g2_d2_20261219/README.md). Choose $O_0$ in that class by the free Wick conditions $Q_0O_0=Q_0^\dagger O_0=0$. Here $Q_0$ is the classical split, $\dagger$ is its radial adjoint and $Q_1,Q_2$ are the [ordered kernels](../g2_d2_20261219/KERNEL.md). For **every** solution of $Q_0O_1=-Q_1O_0$,

$$
\boxed{
Q_0Q_2O_0=-Q_1^2O_0=-Q_0Q_1O_1\ne0,\qquad
d_2[O_0]=[Q_2O_0+Q_1O_1]\ne0 .
}
$$

The first inequality is new for the harmonic representative. Neither term alone gives a classical cocycle. The last inequality uses the full lower-image quotient of the [original proof](../g2_d2_20261219/RANKS.md). The direct term by itself has no cohomology class.

## Wick projection

Use the [colour and Taylor frames](../g2_d2_20261219/FRAMES.md), with transposed shape $S=(6,6,6)$. A signature lists nonsingle letter sizes. Write $m_k$ for the number of size-$k$ letters. The three signatures have no dots. Their relative Wick factors follow from

$$
\begin{aligned}
\left\|\frac{1}{k!}
\sum_{\substack{\sigma\in S_k\\\mathrm{slot\ permutations}}}
\operatorname{sgn}(\sigma)\,
e_{\sigma(1)}\otimes\cdots\otimes e_{\sigma(k)}
\right\|^2 &= \frac{1}{k!},\\
\|e_1\wedge\cdots\wedge e_k\|_{\rm radial}^2&=(k-1)! .
\end{aligned}
$$

The $e_i$ are distinct orthonormal flavour slots. The first line uses the inclusion splitting the exterior quotient, the second the [physical jet weights](../g2_current_20261220/README.md#physical-pair), with colour evaluated separately. Graded Wick matching on the required permutation eigenspace contributes $m_k!$. The factor multiplying the labelled tensor form is therefore $\prod_{k=1}^3 m_k!\,[k!(k-1)!]^{m_k}$.

| Signature | $(m_1,m_2,m_3)$ | Dimension | Factor |
|---|---|---:|---:|
| `233` | $(10,1,2)$ | 2703 | 2090188800 |
| `2223` | $(9,3,1)$ | 20538 | 209018880 |
| `22222` | $(8,5,0)$ | 21557 | 154828800 |

Distinct signatures are orthogonal. At fixed length the adjoint metric contributes the same overall scale to all three. In the compact realisation the lowering operators transpose to the raising operators in the contravariant frame. Hence each colour edge contributes the highest-vector norm computed by `high`. The common metric on the one flavour determinant line also cancels in the projection.

For adjacent boxes let $d$ be the second content minus the first, with content equal to column minus row. The Taylor coefficient to the exchanged tableau is $1-1/d$, and the reverse coefficient is $1+1/d$. Self-adjointness gives the exchanged norm squared divided by the original one as $(d+1)/(d-1)$. Starting from row order, appending a box to an upper row passes each earlier lower box once. If the upper content exceeds the lower by $d>1$, this inversion contributes $(d-1)/(d+1)$. This is `path` in [gram.py](gram.py).

For a single-letter extension from diagram $s$ to $t$ let $f^s,f^t$ count standard tableaux. In the [prefix coordinates](../g2_d2_20261219/FRAMES.md#the-single-letter-prefix) multiplication uses the projection $D$, whereas separating one labelled slot uses $(f^s/f^t)E$, with $E$ the embedding. Indeed the simultaneous invariant is the identity on tableaux divided by its trace, and the branch has trace $f^s$. Write $G$ for the preceding block Gram including the new colour edge and $g$ for the Taylor norm ratio above. The child Gram $G_t$ hence satisfies

$$
G_t D=g\frac{f^s}{f^t}E^{\mathsf T}G,\qquad
G_t=g\frac{f^s}{f^t}E^{\mathsf T}GE,\qquad DE=1 .
$$

The calculation checks the adjoint equation on each branch, agreement between all removable boxes and nonsingularity. For a nonsingle, sum its alternating embedding coefficients squared against the path norms. Compress the equal-letter projector by its embedding and test the adjoint equation again. These last embeddings already lie in the prescribed statistics subspace. Multiply the prefix and remaining Gram matrices by tensor product and apply the table factors.

Let $x$ be the [specified rational source](../g2_d2_20261219/README.md#classical-matrices-and-the-first-equation). Use the $2183+11558+7690$ pivot columns and the 24 additional `22223` preimages in [the source rank proof](../g2_d2_20261219/ranks.py). Denote their classical images by the columns of $M$, using the same extracted bracket factor. With $G$ now the full relative Wick matrix, [form.py](form.py) and [normal.cpp](normal.cpp) give

$$
\operatorname{rank}_{\mathbf F_{251}}(M^{\mathsf T}GM)
=21437
=\operatorname{rank}_{\mathbf Q} D_{12}(S).
$$

Here $D_Y(S)$ takes length $Y$ to $Y+1$. Take the pivot columns $J$ and rows $I$ of this Gram elimination. The exact representative is

$$
O_0=x-M_J(M_I^{\mathsf T}GM_J)^{-1}M_I^{\mathsf T}Gx .
$$

The minor is a unit over $\mathbb Z_{(251)}$, the rationals with denominator prime to 251. Both column lists span the whole classical image by the rank equality. This proves orthogonality over the rationals. The free metric is positive. The class is one-dimensional since $44798-21437-23360=1$. In reduction [harmonic.py](harmonic.py) tests all $39069$ closure rows and $34070$ transposed rows, including the unselected columns. The relative Gram entries obey

$$
x^{\mathsf T}Gx=118,\qquad
x^{\mathsf T}GO_0=O_0^{\mathsf T}GO_0=134
\quad\text{in }\mathbf F_{251}.
$$

These residues serve to check the projection. The physical energy coefficient uses the [two physical Gram quotients](../g2_current_20261220/README.md#physical-pair).

## A component of the direct term

Keep nine scalar singles, one undotted three-flavour curvature and two pure dotted letters of degrees $(2,0)$ and $(0,2)$. Apply $Q_0$ and retain the first dotted letter and two singles of degree $(0,1)$. Each output of $Q_2$ on the undotted input carries two dots from the squared dotted determinant. Thus the only possible split into this component is the second dotted square. There can be no surplus flavour on either output. Its bracket-transpose factor $\mu B$ has rank 14, since the adjoint is simple and the bracket is onto. The two equal odd singles take the antisymmetric colour component, exactly the image of $B$.

Exactly six flavour slots must be active, with one spectator curvature. This excludes `22222`. Denote the remaining nine-scalar shape by $(3,3,3)$, forced by the determinant and the spectator curvature. The two possible paths, writing successive shapes by their row lengths, are

| Input | Active sizes | Taylor path, ending with the spectator |
|---|---|---|
| `2223` | $2,2,2$ | $333\to443\to544\to555\to666$ |
| `233` | $1,2,3$ | $333\to433\to444\to555\to666$ |

On the first path projection onto the two vertical triples through $444$ gives $-1,1,1,-1,-1,1$ in lexicographic permutation order. These are the literal six-slot averages in [actual.py](actual.py). The fermion exchange contributes the same alternating pattern up to common sign. The three active colours are symmetric. The nonzero coefficient of the ordered operation follows from the [three-pair calculation](../g2_d2_20261219/KERNEL.md#two-interactions), with the even curvature untouched. In particular the two extreme dotted weights are both $4$ and exchange of the two odd outputs subtracts their swapped colour order.

On the second path a chosen single is separated with the common ratio $42/210$. Either choice of active curvature gives the same tensor after exchange. There is one Taylor path in the displayed order. All Taylor contractions, selection factors and integrals for each ordered fan are scalars independent of the nine-scalar colour multiplicity.

For input colours $X,Y,L$, test colours $U,V$ and invariant form $\kappa$, the ordered colour tensor is $\kappa([[[U,X],Y],L],V)$. Moving all three adjoint actions across the form gives

$$
\kappa([[[U,X],Y],L],V)
=-\kappa([[[V,L],Y],X],U).
$$

After antisymmetrizing $U,V$, reversal of the inputs has equal coefficient tensor. Thus **over the rationals** the six orders of the second path span at most the three columns given by $XYL,YXL,XLY$. This bound avoids fitting any relative coefficient between the two paths.

Retain the adjoint $(0,1)$ of the nine scalars and the adjoint pairing with the spectator. There are nine prefix copies, sixteen three-colour paths and five two-colour paths. [direct.py](direct.py) applies the ordered colour operation $P_{23}K_{12}$ of [the kernel proof](../g2_d2_20261219/KERNEL.md#colour-factors) and subtracts its output exchange. [actual.py](actual.py) independently contracts the three brackets on all $14^3$ input components, with the same nonzero $12\lambda^2/\mu$ extracted. The path ending at $(0,2)$ after adjoining the **first** output gives, on the first four prefix rows, the three second-path columns followed by the first-path column

$$
\begin{pmatrix}
171&94&90&245\\
172&43&127&200\\
170&10&10&176\\
0&55&222&110
\end{pmatrix},
\qquad
\det=91302090\equiv87\pmod{251}.
$$

The integer is the determinant of the displayed residue representatives. All changes of coordinates admit the [unit-pivot lifts](../g2_d2_20261219/FRAMES.md#rational-coordinates-of-the-finite-field-arrays). The first-path column therefore lies outside the other span in characteristic zero. The component survives splitting by $\mu B$. This proves $Q_0Q_2O_0\ne0$.

Finally $\{Q_0,Q_2\}=-Q_1^2$ and $\{Q_0,Q_1\}=0$ give the displayed cancellation for every first correction. If $O_0=x-Q_0Y$ and $Q_0O_1'=-Q_1x$, take $O_1=O_1'-Q_1Y$. Then

$$
Q_2O_0+Q_1O_1=Q_2x+Q_1O_1'+Q_0Q_2Y .
$$

Other first solutions add the first image. The [certified rank-one second differential](../g2_d2_20261219/README.md) follows unchanged. This separate-term test fixes the free harmonic representative and the native kernel convention. Its physical use retains the [normal-product and weak-cusp Ward assumptions](../n4_current_20261221/README.md).

## Replay

Use Python 3.11 or later, NumPy, python-flint, C++17 and Accelerate or OpenBLAS. Run `python3 -Bu replay.py` in this directory. [The receipt](receipt.txt) includes the full Gram solve. The optional `--quick` reads [21455 signed bytes](projection.i8) instead of reconstructing the normal matrix and its rank. Both runs regenerate the two classical equations, Taylor tests and colour minor. [Input hashes](inputs.sha256) pin the earlier code and evidence. The preceding second-page rank proof is used as an input.
