# When does the partner switch?

[Twenty-one sources and targets](MATCHING.md) · [Four-colour calculation](CENSUS.md) · [Scalar powers at every rank](POWER.md) · [Exact check](colour18.py)

Take the eighteen bilinear dressings and the three single-trace flavour sums at $(E,J_L,J_R)=(8,1,0)$ in the sum-of-cubes family. Keep the same words as the defining colour dimension $N$ changes. The ranks of the **second differential on this list**, in the actual finite trace spaces, are
$$
 \begin{array}{c|ccc}
  & N=4 & N=5 & N\ge6\\ \hline
  \text{three same-flavour square dressings} &0&0&3\\
  \text{fifteen other dressings} &0&15&15\\
  \text{three single-trace sums} &0&3&3\\ \hline
  \text{combined rank} &0&18&21
 \end{array}
$$
Each of the [eleven new primitive directions](MATCHING.md) therefore has a representative whose second obstruction is nonzero already one colour higher, and remains nonzero at every larger dimension. Proving that there is **no other** extending representative needs the [separate image test](CENSUS.md#testing-the-leading-term).

At five colours the three exceptions are $O_0\operatorname{Tr}(X^2)$ and its cyclic images. Here $O_0=-\operatorname{Tr}(X^2 A X A)$ with $A$ the trace-dual fermion paired with $X$. The alternative product of surviving inputs uses $U=-\operatorname{Tr}(XAA)$. In the undotted tree cohomology,
$$
 \left[O_0\operatorname{Tr}(X^2)\right]
 =
 \begin{cases}
 -\dfrac14\left[U(\operatorname{Tr}X^2)^2\right] & N=4,\\[4pt]
 -\dfrac{23}{70}\left[U(\operatorname{Tr}X^2)^2\right] & N=5 .
 \end{cases}
$$
The two sets of three columns have joint ranks $3,3,6$ at $N=4,5,6$. The [general formula](POWER.md) determines exactly when multiplication by a power of this scalar admits this replacement. Thus the vanishing second image at five does not produce a new generator.

## A finite identity in the first correction

The simplest description uses two columns. Let $z$ be one of the [displayed targets](MATCHING.md#every-second-pair-at-the-specified-charges), including its numerical coefficient with the common factor $c_1^2/c_0$ omitted. Write $D_0,D_1$ for the split and triangle in rational trace coordinates. Work first at parameter four **before** imposing identities. For every displayed source $u$ the verifier solves
$$
 D_0u=0,\qquad D_1u+D_0u_1=0,\qquad D_1u_1+D_0u_2=z.
$$
It separately solves
$$
 D_0v_1=e\in I,\qquad D_1v_1+D_0v_2=z
$$
with $I$ the four-colour identity space. The second equation holds in universal words. Take the nine nonoverlapping dressings and the three single-trace sums as representatives of the twelve leading directions that lose all ancestors. Their phases have no later row. Put
$$
 a=u+\hbar\frac{c_1}{c_0}u_1+\hbar^2\frac{c_1^2}{c_0^2}u_2,\qquad
 b=v_1+\hbar\frac{c_1}{c_0}v_2 .
$$
Then the action on these columns is exactly
$$
 \mathbf Q\begin{pmatrix}a&b\end{pmatrix}
 =
 \begin{pmatrix}z&e\end{pmatrix}
 \begin{pmatrix}
 \hbar^2 c_1^2/c_0&\hbar c_1\\
 0&c_0
 \end{pmatrix}.
$$
In the two displayed bases the universal determinant is $\hbar^2c_1^2$. The output $e$ is nonzero there, since $e=0$ would make $z$ a first image. At four colours $e$ vanishes. The finite first image of $b$ takes up the partner $z$. A finite cycle with leading term $u$ is
$$
 a-\hbar\frac{c_1}{c_0}b .
$$
This is the mechanism by which the second equation can require changing the **first** correction. In a physical realization, it is the linear combination of states that pairs under the supercharge which changes. The two-column calculation uses neither orthonormal vectors nor an identification of a coefficient with an anomalous dimension. The [explicit singlets](BIRTH.md#why-the-first-correction-has-to-change) give the individual Cayley–Hamilton relations for the nine dressings.

## Which equation must use the identity?

In the two-row target test put $D_0$ on the diagonal and $D_1$ below it. Adjoin none, just the middle-row identities, or just the last-row identities. The entries give the remaining rank of the columns $(0,z)$ modulo this matrix.

| Charge conjugation and phase | No identities | Only middle row | Only last row |
|---|---:|---:|---:|
| Negative $000$ | 3 | 0 | 2 |
| Negative $111$ | 5 | 0 | 5 |
| Negative $120$, each permutation | 2 | 0 | 2 |
| Positive $111$ | 1 | 0 | 1 |
| Total | 21 | 0 | 20 |

Allowing only the last row removes the sum of the three square targets. All three of their sources have alternate ancestors at four colours. In every phase supporting a new direction, allowing only that row removes nothing.

In particular, suppose an arbitrary representative of one of the twelve new leading directions has a universal first-order solution whose second equation holds after evaluation. Its universal second image would lie in the kernel of the last-only test. The full second image is spanned by the columns in the table, and the part of this kernel in the relevant phases is zero. Thus a universal second-order solution would exist, contradicting the [extension rank](CENSUS.md#testing-the-leading-term). The argument applies to every nonzero combination in the twelve-dimensional quotient after projection to its relevant phases.

There is an equivalent statement for the [connecting class](TRACE.md). For an undotted reduction $u$ as above, the completed finite cycle $x$ has
$$
 \delta[x]=-\hbar c_1[e]\quad\text{in }H(I).
$$
Its first power of $\hbar$ cannot be removed by choosing a different word lift, and no power kills it. In fact $[e]$ is nonzero even after reducing the torsion-free part of $H(I)$ modulo $\hbar$. Here is a dual argument proving this for the whole twelve-dimensional quotient.

Choose a linear functional on the second images that kills $d_2^U(\ker e_{\rm src})$ and is nonzero on the chosen image. Here $e_{\rm src}$ means evaluation of the source on page two. Such a functional exists by [the page test](MATCHING.md#a-test-at-any-page). By the last-only rank it extends to a functional $\lambda_2$ of the last output killing all last identities, $D_0$ images and $D_1(\ker D_0)$ from the middle row. Define $\lambda_1 D_0=-\lambda_2 D_1$ on middle inputs. Also require $\lambda_1 D_1$ to vanish on undotted tree cycles in the identities. These prescriptions agree on their intersection. Indeed when $D_1w$ is a split for such a cycle $w$, the prescribed value is the pairing with $d_2^U w$, which vanishes by construction. Hence one can choose $\lambda_0$ with $\lambda_0D_0=-\lambda_1D_1$ on undotted input identities.

On the middle and first outputs respectively, the row $\lambda_1+\hbar(c_1/c_0)\lambda_0$ now kills $\mathbf Q I$. It kills torsion since its values are in the power series ring. Its value on $e$ is $-\lambda_2 z$, nonzero. This proves the exact order one for the obstruction of the displayed completion. The obstruction to extending just its undotted **leading term** is first seen at order two, because one is free to change the first correction.

## A proof at all larger dimensions

In the [weighted basis](CENSUS.md#why-specializing-the-colour-works) the tree matrix is constant and the triangle is affine in $N^{-2}$. The source and target projections use spin and charge conjugation, which preserve trace number. Use the full kernel of the middle tree split. On this kernel the difference of the triangles at four and eight lands in the last tree image. This is checked column by column. Consequently the first map into the last row is constant in the weighted basis. For the four entries in the preceding table its ranks are respectively $3,9,3,1$ per displayed phase.

Choose a fixed linear right inverse on the tree image to obtain the first correction. Solvability at four and eight implies solvability identically. The resulting second image has degree at most two in $N^{-2}$ after projection modulo the constant first and tree images. Its values at four, five and eight equal the same target column in the weighted basis, checked in [colour18.py](colour18.py). Hence the equality is exact for every nonzero colour parameter. For the original unweighted traces, multiply the dressing targets by $N/4$. For the single-trace table multiply its two-trace terms by $N/4$ and leave its three-trace terms unchanged. Independence at four before identities proves independence for every parameter before identities.

Only the actual identities in the two target rows can make this obstruction vanish on evaluation. The rows have seven and six letters, so there are none for $N\ge7$. At five and six the six-letter rows in these sectors have no identities after spin and statistics. In seven letters, antisymmetrize six defining lines keeping one edge fixed at five colours, or all seven at six. The [independent character count](INDEX.md#counting-the-colour-invariants) verifies completeness. In the same phase order the identity dimensions are $(57,63,51,60)$ at five and $(9,9,7,3)$ at six. Adjoining these columns to the two-row matrix in the original trace coordinates gives ranks $(0,5,2,1)$ and $(3,5,2,1)$ of the obstruction columns. Weighting the mixed phase six times gives the asserted 18 and 21.

These are tests of the complete correction spaces for the listed sources. No enumeration of all other second pairs at $N=5,6$ is needed or implied.
