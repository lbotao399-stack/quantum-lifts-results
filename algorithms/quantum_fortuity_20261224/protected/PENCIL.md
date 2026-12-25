# Full level-twelve count on the Hesse pencil

[Statement](README.md) · [General proof](PROOF.md) · [The restored point](WALL.md) · [Index](PHYSICAL.md) · [Replay](CHECKS.md)

For $\bar W_h=\operatorname{Tr}(XYZ+XZY)+h\operatorname{Tr}(X^3+Y^3+Z^3)/3$, let $P$ cycle the three flavours and $D=\operatorname{diag}(\omega,\omega^{-1},1)$ on scalars for a primitive cube root $\omega$. The duals transform contragrediently. The commutator of $P,D$ is a common cube-root phase, trivial on levels 6, 9 and 12. Thus there are nine simultaneous characters at the levels used here.

## The eight traceless changes

On two traceless diagonal changes the variation of the cubic has coefficient $h$. Each orbit of three off-diagonal changes gives a matrix $h\mathbf1+2P$ or $h\mathbf1+2P^2$ in the corresponding cubic basis. For example $Z\mapsto Y$ produces $hYZ^2+2XY^2$ in commuting variables. The determinant on the eight changes is
$$
 h^2(h^3+8)^2 .
$$
At each root exactly two independent changes become symmetries. Pure cubes have rank eight.

For explicit ranks use the character $D=\omega,P=1$. All eight nontrivial characters are related by the following changes of basis acting also on the pencil.

* Interchange $X,Y$ to invert both eigenvalues.
* Multiply $Z$ by $\omega$ to shear the cyclic character by a power of the diagonal one and rotate the parameter by a cube root.
* Use the Fourier matrix with rows $(1,1,1),(1,\omega,\omega^2),(1,\omega^2,\omega)$. It interchanges the two generators up to powers and central phases. Writing the potential as $B+hA$ with $A$ the sum of cubes divided by three and $B$ the mixed trace, substitution gives $A\mapsto3A+3B$ and $B\mapsto6A-3B$. The new parameter is $(h+2)/(h-1)$, with pure cubes in the other chart.

The shear and interchange act transitively on the eight nonzero character labels. An overall nonzero scalar of the potential is removed in the formal calculation by a common scalar change with inverse on the duals. The Fourier change between the restored theories can be taken unitary after removing its common norm.

### Matrices in one character

The source charges and grading are as in [the proof](PROOF.md#the-only-obstruction-in-the-identities). Each sequence starts at two letters and ends at maximal length. Use $\Theta$ for scalar slots and $n_+,n_-$ for the two dotted counts. The ranks are before imposing identities.

| $(\Theta,n_+,n_-)$ | Dimensions | Successive split ranks | Nonconstant factor |
|---|---|---|---|
| $(6,0,0)$ | $0,2,11,19,7$ | $0,2,9,7$ | $h+2$ on the last map |
| $(3,1,1)$ | $0,4,11,3$ | $0,4,3$ | none |
| $(3,1,0)$ | $0,2,4$ | $0,2$ | none |

The unique four-colour relation in the first target lowers its dimension to six. The projected split has rank six for every $h$. The dotted split is surjective, so every undotted cycle admits the required correction. There is no preceding tree class that can pair into the dotted source.

The [polynomial calculation](pencil.py) uses Euclidean row and column operations over $\mathbb Q[h]$. All operations are unimodular, except for rescaling individual pivots by nonzero constants. The surviving diagonal entries determine the ranks at every complex $h$. Pure cubes are checked with the gauge terms retained.

The finite answer is $(19-9-6)+(11-4-3)=8$. Before identities it is seven, rising to eight at $h=-2$ for this character. There are two independent translations from the last row in the table at both ranks.

### Products

The [lower calculation](lower12.py) includes both transpose signs, all spins and all letters between levels four and eight. At the target charges the only possible primary factor types are as follows. Each entry lists $(j,2J_L,2J_R,\mathsf C)$. The final column counts relative derivatives of level three.

| First | Second | Derivatives |
|---|---|---:|
| $(4,0,0,+)$ | $(8,1,0,-)$ | 0 |
| $(4,0,0,+)$ | $(5,0,1,-)$ | 1 |
| $(6,0,0,-)$ | $(6,1,0,+)$, restored only | 0 |

Indeed move all derivatives onto one factor modulo translations. The derivatives are symmetric in their right indices. The $5+7$ pair has positive transpose sign, and all three-factor possibilities are scalar. The two level-six currents occur precisely at the four restored cubics.

Use the two scalar bilinears $\operatorname{Tr}(XY),\operatorname{Tr}(Z^2)$ in the chosen character calculation. Multiply each by
$$
 \operatorname{Tr}([Y,Z]A-h[X,Y]B)
$$
and take the cyclic sum. At pure cubes keep the coefficient of $h$. The rank on adding these two products to the nine incoming columns is eleven. Adding the [source $O_0(X,Y;X)$](OPERATOR.md#the-source) raises it to twelve everywhere. At $h=-2$ the current product
$$
 H\operatorname{Tr}(XC+YA+ZB),\qquad H=\operatorname{Tr}(X[Y,Z]),
$$
raises the combined rank to thirteen. For the dotted products take the antisymmetric derivative pairing of the same bilinears with $\operatorname{Tr}(X L_\pm)$ and sum cyclically. The four incoming columns, translations and products give successive ranks $4,6,8$.

These columns attain the factor bounds. For instance the six bilinears times the three level-eight factors give 18 columns in two copies of the regular representation of the order-nine group. The same holds for the 18 relative derivatives. This follows also by tracing a nonidentity element on the three-dimensional factor, where the eigenvalues are $1,\omega,\omega^{-1}$. The lower columns used here are closed, and passing to marked products cannot reduce their independent leading ranks. Each restored character has one additional current product. Thus in a nontrivial character there are exactly four products modulo translations, five if restored.

## The invariant character

There are two scalar identities and an extra dotted cokernel. [The complete calculation](singlet12.py) gives

| $(\Theta,n_+,n_-)$ | Dimensions | Successive split ranks | Nonconstant factor |
|---|---|---|---|
| $(6,0,0)$ | $0,3,11,19,10$ | $0,3,8,9$ | $h^3-1$ on the last map |
| $(3,1,1)$ | $0,5,11,4$ | $0,5,2$ | none |
| $(3,1,0)$ | $0,2,4$ | $0,1$ | none |

The final undotted rank is eight at $h^3=1$ and at pure cubes. After imposing both identities the corresponding ranks are eight generically and seven at these four points. The **full** outgoing rank including the triangle is eleven both before and after imposing identities, for every cubic on the pencil. The incoming rank is $8+5=13$. Hence $19+11-13-11=6$ fermions remain at either rank. Three are translations. Two undotted products and a relative derivative exhaust the primary quotient. For the representatives above replace the two scalar bilinears by $\operatorname{Tr}(X^2),\operatorname{Tr}(YZ)$. The ranks after translations show that only one of the two relative derivative directions is independent here.

### The anomalous direction

Use the [two dotted coordinates](PROOF.md#the-trace-of-the-change-of-variables) and set $E_0=O_0(1)$, the cyclic sum over $(X,Y;Z)$. Write $\mathcal A=(1-\mathsf C)(1-\tau)(1+P+P^2)$ for the unaveraged projection. The correction
$$
 E_1=\mathcal A\left(-12\operatorname{Tr}(XYZ_-L_+)
                 -8\operatorname{Tr}(XY_-)\operatorname{Tr}(ZL_+)\right)
$$
obeys
$$
 D_0 E_0=18\Phi(\bar W),\qquad
 D_1 E_0+D_0 E_1=32T-48HS,\qquad D_1 E_1=0 .
$$
Here $Z_-=\partial_-Z$ and $Y_-=\partial_-Y$. At pure cubes there is a further universal tree cycle
$$
\begin{aligned}
 V_0&=(1-\mathsf C)(1+P+P^2)\operatorname{Tr}(X^2YZA-XYZXA),\\
 V_1&=-\mathcal A\big(\operatorname{Tr}(XY_-)\operatorname{Tr}(ZL_+)\big),\\
 D_1V_0+D_0V_1&=-4T-6HS .
\end{aligned}
$$
The determinant in the basis $T,HS$ is $32(-6)-(-4)(-48)=-384$. Thus even this extra first-order image cannot cancel the anomalous direction. The same exceptional orbit contains $h^3=1$. At four colours $[T]=3[HS]/2$ on the Laurent fibre, with both classes zero at the four exceptional points. Elsewhere $[HS]\ne0$ by the rank increase on adjoining this column. This locus differs from the restored-current locus $h(h^3+8)=0$.

## Totals

The complete negative-sign fermionic count is as follows. All product dimensions are taken modulo translations. The last column takes the quotient by products and translations at **that rank**.

| Cubic and rank | States | Translations | Products | Primitive at that rank |
|---|---:|---:|---:|---:|
| Smooth, four | 70 | 19 | 35 | 16 |
| Smooth, larger | 62 | 19 | 35 | 8 |
| Restored, four | 70 | 19 | 37 | 14 |
| Restored, larger | 64 | 19 | 37 | 8 |

The [obstruction theorem](PROOF.md) proves the ranks of the comparison. Counting the two spaces separately would not in general determine its image.
