# Removing a quadratic trace

[Rank comparison](README.md) · [Character calculation](skew.py) · [Classical ranks](RANKS.md) · [One-loop contacts](CONTACTS.md)

Use $Sp(r)=USp(2r)$ or $SO(2r+1)$. The stable algebra $C$ is generated freely, with the parity signs, by traces of nonempty words modulo cyclicity and skew reversal. Write $I$ for the kernel of the finite evaluation. Odd orthogonal conjugation adds no other generators. Throughout, $X$ is the first scalar, and differentiation with respect to $\operatorname{Tr}(X^2)$ means ordinary polynomial differentiation in **this generator**. For every occurrence delete that whole trace with coefficient one.

## Descent and highest weight

Evaluate all letters on the smaller defining space plus a two-plane. On that plane only $X$ is nonzero, with eigenvalues $t,-t$. The coefficient of $t^2$ is twice this derivative evaluated at rank $r-1$. Hence the derivative sends identities into identities. It commutes with the classical single-letter split $Q_0$. The split cannot create a two-letter trace from a trace of length at least two, and $Q_0X=0$.

At fixed flavour highest weight and dotted spin take the derivative **followed by** projection to the compact highest weight with first entry two smaller. The derivative alone need not preserve highest weight. Of the representations containing this new weight, only its own type can contribute to its highest projection. In the transpose direction the operation adds a symmetric pair. By Pieri, a representation contributing to the projection has first row at most two larger and contains the smaller diagram. At the specified starting weight the first row is at least two larger. Equality forces both boxes into the first row. This also proves that intermediate highest projections can be inserted or omitted in iterated derivatives with final projection. The argument applies to the two compact factors separately, with the fixed determinant shift for $Q_1$.

## Surjectivity on identities

Polarize all letters, using external odd parameters for odd fields. Use the [orthogonal determinant presentation](../orthogonal_descent_20261219/RELATIONS.md#the-path-filtration) or the [symplectic path Pfaffian](../transfer_20261212/SP.md#5-complete-primitive-exclusions). The second fundamental theorem gives a spanning set of coefficients with additional spectator traces. Allow all path counts at or above the first identity. Filter by **decreasing** path count, so terms with more paths have already been included. No independence of this spanning set is required.

* In the symplectic presentation the first count is $r+1$. The paths are symplectically self-adjoint, so a single letter gives zero. In differentiating a Pfaffian with one more path, the only internal contribution is a singleton cycle consisting of the path $XX$. Its coefficient is one in the signed cycle expansion.
* In the orthogonal presentation the first count is $2r+2$. In the Pfaffian pencil $P$ the coefficient of the single-letter path $X$ has traceless two-by-two marker $U_1$. In $\log P$ the two-singleton contribution to the coefficient of $\operatorname{Tr}(X^2)$ is $-\operatorname{Tr}_2(U_1^2)/4$. Removing it lowers path count by two. A single path $XX$ lowers it by one and has already been included.

Differentiating a spectator leaves the path count unchanged. Thus to reach a given count at the lower rank take one more path for $Sp$, two more for $SO$. Modulo the already included terms the transpose on the formal coefficient spaces is multiplication by the variable of the $XX$ path or by $-\operatorname{Tr}_2(U_1^2)/4$, respectively. These are nonzero polynomials in independent even variables, also injective with exterior variables present. With auxiliary invariants one can first use the unrestricted coefficient spaces and then take invariants by averaging. All operations preserve the prescribed total letters and jet content up to the two removed $X$'s.

On the dual of a compact highest multiplicity, the lowest functional of weight minus the lower highest weight is multiplied by a lowest polynomial of weight $(-2,0,0)$. The product remains lowest and nonzero. Hence surjectivity persists after highest projection. Equivalently, take the unrestricted surjection at the given weight and apply the Pieri argument above. Passing from the generating spaces to their images and descending in the filtration proves surjectivity for the **entire** ideal at each length. The same argument works on commuting symbols for the top trace counts by multiplication by the quadratic variable.

## Why the dimensions stabilize

Use the four flavour-first weights $(2r-s,3-s,3-s;s,s)$ with $0\le s\le3$. The length $Y=2r+c$ ranges over $2\le c\le6-s$ in the ideal. There are at most six letters different from $X$, since each uses a transverse slot. This bound also holds in all the terms of the compact Weyl subtraction.

[skew.py](skew.py) works on the two defining endpoints of each adjoint. Before projecting the letters, the stable pairing module contains once each partition of $2Y$ with even rows for $SO$ or paired equal rows for $Sp$. This follows by decomposing the symmetric algebra of the Gram entries, symmetric or skew. Evaluation truncates the height to the defining dimension, by the principal minors or principal Pfaffians. The lost diagrams thus have height at least $2r+2$ in both cases. For $b$ letters different from $X$, the $Y-b$ identical scalars contribute the symmetric power of the exterior or symmetric square, respectively. Its partitions of $2(Y-b)$ have paired equal rows for $SO$ and even rows for $Sp$. Each occurs once.

For every contained scalar diagram take the skew character of the difference. A cycle of $i$ remaining letters contributes the average of the endpoint types $(i,i)$ and $(2i)$, with a minus on the latter for $SO$. Apply the ordinary permutation averages separately to equal species, inserting the permutation sign for odd species. This is exactly the symmetrizer on each pair of defining endpoints and on identical letters. The skew characters use rim-hook removal. Finally multiply by the four positive-root factors for flavour and dotted spin.

For $Sp$ the $b$ extra symmetric pairs add at most $b$ rows and at most $b$ final rows of length one. For $SO$ the height difference is at most $2b$ and the inner diagram has at most $2b$ rows of length one. Its final singletons must all acquire a second box in the outer diagram. For the outer diagram there are at most $2c-4+6\le14$ rows longer than two. The inner diagram has height at least $2r-10$, at most twelve singletons and at most $2c-4+2b+12\le32$ rows longer than two.

For $r\ge32$ both diagrams therefore have rows 33 and 34 of length two. Inserting two equal rows there and deleting them are inverse between successive ranks. All size, parity and height bounds are preserved. On the skew diagram these rows are empty. Cells above are strictly to the right of cells below, so the skew character is unchanged. The resulting bijection, including multiplicities, proves stabilization. The finite check from 5 through 33 gives the following dimensions of $I$, starting at $Y=2r+2$.

| $s$ | $SO(2r+1)$ | $Sp(r)$ |
|---:|---|---|
| 0 | 16, 130, 309, 246, 61 | 16, 132, 315, 248, 61 |
| 1 | 168, 517, 583, 189 | 172, 529, 597, 193 |
| 2 | 100, 150, 61 | 105, 156, 63 |
| 3 | 3, 1 | 4, 1 |

Thus the projected derivative is an isomorphism of the classical identity complexes from $r$ to $r-1$ for $r\ge6$. The step from five to four is used only as a surjection on cochains. Neither statement assumes commutation with $Q_1$.
