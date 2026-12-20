# Ordered pairs in the undotted singlet

Use the [divided letters and transposed slots](../g2_d2_20261219/KERNEL.md#signs-and-ordinary-polarization). At zero dotted degree there are only exterior blocks of sizes one, two and three. In a selected pair of sizes $i\le j$ set $n=i+j-3$, the number of surplus flavour slots. The coefficient of the triangle is $2\int_0^1ds\int_0^s dr=1$ after combining the two labelled reversals. The odd differences require all three flavours.

## Labelled calculation

For ordered flavour subsets $I,J$ in code order $0,1,2$ use the exterior monomials in that order. Extract the coefficient on $I,J$ of the three ordered differences times the output fields. Equivalently assign each difference to the first or second factor. For a nonzero assignment let $b$ be the number assigned to the second factor. List the selected slots in flavour order, then the unselected slots in input order. Write $e$ for the inversion number of this list relative to the input and $l,r$ for the numbers of unselected slots from the first and second inputs. On this assignment the coefficient before the two dotted derivatives has sign
$$
(-1)^{i+j+(i+1)j+b+e+(l+1)r}.
$$
The first three terms come from passing the odd charge and the second block of variables. The last term moves the remaining right variables past the left output. Multiply by the oriented dotted determinant, giving $+1,-1$ on $(+,-),(-,+)$.

For the strip calculation take the signed averages $1/i!$ and $1/j!$ on the input blocks. Evaluate the last three slots by the flavour determinant with value one on $0,1,2$. Put the first $a$ of the remaining slots after the first inserted dot and the last $n-a$ after the second inserted dot. The weights in order $a=0,\ldots,n$ are

| $(i,j)$ | Weights |
|---|---|
| $(1,2)$ | $1$ |
| $(1,3)$ | $-1,-1$ |
| $(2,2)$ | $2,2$ |
| $(2,3)$ | $1,-2,1$ |
| $(3,3)$ | $-1,-3,-3,-1$ |

[components.py](components.py) expands both operations over the rationals. On size pairs including $(1,1)$ the input counts are $9,9,3,9,3,1$ in lexicographic order. Exactly 16 of the 34 inputs are active. All 82 nonzero labelled entries agree, and the two dictionaries agree on the zeros. This finite comparison proves the table on the complete active alphabet by multilinearity.

The remaining slots are exterior, while the inserted pair is horizontal in the transposed convention. In the multiplicity coordinates [fan.hpp](fan.hpp) removes a vertical triple from $(6,6,6)$ and inserts a horizontal pair into $(5,5,5)$, ending in $(5,5,5,2)$. The flavour and dotted determinant lines here both have multiplicity one. Their common reduced coefficient is nonzero. Fill the first three rows by their respective flavours and the two added boxes by opposite dots. Removing one full flavour column and inserting the pair has nonzero pairing with this highest line, as in [the strip calculation](../g2_d2_20261219/KERNEL.md#relative-coefficient-in-the-multiplicity-spaces). No Taylor factor depends on the input sizes once this projection has been extracted.

## Colour and order

For the supplied invariant pairing write $C_A=9\lambda$ for the adjoint Casimir. On the Dynkin labels $(x,y)$ the Casimir is
$$
\lambda(x^2+xy+y^2+3x+3y).
$$
Indeed the inverse Cartan matrix has diagonal $2/3$, off-diagonal $1/3$ and the Weyl vector has labels $(1,1)$. Evaluation of the quadratic form on the highest weight and its shift by twice the Weyl vector gives the displayed ratio to the adjoint.

Write $K$ for the pair Casimir difference in units of $\lambda$. With metric-dual bases $t_i,t^i$, the two brackets act by
$$
[t_i,X]\otimes[t^i,Y]=\frac{\lambda}{2}K(X\otimes Y).
$$
Let $T$ exchange the active colours. For a preceding colour representation of Casimir $c$ in these units and a final one of Casimir $f$, let $A$ be diagonal with entries the intermediate Casimir minus $c+9$. Expanding the three-factor Casimir gives
$$
K=(f-c-18)1-A-TAT .
$$
In the independent matrix-unit test, after cancelling the common metric scalar, the direct contraction has the following eigenspaces for $K$.

| Eigenvalue | Symmetric | Alternating |
|---:|---:|---:|
| $-18$ | 1 | 0 |
| $-9$ | 8 | 8 |
| $0$ | 0 | 20 |
| $6$ | 27 | 0 |

In increasing output sizes keep only $2a\le n$. Interchanging the outputs gives the sign $(-1)^{a(n-a)}$ from their parities. Moving the two sets of surplus slots past one another gives the same sign. The horizontal dot pair is unchanged and the table is symmetric. Consequently the colour matrix is $K$ for equal sizes and $(1+T)K$ for unequal sizes.

For the input choice with equal size use the binomial count of unordered pairs and otherwise the product of multiplicities. Move active letters through intervening letters of size $k$ with parity $k-1$. An active singleton is exposed in the permutation-averaged prefix. For a branch from the smaller diagram $s$ to the prefix diagram $u$ the factor is the ratio of the numbers of standard tableaux of $s,u$ in that order. This is the fraction of basis tableaux with that last corner by the multiplicity-free branching rule. Use the [same prefix and projection operators as the classical calculation](../frontier_20261220/SU3.md). After the local step carry the vertical triple and horizontal pair through all spectators in the original order and project both ends. The code checks closure of the two images and the projected anticommutator on noncycles at lengths ten and eleven in both fields.
