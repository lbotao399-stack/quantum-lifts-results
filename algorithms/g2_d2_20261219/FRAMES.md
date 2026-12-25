# The finite-colour cochain matrices

The transposed diagram $t$ uses three even flavours and two odd dotted slots in an exterior block. A $k$-letter in this file means one jet with $k$ slots. Its ordinary polarized parity is $k-1$ modulo two, by the coefficient calculation in [KERNEL.md](KERNEL.md). At a fixed number of letters $Y$ the following two computations count the same multiplicity. One is by characters and one by explicit linear algebra. Both take invariants of the actual adjoint tensor powers.

## Independent cochain count

In [characters.py](characters.py), `configs` partitions $|t|-Y$ into at most $Y$ positive parts, adds one to each, and includes enough singles to make $Y$ letters. No exterior block can have more rows than $t$. The signature $w$ records only the nonsingles in increasing order. Write $m_k$ for the number of letters of size $k$, including $m_1=|t|-|w|$, where $|w|$ adds the sizes in the signature.

A permutation with cycle lengths $\rho$ has centralizer order $z_\rho=\prod_i i^{m_i(\rho)}m_i(\rho)!$, with $m_i(\rho)$ counting parts equal to $i$. Use the usual power sums $p_i$ and $p_\rho=\prod_{i\in\rho}p_i$ including repetitions. An $r$-cycle of $k$-letters contributes the Taylor character

$$
\sum_{\substack{\sigma\vdash k\\\mathrm{cycle\ types}}}
\frac{(-1)^{k-\ell(\sigma)}}{z_\sigma}p_{r\sigma}.
$$

Here $\ell$ counts cycles and $r\sigma$ multiplies each part by $r$. This is the signed slot average inside the letter. For each $k$ take a cycle type $\rho_k\vdash m_k$. Multiply these polynomials for all its cycles, with the additional factor
$$
\frac{(-1)^{(k-1)(m_k-\ell(\rho_k))}}{z_{\rho_k}} .
$$
Multiply for all $k$. Evaluate each monomial $p_\nu$ by the symmetric-group character $\chi^t(\nu)$, computed by rim-hook removal. For colour multiply by the trivial-character multiplicity in
$$
\prod_k\prod_{r\in\rho_k}\chi_{\mathrm{ad}}(g^r).
$$
Add the resulting terms over the tuples of cycle types. This is `nc(t,w)`. The Adams operation on each adjoint character is evaluated by multiplying the Weyl alternant by the two zero weights and the twelve roots scaled by $r$. Reflect each resulting shifted weight to the dominant chamber with its Weyl sign. Singular weights contribute zero. Taking the coefficient at the Weyl vector $(1,1)$ gives the invariant multiplicity. All character calculations are in integers or rational numbers.

## The colour paths

[colour.py](colour.py) uses the short simple root first. At unshifted Dynkin labels the two simple roots are $(2,-1)$ and $(-3,2)$, the trivial representation is $(0,0)$ and the adjoint is $(0,1)$. For highest weight $\Lambda$ and lowering counts $(i,j)$ the weight is
$$
\Lambda-(2i-3j,-i+2j).
$$
The contravariant form has highest norm one and transposes each lowering generator to its raising generator. For a weight space, take the union of the images of both lowering generators on the previous two spaces. Compute their raised columns by
$$
E_i F_j u = F_j E_i u+\delta^i_j H_j u
$$
on weight vectors $u$. The labels here enumerate simple generators. A non-highest weight vector killed by both raising operators is zero in the simple module. Independent raised columns therefore select a basis. `weight` returns its Gram matrix, raising and lowering matrices and the selected parent words. `multiplicity` checks the dimension at every visited weight by Kostant's partition formula with positive roots
$$
(1,0),(0,1),(1,1),(2,1),(3,1),(3,2)
$$
in simple-root coordinates. The adjoint has dimension fourteen.

For the tensor product of an irreducible with the adjoint, take the simultaneous kernel of the two raising matrices at every allowed new highest weight. `step` checks edge multiplicities against the independent Weyl calculation above. The highest lines, or an orthogonal basis in a repeated channel, give a path basis by successive tensoring. Norms multiply along the paths. All selected Gram matrices and changes of basis have unit pivots modulo 251.

To exchange the last two colours it suffices to keep the component at the highest weight of the preceding irreducible. Indeed the full highest vector is determined by this component. If it were zero, the piece of smallest lowering height in that factor would itself be killed by both raising operators in that factor, which is impossible. Calculate the two-step columns in the $14^2$ retained components, exchange the last two slots, then take path coordinates. In `local` the column reconstruction, contravariant symmetry of the exchange and reconstruction of the split are checked. For the split, lower the unique adjoint highest vector of the antisymmetric square through the fourteen-dimensional representation. This is the matrix $B$ of [KERNEL.md](KERNEL.md). Its scalar relative to the supplied invariant metric is retained there.

## The single-letter prefix

In [young.py](young.py), the prefix of all singles uses the multiplicity of a colour irreducible in the Schur functor of the adjoint at the prefix diagram. `dim` computes that multiplicity from the same exact colour character calculation with the symmetric-group character of the prefix. Order the path coordinates by the recursive row and colour loops of `pathidx`. Standard tableaux give dual seminormal bases in the colour and Taylor slots. For two consecutive boxes let $d$ be the content of the second minus the content of the first. The content is column minus row. The adjacent exchange has diagonal $1/d$, and exchanged coefficient $1+1/d$ for colour and $1-1/d$ for Taylor. If the exchanged path is invalid, only the diagonal occurs. This is the pair of mutually transposed matrices with square one.

Fix the last removable box in a diagram and delete it, leaving the parent. On the parent path space compress the last adjacent exchange at any fixed penultimate removable box. Branching in the last slot is multiplicity-free for symmetric-group diagrams. On each possible child, the compression is scalar $1/d$, by the preceding matrix. The contents of addable boxes are distinct. Thus the kernel after subtracting the desired $1/d$ gives the child embedding $E$. Use a basis $R$ of the corresponding left kernel and take the projection $D=(RE)^{-1}R$. If the parent dimension is already the desired multiplicity, both matrices are identity. Transport to each other last box by the exchanged terms, dividing by the indicated off-diagonal coefficients. `prepare` checks $DE=1$ at every box. This constructs the coordinates without iterating over the entire adjoint tensor power.

Multiplying in a single is the coinvariant projection $D$. Conversely when separating one chosen single from the symmetric prefix, the branch ending at a particular corner has coefficient $f^{\rm parent}/f^{\rm child}$ times $E$, where $f$ counts standard tableaux. Indeed the simultaneous colour and Taylor invariant is the identity tensor divided by its trace on the tableau factor. Restricting this identity to the parent tableau block takes its partial trace with precisely that ratio. This is `undo` in [first_order.py](first_order.py).

## The remaining letters

For each nonsingle of size $k$, pass through a vertical strip of length $k$ and a single adjoint colour edge. `skew` embeds the alternating line with coefficient one on the increasing row path. Exchanging neighbours alternates the coefficient. The projection is the left sign eigenvector with value one on the embedding. For a horizontal strip the projection has all coefficients one and the embedding has total coefficient one. These conventions also follow from the literal averages in [review_slots.py](review_slots.py).

At a group of $m$ equal-size letters let $P$ project the last $m-1$ to their required statistics, with the first still free. Write $\tau$ for exchanging the first two blocks simultaneously on colour and Taylor. On $\operatorname{im}P$ the full projector is
$$
\frac{1+(m-1)(-1)^{k-1}P\tau P}{m}.
$$
Indeed the other $m-1$ cosets of the last-slot stabilizer have identical compressions, conjugate by a permutation of the last $m-1$ letters. `rest` constructs this projector recursively. Its pivot columns give the embedding. Restricting the projector to independent pivot rows and inverting the corresponding square minor gives the projection. The order of the prefix shape, prefix colour, prefix multiplicity and remaining multiplicity in `layout` is the coordinate order of all arrays. The remaining multiplicity varies fastest. All signatures, including jets of order four and five, enter when allowed by the diagram.

`pull` brings one specified letter to the first tail position by simultaneous colour exchanges and permutations of its Taylor slots. It also gives the reverse projection. In `blocks` an order-$k$ jet splits into orders $i,j$ with $i+j=k$, $i\le j$. The colour is the bracket transpose. Split the alternating Taylor line and apply
$$
\frac{(-1)^{i(1+j)}}{1+\delta^i_j}\binom{k}{i}.
$$
The denominator is the exchange factor for equal sizes. The graded signs of bringing the selected input to the front and putting its outputs back in order multiply this factor. For selecting it among $m$ identical jets multiply by $m$. This enumerates every classical split. A matrix block is the sum of Kronecker products of the prefix and remaining matrices. [blocks.py](blocks.py) stores these products in the private replay directory.

## Rational coordinates of the finite-field arrays

All construction steps have lifts over the local ring $\mathbb Z_{(251)}$. Use the same selected lowering words, pivot labels and column order over the rationals. For a recorded modular null vector choose integer representatives of its coordinates and correct the pivot coordinates by the inverse of the chosen unit minor. Equivalently one can keep all its nonpivot coordinates and solve the pivot equations. Apply this to the highest vectors and the prefix eigenspaces, including the left eigenspaces. Their ranks agree with characteristic zero by the weight, edge and Schur dimension checks. For orthogonalization use the same nonisotropic test vectors with rational Gram projection. Every norm divided out is a unit.

For a rational idempotent over the local ring, its image and kernel are direct summands of a free module. Their ranks are unchanged under reduction. This applies in particular to the permutation averages and the equal-letter projectors. Their pivot bases and the normalized left inverses therefore lift. Ordinary symmetric-group orders, content differences and strip averages occurring here are units. The change from the actual bracket transpose to its primitive path representative and the Taylor highest-line coefficients have already been extracted symbolically. No invertibility of an unexamined physical scale modulo 251 is required.

This proves that the matrices tested modulo 251 are reductions in compatible bases. The argument for the **ranks of the differentials** is separate, in [RANKS.md](RANKS.md).
