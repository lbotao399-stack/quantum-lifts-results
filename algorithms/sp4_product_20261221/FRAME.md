# A common basis over the Laurent field

[The product $P$](PRODUCT.md) · [525 other columns](frame.json) · [Integer determinants](frame.py) · [Regular products and saturation](../quantum_ring_strict_audit_20261204/QUANTUM_FORTUITY_PROPOSAL.md#3-localization-and-the-correct-saturation)

Use the [complete highest-weight sector at level 28](RANKS.md) with $2J_L=2$. Work over the regular coefficient ring $\mathbb Q[[\hbar]]$ of the ordered relative calculation. For each $s=0,2$ in [frame.json](frame.json), take the listed products in order. A plain word is the symmetric trace on the indicated singleton slots. The signs `+` and `-` inside a word denote the two dotted singleton slots, with the graded signs. The other three letters are the scalar slots $X,Y,Z$. For each marked pair start with the first word and apply the translations in the second word in order. As for $P$, fix the integer multiple of the highest projection using the leading commuting polynomial, retain that multiple on the full marked product, and put the marked factors first.

Expand the leading columns on the four diagonal planes. Take the rows in order of first pivot of [Rows.add](cartan.py) modulo $1000003$. Use these rows on the integer columns before any elimination. The two determinants are

$$
\begin{aligned}
s=0,\quad 84\ \text{columns}\colon&\quad -2^{456}3^{90}5^{53}7^2,\\
s=2,\quad 441\ \text{columns}\colon&\quad -2^{2395}3^{93}5^6 7^2 .
\end{aligned}
$$

They use distinct dot counts. Append $P$ as the last column. By the [ten common relations](PRODUCT.md#two-specializations-of-the-same-product) this last column gives an independent classical class on the orthogonal side. On the symplectic side use $[P]/\hbar$ for the last basis element. It reduces to $-960[O_0]$, outside the classical stable image.

## Regular image of every protected product

For either group eliminate the classical contractible pairs using their invertible constant minors. In the remaining finite free complex over the series ring the incoming matrix is zero. Indeed each of its 573 source columns has a closed stable lift and their constant matrix is invertible. The middle cohomology is the kernel of the next matrix, hence free. Reduction of this kernel injects into classical cohomology because any cycle divisible in the ambient free module by $\hbar$ has a closed quotient. Its rank is 526 by [the two first images](CURRENT.md#the-two-maps) and the closed completions. The 526 columns just specified have independent reductions, so successive subtraction in increasing powers of $\hbar$ writes every regular solution in this basis.

Keep the prescribed protected generators and their actual marked products. At $SO(9)$ those products already contain the entire basis. At $Sp(4)$ all their constant terms belong to the 525-dimensional classical stable image. Hence the last coordinate of any regular combination is divisible by $\hbar$. The first 525 basis elements and $\hbar$ times the last are themselves products or sums of products. These inclusions give equality. In the two regular bases the inclusions of the full product images have Smith matrices

$$
SO(9)\colon 1_{526},\qquad
Sp(4)\colon
\begin{pmatrix}1_{525}&0\\0&\hbar\end{pmatrix},
$$

where $1_{525}$ and $1_{526}$ are the respective identity matrices. The quotients by regular products are zero and $\mathbb Q[[\hbar]]/(\hbar)$. With all 21 flavour components the latter has 21 copies.

## What this identifies

After adjoining $\hbar^{-1}$, send the 525 products and $P$ to the identically marked columns in the other theory. This is an explicit vector-space isomorphism. Its determinant from the orthogonal to the symplectic regular frames is $\hbar$ per component and $\hbar^{21}$ on the flavour multiplet. No invertible regular comparison carrying both full product images onto one another can exist, since it would identify their quotients. The conclusion is unchanged under an invertible formal change of the loop parameter fixing the cusp.

This comparison matches the specified columns. It imposes no equality on the coefficients of other marked expressions in these bases. It gives neither an algebra isomorphism on all charges nor the physical S-duality operator, which exchanges weak and strong coupling.

Run `python3 -B frame.py` in this directory to verify the native weights and both determinants from the recipes. Use `--record` to regenerate the list by selecting the first projected columns with independent diagonal restrictions.
