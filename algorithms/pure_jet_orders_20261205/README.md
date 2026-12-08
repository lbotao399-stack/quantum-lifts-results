# The fifth power of the six-colour glueball

In the native relative complex of undeformed four-dimensional $\mathcal N=4$ Yang–Mills theory, put $S=\operatorname{Tr}(\lambda_+\lambda_-)$ in the defining representation. At $SU(6)$ and physical level $j=30$, the target of $S^5$ is one-dimensional on every page. The five possible incoming differentials have ranks $(0,0,0,0,0)$. The fifth source contains a nonzero flavour singlet with five explicit quantum corrections. [All six trace polynomials and independent native checks](ORDERS.md)

## Classical quotient at maximal length

The native degree $(a,b,i,j,k)$ counts two dotted Taylor degrees and three theta multiplicities. At length $Y=a+b+i+j+k$ each letter has degree one. The two dotted letters are odd and the three scalar letters are even. All are $Q_0$-closed, where $Q_0$ is the classical differential. At length $Y-1$ one double letter replaces two linear ones. Its variation inserts their graded commutator into the trace. Two equal odd letters give their square with the native coefficient one. Two equal even letters require no exchange relation. Thus exchanging adjacent linear letters with their graded sign preserves the class, including inside a product of traces. Conversely these substitutions span the whole classical image at this length.

Here is a finite-colour proof that restriction $\rho_C$ to traceless diagonal matrices is an isomorphism on this quotient. First polarize the letters into separately labelled matrices, temporarily allowing traces. In this multilinear component a product of traces modulo the exchanges is specified by a partition of the labels into blocks. This spans because permutations contract the defining colour lines and their cycles give the traces. For odd inputs one may multiply each polarized matrix by its own auxiliary odd variable, apply the ordinary multilinear identities and extract the ordered product of the auxiliary variables. Polarization and graded symmetrization recover the specified repeated species over the rationals.

On diagonal matrices, the trace product sums all colour assignments constant on each block. Möbius inversion on partitions replaces it by the sum over assignments with **distinct** colours on distinct blocks. For $m$ blocks, let $X_1,\ldots,X_m$ be their matrix products in the polarized calculation. The inverse combination is

$$
\sum_{\substack{\sigma\in S_m\\\mathrm{permutations}}}
\operatorname{sgn}(\sigma)
\prod_{(i_1\,\ldots\,i_h)\,\in\,\mathrm{cycles}(\sigma)}
\operatorname{Tr}(X_{i_1}\cdots X_{i_h}).
$$

Indeed a cycle on a specified set of $h$ blocks occurs $(h-1)!$ times with sign $(-1)^{h-1}$. On diagonal inputs this alternating weight cancels every noninjective colour assignment. For $m>N$ the same sum vanishes identically on $N$ colours by the antisymmetrizer on $m$ defining colour lines. For $m\le N$ the distinct-colour sums for different partitions have disjoint nonempty monomial supports. They give a basis on both sides. Finally each unrestricted matrix splits into its traceless part and its scalar trace. The exchange relations ignore the scalar part, with the graded sign for odd scalars. Projection to trace zero splits off the same free scalar factors on both sides. This proves the claim at finite $N$, including all finite trace identities.

For pure dotted weights, an unrestricted diagonal colour can contain neither letter, one of the two letters, or their product. A colour type of odd parity can occur only once in a permutation-invariant occupation vector. With $x,y$ recording the two weights, the complete colour character is

$$
\sum_{\substack{0\le k\le N\\\mathrm{paired\ colours}}}(xy)^k
 +(x+y)\sum_{\substack{0\le k<N\\\mathrm{paired\ colours}}}(xy)^k
 +xy\sum_{\substack{0\le k<N-1\\\mathrm{paired\ colours}}}(xy)^k
 =(1+x)(1+y)\sum_{\substack{0\le k<N\\\mathrm{paired\ colours}}}(xy)^k.
$$

Removing the two trace generators divides by $(1+x)(1+y)$. Thus pure dotted maximal cohomology occurs exactly at equal degrees $p,p$ with $0\le p<N$, with multiplicity one. On a traceless diagonal the last colour is minus the sum of the first $N-1$. The coefficient of the first $p$ interleaved pairs of independent odd entries in $S^p$ is $p!\det(I_p+\mathbf1\mathbf1^{\mathsf T})=p!(p+1)$, where $\mathbf1$ is the column of $p$ ones. At $p=5$ this gives $720$.

## All correction freedoms

At incoming order $r$ the degree at six colours is $(5-r,5-r,r,r,r)$. Nonnegative dotted degrees give $0\le r\le5$. The target length at this degree is $10+r$, its maximal length. Every outgoing residual from a cochain already at maximal length exceeds the next maximum by one. Every positive-order incoming image at any of these maximal targets has zero Cartan restriction by the repository's pagewise Cartan-image theorem. Injectivity at the classical page therefore implies injectivity on every page and zero incoming rank. This uses the full formal quantum differential and its marked-product comparison assumed in the pinned theorem. [Pagewise restriction theorem and hypotheses](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

In the table, the first three dimensions are the native cochain dimensions at lengths $8+r,9+r,10+r$. The next three columns give the maximal classical cohomology, the rank of $Q_0$ from the middle, and its kernel dimension.

| $r$ | $8+r$ | $9+r$ | $10+r$ | diagonal | rank | middle kernel |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1577 | 566 | 95 | 1 | 94 | 472 |
| 1 | 387004 | 146128 | 23647 | 11 | 23636 | 122492 |
| 2 | 8423219 | 3347116 | 563838 | 508 | 563330 | 2783786 |
| 3 | 33192955 | 13827840 | 2424459 | 6150 | 2418309 | 11409531 |
| 4 | 26310783 | 11474582 | 2100165 | 14002 | 2086163 | 9388419 |
| 5 | 2843495 | 1299867 | 249624 | 3647 | 245977 | 1053890 |

For a fixed classical parent $O_0$ at order $r$, let $O_s$ be its correction at step $1\le s\le r$. With $Q_i$ the native coefficient of quantum order $i$, the next equation is

$$
Q_0O_s=-\sum_{\substack{1\le i\le s\\\mathrm{quantum\ orders}}}Q_i O_{s-i}.
$$

The right side represents the obstruction in the maximal target at grade $r-s$. Every earlier image there vanishes, so its vanishing on the obstruction page gives a classical primitive for every choice of the earlier corrections. The new homogeneous freedom is the entire middle kernel in row $r-s$. The affine dimensions, before dividing out exact changes and with the leading cochain fixed, are consequently

$$
0,\quad472,\quad122964,\quad2906750,\quad14316281,\quad23704700
\qquad(r=0,1,2,3,4,5).
$$

The cochain count uses symmetric-group characters with exact removal of colour traces. A separate calculation uses the Weyl alternant, enumerates all 374 letter contents independently, and computes diagonal invariants by colour occupations. At $r=0$ the actual $95$ by $566$ matrix was also constructed entry by entry. Adjoining $S^5$ to 94 image columns has determinant $-1$. Independent signed exchanges give 88 primitives supported on one source word and six supported on two. The two kernel constructions each give 472 independent vectors. [Complete inventory](data/inventory.json) · [Independent dimension calculation](data/count-review.json) · [Original matrix, integral inverse and free coordinates](data/terminal-chart.json.gz) · [Independent primitive checks](data/terminal-review.json)

## An actual flavour-singlet fifth source

Let $\phi_i$ be the linear scalar with flavour $i=1,2,3$ and $\psi^j$ the complementary two-theta letter with its native epsilon orientation. Write $D_i{}^j=\operatorname{Tr}(\phi_i\psi^j)$ and let $T_{i_1\ldots i_h}$ be the symmetric polarization of $\operatorname{Tr}(\phi^h)$. Contracting with the invariant alternating tensor $\epsilon^{ijk}$ in the native flavour order gives a polynomial of degree $(0,0,5,5,5)$ and length 14.

$$
\epsilon^{i_1i_2i_3}\epsilon^{j_1j_2j_3}\epsilon^{k_1k_2k_3}
\epsilon^{l_1l_2l_3}
T_{i_1j_1k_1}\,T_{i_2j_2k_2l_1}\,
T_{i_3j_3k_3l_2m}\,D_{l_3}{}^m .
$$

The off-diagonal $Q_0D_i{}^j$ vanish and the three diagonal variations agree by trace cyclicity. The trace contribution contracts the last alternating tensor with the two symmetric slots $l_2,l_3$, giving zero. Thus the polynomial is a classical cycle. A traceless diagonal specialization, with the odd diagonal entries proportional to one exterior generator, gives its coefficient $-18000$. Direct expansion of the four alternating tensors and a separate determinant evaluation give the same integer. This nonzero restriction excludes a classical boundary. The source has no incoming positive order because both dotted degrees vanish. All five outgoing obstructions land at the maximal targets proved above. It therefore reaches the fifth page, where its map to $[S^5]$ is zero. [Native variations and explicit diagonal inputs](data/terminal.json)

## Reproduction

Run the commands in this directory with python-flint installed, `scratch` set to a fresh directory and `production` set to the native checkout. [Pinned native library](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118)

~~~sh
python -B inventory.py --colours 6 --power 5 --out "$scratch/inventory.json"
python -B maximal.py --colours 6 --target 5 5 0 0 0 --out "$scratch/fibres.json"
python -B review_counts.py --inventory "$scratch/inventory.json" --fibres "$scratch/fibres.json" --out "$scratch/count-review.json"
python -B fifth_power.py --repository "$production" --inventory "$scratch/inventory.json" --chart "$scratch/terminal-chart.json.gz" --out "$scratch/terminal.json"
python -B review_terminal.py --chart "$scratch/terminal-chart.json.gz" --terminal "$scratch/terminal.json" --out "$scratch/terminal-review.json"
~~~
