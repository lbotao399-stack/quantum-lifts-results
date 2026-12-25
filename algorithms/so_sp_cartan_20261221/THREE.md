# Independent group integration

## From the determinant to a Cartan average

Take an orthonormal triple $h_1,h_2,h_3$ of Hermitian Cartan directions in the defining trace form $B$. The orthonormal frame evaluates the ratio in the [radial calculation](RADIAL.md). Haar measure $dg$ has mass one. Consider the polynomial

$$
F(x_1,x_2,x_3)=\int_G
\det\big[B(x_i,\operatorname{Ad}_g h_j)\big]^2\,dg .
$$

The determinant has three rows and three columns. The Wick pairing against a commutator contracts the bracket of two conjugated Cartan directions. It is zero. Thus $F$ is harmonic. It is an $SL_3$ singlet. Since the scalar quotient has dimension one and $\det T(h)=1$, its value at the triple $h$ fixes $F=F(h)[\det T]$.

For a $3\times3$ coordinate matrix $Z$, differentiating the two alternating products gives

$$
\det(\partial_Z)(\det Z)^2=24\det Z,\qquad
\det(\partial_Z)\det Z=6 .
$$

For each $g$, restricting the three colour inputs to its orthonormal frame gives $\det(Z Z^{\mathsf T})=(\det Z)^2$. Thus, with the same free covariance removed,

$$
144=\langle F,\det T\rangle_0
=F(h)\|[\det T]\|_0^2,\qquad
\frac{\|[\det T]\|_0^2}{\|T_{11}\|_0^6}
=\frac{18}{(\dim G)^3 F(h)} .
$$

This method never uses the five trace words.

## The three orientation patterns

For $SO(2n+1)$ and $Sp(n)$ take the paired axes of the [scalar comparison](../so7_sp3_protected_pairings/README.md). The matrix $A$ of the Cartan projection of $\operatorname{Ad}_g$ has row $i$ and column $j$ given by the corresponding two-by-two block of $g$. In the real group the entry is its determinant. In the compact symplectic group the block has first row $(z,w)$ and second row $(-\bar w,\bar z)$, and the entry is $|z|^2-|w|^2$. The two expressions are respectively the difference and sum of the two diagonal products of the block. This follows by multiplying against the skew plane generator or the diagonal Cartan generator and dividing by its squared norm.

Put the column labels in the order $112233$. For each ordered string of six row labels take the mean of the product of its six matrix entries with these columns. Weyl sign changes force an even number of occurrences of each label. Row and column permutations leave three possibilities when each of three labels occurs twice on either side.

| Row string | Number among the 90 strings | Coefficient in $F(h)$ | $SO(7)$ mean | $Sp(3)$ mean |
|---|---:|---:|---:|---:|
| `112233` | 6 | $6$ | $667/2910600$ | $173/748440$ |
| `112323` | 36 | $-18$ | $151/8731800$ | $61/3742200$ |
| `122331` | 48 | $12$ | $13/4365900$ | $13/3742200$ |

The coefficient column comes from expanding the two determinants. Fix the first permutation and sum over the relative permutation. Its cycle types are the identity, three transpositions and two three-cycles.

## Exact Haar projector

[three.py](three.py) uses all $11!!=10395$ pairings of twelve fundamental positions. For the orthogonal group an invariant tensor is a product of metrics over its pairs. The odd-dimensional volume tensor cannot occur singly at even degree. For the symplectic group take products of the alternating form, with the sign of the permutation listing the oriented pairs. These tensors span by the first fundamental theorem for the classical groups. For the two pairings $p,q$, overlay the pairs and count the loops $c(p,q)$. Closing each cycle gives the Gram matrix

$$
G_{pq}=
\begin{cases}
(2n+1)^{c(p,q)},&SO(2n+1),\\
(-1)^6(-2n)^{c(p,q)},&Sp(n).
\end{cases}
$$

In the second row reversing an oriented pair changes both signs. For a loop of $2k$ edges, choose the first pairing as consecutive positions and the second shifted by one around the loop. The shifted listing is odd, and $J^{2k}=(-1)^k1$, giving $(-1)^{k+1}2n$. This proves the sign including loops of size two.

With the invariant tensors as columns of $V$, the orthogonal projector is $V W V^\dagger$ for any matrix satisfying $G W G=G$, where $G=V^\dagger V$. Indeed the result is the identity between all vectors in the span and vanishes on its orthogonal complement. Haar averaging is precisely this projector.

For one fixed pairing, the multiset of half-loop lengths for a second pairing is a partition of six. The stabiliser is transitive on each of these eleven sets. [angular.py](angular.py) counts all sets explicitly and acts with $G$ on vectors constant on each set. The resulting eleven-by-eleven matrix is $M$. For the fixed pairing's unit column $e$ solve $M w=e$ over rational functions in the defining dimension. For singular specialisations solve $M^2w=Me$ exactly. Transport this column by permutations to obtain $W$. It commutes with $G$ since both are permutation invariant and each orbit is symmetric under exchange of the two pairings, so their product is symmetric. This gives the required $G W G=G$.

For the real group the pair tensors are independent once there are six different fundamental labels. For the symplectic group six different paired axes suffice. Assigning these labels to the tested pairing isolates it. At symplectic ranks $3,4,5$ the reduced systems have ranks $7,9,10$ and the separate rational solutions give the same finite results as the simplified formulas. The verification also solves the systems at ranks six and seven.

For $SU(N)$ conjugation averages equal the $U(N)$ averages. Pairing six fundamentals with six duals gives permutations in $S_6$. The loops are cycles of a relative permutation and the Gram entries are $N^{c(p,q)}$. The same calculation works with the eleven conjugacy classes. Use traceless diagonal directions $(1,-1,0,0)$, $(1,1,-2,0)$ and $(1,1,1,-3)$ with zeros appended. Their squared lengths multiply to $2\cdot6\cdot12=144$. The two determinants are each alternated on both sides, so the contraction is divided by $(3!)^2\,144^2$. The reduced ranks at $N=4,5,6,7$ are $9,10,11,11$.

The resulting first values are

$$
F_{SO(7)}(h)=\frac{16}{14553},\quad
F_{Sp(3)}(h)=\frac{59}{51975},\quad
F_{SU(4)}(h)=\frac{13}{3150}.
$$

[verify.py](verify.py) checks the identity $F(h)(\dim G)^3\|[\det T]\|_0^2/\|T_{11}\|_0^6=18$ by rational cancellation for each entire family.

## The first difference

The [two-direction theorem](TWO.md) and transposition of Haar measure handle every moment using at most two distinct axes on one side. Thus all moments below degree six agree. In degree six the remaining three patterns above have orthogonal minus symplectic values

$$
\frac{(4n+1)(-4,2,-1)}
{n^2(n-2)(n-1)(n+1)(n+2)(2n-3)(2n-1)(2n+1)^2(2n+3)(2n+5)} .
$$

For an arbitrary matrix of scalar sources $Z$ let $Z_{I,J}$ be its submatrix on increasing triples of rows and columns. Contracting the six positions gives

$$
\begin{aligned}
&\int_{SO(2n+1)}\frac{(\operatorname{Tr}(Z^{\mathsf T}A))^6}{6!}\,dg
-\int_{Sp(n)}\frac{(\operatorname{Tr}(Z^{\mathsf T}A))^6}{6!}\,dg\\
&=\frac{F_{SO(2n+1)}(h)-F_{Sp(n)}(h)}{144}
\sum_{\substack{I,J\subseteq\{1,\ldots,n\}\\\text{three-element index sets}}}
\det(Z_{I,J})^2 .
\end{aligned}
$$

Indeed the factorial denominators of the three monomial types are $8,2,1$, respectively. The coefficients of a squared determinant are $1,-2,2$. This also explains why a rank-two source misses the entire new difference at degree six.
