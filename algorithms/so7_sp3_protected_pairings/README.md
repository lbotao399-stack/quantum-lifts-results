# Protected two-point pairings of $SO(7)$ and $Sp(3)$

For the scalar $\Phi=\phi^1(0)$, the two groups give the following three registered off-diagonal coefficients. A tuple lists powers inside the ordinary defining traces of one operator. The denominator is the $q/2$ power of the two-point coefficient of $\operatorname{tr}\Phi^2$ in the same group, where $q$ is the total scalar degree. The column operator is radially conjugated.

| $q$ | Row | Column | Weyl prediction | $SO(7)$ Wick result | $Sp(3)$ Wick result |
|---:|---|---|---:|---:|---:|
| 4 | $(2,2)$ | $(4)$ | $13/21$ | $13/21$ | $13/21$ |
| 6 | $(2,4)$ | $(6)$ | $325/588$ | $325/588$ | $325/588$ |
| 8 | $(4,4)$ | $(2,6)$ | $645/686$ | $645/686$ | $645/686$ |

## Complete scalar charge spaces

At dotted-first charge $(0,0,q,0,0)$ both dotted and both spectator-flavour degrees vanish. A Taylor letter has positive degree and each odd Taylor coordinate occurs at most once. Hence the only letter is $\phi^1(0)$ and the only possible length is $q$. There is no classical boundary at length $q-1$. An order-$r$ incoming source has dotted degrees $(-r,-r)$, while the outgoing target has spectator-flavour degrees $(-r,-r)$. Every $r\geq 1$ is excluded. The physical state with energy $q$, first scalar charge $q$ and zero spin saturates the half-BPS bound. These flat-space holomorphic trace products are chiral primaries. Their Hermitian form pairs them with their radial adjoints and includes all multitrace mixing at this charge. The half-BPS Ward identity transports this protected form from free fields, with the common scalar normalization carried by the denominator. [Gomis and Okuda, §2 and Appendix D](https://arxiv.org/abs/0906.3011) · [Baggio, de Boer and Papadodimas, half-BPS Ward identities](https://arxiv.org/abs/1203.1036)

The three compact Cartan coordinates $x_1,x_2,x_3$ give the paired eigenvalues $\pm i x_1,\pm i x_2,\pm i x_3$, with one additional zero eigenvalue for $SO(7)$. The Weyl group permutes the coordinates and reverses their signs independently. Its invariant polynomials are the symmetric polynomials in the three squares. Newton identities identify the three independent generators with the defining traces of degrees $2,4,6$. Writing $t$ for the variable that counts scalar degree gives

$$
\frac{1}{(1-t^2)(1-t^4)(1-t^6)}
\equiv 1+t^2+2t^4+3t^6+4t^8 \pmod {t^9}.
$$

Thus the registered basis spans every charge from zero through eight. The independent positive Gram pivots have multiplicities $1,2,3,4$ at the four positive even degrees. [Full matrices and pivots](review.json)

## Cartan prediction

Under the root-coroot map for the dual pair, the two squared root lengths have ratio two and the coupling transforms as $\tau\mapsto-1/(2\tau)$. On these Cartan coordinates the isometry in the chiral-primary dictionary acts by a common scalar in defining-trace coordinates, up to their Weyl group. The restriction of each trace of degree $2k$ is $2(-1)^k(x_1^{2k}+x_2^{2k}+x_3^{2k})$. Its image is consequently the same trace times the $2k$-th power of the common scalar. There is no admixture of a degree-four or degree-six multitrace with the same total degree, since the restrictions of the trace monomials are independent. The radial ratios in the table cancel the common scalar and its conjugate. [Root-coroot and polynomial dictionary, §2](https://arxiv.org/abs/0906.3011)

In the protected Gaussian integral, reduction to the complex Cartan multiplies the measure by the squared modulus of the product of positive roots. For $SO(7)$ this product in the three coordinates is

$$
x_1x_2x_3(x_1^2-x_2^2)(x_1^2-x_3^2)(x_2^2-x_3^2).
$$

For $Sp(3)$ the three axis roots are doubled. Their factor $2^3$ cancels between the integral and its vacuum value. The displayed polynomial is the alternating determinant with exponents $(5,3,1)$. Multiplying it by a trace shifts an exponent by the trace degree with coefficient $2(-1)^k$. In the Gaussian form two distinct monomials are orthogonal. For occupation $(u,v,w)$ its factorial weight relative to the vacuum is $u!v!w!/(5!3!1!)$. Antisymmetry gives the same permutation factor in numerator and denominator. Applying these operations to every trace product gives the registered matrices. [Calculation](predict.py) · [Predictions fixed before the direct contractions](REGISTRATION.md)

## Native contractions

The $SO(7)$ calculation expands a generic $7\times7$ skew matrix in its 21 upper-triangular entries. The independent $Sp(3)$ calculation expands a complex symplectic matrix in the defining representation as

$$
\begin{pmatrix} A&B\\ C&-A^{\mathsf T}\end{pmatrix},
\qquad B=B^{\mathsf T},\qquad C=C^{\mathsf T}.
$$

The three blocks have $9+6+6=21$ coordinates. Each generator has disjoint matrix-entry support from the others. Under the defining Hermitian trace form all 21 orthogonal-group generators have squared norm two. In the symplectic algebra the six diagonal coordinates in $B,C$ have squared norm one and the other fifteen have squared norm two. Relative to the propagator of a norm-two coordinate, a norm-one coordinate has twice the contraction. Thus an exponent $m$ in a monomial contributes $m!$ or $2^m m!$, respectively, when paired with the same conjugate monomial. Multiplication in each trace retains the order of every matrix entry.

The two native expansions give $168$ for the quadratic two-point coefficient after its common propagator is factored out. Their three different off-diagonal numerators give

$$
\frac{17472}{168^2}=\frac{13}{21},\qquad
\frac{2620800}{168^3}=\frac{325}{588},\qquad
\frac{748984320}{168^4}=\frac{645}{686}.
$$

Across the four matrices $1+3+6+10=20$ upper-triangular entries agree in each group. The defining-matrix programs use the full colour spaces and the inverse Hermitian metric. [Orthogonal coefficients](so7.json) · [Symplectic coefficients](sp3.json) · [Native implementation](native.py)

From this directory, run with Python 3.

~~~sh
python3 -B verify.py > /tmp/so7-sp3-protected-pairing-review.json
cmp /tmp/so7-sp3-protected-pairing-review.json review.json
~~~
