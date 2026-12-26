# The full normal character on an instanton orbit

[Fixed bundle](ORBITS.md) · [Mass insertion](GEOMETRY.md) · [Root product](SHORT.md)

Consider the punctured fixed orbit of [(29)](ORBITS.md) when $k=n_\alpha pq$. Use $s=pE$, $t=qF$, $h=s+t$, $v=\alpha\cdot u=-h$ on $H$. The tangent character below is for the smooth framed **$G$**-bundle, including directions leaving the root group.

## The two fibres

On the root doublet the framing weights are $x,x-h$. In the monomial basis the internal weights for the equivariant bundle are $x-iE-jF$, $0\le i<p$, $0\le j<q$. Indeed the compensating change of basis carrying the original data to their transform acts on the monomial by the inverse of this character. In the equivariant monad at the origin the middle term has the framing plus two copies of the internal space shifted by $-E,-F$. The outside terms have the internal weights unshifted and shifted by $-E-F$. This also follows by requiring equivariance of the two matrix multiplications and $I,J$ in [the matrix description](ORBITS.md#stable-and-costable-data). The fibre character at zero is therefore
$$
 e^x+e^{x-h}-(1-e^{-E})(1-e^{-F})
 \sum_{\substack{0\le i<p,\ 0\le j<q\\\text{monomials}}}
 e^{x-iE-jF}
 = e^{x-s}+e^{x-t}.
$$
In other words the fibre homomorphism at zero has torus parameter $u+s\alpha^\vee$ up to the root reflection. The common framing shift of the doublet is immaterial. On any representation of $G$ this computes the character by restriction to the root group and its commuting torus.

The tangent space is $H^1$ of the adjoint bundle twisted by minus the line at infinity, with $H^0,H^2$ zero, as in [Braverman–Finkelberg–Nakajima, §2.2](https://arxiv.org/abs/1406.2381). Vanishing follows by restricting successive negative twists to the framed line and using Serre duality. Subtract the equivariant Euler characteristic of the trivial framed bundle with the same twist, which is zero. Contributions at infinity cancel by the framing and the twist has weight zero at the origin. Fixed point localization on the projective plane gives
$$
 \operatorname{ch}_H T X
 =
 \frac{\chi_{\rm ad}(u)-\chi_{\rm ad}(u+s\alpha^\vee)}
 {(1-e^{-E})(1-e^{-F})}.
\tag{30}
$$
Here $\chi_{\rm ad}$ denotes the adjoint character. The rotation weights remain independent on $H$.

## Root strings

The Cartan terms and roots orthogonal to $\alpha$ cancel. Pair each root $\beta$ of positive Cartan integer $m_\beta=\beta\cdot\alpha^\vee$ with its reflection $s_\alpha\beta$. Put $b=\beta\cdot u$. Their contribution to the **numerator** is
$$
 e^b+e^{b+m_\beta h}-e^{b+m_\beta s}-e^{b+m_\beta t}
 = e^b(1-e^{m_\beta s})(1-e^{m_\beta t}).
$$
Dividing gives precisely the list of tangent weights
$$
 b+iE+jF,\qquad 1\le i\le m_\beta p,\qquad 1\le j\le m_\beta q .
\tag{31}
$$
The dimension is $pq$ times the sum of the positive Cartan integers squared. This equals $2h^\vee n_\alpha pq$ by the trace form, where $h^\vee$ is the dual Coxeter number. The axial root $\alpha$ has $m_\alpha=2$. Its weights are $iE+jF$ for $1-p\le i\le p$, $1-q\le j\le q$. Only this rectangle contains a zero or a weight $F$, each once. Indeed all other rectangles retain a nonzero character in the perpendicular framing variables.

For clarity, the nonaxial counts per **short** $\alpha$ are

| Algebra | $m_\beta=1$ | $m_\beta=2$ | $m_\beta=3$ | Dimension divided by $pq$, including the axis |
|---|---:|---:|---:|---:|
| $F_4$ | 8 | 6 | 0 | 36 |
| $G_2$ | 2 | 0 | 2 | 24 |

Thus the two roots in the last column of Cartan integers in $G_2$ alone supply $18pq$ tangent directions. Counting these as unit pairings would change the residue.

## Differentiate the Euler numerator

In the pole coefficient, the denominator is the product of all weights except the orbit zero. The numerator has a factor $M+w$ for **every** weight $w$. At $M=-F$ the derivative removes the factor for $w=F$. On the axial rectangle we get
$$
 \frac{\prod_{(i,j)\ne(0,1)}(iE+(j-1)F)}
 {\prod_{(i,j)\ne(0,0)}(iE+jF)}
 =
 \prod_{i=1-p}^{p}\frac{iE-t}{iE+t}
 =\frac{t-s}{s+t}.
$$
Both products on the left use the full axial ranges above. The $i=0$ term is $-1$. All opposite nonzero indices cancel except the unpaired endpoint $p$.

Fix a nonaxial $\beta$ with positive pairing. The product telescopes in $j$ to
$$
 \prod_{i=1}^{m_\beta p}
 \frac{b+iE}{b+iE+m_\beta t}.
$$
Now pair $\beta$ with $-s_\alpha\beta$, of the same positive pairing and value $-b-m_\beta h$. Its product runs in the opposite direction, leaving
$$
 \frac{(b+m_\beta s)(b+m_\beta t)}{b(b+m_\beta h)}
 =
 \left(1+\frac{m_\beta s}{b}\right)
 \left(1+\frac{m_\beta s}{-b-m_\beta h}\right).
$$
These two factors are exactly the two lines in $W_\alpha(s)$, since sign reversal of a root leaves its factor unchanged. This pairing has no fixed point off the axis. It treats all root strings, including Cartan integer three.

Finally $2Z_k^\varphi/(e^2-\mu^2)$ at $\mu=e$ equals $-\partial_M Z_k^\varphi(-F)/e$. The coefficient of $1/(v+h)$ is therefore
$$
 \left.\frac{s-t}{e(s+t)} W_\alpha(s)\right|_{v=-h}.
$$
On this wall $W_\alpha(s)=W_\alpha(t)$ by the same pairing. The factor $s-t$ changes sign on exchange. This gives the smooth-orbit term in [(25)](GEOMETRY.md).
