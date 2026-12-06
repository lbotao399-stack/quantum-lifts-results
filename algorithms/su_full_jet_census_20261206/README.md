# Full-jet census through level 30 for SU(3) and level 28 for SU(4)

The two files enumerate every ordinary native charge, length and charge-conjugation parity in the domain of [L-B06](../../research-roadmap/unified/MILESTONES.md#l-b06). The five degrees count the two dotted Taylor orders followed by the three theta multiplicities. A dotted degree contributes three units and a theta degree two units to the physical level $j=2(E+J_L)$. The relative alphabet omits the undifferentiated ghost. Each remaining letter consumes at least one native degree, so the sum of all five degrees bounds the cochain length $Y$. Both parities $C=-1,+1$ occur in the manifest, including empty sectors. The length-zero unit is included. All translations are retained. [Native letters and conjugation](../charge_fibre_discovery_20261205/README.md) · [Scope](../../research-roadmap/SCOPE.md)

The manifest fixes the calculation before the cohomology calculation on this domain. Its row counts include empty cochain spaces. The five geometric series count ordinary charges independently at each level. Recording the total degree as well gives the number of allowed lengths. Each level count equals the number of distinct admissible rows in the corresponding file. [Three colours](data/su3-blocks.csv.gz) · [Four colours](data/su4-blocks.csv.gz) · [Level counts and SHA-256 hashes of both expanded files](data/domain.json)

~~~sh
python3 -B frontier.py --verify data
~~~

## One flavour and at most one dotted jet

Take each of the three scalar flavours and both dotted directions. The table counts ordinary native blocks and all their classes. A proper product has at least two positive-degree factors. Translations are the images of the two holomorphic derivatives from the preceding native degrees. The last column is the positive-degree quotient by their sum. [Rational bases and identities](data/scalar-axes.json) · [Independent minors and dimensions](data/scalar-axes-review.json)

| Group | Resolved blocks | Nonempty blocks | Cohomology, including the unit | Proper products | Translations | Intersection | Quotient |
|---|---:|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 2224 | 193 | 469 | 438 | 120 | 108 | 18 |
| $SU(4)$ | 1948 | 178 | 883 | 837 | 198 | 180 | 27 |

For flavour one and the first dotted direction the allowed letters are $\phi_1$, its first Taylor coefficient $\partial_+\phi_1$, and the first gaugino jet $\lambda_+$. A cochain with one dotted degree contains exactly one of the last two. The native generating-letter differential gives

$$
Q_0\phi_1=Q_0\lambda_+=0,\qquad
Q_0(\partial_+\phi_1)=\lambda_+\phi_1-\phi_1\lambda_+ .
$$

Each colour contraction is a multitrace. The marked letter occupies a single trace. Cyclicity gives

$$
Q_0\operatorname{Tr}(\phi_1^k\partial_+\phi_1)
=\operatorname{Tr}(\phi_1^k\lambda_+\phi_1)
-\operatorname{Tr}(\phi_1^{k+1}\lambda_+)=0 .
$$

Thus the differential vanishes on the entire cochain space in each of these degrees and lengths. There are no incoming classical boundaries. Every representative is the image of the same closed expression at stable rank. In the native order $(a,b,i,j,k)$, the dotted degrees are $a,b$ and the theta degrees are $i,j,k$. The allowed relative correction orders satisfy $-\min(a,b)\le r\le\min(i,j,k)$. On these axes both endpoints are zero, so all these classes survive formally at every order. [Native charge shifts](../charge_fibre_discovery_20261205/README.md)

For $SU(N)$ the scalar traces have independent degrees $2,\ldots,N$. The characteristic polynomial of a traceless $N$-by-$N$ matrix and Newton's identities reduce every higher trace to those degrees. Applying the same polynomial inside the trace that contains the marked letter leaves

$$
\operatorname{Tr}(\phi_1^k\partial_+\phi_1),\qquad
\operatorname{Tr}(\phi_1^k\lambda_+),\qquad 1\le k\le N-1 .
$$

Multiplying these traces by monomials in the scalar generators spans the two marked spaces. On diagonal traceless matrices the checker expands every proposed basis element as an integral polynomial in the independent diagonal entries. Its indicated coefficient minor is nonzero modulo $1000003$ in every nonempty block. These polynomials therefore give independent native classes over the rationals. The checker also expands both sides of every finite-colour relation and applies the native differential and charge conjugation separately to every stable trace word. Since each trace product contains at most one odd letter, reversal gives conjugation parity $(-1)^Y$. [Cayley–Hamilton reduction](scalar_axes.py) · [Independent expansion and native closure](review_scalar_axes.py)

The translation of $\operatorname{Tr}(\phi_1^s)$ is $s\operatorname{Tr}(\phi_1^{s-1}\partial_+\phi_1)$. Different scalar monomials have disjoint derivative supports because forgetting the mark recovers the source monomial. Translating a product remains a proper product, and translating a single generator gives its marked generator with nonzero coefficient. For example at theta degree twelve the stable scalar, dotted-scalar and gaugino spaces have dimensions $21,42,56$. The complete finite dimensions are $3,4,4$ for $SU(3)$ and $7,12,12$ for $SU(4)$. Their coefficient determinants modulo $1000003$ are respectively $(373248,14025,56100)$ and $(972870,367469,617552)$.

From this directory use Python with python-flint and the [pinned production source](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164) as `production`.

~~~sh
python -B scalar_axes.py --verify data/scalar-axes.json
python -B review_scalar_axes.py --repository "$production" --verify data/scalar-axes-review.json
~~~
