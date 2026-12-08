# Full-jet census through level 30 for SU(3) and level 28 for SU(4)

**Second-order continuation, 2026-12-07.** Both formerly unresolved maps into the three-colour length-nine diagram $(3,3,3,3)$ have rank zero. The second reverse Taylor identity and its complete source exclusion protect all 64 components. The additional $6+1=7$ classes give the full-window lower bound $8596746+7=8596753$. The earlier counts and unresolved-channel inventories below remain their historical inputs; the wider degree-twelve targets still require separate certificates. [Exact proof, native replay and all-order scope](../su3_second_reverse_ward_20261207/README.md)

The two files enumerate every ordinary native charge, length and charge-conjugation parity in the domain of [L-B06](../../research-roadmap/unified/MILESTONES.md#l-b06). The five degrees count the two dotted Taylor orders followed by the three theta multiplicities. A dotted degree contributes three units and a theta degree two units to the physical level $j=2(E+J_L)$. The relative alphabet omits the undifferentiated ghost. Each remaining letter consumes at least one native degree, so the sum of all five degrees bounds the cochain length $Y$. Both parities $C=-1,+1$ occur in the manifest, including empty sectors. The length-zero unit is included. All translations are retained. [Native letters and conjugation](../charge_fibre_discovery_20261205/README.md) · [Scope](../../research-roadmap/SCOPE.md)

The manifest fixes the calculation before the cohomology calculation on this domain. Its row counts include empty cochain spaces. The five geometric series count ordinary charges independently at each level. Recording the total degree as well gives the number of allowed lengths. Each level count equals the number of distinct admissible rows in the corresponding file. [Three colours](data/su3-blocks.csv.gz) · [Four colours](data/su4-blocks.csv.gz) · [Level counts and SHA-256 hashes of both expanded files](data/domain.json)

~~~sh
python3 -B frontier.py --verify data
~~~

## Exact cochain and finite-colour identity dimensions

| Group | All native blocks | Empty | Nonempty | Blocks with finite-colour identities | Finite cochain dimension | Identity dimension |
|---|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 172270 | 77010 | 95260 | 86525 | 1831486776 | 14036231161 |
| $SU(4)$ | 121682 | 54781 | 66901 | 52664 | 1637572463 | 1370805391 |

Each row of the two tables gives the stable trace dimension, the dimension at finite colour and their difference at the specified native charge, length and charge-conjugation parity. [Three colours](data/su3-cochains.csv.gz) · [Four colours](data/su4-cochains.csv.gz) · [Expanded file hashes](data/cochains.json)

At length $Y$, let $\sigma$ permute the adjoint factors. First retain the scalar endomorphism in each defining-matrix slot. Schur–Weyl decomposition identifies the invariant endomorphisms with one matrix algebra for each partition $\lambda$ of $Y$ with at most $N$ rows. On this algebra $\sigma$ acts by conjugation in its real orthogonal representation. Writing $\chi_\lambda$ for its character, the ordinary trace on the matrix algebra is $\chi_\lambda(\sigma)^2$. Composing with transpose sends a matrix $B$ to $\rho_\lambda(\sigma)B^{\mathsf T}\rho_\lambda(\sigma)^{\mathsf T}$. Its trace on matrix units is $\operatorname{Tr}(\rho_\lambda(\sigma)^2)=\chi_\lambda(\sigma^2)$. Sum each trace over the stated partitions. At $N\ge Y$ every partition contributes.

To remove the scalar endomorphisms, retain a subset of the permutation cycles and multiply by $(-1)$ for each removed cycle. Native charge conjugation negates the transpose on every traceless slot, supplying $(-1)^Y$ to the transpose trace. The two conjugation multiplicities are half the sum and half the difference of the resulting ordinary and twisted characters after the graded permutation average. Trace contractions span the finite invariant space by polarization in the defining and dual indices. Its dimension subtracted from the stable dimension therefore counts all finite-colour identities, also at fixed conjugation parity. [Finite-colour spanning argument](../charge_fibre_discovery_20261205/README.md#finite-colour-relations)

For a cycle of length $k$, the sign of a fermionic letter is $\epsilon=(-1)^{k-1}$. The two commuting Taylor variables are $z_+,z_-$, and $t_1,t_2,t_3$ record the three theta degrees. A letter with an even number of theta indices is fermionic. Summing all allowed letters in this cycle gives

$$
\epsilon\left(
\frac{(1+\epsilon t_1^k)(1+\epsilon t_2^k)(1+\epsilon t_3^k)}
{(1-z_+^k)(1-z_-^k)}-1\right).
$$

The subtracted constant removes the undifferentiated ghost. Multiply these factors over cycles, extract the native charge, and average over the permutations. The constructor uses integer polynomial shifts and symmetric-group character recursion. The checker extracts characters from the alternant, computes the stable twisted trace by counting square roots of the permutation $\sigma^2$, and expands the five single-variable series separately. All $172270+121682=293952$ rows agree. Reversing the literal traces and reducing in their archived polynomial bases independently gives both parities on 36 three-colour and 18 four-colour blocks. [Constructor](cochain_dimensions.py) · [Independent checker](review_cochain_dimensions.py) · [Review receipt](data/cochains-review.json)

The classical differential increases length by one and preserves the native charge and conjugation parity. At 366 nonempty three-colour blocks and 339 four-colour blocks both adjacent cochain spaces vanish. Their exact cohomology dimensions sum to 930 and 1806 respectively. If finite-colour and stable cochains have equal dimension at outgoing length $Y+1$, the derivative of a lift of any finite-colour cycle belongs to the zero identity space. The lifted trace is therefore closed at stable rank. This excludes fortuity in 17806 nonempty three-colour blocks and 18518 nonempty four-colour blocks. [Bounds by level](data/character-bounds.json) · [Adjacent-space calculation](character_bounds.py)

With the pinned native source as `production`, the full checks are

~~~sh
python -B cochain_dimensions.py --repository "$production" --verify data
python -B review_cochain_dimensions.py --repository "$production" --verify data/cochains-review.json
python -B character_bounds.py --verify data/character-bounds.json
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

## One dotted direction at every derivative order

Keep the first dotted coordinate $z$ and the first scalar flavour $\theta_1$ of the native superfield $\Psi$. Set the other coordinates to zero. At $\theta_1=0$, $\Psi$ has zero constant term in $z$, and $\partial_{\theta_1}\Psi$ is the scalar jet series including $\phi_1$. The unchanged Taylor-coefficient differential on this charge face is

$$
Q_0\Psi=\Psi^2,\qquad
Q_0\partial_{\theta_1}\Psi=[\Psi,\partial_{\theta_1}\Psi],\qquad
Q_0\partial_z\Psi=(\partial_z\Psi)\Psi+\Psi\,\partial_z\Psi .
$$

The positive dotted ghost modes are the alternating cochain inputs from $\mathfrak{sl}_N[z]/\mathfrak{sl}_N$. The scalar modes are the symmetric inputs from $\mathfrak{sl}_N[z]$. The three identities give the relative Lie algebra differential, with constant colour invariance imposed. At each fixed dotted degree and scalar count these polynomial cochains are finite dimensional. Theorem B of Fishel, Grojnowski and Teleman applies in each such weight. For the invariant polynomials $\operatorname{Tr}(X^d)$ of degrees $2\le d\le N$, its two generators are the following native traces. Here $[z^r]$ extracts a Taylor coefficient, and all evaluations are at $\theta_1=0$.

$$
\begin{array}{c|c|c|c}
\text{trace representative}&\text{dotted degree}&\text{scalar count}&\text{length}\\ \hline
[z^r]\operatorname{Tr}((\partial_{\theta_1}\Psi)^d),\quad r\ge0
    &r&d&d\\
[z^{r-1}]\operatorname{Tr}((\partial_z\Psi)(\partial_{\theta_1}\Psi)^{d-1}),\quad r\ge1
    &r&d-1&d
\end{array}
$$

The first family generates a polynomial algebra, the second an exterior algebra. In the second row, the ghost of dotted degree $i$ enters with coefficient $i$ from $\partial_z$. Substitution of the three differential identities and graded cyclicity give zero for both traces. The theorem gives spanning and independence after complexification. The traces and differential are rational, so the same bases work over the rationals. Every basis product lifts by the same expression to stable colour. In these native charges both endpoints of the correction interval are zero, hence every class is permanent. [Theorem B and its two cocycles, p. 182](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n1-p05.pdf#page=8)

Trace reversal gives conjugation parity $(-1)^Y$ at total length $Y$. Proper products contain at least two factors. Holomorphic translation sends each coefficient $[z^k]$ of either series to $(k+1)[z^{k+1}]$. It preserves factor count and is injective on positive-degree polynomials in the even and odd modes. Indeed, for a largest occupied mode in any generator family, the coefficient of its raised mode in the derivative is a nonzero integer times the partial derivative with respect to the original mode. This argument also holds for the exterior partial derivative. The translation kernel therefore consists of constants. Modulo proper products and translations only the initial modes of the two families remain.

| Group | Endpoint | Registered blocks | Cohomology including unit | Proper products | Translations | Intersection | Positive quotient |
|---|---:|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 30 | 8692 | 6739 | 6534 | 3834 | 3648 | 18 |
| $SU(4)$ | 28 | 7124 | 8353 | 8079 | 4368 | 4122 | 27 |

Both dotted directions and all three scalar flavours enter the counts. Shared axes and the unit enter once per group. Above level 16, the charges with at least two dotted degrees contribute $6060$ and $7206$ permanent classes. For each charge, subtracting the incoming rank and the cohomology from the independently computed unsigned cochain character gives the outgoing rank at every length and parity. At the terminal length it is zero. [Trace monomials and finite and stable boundary ranks](data/one-direction-census.json)

Evaluation at traceless diagonal jets kills every boundary. Polarizing the odd letters gives determinants of their coefficient vectors. The 196 three-colour and 169 four-colour nonzero minors verify independence in every nonempty cohomology sector up to relabelling. Through level 16 the analytic representatives pair invertibly with all 334 and 451 native cohomology duals on these faces. All adjacent ranks, product dimensions and translation dimensions there agree with the full-jet archives. [Native and Cartan checks](data/one-direction-review.json)

~~~sh
python -B current_algebra.py --verify data/one-direction-census.json
python -B review_current_algebra.py --repository "$production" --census data/one-direction-census.json --verify data/one-direction-review.json
~~~

## Complete classical cohomology through level 16

Each archive gives the stable trace basis, its finite-colour quotient, the classical differential, closed representatives and duals against the complete boundary. The counts include the unit once for each group. Both conjugation parities and both dotted directions enter at every allowed charge and length. [Three-colour certificates](data/su3-through16.zip) · [Four-colour certificates](data/su4-through16.zip)

| Group | Registered blocks | Nonzero cohomology blocks | Cohomology dimension | Proper products | Translations | Intersection | Positive quotient | Fortuitous quotient |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 8484 | 1962 | 13064 | 12234 | 4346 | 3621 | 104 | 0 |
| $SU(4)$ | 8484 | 1985 | 20796 | 19393 | 6026 | 4856 | 232 | 0 |

Antisymmetrizing $N+1$ defining-colour slots gives integral identities. After graded cyclic reduction, their rational rank equals the difference between the stable and finite characters for each letter content. Independently, evaluate the proposed basis on integer traceless matrices, polarizing each repeated odd letter with exterior coefficients. The evaluation matrix has the full character rank, and the displayed quotient coordinates give every evaluated trace exactly. The checker then differentiates every trace letter by letter. In each conjugation sector it verifies closure, annihilation of the full incoming differential by the duals, identity pairing on the representatives, and equality of the adjacent ranks plus the cohomology dimension with the character. Evaluation of the same duals on stable cycles surjects onto finite cohomology in every block. [Antisymmetrizers](trace_identities.py) · [Native construction](low_levels.py) · [Independent verifier](review_low_levels.py)

Enumerating all pairs of positive-degree classes and both total derivatives gives the two image spaces. Their intersection is counted once. Removing the unit gives

$$
13064-1-12234-4346+3621=104,\qquad
20796-1-19393-6026+4856=232.
$$

At level 16 itself, the three-colour dimension is $5481+1959-1830=5610$. The four-colour dimension is $9243+2838-2595=9486$. Every class at this level is a sum of proper products and translations. The last positive-degree quotient in the checked interval occurs at level 12 for three colours and level 14 for four colours. [Three-colour level counts](data/su3-through16-review.json) · [Four-colour level counts](data/su4-through16-review.json)

~~~sh
for n in 3 4
do
  python -B low_levels.py --repository "$production" --colours "$n" --through 16 --out "$scratch/su$n.zip"
  cmp "$scratch/su$n.zip" "data/su$n-through16.zip"
  python -B review_low_levels.py --repository "$production" --archive "$scratch/su$n.zip" --colours "$n" --through 16 --out "$scratch/su$n-review.json"
  cmp "$scratch/su$n-review.json" "data/su$n-through16-review.json"
done
~~~

## Perturbative fate through level 16

For native degrees $(a,b,i,j,k)$, the physical level is $3(a+b)+2(i+j+k)$. Across the complete charge chain, the largest possible order is $\min(a,b)+\min(i,j,k)$. Six times this bound is at most the physical level. Through level 16 the 507 chains per group therefore require orders zero, one or two. The respective numbers of chains are $389,106,12$. All finite-colour identities and both conjugation parities enter. [Pinned quantum action and degree shifts](../charge_fibre_discovery_20261205/README.md#corrections-and-boundaries)

| Group | Classical dimension | Sum of raw $Q_1$ ranks | Sum of raw $Q_2$ ranks | Chosen nonzero first corrections | Chosen nonzero second corrections | Permanent dimension |
|---|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 13064 | 9716 | 29 | 4727 | 465 | 13064 |
| $SU(4)$ | 20796 | 13912 | 29 | 7072 | 833 | 20796 |

For every displayed classical representative $X_0$, the certificate gives the allowed corrections $X_1,X_2$ of the same conjugation parity. At each existing grade they solve

$$
Q_0 X_0=0,\qquad Q_0 X_1=-Q_1 X_0,\qquad Q_0 X_2=-Q_2 X_0-Q_1 X_1.
$$

Every classical basis vector at every grade thus extends to a total cycle. To recover the full freedom, take the leading coefficient of any total cycle, subtract the lifts of its classical class and the total differential of a primitive of the remaining classical boundary, and repeat at the next grade. The finite grade interval exhausts this procedure. Both induced differentials have rank zero. [Three-colour matrices and lifts](data/su3-quantum-through16.zip) · [Four-colour matrices and lifts](data/su4-quantum-through16.zip)

Native integer contractions and a separate pairwise and triple trace implementation agree on the finite maps. Both check descent from every stable trace, commutation with conjugation and nilpotence in the complete finite spaces. The trace calculation also constructs the total differential at each degree. Its rational rank equals the sum of the diagonal classical ranks at that degree. This independently excludes any lost pair of classes. [Calculation and trace replay](filtered_levels.py) · [Verified dimensions and archive hashes](data/quantum-through16-review.json)

~~~sh
for n in 3 4
do
  python -B filtered_levels.py --repository "$production" --classical "data/su$n-through16.zip" --colours "$n" --through 16 --implementation native --out "$scratch/su$n-quantum.zip"
  cmp "$scratch/su$n-quantum.zip" "data/su$n-quantum-through16.zip"
  python -B filtered_levels.py --repository "$production" --classical "data/su$n-through16.zip" --colours "$n" --through 16 --implementation trace --verify "data/su$n-quantum-through16.zip"
done
~~~

## Complete classical and perturbative cohomology at level 17

At each rank, level 17 adds 150 ordinary charges and 2508 length and conjugation-parity blocks. Every finite-colour class is the image of a stable trace cycle. The two holomorphic translations and all proper products span the cohomology. Counting their intersection once gives

$$
SU(3):\quad 9426+3390-3258=9558,\qquad
SU(4):\quad 16776+5268-4980=17064.
$$

The 606 nonzero three-colour blocks and 636 nonzero four-colour blocks carry explicit representatives and covectors annihilating the full incoming boundary. The complete archives through level 17 can be recovered from the preceding level and these increments. [Three-colour increment](data/su3-level17.zip) · [Four-colour increment](data/su4-level17.zip) · [Three-colour independent review](data/su3-through17-review.json) · [Four-colour independent review](data/su4-through17-review.json)

Of the 108 perturbative charge chains per group, 72 admit only the classical differential, 30 admit order one and six admit order two. The grade bound above gives $6r\le17$ for any allowed order $r$. Each raw rank below is summed over the complete finite-colour maps. The correction counts give the number of basis representatives with a nonzero chosen correction at that order.

| Group | Raw first-order rank | Raw second-order rank | First corrections | Second corrections | Permanent classes |
|---|---:|---:|---:|---:|---:|
| $SU(3)$ | 13548 | 48 | 4422 | 869 | 9558 |
| $SU(4)$ | 21072 | 48 | 7588 | 1359 | 17064 |

For every representative, the corrections solve the coupled equations in its conjugation sector. Independently expanding the trace contractions gives the same finite maps. In every total degree the rational rank of the full differential equals the sum of its classical diagonal ranks. Both induced ranks vanish. The cumulative permanent dimensions are $13064+9558=22622$ and $20796+17064=37860$. [Three-colour lifts](data/su3-quantum-level17.zip) · [Four-colour lifts](data/su4-quantum-level17.zip) · [Rank totals and archive hashes](data/quantum-level17-review.json)

~~~sh
for n in 3 4
do
  python -B level_extension.py --base "data/su$n-through16.zip" --extension "data/su$n-level17.zip" --colours "$n" --level 17 --out "$scratch/su$n-through17.zip"
  python -B review_low_levels.py --repository "$production" --archive "$scratch/su$n-through17.zip" --colours "$n" --through 17 --out "$scratch/su$n-through17-review.json"
  cmp "$scratch/su$n-through17-review.json" "data/su$n-through17-review.json"
  python -B filtered_levels.py --repository "$production" --classical "data/su$n-level17.zip" --colours "$n" --level 17 --implementation native --out "$scratch/su$n-quantum17.zip"
  cmp "$scratch/su$n-quantum17.zip" "data/su$n-quantum-level17.zip"
  python -B filtered_levels.py --repository "$production" --classical "data/su$n-level17.zip" --colours "$n" --level 17 --implementation trace --verify "data/su$n-quantum-level17.zip"
done
~~~

## Classical cohomology through total Taylor degree eight

The total Taylor degree counts both dotted orders and all three theta multiplicities, with weight one for each. At fixed degree, polarize the Taylor slots by giving each slot a distinct label. The classical differential splits the labels between the two factors of the native superfield product. Relabelling therefore commutes with the differential. It also commutes with trace identities, projection to finite colour, charge conjugation and multiplication.

To recover an ordinary charge, symmetrize the labels of each dotted coordinate and antisymmetrize the labels of each theta coordinate. In characteristic zero the signed average over each such permutation group is an idempotent. Applying it to an exact sequence preserves exactness. Thus cohomology, the image from stable rank, and the span of proper products are all recovered by the same projection. For products one first distributes the distinct labels between the factors in every possible way. This spans the multilinear part of every product.

In the ordinary weight character of a partition, each dotted coordinate adds a horizontal strip and each theta coordinate adds a vertical strip. With two dotted and three theta coordinates the surviving partitions have third row of length at most three. The numbers of partitions at degrees zero through eight are

$$
1,1,2,3,5,7,11,15,22.
$$

At each degree, the native charges selected in the certificate give a square character matrix of determinant $+1$ or $-1$. Solving this matrix separately at every trace length and conjugation parity fixes all the multiplicities. The independent calculation evaluates the signed trace of each permutation cycle and decomposes it with ordinary symmetric-group characters. It also checks all 150 ordinary weights of physical level 17 against the native trace complex. [Strip coefficients](schur_characters.py) · [Character reconstruction](schur_census.py) · [Signed-cycle check](review_schur_census.py)

| Group | Ordinary weights | Registered blocks | Cohomology | Image from stable rank | Proper products | Positive dimension modulo products |
|---|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 1287 | 19734 | 74438 | 74438 | 72539 | 1898 |
| $SU(4)$ | 1287 | 19734 | 118735 | 118735 | 115451 | 3283 |

The last column removes the single unit. Holomorphic translations are included in that column wherever they survive the product quotient. The degree bound reaches some charges at physical level 24. [Three-colour multiplicities](data/su3-schur8.json) · [Four-colour multiplicities](data/su4-schur8.json) · [Three-colour review](data/su3-schur8-review.json) · [Four-colour review](data/su4-schur8-review.json)

At each rank seven additional charges, together with all their proper factors and translation predecessors, supply the native input. Each new column is verified on traceless colour matrices. [Three-colour input](data/su3-schur8-native.zip) · [Four-colour input](data/su4-schur8-native.zip)

~~~sh
for n in 3 4
do
  python -B weight_columns.py --repository "$production" --colours "$n" --base "data/su$n-through16.zip" \
    --weight 6 2 0 0 0 --weight 5 3 0 0 0 --weight 4 4 0 0 0 --weight 3 0 4 1 0 \
    --weight 5 0 2 1 0 --weight 2 0 3 3 0 --weight 4 3 1 0 0 \
    --scratch "$scratch/su$n-columns" --out "$scratch/su$n-native.zip"
  cmp "$scratch/su$n-native.zip" "data/su$n-schur8-native.zip"
  python -B schur_census.py --colours "$n" --maximum 8 --extra "data/su$n-schur8-native.zip" --verify "data/su$n-schur8.json"
  python -B review_schur_census.py --repository "$production" --certificate "data/su$n-schur8.json" --control "data/su$n-level17.zip" --verify "data/su$n-schur8-review.json"
done
~~~

## Complete level 18 and Cartan restriction

At each rank the 196 ordinary charges form 39 orbits under the two dotted and three flavour permutations. The resulting 3510 blocks include every trace length and both charge-conjugation parities. In the three largest representative charges, the Taylor characters give the classical dimension and the proper-product dimension. For those charges the certificates exhibit a basis from lower-level products and translations. For the other 36 representatives they give the finite trace complexes, cycles and boundary-annihilating covectors. Each of the 12 permutations commutes with the classical letter differential and transports the two translations. The sign for permuting theta indices is retained on every letter. [Three-colour archive](data/su3-level18.zip) · [Four-colour archive](data/su4-level18.zip) · [Signed trace transport](orbit_level.py)

| Group | Nonzero blocks | Proper products | Translations | Intersection | Classical dimension | Cartan rank |
|---|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 819 | 16159 | 5873 | 5703 | 16329 | 16329 |
| $SU(4)$ | 840 | 30299 | 9609 | 9305 | 30603 | 30603 |

All classes have stable lifts. The two dressing spaces have joint dimensions

$$
16159+5873-5703=16329,\qquad 30299+9609-9305=30603.
$$

Restrict each representative to traceless diagonal Taylor coefficients. After clearing its denominator, select a square matrix of coefficients of commuting and exterior monomials. Each determinant is nonzero modulo $1000003$, so the columns are independent over the rationals. For the three largest charges, the independent upper bound on the translation rank subtracts the relations from the two commuting translations of the common predecessor. It equals the minor lower bound in every sector. The independent replay expands sorted monomials with their exterior signs, checks all selected determinants, and recovers the ordinary-charge inventory directly. [Three-colour minors](data/su3-level18-cartan.json.gz) · [Four-colour minors](data/su4-level18-cartan.json.gz) · [Dressing determinants](review_cartan_dressings.py) · [Full replay](review_orbit_level.py)

For native degrees $(a,b,i,j,k)$ the order-$r$ target is $(a+r,b+r,i-r,j-r,k-r)$ and its length is $Y+1-r$, where $Y$ is the source length. Physical level is conserved. The 133 charge chains have maximal orders $0,1,2,3$ with multiplicities $83,38,11,1$, respectively. For the classical cohomology $E_1$ the table gives an injective Cartan restriction $\rho_C$ on every target. The pagewise Cartan theorem for the formal supercharge, with its marked quantum product, gives $\rho_C d_r=0$ for the differential on page $r$. Inductively,

$$
E_r=E_1
\quad\Longrightarrow\quad
\operatorname{im}d_r\subseteq\ker(\rho_C|_{E_r})=0
\quad\Longrightarrow\quad E_{r+1}=E_1 .
$$

Thus all 46932 classes at level 18 are permanent. At order three the sole chain connects $(0,0,3,3,3)$ to $(3,3,0,0,0)$. Even after imposing conjugation there are source and target dimensions $28\to2$ at three colours and $46\to2$, $130\to1$ at four colours. The Cartan argument gives rank zero in all three cases. Including lower levels gives $22622+16329=38951$ and $37860+30603=68463$ permanent classes. [Pagewise theorem and hypotheses](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md) · [Three-colour review](data/su3-level18-review.json) · [Four-colour review](data/su4-level18-review.json)

~~~sh
for n in 3 4
do
  python -B orbit_level.py solve --repository "$production" --colours "$n" --level 18 \
    --base "data/su$n-through16.zip" --schur "data/su$n-schur8.json" --max-words 2400 \
    --scratch "$scratch/su$n-native" --out "$scratch/su$n-level18.zip"
  cmp "$scratch/su$n-level18.zip" "data/su$n-level18.zip"
  python -B cartan_minors.py --repository "$production" --archive "data/su$n-level18.zip" \
    --verify "data/su$n-level18-cartan.json.gz"
  python -B review_orbit_level.py --repository "$production" --colours "$n" --level 18 \
    --archive "data/su$n-level18.zip" --base "data/su$n-through16.zip" --schur "data/su$n-schur8.json" \
    --minors "data/su$n-level18-cartan.json.gz" --verify "data/su$n-level18-review.json"
done
~~~

## Perturbative survival through Taylor degree eight

Polarize the $q$ Taylor slots at fixed length and conjugation parity. Restriction to traceless diagonal fields commutes with slot permutations. Its kernel on classical cohomology is therefore a representation of the permutation group on $q$ letters. In characteristic zero it is a direct sum of irreducible representations. Projecting to ordinary Taylor charge takes each summand to a space of nonnegative dimension. A single injective charge with positive projection coefficient rules out that summand of the kernel. [Strip coefficients](schur_characters.py)

For $0\le q\le8$, all $1+1+2+3+5+7+11+15+22=67$ diagrams visible in two dotted and three theta coordinates have such a charge. The one-direction and level-18 minors supply all but seven supplemental weight tests. Their 16 additional minors per rank detect 44 classes at three colours and 66 at four colours. Signed permutation characters reproduce each positive projection coefficient. Thus restriction is injective in every ordinary Taylor weight of these degrees. [Three-colour witnesses](data/su3-schur8-cartan.json) · [Four-colour witnesses](data/su4-schur8-cartan.json) · [Coefficient and minor replay](cartan_taylor.py)

An order-$r$ image has Taylor degree $q-r$. At every Cartan-injective target, the pagewise restriction theorem makes its incoming image vanish. The next target page is a subspace of the previous one and still injects. For $q\le8$ every outgoing map also ends in this region. All $74438$ three-colour and $118735$ four-colour classes are permanent. Among these, $37559$ and $55767$ lie above physical level 18. [Pagewise restriction theorem and hypotheses](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

At physical level $j=2q+a+b$, where $a,b$ are the dotted degrees, $q\le\lfloor j/2\rfloor$. Hence every perturbative differential through physical level 19 has target degree at most eight. The same bound gives $d_2=0$ through level 21 and $d_3=0$ through level 23 at both ranks. The charge-by-charge counts in the certificates include every allowed source.

~~~sh
for n in 3 4
do
  python -B cartan_taylor.py --repository "$production" --colours "$n" --verify "data/su$n-schur8-cartan.json"
done
~~~

## Fourth-order targets through level 27

At fixed length $Y$ and charge-conjugation parity $C$, append the Cartan coefficients of a cochain $F$ to its outgoing classical differential. The joint map sends $F$ to $(Q_0F,\rho_C F)$. Classical boundaries belong to its kernel. Consequently the dimension of the kernel of Cartan restriction on $H(Q_0)$ equals the cochain dimension minus the incoming classical rank minus the joint rank. A nonzero minor in each map gives an upper bound over the rationals. Equality of the sum of their orders with the cochain dimension proves injectivity. [Earlier level-30 joint-map calculation](../su3_coupled_rank_20261205/README.md#the-two-classical-maps) · [Native construction](cartan_target_ranks.py)

On traceless diagonal fields, charge conjugation multiplies every letter by $-1$. For a parity-$C$ cochain,

$$
\bigl(C-(-1)^Y\bigr)\rho_C F=0.
$$

When the two minors prove injectivity at all lengths, cohomology is supported on $C=(-1)^Y$. At each parity its unsigned dimension then equals $C$ times its Euler characteristic. The modular classical upper bounds at the permitted lengths sum to this exact integer, since the adjacent modular ranks cancel in the alternating sum. Each length therefore attains its upper bound over the rationals. The replay uses the same finite-colour trace bases, independently differentiates the trace words, expands their Cartan polynomials in sorted exterior monomials, and recomputes both determinants. [Determinant and parity replay](review_cartan_target_ranks.py)

| Target native charge up to permutation | Level | $SU(3)$ classical dimension and Cartan rank | $SU(4)$ classical dimension and Cartan rank |
|---|---:|---:|---:|
| $(4,4,1,0,0)$ | 26 | 53 | 61 |
| $(5,4,0,0,0)$ | 27 | 10 | 11 |

An order-four source requires at least four copies of each theta coordinate. At level 24 the unique source has target $(4,4,0,0,0)$, of Taylor degree eight. Level 25 admits no source. At level 26 the three flavour permutations of $(0,0,5,4,4)$ end in the first row. At level 27 the two dotted permutations of $(1,0,4,4,4)$ end in the second. Under the repository's pagewise Cartan theorem an incoming differential has zero restriction. Inductively no earlier page can quotient any of these targets by a nonzero incoming image. Therefore $d_4=0$ through physical level 27 at both ranks. At level 28 the charge selection permits six source weights. [Native three-colour determinants](data/su3-cartan-targets.zip) · [Native four-colour determinants](data/su4-cartan-targets.zip) · [Charge-shift and Taylor-character audit](cartan_target_support.py) · [Pagewise theorem and hypotheses](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

~~~sh
for n in 3 4
do
  python -B cartan_target_support.py --repository "$production" --colours "$n" --replay \
    --verify "data/su$n-cartan-target-support.json"
done
~~~

## Permanent products and translations at levels 19 and 20

| Group | Physical level | Ordinary charges | Independent permanent classes | Charges with complete classical cohomology |
|---|---:|---:|---:|---:|
| $SU(3)$ | 19 | 210 | 27612 | 210 |
| $SU(4)$ | 19 | 210 | 54420 | 210 |
| $SU(3)$ | 20 | 270 | 46236 | 270 |
| $SU(4)$ | 20 | 270 | 96243 | 270 |

The lower-level certificates give closed quantum representatives for every factor and every translation predecessor used here. At level $19$ these come from levels through $16$, and at level $20$ from levels through $17$. The marked product of two closed representatives is closed and has their ordinary product as its leading term. Holomorphic translations commute with the supercharge and give the two native Taylor derivatives. Thus each of the tested classical dressings has a closed completion. [Parent calculations](data/su4-through17-review.json) · [Quantum-product chain identity](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L3495)

At each charge and trace length, restrict the leading terms to traceless diagonal fields. The selected coefficient determinant is nonzero modulo $1000003$. A rational dependence on any later page would put a linear combination with nonzero Cartan image in an incoming differential, contradicting the pagewise Cartan theorem. The independent replay expands the lower representatives in exterior monomials and recomputes each determinant. It tests all $26$ dominant charges at level $19$ and all $46$ at level $20$ at both ranks. [Minor construction](cartan_level_span.py) · [Independent replay](review_cartan_level_span.py) · [Pagewise theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

The four sets are disjoint by rank and physical level. They give $27612+54420+46236+96243=224511$ independent permanent classes. In each conjugation parity the selected classes attain its signed Euler characteristic with the Cartan length sign. Cartan restriction is injective at every one of these charges. The computed dressing ranks therefore exhaust the cohomology at each length and parity, including the intersection of proper products and translations. [Counts and input hashes](data/dressed-survivors.json) · [Three-colour level 19](data/su3-level19-span.zip) · [Four-colour level 19](data/su4-level19-span.zip) · [Three-colour level 20](data/su3-level20-span.zip) · [Four-colour level 20](data/su4-level20-span.zip)

~~~sh
for n in 3 4
do
  python -B level_extension.py --base "data/su$n-through16.zip" --extension "data/su$n-level17.zip" \
    --colours "$n" --level 17 --out "$scratch/su$n-through17.zip"
  for j in 19 20
  do
    base="data/su$n-through16.zip"
    if [ "$j" = 20 ]; then base="$scratch/su$n-through17.zip"; fi
    python -B cartan_level_span.py --repository "$production" --base "$base" --colours "$n" --level "$j" \
      --scratch "$scratch/su$n-$j-spans" --out "$scratch/su$n-level$j-span.zip"
    cmp "$scratch/su$n-level$j-span.zip" "data/su$n-level$j-span.zip"
    python -B review_cartan_level_span.py --repository "$production" --base "$base" --colours "$n" --level "$j" \
      --archive "data/su$n-level$j-span.zip" --out "$scratch/su$n-level$j-span-review.json"
    cmp "$scratch/su$n-level$j-span-review.json" "data/su$n-level$j-span-review.json"
  done
done
python -B dressed_survivors.py --repository "$production" --verify data/dressed-survivors.json
~~~

## Complete unitary census through physical level 20

At three colours the charge $(1,0,3,3,2)$ has classical dimensions $2,23,119,156,81,16$ at lengths four through nine. The sum is $397$. At length seven and negative conjugation, the cochain dimension is $1506$ and the adjacent differential ranks are $763$ and $587$. Appending the Cartan coefficient functionals raises the outgoing rank to $743$, giving $1506-763-743=0$ for the Cartan kernel. The charge $(5,0,2,2,0)$ gives another $93$ Cartan-detected classes. The independent replay rebuilds $26$ and $25$ determinants from the literal trace differential. Relabelling equal trace slots in the finite-colour antisymmetrizer gives the same rational quotient as exhaustive labelled permutations on all 70 tested nontrivial contents of lengths four through six at the two ranks. [Three-colour determinants](data/su3-cartan-targets.zip) · [Trace relations](trace_identities.py) · [Independent replay](review_cartan_target_ranks.py)

With these charge tests, all 30 Taylor diagrams of degree nine inject at both ranks. The pure three-theta Cartan minors at degree ten cover the remaining physical level-20 charges. The two lower-level dressing spaces and their exact intersection give the unsigned dimensions

| Group | Level 19 | Level 20 | Cumulative through level 20 |
|---|---:|---:|---:|
| $SU(3)$ | $27450+10152-9990=27612$ | $46071+17262-17097=46236$ | $38951+27612+46236=112799$ |
| $SU(4)$ | $54102+17442-17124=54420$ | $95874+31284-30915=96243$ | $68463+54420+96243=219126$ |

All 210 ordinary charges at level 19 and all 270 at level 20 are included at both ranks. Each class is a stable product or translation with a closed completion and independent Cartan image. The exact fortuitous quotient and the quotient by products and translations both vanish at these two levels. [Three-colour level-20 ranks](data/su3-level20-span-review.json) · [Four-colour level-20 ranks](data/su4-level20-span-review.json) · [Complete charge tally](data/dressed-survivors.json)

For an order-$r$ map, remove each source whose whole cohomology admits closed completions and each target with injective Cartan restriction. In both windows this excludes $d_1,d_2,d_3$ through physical levels $22,24,26$, respectively. At $SU(3)$ level 30 the ten derivative-free fourth-order sources have closed completions. The three remaining sources have dotted degrees $(2,0),(1,1),(0,2)$ and theta degrees $(4,4,4)$. Their targets have dotted degrees $(6,4),(5,5),(4,6)$ and zero theta degrees. Every two-row diagram detected by $(6,4)$ occurs at $(5,5)$, whose full Cartan kernel vanishes. Thus all thirteen fourth differentials at level 30 vanish. The six dotted and flavour permutations of the level-29 source $(1,0,5,4,4)$ remain in this calculation. [Three-colour fourth-order sources and targets](data/su3-cartan-target-support.json) · [Four-colour calculation](data/su4-cartan-target-support.json)

## The four-colour level-19 census and Taylor summands

At $SU(4)$ charge $(1,0,3,3,2)$ the six nonzero classical dimensions in increasing trace length are $2,25,191,377,302,76$. Their sum is $973$. At length seven and negative charge conjugation the classical cochain dimension is $3199$. The incoming rank minor has order $1335$, and the joint outgoing differential and Cartan minor has order $1864$ and determinant $517325$ modulo $1000003$. The kernel bound is $3199-1335-1864=0$. Literal trace variation and exterior-monomial evaluation give zero kernel at every length and both parities, using 26 determinants in total. [Certificate and independent replay](data/su4-cartan-targets.zip)

All $30$ Taylor diagrams of total degree nine now occur in a four-colour charge with injective Cartan restriction. Consequently the $210$ ordinary charges at physical level 19 have exact classical cohomology. The product and translation determinants give

$$
54102+17442-17124=54420.
$$

Every class has a stable lift and a closed perturbative completion. The cumulative dimension through level 19 is $68463+54420=122883$. At Taylor degree nine an order-$r$ differential for $r>0$ has target degree at most eight. In the opposite direction an incoming image has zero Cartan restriction on its page. These two facts give $161759+180656=342415$ permanent classes at degree nine, or $461150$ through degree nine. Cartan targets alone exclude the first, second and third differentials through levels $21,23,25$. The complete derivative-free sources below extend each exclusion by one level. [Dressing and intersection ranks](data/su4-level19-span-review.json) · [Cartan witnesses and charge enumeration](data/su4-cartan-target-support.json)

At each trace length and conjugation parity, the kernel of restriction in the polarized Taylor complex is a representation of the symmetric group. If an irreducible summand occurred in that kernel, every ordinary weight whose tableaux detect that diagram would have a kernel. Thus one injective weight certifies the entire summand even in other weights that also contain unresolved diagrams. Distinct diagrams give linearly independent Cartan images. In the certified summand, only lengths with conjugation parity $(-1)^Y$ contribute to cohomology, where $Y$ counts letters. Its dimension at each parity is the signed cochain index multiplied by that parity. Solve for these two indices using the signed permutation characters. The square character matrices have determinant $1$ at both degrees and ranks. Strip tableaux recover the two original indices at every registered charge. If each possible outgoing target of a charge also injects, the detected subspace there survives every perturbative page. [Character inversion and reconstruction](schur_survivors.py)

| Group | Total Taylor degree | Detected diagrams | Registered ordinary charges | Dimension proved inside these charges | Permanent classes proved |
|---|---:|---:|---:|---:|---:|
| $SU(3)$ | 9 | 30 of 30 | 715 | 187798 | 187798 |
| $SU(3)$ | 10 | 25 of 42 | 1001 | 184590 | 184590 |
| $SU(4)$ | 9 | 30 of 30 | 715 | 342415 | 342415 |
| $SU(4)$ | 10 | 20 of 42 | 960 | 447206 | 447206 |

Together with degrees zero through eight, the disjoint degree ranges prove at least $74438+187798+184590=446826$ permanent classes at three colours and $118735+342415+447206=908356$ at four colours. The counts use each rank's registered physical endpoint. [Three-colour diagram multiplicities](data/su3-schur-survivors.json) · [Four-colour diagram multiplicities](data/su4-schur-survivors.json)

At three colours a fifth differential requires at least five copies of every theta coordinate. Through physical level 30 the only source charge is $(0,0,5,5,5)$, with target $(5,5,0,0,0)$. The target has $1+8+7+1=17$ classical classes and injective Cartan restriction. Its incoming fifth differential therefore vanishes under the pagewise Cartan theorem. Every higher order would require physical level at least $36$. [The 26 target determinants](data/su3-cartan-targets.zip) · [Complete charge shifts](data/su3-cartan-target-support.json) · [Pagewise theorem and hypotheses](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

~~~sh
for n in 3 4
do
  python -B schur_survivors.py --repository "$production" --colours "$n" --verify "data/su$n-schur-survivors.json"
done
~~~

## Derivative-free sources and the fourth differential at level 28

At physical level $j=28$ an order-four source has at least four of each of the three theta degrees. The two dotted orders must both vanish. The six allowed source charges are the three permutations each of $(6,4,4)$ and $(5,5,4)$. Decompose each ordinary charge into the flavour representations of all 24 dominant triples at this level. Interlacing patterns and the alternating Weyl formula agree on every multiplicity. There are 23 contributing triples at $(6,4,4)$ and 24 at $(5,5,4)$. [Three-colour contributions by spin](data/su3-bmn-sources.json) · [Four-colour contributions by spin](data/su4-bmn-sources.json)

| Group | Ordinary flavour | Cohomology dimensions at spin labels $2J=0,1,2,3,4,5,6$ | Total |
|---|---|---|---:|
| $SU(3)$ | $(6,4,4)$ | $30,116,209,239,193,97,18$ | 902 |
| $SU(3)$ | $(5,5,4)$ | $30,121,220,256,212,115,25$ | 979 |
| $SU(4)$ | $(6,4,4)$ | $276,1096,1951,1925,1052,263,23$ | 6586 |
| $SU(4)$ | $(5,5,4)$ | $286,1167,2127,2149,1221,331,33$ | 7314 |

The classical boundary and graviton ranks are inputs from the published Fortuity computation on full noncommuting colour matrices. At each spin its table gives the cochain dimension, cohomology and rank of graviton products modulo incoming boundaries. Starting at spin zero with zero outgoing rank, subtract the outgoing rank and cohomology from the cochain dimension to recover the incoming rank. This becomes the outgoing rank at the next spin. Adding the graviton rank to the incoming rank recovers the joint boundary and product rank. At length 11 of the four-colour $(5,5,4)$ charge this gives

$$
346355-171422-172784=2149,\qquad
172784+2149=174933,\qquad
171422+174933=346355 .
$$

In the last equality both ranks are lower bounds over the rationals and the outgoing differential kills the joint space. Their sum is the exact finite-colour dimension. The same saturation holds at each spin of all six sources. The check here independently reconstructs ordinary cochain dimensions from the repository's two conjugation characters, tests the column indices, and compares every lower-level cohomology dimension through level 16 with its native lifted basis. The large highest-weight minors are taken from the published calculation. [Three-colour input and method](https://github.com/davidsd/fortuity-ai/blob/4256f207986029540060fb44dd494746828f65ce/data/su3/bmn_hw_cohomology_j30.meta.json) · [Four-colour input and method](https://github.com/davidsd/fortuity-ai/blob/4256f207986029540060fb44dd494746828f65ce/data/su4/bmn_hw_cohomology_j28.meta.json) · [Reconstruction](bmn_sources.py)

Each product factor is a classical cycle of type $u_n,v_n,w_n$ with $n$ at most the number of colours. The largest factor level is 10 at three colours and 12 at four. Literal variation annihilates all 52 and 107 generator components, respectively. Every class in their native factor blocks has a closed perturbative completion by the lower-level calculation. The marked product of these completions is closed and has the required ordinary product as its leading term. A positive-order incoming map to zero dotted degrees would require negative dotted degrees. Thus the $3(902+979)=5643$ and $3(6586+7314)=41700$ source classes survive, and all six fourth differentials at each rank vanish. Together with the lower physical levels this gives $d_4=0$ through level 28. [Native lower-level corrections](data/quantum-through16-review.json) · [Quantum-product identity](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L3495)

The same reconstruction covers every derivative-free charge in the two registered windows. At four colours the product ranks saturate every column. At three colours the sole quotient has spin label five, highest weight $(7,4,4)$, and multiplicity $5-4=1$. Its representative is R-007. The pinned rational correction equations extend it through the last allowed order four. Flavour rotations commute with the supercharge, so all $(3+1)(0+1)(3+0+2)/2=10$ components of this representation survive. [Identification of R-007 modulo products and boundaries](https://github.com/davidsd/fortuity-ai/blob/4256f207986029540060fb44dd494746828f65ce/data/su3/dmk_o330_hw.meta.json) · [All four correction equations](https://github.com/lbotao399-stack/quantum-lifts-results/blob/d7f5f88bc17ba457654cc00d00fc412c778e4064/algorithms/su3_coupled_rank_20261205/README.md#extension-through-the-last-allowed-order)

| Group | Through physical level | Ordinary derivative-free charges | Multi-graviton classes, including the unit | R-007 components in the quotient | Permanent classes |
|---|---:|---:|---:|---:|---:|
| $SU(3)$ | 30 | 816 | 123619 | 10 | 123629 |
| $SU(4)$ | 28 | 680 | 408181 | 0 | 408181 |

At level 20 the independent Cartan product determinants reach every derivative-free cohomology dimension at each length. The resulting Cartan ranks are 3819 and 12192 across all 66 charges. At levels above 20 the derivative-free classes have total Taylor degree above ten. Their dimensions, 115758 and 386478, can therefore be added to the earlier bounds through degree ten without overlap. [Three-colour product determinants](data/su3-level20-span.zip) · [Four-colour product determinants](data/su4-level20-span.zip)

~~~sh
upstream=https://raw.githubusercontent.com/davidsd/fortuity-ai/4256f207986029540060fb44dd494746828f65ce
for n in 3 4
do
  j=30
  if [ "$n" = 4 ]; then j=28; fi
  curl -fsSL "$upstream/data/su$n/bmn_hw_cohomology_j$j.json" -o "$scratch/su$n-bmn.json"
  python -B bmn_sources.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --colours "$n" --verify "data/su$n-bmn-sources.json"
done
~~~

## Closed Taylor descendants above degree ten

The forward Taylor shear replaces one theta derivative by a specified dotted derivative, using the divided-jet coefficient and exterior sign of the native action. Every coefficient of the supercharge anticommutes with it. In the fan kernel all input fields have the same odd coordinate. Translating their dotted positions by this common odd-coordinate-dependent displacement translates each output position by the same displacement, since its affine coefficients sum to one. The derivative in the odd shear parameter gives the anticommutator. Applying any sequence of forward shears to a closed completion therefore gives a closed completion of its classical Taylor descendant. [Native shear, kernel identity and divided-jet action](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_classical_ranks/bmn_return/README.md)

At fixed total Taylor degree and letter number, polarization decomposes the classical complex into Schur diagrams. Specializing to three odd directions detects precisely the diagrams of width at most three. Their transposes are the three-row flavour diagrams in the derivative-free census. Every Taylor vector in each such summand is generated from its derivative-free part by forward shears and ordinary dotted and flavour rotations. Indeed, the reverse shears kill the derivative-free part. Commuting one reverse shear through a product of forward shears gives even rotations, whose commutators with forward shears are forward shears. The generated subspace is therefore invariant under the full *classical* linear Taylor algebra. In each irreducible covariant tensor representation it contains the entire representation. The polarization multiplicity space is carried along identically. [Classical polarization and finite-colour trace identities](#the-four-colour-level-19-census-and-taylor-summands)

To count a charge, transpose the source diagram and remove one vertical strip for each dotted direction, of sizes equal to the two dotted orders. Evaluate the flavour character of every remaining diagram at the three theta degrees. This calculation agrees with adding the five Taylor strips in the native order at every registered charge. For every letter number, apply these multiplicities both to the derivative-free cochains and to their cohomology. The second count gives the dimension with closed completions. Subtracting the first from the full colour character bounds the number of remaining possible sources. [Computation](bmn_taylor_descendants.py)

For a target of native charge $(a,b,i,j,k)$ and letter number $Y$, an incoming differential of order $r$ must start at $(a-r,b-r,i+r,j+r,k+r)$ with $Y+r-1$ letters. The dotted and flavour rotations commute with the supercharge. Take the dotted-spin and flavour highest-weight multiplicities by the two Weyl alternations. In each irreducible representation, a closed source contributes zero incoming rank. The remaining source cochain multiplicity bounds the rank that can be lost at that order. Subtracting the sum of these bounds from the closed target multiplicity, with lower bound zero, gives the permanent multiplicities below. Restricting the two characters back to ordinary weights reconstructs every input. At $(1,1,3,3,3)$ the only possible incoming source is derivative-free. All $2030$ three-colour and $8131$ four-colour Taylor descendants at this charge survive.

| Taylor degree | $SU(3)$ closed | $SU(3)$ permanent lower bound | $SU(4)$ closed | $SU(4)$ permanent lower bound |
|---:|---:|---:|---:|---:|
| 11 | 221914 | 126654 | 835812 | 474650 |
| 12 | 417707 | 228517 | 1808072 | 1039939 |
| 13 | 703356 | 395743 | 1846951 | 1846951 |
| 14 | 553397 | 553397 | 202308 | 202308 |
| 15 | 47806 | 47806 | outside the registered window | outside the registered window |
| Total | 1944180 | 1352117 | 4693143 | 3563848 |

These rows include the derivative-free subspace once. Combining the disjoint degrees with the preceding Taylor-degree-ten calculation gives at least $446826+1352117=1798943$ and $908356+3563848=4472204$ permanent classes. [Three-colour ordinary charges](data/su3-bmn-taylor.json) · [Four-colour ordinary charges](data/su4-bmn-taylor.json)

~~~sh
for n in 3 4
do
  python -B bmn_taylor_descendants.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --colours "$n" --verify "data/su$n-bmn-taylor.json"
done
~~~

## All maximal-length classes and their perturbative fate

At Taylor degree $q=a+b+i+j+k$, a relative cochain with $Y=q$ letters uses only the five first Taylor coefficients. The two dotted coefficients are odd and the three scalar coefficients are even. The classical differential $Q_0$ kills all five. A predecessor of length $q-1$ has exactly one second Taylor coefficient. Its variation gives the graded commutator of the corresponding first coefficients, up to the native sign. A repeated dotted derivative gives the odd matrix square with coefficient one. The twelve degree-two variations exhaust the three scalar commutators, six mixed commutators and three dotted anticommutators, including the two squares. Inserting the second coefficient into any trace and leaving all other first coefficients in place realizes each adjacent interchange modulo boundaries. [Native differential and checks](maximal_length.py)

Temporarily retain the scalar part of each colour matrix. A trace at maximal length is now specified by its supercommuting letter monomial. A repeated odd letter in the same trace gives zero. Antisymmetrization of $N+1$ defining-colour slots vanishes at $N$ colours. Contract it with $N+1$ nonempty trace monomials. Its identity-permutation term is the product of their traces. Every other permutation joins at least two slots into a common trace. Repeating the identity reduces every product to at most $N$ nonempty traces. The graded signs follow by multiplying each odd input by its own auxiliary odd parameter and taking their ordered coefficient. [Finite-colour antisymmetrizer](trace_identities.py)

On diagonal matrices a product of $m\le N$ traces has a term with $m$ distinct occupied colours. Its monomial records the unordered multiset of the $m$ site monomials. Its coefficient, up to orientation, is the product of the factorials of the multiplicities of identical even site monomials. A repeated odd trace already squares to zero. The other terms occupy fewer colours. Starting with the largest $m$ proves independence, and the same triangular expansion spans every signed permutation orbit of diagonal monomials. Splitting off the trace of each first coefficient removes three free even and two free odd central variables on both sides. The commutator relations involve only the traceless parts. Thus restriction is an isomorphism onto the permutation invariants of the traceless diagonal coefficients. Conjugation acts there by $(-1)^q$.

For $2\le q\le N$, the single traces of the nonzero degree-$q$ supercommuting monomials are independent modulo proper products. Indeed all trace products of this total degree have at most $N$ factors, so the same distinct-colour test applies. For $q>N$, split a single trace into $N+1$ nonempty factors inside the antisymmetrizer identity. The full cycles give $(-1)^N N!$ times that trace after graded reordering. Every other term is a proper product. Each trace representative also defines a stable classical cycle before imposing the finite-colour relations. A translation preserves length and raises Taylor degree by one, so a translation into length $q$ would require $q$ letters of total degree $q-1$.

For perturbative order $r$, the target has Taylor degree $q-r$ and length $q+1-r$. The relative alphabet makes this cochain space zero. Every incoming image has zero Cartan restriction on its page. Injectivity at $Y=q$ therefore gives zero incoming image by induction on $r$. This proves permanence at all orders of the repository's formal supercharge. [Charge and length shifts](../charge_fibre_discovery_20261205/README.md#corrections-and-boundaries) · [Pagewise Cartan theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

| Group | Through level | Maximal-length parity blocks | Cochains | Classical boundaries | Permanent classes | Proper products | Generators modulo products | Unit |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 30 | 14728 | 7707442 | 7655521 | 51921 | 51882 | 38 | 1 |
| $SU(4)$ | 28 | 11086 | 27496681 | 27225209 | 271472 | 271392 | 79 | 1 |

The signed colour-orbit count and an independent cycle average over the Weyl group agree at every ordinary charge. For a cycle of length $k$, an even variable contributes $(1-t^k)^{-1}$ and an odd variable contributes $1-(-t)^k$ to its respective character, with $t$ recording that variable's degree. Removing the centre multiplies the even character by $1-t$ and divides the odd character by $1+t$. The classical, proper-product and translation dimensions agree with the archived trace and dressing calculations in all 1463 ordinary charges through level 20 at each rank. [Three-colour counts](data/su3-maximal-length.json) · [Four-colour counts](data/su4-maximal-length.json)

Above Taylor degree ten, the earlier incoming bound at $Y=q$ used sources of length $q+r-1$ at source degree $q+r$. Repeating its rotation-character calculation at this single length gives the exact overlap with its previous lower bound. The increases are $972+1560+2357=4889$ at three colours and $13412+24138=37550$ at four. Keeping all other lengths as previously certified gives at least $1798943+4889=1803832$ and $4472204+37550=4509754$ independent permanent classes in the two frozen windows. [Previous bound](#closed-taylor-descendants-above-degree-ten)

~~~sh
for n in 3 4
do
  python -B maximal_length.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --colours "$n" --verify "data/su$n-maximal-length.json"
done
~~~

## Permanent Taylor hook classes

At Taylor degree $q$, use the face with one dotted coordinate of degree $a$ and one theta coordinate of degree $q-a$. Adding its horizontal and vertical strips gives just the hooks with first row $a$ and $a+1$, each once when $0<a<q$. At $a=0$ only the column occurs. At each length and conjugation parity, subtract the preceding hook from the known face dimension. Apply this subtraction to cochains, both boundary ranks, cohomology and the image of proper products. Classical Taylor polarization preserves all five spaces. The kernel of Cartan restriction is also a Taylor subrepresentation. The native Cartan minor on the face has full cohomology rank, so neither hook can contain a copy of that kernel. [Current-algebra basis and Cartan minors](#one-dotted-direction-at-every-derivative-order)

For example, at three colours and $q=11$, the hook $(4,1,1,1,1,1,1,1)$ has cohomology multiplicities $9,9,2$ at lengths $8,9,10$. For any ordinary charge, the hook representation is the exterior power of the standard permutation representation whose degree equals the number of boxes below the first row. Restricted to the permutations within the five charge entries, the standard representation splits into the standard representations of the occupied entries and one fewer trivial directions than occupied entries. A dotted entry contributes the trivial character in exterior degree zero. A theta entry of positive size $k$ contributes the sign character in degree $k-1$. Choose the remaining exterior directions from the trivial part. This binomial coefficient agrees with successive Taylor strip addition at every charge. [Hook calculation](taylor_hooks.py)

On the one-direction face the two current-algebra traces are Taylor coefficients of the pure $d\theta_1$ component and the component with one $dz$ of $\operatorname{Tr}(d\Psi)^d$. The latter component contains $d$ cyclically equal terms. The span of products of Taylor coefficients of these differential forms is preserved by classical linear changes of supercoordinates. Its quotient in cohomology vanishes on the face, hence on both detected hooks. To complete any such class, express it in these graviton components and use the marked product. At order $n\ge1$ the kernel contains $3n$ relative odd differences. The $n+1$ contracted first differentials remove at most $n+1$ of them. A total odd Taylor derivative annihilates each relative difference, leaving degree at least $2n-1>0$ at coincidence. Thus all Taylor coefficients have closed single-graviton representatives. The quantum product gives closed completions of their products. Every incoming image has zero Cartan restriction on its page, while these hooks restrict injectively. All their classes survive. [Single-graviton and marked-product proof](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L4695) · [Pagewise restriction](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

| Group | Taylor degree | Permanent hook classes with first row at least four | Proper products among them | Further permanent classes in the derivative-free Taylor summands |
|---|---:|---:|---:|---:|
| $SU(3)$ | 11 | 155285 | 154856 | 2880 |
| $SU(3)$ | 12 | 246113 | 246113 | 4180 |
| $SU(3)$ | 13 | 136098 | 136098 | 0 |
| $SU(4)$ | 11 | 229360 | 229360 | 8640 |
| $SU(4)$ | 12 | 210588 | 210588 | 0 |

The previously counted derivative-free Taylor summands have first row at most three. Their Cartan images lie in those same summands. A combination with a nonzero wider-hook component therefore cannot be an incoming boundary, even if the perturbative differential mixes Taylor diagrams. Every wider-hook class counted here is below maximal length. At a possible source of an incoming differential, remove the cochains of these wider hooks from the earlier source bound, since their full classical cohomology admits closed completions. Applying the resulting bound at fixed dotted spin, flavour and length gives the last column. Omitting maximal-length targets from this increase accounts for the previous maximal-length calculation exactly once. The two full-window lower bounds become

$$
1803832+537496+7060=2348388,\qquad
4509754+439948+8640=4958342 .
$$

Independent multiplication of the current-algebra Hilbert factors recovers every listed hook multiplicity. It also agrees with the native Taylor calculation at all 480 hook length and parity positions of degrees one through eight at each rank. Subtracting complete rotation characters in order of decreasing highest weight reproduces the two incoming-rank gains. [Three-colour certificate](data/su3-taylor-hooks.json) · [Four-colour certificate](data/su4-taylor-hooks.json) · [Independent calculation](review_taylor_hooks.py)

~~~sh
for n in 3 4
do
  python -B taylor_hooks.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --colours "$n" --verify "data/su$n-taylor-hooks.json"
  python -B review_taylor_hooks.py --source "$scratch/su$n-bmn.json" \
    --colours "$n" "data/su$n-taylor-hooks.json"
done
~~~

## Three-colour level 21 and the last fourth-order target

At three colours the last six possible level-29 fourth differentials have source charges obtained from $(1,0,5,4,4)$ by interchanging the two dotted directions and permuting the three theta directions. The target representative is $(5,4,1,0,0)$. At length six and positive conjugation parity its cochain dimension is $2557$. The incoming and outgoing minors have orders $1229$ and $1295$. Stacking the outgoing differential with diagonal coefficient functionals gives a minor of order $1328$ with determinant $966592$ modulo $1000003$. Thus

$$
2557-1229-1295=33,\qquad 2557-1229-1328=0 .
$$

The first number counts the classes at this length. The second bounds the kernel of their restriction to the Cartan. Across all lengths and both parities the 28 checked determinants give $2+1+31+11+33+5=83$ classes and zero kernel. An incoming differential has zero Cartan restriction on its page. All six fourth maps vanish. With the previously closed sources and targets, this excludes every fourth differential through level 30 at three colours and through level 28 at four. [Native determinants](data/su3-degree10-targets.zip) · [All fourth-order charge shifts](data/su3-degree10-census.json) · [Pagewise Cartan theorem](../perturbative_cartan_targets.md)

For the level-21 charge $(1,0,3,3,3)$, the negative-parity length-seven block gives

$$
4342-1678-2389=275,\qquad 4342-1678-2664=0 .
$$

The joint determinant is $654619$ modulo $1000003$. The other lengths give $6+113+257+116+21$ classes, for a total of $788$. Each Taylor diagram occurring in this charge has zero restriction kernel throughout its isotypic component. Together with the lower-degree certificates this gives injective restriction in all 290 level-21 charges. Their outgoing maps have lower Taylor degree with injective targets. The 39 orbit representatives independently give the full proper-product and translation images. Their parents through level 18 have closed completions and stable lifts. The two images span every class, with dimensions

$$
76890+29424-29216=77098,\qquad 112799+77098=189897 .
$$

Here $29216$ is the intersection, and $189897$ is the cumulative dimension through level 21. In the full three-colour window the seven additional witness charges give 193 determinants. They detect 40 of the 42 degree-ten Taylor diagrams together with the earlier witnesses. In the detected diagrams there are $301548+318682=620230$ permanent classes. Replacing the preceding bound at degree ten gives $2348388-184590+620230=2784028$. [Dressing determinants](data/su3-level21-span.zip) · [Independent dressing ranks](data/su3-level21-span-review.json) · [Taylor characters and charge inventory](data/su3-degree10-census.json)

The finite-colour quotient can be reconstructed from coefficients of the ordered multitraces in the independent entries of traceless matrices. In each trace, multiply the entries along a closed colour path and replace its last diagonal entry by minus the sum of the other diagonal entries. Order the odd entries with their exterior sign. Select monomial rows until their rank reaches the independently computed Weyl-character dimension. A nonsingular minor modulo $1000003$ proves the rational lower bound. Solving the selected rational matrix against every trace column then fixes all finite-colour identities. The row proposals use a fixed seed. The dimension and the exact rational reconstruction determine whether the calculation succeeds. Independent full polynomial expansion and the finite-colour antisymmetrizer recover the same rational coordinates in all twelve controls, with $120$ formal multitraces and total finite dimension $94$. [Integer coefficient evaluator](trace_coefficients.cpp) · [Rational reconstruction](trace_coefficients.py) · [Three-method control](data/trace-coefficient-review.json)

Run from this directory with the pinned production checkout and a scratch directory.

~~~sh
python -B review_trace_coefficients.py --repository "$production" --verify data/trace-coefficient-review.json
python -B level_extension.py --base data/su3-through16.zip --extension data/su3-level17.zip \
    --colours 3 --level 17 --out "$scratch/su3-through17.zip"
python -B orbit_representatives.py --repository "$production" --colours 3 \
    --base "$scratch/su3-through17.zip" --out "$scratch/su3-parent18.zip"
python -B orbit_representatives.py --repository "$production" --colours 3 \
    --verify "$scratch/su3-parent18.zip" --receipt "$scratch/su3-parents.json"
cmp "$scratch/su3-parents.json" data/su3-level18-parents-review.json
python -B review_cartan_level_span.py --repository "$production" --colours 3 --level 21 \
    --base "$scratch/su3-parent18.zip" --archive data/su3-level21-span.zip --out "$scratch/su3-span.json"
cmp "$scratch/su3-span.json" data/su3-level21-span-review.json
python -B degree_ten_census.py --repository "$production" --colours 3 --replay \
    --verify data/su3-degree10-census.json
~~~

## Three-colour level 22 and the degree-eleven Cartan image

At charge $(4,4,1,1,0)$, length seven and negative conjugation parity, the incoming and outgoing ranks leave $7715-4898-2772=45$ classes. Adjoining the Cartan coefficients raises the outgoing minor to order $2817$, with determinant $508537$ modulo $1000003$. The kernel bound is $7715-4898-2817=0$. Across all lengths and parities the 29 determinants give 401 classes and zero kernel. The two remaining degree-ten diagrams $(5,3,2)$ and $(4,4,2)$ each occur once at this charge. Thus restriction is injective in all 42 diagrams and all 1001 ordinary charges. The parity sums give $306156+327898=634054$ permanent classes. [Minors](data/su3-degree10-targets.zip) · [Character calculation](data/su3-degree10-census.json)

At physical level 22 the 282 charges with dotted degree greater than zero have Taylor degree at most ten. The other 78 charges are derivative-free. Their independently calculated dimensions give

$$
121113+6729=127842,\qquad 189897+127842=317739
$$

permanent classes at level 22 and cumulatively through that level. At levels 23 and 24 every outgoing differential from a source with a dotted degree has target degree at most ten. Every derivative-free source at those levels has a closed completion. All differentials through physical level 24 therefore vanish. The charge inventory also gives zero second differential through level 26 and zero third differential through level 28. [Derivative-free sources](data/su3-bmn-sources.json) · [Order-by-order counts](data/su3-degree10-census.json)

At the degree-eleven charge $(0,0,4,4,3)$, length seven and negative conjugation parity, $1150-267-844=39$ classes remain. The joint determinant is $852853$ modulo $1000003$ and $1150-267-883=0$. The 30 determinants at this charge detect all 302 classes. Its Taylor character contains all 16 partitions of eleven with first row at most three. The one-direction Cartan minors detect the six additional hooks occurring in the registered charges. A boundary has zero Cartan image on its page. Every outgoing target has degree at most ten, where the restriction is injective. Each class in these 22 diagrams is therefore permanent. [Native certificate](data/su3-degree11-targets.zip) · [Current-algebra minors](data/one-direction-review.json)

Inverting 56 ordinary characters gives $188755+188444=377199$ independent classes in these diagrams. The derivative-free Taylor calculation and the hook calculation independently give $221914+155285=377199$. The earlier degree-eleven lower bound counted $126654+(5738-4766)+2880+155285=285791$. Replacing that degree alone in the full window gives

$$
2784028+(634054-620230)+(377199-285791)=2889260 .
$$

The independent character check takes ordinary charges in reverse order and solves directly for each physical-level total, using the two parity-refined cochain indices. [Degree-eleven certificate](data/su3-degree11-census.json) · [Independent character calculation](review_degree_eleven.py)

~~~sh
python -B degree_eleven_census.py --repository "$production" --replay \
    --verify data/su3-degree11-census.json
python -B review_degree_eleven.py data/su3-degree11-census.json
~~~

## Products and translations at three-colour level 22

In the 360 ordinary charges, the level-22 character has 7698 registered length and parity blocks. The 1794 nonzero blocks contain 127842 classes. Proper products span 127647 classes and the two holomorphic translations span 49614. Their intersection has dimension 49419. Thus 78228 classes remain in the product space modulo the intersection, and 195 remain in the translation space modulo the intersection. The joint span is

$$
127647+49614-49419=127842.
$$

For each of the 59 dominant charges the listed products and derivatives are closed leading representatives. Pairing them with their selected Cartan coefficient functionals gives a nonzero minor modulo $1000003$. Exact integer elimination on the same coordinates gives the ranks of the complete two subspaces. Transport under signed permutations covers all 360 charges. Their joint rank equals the independently computed full cohomology dimension at this level. The quotient by products and translations is zero. [Individual minors and intersections](data/su3-level22-span.zip) · [Independent check](data/su3-level22-span-review.json) · [Cohomology upper bound](data/su3-degree10-census.json)

The 210 charges of level 19 supply 27612 parent representatives, with 116 nonzero determinants before orbit transport. Starting from the level-18 archive reconstructed above, the following commands rebuild the parents and repeat the Cartan tests. [Parent construction](dressed_representatives.py) · [Parent receipt](data/su3-level19-parents-review.json)

~~~sh
python -B dressed_representatives.py --repository "$production" --colours 3 --level 19 \
    --previous "$scratch/su3-parent18.zip" --factors data/su3-through16.zip \
    --previous-receipt data/su3-level18-parents-review.json \
    --out "$scratch/su3-parent19.zip" --receipt "$scratch/su3-parent19.json"
cmp "$scratch/su3-parent19.json" data/su3-level19-parents-review.json
python -B review_cartan_level_span.py --repository "$production" --colours 3 --level 22 \
    --base "$scratch/su3-parent19.zip" --archive data/su3-level22-span.zip --out "$scratch/su3-span22.json"
cmp "$scratch/su3-span22.json" data/su3-level22-span-review.json
~~~

## Three-colour level 23

Four additional degree-eleven charges have injective Cartan restriction. In the native order of the two dotted and three odd Taylor degrees, the exact counts are

| Charge | Checked determinants | Classical dimension |
|---|---:|---:|
| $(2,0,5,4,0)$ | 30 | 275 |
| $(3,2,6,0,0)$ | 29 | 330 |
| $(8,0,2,1,0)$ | 29 | 48 |
| $(8,0,1,1,1)$ | 29 | 90 |

At each length the joint differential and Cartan minor, together with the incoming boundary rank, exhausts the finite cochain dimension. The kernel of restriction therefore vanishes in every Taylor diagram occurring in these charges. Adding the balanced charge and the one-direction witnesses gives $32$ supported diagrams among the $56$ partitions of eleven. The two conjugation parities give $477797+467070=944867$ permanent classes in these diagrams across the window. The one-direction witnesses account for $155285$ classes in wider hooks. The new native charges detect $155397-155285=112$ additional wider-hook classes. [Native minors and independent replays](data/su3-degree11-targets.zip) · [Degree-eleven characters](data/su3-degree11-census.json)

At physical level 23 the $46$ dominant charges transport to all $390$ ordinary charges. Evaluating the closed products and the two holomorphic translations on the selected diagonal monomials gives a joint rank

$$
210198+82914-82716=210396.
$$

The first two dimensions are the two evaluated images, and the third is their intersection in these coordinates. The joint rank attains the native cohomology upper bound in $366$ charges, giving $185136$ classes there. The other $24$ charges form the orbits of $(1,0,4,3,3)$, $(1,0,4,4,2)$ and $(1,0,5,3,2)$. Their minors certify at least $25260$ classes. The degree-eleven character already counts $23040$ in these orbits. All outgoing differentials at physical level 23 vanish, and the Cartan evaluations kill incoming boundaries. Replacing only the previous contribution in the same charges gives

$$
317739+210396=528135,\qquad 3456928-23040+25260=3459148
$$

as lower bounds through physical levels 23 and 30 respectively. [Product and translation determinants](data/su3-level23-span.zip) · [Independent coordinate check](data/su3-level23-span-review.json) · [Charge-by-charge bounds](data/su3-level23-dressings.json)

The level-19 representatives and level-17 archive are reconstructed above. The level-20 parent receipt checks 46236 cohomology representatives in 270 charges.

~~~sh
python -B degree_eleven_census.py --repository "$production" --replay --verify data/su3-degree11-census.json
python -B review_degree_eleven.py data/su3-degree11-census.json
python -B dressed_representatives.py --repository "$production" --colours 3 --level 20 \
    --previous "$scratch/su3-parent19.zip" --factors "$scratch/su3-through17.zip" \
    --previous-receipt data/su3-level19-parents-review.json \
    --out "$scratch/su3-parent20.zip" --receipt "$scratch/su3-parent20.json"
cmp "$scratch/su3-parent20.json" data/su3-level20-parents-review.json
python -B review_cartan_level_span.py --repository "$production" --colours 3 --level 23 \
    --base "$scratch/su3-parent20.zip" --archive data/su3-level23-span.zip --out "$scratch/su3-span23.json"
cmp "$scratch/su3-span23.json" data/su3-level23-span-review.json
python -B level23_dressings.py --verify data/su3-level23-dressings.json
~~~

## Three-colour degree-eleven image through level 30

At the native charges $(5,0,5,1,0)$ and $(6,0,4,1,0)$, respectively, 29 and 30 nonzero determinants give injective Cartan restriction. The nonempty lengths contribute

$$
12+51+100+55+11=229,\qquad 7+37+69+66+15+1=195.
$$

The two new Taylor diagrams are $(6,2,1,1,1)$ and $(7,2,1,1)$. For all 34 detected diagrams the two conjugation parities contribute $599149+576766=1175915$ permanent classes at degree eleven. [Native minors](data/su3-degree11-additional-targets.zip) · [Character inversion](data/su3-degree11-extended-census.json)

The image of restriction on classical cohomology is preserved by permutations of the eleven polarized Taylor slots. Its irreducible multiplicities are nonnegative. After subtracting the 34 known diagrams, only $(4,3,2,1,1)$, $(4,3,2,2)$ and $(4,3,3,1)$ occur at level 23. The table gives their three ordinary-weight multiplicities in this order. The last two columns subtract the known image from the verified dressing rank at the indicated charge. [Level-23 minors](data/su3-level23-span.zip) · [Independent rank check](data/su3-level23-span-review.json)

| Charge | Multiplicities | Negative parity lower bound | Positive parity lower bound |
|---|---|---:|---:|
| $(1,0,5,3,2)$ | $(1,0,0)$ | 30 | 30 |
| $(1,0,4,4,2)$ | $(1,1,0)$ | 41 | 45 |
| $(1,0,4,3,3)$ | $(2,1,1)$ | 80 | 84 |

Summing the ordinary-weight characters through level 30 gives the positive combination

$$
(1920,768,384)
=768(1,0,0)+384(1,1,0)+384(2,1,1).
$$

Thus the three diagrams together supply at least

$$
768\cdot30+384\cdot41+384\cdot80=69504,\qquad
768\cdot30+384\cdot45+384\cdot84=72576
$$

additional independent Cartan images. Every outgoing differential from degree eleven lands in degree at most ten, where restriction is injective. Every incoming boundary restricts to zero. The $69504+72576=142080$ images therefore survive. The 2220 level-23 classes are already included. The lower bounds at degree eleven and in the full registered window become

$$
1175915+142080=1317995,\qquad
3459148-2220+(1175915-944867)+142080=3830056.
$$

Signed permutation characters and horizontal and vertical strip addition give the same coefficients at all 1260 ordinary weights. At levels 23 through 29 the extra lower bounds are $2220$ times $1,6,15,20,15,6,1$. [Level-by-level certificate](data/su3-degree11-image.json) · [Exact positive combinations](degree_eleven_image.py)

~~~sh
python -B degree_eleven_census.py --repository "$production" --replay \
    --additional data/su3-degree11-additional-targets.zip --verify data/su3-degree11-extended-census.json
python -B review_degree_eleven.py --additional data/su3-degree11-additional-targets.zip \
    data/su3-degree11-extended-census.json
python -B degree_eleven_image.py --repository "$production" --verify data/su3-degree11-image.json
~~~

## Four-colour levels 21 and 22

At charge $(1,0,3,3,3)$, length $Y=7$ and negative conjugation parity, the finite cochain dimension and adjacent boundary ranks give

$$
9354-2886-5891=577,\qquad 9354-2886-6468=0.
$$

The second calculation includes the Cartan coefficient rows. Its minor has determinant $44939$ modulo $1000003$. Across both parities, the six nonzero length multiplicities give $6+152+577+905+556+128=2324$. The nine additional charge witnesses contain 251 independently checked determinants. Together with the earlier witnesses they detect all 42 Taylor diagrams at degree ten. The ordinary characters give $610784+667537=1278321$ permanent classes across the 960 charges in the four-colour window. [Native minors](data/su4-degree10-targets.zip) · [Degree-ten character](data/su4-degree10-census.json)

At level 21 the proper products and the translations have intersection dimension $55606$. At level 22 there are 282 charges with a dotted degree and 78 derivative-free charges. The respective dimensions and cumulative counts are

$$
168708+55986-55606=169088,\qquad 219126+169088=388214,
$$

$$
269445+25923=295368,\qquad 388214+295368=683582.
$$

The 39 level-21 orbit representatives cover all 290 ordinary charges. Their joint rank exhausts the native cohomology. At level 22 the dotted charges have Taylor degree at most ten and the derivative-free classes have closed graviton representatives. [Level-21 products and translations](data/su4-level21-span.zip) · [Independent coefficient replay](data/su4-level21-span-review.json) · [Independent parity sums](review_complete_degree_ten.py)

At degree eleven the balanced derivative-free charge $(0,0,4,4,3)$ detects all sixteen Taylor diagrams of width at most three. In order of increasing length, its nonzero Cartan ranks give $6+68+278+448+338+96=1234$. The boundary and product ranks give the same dimensions. Integer character inversion has determinant one. The sixteen diagrams contribute $414380+421432=835812$ classes in the window through level 28. The wider hooks contribute $229360$ further classes. All possible outgoing targets have degree at most ten. The previous bound included $726062$ classes at degree eleven, giving

$$
5789457-726062+835812+229360=6128567
$$

permanent classes in the full four-colour window. [Cartan determinants at the balanced charge](data/su4-degree11-balanced-minors.json) · [Surviving classes](data/su4-degree11-balanced.json) · [Independent character inversion](review_balanced_bmn_cartan.py)

~~~sh
python -B degree_ten_census.py --repository "$production" --colours 4 --replay \
    --verify data/su4-degree10-census.json
python -B review_complete_degree_ten.py data/su4-degree10-census.json
python -B dressed_representatives.py --repository "$production" --colours 4 --level 19 \
    --previous "$scratch/su4-parent18.zip" --factors data/su4-through16.zip \
    --previous-receipt data/su4-level18-parents-review.json \
    --out "$scratch/su4-parent19.zip" --receipt "$scratch/su4-parent19.json"
cmp "$scratch/su4-parent19.json" data/su4-level19-parents-review.json
python -B balanced_bmn_cartan.py --repository "$production" --colours 4 \
    --source "$scratch/su4-bmn.json" --parents "$scratch/su4-parent19.zip" \
    --parent-receipt data/su4-level19-parents-review.json \
    --certificate data/su4-degree11-balanced-minors.json --verify data/su4-degree11-balanced.json
python -B review_balanced_bmn_cartan.py --repository "$production" data/su4-degree11-balanced.json
~~~

## Products and translations at four-colour level 22

The 59 dominant charges cover all 360 ordinary charges and 7698 length/parity blocks. In the 1854 nonzero blocks the proper products and translations have dimensions $294975$ and $99354$. Their intersection has dimension $98961$. The native classical dimension at this level gives

$$
294975+99354-98961=295368,\qquad 295368-294975=393,\qquad
295368-(294975+99354-98961)=0.
$$

The constructor selects integral Cartan coefficients up to simultaneous permutations of the first three diagonal entries. Rows related by such a permutation differ by the exterior reordering sign. The checker decodes each selected monomial into a sorted list of independent diagonal variables. It recomputes products with the Grassmann sign and translations by raising one variable in each parent monomial with its divided-power coefficient. In each block it verifies the joint determinant and both rational ranks. The full cohomology dimension was fixed by the degree-ten and derivative-free calculations above. The product and translation ranks are therefore exact in cohomology. [Cartan minors](data/su4-level22-span.zip) · [Independent replay](data/su4-level22-span-review.json)

~~~sh
python -B cartan_level_span.py --repository "$production" --colours 4 --level 22 --compact \
    --base "$scratch/su4-parent19.zip" --scratch "$scratch/su4-span22" --out "$scratch/su4-span22.zip"
cmp "$scratch/su4-span22.zip" data/su4-level22-span.zip
python -B review_cartan_level_span.py --repository "$production" --colours 4 --level 22 \
    --base "$scratch/su4-parent19.zip" --archive data/su4-level22-span.zip --out "$scratch/su4-span22-review.json"
cmp "$scratch/su4-span22-review.json" data/su4-level22-span-review.json
~~~

## All Taylor hooks in the registered windows

At total Taylor degree $q$ and physical level $j$, the two dotted directions contribute $j-2q$ boxes. Each of the three theta directions contributes at most one box to the first row of a Taylor diagram. A hook of first-row length $k$ in this charge therefore satisfies

$$
k\leq \min(q,j-2q+3).
$$

On the face with one dotted and one theta direction, dotted degree $k-1$ detects the hooks of widths $k-1$ and $k$. The neighbouring face of dotted degree zero detects only the column. At each letter number, successive subtraction gives the multiplicity of width $k$ and its proper-product multiplicity. The auxiliary face has physical level $2q+k-1\leq j+2$. Thus one-direction faces through levels 32 and 30 suffice for the original three- and four-colour windows through levels 30 and 28. The ordinary charges counted below all lie in those original windows. [One-direction current algebra](#one-dotted-direction-at-every-derivative-order) · [Taylor polarization and closed completions](#permanent-taylor-hook-classes)

The polynomial and exterior trace generators give the face dimensions by explicit monomial enumeration and by multiplication of their Hilbert factors. At the two added face levels, 33 three-colour and 31 four-colour nonzero Cartan determinants verify independence. For each retained diagram the exterior-power character agrees with strip addition at every registered weight. The following increments exclude all previously counted diagrams. Each new class has letter number strictly below $q$ and first-row length at least four. This also removes overlap with the maximal-length and derivative-free Taylor counts. [Constructor and checks](full_window_hooks.py)

| Colours | Taylor degree | Additional hook widths | Additional permanent classes |
|---:|---:|---|---:|
| 3 | 12 | 8, 9 | $455\cdot29+70\cdot16=14315$ |
| 3 | 13 | 6, 7 | $768\cdot58+140\cdot63=53364$ |
| 3 | 14 | 4, 5 | $781\cdot31+165\cdot52=32791$ |
| 4 | 11 | 8, 9 | $300\cdot14+42\cdot5=4410$ |
| 4 | 12 | 6, 7 | $595\cdot75+105\cdot60=50925$ |
| 4 | 13 | 4, 5 | $650\cdot77+135\cdot107=64495$ |

At three colours all $100470$ new classes are proper products. At four colours the new proper-product dimension is $119488$ and the quotient has dimension $119830-119488=342$. The resulting lower bounds on formal permanent cohomology are

$$
3830056+14315+53364+32791=3930526,\qquad
6128567+4410+50925+64495=6248397.
$$

The physical-level increments are $15054+85416$ at levels 29 and 30, and $17710+102120$ at levels 27 and 28. [Three-colour minors and multiplicities](data/su3-full-window-hooks.json) · [Four-colour minors and multiplicities](data/su4-full-window-hooks.json)

~~~sh
python -B full_window_hooks.py --colours 3 --verify data/su3-full-window-hooks.json
python -B full_window_hooks.py --colours 4 --verify data/su4-full-window-hooks.json
~~~

## Degree-twelve Cartan kernel and the first differential

The degree-twelve Taylor diagrams of width at most three are exactly the nineteen diagrams seen on the derivative-free face. At length nine and ordinary charge $(0,0,4,4,4)$ the finite dimension and the two adjacent boundary ranks give

$$
SU(3):\quad 11316-5439-5739=138,\qquad
SU(4):\quad 43048-17558-24847=643.
$$

The three-colour Cartan minor has rank $137$ and determinant $419496$ modulo $1000003$. Expanding all $2262$ proper products on $928$ diagonal monomials gives rational rank $137$. The native graviton products span classical cohomology at this charge, and the maximum single-graviton Taylor degree is five. Every such graviton product at degree twelve therefore occurs in the proper-product span. At $(0,0,5,4,3)$ all $423$ classes restrict independently. At four colours the balanced charge already detects all $2415$ classes, including the $643$ at length nine. [Three-colour balanced minor](data/su3-degree12-balanced-minors.json) · [Adjacent charge](data/su3-degree12-adjacent-minors.json) · [Four-colour balanced minor](data/su4-degree12-balanced-minors.json)

At three colours the only missing copy is the length-nine diagram $(3,3,3,3)$. Its pure flavour weight is the singlet $(4,4,4)$ of the known level-24 operator R-002. Independently, the singlet multiplicity is zero on the entire length-nine Cartan cochain space, even before the Weyl projection. The coefficient count uses the two independent traceless diagonal entries of each of the seven derivative-free letters. Its $64$ Taylor weights give the full classical kernel in these nineteen diagrams. The four-colour kernel is zero. [Kernel reconstruction](degree_twelve_restriction.py) · [Independent diagonal character](review_narrow_taylor.py) · [Fortuity R-002 and its representative](https://github.com/davidsd/fortuity-ai/blob/4256f207986029540060fb44dd494746828f65ce/data/su3/graviton_class_vanishing_on_diagonal_j24.json)

For the first differential $d_1$, the reverse Taylor operator $\bar P_0$ has a two-input correction $\bar P_1$. The rational coefficient equations on single letters and pairs through nine total Taylor slots give $2560$ coefficients from $131848$ equations. The native replay checks $9674274$ component equations on all $8\times8$ ordered colour inputs in the traceless three-colour basis, including coincident colours. The identity on invariant polynomials is

$$
\{Q_0,\bar P_0\}=0,\qquad \{Q_1,\bar P_0\}+\{Q_0,\bar P_1\}=0 .
$$

The rightmost simultaneous colour rotation annihilates an invariant. The remaining anticommutator has differential order at most two. The single-letter and two-letter computations therefore determine it on products. Signed dotted and flavour permutations conjugate the verified shear into each of the six choices. Together with the exact forward shears, the identity makes the first differential a Taylor intertwiner with weight shift $(1,1\mid-1,-1,-1)$. [Nine-slot coefficients](data/reverse-ward-nine.json) · [Native replay](data/reverse-ward-nine-native.json) · [Earlier seven-slot construction and gauge term](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_classical_ranks/bmn_return/README.md#the-nine-letter-target-survives-every-perturbative-page)

In the existing two-even, three-odd order, write $\lambda$ for the target diagram and $\lambda'$ for its transpose. Its two even highest-weight labels are the first two row lengths. The odd labels are $\max(\lambda'_i-2,0)$ for $i=1,2,3$, indexing the first three columns. Subtracting the shift of $d_1$ makes every odd source label positive. The third column of the source would extend below its second row, so the second row must contain at least three boxes. A target with $\lambda_2\le3$ instead requires a source second row of length $\lambda_2-1\le2$. This excludes the projection of every first-order image onto that target. For a target of degree $q$ and length $Y$, the source has $q+1$ slots on $Y$ letters. Two inputs use at most $q+1-(Y-2)$ slots. Its maximum is nine on the nonzero narrow summands at both degrees twelve and thirteen. [Native length bounds and polynomial partner enumeration](narrow_taylor_ward.py)

Every class in the narrow summands at these degrees has a closed graviton completion. At degree thirteen through level 30, a higher incoming order requires two dots of each kind, hence a derivative-free level-30 source. Its $47796+10=47806$ classes all have closed completions. Thus the $703356$ narrow degree-thirteen classes survive. At degree twelve the three-colour kernel leaves at most two order-two channels. In the native dotted-first convention their rotation highest weights and dimensions are

| Source | Target | Dimension at risk |
|---|---|---:|
| $(1,0,5,4,4)$ | $(3,2,3,2,2)$ | 6 |
| $(1,1,4,4,4)$ | $(3,3,2,2,2)$ | 1 |

An order-three source for the last target is derivative-free and closed. At four colours Cartan restriction and the closed completions protect all $1808072$ narrow degree-twelve classes through level 28. The following totals replace only the previously counted contributions of the same degrees and diagrams.

$$
417707-6-1=417700,\qquad
3930526+(417700-234257)+(703356-398100)=4419225,
$$

$$
6248397+(1808072-1064077)=6992392.
$$

The independent character check extracts the pure-flavour multiplicities from the finite cochain Euler characters in the two conjugation parities. Graviton saturation fixes the sign at length $Y$ to $(-1)^Y$. For a cycle of length $k$ in a permutation of the Taylor slots its signed trace is $2t^k+3(-1)^{k-1}$, where the exponent of $t$ counts dotted slots. Character averaging reproduces each of the physical-level totals. [Three-colour counts and remaining channels](data/su3-narrow-ward.json) · [Four-colour counts](data/su4-degree12-restriction.json) · [Independent character replay](review_narrow_taylor.py)

Use the production checkout, pinned Fortuity files and level-19 parent archives from the degree-eleven calculation. The level-20 archive contains the complete parents needed for the degree-twelve products. The exact replay rebuilds the listed minors from native trace representatives.

~~~sh
for n in 3 4
do
  python -B dressed_representatives.py --repository "$production" --colours "$n" --level 20 \
    --previous "$scratch/su$n-parent19.zip" --factors "$scratch/su$n-through17.zip" \
    --previous-receipt "data/su$n-level19-parents-review.json" \
    --out "$scratch/su$n-parent20.zip" --receipt "$scratch/su$n-parent20.json"
  cmp "$scratch/su$n-parent20.json" "data/su$n-level20-parents-review.json"
done
python -B degree_twelve_restriction.py --repository "$production" --colours 3 \
  --source "$scratch/su3-bmn.json" --parents "$scratch/su3-parent20.zip" \
  --minors data/su3-degree12-balanced-minors.json data/su3-degree12-adjacent-minors.json \
  --verify data/su3-degree12-restriction.json
python -B degree_twelve_restriction.py --repository "$production" --colours 4 \
  --source "$scratch/su4-bmn.json" --parents "$scratch/su4-parent20.zip" \
  --minors data/su4-degree12-balanced-minors.json --verify data/su4-degree12-restriction.json
python -B reverse_taylor_bound.py --repository "$production" --out "$scratch/reverse-ward-nine.json"
cmp "$scratch/reverse-ward-nine.json" data/reverse-ward-nine.json
python -B reverse_taylor_bound.py --repository "$production" --verify data/reverse-ward-nine.json \
  --input-colours 0 1 2 3 4 5 6 7 --receipt "$scratch/reverse-ward-nine-native.json"
cmp "$scratch/reverse-ward-nine-native.json" data/reverse-ward-nine-native.json
python -B narrow_taylor_ward.py --source "$scratch/su3-bmn.json" --verify data/su3-narrow-ward.json
python -B review_narrow_taylor.py --repository "$production" --verify data/narrow-character-review.json
~~~

## Complete three-colour level 23 from rotation highest weights

At letter number $Y$ the classical differential $Q_0$ increases length by one. Cartan restriction $\rho_C$ kills its image. The incoming image thus lies in the joint kernel of the outgoing differential and restriction. At the rotation highest weight $(1,0,5,3,2)$, in dotted-first order, the length-eight cochain dimension is $3191$. The incoming, outgoing and stacked outgoing-plus-Cartan matrices have minors of orders $1607,1544,1584$, with determinants $361685,822832,727403$ modulo $1000003$. Hence

$$
\dim\ker(\rho_C|_{H(Q_0)})\leq3191-1607-1584=0.
$$

The same saturation at the following length fixes the outgoing rank to $1544$, so the length-eight cohomology dimension is $3191-1607-1544=40$. The certificates give all lengths from one to eleven. A second calculation at $1000033$ constructs fresh highest-weight trace frames, checks the simple-root raising equations, computes the nullspace of $Q_0$, and restricts its basis to diagonal matrices. Its ranks agree at all 110 weight/length pairs. Both calculations use the pinned native letter differential. The independent finite cochain counts come from the ordinary charge table by Weyl alternation. [Level-23 minors](data/su3-level23-rotation.zip) · [Second-prime replay](data/su3-level23-rotation-review.json) · [Seven further weights](data/su3-degree11-rotation-extra.zip) · [Their replay](data/su3-degree11-rotation-extra-review.json)

Classical jet splitting and Cartan restriction commute with permutation of the eleven polarized Taylor slots. Over the rationals, the kernel therefore decomposes into symmetric-group representations. If a diagram occurred in that kernel, each rotation highest weight with positive multiplicity in the diagram would contain a kernel copy. For each of the three highest weights below, precisely one diagram outside the previous list of 34 occurs, with multiplicity one. The two columns count the negative and positive charge-conjugation parities in the entire rotation highest weight.

| Dotted and flavour degrees | Further diagram | Negative | Positive |
|---|---|---:|---:|
| $(1,0,4,3,3)$ | $(4,3,3,1)$ | 14 | 14 |
| $(1,0,4,4,2)$ | $(4,3,2,2)$ | 20 | 25 |
| $(1,0,5,3,2)$ | $(4,3,2,1,1)$ | 51 | 52 |

Weyl alternation on strip tableaux gives each multiplicity. Restricting the symmetric-group character to permutations of the dotted and flavour slots reproduces it independently. A flavour cycle of length $k$ supplies the exterior sign $(-1)^{k-1}$. On diagonal matrices charge conjugation acts by $(-1)^Y$, so injectivity converts the two signed cochain indices to the two cohomology dimensions. At level 23 this accounts for all 132 degree-eleven charges. Together with the lower degrees this gives the entire level, including both conjugation parities and all derivatives. The product and translation subspaces were computed independently on the [390 ordinary charges](data/su3-level23-span-review.json).

$$
162606+23880+23910=210396=210198+82914-82716,\qquad
210396-210198=198,\qquad 317739+210396=528135.
$$

Translations span the quotient by proper products. Every outgoing perturbative target of a degree-eleven class has degree at most ten, where Cartan restriction is injective. Every incoming boundary restricts to zero. The ten rotation witnesses increase the number of Cartan-injective degree-eleven diagrams from 34 to 44 out of 56. Through physical level 30 the permanent lower bound consequently increases by $339736$, with

$$
1657731-1317995=339736,\qquad 4419225+339736=4758961
$$

classes in the updated bound. The three level-23 diagrams already contributed $142080$ to the preceding bound. [Rotation characters and disjoint counts](data/su3-degree11-rotations.json) · [Character calculation](degree_eleven_rotations.py)

Use a clean scratch directory and the [native source checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164).

~~~sh
for packet in su3-level23-rotation su3-degree11-rotation-extra
do
  case "$packet" in
    su3-level23-rotation)
      set -- --weight 1 0 4 3 3 --weight 1 0 4 4 2 --weight 1 0 5 3 2 ;;
    su3-degree11-rotation-extra)
      set -- --weight 1 1 3 3 3 --weight 2 0 3 3 3 --weight 3 0 4 4 0 \
        --weight 3 0 5 3 0 --weight 3 3 5 0 0 --weight 4 2 5 0 0 --weight 7 0 2 2 0 ;;
  esac
  python -B rotation_minors.py --repository "$production" --colours 3 --prime 1000003 "$@" \
    --scratch "$scratch/$packet" --out "$scratch/$packet.zip"
  cmp "$scratch/$packet.zip" "data/$packet.zip"
  python -B review_rotation_minors.py --repository "$production" --archive "data/$packet.zip" \
    --verify "data/$packet-review.json"
done
python -B degree_eleven_rotations.py --repository "$production" \
  --packet data/su3-level23-rotation.zip data/su3-level23-rotation-review.json \
  --packet data/su3-degree11-rotation-extra.zip data/su3-degree11-rotation-extra-review.json \
  --verify data/su3-degree11-rotations.json
~~~

## The primitive three-colour class at level 24

At dotted-first weight $(5,5,0,0,0)$ and negative charge conjugation, the trace spaces at letter numbers $Y=6,7,8$ have the following rational dimensions. The arrows are labelled by the ranks of the classical differential $Q_0$.

$$
\begin{array}{c|ccccc|c}
&Y=6&&Y=7&&Y=8&\dim H^{7}(Q_0)\\ \hline
SU(3)&689&\xrightarrow{344}&499&\xrightarrow{154}&179&1\\
\text{stable rank}&1219&\xrightarrow{726}&1292&\xrightarrow{566}&789&0
\end{array}
$$

The selected 155 columns of the finite outgoing-plus-Cartan minor give a one-dimensional rational kernel of the outgoing map. Its representative has 229 native trace terms. Applying $Q_0$ gives 519 trace terms before the three-colour identities and zero afterwards. The archived diagonal monomial has coefficient $24/5$. Every boundary restricts to zero. At stable rank the two nonzero minors have orders 726 and 566, their sum equals 1292, and the two rational maps compose to zero. Thus no stable class restricts to this finite class. Independent letter splitting, finite-colour antisymmetrizers, and elimination at $1000033$ reproduce these results. [Rational trace and minors](data/su3-pure-dotted-primitive.json) · [Independent calculation](review_pure_dotted_primitive.py) · [Replay receipt](data/su3-pure-dotted-primitive-review.json)

At all 34 nonzero proper subcharges of $(5,5,0,0,0)$ the negative-parity cohomology vanishes. Their parity indices are exact by Cartan injectivity through degree ten. Each proper product of negative parity would require a negative-parity factor. Each dotted translation also preserves parity. At pure dotted charges $(5,5),(6,4),(7,3),(8,2),(9,1),(10,0)$ the negative-parity dimensions are $1,0,0,0,0,0$. Their two-variable characters isolate exactly one copy of the diagram $(5,5)$ at length seven.

Polarization commutes with the differential, restriction in colour, and multiplication. Hence the whole diagram lies outside the stable image and the product image. A total translation inserts one Taylor slot in each possible position in a trace. Its multilinear map induces from permutations of the nine original slots. Removing a corner from $(5,5)$ leaves only $(5,4)$. That predecessor already has zero negative-parity cohomology at pure dotted weight $(5,4,0,0,0)$, where its multiplicity in the weight character is one. Therefore the diagram also survives the translation quotient. The weight counts from strip tableaux and signed permutation cycles agree. The degree-ten Cartan theorem applies separately at every resulting charge. Every incoming differential restricts to zero and every outgoing target has lower degree with injective restriction. All 64 classes survive formally. [Polarization and products](#classical-cohomology-through-total-taylor-degree-eight) · [Degree-ten Cartan proof](data/su3-degree10-census.json)

| Physical level | 24 | 25 | 26 | 27 | 28 | 29 | 30 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Ordinary charges carrying the diagram | 1 | 6 | 12 | 16 | 12 | 6 | 1 |
| Primitive fortuitous dimensions | 1 | 6 | 15 | 20 | 15 | 6 | 1 |

At degree eleven the two further rotation highest weights $(2,0,4,3,2)$ and $(2,2,4,3,0)$ have zero Cartan kernel in all 22 length blocks. They supply the missing diagrams $(5,3,2,1)$ and $(4,4,2,1)$. At level 24 all 165 degree-eleven ordinary charges are accounted for. They have $80829+80742=161571$ permanent classes. The 46 certified diagrams contribute $1784195$ degree-eleven classes through level 30. The full-window lower bound increases to $4758961+1784195-1657731=4885425$. It already includes the degree-ten rectangle. [Native minors](data/su3-level24-rotation.zip) · [Second-prime review](data/su3-level24-rotation-review.json) · [Degree-eleven character](data/su3-degree11-level24-rotations.json)

| Level-24 charge domain | Charges | Cohomology | Proper products | Translations | Intersection |
|---|---:|---:|---:|---:|---:|
| Positive dotted degree | 384 | 333271 | 333024 | 137867 | 137621 |
| Derivative-free | 91 | 11552 | 11552 | 0 | 0 |
| Full level | 475 | 344823 | 344576 | 137867 | 137621 |

All product and translation parents in the positive-dotted calculation lift to stable rank. At the balanced charge $(2,2,2,2,2)$ the rectangular class supplies the one missing negative-parity dimension. The maximal dressing minor together with this class exhausts the parity index, so the selected coordinate projection is injective on the full dressing image over the rationals. In this charge the length-seven dressing rank is 2227 and the full dimension is 2228. Every other positive-dotted charge exhausts its index by the dressing minors alone. All 11552 derivative-free classes are graviton products. The largest single-graviton Taylor degree is five, whereas this face has degree twelve. The whole-level quotients and cumulative count are

$$
344823-344576=247,\qquad
344823-344576-137867+137621=1,\qquad
528135+344823=872958.
$$

[Full level-24 certificate](data/su3-level24-dressings.json) · [Dressing minors](data/su3-level24-dotted-span.zip) · [Independent product and translation ranks](data/su3-level24-dotted-span-review.json) · [Derivative-free input](https://github.com/davidsd/fortuity-ai/blob/4256f207986029540060fb44dd494746828f65ce/data/su3/bmn_hw_cohomology_j30.json)

Use the native checkout, restored parent archives and derivative-free input specified above.

~~~sh
python -B pure_dotted_primitive.py --repository "$production" --verify data/su3-pure-dotted-primitive.json
python -B review_pure_dotted_primitive.py --repository "$production" \
  --certificate data/su3-pure-dotted-primitive.json --verify data/su3-pure-dotted-primitive-review.json
python -B rotation_minors.py --repository "$production" --colours 3 --prime 1000003 \
  --weight 2 0 4 3 2 --weight 2 2 4 3 0 --scratch "$scratch/rotation24" --out "$scratch/rotation24.zip"
cmp "$scratch/rotation24.zip" data/su3-level24-rotation.zip
python -B review_rotation_minors.py --repository "$production" --archive data/su3-level24-rotation.zip \
  --verify data/su3-level24-rotation-review.json
python -B degree_eleven_rotations.py --repository "$production" \
  --packet data/su3-level23-rotation.zip data/su3-level23-rotation-review.json \
  --packet data/su3-degree11-rotation-extra.zip data/su3-degree11-rotation-extra-review.json \
  --packet data/su3-level24-rotation.zip data/su3-level24-rotation-review.json \
  --verify data/su3-degree11-level24-rotations.json
python -B dressed_representatives.py --repository "$production" --colours 3 --level 21 \
  --previous "$scratch/su3-parent20.zip" --factors "$scratch/su3-parent18.zip" \
  --previous-receipt data/su3-level20-parents-review.json --out "$scratch/su3-parent21.zip" \
  --receipt "$scratch/su3-parent21.json"
cmp "$scratch/su3-parent21.json" data/su3-level21-parents-review.json
python -B cartan_level_span.py --repository "$production" --colours 3 --level 24 --compact --dotted-only \
  --allow-partial --base "$scratch/su3-parent21.zip" --scratch "$scratch/dress24" --out "$scratch/dress24.zip"
cmp "$scratch/dress24.zip" data/su3-level24-dotted-span.zip
python -B review_cartan_level_span.py --repository "$production" --colours 3 --level 24 --dotted-only \
  --base "$scratch/su3-parent21.zip" --archive data/su3-level24-dotted-span.zip --out "$scratch/dress24.json"
cmp "$scratch/dress24.json" data/su3-level24-dotted-span-review.json
python -B level24_dressings.py --repository "$production" --source "$scratch/su3-bmn.json" \
  --verify data/su3-level24-dressings.json
~~~

## Disappearance of the rectangle at four and all higher colours

At dotted-first weight $(5,5,0,0,0)$ the negative-parity trace dimensions and adjacent ranks are

| Number of colours | Length six | Incoming rank | Length seven | Outgoing rank | Length eight | Cohomology at length seven |
|---|---:|---:|---:|---:|---:|---:|
| 3 | 689 | 344 | 499 | 154 | 179 | 1 |
| 4 | 1167 | 683 | 1157 | 474 | 626 | 0 |
| 5 | 1219 | 726 | 1291 | 565 | 786 | 0 |
| At least 6 | 1219 | 726 | 1292 | 566 | 789 | 0 |

The four- and five-colour minors exhaust the middle dimensions, $683+474=1157$ and $726+565=1291$. Literal letter splitting in independently constructed antisymmetrizer quotients reproduces the minors modulo $1000003$ and both full ranks modulo $1000033$. In each case the exact rational composition vanishes. [Finite minors](data/pure-dotted-colour-ranks.json) · [Independent replay](data/pure-dotted-colour-ranks-review.json)

The finite-colour and stable characters agree at six colours in all three negative-parity spaces. Restriction to traceless upper-left blocks maps each trace to the same trace, so increasing the number of colours can only remove trace identities. The stable trace spaces already bound the dimensions from above. Thus all three spaces and both maps agree with their stable versions for every number of colours at least six. The $(5,5)$ weight detects a whole copy of the rectangular diagram. Its multiplicity at length seven and negative parity is consequently one at three colours and zero at every higher colour.

~~~sh
python -B pure_dotted_colour_ranks.py --repository "$production" --out "$scratch/colour-ranks.json"
cmp "$scratch/colour-ranks.json" data/pure-dotted-colour-ranks.json
python -B pure_dotted_colour_ranks.py --repository "$production" --verify data/pure-dotted-colour-ranks.json \
  --receipt "$scratch/colour-ranks-review.json"
cmp "$scratch/colour-ranks-review.json" data/pure-dotted-colour-ranks-review.json
~~~

## Preregistered four-colour discovery at dotted charge (6,6)

The [registration](https://github.com/lbotao399-stack/quantum-lifts-results/blob/b9ff301fa441c83b5a1eabc525c5054537532f46/algorithms/su_full_jet_census_20261206/data/su4-pure-dotted-registration.json) fixes all 87 pure dotted charges of total degree 11 through 16, both conjugation parities and the public family inventory. Two letter recursions and two colour characters give 45 dominant charges. At the first selected charge $(6,6,0,0,0)$, the Euler characteristics in negative and positive parity are $(-1,41)$ at four colours and $(0,45)$ at stable rank. [Complete screen](data/su4-pure-dotted-index-scan.json)

**Stable image.** The classical differential splits one letter inside its trace. At stable rank the signed cyclic traces of length at least two freely generate the graded-commutative algebra. Over the rationals each connected complex splits into cohomology and pairs mapped isomorphically onto boundaries. On polynomials involving such a pair, the anticommutator of the differential with the reverse substitution counts the occurrences of the pair. Division by this positive integer contracts each such summand.

For all 26 inequivalent subcharges of $(6,6)$ of total degree at least two, the signed necklace counts and adjacent minors resolve the connected complexes. The two implementations agree on all 64203 single traces. At subcharge $(i,j)$ the only connected class occurs at length two when $i,j>0$. It is the $(i-1,j-1)$ translation of the trace of the two first derivatives of the ghost. Its coefficient on the cyclic word with letters $(i,0)$ and $(0,j)$ is nonzero, and tracelessness removes every length-one predecessor. These generators have positive conjugation parity. Their products at $(6,6)$ have the following dimensions. [Connected ranks, determinants and product character](data/su4-pure-stable.json)

| Length | 2 | 4 | 6 | 8 | 10 | 12 |
|---|---:|---:|---:|---:|---:|---:|
| Stable cohomology | 1 | 13 | 19 | 9 | 2 | 1 |

**Rational representative.** The search pairs dotted slots at the selected charge, expands each signed trace product and eliminates its classical image. At length nine the 1476th trial gives a rational dependence after 249 independent images. The diagonal evaluations do not satisfy that dependence. The resulting negative-parity trace has 11758 terms. The rotation raising operator kills it before imposing colour identities. [Explicit rational coefficients](data/su4-pure-rational-cycle.json)

Literal differentiation produces 8016 nonzero formal terms at length ten. The independent calculation polarizes each occurrence of each odd matrix. A permutation of the labelled occurrences joins indices around trace cycles. An off-diagonal coordinate fixes both ends of its colour edge. A diagonal coordinate in the traceless basis contributes $E_{ii}$ and $-E_{44}$, where $E_{ij}$ denotes a matrix unit. Summing compatible permutations with their exterior signs gives each integer coefficient. The ten content frames have the following independent Weyl dimensions and determinants modulo $1000033$.

| Finite dimension | 148 | 216 | 222 | 871 | 1091 | 222 | 537 | 871 | 148 | 216 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Determinant | 613871 | 971610 | 14836 | 369088 | 686254 | 302155 | 791539 | 771719 | 871251 | 128992 |

All 4542 independent coefficient functionals annihilate the derivative over the rationals. On traceless diagonal fields the trace itself has 24 nonzero coefficients. The first equals $940293$ modulo $1000033$. Every classical boundary restricts to zero because its letter substitutions are graded commutators. [Independent finite-colour and diagonal replay](data/su4-pure-rational-cycle-review.json)

**Products and translations.** A factor of degree one has zero trace. Every other possible proper factor has degree at most ten and zero negative-parity cohomology in each of the 45 lower charges. A negative product requires a negative factor. Both translation parents have degree eleven and length nine. The rank-three Cartan has six odd degree-one generators, three for each dotted direction. Nine distinct generators therefore have total degree at least $6+2(9-6)=12$. Restriction commutes with translation. The nonzero diagonal coefficient separates the representative from the joint space of stable images, products, translations and boundaries.

**Frozen inventory.** The rotation highest weight identifies the Taylor diagram $(6,6)$. Two branching calculations give its component dimensions and the number of occupied ordinary charges. [Complete inventory comparison](data/su4-pure-family.json)

| Physical level | 30 | 31 | 32 | 33 | 34 | 35 | 36 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Components in one copy | 1 | 6 | 15 | 20 | 15 | 6 | 1 |
| Charges | 1 | 6 | 12 | 16 | 12 | 6 | 1 |

The 247 frozen claims, 552 named native inputs and 141 registered evidence entries include the earlier $SU(4)$ threshold at flavour-first weight $(4,2,2,2,2)$ and length nine. Each odd Taylor coordinate occurs at most once in each row, so the earlier weight has multiplicity zero in $(6,6)$. Every component lies above the historical full-jet frontier at level 28. All 20 matching auxiliary slots in the inventory are adjacent or correction slots. None of the 552 named inputs is a primary at length nine in this diagram. The three-colour $(5,5)$ rectangle vanishes at four colours. The frozen $SU(3)$ towers have a different gauge algebra. The orthogonal first family has even length and begins at $N=7$, outside the $SO(6)$ presentation of this algebra. The uniform unitary graviton traces specialize from stable rank. The pinned BMN manuscript concerns the derivative-free sector, whereas every weight in $(6,6)$ has positive dotted degree.

The pure dotted weight has no outgoing positive order. An incoming order $r$ must have dotted-first source $(6-r,6-r,r,r,r)$ at length $8+r$, with $1\le r\le6$. Every induced image at these orders has zero Cartan restriction under the repository's pagewise theorem. The level-36 class survives all formal perturbative orders. [Pagewise theorem and hypotheses](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

Run from this directory with the native production tree at `c778cd7c3ceb72ad8082d791b2aee5f0df082164` in `$production`. Use the assembled public `research-roadmap/claim-ledger` at `d6ac4814ca39420459faee1a7ed07fa4c5fe7871`, the evidence file at `69a18aa6135297eaab3e8e3152b585583c0f7cde:research-roadmap/unified/evidence.json`, and `davidsd/fortuity-ai@4256f207986029540060fb44dd494746828f65ce:summary/fortuity-summary.tex`.

~~~sh
python -B pure_dotted_index_scan.py --repository "$production" --registration data/su4-pure-dotted-registration.json --verify data/su4-pure-dotted-index-scan.json
python -B pure_dotted_stable.py --scan data/su4-pure-dotted-index-scan.json --native-replay "$production" --verify data/su4-pure-stable.json
python -B pure_dotted_cycle.py --repository "$production" --scan data/su4-pure-dotted-index-scan.json --verify data/su4-pure-rational-cycle.json
python -B review_pure_dotted_cycle.py --repository "$production" --scan data/su4-pure-dotted-index-scan.json --cycle data/su4-pure-rational-cycle.json --verify data/su4-pure-rational-cycle-review.json
python -B pure_dotted_family.py --repository "$production" --ledger "$ledger" --frozen-evidence "$evidence" --linked-report "$report" --verify data/su4-pure-family.json
~~~

## The nine-letter rectangle at every colour

In the negative charge-conjugation eigenspace at length nine, the dotted Taylor diagram $(6,6)$ has one primitive copy for $SU(4)$ and zero for every other $SU(N)$ with $N\geq2$. The three predictions for five, six and seven colours were committed before either specialization. [Frozen predictions](https://github.com/lbotao399-stack/quantum-lifts-results/blob/9cba454afc7f003704dcc0ef450828e2c0cfd58b/algorithms/su_full_jet_census_20261206/data/nine-letter-rank-registration.json)

| Colours | Dimensions at lengths 8, 9, 10 | Incoming rank | Outgoing rank | Middle cohomology |
|---:|---:|---:|---:|---:|
| 3 | 293, 141, 36 | 108 | 33 | 0 |
| 4 | 990, 720, 302 | 470 | 249 | 1 |
| 5 | 1256, 1081, 554 | 649 | 432 | 0 |
| 6 | 1275, 1131, 607 | 666 | 465 | 0 |
| 7 | 1275, 1133, 609 | 666 | 467 | 0 |

Each cochain count is the difference of the $(6,6)$ and $(7,5)$ weight multiplicities in negative parity. The traceless colour character and an independent sum over symmetric-group diagrams give the same two weight traces. Stable negative cohomology vanishes at every length. Successive subtraction of the preceding rank from each stable cochain dimension therefore gives stable incoming and outgoing ranks $666$ and $467$ at length nine.

Integer products of traces with paired dotted slots supply source vectors of highest weight. The two replays split their letters independently, specialize the images to traceless matrices and select square minors of integer coefficients. One evaluates trace coefficients directly modulo $1000003$ after integer contraction. The other polarizes all occurrences and matches signed permutations, using $1000033$. The selected source trials, coefficient coordinates, column indices and nonzero determinants reproduce every rank lower bound in the table. The two adjacent images satisfy the chain condition, so the middle dimension minus these lower bounds bounds the cohomology from above. At four colours the published rational primitive supplies the matching lower bound. Its Cartan detector kills boundaries, stable classes, all proper products and both translations. The resulting primitive multiplicity is one. [First minors](data/nine-letter-rank-minors.json) · [Independent minors](data/nine-letter-rank-review.json) · [Primitive certificate](data/su4-pure-rational-cycle-review.json)

For $SU(2)$, conjugation by the invariant alternating matrix sends every traceless matrix to its negative transpose. Charge conjugation is inner and every invariant trace has positive parity. For higher colours, evaluation on an upper-left block restricts every trace word to the same word. These words span the invariant cochains, so restriction is surjective at each length and commutes with the differential, dotted rotations and charge conjugation. At seven colours the three adjacent dimensions equal the stable dimensions $(1275,1133,609)$. All intervening restriction maps from higher colours are therefore isomorphisms on the three spaces. The middle cohomology vanishes for every $N\geq7$.

Restricting the four-colour cycle to three colours gives the zero cohomology class. Conversely a closed lift to five colours would be exact there and would restrict to an exact four-colour class, contradicting its nonzero Cartan coefficient. The same obstruction holds at every higher colour. [Classification receipt](data/nine-letter-classification.json)

From this directory, use the native production revision `c778cd7c3ceb72ad8082d791b2aee5f0df082164` in `$production`.

~~~sh
python -B nine_letter_rank_maps.py --repository "$production" --verify data/nine-letter-rank-minors.json
python -B nine_letter_rank_maps.py --repository "$production" --independent --verify data/nine-letter-rank-review.json
python -B nine_letter_classification.py --verify data/nine-letter-classification.json
~~~

## Perturbative survival of all 64 four-colour components

The nine-letter primitive at pure dotted weight $(6,6,0,0,0)$ generates the classical covariant Taylor diagram $(6,6)$. Cartan restriction commutes with the linear Taylor action. Its kernel on this irreducible copy is zero because the pure dotted vector has a nonzero diagonal coefficient. The stable image, proper products and the image of all one-slot translations are also Taylor invariant. At the pure dotted weight only dotted translations can contribute. The same coefficient annihilates their sum with stable classes and products. Hence the copy also injects into the primitive quotient. [Rational detector and lower charges](data/su4-pure-rational-cycle-review.json)

The six odd lowering operators each replace one of the two dotted directions by one of the three flavour directions. They anticommute and square to zero. The pure dotted highest weight has zero flavour and is a dotted rotation singlet. The lowering monomials therefore span the copy, by commuting even rotations and raising operators to the right. Their 64 weights, counted with multiplicity, give the full character by independent signed tableaux and permutation traces. At physical levels 30 through 36 the multiplicities are $1,6,15,20,15,6,1$.

Write $Q_0$ for the classical differential and $Q_1$ for the first perturbative term. For each classical lowering operator $\bar P_0$, its two-input correction $\bar P_1$ satisfies the following equation on invariant traces.

$$
\{Q_1,\bar P_0\}=-\{Q_0,\bar P_1\}.
$$

The four-colour calculation substitutes the pinned rational correction into $764799$ component equations on single letters and all $15^2=225$ ordered pairs of colour coordinates. It uses off-diagonal matrix units, adjacent traceless diagonal differences and the inverse trace metric. The gauge rotation at the right of the native identity kills invariant polynomials. The remaining operator has differential order at most two. Of twelve Taylor slots on nine nonempty letters, at most $12-(9-2)=5$ lie on two inputs. The replay covers all such pairs. Signed permutations of dotted and flavour directions transport the checked shear to all six. The induced $d_1$ thus anticommutes with every lowering operator on this copy. Its value on the pure dotted vector vanishes because there is no flavour degree to remove. Consequently $d_1$ vanishes on all 64 components. [Native four-colour Ward replay](data/four-colour-five-slot-ward.json)

Order $r$ subtracts $r$ from each flavour degree and adds $r$ to each dotted degree. Each flavour can occur at most twice in the two-row diagram. The only order-two source has charge $(3,3,2,2,2)$ and length nine. Its target is $(5,5,0,0,0)$ at length eight. All 42 degree-ten diagrams inject into the Cartan at four colours. The pagewise Cartan theorem kills the restriction of every differential, so this $d_2$ vanishes as well. No higher outgoing order is admissible. Every incoming image has zero restriction and every nonzero vector in the copy has nonzero restriction. Thus all 64 classes survive to the final formal perturbative page. [Degree-ten Cartan certificate](data/su4-degree10-census.json) · [Order and weight enumeration](data/nine-letter-survival.json) · [Pagewise theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

~~~sh
python -B four_colour_reverse_ward.py --repository "$production" --verify data/four-colour-five-slot-ward.json
python -B nine_letter_survival.py --repository "$production" --verify data/nine-letter-survival.json
~~~

## All lengths of the four-colour rectangle

Subtract the ordinary $(7,5)$ cochain character from $(6,6)$ to extract the dotted rotation singlet. At lengths one and two its dimension is zero. The native adjacent maps and the independent character give the complete table.

| Length | Cochains | Incoming rank | Outgoing rank | Positive cohomology | Negative cohomology |
|---:|---:|---:|---:|---:|---:|
| 3 | 9 | 0 | 9 | 0 | 0 |
| 4 | 93 | 9 | 83 | 1 | 0 |
| 5 | 391 | 83 | 308 | 0 | 0 |
| 6 | 1064 | 308 | 755 | 1 | 0 |
| 7 | 1882 | 755 | 1127 | 0 | 0 |
| 8 | 2082 | 1127 | 953 | 2 | 0 |
| 9 | 1385 | 953 | 431 | 0 | 1 |
| 10 | 536 | 431 | 105 | 0 | 0 |
| 11 | 124 | 105 | 19 | 0 | 0 |
| 12 | 19 | 19 | 0 | 0 | 0 |

Through length ten, the incoming rank plus the rank of the outgoing map stacked with Cartan restriction equals the middle dimension. Independently, take every product of translations of the basic two-letter trace at $(6,6)$ and $(7,5)$. Differentiate with the native divided-jet coefficients and expand on traceless diagonal entries. The exact ranks of the two exterior-monomial coefficient matrices at lengths $2,4,6,8,10,12$ are $(1,13,19,8,0,0)$ and $(1,12,18,6,0,0)$. Subtraction gives the four positive copies, all proper products. Together with the negative nine-letter primitive these attain every upper bound from the two adjacent minors. [Native minors through length ten](data/su4-pure-first-ten.zip) · [Rational product ranks](data/su4-pure-all-lengths.json)

At length twelve all letters are first derivatives. The independent character gives negative and positive target dimensions $1$ and $18$. Instead of constructing the entire length-eleven frame, differentiate integral rotation singlets and evaluate their twelve-letter traces in independent matrix-unit coordinates. The two nonzero determinants in parity order are $(60,99818)$ modulo $1000003$ and $(100,610010)$ modulo $1000033$, with fresh source trials and a separate letter-splitting implementation at the second prime. This fixes the last two cohomology dimensions to $124-105-19=0$ and $19-19=0$. [Both terminal minors and their source trials](data/su4-pure-terminal.json)

Polarization and Cartan restriction commute. They give four complete product copies and one primitive copy of $(6,6)$. Each proper factor has degree at least two and at most ten. Its degree and every lower target degree have Cartan-injective classical cohomology at four colours, so it has a closed perturbative completion. Quantum multiplication supplies completions of the products; their joint Cartan restriction is injective. Including the primitive copy yields $4\cdot64+64=320$ permanent dimensions. The multiplicities at levels 30 through 36 are $5,30,75,100,75,30,5$. [Four-colour degree-ten calculation](data/su4-degree10-census.json) · [Per-level receipt](data/su4-pure-all-lengths.json)

~~~sh
python -B rotation_minors.py --repository "$production" --colours 4 --weight 6 6 0 0 0 --prime 1000003 --through-length 10 --scratch "$scratch/first-ten" --out "$scratch/first-ten.zip"
cmp "$scratch/first-ten.zip" data/su4-pure-first-ten.zip
python -B pure_rectangle_terminal.py --repository "$production" --verify data/su4-pure-terminal.json
python -B pure_rectangle_lengths.py --repository "$production" --verify data/su4-pure-all-lengths.json
~~~

## Two source diagrams for the three-colour second differential

The only degree-twelve Cartan-kernel copy among the derivative-free Taylor summands has diagram $(3,3,3,3)$ and length nine. Its only unresolved incoming maps are at order two, from length ten. At each source take the rotation highest weight of the degree-fourteen classical cochains. Every diagram of width at most three is spanned by forward Taylor shears of completed derivative-free classes. Subtracting those summands leaves the following source types, each once in the indicated rotation character. [Earlier two-channel bound](data/su3-narrow-ward.json)

| Level | Dotted-first source | Dotted-first target | Remaining source diagrams |
|---:|---|---|---|
| 29 | $(1,0,5,4,4)$ | $(3,2,3,2,2)$ | $(4,3,3,3,1)$ |
| 30 | $(1,1,4,4,4)$ | $(3,3,2,2,2)$ | $(4,3,3,3,1)$ and $(4,4,3,3)$ |

| Source diagram | Length 9, negative / positive | Length 10, negative / positive | Length 11, negative / positive |
|---|---:|---:|---:|
| $(4,3,3,3,1)$ | 6267 / 6248 | 6247 / 6366 | 3887 / 3899 |
| $(4,4,3,3)$ | 5609 / 5710 | 4794 / 4977 | 2602 / 2537 |

Weyl alternation on the finite cochain table gives each entry. A second calculation labels the fourteen Taylor slots and maps them onto the letters. For a permutation cycle of $d$ slots, an equivariant assignment to a letter cycle of length $k$ gives $k$ choices when $k$ divides $d$, and zero otherwise. Inclusion-exclusion forces every letter cycle to be occupied. Character projection on the slots, followed by the signed colour projection on letters, reproduces all twelve dimensions. [Source multiplicities and character replay](data/su3-narrow-second-sources.json)

The six forward shears anticommute, commute with the full supercharge with the graded sign, and generate the 64-dimensional target copy from its derivative-free line. Their square-free monomials give its full exterior character. At level 29 the six products of five shears have distinct weights. Pairing each with its omitted shear maps to the top line at level 30 with diagonal entries $1,-1,1,-1,1,-1$ in subset order. The image of an induced second differential is closed under these shears. Its intersection with the level-29 copy has dimension zero or six by dotted and flavour rotations. A six-dimensional intersection therefore forces the top line to be a boundary. The allowed pairs of lost dimensions at levels $(29,30)$ are $(0,0),(0,1),(6,1)$. The actual second-differential ranks remain open. [Forward-shear identity](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_classical_ranks/bmn_return/README.md) · [Reduced source calculation](narrow_second_sources.py)

~~~sh
python -B narrow_second_sources.py --repository "$production" --verify data/su3-narrow-second-sources.json
~~~

## Three-colour degree-eleven diagrams at pure dotted charge

At three colours the pure dotted rotation highest weights $(6,5)$ and $(7,4)$ occur at physical level 33. Each selects just its own two-row Taylor diagram. At every length the incoming rank plus the rank of the outgoing matrix stacked with Cartan restriction equals the middle dimension. For example, at $(6,5)$ and length seven the ranks give

$$
627-364-262=1,\qquad 627-364-263=0.
$$

The first equality counts cohomology. The second bounds its Cartan kernel. The outgoing rank equals the incoming rank at the next length. A separate nullspace computation at $1000033$ gives the same ranks and Cartan dimensions as the minors at $1000003$. The colour and slot characters of the polarized cochains supply the independent dimensions outside the registered ordinary-charge table. [Adjacent minors](data/su3-degree11-pure-rotations.zip) · [Second-prime replay](data/su3-degree11-pure-review.json)

| Taylor diagram | Length four | Length six | Length seven | All other lengths |
|---|---:|---:|---:|---:|
| $(6,5)$ | 1 | 3 | 1 | 0 |
| $(7,4)$ | 2 | 4 | 0 | 0 |

Take every product of translated basic two-letter traces at ordinary charges $(6,5),(7,4),(8,3)$. Their respective rational diagonal ranks at length four are $10,9,7$, and at length six they are $11,8,4$. Adjacent differences give $1,2$ and $3,4$, exhausting the positive classes in the table. Each factor of a proper degree-eleven product has degree at most nine. In every possible lower pure dotted charge at $(6,5)$ the negative-parity cohomology vanishes, by the signed index and the previously proved Cartan injection.

At length seven, differentiate the 229-term $(5,5)$ primitive. The two native translations contain 1347 and 1154 trace terms. Each has 30 nonzero diagonal coefficients. Independent exterior-monomial evaluation gives $24/5$ and $-48/5$ at the respective first stored monomials. Since the parent is a dotted rotation singlet, the translations form a doublet. They exhaust the negative $(6,5)$ copy.

Polarization commutes with products and Cartan restriction. Each outgoing target has Taylor degree at most ten, where restriction is injective, and every incoming image restricts to zero. All components are permanent under the pagewise Cartan theorem. Signed cycles and strip tableaux give the two dimensions $128$ and $256$. The product dimension is $4\cdot128+6\cdot256=2048$. The copy containing the translated primitive contributes the remaining $128$. The level counts at 27 through 33 are $34,204,510,680,510,204,34$. The first four add $1428$ dimensions to the previous degree-eleven lower bound through level 30. [Exact product ranks, translations and weights](data/su3-degree11-pure.json)

~~~sh
python -B rotation_minors.py --repository "$production" --colours 3 \
    --weight 6 5 0 0 0 --weight 7 4 0 0 0 --prime 1000003 \
    --scratch "$scratch/pure-eleven" --out "$scratch/su3-degree11-pure-rotations.zip"
cmp "$scratch/su3-degree11-pure-rotations.zip" data/su3-degree11-pure-rotations.zip
python -B review_rotation_minors.py --repository "$production" \
    --archive data/su3-degree11-pure-rotations.zip --verify data/su3-degree11-pure-review.json
python -B degree_eleven_pure.py --repository "$production" --verify data/su3-degree11-pure.json
~~~

## Complete three-colour degree-eleven character

At total Taylor degree eleven, the last five rotation highest weights give the following dimensions in the two charge-conjugation sectors. The central column counts the negative sector. Each row includes all eleven letter lengths.

| Dotted-first weight | Negative | Positive |
|---|---:|---:|
| $(4,4,1,1,1)$ | 20 | 46 |
| $(4,4,3,0,0)$ | 41 | 44 |
| $(5,0,2,2,2)$ | 29 | 61 |
| $(5,0,3,3,0)$ | 39 | 67 |
| $(5,2,4,0,0)$ | 128 | 115 |

At weight $(5,0,2,2,2)$ and letter length six, the cochain dimension is $5824$, the incoming rank is $2096$, and the stacked outgoing and Cartan map has rank at least $3728$. Thus the Cartan kernel on rational cohomology has dimension at most $5824-2096-3728=0$. The outgoing rank in the native calculation is $3683$. The two modular calculations agree on $5824-2096-3683=45$. All 55 length blocks have zero Cartan kernel by the same bound. The first calculation records the integral minor indices and determinants modulo $1000003$. A second calculation builds the nullspace and restricts it directly modulo $1000033$. [First two weights](data/su3-degree11-singlet-and-flavour.zip) · [Second-prime replay](data/su3-degree11-singlet-and-flavour-review.json) · [Last three weights](data/su3-degree11-last-rotations.zip) · [Second-prime replay](data/su3-degree11-last-rotations-review.json)

Cartan restriction respects the classical Taylor decomposition. A rotation component with zero kernel detects every Taylor diagram occurring in it. Signed permutation characters and strip tableaux give the same decomposition. The successive packets detect $34,37,44,46,48,52,56$ diagrams. This exhausts the partitions of eleven. At letter length $Y$, diagonal evaluation has charge conjugation $(-1)^Y$. In each parity the signed cochain Euler characteristic therefore gives its cohomology dimension. Direct projection of the eleven labelled slots checks both Euler characteristics separately for every diagram. The five ordinary charges are nonnegative and sum to eleven, giving $\binom{15}{4}=1365$ charge tuples. [Individual diagram multiplicities and witnesses](data/su3-degree11-all-rotations.json)

Every outgoing differential at this degree has a Cartan-injective target of degree at most ten. Every incoming image restricts to zero. Thus all these classes survive the formal perturbative supercharge. Through physical level 30 the 1260 charge tuples give $1009436+1060654=2070090$ permanent classes. Including levels 31 through 33 gives $1014298+1072008=2086306$. Replacing the previous 46-diagram contribution in the registered full-window lower bound gives

$$
4885425-1784195+2070090=5171320.
$$

For a differential of order $r$, let $q$ be the total Taylor degree of its source and $j$ its physical level. The target degree is $q-r$. A derivative-free source has a closed completion through level 30. Any other source has at least one dotted slot, hence $j\geq 2q+1$. A target outside the proved Cartan injection has $q-r\geq12$. Any remaining arrow therefore satisfies

$$
j\geq 2(12+r)+1.
$$

All first differentials vanish through level 26, all second differentials through level 28, and every order of at least three through level 30. The minimum cost of the three odd charges of an order-$r$ source is $6r$, so orders above five have no source in this window. At levels 29 and 30 the surviving charge test for order two requires degree fourteen. The two dotted directions contribute one or two slots respectively. Subtracting two slots of each of the three odd flavours gives $2\binom{9}{2}=72$ and $3\binom{8}{2}=84$ ordinary charge pairs before further symmetry and cohomology restrictions. [Complete character and charge-pair inventory](data/su3-degree11-complete.json) · [Pagewise Cartan theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

~~~sh
python -B rotation_minors.py --repository "$production" --colours 3 --prime 1000003 \
  --weight 4 4 1 1 1 --weight 4 4 3 0 0 --scratch "$scratch/eleven-mixed" --out "$scratch/mixed.zip"
cmp "$scratch/mixed.zip" data/su3-degree11-singlet-and-flavour.zip
python -B rotation_minors.py --repository "$production" --colours 3 --prime 1000003 \
  --weight 5 0 2 2 2 --weight 5 0 3 3 0 --weight 5 2 4 0 0 \
  --scratch "$scratch/eleven-last" --out "$scratch/last.zip"
cmp "$scratch/last.zip" data/su3-degree11-last-rotations.zip
for packet in su3-degree11-singlet-and-flavour su3-degree11-last-rotations
do
  python -B review_rotation_minors.py --repository "$production" \
    --archive "data/$packet.zip" --verify "data/$packet-review.json"
done
python -B degree_eleven_rotations.py --repository "$production" \
  --packet data/su3-level23-rotation.zip data/su3-level23-rotation-review.json \
  --packet data/su3-degree11-rotation-extra.zip data/su3-degree11-rotation-extra-review.json \
  --packet data/su3-level24-rotation.zip data/su3-level24-rotation-review.json \
  --packet data/su3-degree11-pure-rotations.zip data/su3-degree11-pure-review.json \
  --packet data/su3-degree11-singlet-and-flavour.zip data/su3-degree11-singlet-and-flavour-review.json \
  --packet data/su3-degree11-last-rotations.zip data/su3-degree11-last-rotations-review.json \
  --verify data/su3-degree11-all-rotations.json
python -B degree_eleven_complete.py --repository "$production" --verify data/su3-degree11-complete.json
~~~

## Degree-twelve survivors from the finite cochain character

At physical levels 25 and 26 every perturbative differential vanishes. At fixed ordinary charge and charge conjugation, the alternating sum of the finite cochain dimensions equals the alternating sum of the classical cohomology dimensions. Its absolute value bounds the total cohomology dimension from below. The two levels contain 510 and 615 ordinary charges respectively.

| Physical level | Taylor degree 9 | Degree 10 | Degree 11 | Degree 12 | Degree 13 | Permanent lower bound |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 4080 | 131208 | 336840 | 90024 | 0 | 562152 |
| 26 | 663 | 76023 | 475221 | 339906 | 19092 | 910905 |

Projection on the twelve labelled Taylor slots gives the index of each diagram in both charge conjugations. Ordinary strip characters reproduce the finite native cochain indices at every degree-twelve charge in these levels. Subtract the diagrams of width at most three and the wider hooks already counted. The new diagrams contribute

$$
90024-59442-2070=28512,\qquad 339906-121902-13923=204081 .
$$

For example, $(4,2,2,1,1,1,1)$ occurs with weight multiplicities 120 and 630 at these two levels. Its two parity index bounds are 33 and 27. This single diagram contributes $120(33+27)=7200$ and $630(33+27)=37800$. [Ordinary charges, disjoint contributions and exact indices](data/su3-levels25-26-indices.json)

At degree twelve all outgoing targets have degree at most eleven and inject into the Cartan. To bound incoming images, take a dotted rotation highest weight $(u,v)$ with $u\geq v$ and $u+v=j-24$. Its spin is $(u-v)/2$. An order-$r$ source has $u+v-2r$ dotted slots and hence spin at most $(u+v-2r)/2$. The differential preserves dotted spin. Thus $r>v$ excludes an incoming map on the whole multiplet of dimension $u-v+1$.

For $r=1$ at target letter length $Y$, the source has thirteen Taylor slots on $Y$ letters. Two inputs occupy at most $13-(Y-2)=15-Y$ slots. For $Y\geq6$ the nine-slot reverse Ward identity makes the induced first differential a Taylor intertwiner up to its determinant weight. In the 48 remaining degree-twelve diagrams the first row exceeds three and the diagram is not a hook. For 32 of them the second row has length at most three. In the putative source the second row then has length at most two, although all three odd highest-weight entries must be positive. There is no such polynomial source. Enumeration of the degree-thirteen highest weights gives the same 32 exclusions. [Nine-slot rational identity](data/reverse-ward-nine.json) · [Native Ward equations](data/reverse-ward-nine-native.json)

The length bound uses only finite cochain dimensions. In one diagram and one conjugation parity, a rank-$k$ classical differential pairs $k$ dimensions in adjacent lengths. Their incoming and outgoing ranks together are bounded by the cochain dimension at each length. To minimize the cohomology in a final interval of lengths, pair from the largest length downwards, ending with the edge entering that interval. Moving a pair from the preceding edge to an available last edge covers at least as many dimensions in the interval. A separate upper bound assigns each length price 0, 1 or 2. Require the two prices on every edge to sum to at least the number of its endpoints in the interval. The price-weighted sum of the cochain dimensions bounds all cancellations. Minimizing over the three prices gives exactly the constructed cancellation in every diagram and parity. Both calculations are applied once to all lengths and once to $Y\geq6$. [Adjacent rank and independent price calculations](degree_twelve_protected_weights.py)

At levels 27 and 28 all orders above one already vanish. At levels 29 and 30 the length-six bound below uses only dotted multiplets with $v=1$, which admit no second-order source. The $v=0$ multiplets admit no incoming source at any order. Dotted highest-weight subtraction and restriction of the twelve-slot permutation character give identical full multiplet dimensions. In the permutation calculation an odd cycle of length $k$ has trace $3(-1)^{k-1}$ on the three flavour coordinates.

| Level | All lengths at $v=0$ | Additional protected multiplets at $Y\geq6$ | Additional permanent lower bound |
|---:|---:|---:|---:|
| 27 | 389080 | 210726 | 599806 |
| 28 | 464220 | 552567 | 1016787 |
| 29 | 352566 | 513696 | 866262 |
| 30 | 187747 | 289485 | 477232 |

The level and diagram supports are disjoint from the previously counted narrow diagrams and hooks. The registered lower bound on formal permanent dimensions becomes

$$
5171320+28512+204081+599806+1016787+866262+477232=8364000 .
$$

The two narrow second-order targets at levels 29 and 30 remain unresolved. [Length bounds and individual dotted multiplets](data/su3-degree12-protected-weights.json)

~~~sh
python -B levels25_26_indices.py --repository "$production" --verify data/su3-levels25-26-indices.json
python -B degree_twelve_protected_weights.py --repository "$production" --verify data/su3-degree12-protected-weights.json
~~~

## Three-colour proper products with one dotted slot at level 25

At Taylor degree twelve, one dotted slot and eleven flavour slots give physical level 25. The two dotted directions and the 78 flavour weights give $2\cdot78=156$ charges. At all sixteen dominant charges, the products of positive-degree classes have at least 90,018 independent diagonal restrictions after summing their orbit dimensions. The only deficit from the signed index occurs at dotted-first charge $(1,0,4,4,3)$ and its five permutations. [Integral trace and coefficient minors](data/su3-level25-one-dot-span.zip) · [Independent evaluations of both dressing spaces](data/su3-level25-one-dot-span-review.json)

The length-nine Taylor diagram $(3,3,3,3)$ has one Cartan-null copy. Its derivative-free component is a proper product, since the graviton products span that component and a single three-colour graviton has Taylor degree at most five. Each forward shear acts by the graded product rule. The one-dot part has one component at each of those six charges. They remain independent of the detected products because they restrict to zero and occupy distinct weights. All differentials vanish at this level. Thus the proper products already give at least $90018+6=90024$ permanent classes in this sector.

Removing the single dotted slot from a translation gives a derivative-free level-22 parent. All 6729 parent classes are proper products. Translation preserves their product span. The independently measured Cartan minors attain the upper bound given by the two parent spaces, so the translation rank and its intersection with proper products are both $2\cdot6729=13458$. [Parent census](data/su3-bmn-sources.json) · [Derivative-free Cartan kernel](data/su3-degree12-restriction.json)

At the rotation highest weight $(1,0,4,4,3)$, the length-nine middle dimension and adjacent ranks give $3694-2272-1418=4$. Stacking Cartan restriction with the outgoing differential gives a kernel of dimension at most $3694-2272-1421=1$. The known null copy attains this bound. Across all lengths the three Taylor diagrams are $(3,3,3,2,1)$, $(3,3,3,3)$ and $(4,3,3,2)$, each once. The lower bounds below attain the adjacent-rank upper bounds at every length. After subtracting the two narrow diagrams, $(4,3,3,2)$ has exactly $3,9,10,2$ proper-product copies at lengths $6,7,8,9$ and zero elsewhere. [Complete adjacent minors](data/su3-level25-rotations.zip) · [Independent kernel calculation at a second prime](data/su3-level25-rotations-review.json)

For the other diagrams, the complete product image over the field of $1000003$ elements gives a rational lower bound **in each flavour representation**. To see this, take the integral diagonal coefficient lattice with denominators prime to $1000003$. Every possible nonzero proper factor has at most ten Taylor slots. For zero or one fixed dotted slot, all 30,071 integral parent vectors in 505 charge spaces retain their full ranks after reduction. A square minor invertible at this prime gives a left inverse over this coefficient ring. Thus the parent vectors span the intersection of their rational spaces with the coefficient lattice. Flavour rotations preserve these lattices. The reduced products consequently span a flavour submodule inside the reduction of the saturated rational product image. [Parent-rank check and complete product-column elimination](one_dot_product_ranks.py) · [Character by length and charge](data/su3-one-dot-product-ranks.json)

The flavour degree is eleven. The order $11!$ is invertible at the certificate prime, so the permutation algebra on the eleven slots is split semisimple. Its centralizer on tensor space is a product of matrix algebras, giving the same polynomial Schur characters there as over the rationals. The saturated rational space has the same weight dimensions after reduction. Inclusion of the reduced product submodule therefore bounds each rational highest-weight multiplicity from below. Direct expansion of these highest weights recovers all 156 ordinary product ranks.

Multiplication and diagonal restriction commute with polarizing the twelve Taylor slots. In the multilinear coefficient spaces both are permutation-equivariant. Projection to a Taylor diagram over the rationals therefore transports the detected copies to every weight of the diagram. With only one dotted slot, a diagram wider than three must have just one box in its fourth column. Removing that box gives the transpose of the flavour highest weight. Subtracting the known narrow Cartan multiplicities isolates the following lower bounds. Signed permutation characters independently give the same branching as strip addition. Each detected copy is permanent because every outgoing target has degree at most eleven and injects into the Cartan, while every incoming image restricts to zero. [Pagewise Cartan theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

| Four-column non-hook diagram | Proper-product copies detected |
|---|---:|
| $(4,2,1,1,1,1,1,1)$ | 53 |
| $(4,2,2,1,1,1,1)$ | 60 |
| $(4,2,2,2,1,1)$ | 44 |
| $(4,2,2,2,2)$ | 16 |
| $(4,3,1,1,1,1,1)$ | 69 |
| $(4,3,2,1,1,1)$ | 100 |
| $(4,3,2,2,1)$ | 70 |
| $(4,3,3,1,1)$ | 43 |
| $(4,3,3,2)$ | 24 |

| Level | Permanent proper-product dimensions in the nine diagrams | Already in the lower bound | Increase |
|---:|---:|---:|---:|
| 25 | 28512 | 28512 | 0 |
| 26 | 157131 | 157131 | 0 |
| 27 | 344034 | 335286 | 8748 |
| 28 | 387351 | 370443 | 16908 |
| 29 | 239022 | 109476 | 129546 |
| 30 | 77544 | 0 | 77544 |

Subtracting the old bound separately within each dotted-spin multiplet gives $8364000+8748+16908+129546+77544=8596746$ formal permanent dimensions through level 30. The full level-25 primitive quotient remains open. [Length multiplicities, overlap calculation and complete balanced rotation](data/su3-one-dot-product-diagrams.json)

~~~sh
python -B dressed_representatives.py --repository "$production" --colours 3 --level 22 \
  --previous "$scratch/su3-parent21.zip" --factors "$scratch/su3-parent19.zip" \
  --previous-receipt data/su3-level21-parents-review.json --out "$scratch/su3-parent22.zip" \
  --receipt "$scratch/su3-parent22.json"
cmp "$scratch/su3-parent22.json" data/su3-level22-parents-review.json
python -B cartan_level_span.py --repository "$production" --colours 3 --level 25 \
  --dotted-degree 1 --allow-partial --compact --base "$scratch/su3-parent22.zip" \
  --scratch "$scratch/su3-level25" --out "$scratch/su3-level25-one-dot-span.zip"
cmp "$scratch/su3-level25-one-dot-span.zip" data/su3-level25-one-dot-span.zip
python -B review_cartan_level_span.py --repository "$production" --colours 3 --level 25 \
  --dotted-degree 1 --base "$scratch/su3-parent22.zip" --archive data/su3-level25-one-dot-span.zip \
  --out "$scratch/su3-level25-one-dot-span-review.json"
cmp "$scratch/su3-level25-one-dot-span-review.json" data/su3-level25-one-dot-span-review.json
python -B rotation_minors.py --repository "$production" --colours 3 --prime 1000003 --weight 1 0 4 4 3 \
  --scratch "$scratch/su3-level25-rotations" --out "$scratch/su3-level25-rotations.zip"
cmp "$scratch/su3-level25-rotations.zip" data/su3-level25-rotations.zip
python -B review_rotation_minors.py --repository "$production" --archive data/su3-level25-rotations.zip \
  --verify data/su3-level25-rotations-review.json
python -B one_dot_product_ranks.py --repository "$production" --base "$scratch/su3-parent22.zip" \
  --verify data/su3-one-dot-product-ranks.json
python -B one_dot_product_diagrams.py --repository "$production" --source "$scratch/su3-bmn.json" \
  --verify data/su3-one-dot-product-diagrams.json
~~~

## Five and seven dotted slots at three-colour level 25

Five dotted slots give Taylor degree ten. Seven give degree nine. In both degrees the classical cohomology injects into diagonal restriction, and all its classes survive formally at level 25. The signed finite cochain characters in the two conjugation parities give $63012+68196=131208$ and $1254+2826=4080$ classes, respectively. [Degree-ten calculation](data/su3-degree10-census.json) · [Degree-nine calculation](data/su3-cartan-target-support.json) · [Page exclusions](data/su3-degree11-complete.json)

| Dotted slots | Charges | Proper products | Translations | Intersection | Sum of the two images | Primitive quotient |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 126 | 131166 | 78924 | 78888 | 131202 | 6 |
| 7 | 48 | 3888 | 3126 | 2934 | 4080 | 0 |

At seven slots the selected diagonal coefficients separate a basis of the whole cohomology. At five slots they separate the joint dressing image in every charge. The only deficit is one negative-parity class in each of the six permutations of $(3,2,2,2,1)$, with the two dotted labels permuted separately from the three flavour labels. The seven-letter diagram $(5,5)$ supplies one class at each of these weights. Its pure dotted component is outside the stable, product and translation images together, and polarization preserves the three images. This bounds the dimension of their sum at five slots by $131208-6=131202$. The selected coefficients attain that bound. All dressing parents have stable representatives, so the fortuitous quotient has dimension six. [Primitive and independent replay](data/su3-pure-dotted-primitive-review.json) · [Parent certificate](data/su3-level22-parents-review.json)

An independent calculation reconstructs the integral coefficients of each selected trace from the parent words. A matching of the nonzero entries bounds a matrix rank from above. A nonzero minor modulo $1000003$ bounds it from below. For each connected component where the bounds differ, the reviewer computes the rational rank by integer elimination. The selected joint minor makes the coefficient projection injective on the dressing space. Thus independent ranks of the proper and translation columns give the two intersections by subtraction. [Five-slot determinants](data/su3-level25-five-dot-span.zip) · [Seven-slot determinants](data/su3-level25-seven-dot-span.zip) · [Independent coefficient evaluation](review_dressing_coefficients.py) · [Charge-by-charge comparison](level25_dressings.py) · [Combined receipt](data/su3-level25-five-seven-dressings.json)

~~~sh
for dots in 5 7; do
  word=five
  if [ "$dots" = 7 ]; then word=seven; fi
  python -B cartan_level_span.py --repository "$production" --colours 3 --level 25 \
    --dotted-degree "$dots" --allow-partial --compact --base "$scratch/su3-parent22.zip" \
    --scratch "$scratch/su3-level25" --out "$scratch/su3-level25-${word}-dot-span.zip"
  cmp "$scratch/su3-level25-${word}-dot-span.zip" "data/su3-level25-${word}-dot-span.zip"
  python -B review_cartan_level_span.py --repository "$production" --colours 3 --level 25 \
    --dotted-degree "$dots" --base "$scratch/su3-parent22.zip" --archive "data/su3-level25-${word}-dot-span.zip" \
    --out "$scratch/su3-level25-${word}-dot-span-review.json"
  cmp "$scratch/su3-level25-${word}-dot-span-review.json" "data/su3-level25-${word}-dot-span-review.json"
done
python -B level25_dressings.py --verify data/su3-level25-five-seven-dressings.json
~~~

## Complete three-colour level-25 cohomology

The classical differential $Q_0$ preserves the Taylor diagram and the colour-conjugation parity. In each parity the absolute Euler characteristic of a diagram bounds its total cohomology from below. In each rotation highest weight, subtract the ranks of its two adjacent $Q_0$ maps from each finite cochain dimension. Replacing either rank by the size of a nonzero minor gives an upper bound over the rationals. The finite dimensions come independently from the Weyl character. At the following weights the sum of the upper bounds equals the sum of the diagram lower bounds, counted with their rotation multiplicities. Each summand therefore attains its bound. [Native calculations and signed-character comparison](level25_cohomology.py)

| Dotted-first rotation weight | Total cohomology |
|---|---:|
| $(1,0,4,4,3)$ | 36 |
| $(1,0,5,3,3)$ | 65 |
| $(1,0,5,4,2)$ | 114 |
| $(1,0,6,3,2)$ | 168 |
| $(2,0,5,5,0)$ | 25 |
| $(2,0,6,4,0)$ | 70 |
| $(2,0,7,3,0)$ | 101 |
| $(3,2,7,0,0)$ | 167 |

For example, length nine gives $6434-3668-2735=31$ at $(1,0,5,4,2)$, and $5623-2973-2592=58$ at $(1,0,6,3,2)$. The minors use $1000003$. Fresh frames at $1000033$ reproduce each adjacent rank. At the two largest weights the second calculation eliminates rows as each target skeleton is evaluated. Both calculations use the pinned native letter differential. [First rotation](data/su3-level25-adjacent-533.zip) · [Second rotation](data/su3-level25-adjacent-542.zip) · [Third rotation](data/su3-level25-adjacent-632.zip) · [Independent row elimination](review_adjacent_edge.cpp)

The nine four-column non-hook diagrams in the preceding product calculation are now exhausted by those products at every length. Together with the derivative-free diagrams and the hooks, they exhaust the one-dot sector. At level 25 every perturbative differential vanishes by the degree-eleven target theorem. The 510 ordinary charges have the following exact formal permanent dimensions. [All charge and diagram checks](data/su3-level25-cohomology.json) · [Perturbative orders](data/su3-degree11-complete.json)

| Taylor degree | Charges | Negative conjugation parity | Positive conjugation parity | Total |
|---:|---:|---:|---:|---:|
| 9 | 48 | 1254 | 2826 | 4080 |
| 10 | 126 | 63012 | 68196 | 131208 |
| 11 | 180 | 168588 | 168252 | 336840 |
| 12 | 156 | 44922 | 45102 | 90024 |
| **All** | **510** | **277776** | **284376** | **562152** |

Through level 25 the cumulative dimension is $872958+562152=1435110$. All $90024$ one-dot classes are proper products and exactly $13458$ are translations. The remaining dressing calculation at this level concerns the $180$ three-dot charges.

At Taylor degree twelve, the derivative-free source, hook determinants and new product multiplicities fix 34 diagrams by letter length. Strip tableaux and signed permutation cycles give identical multiplicities at every weight. Exactly 409 ordinary charges in levels 24 through 30 contain only those diagrams. None overlaps the two remaining incoming channels for the narrow degree-twelve kernel. Their dimensions are therefore permanent. [Length multiplicities and all 409 charges](data/su3-degree12-exact-charges.json) · [Independent character reconstruction](degree_twelve_exact_charges.py) · [Derivative-free input for the replay](https://github.com/davidsd/fortuity-ai/blob/4256f207986029540060fb44dd494746828f65ce/data/su3/bmn_hw_cohomology_j30.json)

At level 26 this resolves 99 of the 198 degree-twelve charges. The complete other Taylor degrees give

$$
663+76023+475221+29751+19092=600750
$$

across $27+105+180+99+105=516$ ordinary charges. The 99 remaining charges contribute at least $310155$, so the full-level lower bound is $910905$. [Exact charges and remaining inventory](data/su3-degree12-exact-charges.json)

~~~sh
python -B rotation_minors.py --repository "$production" --colours 3 --prime 1000003 \
  --weight 2 0 5 5 0 --weight 2 0 6 4 0 --weight 2 0 7 3 0 --weight 3 2 7 0 0 \
  --scratch "$scratch/su3-narrow-rotations" --out "$scratch/su3-degree12-narrow-flavour-minors.zip"
cmp "$scratch/su3-degree12-narrow-flavour-minors.zip" data/su3-degree12-narrow-flavour-minors.zip
python -B review_rotation_minors.py --repository "$production" --archive data/su3-degree12-narrow-flavour-minors.zip \
  --verify data/su3-degree12-narrow-flavour-review.json
replay_edge() {
  label=$1
  shift
  python -B adjacent_rotation.py --repository "$production" --colours 3 \
    --scratch "$scratch/su3-level25-edges" --out "$scratch/su3-level25-adjacent-$label.zip" "$@"
  cmp "$scratch/su3-level25-adjacent-$label.zip" "data/su3-level25-adjacent-$label.zip"
}
replay_edge 533 --weight 1 0 5 3 3
replay_edge 542 --weight 1 0 5 4 2 --stream-review
replay_edge 632 --weight 1 0 6 3 2 --stream-review --edge-minors
python -B level25_cohomology.py --repository "$production" --verify data/su3-level25-cohomology.json
python -B degree_twelve_exact_charges.py --repository "$production" --source "$scratch/su3-bmn.json" \
  --verify data/su3-degree12-exact-charges.json
~~~

## Proper products and translations at Taylor degrees nine and ten

At fixed Taylor degree and letter length, distribute the labelled slots between two nonconstant factors. This makes the proper-product image a rational permutation submodule. Projecting each dotted species symmetrically and each theta species antisymmetrically recovers its ordinary weight spaces. The reviewed weight ranks therefore determine the multiplicity of every Taylor diagram by an integer linear system. At three colours the character determinants are $-1,-1$ at degrees nine and ten. At four colours the degree-nine determinant is $-1$. Reversing the order of the charges and using strip tableaux gives independent determinants $-1,-1,+1$, respectively. Reconstruction agrees at every measured weight. [Character reconstruction](taylor_dressing_characters.py) · [Independent inversion and native actions](review_taylor_dressings.py)

| Colours | Taylor degree | Charges | Permanent | Proper products | Translations | Intersection | Quotient by both |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 9 | 715 | 187798 | 187122 | 93127 | 92451 | 0 |
| 4 | 9 | 715 | 342415 | 341083 | 155778 | 154446 | 0 |
| 3 | 10 | 1001 | 634054 | 633210 | 321506 | 320726 | 64 |

At degree nine the only summands outside proper products are the length-two hook $(8,1)$ and the length-three hook $(7,1,1)$, together with the length-four hook $(6,1,1,1)$ at four colours. At three-colour degree ten they are $(9,1)$ at length two, $(8,1,1)$ at length three, and $(5,5)$ at length seven. Each occurs once. On the one-direction current-algebra face, each surviving hook has a single-graviton trace coefficient outside products. Its nonzero projection generates the corresponding irreducible quotient. For a coefficient of $\operatorname{Tr}(d\Psi)^Y$ at degree $q$ and length $Y$, the outer Taylor degree is $q-Y$. At most three outer slots are odd. In every listed hook $q-Y-3>0$, so each coefficient is a dotted translation of a graviton coefficient. Polarization preserves the span of these trace coefficients. All nonzero proper factors have Taylor degree at most eight and lift to stable rank. The previously separated rectangle lies outside the joint stable, product and translation images. Thus its 64 components exhaust degree-ten fortuity. [Current-algebra traces](#one-dotted-direction-at-every-derivative-order) · [Lower-degree stable image](data/su3-schur8.json) · [Rectangle and its translation test](#the-primitive-three-colour-class-at-level-24)

For the translation ranks, let $z$ denote one dotted coordinate. On the native coefficient $[z^i]\Psi$, translation sends it to $(i+1)[z^{i+1}]\Psi$. The infinitesimal change of coordinate $z\mapsto z+\epsilon z^2$ sends the coefficient to $(i-1)[z^{i-1}]\Psi$ at first order, with zero for $i=0,1$. This change fixes the origin and preserves $Q_0\Psi=\Psi^2$, every finite-colour identity and letter length. Translation on invariant traces commutes with $Q_0$. The commutator of the lowering and raising **actions on coefficients**, in that order, multiplies a homogeneous polynomial of dotted degree $i$ by $2i$. The lowering action commutes with translation in the other direction.

Pass to cohomology modulo the image of the other translation. If a class of positive dotted degree $i$ is killed by raising, applying raising to its $r$-fold lowering gives $-r(2i-r+1)$ times its $(r-1)$-fold lowering. The $(i+1)$-fold lowering is zero by degree. The coefficients are nonzero for $1\le r\le i+1$, so descending induction gives zero for the original class. Hence when one final dotted degree is at least two, an equality of the two translated classes forces the first parent to be a translation in the other direction. Individual translations are injective on the Cartan-detected parents here. Indeed, in a nonconstant diagonal polynomial a variable of maximal jet order produces its distinct raised variable with coefficient a nonzero multiple of the corresponding even or exterior partial derivative.

Consequently at dotted degree $(a,b)$ the joint translation rank equals the two single-parent dimensions minus the common-parent dimension at $(a-1,b-1)$, separately at each length and fixed theta weight. A negative parent degree contributes zero. For $(1,1)$ we use the independently evaluated native minors. The resulting translation and intersection ranks agree in 6230 and 7931 measured charge/length blocks at three colours and 4150 at four colours. The independent native check also passes 802 lowering–differential identities, 1604 commutators and 802 invariant-trace translation identities. [Three-colour ranks](data/su3-dressing-characters.json) · [Four-colour ranks](data/su4-dressing-characters.json) · [Three-colour review](data/su3-dressing-characters-review.json) · [Four-colour review](data/su4-dressing-characters-review.json)

~~~sh
for n in 3 4; do
  python -B taylor_dressing_characters.py --repository "$production" --colours "$n" \
    --verify "data/su$n-dressing-characters.json"
  python -B review_taylor_dressings.py --repository "$production" --packet "data/su$n-dressing-characters.json" \
    --verify "data/su$n-dressing-characters-review.json"
done
~~~

## Complete three-colour level-25 dressing quotient

At three dotted slots the balanced weight $(2,1,3,3,2)$ has proper-product ranks $6,85,1139,2916,3124,1422,278,16$ at lengths four through eleven. Their sum is $8986$ and exhausts both parity indices. Every one of the twenty possible dotted-spin and flavour irreducibles contains this balanced weight, with multiplicity one, two or three. The quotient by products is a rotation submodule quotient. Its vanishing at the balanced weight therefore implies its vanishing at all 180 ordinary weights. Independently evaluating the basis of every dominant weight reproduces all 116 signed determinants, with total minor order 41344. [Native product and translation coefficients](data/su3-level25-three-dot-span.zip) · [Independent determinants and character proof](level25_complete.py)

For the largest matrices, retain a column basis in each consecutive batch and merge adjacent bases. Every discarded column is a combination of earlier columns in its batch. Induction gives the original lexicographically first column basis, and restriction to that basis preserves every row dependence. The independently computed determinants consequently use the original monomial order. At the balanced weight the length-eight determinant is $978650$ modulo $1000003$. The translation rank there is $724+369-81=1012$.

| Dotted slots | Charges | Permanent | Proper products | Translations | Intersection | Joint quotient |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 156 | 90024 | 90024 | 13458 | 13458 | 0 |
| 3 | 180 | 336840 | 336840 | 132564 | 132564 | 0 |
| 5 | 126 | 131208 | 131166 | 78924 | 78888 | 6 |
| 7 | 48 | 4080 | 3888 | 3126 | 2934 | 0 |
| **All** | **510** | **562152** | **561918** | **228072** | **227844** | **6** |

The image from stable rank has dimension $562146$. The six remaining classes are exactly the level-25 weights of the seven-letter rectangle $(5,5)$. [Complete charge, length and determinant receipt](data/su3-level25-complete.json)

~~~sh
python -B cartan_level_span.py --repository "$production" --colours 3 --level 25 \
  --dotted-degree 3 --allow-partial --compact --base "$scratch/su3-parent22.zip" \
  --scratch "$scratch/su3-level25" --out "$scratch/su3-level25-three-dot-span.zip"
cmp "$scratch/su3-level25-three-dot-span.zip" data/su3-level25-three-dot-span.zip
python -B level25_complete.py --repository "$production" --base "$scratch/su3-parent22.zip" \
  --packet data/su3-level25-three-dot-span.zip --all-minors --verify data/su3-level25-complete.json
~~~

## Three-colour level-26 cohomology and translations

At the six dotted-first rotation highest weights below, the ranks of the two adjacent classical differentials bound cohomology from above at each letter length. The sum of the absolute Euler characteristics in the two charge-conjugation parities bounds it from below in each Taylor diagram. The two bounds agree after restriction to each rotation weight. For example, at length eight and weight $(2,2,4,4,0)$ the exact dimension is $8301-3476-4753=72$. The first calculation records the nonzero minors at $1000003$. Independent frames at $1000033$ give the same adjacent ranks. [First two rotation columns](data/su3-degree12-two-dot-extremes.zip) · [Independent review](data/su3-degree12-two-dot-extremes-review.json) · [Length-eight example](data/su3-degree12-edge-22440.zip)

| Rotation weight | $(2,2,4,4,0)$ | $(3,0,5,4,0)$ | $(3,0,6,3,0)$ | $(3,3,6,0,0)$ | $(4,1,7,0,0)$ | $(4,2,6,0,0)$ |
|---|---:|---:|---:|---:|---:|---:|
| Exact dimension | 157 | 136 | 225 | 147 | 198 | 321 |

Subtracting the previously determined Taylor multiplicities gives six further degree-twelve diagrams by length. At physical level 26 this increases the exact coverage from 99 to 162 of the 198 degree-twelve charges. Across all degrees the 579 resolved charges have $358350+367143=725493$ formal permanent classes. The signed index gives a further lower bound of $185412$ on the other 36 charges. [Length vectors, parity checks and remaining charges](data/su3-level26-reconstructed-progress.json) · [Taylor-character reconstruction](level26_cohomology.py)

Each dotted translation maps level 23 into level 26 at the same letter length. The two individual images are injective because their parent classes restrict independently to nonconstant diagonal jet polynomials. The two translations commute, so translating a level-20 class in both directions gives a common image. For final dotted degree at least two in either direction, the lowering identity proves that every common image arises this way. A zero component gives zero intersection. This leaves dotted degrees $(1,1)$. [Translation and lowering on the native coefficients](#proper-products-and-translations-at-taylor-degrees-nine-and-ten)

At the balanced flavour weight $(4,3,3)$, take both sets of translated level-23 trace representatives. For lengths six through eleven their single-parent dimensions are $(53,261,447,362,151,27)$, and the common level-20 dimensions are $(15,52,67,46,13,0)$. Thus the joint ranks are at most $(91,470,827,678,289,54)$. Evaluating the native diagonal coefficients gives minors of precisely those orders, with determinants $(241401,473552,18700,285967,591964,144686)$ modulo $1000003$. A second implementation differentiates the trace words and recovers the same six determinants. The intersection modulo the double translations is a polynomial flavour representation of degree ten. Every possible irreducible contains $(4,3,3)$, as checked by two flavour character calculations. Its vanishing at this weight proves vanishing in all 66 mixed charges. [Native coefficient and flavour tests](level26_corner.py) · [Selected monomials and determinants](data/su3-level26-mixed-translations.json)

| Taylor degree | Charges | Each single image | Intersection | Joint translation image |
|---:|---:|---:|---:|---:|
| 9 | 27 | 372 | 201 | 543 |
| 10 | 105 | 31824 | 12357 | 51291 |
| 11 | 180 | 130410 | 29859 | 230961 |
| 12 | 198 | 47790 | 3819 | 91761 |
| 13 | 105 | 0 | 0 | 0 |
| **All** | **615** | **210396** | **46236** | **374556** |

All perturbative differentials at this level vanish. The joint translation image has dimension $210396+210396-46236=374556$. The formal cohomology modulo translations has dimension at least $910905-374556=536349$. [Charge and length ranks](data/su3-level26-translations.json) · [Independent parent counts and lower-degree checks](level26_translations.py) · [Page cutoffs](data/su3-degree11-complete.json)

~~~sh
python -B rotation_minors.py --repository "$production" --colours 3 --prime 1000003 \
  --weight 3 3 6 0 0 --weight 4 1 7 0 0 --scratch "$scratch/rotations" \
  --out "$scratch/su3-degree12-two-dot-extremes.zip"
cmp "$scratch/su3-degree12-two-dot-extremes.zip" data/su3-degree12-two-dot-extremes.zip
python -B review_rotation_minors.py --repository "$production" --archive data/su3-degree12-two-dot-extremes.zip \
  --verify data/su3-degree12-two-dot-extremes-review.json
replay_level26_edge() {
  label=$1
  shift
  python -B adjacent_rotation.py --repository "$production" --colours 3 --stream-review \
    --scratch "$scratch/edges" --out "$scratch/su3-degree12-edge-$label.zip" "$@"
  cmp "$scratch/su3-degree12-edge-$label.zip" "data/su3-degree12-edge-$label.zip"
}
replay_level26_edge 22440 --sparse-minors --weight 2 2 4 4 0
replay_level26_edge 30540 --edge-minors --weight 3 0 5 4 0
replay_level26_edge 30630 --edge-minors --weight 3 0 6 3 0
replay_level26_edge 42600 --edge-minors --weight 4 2 6 0 0
python -B level26_cohomology.py --repository "$production" --source "$scratch/su3-bmn.json" \
  --rotations data/su3-degree12-two-dot-extremes.zip --review data/su3-degree12-two-dot-extremes-review.json \
  --edges data/su3-degree12-edge-22440.zip data/su3-degree12-edge-30540.zip \
    data/su3-degree12-edge-30630.zip data/su3-degree12-edge-42600.zip \
  --verify data/su3-level26-reconstructed-progress.json
python -B level26_corner.py --repository "$production" --base "$scratch/su3-parent20.zip" \
  --verify data/su3-level26-mixed-translations.json
python -B level26_translations.py --mixed data/su3-level26-mixed-translations.json \
  --verify data/su3-level26-translations.json
~~~

## Translation ranks modulo proper products

Choose one dotted coordinate $z$. Change it to $z+\epsilon z^2$ and each of the three exterior coordinates $\theta^I$ to $(1+\epsilon z)\theta^I$, to first order in $\epsilon$. This fixes the origin. Substitution in $Q_0\Psi=\Psi^2$ commutes with the differential and preserves trace identities. On a native letter with $i$ powers of $z$ and $t$ exterior coordinates, the linear term lowers $i$ to $i-1$ with coefficient $i-1+t$ when $i>0$, and vanishes when $i=0$. Translation raises $i$ to $i+1$ with coefficient $i+1$. The commutator in lowering–raising order acts by

$$
(i+1)(i+t)-i(i-1+t)=2i+t .
$$

Both operations are derivations on invariant traces, so $i$ and $t$ add across letters. Lowering commutes with translation in the other dotted coordinate. The actions descend to classical cohomology, to the subspace of proper products and to the quotient by proper products. Every positive-degree factor lowers to a positive-degree factor or to zero. [Native commutators and differential checks](translation_ward.py)

In each of these three spaces, also pass to the quotient by the other translation. If translation kills a class, translating its $r$-fold lowering gives $-r(2i+t-r+1)$ times its $(r-1)$-fold lowering. At $r=i+1$ the left side vanishes. For $i+t>0$, descending induction shows the class itself is zero. Thus any common image comes from a double translation whenever a parent has positive degree in the chosen direction or has an exterior slot. For individual injectivity on a parent supported entirely in the opposite dotted coordinate, multiply that coordinate by $1+\epsilon z$ as well. Its positive degree then adds to the commutator and the same induction applies. For the remaining pure dotted target $(1,1)$ the single-slot parent traces vanish by tracelessness. The vacuum has zero translation.

Consequently, at fixed charge, length and parity the joint translation rank is the sum of the two single-parent dimensions minus the double-parent dimension. Applying the same formula in the quotient by products and subtracting gives the intersection with products. Equivalently, replace each parent dimension in the first formula by its proper-product rank. At physical level $j\ge 7$ both single-parent sums run over level $j-3$, and the common parents run over $j-6$.

| Colours | Level | Classical joint translations | Intersection with products | Translations modulo products |
|---:|---:|---:|---:|---:|
| 3 | 26 | 374556 | 374325 | 231 |
| 3 | 27 | 612548 | 612262 | 286 |
| 3 | 28 | 996462 | 996189 | 273 |
| 4 | 23 | 175422 | 174972 | 450 |
| 4 | 24 | 307573 | 307117 | 456 |
| 4 | 25 | 536316 | 535848 | 468 |

For example, at three-colour level 26 the product intersection is $2\cdot210198-46071=374325$. Its codimension in the translation image is $2(210396-210198)-(46236-46071)=231$. All 615 intersections are recorded individually by length. The calculation reproduces the earlier native translation and intersection ranks at 2498 dominant charge/length blocks and all 35 previously resolved whole levels from level seven onward. It checks 1640 lowering–differential identities and 2460 translation commutators on the native letters through physical level 30. [Exact ranks and checks](data/su-translation-ward.json)

~~~sh
python -B translation_ward.py --repository "$production" --verify data/su-translation-ward.json
~~~

## Exterior translations of the three-colour seven-letter rectangle

Start with the 229-term representative of the degree-ten Taylor diagram $(5,5)$ at pure dotted weight $(5,5,0,0,0)$. Apply the reverse shear in each of the six dotted-direction and flavour pairs. On traceless diagonal fields the successive supports have $24,86,278,726,1840,3108$ monomials. The forward shears in reverse order return exactly $7200$ times the original six-term diagonal polynomial. At the final weight $(2,2,2,2,2)$ the rectangle has multiplicity one. Its flavour representation is the square of the determinant. Undoing the shears therefore proves that this component survives the quotient by the stable image and all proper products. Every length-seven class of degree nine is a proper product, so every length-seven dotted translation into degree ten is a product as well. [Seed and stable-rank test](#the-primitive-three-colour-class-at-level-24) · [Degree-nine and degree-ten product characters](#proper-products-and-translations-at-taylor-degrees-nine-and-ten)

On a native letter $(a,b,S)$ with ordered exterior support $S$, translation in flavour $I$ inserts $I$ with sign $(-1)^{\#\{J\in S:J>I\}}$ and gives zero if $I\in S$. Exterior lowering in flavour $I$ removes it with the same sign times $|S|-1$. This lowering is induced by multiplying the exterior Euler vector field by $\theta^I$. It fixes the origin and commutes with both dotted translations. The exterior translation on the relative superfield subtracts its constant term. In its anticommutator with $Q_0\Psi=\Psi^2$ this subtraction acts by a simultaneous colour commutator, which vanishes on invariant traces. Both operations preserve products and restriction in colour.

On each letter the anticommutator of lowering in flavour $I$ and translation in flavour $J$ is the exterior Euler operator times $\delta^J{}_I$ minus the flavour operator replacing $I$ by $J$. For $I=J$ its eigenvalue is $|S|-\mathbf 1_{I\in S}$. The graded Leibniz rule gives the same identity on all traces. At the balanced weight each flavour occurs twice and the total exterior degree is six. After $s$ distinct exterior translations, lowering a newly inserted flavour recovers $(4+s)$ times the preceding vector modulo products. Lowering the original balanced vector lands in degree nine. An off-diagonal replacement annihilates the flavour determinant and commutes past insertions of flavours other than the one it removes. Reversing one, two or three insertions therefore recovers $4,20,120$ times the original balanced vector, respectively. The minima survive even after quotienting by dotted translations and the stable image. [Native derivations and finite-colour checks](odd_translation_rectangle.py)

The translations of order $r$ insert one graded symmetric set of $r$ slots. In the polarized character this adds a horizontal strip to $(5,5)$. Among its summands only $(5,5,r)$ reaches four dotted slots for $1\le r\le3$. At that minimum the flavour subsets give $3,3,1$ distinct weights. The coefficient of the first recorded monomial is $24/5$ for each subset. Independent left superderivatives applied in reverse order reproduce all $278204$ rational coefficients of the seed, its balanced component and its seven descendants. [Polynomials and characters](data/su3-odd-translation-rectangle.json) · [Independent coefficient replay](review_odd_translation_rectangle.py)

| Taylor diagram | Minimum level | Dimensions at the seven successive levels | Total | Through level 30 |
|---|---:|---|---:|---:|
| $(5,5,1)$ | 26 | $3,18,45,60,45,18,3$ | 192 | 171 |
| $(5,5,2)$ | 28 | $3,18,45,60,45,18,3$ | 192 | 66 |
| $(5,5,3)$ | 30 | $1,6,15,20,15,6,1$ | 64 | 1 |

Cartan restriction is nonzero on each exhibited copy and commutes with classical polarization, hence is injective on the copy. Under the pagewise Cartan theorem every incoming image restricts to zero. Every outgoing target of degree at most eleven is Cartan-injective. Only the first differential from degree thirteen can reach degree twelve. Its two inputs occupy at most $13-(7-2)=8$ Taylor slots, within the verified nine-slot Ward identity. The first-order shift sends the highest weight $(5,5\mid1,1,1)$ to $(6,6\mid0,0,0)$. The unique target diagram is $(6,6)$ at length seven. The two native primes give

$$
819-407-412=0.
$$

All $192+192+64=448$ dimensions thus survive every formal perturbative order. [Nine-slot Ward identity](#degree-twelve-cartan-kernel-and-the-first-differential) · [First-prime target minors](data/su3-pure-six-six-through-seven.zip) · [Second-prime kernel and character check](data/su3-pure-six-six-through-seven-review.json)

### The joint quotient and the dotted descendants

First take the classical quotient by the sum of the stable image and proper products at length seven. Its degree-ten part consists of the single $(5,5)$ copy. The one-slot translation domain has dimension $5\cdot64=320$. Adding one box gives just $(6,5)$ and $(5,5,1)$, of dimensions $128$ and $192$. The pure dotted derivative detects the first, and exterior lowering detects the second. Since they are inequivalent summands of multiplicity one, the map is injective. The two dotted directions span $2\cdot64=128$ dimensions. Passing to the dotted translation quotient leaves $320-128=192$ independent single exterior derivatives of the seed copy. [Pure dotted derivative and product test](#three-colour-degree-eleven-diagrams-at-pure-dotted-charge) · [Ranks and input checks](data/su3-rectangle-translation-quotient.json)

For $r=2,3$, fix a seed component with $t$ exterior slots. The six mutually anticommuting reverse shears applied to the pure seed identify this space with the $t$-th exterior power of the six dotted-direction and flavour pairs. Their top product is nonzero, so multiplying by the complementary shear product separates all subsets of a given size. Exterior lowering sends every seed component into degree-nine products. On $r$ external flavour slots followed by $t$ seed slots, lower once and translate again in the same flavour, summing over the three flavours. Commuting lowering through the $r$ translations gives $r(t+r-1)$ times the identity minus the sum of the $rt$ exchanges of one external and one seed flavour. The dotted label stays in its original seed slot. In the tensor basis each exchange has operator norm one. The restriction of the full sum to the exterior powers is self-adjoint, with upper bound $rt$. Thus the lowering and raising composite has least eigenvalue at least

$$
r(t+r-1)-rt=r(r-1)>0.
$$

Any relation in the joint quotient would give relations after every lowering, since exterior lowering commutes with dotted translation. Starting from the 192 independent first derivatives, the nonsingular composite excludes all relations for $r=2$ and then $r=3$. Direct graded commutation and explicit flavour exchanges give identical integer matrices in all fourteen sectors. Their orders at $r=2$ are $3,18,45,60,45,18,3$, and at $r=3$ they are $1,6,15,20,15,6,1$. Each determinant is positive. Finally the anticommutator of a forward shear and an exterior translation is a dotted translation or zero. Modulo dotted translations, forward shears therefore carry the minimum-level descendants to the exterior translations of every seed component. This proves the ranks in the displayed diagrams in the joint quotient. [Integer matrices and all fourteen determinants](rectangle_translation_quotient.py)

Including the original rectangle, these descendants contribute $64+192+192+64=512$ dimensions to the classical quotient by stable classes, proper products and both dotted translations. At physical level $j=30-t+2r$ the contribution for fixed exterior degrees $t,r$ is $\binom6t\binom3r$. The totals at levels 24 through 30 are $1,6,18,38,63,84,92$, whose sum is $302$. These dimensions are generated by one primitive family.

For its classical span before dividing by dotted translations, the dimension at level $j$ is

$$
\sum_{\substack{0\le t\le6,\;0\le r\le3\\
                 \mathrm{exterior\ degrees}\\j-30+t-2r\in3\mathbb Z_{\ge0}}}
\binom6t\binom3r\left(1+\frac{j-30+t-2r}{3}\right).
$$

Indeed the dotted lowering identities preserve both the stable image and products. At positive length each dotted translation is injective, and their intersection is the double image. The second translation is consequently injective modulo the first. Choose homogeneous lifts of a basis of the quotient by both translations. Induction on level shows that they generate the module over the two commuting translations. Successive injectivity gives one independent copy per monomial in the two directions by equality of dimensions at each finite level. The $1+(j-30+t-2r)/3$ choices distribute the dotted derivatives between these directions. [Dotted lowering proof](#translation-ranks-modulo-proper-products) · [Level counts](data/su3-rectangle-translation-quotient.json)

~~~sh
python -B rotation_minors.py --repository "$production" --colours 3 --prime 1000003 \
  --weight 6 6 0 0 0 --through-length 7 --scratch "$scratch/six-six" --out "$scratch/six-six.zip"
cmp "$scratch/six-six.zip" data/su3-pure-six-six-through-seven.zip
python -B review_rotation_minors.py --repository "$production" --archive data/su3-pure-six-six-through-seven.zip \
  --through-length 7 --verify data/su3-pure-six-six-through-seven-review.json
python -B odd_translation_rectangle.py --repository "$production" --verify data/su3-odd-translation-rectangle.json
python -B review_odd_translation_rectangle.py --repository "$production" \
  --certificate data/su3-odd-translation-rectangle.json --verify data/su3-odd-translation-rectangle-review.json
python -B rectangle_translation_quotient.py --verify data/su3-rectangle-translation-quotient.json
~~~

## Four-colour level 23 and two additional three-colour rotations

For each dotted-first highest weight, adjacent differential minors at $1000003$ give the following length-by-length upper bounds. Independent frames at $1000033$ reproduce both ranks. At four colours, stacking the outgoing differential with Cartan restriction leaves kernel dimension zero modulo incoming boundaries at every length. The two charge-conjugation Euler characteristics attain the upper bound. [Four-colour minors](data/su4-level23-three-rotations.zip) · [Second-prime ranks](data/su4-level23-three-rotations-review.json) · [Fourth column](data/su4-level23-31700.zip) · [Fourth-column review](data/su4-level23-31700-review.json)

| Colours | Rotation weight | Length 6 | 7 | 8 | 9 | 10 | 11 | Total |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 4 | $(1,0,6,2,2)$ | 7 | 40 | 93 | 76 | 23 | 2 | 241 |
| 4 | $(2,0,5,4,0)$ | 2 | 21 | 60 | 69 | 32 | 4 | 188 |
| 4 | $(2,0,6,3,0)$ | 0 | 24 | 91 | 112 | 54 | 8 | 289 |
| 4 | $(3,1,7,0,0)$ | 0 | 10 | 69 | 102 | 51 | 4 | 236 |

The four new Cartan-injective diagrams $(4,2,1,1,1,1,1)$, $(4,2,2,1,1,1)$, $(4,2,2,2,1)$ and $(4,3,1,1,1,1)$ have negative/positive multiplicities $(52,54)$, $(67,68)$, $(47,47)$ and $(53,57)$. Polarization transports each whole multiplicity space. Every outgoing differential from degree eleven has target degree at most ten and zero Cartan kernel. Every incoming image restricts to zero. These four summands are therefore permanent. [Exact reconstruction](su4_level23.py) · [Charge and diagram tables](data/su4-level23-four-rotations.json)

At level 23 the exact count in 366 of the 390 charges is $414+47730+297894+77922=423960$. Every differential on this level vanishes. The remaining 24 charges contribute at least $166716-77922=88794$, giving at least $512754$ on the level and $683582+512754=1196336$ cumulatively. Subtracting the old degree-eleven summands in each level gives a full-window lower bound of $8023794$. [Page exclusions](data/su4-degree10-census.json) · [Overlap subtraction by level](data/su4-level23-four-rotations.json)

At three colours and weight $(2,0,4,3,3)$, the length-eight dimension is $13344-6327-6958=59$. The rotation has $16+49+59+14=138$ classes in lengths six through nine. After subtracting the known Taylor summands the diagram $(5,3,3,1)$ contributes $(10,23,22,4)$ there. The rotation $(1,1,4,3,3)$ similarly isolates $(4,4,3,1)$ with $(7,14,12,1)$. Each of the 36 open level-26 charges still contains $(5,3,2,1,1)$. [First rotation](data/su3-degree12-edge-20433.zip) · [Second rotation](data/su3-degree12-edge-11433.zip) · [All eight rotation columns](data/su3-level26-reconstructed-six-edges.json)

~~~sh
python -B su4_level23.py --repository "$production" \
  --rotation data/su4-level23-three-rotations.zip data/su4-level23-three-rotations-review.json \
  --rotation data/su4-level23-31700.zip data/su4-level23-31700-review.json \
  --verify data/su4-level23-four-rotations.json
python -B level26_cohomology.py --repository "$production" --source "$scratch/su3-bmn.json" \
  --rotations data/su3-degree12-two-dot-extremes.zip --review data/su3-degree12-two-dot-extremes-review.json \
  --edges data/su3-degree12-edge-11433.zip data/su3-degree12-edge-20433.zip data/su3-degree12-edge-22440.zip data/su3-degree12-edge-30540.zip data/su3-degree12-edge-30630.zip data/su3-degree12-edge-42600.zip --verify data/su3-level26-reconstructed-six-edges.json
~~~

## Formal survivor bounds from rotation characters

| Window | Ordinary charges | Rotation highest weights | Connected components | Absolute Euler indices | Lower bound on the final dimension |
|---|---:|---:|---:|---:|---:|
| $SU(3)$ through level 30 | 7364 | 1074 | 978 | 8855900 | 10420994 |
| $SU(4)$ through level 28 | 5543 | 830 | 752 | 9511741 | 12372947 |

Here $q$ is the total Taylor degree and $Y$ the letter length. The order-$r$ differential sends $(Y,q)$ to $(Y+1-r,q-r)$, so it raises $Y-q$ by one. It preserves charge conjugation and the physical dotted-spin and flavour representation. Join two rotation highest weights when a differential can still run between them. Each connected component has a separate Euler characteristic at each conjugation parity, equal on the native cochains and the final formal page. There are 96 possible first-order and 21 second-order pairs at three colours, and 78 and 16 at four colours. These counts bound the support of the maps. [Three-colour components](data/su3-rotation-page-indices.json) · [Four-colour components](data/su4-rotation-page-indices.json)

At three colours the nine four-column product spaces exhaust their classical Taylor multiplicities. The narrow degree-twelve diagrams have exactly one Cartan-null copy, at length nine. Removing that copy gives a permanent subspace because the other closed classes have independent Cartan restrictions. The nine-slot Ward identity also protects the entire narrow degree-thirteen space in this window. At both ranks the two largest Taylor degrees have at most two dotted slots. An incoming differential there requires target dotted weight $(1,1)$ and starts at $(0,0)$. Every derivative-free source has a formal completion, so this map vanishes. Forward shear gives completions of the narrow classes themselves. Thus their signed characters give separate lower bounds in even and odd $Y-q$. The previously certified hooks and Cartan-injective diagrams contribute in disjoint Taylor representations. [Four-column product ranks](data/su3-one-dot-product-diagrams.json) · [Degree-thirteen Ward calculation](data/su3-narrow-ward.json) · [Closed source and forward-shear calculation](bmn_taylor_descendants.py) · [Cartan restriction theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

For example, the three-colour level-27 rotation weights $(1,0,4,4,4)$ and $(2,1,3,3,3)$ form one component of rotation dimension two. At negative conjugation parity its even-minus-odd index is $-84$ and its certified even and odd multiplicities are at least $1$ and $35$. At positive parity the index is $104$ and the two certified multiplicities are at least $42$ and $2$. After reserving the certified classes, the absolute value of the residual index bounds the remaining dimension. This component therefore contributes at least

$$
2\bigl(1+35+|-84-1+35|+42+2+|104-42+2|\bigr)
=2(86+108)=388.
$$

The calculation takes Weyl differences of the signed ordinary cochain character. The independent replay instead subtracts positive irreducible characters length by length from all $172270+121682=293952$ native rows. It reconstructs the protected characters by Taylor strip addition and computes how many even and odd cochains can still pair. All component indices, parities and level bounds agree. The resulting lower bounds increase by $10420994-8596746=1824248$ and $12372947-8023794=4349153$. The ranks of the remaining differentials and the full regional coverage are open. [Three-colour replay](data/su3-rotation-page-indices-review.json) · [Four-colour replay](data/su4-rotation-page-indices-review.json)

~~~sh
for n in 3 4; do
  python -B rotation_page_indices.py --repository "$production" --colours "$n" \
    --verify "data/su${n}-rotation-page-indices.json"
  python -B review_rotation_page_indices.py --packet "data/su${n}-rotation-page-indices.json" \
    --verify "data/su${n}-rotation-page-indices-review.json"
done
~~~

## Complete four-colour level 23 and its one-dot products

The two adjacent classical differentials give the following cohomology multiplicities at dotted-first rotation highest weights. The nonzero minors at $1000003$ bound each differential rank from below over the rationals. The resulting cohomology upper bounds attain the two conjugation Euler bounds. A second evaluation at $1000033$ reproduces every edge rank. For example, at $(1,0,5,3,2)$ and letter length $Y=8$, the two ranks are $3863$ and $5262$. The cochain dimension is $9256$, leaving $9256-3863-5262=131$. [First rotation](data/su4-degree11-edge-10433.zip) · [Second rotation](data/su4-degree11-edge-10442.zip) · [Third rotation](data/su4-degree11-edge-10532.zip)

| Rotation highest weight | $Y=6$ | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| $(1,0,4,3,3)$ | 7 | 27 | 48 | 25 | 5 | 0 |
| $(1,0,4,4,2)$ | 9 | 37 | 63 | 38 | 9 | 1 |
| $(1,0,5,3,2)$ | 14 | 68 | 131 | 96 | 22 | 2 |

Subtracting the previously determined Taylor multiplicities fixes the three remaining diagrams. Their multiplicities in negative and positive conjugation parity are $(80,80)$ for $(4,3,2,1,1)$, $(37,40)$ for $(4,3,2,2)$ and $(27,32)$ for $(4,3,3,1)$. The $24+90+144+132=390$ ordinary charges at Taylor degrees $8,9,10,11$ therefore have exact dimensions

$$
414+47730+297894+166716=512754.
$$

All differential orders on level 23 vanish by the charge and Cartan tests. Including the lower levels gives $683582+512754=1196336$ formal classes. [Complete charge table](data/su4-level23-all-charges.json) · [Order exclusions](data/su4-degree10-census.json)

At the ordinary weight $(1,0,4,3,3)$, take products of the certified lower-charge representatives and restrict each product to traceless diagonal fields. At lengths $6$ through $11$ the selected coefficient minors have orders $60,450,1356,1651,919,189$ and determinants $477120,21230,404323,642619,182511,659126$ modulo $1000003$. The replay reconstructs each entry using sorted trace monomials and the fermion signs. Their ranks exhaust the two exact parity dimensions,

$$
450+1651+189=2290,\qquad 60+1356+919=2335.
$$

Every dotted-spin and flavour representation at one dotted slot and ten flavour slots contains this balanced weight. The proper-product quotient is a representation, so its vanishing there forces it to vanish in all 132 charges. The product image has dimension $166716$. The two dotted translations of the $12192$ derivative-free level-20 parents lie in distinct dotted weights and span $24384$ of these dimensions. The three new Taylor diagrams occur at the balanced weight with multiplicities $2,1,1$. Cartan restriction and proper products commute with Taylor polarization, so each entire multiplicity space is Cartan-injective. [Product coefficients](data/su4-level23-one-dot-products.json) · [Independent determinants](data/su4-level23-one-dot-products-review.json) · [Transport and translations](data/su4-level23-one-dot.json)

Every outgoing differential from these degree-eleven classes has a Cartan-injective target in degree at most ten. Every incoming image restricts to zero. In particular, the first-order maps from $(1,0,5,5,1)$ to $(2,1,4,4,0)$ and from $(1,0,6,4,1)$ to $(2,1,5,3,0)$ both have rank zero. The remaining pairs number $76$ at order one and $16$ at order two. Resolving the additional permanent summands increases the four-colour lower bound at levels $25,26,27,28$ by $31440,123576,160836,72936$, respectively,

$$
12372947+31440+123576+160836+72936=12761735.
$$

Of the $5543$ ordinary charges through level 28, $3863$ have exact classical and final dimensions totaling $2461286$. For a charge to enter this count, every contributing Taylor diagram must have certified cohomology and every contributing rotation must be free of unresolved incoming and outgoing maps. An independent signed permutation-cycle calculation reproduces the charge list from the native cochain indices and the measured diagram coverage. [All page components](data/su4-one-dot-page-indices.json) · [Independent page review](data/su4-one-dot-page-indices-review.json) · [Whole-charge dimensions](data/su4-exact-window-charges.json) · [Independent charge review](data/su4-exact-window-charges-review.json)

Use the level-20 parent archive and pinned derivative-free source from the preceding calculations.

~~~sh
for tag in 10433 10442 10532; do
  python -B adjacent_rotation.py --repository "$production" --colours 4 \
    --weight $(printf '%s' "$tag" | sed 's/./& /g') --sparse-minors --stream-review \
    --scratch "$scratch/edges" --out "$scratch/su4-degree11-edge-$tag.zip"
  cmp "$scratch/su4-degree11-edge-$tag.zip" "data/su4-degree11-edge-$tag.zip"
done
python -B su4_level23.py --repository "$production" \
  --rotation data/su4-level23-three-rotations.zip data/su4-level23-three-rotations-review.json \
  --rotation data/su4-level23-31700.zip data/su4-level23-31700-review.json \
  --edge data/su4-degree11-edge-10433.zip --edge data/su4-degree11-edge-10442.zip \
  --edge data/su4-degree11-edge-10532.zip --verify data/su4-level23-all-charges.json
python -B sampled_product_minors.py --repository "$production" --colours 4 --weight 1 0 4 3 3 \
  --base "$scratch/su4-parent20.zip" --scratch "$scratch/product-minors" \
  --verify data/su4-level23-one-dot-products.json
python -B review_sampled_products.py --repository "$production" --base "$scratch/su4-parent20.zip" \
  --packet data/su4-level23-one-dot-products.json --verify data/su4-level23-one-dot-products-review.json
python -B su4_level23_one_dot.py --census data/su4-level23-all-charges.json \
  --packet data/su4-level23-one-dot-products.json --receipt data/su4-level23-one-dot-products-review.json \
  --verify data/su4-level23-one-dot.json
python -B rotation_page_indices.py --repository "$production" --colours 4 --one-dot-products \
  --verify data/su4-one-dot-page-indices.json
python -B review_rotation_page_indices.py --packet data/su4-one-dot-page-indices.json \
  --verify data/su4-one-dot-page-indices-review.json
python -B exact_window_charges.py --repository "$production" --colours 4 --source "$scratch/su4-bmn.json" \
  --census data/su4-level23-all-charges.json --indices data/su4-one-dot-page-indices.json \
  --verify data/su4-exact-window-charges.json
python -B review_exact_window_charges.py --repository "$production" --source "$scratch/su4-bmn.json" \
  --census data/su4-level23-all-charges.json --packet data/su4-exact-window-charges.json \
  --verify data/su4-exact-window-charges-review.json
~~~

## Four-colour level 23 modulo proper products and translations

At ordinary weight $(2,1,3,2,2)$, the proper-product minors in lengths $4$ through $10$ have orders $31,213,1499,3103,3089,1179,132$. Their independently reconstructed determinants modulo $1000003$ are $60355,838602,360398,617930,792600,442387,182021$. The negative and positive ranks attain the exact cohomology dimensions,

$$
213+3103+1179=4495,\qquad 31+1499+3089+132=4751.
$$

Each dotted-spin and flavour representation with three dotted slots and seven flavour slots contains this weight. The quotient by proper products therefore vanishes in all 144 ordinary three-dot charges. Every selected product has two stable lower-charge factors, so all $297894$ dimensions also lie in the stable image. [Native coefficient minors](data/su4-level23-three-dot-products.json) · [Independent signed-trace determinants](data/su4-level23-three-dot-products-review.json)

| Taylor degree | Charges | Cohomology | Proper products | Dotted translations | Intersection |
|---:|---:|---:|---:|---:|---:|
| 8 | 24 | 414 | 354 | 330 | 270 |
| 9 | 90 | 47730 | 47340 | 30018 | 29628 |
| 10 | 144 | 297894 | 297894 | 120690 | 120690 |
| 11 | 132 | 166716 | 166716 | 24384 | 24384 |

The translation Ward identity gives $2\cdot96243-17064=175422$ translated dimensions. Applying the same identity to the proper-product subspaces gives an intersection of $2\cdot95874-16776=174972$. Hence $450$ translated dimensions survive modulo products. The quotient by both subspaces has dimension

$$
512754-512304-175422+174972=0.
$$

The stable image has dimension $512754$. An independent calculation reconstructs the entries at all 390 charges from signed cycle characters on the two parent levels and target level, the balanced product determinants, and derivative-free graviton saturation. [Per-charge ranks](data/su4-level23-complete.json) · [Independent replay at 810 parent and target charges](data/su4-level23-complete-review.json) · [Translation identity](#translation-ranks-modulo-proper-products)

~~~sh
python -B sampled_product_minors.py --repository "$production" --colours 4 --weight 2 1 3 2 2 \
  --base "$scratch/su4-parent20.zip" --samples 4 --length-samples 8 1 --length-samples 9 1 \
  --scratch "$scratch/three-dot-products" --verify data/su4-level23-three-dot-products.json
python -B review_sampled_products.py --repository "$production" --base "$scratch/su4-parent20.zip" \
  --packet data/su4-level23-three-dot-products.json --verify data/su4-level23-three-dot-products-review.json
python -B su4_level23_complete.py --verify data/su4-level23-complete.json
python -B review_su4_level23_products.py --repository "$production" --packet data/su4-level23-complete.json \
  --verify data/su4-level23-complete-review.json
~~~

## Twelve-slot reverse Taylor identity and the first differential

The native reverse Taylor identity on invariant traces is $\{Q_1,\bar P_0\}+\{Q_0,\bar P_1\}=0$. Here $\bar P_0$ replaces a dotted slot by a flavour slot and $\bar P_1$ joins two letters. Before restriction to invariants the difference is the native gauge operator with the simultaneous gauge rotation on the right. All three expressions have differential order at most two. Their constant terms vanish. Subtract their actions on one letter from their actions on a pair by the graded product rule. It suffices to determine the resulting connected two-input coefficient and the one-input coefficient.

In the native colour formulas, the split and join each use one Lie bracket. The one-loop pair and the gauge term each use two brackets contracted with the inverse trace metric. After identifying dual colour slots with that metric, the one-input coefficient is a multiple of the adjoint trace of two adjoint actions. The two-input coefficient has four external slots and one internal contraction of two alternating bracket tensors. The three ways of pairing slots are $12|34$, $13|24$ and $14|23$. For instance $12|34$ pairs the bracket of the first two inputs with the bracket of the last two. Invariance of the metric and Jacobi give $12|34-13|24+14|23=0$. Each Taylor coefficient, including the graded symmetrization for repeated letters, lies in this same two-dimensional span. [Pinned native split, join, pair and gauge actions](reverse_taylor_bound.py)

Use the defining matrix units $E_{ij}$ with the native trace metric. Fix the first two slots to $E_{12},E_{23}$. The adjoint trace on $E_{12},E_{21}$ equals $2N$ at $N$ colours, since the two left-left and right-right multiplication traces each contribute $N$ and the mixed traces vanish. The scalar endomorphism contributes zero. Direct multiplication gives

| Last two slots | $12\vert34$ | $13\vert24$ | $14\vert23$ |
|---|---:|---:|---:|
| $E_{32},E_{21}$ | 1 | 0 | −1 |
| $E_{21},E_{32}$ | −1 | −1 | 0 |

The determinant of the first two columns is $-1$. Thus the tested colour functionals detect the entire connected coefficient. Vanishing in these tests proves vanishing for every metric Lie algebra using the same bracket contractions. The numerical application below uses the two unitary complexes. The native coordinate functions dual to the first two slots have matrix-unit labels $E_{21},E_{32}$.

Through twelve Taylor slots on the inputs there are 577 one-letter types and 23965 unordered two-letter types. At three colours the exact solution of 1418446 equations has rank 8857. Its coefficients through nine slots reproduce all 2560 previously determined rationals. Substituting the same solution at four colours satisfies 2349916 equations. Signed permutations transport the checked dotted and flavour directions to the other five. [Rational coefficients](data/ward-separation-degree12.json) · [Four-colour substitution](data/ward-separation-degree12-review.json) · [Native calculation](ward_colour_separation.py)

At Taylor degree $q$ and letter length $Y$, two letters contain at most $q-Y+2$ slots. When this is at most twelve, the reverse identity and the forward Taylor symmetry make the induced first differential a Taylor intertwiner with determinant weight $(1,1\mid-1,-1,-1)$. In a covariant Taylor diagram $\lambda$, the odd highest-weight entries count the boxes below the second row in each of the first three columns. All three entries must be positive for the shift. The hook condition then gives $\lambda_3=3$. The unique possible target is

$$
(\lambda_1,\lambda_2,3,\lambda_4,\ldots)
\longmapsto
(\lambda_1+1,\lambda_2+1,\lambda_4,\ldots).
$$

Remove source summands with closed completions and target summands with injective Cartan restriction, keeping each remaining Cartan kernel. The first differential preserves $Y$ and conjugation parity. At each matched pair of diagrams its rank is bounded by the smaller multiplicity in the two spaces, multiplied by the rotation multiplicity. Outside the twelve-slot range the calculation keeps both complete residual rotation spaces. For example the first differential from $(1,0,5,5,2)$ to $(2,1,4,4,1)$ has rank zero at three colours. The map from $(1,0,5,4,2)$ to $(2,1,4,3,1)$ has rank zero at four. [Three-colour pairs](data/su3-first-order-taylor.json) · [Four-colour pairs](data/su4-first-order-taylor.json)

| Group | Level cutoff | Previous first-order pairs | Proved zero | Remaining first-order pairs | Remaining second-order pairs | Lower bound on final dimension |
|---|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 30 | 96 | 44 | 52 | 21 | 13474438 |
| $SU(4)$ | 28 | 76 | 39 | 37 | 16 | 16334143 |

The independent calculation recovers the finite cochains of each diagram from its lowest dotted degree. Filling its first three columns with odd coordinates leaves the two horizontal lengths $\max(0,\lambda_1-3),\max(0,\lambda_2-3)$ for the dotted coordinates. At that dotted degree the flavour highest weight is the triple of heights of the first three columns. Subtract all diagrams already recovered at smaller dotted degree. The indicated rotation contains the new diagram once. This reconstructs 202 three-colour and 162 four-colour diagrams and reproduces every rotation column in the tested degrees. Resolving the remaining graph by conjugation and rotation gives increases of $3053444$ and $3572408$ in the respective final-dimension lower bounds. [Three-colour independent check](data/su3-first-order-taylor-review.json) · [Four-colour independent check](data/su4-first-order-taylor-review.json) · [Three-colour page check](data/su3-taylor-page-indices-review.json) · [Four-colour page check](data/su4-taylor-page-indices-review.json)

Three further four-colour rotations isolate $(4,4,1,1,1)$, $(5,2,1,1,1,1)$ and $(5,2,2,2)$. Their negative and positive multiplicities are $(27,28)$, $(59,65)$ and $(32,33)$. At level 24 this settles 418 of the 475 ordinary charges, of total dimension $504009$. Across the frozen windows, 5456 of 7364 three-colour charges have exact final dimensions totaling $3469144$, and 3959 of 5543 four-colour charges have exact final dimensions totaling $2624972$. [Adjacent ranks and diagrams](data/su4-level24-rotation-census.json) · [Three-colour complete-charge check](data/su3-taylor-window-charges-review.json) · [Four-colour complete-charge check](data/su4-taylor-window-charges-review.json)

~~~sh
for tag in 41600 33500 30440; do
  python -B adjacent_rotation.py --repository "$production" --colours 4 \
    --weight $(printf '%s' "$tag" | sed 's/./& /g') --sparse-minors --stream-review \
    --scratch "$scratch/edges" --out "$scratch/su4-degree11-edge-$tag.zip"
  cmp "$scratch/su4-degree11-edge-$tag.zip" "data/su4-degree11-edge-$tag.zip"
done
python -B su4_level23.py --repository "$production" \
  --rotation data/su4-level23-three-rotations.zip data/su4-level23-three-rotations-review.json \
  --rotation data/su4-level23-31700.zip data/su4-level23-31700-review.json \
  --edge data/su4-degree11-edge-10433.zip --edge data/su4-degree11-edge-10442.zip \
  --edge data/su4-degree11-edge-10532.zip --edge data/su4-degree11-edge-41600.zip \
  --edge data/su4-degree11-edge-33500.zip --edge data/su4-degree11-edge-30440.zip \
  --verify data/su4-level24-rotation-census.json
python -B ward_colour_separation.py --repository "$production" --colours 3 --degree 12 \
  --verify data/ward-separation-degree12.json
python -B ward_colour_separation.py --repository "$production" --colours 4 --degree 12 \
  --coefficients data/ward-separation-degree12.json --verify data/ward-separation-degree12-review.json
for n in 3 4; do
  census=data/su3-level26-reconstructed-six-edges.json
  set --
  if test "$n" = 4; then census=data/su4-level24-rotation-census.json; set -- --one-dot-products; fi
  python -B first_order_taylor_channels.py --repository "$production" --colours "$n" \
    --source "$scratch/su$n-bmn.json" --census "$census" --identity data/ward-separation-degree12.json \
    --receipt data/ward-separation-degree12-review.json --verify "data/su$n-first-order-taylor.json"
  python -B review_first_order_taylor_channels.py --source "$scratch/su$n-bmn.json" --census "$census" \
    --packet "data/su$n-first-order-taylor.json" --verify "data/su$n-first-order-taylor-review.json"
  python -B rotation_page_indices.py --repository "$production" --colours "$n" "$@" \
    --first-order "data/su$n-first-order-taylor.json" --verify "data/su$n-taylor-page-indices.json"
  python -B review_rotation_page_indices.py --packet "data/su$n-taylor-page-indices.json" \
    --verify "data/su$n-taylor-page-indices-review.json"
  python -B exact_window_charges.py --repository "$production" --colours "$n" \
    --source "$scratch/su$n-bmn.json" --census "$census" --indices "data/su$n-taylor-page-indices.json" \
    --verify "data/su$n-taylor-window-charges.json"
  python -B review_exact_window_charges.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --census "$census" --packet "data/su$n-taylor-window-charges.json" \
    --verify "data/su$n-taylor-window-charges-review.json"
done
~~~

## Final-page indices on Taylor summands

Fix a physical rotation and a charge-conjugation parity. In a Taylor diagram of degree $q$, the native cochains of length $Y$ enter the Euler characteristic with sign $(-1)^{Y-q}$. The classical differential preserves the diagram and increases $Y-q$ by one. At order $r$ the shifts are $(Y,q)\mapsto(Y+1-r,q-r)$, again increasing $Y-q$ by one.

At order one every length with positive rank upper bound satisfies $q-Y+2\leq12$ in both windows. The twelve-slot identity therefore permits only the determinant partner of each source diagram. Connect these partners at equal physical rotation multiplicity. At every possible higher-order map put **all** source and target diagrams in one component. This keeps the full freedom of those maps. At the first page the cohomology splits by Taylor diagram. The first differential preserves the resulting components, so taking its cohomology preserves their direct sum. Induction over the remaining orders gives a separate final Euler characteristic for each component. The calculation refines the 39 three-colour and 29 four-colour rotation components that have a possible map.

For one resulting component let $\chi$ be its signed cochain dimension. Let $e$ and $o$ count the previously certified permanent classes of even and odd $Y-q$, respectively. After subtracting them, the difference of the two final dimensions is $\chi-e+o$. Hence that component contributes at least

$$
e+o+\lvert\chi-e+o\rvert .
$$

For example, at four colours and level 25 the rotations $(1,0,4,4,3)$ and $(2,1,3,3,2)$ have physical multiplicity six. Each conjugation parity splits into thirteen components. Their lower bounds sum to 416 and 446, giving an increase of $6[(416-360)+(446-400)]=612$ for this rotation pair alone.

| Group | Physical level | Earlier lower bound | Additional dimensions | Final lower bound |
|---|---:|---:|---:|---:|
| $SU(3)$ | 28 | 2176602 | 145830 | 2322432 |
| $SU(3)$ | 29 | 3062604 | 556344 | 3618948 |
| $SU(3)$ | 30 | 4425125 | 1132100 | 5557225 |
| $SU(4)$ | 25 | 1515714 | 2916 | 1518630 |
| $SU(4)$ | 26 | 2445048 | 140382 | 2585430 |
| $SU(4)$ | 27 | 3953368 | 382156 | 4335524 |
| $SU(4)$ | 28 | 6338223 | 912630 | 7250853 |

Summing over the complete windows gives $13474438+1834274=15308712$ through level 30 at three colours and $16334143+1438084=17772227$ through level 28 at four colours. The unresolved rotation pairs number 52 and 37 at first order, 21 and 16 at second order.

The direct calculation uses signed permutation characters on each Taylor diagram. The independent check instead subtracts interlacing characters from 172270 and 121682 ordinary cochain rows and recovers the diagrams in order of minimal dotted degree. It tests closure of each proposed partition under every allowed determinant shift and every possible higher-order map. The even and odd cochain counts reproduce the lower bound for each of the 1114 and 784 components. [Three-colour calculation](data/su3-taylor-component-indices.json) · [Independent check](data/su3-taylor-component-indices-review.json) · [Four-colour calculation](data/su4-taylor-component-indices.json) · [Independent check](data/su4-taylor-component-indices-review.json)

~~~sh
for n in 3 4; do
  python -B taylor_component_indices.py --repository "$production" --colours "$n" \
    --verify "data/su$n-taylor-component-indices.json"
  python -B review_taylor_component_indices.py --packet "data/su$n-taylor-component-indices.json" \
    --verify "data/su$n-taylor-component-indices-review.json"
done
~~~

## Complete three-colour level 26 and product quotients in both windows

The five Taylor degrees at three-colour level 26 give the following exact dimensions on the final formal page. The higher-page exclusions at this level are those of the [degree-eleven census](data/su3-degree11-complete.json). For degree twelve, the two adjacent classical ranks leave an upper bound at each letter length. Its sum equals the sum of the absolute Euler characteristics of the Taylor summands in each conjugation parity. Equality fixes every length dimension over the rationals. The signed permutation characters and the strip tableaux give the same ordinary weights. [Adjacent ranks and length vectors](data/su3-level26-nine-edges.json) · [Independent ordinary-character check](data/su3-level26-formal-charges-review.json)

| Taylor degree | 9 | 10 | 11 | 12 | 13 | Total |
|---|---:|---:|---:|---:|---:|---:|
| Ordinary charges | 27 | 105 | 180 | 198 | 105 | 615 |
| Final formal dimension | 663 | 76023 | 475221 | 339906 | 19092 | 910905 |

At four colours the highest weight $(4,2,5,0,0)$ has successive cohomology dimensions $3,38,113,178,109,23$ at lengths five through ten. In particular, length eight gives $9101-3880-5043=178$. The sum is $464$. Subtracting the previously measured summands isolates $(5,3,1,1,1)$ with negative and positive multiplicities $61$ and $63$. Independent finite-colour frames at primes $1000003$ and $1000033$ produce the same eleven ranks. At level 24, $454$ of the $475$ ordinary charges now have exact final dimensions totaling $687051$. The remaining 21 charges involve $(4,4,2,1)$ or $(5,3,2,1)$. [Two-prime minors](data/su4-degree11-edge-42500.zip) · [Rotation decomposition](data/su4-level24-ten-edges.json) · [Independent charge check](data/su4-level24-formal-charges-review.json)

At positive Taylor degree, the quotient of classical cohomology by proper products has nonnegative integral Taylor multiplicities. A saturated ordinary product span forces every summand in its weight character to have product codimension zero. The one-even, one-odd face fixes the hook multiplicities by single-trace counting. For each charge whose entire character is fixed, the [translation Ward identity](#translation-ranks-modulo-proper-products) subtracts the two translated parent dimensions in the product quotient and restores their common parent. The vacuum has zero translation. [Three-colour ranks](data/su3-product-quotient-window.json) · [Four-colour ranks](data/su4-product-quotient-window.json)

| Group and cutoff | Positive charges with exact ranks | Cohomology there | Proper-product rank | Quotient by products | Quotient by products and translations |
|---|---:|---:|---:|---:|---:|
| $SU(3)$ through 30 | 4758 of 7363 | 1870376 | 1866952 | 3424 | 168 |
| $SU(4)$ through 28 | 3549 of 5542 | 1929806 | 1925095 | 4711 | 232 |

The signed-cycle reconstruction checks 327 and 258 diagram codimensions. The charge-by-charge translation images agree with 456 independently computed ranks at three-colour level 26 and all 390 at four-colour level 23. [Three-colour review](data/su3-product-quotient-window-review.json) · [Four-colour review](data/su4-product-quotient-window-review.json)

~~~sh
set --
for tag in 11433 20433 20442 20532 22440 22530 30540 30630 42600; do
  set -- "$@" "data/su3-degree12-edge-$tag.zip"
done
python -B level26_cohomology.py --repository "$production" --source "$scratch/su3-bmn.json" \
  --rotations data/su3-degree12-two-dot-extremes.zip --review data/su3-degree12-two-dot-extremes-review.json \
  --edges "$@" --verify data/su3-level26-nine-edges.json
python -B adjacent_rotation.py --repository "$production" --colours 4 --weight 4 2 5 0 0 \
  --stream-minors --stream-review --compact-review-from 8 --scratch "$scratch/edges" --out "$scratch/su4-42500.zip"
cmp "$scratch/su4-42500.zip" data/su4-degree11-edge-42500.zip
set --
for tag in 10433 10442 10532 11333 20333 30440 30530 33500 41600 42500; do
  set -- "$@" --edge "data/su4-degree11-edge-$tag.zip"
done
python -B su4_level23.py --repository "$production" "$@" \
  --rotation data/su4-level23-31700.zip data/su4-level23-31700-review.json \
  --rotation data/su4-level23-three-rotations.zip data/su4-level23-three-rotations-review.json \
  --verify data/su4-level24-ten-edges.json
for n in 3 4; do
  case "$n" in
    3) census=data/su3-level26-nine-edges.json; prefix=data/su3-level26-formal-charges ;;
    4) census=data/su4-level24-ten-edges.json; prefix=data/su4-level24-formal-charges ;;
  esac
  python -B exact_window_charges.py --repository "$production" --colours "$n" --source "$scratch/su$n-bmn.json" \
    --census "$census" --indices "data/su$n-taylor-page-indices.json" --verify "$prefix.json"
  python -B review_exact_window_charges.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --census "$census" --packet "$prefix.json" --verify "$prefix-review.json"
  quotient="data/su$n-product-quotient-window"
  python -B product_quotient_window.py --colours "$n" --source "$scratch/su$n-bmn.json" \
    --census "$census" --charges "$prefix.json" --verify "$quotient.json"
  python -B review_product_quotient_window.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --census "$census" --charges "$prefix.json" --packet "$quotient.json" --verify "$quotient-review.json"
done
~~~

## Complete proper-product characters at degrees eleven and ten

Restrict the scalar traces of lengths two through the number of colours, their Taylor shears, and their translations to traceless diagonal matrices. Each selected factor has positive degree and zero native classical differential. Products of at least two such factors give the following minors in classical cohomology. A boundary evaluates to zero on every diagonal. [Three-colour trace polynomials and minors](data/su3-mixed-product-faces.json) · [Four-colour trace polynomials and minors](data/su4-mixed-product-faces.json)

| Group | Dotted-first weight | Dimension | Product ranks at lengths 4, 5, 6, 7, 8 | Product codimension |
|---|---|---:|---|---:|
| $SU(3)$ | $(5,5,1,0,0)$ | 136 | $40+15+61+11+3=130$ | 6 |
| $SU(3)$ | $(7,2,1,1,0)$ | 281 | $87+57+107+20+4=275$ | 6 |
| $SU(4)$ | $(5,4,1,0,0)$ | 97 | $31+12+36+9+6=94$ | 3 |

At three colours the quotient contains the two previously established single-trace hooks and the two length-seven descendants $(6,5)$ and $(5,5,1)$ of the primitive rectangle. The [exterior lowering determinants](#exterior-translations-of-the-three-colour-seven-letter-rectangle) detect the latter modulo products. Their known weight multiplicities use all six available quotient dimensions on each face. Consequently every other Taylor summand there has zero product codimension. The two faces together fix the last eight of 56 diagrams. The full degree-eleven quotient has one copy each of $(10,1),(9,1,1),(6,5),(5,5,1)$. At four colours the three hook multiplicities use the full deficit $97-94=3$. This fixes the last five of 42 diagrams at degree ten. Only $(9,1),(8,1,1),(7,1,1,1)$ occur in the quotient, each once.

The independent calculation uses sorted Cartan monomials, regenerates every integral coefficient in the selected minors from the native trace words, and obtains nonzero determinants at both $1000003$ and $1000033$. The upper bounds come from the signed finite cochain characters and the established Cartan injectivity in these two degrees. [Three-colour determinants](data/su3-mixed-product-faces-review.json) · [Four-colour determinants](data/su4-mixed-product-faces-review.json)

Within the frozen windows, all 1260 three-colour degree-eleven charges have product rank $2070090-796=2069294$ and quotient dimension $171$ after the two dotted translations. All 960 four-colour degree-ten charges have product rank $1278321-1477=1276844$ and zero quotient after translations. Across all degrees this determines both quotients for 5256 of 7363 positive three-colour charges and 3862 of 5542 positive four-colour charges. [Three-colour weight table](data/su3-mixed-product-window.json) · [Four-colour weight table](data/su4-mixed-product-window.json)

~~~sh
for n in 3 4; do
  case "$n" in
    3) census=data/su3-level26-nine-edges.json; charges=data/su3-level26-formal-charges.json ;;
    4) census=data/su4-level24-ten-edges.json; charges=data/su4-level24-formal-charges.json ;;
  esac
  face="data/su$n-mixed-product-faces"
  window="data/su$n-mixed-product-window"
  python -B mixed_product_faces.py --repository "$production" --colours "$n" --verify "$face.json"
  python -B review_mixed_product_faces.py --repository "$production" --packet "$face.json" --verify "$face-review.json"
  python -B product_quotient_window.py --colours "$n" --source "$scratch/su$n-bmn.json" --census "$census" \
    --charges "$charges" --mixed "$face.json" --verify "$window.json"
  python -B review_product_quotient_window.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --census "$census" --charges "$charges" --mixed "$face.json" --packet "$window.json" --verify "$window-review.json"
done
~~~

## Stable colour and the proper-product quotient

Polarize the $q$ Taylor slots into distinct even labels. A stable single trace of length $Y$ is a cyclically ordered partition of the labels into $Y$ nonempty blocks. Each block is one odd relative letter. Rotating the first block to the end contributes $(-1)^{Y-1}$. The native $Q_0$ replaces one block by two nonempty ordered blocks. Splitting the block in position $i$, starting at $i=1$, contributes $(-1)^{i-1}$.

Place the $q$ labels on an oriented circle, allowing coincidences, and divide by simultaneous rotation. Fixing the first label at the origin identifies this space with $(S^1)^{q-1}$. A cyclic partition specifies an open simplex of dimension $Y-1$ with positive successive gaps adding to one. The faces set one gap to zero and merge its two blocks. Orienting by the ordered gaps gives the cyclic sign $(-1)^{Y-1}$ and the successive face signs $(-1)^{i-1}$. Thus the transpose of the cellular boundary is the native splitting differential. The single vertex has zero coboundary. Omitting its one-letter trace by tracelessness leaves the positive-dimensional cohomology unchanged.

At length $Y\ge2$ the connected stable cohomology is the $(Y-1)$st exterior power of the standard representation of the $q$ slot permutations. Indeed the degree-one rational cohomology of the torus is the subspace of the $q$ circle classes with coefficient sum zero. Its exterior power is the hook $(q-Y+1,1^{Y-1})$. Specialization to two even and three odd Taylor coordinates applies graded slot permutations. In characteristic zero the slot projection is exact. Stable multi-traces form the free graded-commutative algebra on cyclic words, and $Q_0$ preserves each trace factor. The Künneth formula and exactness of signed symmetrization therefore put every stable class of non-hook Taylor type in the proper-product image. Direct rational elimination on 5634 native cyclic words reproduces the hook multiplicities in all 366 length sectors of the 94 dominant charges of degrees two through six. [Rational trace and character check](review_stable_colour_window.py)

Conversely, a proper product lifts whenever both factors lift. Each factor has degree at least two by tracelessness. Its diagram lies inside the target diagram by restriction of polarized slots. At a non-hook target with all eligible factors liftable, the stable image therefore equals the proper-product image. The one-even, one-odd current-algebra calculation supplies stable trace representatives on every hook. At zero dotted degree, graviton products lift in colour. The sole three-colour derivative-free excess occurs at flavour highest weight $(7,4,4)$ and has dimension $5-4=1$. Every proper factor has smaller degree and is graviton-generated there. Every degree-fifteen graviton product has at least two factors, since a single graviton has degree at most five. The same one-dimensional quotient holds on the transposed Taylor diagram $(3,3,3,3,1,1,1)$. [Derivative-free ranks](data/su3-bmn-sources.json) · [Hook representatives](#permanent-taylor-hook-classes)

At three-colour degree eleven all proper factors have degree at most nine and lift in colour. The full non-hook quotient consists of $(6,5)$ and $(5,5,1)$ once each. Of their $128+192=320$ components, 255 enter the level-30 window. At four-colour degree ten the three single-graviton hooks span the entire quotient by proper products and all factors lift. The table counts ordinary charges of positive Taylor degree in the respective windows.

| Group and scope | Charges with exact stable rank | Nonzero charges there | Classical dimension | Stable image | Fortuitous quotient |
|---|---:|---:|---:|---:|---:|
| $SU(3)$, degree eleven through level 30 | 1260 | 1260 | 2070090 | 2069835 | 255 |
| $SU(4)$, degree ten through level 28 | 960 | 960 | 1278321 | 1278321 | 0 |
| $SU(3)$, all certified charges through level 30 | 5266 | 5243 | 3230136 | 3229807 | 329 |
| $SU(4)$, all certified charges through level 28 | 3862 | 3841 | 2461285 | 2461285 | 0 |

The three-colour total splits as $64+255+10=329$ from the original rectangle, its first translations, and R-007. Every listed charge has an exact proper-product rank and an exact quotient by products and dotted translations. The first calculation uses subdiagram containment and strip tableaux. The second restricts one slot at a time in the Young graph and independently reconstructs the ordinary weights by signed permutation cycles. Each table contains only charges with a separately certified classical dimension. [Three-colour ranks](data/su3-stable-colour-window.json) · [Independent check](data/su3-stable-colour-window-review.json) · [Four-colour ranks](data/su4-stable-colour-window.json) · [Independent check](data/su4-stable-colour-window-review.json)

~~~sh
for n in 3 4; do
  case "$n" in
    3) charges=data/su3-level26-formal-charges.json ;;
    4) charges=data/su4-level24-formal-charges.json ;;
  esac
  packet="data/su$n-stable-colour-window"
  python -B stable_colour_window.py --colours "$n" --source "$scratch/su$n-bmn.json" \
    --charges "$charges" --verify "$packet.json"
  python -B review_stable_colour_window.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --charges "$charges" --packet "$packet.json" --verify "$packet-review.json"
done
~~~

## Proper products on four mixed Taylor charges

Each column is a product of at least two positive-degree single traces. Applying the classical differential to each trace gives zero before imposing any finite-colour trace relation. The same traces at higher colour rank therefore lift every listed product. On diagonal matrices the entries supercommute, so every classical boundary evaluates to zero. For each evaluation, assign integral values to the even Cartan coordinates and integral multiples of exterior generators to the odd coordinates. A square evaluation minor with nonzero residue has nonzero integer determinant. At distinct letter lengths the resulting cohomology classes are independent.

| Group | Dotted-first ordinary charge | Lengths | Ranks in increasing length | Total |
|---|---|---|---|---:|
| $SU(3)$ | $(3,0,5,4,0)$ | 6–11 | 4, 58, 207, 282, 168, 33 | 752 |
| $SU(3)$ | $(2,0,6,2,2)$ | 6–12 | 12, 175, 571, 839, 528, 140, 10 | 2275 |
| $SU(4)$ | $(4,0,6,1,0)$ | 6–10 | 24, 95, 173, 103, 19 | 414 |
| $SU(4)$ | $(3,0,4,4,0)$ | 6–11 | 37, 223, 516, 452, 149, 8 | 1385 |

Each total attains the dimension from the complete native cohomology calculation at that charge. The quotient by proper products is a polynomial representation of the polarized Taylor slots. Its weight multiplicities are nonnegative. A zero quotient at one weight therefore excludes every diagram occurring at that weight. The three-colour rows settle four further diagrams and the four-colour rows settle three. At length nine in the second row the independent determinants are recorded for all 839 products. The replay expands the native trace words into ordered Cartan coordinates, multiplies exterior monomials explicitly and evaluates each selected minor at both primes. [Three-colour determinants](data/su3-evaluated-products-review.json) · [Four-colour determinants](data/su4-evaluated-products-review.json)

Across the two registered windows, the joint stable-colour and product classification now includes 5429 nonzero three-colour charges with dimension $3456564$ and stable image $3456235$, and 4000 nonzero four-colour charges with dimension and stable image $2836954$. The newly classified classical dimensions are $3456564-3230136=226428$ and $2836954-2461285=375669$. [Three-colour charge table](data/su3-evaluated-product-window.json) · [Four-colour charge table](data/su4-evaluated-product-window.json)

~~~sh
for n in 3 4; do
  case "$n" in
    3) census=data/su3-level26-nine-edges.json; charges=data/su3-level26-formal-charges.json
       set -- --weight 3 0 5 4 0 --weight 2 0 6 2 2 ;;
    4) census=data/su4-level24-ten-edges.json; charges=data/su4-level24-formal-charges.json
       set -- --weight 4 0 6 1 0 --weight 3 0 4 4 0 ;;
  esac
  faces="data/su$n-evaluated-products"
  window="data/su$n-evaluated-product-window"
  python -B evaluated_product_faces.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --census "$census" --colours "$n" --lanes 7 "$@" --verify "$faces.json"
  python -B review_evaluated_product_faces.py --repository "$production" --charges "$charges" \
    --packet "$faces.json" --verify "$faces-review.json"
  python -B stable_colour_window.py --colours "$n" --source "$scratch/su$n-bmn.json" \
    --charges "$charges" --faces "$faces.json" --verify "$window.json"
  python -B review_stable_colour_window.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --charges "$charges" --faces "$faces.json" --packet "$window.json" --verify "$window-review.json"
done
~~~

## The complete three-colour level-26 product space

At the dotted-first weight $(1,1,4,3,3)$ the native cohomology has dimension $9327$. At letter length nine the derivative-free flavour singlet $(4,4,4)$ has one classical class, spanned by a graviton product. The degree of a single three-colour graviton is at most five, so any degree-twelve graviton product is proper. The independent length-nine diagonal singlet count is zero. The transposed Taylor diagram $(3,3,3,3)$ has multiplicity two at $(1,1,4,3,3)$, both by strip tableaux and by the signed permutation character. Polarization commutes with restriction and preserves the stable proper-product subspace. Thus two independent proper products of that weight vanish under diagonal restriction. [Native singlet, rational Cartan rank and transport](data/su3-degree12-restriction.json) · [Independent diagonal singlet character](data/narrow-character-review.json)

| Letter length | 6 | 7 | 8 | 9 | 10 | 11 | 12 | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Products detected on the diagonal | 178 | 1165 | 2879 | 3003 | 1596 | 451 | 53 | 9325 |
| Products in the transported kernel | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 2 |
| Classical cohomology | 178 | 1165 | 2879 | 3005 | 1596 | 451 | 53 | 9327 |

At length nine the selected $3003$-row determinant is $849606$ modulo $1000003$ and $178650$ modulo $1000033$. Independence after restriction and independence in its kernel add in the native cohomology. At four colours the charge $(1,1,5,2,2)$ is exhausted on the diagonal, with ranks $4+167+1066+2974+3330+1653+285=9479$. Each finite-colour upper bound is independently fixed before the product calculation. [Three-colour determinant replay](data/su3-level26-balanced-products-review.json) · [Four-colour determinant replay](data/su4-level24-balanced-products-review.json)

| Group and level | Exact charges / all charges | Classical dimension | Stable image | Proper products | Quotient by products and dotted translations |
|---|---:|---:|---:|---:|---:|
| $SU(3)$, 26 | 615 / 615 | 910905 | 910887 | 910656 | 18 |
| $SU(4)$, 24 | 454 / 475 | 687051 | 687051 | 686595 | 0 |

The two three-colour translation images have joint rank $374556$ and meet the proper products in dimension $374325$. Hence $910905-910656-(374556-374325)=18$. The four-colour row includes only the 454 charges with certified classical dimensions. [Three-colour ranks](data/su3-level26-stable-products.json) · [Four-colour ranks](data/su4-level24-stable-products.json)

To count the quotient by all three subspaces, take the stable image first. On a non-hook Taylor diagram any stable trace class is a proper product. On a hook the stable image spans the finite cohomology. Consequently the codimension of the sum of stable classes and proper products is exactly the proper-product codimension on the non-hook diagrams. The lowering and translation operations in the [native Ward calculation](#translation-ranks-modulo-proper-products) commute with colour restriction and preserve proper products. The same commutator therefore acts on this quotient. Both dotted translations are injective on their positive-degree parents there, and their intersection is the image of the double translation. At a target weight subtract the two parent dimensions and add the double-parent dimension. Every required parent is present in the classified region. The independent check reconstructs the non-hook character by signed permutation cycles and accumulates all lower dotted translations separately at each exterior weight.

| Three-colour level, classified charges only | Fortuitous dimension | Dotted translations modulo stable classes and products | Remaining dimension |
|---:|---:|---:|---:|
| 24 | 1 | 0 | 1 |
| 25 | 6 | 0 | 6 |
| 26 | 18 | 0 | 18 |
| 27 | 40 | 2 | 38 |
| 28 | 72 | 12 | 60 |
| 29 | 96 | 30 | 66 |
| 30 | 96 | 40 | 56 |
| Total | 329 | 84 | 245 |

In these 5491 positive charges the full classical dimension is $3654555$ and the stable image has dimension $3654226$. Proper products add zero dimensions modulo the stable image. The $245$ count keeps the individual Taylor components. At four colours the stable image already spans all $2894245$ classes in the 4030 classified positive charges. [Three-colour quotient and individual weights](data/su3-joint-fortuitous-quotient.json) · [Independent reconstruction](data/su3-joint-fortuitous-quotient-review.json) · [Four-colour quotient](data/su4-joint-fortuitous-quotient.json) · [Independent reconstruction](data/su4-joint-fortuitous-quotient-review.json)

~~~sh
for n in 3 4; do
  case "$n" in
    3) j=26; edges=nine; set -- --weight 1 1 4 3 3 ;;
    4) j=24; edges=ten; set -- --weight 1 1 5 2 2 ;;
  esac
  charges="data/su$n-level$j-formal-charges.json"
  faces="data/su$n-level$j-balanced-products"
  window="data/su$n-level$j-stable-products"
  packet="data/su$n-joint-fortuitous-quotient"
  python -B evaluated_product_faces.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --census "data/su$n-level$j-$edges-edges.json" --colours "$n" --lanes 8 "$@" --verify "$faces.json"
  python -B review_evaluated_product_faces.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --charges "$charges" --packet "$faces.json" --verify "$faces-review.json"
  python -B stable_colour_window.py --colours "$n" --source "$scratch/su$n-bmn.json" --charges "$charges" \
    --faces "data/su$n-evaluated-products.json" --faces "$faces.json" --verify "$window.json"
  python -B review_stable_colour_window.py --repository "$production" --source "$scratch/su$n-bmn.json" \
    --charges "$charges" --faces "data/su$n-evaluated-products.json" --faces "$faces.json" \
    --packet "$window.json" --verify "$window-review.json"
  python -B stable_product_descendants.py --window "$window.json" --verify "$packet.json"
  python -B review_stable_product_descendants.py --repository "$production" --window "$window.json" \
    --packet "$packet.json" --verify "$packet-review.json"
done
~~~

## Six higher-degree Taylor multiplicities

At the three-colour rotation weight $(4,0,4,4,0)$ the length-eight cochain space has dimension $6559$. The incoming and outgoing classical differential minors give $6559-3004-3491=64$ as an upper bound on the cohomology. On subtracting the known Taylor summands at every length, only the diagram $(6,2,2,2)$ remains, with multiplicity one in this rotation. Its upper bounds at lengths six through nine are $(10,15,24,4)$ and vanish elsewhere. The two conjugation-resolved Euler characters give $15+4=19$ and $10+24=34$ as lower bounds on the respective totals. Equality fixes each length over the rationals. Independent frames at the second prime give the same adjacent ranks. [Native minors](data/su3-degree12-edge-40440.zip) · [Independent character calculation](data/su3-next-rotation-lengths-review.json)

| Group | Dotted-first rotation weight | Taylor diagram | Odd lengths | Even lengths |
|---|---|---|---:|---:|
| $SU(3)$ | $(3,1,9,0,0)$ | $(4,2,1,1,1,1,1,1,1)$ | 30 | 34 |
| $SU(3)$ | $(2,0,8,3,0)$ | $(4,2,2,1,1,1,1,1)$ | 38 | 38 |
| $SU(3)$ | $(5,1,6,0,0)$ | $(6,2,1,1,1,1)$ | 57 | 49 |
| $SU(3)$ | $(4,0,4,4,0)$ | $(6,2,2,2)$ | 19 | 34 |
| $SU(4)$ | $(3,1,8,0,0)$ | $(4,2,1,1,1,1,1,1)$ | 77 | 80 |
| $SU(4)$ | $(2,0,5,5,0)$ | $(4,2,2,2,2)$ | 38 | 39 |

An ordinary charge has a certified classical dimension when every Taylor summand contributing to its character has certified multiplicity. Expanding the six diagrams settles $48+90+60+24=222$ additional three-colour charges at levels 27 through 30 and $12+27+24+9=72$ four-colour charges at levels 25 through 28. Of the newly classified three-colour charges, twelve at level 29 and nine at level 30 meet a possible higher differential. The table includes the unit once in each window. [Three-colour charges](data/su3-next-rotation-charges.json) · [Four-colour charges](data/su4-next-rotation-charges.json)

| Group and level cutoff | Classical charges / all | Classical dimension on those charges | Charges with exact final dimension | Final dimension on those charges |
|---|---:|---:|---:|---:|
| $SU(3)$, 30 | 5714 / 7364 | 3927319 | 5693 | 3894952 |
| $SU(4)$, 28 | 4103 / 5543 | 2963462 | 4103 | 2963462 |

To reproduce the multiplicities and both charge tables from the native archives, use the pinned derivative-free inputs above. The first and second primes are $1000003$ and $1000033$.

~~~sh
for n in 3 4; do
  case "$n" in
    3) census=data/su3-level26-nine-edges.json
       set -- --edge data/su3-degree13-edge-31900.zip --edge data/su3-degree13-edge-20830.zip \
         --edge data/su3-degree12-edge-51600.zip --edge data/su3-degree12-edge-40440.zip ;;
    4) census=data/su4-level24-ten-edges.json
       set -- --edge data/su4-degree12-edge-31800.zip --edge data/su4-degree12-edge-20550.zip ;;
  esac
  source="$scratch/su$n-bmn.json"
  lengths="data/su$n-next-rotation-lengths"
  charges="data/su$n-next-rotation-charges"
  python -B rotation_length_extension.py --repository "$production" --source "$source" --census "$census" \
    --colours "$n" "$@" --verify "$lengths.json"
  python -B review_rotation_length_extension.py --repository "$production" --source "$source" --census "$census" \
    --packet "$lengths.json" --verify "$lengths-review.json"
  python -B exact_window_charges.py --repository "$production" --source "$source" --census "$census" \
    --colours "$n" --indices "data/su$n-taylor-page-indices.json" --extension "$lengths.json" --verify "$charges.json"
  python -B review_exact_window_charges.py --repository "$production" --source "$source" --census "$census" \
    --packet "$charges.json" --extension "$lengths.json" --verify "$charges-review.json"
done
~~~

## Six vanishing second differentials

At the following ordinary weights, independent graviton products exhaust the classical cohomology on restriction to diagonal matrices. Each reported rank is the order of a determinant that is nonzero at both primes. [Three-colour determinants](data/su3-higher-graviton-faces-review.json) · [Four-colour determinants](data/su4-higher-graviton-faces-review.json)

| Group | Dotted-first weight | Letter lengths | Ranks | Total |
|---|---|---|---|---:|
| $SU(3)$ | $(2,0,8,3,0)$ | 8 through 13 | $2,36,114,127,56,6$ | 341 |
| $SU(3)$ | $(5,0,6,1,0)$ | 6 through 10 | $18,97,141,82,15$ | 353 |
| $SU(4)$ | $(3,0,8,1,0)$ | 8 through 12 | $43,149,191,76,4$ | 463 |

The kernel of classical Cartan restriction is a Taylor subrepresentation. A vanishing kernel on a weight excludes the kernel on every copy of each diagram occurring at that weight. On the previously computed balanced $SU(3)$ weight $(1,1,4,3,3)$, the two missing diagonal dimensions have already been assigned to the diagram $(3,3,3,3)$ at length nine. Removing this diagram, the three-colour product certificates give 54 Cartan-injective diagrams. All 33 four-colour diagrams tested this way are Cartan-injective. Taylor coefficients of single gravitons have closed completions, and the marked product of closed completions has their ordinary product as its leading term. [Balanced kernel calculation](#the-complete-three-colour-level-26-product-space) · [Graviton completion and marked product](#permanent-taylor-hook-classes)

For the six target rotations below, Weyl subtraction shows that each Taylor summand is among the detected diagrams or the previously certified hooks. Cartan restriction is therefore injective on the entire classical target. Every incoming perturbative boundary restricts to zero on its page. In particular, the induced second differential $d_2$ has rank zero in each row, including all first-correction choices. [Three-colour calculation](data/su3-graviton-page-bounds.json) · [Four-colour calculation](data/su4-graviton-page-bounds.json) · [Pagewise Cartan theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

| Group | Source rotation | Target rotation | Rank of $d_2$ |
|---|---|---|---:|
| $SU(3)$ | $(1,0,8,3,2)$ | $(3,2,6,1,0)$ | 0 |
| $SU(3)$ | $(1,1,8,2,2)$ | $(3,3,6,0,0)$ | 0 |
| $SU(3)$ | $(2,0,8,2,2)$ | $(4,2,6,0,0)$ | 0 |
| $SU(4)$ | $(1,0,7,3,2)$ | $(3,2,5,1,0)$ | 0 |
| $SU(4)$ | $(1,1,7,2,2)$ | $(3,3,5,0,0)$ | 0 |
| $SU(4)$ | $(2,0,7,2,2)$ | $(4,2,5,0,0)$ | 0 |

At three colours the remaining allowed differentials have no support on the 21 ordinary charges identified above. Their final dimensions sum to $12\cdot2155+6\cdot674+3\cdot821=32367$. The exact final dimension on all 5714 classically resolved charges is $3894952+32367=3927319$. Separating the uncoupled rotations in the conjugation-resolved Euler count raises the lower bound for the **entire** three-colour window from $15308712$ to $15311182$. The four-colour window retains its bound of $17772227$. The replay rebuilds the Taylor cochain multiplicities from all ordinary character rows and counts the maximal even-odd cancellations after subtracting permanent classes. [Three-colour independent check](data/su3-graviton-page-bounds-review.json) · [Four-colour independent check](data/su4-graviton-page-bounds-review.json)

~~~sh
for n in 3 4; do
  case "$n" in
    3) census=data/su3-level26-nine-edges.json; set -- --weight 2 0 8 3 0 --weight 5 0 6 1 0 ;;
    4) census=data/su4-level24-ten-edges.json; set -- --weight 3 0 8 1 0 ;;
  esac
  source="$scratch/su$n-bmn.json"
  faces="data/su$n-higher-graviton-faces"
  bounds="data/su$n-graviton-page-bounds"
  python -B evaluated_product_faces.py --repository "$production" --source "$source" --census "$census" \
    --extension "data/su$n-next-rotation-lengths.json" --colours "$n" --lanes 7 "$@" --verify "$faces.json"
  python -B review_evaluated_product_faces.py --repository "$production" --source "$source" \
    --charges "data/su$n-next-rotation-charges.json" --packet "$faces.json" --verify "$faces-review.json"
  python -B graviton_page_bounds.py --repository "$production" --source "$source" --colours "$n" --verify "$bounds.json"
  python -B review_graviton_page_bounds.py --repository "$production" --packet "$bounds.json" --verify "$bounds-review.json"
done
~~~

## Eleven further Taylor multiplicities

The table lists the two dotted charges followed by the three flavour charges. The last two columns count the new irreducible diagram at odd and even letter length, respectively. On each of the eleven rotations the native maps give the same rank at $1000003$ and $1000033$ in every length. After subtracting the known diagrams, the two conjugation-resolved Euler indices attain the resulting upper bounds over the rationals.

| Colours | Rotation highest weight | Taylor diagram | Odd | Even |
|---:|---|---|---:|---:|
| 3 | [(2,0,10,2,0)](data/su3-q14-edge-2-0-10-2-0.zip) | (4,2,1,1,1,1,1,1,1,1) | 38 | 38 |
| 3 | [(4,0,8,1,0)](data/su3-q13-edge-4-0-8-1-0.zip) | (5,2,1,1,1,1,1,1) | 55 | 60 |
| 3 | [(1,0,8,2,2)](data/su3-q13-edge-1-0-8-2-2.zip) | (4,3,1,1,1,1,1,1) | 45 | 47 |
| 3 | [(2,0,9,3,0)](data/su3-q14-edge-2-0-9-3-0.zip) | (4,2,2,1,1,1,1,1,1) | 44 | 49 |
| 3 | [(2,0,6,6,0)](data/su3-q14-edge-2-0-6-6-0.zip) | (4,2,2,2,2,2) | 6 | 12 |
| 3 | [(1,0,9,2,2)](data/su3-q14-edge-1-0-9-2-2.zip) | (4,3,1,1,1,1,1,1,1) | 57 | 60 |
| 3 | [(2,0,6,5,0)](data/su3-q13-edge-2-0-6-5-0.zip) | (4,2,2,2,2,1) | 14 | 20 |
| 3 | [(2,0,7,4,0)](data/su3-q13-edge-2-0-7-4-0.zip) | (4,2,2,2,1,1,1) | 34 | 28 |
| 3 | [(1,0,4,4,4)](data/su3-q13-edge-1-0-4-4-4.zip) | (4,3,3,3) | 4 | 6 |
| 4 | [(2,2,4,3,0)](data/su4-degree11-edge-22430.zip) | (4,4,2,1) | 32 | 35 |
| 4 | [(2,0,9,2,0)](data/su4-q13-edge-2-0-9-2-0.zip) | (4,2,1,1,1,1,1,1,1) | 109 | 110 |

For the four-colour weight $(2,2,4,3,0)$, the length-eight cohomology has dimension $19253-8498-10524=231$. Subtracting the known Taylor summands at each length leaves $1,12,23,23,8$ copies of $(4,4,2,1)$ at lengths five through nine. The odd and even totals are $1+23+8=32$ and $12+23=35$. [Three-colour length reconstruction](data/su3-further-rotations-lengths-review.json) · [Four-colour length reconstruction](data/su4-further-rotations-lengths-review.json)

Weyl subtraction and an independent signed-permutation calculation give the same ordinary-charge dimensions. Removing the six previously certified zero second differentials from the incident arrows gives the following exact final-page counts. The three-colour increase is $5939-5714=225$ charges and $4108507-3927319=181188$ dimensions. The four-colour increase is $4142-4103=39$ charges and $3020894-2963462=57432$ dimensions. [Three-colour charge check](data/su3-further-rotations-charges-review.json) · [Four-colour charge check](data/su4-further-rotations-charges-review.json) · [Six zero maps](#six-vanishing-second-differentials)

The following replay reads the rotation order from the published packets. Run it in this directory with the pinned production checkout and derivative-free inputs used above.

~~~sh
for n in 3 4; do
  case "$n" in
    3) census=data/su3-level26-nine-edges.json ;;
    4) census=data/su4-level24-ten-edges.json ;;
  esac
  source="$scratch/su$n-bmn.json"
  lengths="data/su$n-further-rotations-lengths"
  charges="data/su$n-further-rotations-charges"
  cartan="data/su$n-graviton-page-bounds.json"
  set --
  for edge in $(python -c 'import json,sys; print(" ".join(v["edge"] for v in json.load(open(sys.argv[1]))["diagrams"]))' "$lengths.json"); do
    set -- "$@" --edge "data/$edge"
  done
  python -B rotation_length_extension.py --repository "$production" --source "$source" --census "$census" --colours "$n" "$@" --verify "$lengths.json"
  python -B review_rotation_length_extension.py --repository "$production" --source "$source" --census "$census" --packet "$lengths.json" --verify "$lengths-review.json"
  python -B exact_window_charges.py --repository "$production" --source "$source" --census "$census" --colours "$n" --indices "data/su$n-taylor-page-indices.json" --extension "$lengths.json" --cartan "$cartan" --verify "$charges.json"
  python -B review_exact_window_charges.py --repository "$production" --source "$source" --census "$census" --packet "$charges.json" --extension "$lengths.json" --cartan "$cartan" --verify "$charges-review.json"
done
~~~

## Proper products at Taylor degrees thirteen and fourteen

Each row gives the ranks of the proper products on one ordinary charge, in order of increasing letter length. The columns are explicit products of closed trace factors. Evaluation on traceless diagonal fields gives a nonzero determinant at each of the primes $1000003$ and $1000033$. At every length its rank equals the classical cohomology dimension.

| Colours | Dotted-first weight | Lengths | Ranks | Total |
|---:|---|---|---|---:|
| 3 | (2,0,9,3,0) | 9–14 | 3, 49, 130, 146, 63, 7 | 398 |
| 3 | (2,0,6,5,0) | 8–13 | 10, 70, 168, 166, 68, 7 | 489 |
| 3 | (4,0,8,1,0) | 8–12 | 35, 114, 142, 54, 5 | 350 |
| 3 | (1,0,8,2,2) | 8–13 | 20, 140, 320, 304, 144, 27 | 955 |
| 3 | (1,0,9,2,2) | 9–14 | 29, 187, 364, 349, 162, 30 | 1121 |
| 4 | (2,0,9,2,0) | 9–13 | 30, 191, 331, 222, 40 | 814 |

The six ranks sum to $3313+814=4127$. At three colours the stable image accounts for $4108177$ of $4108506$ dimensions at positive charge. Of the remaining $329$, proper products add zero dimensions modulo the stable image, and dotted translations account for $84$, leaving $245$. All $3020893$ four-colour dimensions in the classified positive charges lie in the stable image. The ranks of stable classes and proper products are now known on all $5938$ and $4141$ classically resolved positive charges, including respectively $23$ and $21$ zero-dimensional charges. [Three-colour product determinants](data/su3-degree-13-14-products-review.json) · [Four-colour product determinants](data/su4-degree-13-products-review.json) · [Three-colour joint quotient](data/su3-further-rotation-descendants-review.json) · [Four-colour joint quotient](data/su4-further-rotation-descendants-review.json)

The charge tables in the following replay include every dimension used by the earlier determinant packets. Each earlier review is matched to both the charge file and its independent receipt.

~~~sh
for n in 3 4; do
  case "$n" in
    3) j=26; degree=13-14 ;;
    4) j=24; degree=13 ;;
  esac
  name=data/su$n
  faces="$name-degree-$degree-products"
  charges="$name-further-rotations-charges.json"
  window="$name-further-rotation-stable-products"
  joint="$name-further-rotation-descendants"
  source="$scratch/su$n-bmn.json"
  python -B review_evaluated_product_faces.py --repository "$production" --source "$source" --charges "$charges" --packet "$faces.json" --verify "$faces-review.json"
  set -- --source "$source" --charges "$charges" --previous-charges "$name-level$j-formal-charges.json" --previous-charges "$name-next-rotation-charges.json" --faces "$name-evaluated-products.json" --faces "$name-level$j-balanced-products.json" --faces "$name-higher-graviton-faces.json" --faces "$faces.json"
  python -B stable_colour_window.py --colours "$n" "$@" --verify "$window.json"
  python -B review_stable_colour_window.py --repository "$production" "$@" --packet "$window.json" --verify "$window-review.json"
  python -B stable_product_descendants.py --window "$window.json" --verify "$joint.json"
  python -B review_stable_product_descendants.py --repository "$production" --window "$window.json" --packet "$joint.json" --verify "$joint-review.json"
done
~~~

## Four-colour cohomology at high dotted spin

At dotted-first weight $(5,1,5,0,0)$ the native differential minors and the independent second-prime calculation give length-five through length-ten dimensions $(5,53,113,110,34,2)$. Subtracting the previously determined summands leaves one new Taylor diagram, $(6,2,1,1,1)$, with length multiplicities $(5,29,42,22,3,0)$. The charge-conjugation indices saturate the odd and even upper bounds $5+42+3=50$ and $29+22=51$. [Native minors](data/su4-degree11-edge-51500.zip) · [Independent length reconstruction](data/su4-high-spin-level28-lengths-review.json)

| Level | Additional ordinary charges | Additional final dimension |
|---:|---:|---:|
| 25 | 24 | 155700 |
| 26 | 45 | 158835 |
| 27 | 36 | 64680 |
| 28 | 15 | 10659 |
| Total | 120 | 389874 |

Including the unit, $4142+120=4262$ of the $5543$ charges have exact final dimension, with sum $3020894+389874=3410768$. The product test at $(5,0,5,1,0)$ gives six full-rank determinants at each prime, of orders $12,83,139,119,34,2$. These $389$ proper products exhaust this charge. Together with the earlier product tests they determine the product rank on all $4261$ classified positive charges, including $21$ of dimension zero. Their stable image has total dimension $3410767$. [Complete charge table](data/su4-high-spin-level28-charges.json) · [Signed-cycle check](data/su4-high-spin-level28-charges-review.json) · [Product determinants](data/su4-high-spin-products-review.json) · [Stable ranks](data/su4-high-spin-level28-stable-products.json) · [Translation quotient](data/su4-high-spin-level28-descendants-review.json)

Replay from this directory with the production checkout and the pinned four-colour derivative-free input used above.

~~~sh
base=data/su4
source="$scratch/su4-bmn.json"
census="$base-level24-ten-edges.json"
lengths="$base-high-spin-level28-lengths.json"
charges="$base-high-spin-level28-charges.json"
window="$base-high-spin-level28-stable-products.json"
joint="$base-high-spin-level28-descendants.json"
python -B review_rotation_length_extension.py --repository "$production" --source "$source" --census "$census" --packet "$lengths" --verify "$base-high-spin-level28-lengths-review.json"
python -B review_exact_window_charges.py --repository "$production" --source "$source" --census "$census" --extension "$lengths" --cartan "$base-graviton-page-bounds.json" --packet "$charges" --verify "$base-high-spin-level28-charges-review.json"
python -B review_evaluated_product_faces.py --repository "$production" --source "$source" --charges "$charges" --packet "$base-high-spin-products.json" --verify "$base-high-spin-products-review.json"
set -- --source "$source" --charges "$charges"
for suffix in level24-formal next-rotation further-rotations; do set -- "$@" --previous-charges "$base-$suffix-charges.json"; done
for suffix in evaluated-products level24-balanced-products higher-graviton-faces degree-13-products high-spin-products; do set -- "$@" --faces "$base-$suffix.json"; done
python -B review_stable_colour_window.py --repository "$production" "$@" --packet "$window" --verify "$base-high-spin-level28-stable-products-review.json"
python -B review_stable_product_descendants.py --repository "$production" --window "$window" --packet "$joint" --verify "$base-high-spin-level28-descendants-review.json"
~~~

## Complete four-colour level 24

At dotted-first weight $(2,0,4,3,2)$, subtracting the known diagrams from the native length ranks leaves Taylor diagram $(5,3,2,1)$. Its multiplicities at lengths five through ten are $(3,29,52,46,15,1)$. Their odd and even sums are $3+52+15=70$ and $29+46+1=76$. The signed character saturates both bounds. This fixes the remaining 21 ordinary charges at level 24. The signed-cycle replay on the native cochains gives

$$
454+21=475,\qquad 687051+198403=885454
$$

for the number of charges and the final cohomology dimension. Two charges have dimension zero. The stable image is $885454$-dimensional. Proper products have rank $884998$. The joint quotient by proper products and dotted translations vanishes on each charge, so translations have rank $885454-884998=456$ modulo products. [Native rotation](data/su4-degree11-edge-20432.zip) · [All charge dimensions](data/su4-complete-level24-charges.json) · [Stable and product ranks by charge](data/su4-complete-level24-stable-products.json)

| Native weight | New Taylor diagram | Odd multiplicity | Even multiplicity |
|---|---|---:|---:|
| $(4,0,7,1,0)$ | $(5,2,1,1,1,1,1)$ | 103 | 108 |
| $(2,0,7,3,0)$ | $(4,2,2,1,1,1,1)$ | 110 | 112 |
| $(1,0,7,2,2)$ | $(4,3,1,1,1,1,1)$ | 92 | 96 |

Together the four diagrams give additional final dimensions $(198403,42660,100500,104616,55098)$ on $(21,18,36,36,30)$ charges at levels 24 through 28. Thus $4262+141=4403$ of the 5543 registered charges are decided, of total dimension $3410768+501277=3912045$ including the unit. [Length reconstruction](data/su4-complete-level24-lengths-review.json) · [Independent charge reconstruction](data/su4-complete-level24-charges-review.json)

The proper-product minors at $(1,1,3,3,3)$ have orders $12,505,2474,5685,5502,2383,376$, which sum to $16937$. The two other required weights $(3,0,7,2,0)$ and $(3,0,7,1,1)$ give ranks $1160$ and $2311$. All 19 determinants are nonzero at both $1000003$ and $1000033$. Their orders exhaust the independent upper bounds at each letter length. [Both determinant residues at every length](data/su4-complete-level24-products-review.json) · [Stable rank check](data/su4-complete-level24-stable-products-review.json) · [Translation check](data/su4-complete-level24-descendants-review.json)

With the production checkout and the four-colour derivative-free input used above, replay from this directory.

~~~sh
base=data/su4
source="$scratch/su4-bmn.json"
census="$base-level24-ten-edges.json"
lengths="$base-complete-level24-lengths.json"
charges="$base-complete-level24-charges.json"
window="$base-complete-level24-stable-products.json"
joint="$base-complete-level24-descendants.json"
python -B review_rotation_length_extension.py --repository "$production" --source "$source" --census "$census" --packet "$lengths" --verify "$base-complete-level24-lengths-review.json"
python -B review_exact_window_charges.py --repository "$production" --source "$source" --census "$census" --extension "$lengths" --cartan "$base-graviton-page-bounds.json" --packet "$charges" --verify "$base-complete-level24-charges-review.json"
python -B review_evaluated_product_faces.py --repository "$production" --source "$source" --charges "$charges" --packet "$base-complete-level24-products.json" --verify "$base-complete-level24-products-review.json"
set -- --source "$source" --charges "$charges"
for suffix in level24-formal next-rotation further-rotations high-spin-level28; do set -- "$@" --previous-charges "$base-$suffix-charges.json"; done
for suffix in evaluated-products level24-balanced-products higher-graviton-faces degree-13-products high-spin-products complete-level24-products; do set -- "$@" --faces "$base-$suffix.json"; done
python -B review_stable_colour_window.py --repository "$production" "$@" --packet "$window" --verify "$base-complete-level24-stable-products-review.json"
python -B review_stable_product_descendants.py --repository "$production" --window "$window" --packet "$joint" --verify "$base-complete-level24-descendants-review.json"
~~~

## Three-colour degree-fourteen product ranks

At dotted-first weights $(2,0,8,4,0)$ and $(2,0,7,5,0)$, subtraction of the known Taylor diagrams isolates $(4,2,2,2,1,1,1,1)$ and $(4,2,2,2,2,1,1)$ respectively. Their nonzero length multiplicities run from nine to thirteen.

| Weight | Lengths 9, 10, 11, 12, 13 | Negative | Positive |
|---|---|---:|---:|
| $(2,0,8,4,0)$ | $8,22,33,15,2$ | 43 | 37 |
| $(2,0,7,5,0)$ | $5,18,20,8,1$ | 26 | 26 |

The native cochain bounds and signed characters agree. Branching resolves 30 more charges at level 29 and 45 at level 30. Their final cohomology dimensions sum to $30648$ and $32520$, respectively. With the unit, the exact coverage is $5939+75=6014$ of 7364 charges and $4108507+63168=4171675$ permanent dimensions. [First native rotation](data/su3-q14-edge-2-0-8-4-0.zip) · [Second native rotation](data/su3-q14-edge-2-0-7-5-0.zip) · [Independent character and rank checks](data/su3-two-degree14-rotations-lengths-review.json) · [Ordinary-charge check](data/su3-two-degree14-rotations-charges-review.json)

Direct evaluated trace products at the two displayed weights and at $(2,0,6,6,0)$ have ranks $521$, $599$ and $626$. Nineteen nonzero minors at each of two primes attain the independent cohomology bounds by length. Their stable trace representatives exhaust the 75 new blocks. Across all 6013 classified positive charges the stable image has dimension $4171345$ in dimension $4171674$. The 329-dimensional quotient has zero additional proper-product image and an 84-dimensional translation image, leaving 245 dimensions. [Product determinants](data/su3-two-degree14-rotations-products-review.json) · [Stable ranks](data/su3-two-degree14-rotations-stable-products-review.json) · [Joint quotient](data/su3-two-degree14-rotations-descendants-review.json)

Using the three-colour input above, replay from this directory.

~~~sh
base=data/su3
source="$scratch/su3-bmn.json"
census="$base-level26-nine-edges.json"
lengths="$base-two-degree14-rotations-lengths.json"
charges="$base-two-degree14-rotations-charges.json"
window="$base-two-degree14-rotations-stable-products.json"
joint="$base-two-degree14-rotations-descendants.json"
python -B review_rotation_length_extension.py --repository "$production" --source "$source" --census "$census" --packet "$lengths" --verify "$base-two-degree14-rotations-lengths-review.json"
python -B review_exact_window_charges.py --repository "$production" --source "$source" --census "$census" --extension "$lengths" --cartan "$base-graviton-page-bounds.json" --packet "$charges" --verify "$base-two-degree14-rotations-charges-review.json"
python -B review_evaluated_product_faces.py --repository "$production" --source "$source" --charges "$charges" --packet "$base-two-degree14-rotations-products.json" --verify "$base-two-degree14-rotations-products-review.json"
set -- --source "$source" --charges "$charges"
for suffix in level26-formal next-rotation further-rotations; do set -- "$@" --previous-charges "$base-$suffix-charges.json"; done
for suffix in evaluated-products level26-balanced-products higher-graviton-faces degree-13-14-products two-degree14-rotations-products; do set -- "$@" --faces "$base-$suffix.json"; done
python -B review_stable_colour_window.py --repository "$production" "$@" --packet "$window" --verify "$base-two-degree14-rotations-stable-products-review.json"
python -B review_stable_product_descendants.py --repository "$production" --window "$window" --packet "$joint" --verify "$base-two-degree14-rotations-descendants-review.json"
~~~
