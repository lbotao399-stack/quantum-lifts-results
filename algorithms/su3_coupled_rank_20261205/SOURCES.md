# The three direct source components have one soluble linear combination

For the original $SU(3)$ level-30 representative $O_0$, the first equation $Q_0y=-Q_1O_0$ has nonzero source components only in native targets 9 and 12. The direct source $-Q_2O_0$ in $Q_1y+Q_0z=-Q_2O_0$ has support only in target 31. In the three-dimensional span of these components, the intersection with the image of the complete coupled map is the line through the original right-hand side. [Original equations and rational existence](README.md)

## Two independent conditions on the source

Subscripts on a parenthesized cochain select its original target profile. The following entries are the coefficients of the product of the five exterior generators at the same integral traceless colour assignment. The exact calculation differentiates each cyclic trace and applies the signed Leibniz rule to the trace factors. A separate native matrix calculation differentiates the matrix products before taking their traces. [Calculation](source_closure.py) · [Exact coefficients and frame digest](data/source-closure.json)

| Differentiated cochain | Source terms | Exterior coefficient over $\mathbb Q$ | Modulo 1000033 |
|---|---:|---:|---:|
| $Q_0(-Q_1O_0)_9$ | 164066 | $2064805490/3$ | 579137 |
| $Q_0(-Q_1O_0)_{12}$ | 49038 | $-2064805490/3$ | 420896 |
| $Q_0(-Q_2O_0)_{31}$ | 23055 | $-782892110/3$ | 711265 |

Take rational coefficients $\alpha,\beta,\gamma$ on the three source components, in the order in the table. Applying $Q_0^2=0$ to the first equation gives

$$
0=Q_0\bigl(\alpha(-Q_1O_0)_9+\beta(-Q_1O_0)_{12}\bigr)
\quad\Longrightarrow\quad
0=(\alpha-\beta)\frac{2064805490}{3}.
$$

Thus $Q_0y=-\alpha Q_1O_0$. The next coefficient of the nilpotency identity gives $Q_0Q_1=-Q_1Q_0$. The following coefficient gives $Q_0(-Q_2O_0)=-Q_1(-Q_1O_0)$ since $Q_0O_0=0$. Consequently the second equation requires

$$
0=Q_0\bigl(\gamma(-Q_2O_0)-Q_1y\bigr)
=(\gamma-\alpha)Q_0(-Q_2O_0)
\quad\Longrightarrow\quad
0=(\gamma-\alpha)\frac{-782892110}{3}.
$$

Conversely, multiplying a rational solution of the original equations by the common coefficient supplies a solution for every $\alpha=\beta=\gamma$. This necessity and sufficiency includes all 28311 first and 49328 second correction variables.

The separate first-equation source profiles increase the first classical rank from $18003$ to $18004$. Adjoining the direct source in target 31 to the complete second classical map increases its rank from $32144$ to $32145$. Adjoining all three columns to the complete coupled map increases its rank from $50147$ to $50147+3-1=50149$. In particular, for **every** first correction solving $Q_0y=-Q_1O_0$,

$$
Q_0Q_1y=Q_0(-Q_2O_0)\ne0 .
$$

This includes the full 10308-dimensional first-correction freedom. The 424-coefficient solution of the isolated target-31 classical equation necessarily produces an image in at least one further target. [Isolated target-31 calculation](PROJECTIONS.md)

## Exact values on the original evaluation frames

The lifted frames preserve the two independent diagonal entries of each colour matrix and set the third to minus their sum. After clearing the trace coefficients' common denominator, a length-$L$ monomial with $f$ odd letters has each exterior coefficient bounded in absolute value by $(3M)^L f!$, where $M$ is the largest absolute integral matrix entry. There are at most $3^L$ colour assignments and at most $f!$ assignments of the specified exterior generators. Multiplying by the sum of the absolute cleared coefficients bounds each coordinate of the polynomial. The product of the distinct reconstruction primes exceeds twice that bound in each of the three profiles. The signed residue in this interval is therefore unique. [Bounded reconstruction](integer_rhs.py) · [Independent check](check_integer_rhs.py)

| Order | Native targets | Evaluation coordinates | Exact zeros | Denominators of nonzero profiles |
|---|---:|---:|---:|---|
| First | 13 | 34901 | 23721 | 18 on targets 9 and 12 |
| Second | 37 | 65406 | 64926 | 9 on target 31 |

All 50 original right-hand-side file digests agree. Independently repeating the integer matrix products at the first and last colour assignments of each nonzero profile checks 116 exact coordinates. The complete residue check covers $98340+24640+4800=127780$ entries. [Exact vectors, bounds and prime data](data/native-rhs) · [Independent substitutions](data/native-rhs/review.json)

Use the native package at commit `c778cd7c3ceb72ad8082d791b2aee5f0df082164` with its C++ kernels built. From this solver directory, the following commands regenerate the source for first target 9, check all published source vectors and repeat the three Ward evaluations. For the other two reconstructions use `--order 1 --target 12` and `--order 2 --target 31`.

~~~sh
package="$baseline/algorithms/su3_independent_prime_20261118"
reference="$baseline/data/N4_SU3_j30_independent_residuals_20261118.json"
python -B integer_rhs.py --package "$package" --reference "$reference" --order 1 --target 9 \
    --cache "$scratch/lib" --checkpoints "$scratch/residues/1-9" \
    --out "$scratch/1-9.json.gz" --receipt "$scratch/1-9-bound.json"
python -B check_integer_rhs.py --repository "$baseline"
python -B source_closure.py --repository "$baseline"
~~~
