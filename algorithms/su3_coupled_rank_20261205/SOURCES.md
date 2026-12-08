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

## Two unavoidable second-target residuals

Fix a rational solution of the complete first equation with the common source coefficient $\alpha=\beta$. Change the coefficient of $(-Q_2O_0)_{31}$ to $\gamma\ne\alpha$ and require the second equation on target 31. The minimum number of violated equations among the other 36 target profiles is **two**. It is attained on targets **21 and 32**. Thus 35 of the 37 second targets can hold simultaneously, including target 31.

The differential identities give

$$
Q_0\bigl(\gamma(-Q_2O_0)-Q_1y-Q_0z\bigr)
=(\gamma-\alpha)Q_0(-Q_2O_0)_{31}.
$$

A species $(s,d)$ records the number $s$ of theta slots and the dotted Taylor degree $d$. In exterior degree five the right-hand side has two letters of species $(0,1)$, one of $(0,2)$, five of $(1,0)$ and two of $(2,0)$. The native letter splits give precisely seven parent profiles. The entries below are the two daughter species.

| Parent | 19 | 20 | 21 | 24 | 25 | 31 | 32 |
|---|---|---|---|---|---|---|---|
| Daughters | $(0,1),(1,0)$ | $(0,1),(2,0)$ | $(1,0),(2,0)$ | $(0,2),(1,0)$ | $(0,2),(2,0)$ | $(0,1),(0,1)$ | $(1,0),(1,0)$ |

For the next two evaluations, “diagonal line” means the span of $\operatorname{diag}(1,1,-2)$, and “block” means the traceless block-diagonal matrices of sizes $2+1$. “Full” allows every traceless matrix. Species outside the four displayed columns are set to zero. Each omitted parent has vanishing signed letter derivative into the specified profile on the assignment. A direct test uses every admissible parent letter in all 37 profiles. The last column evaluates $Q_0(-Q_2O_0)_{31}$.

| $(1,0)$ | $(2,0)$ | $(0,1)$ | $(0,2)$ | Possible parents | Exact coefficient |
|---|---|---|---|---|---:|
| block | diagonal line | block | diagonal line | 19, 31, 32 | $-5472000$ |
| diagonal line | full | block | full | 20, 21, 24, 25, 31 | $4129056$ |

Once the residual at 31 vanishes, a nonzero residual must occur in each of the disjoint sets $\{19,32\}$ and $\{20,21,24,25\}$. Expanding all 23055 source terms gives 61480 distinct five-generator cyclic multitraces and reproduces both exact coefficients. The original matrix product rule gives residues 528198 and 128924 modulo 1000033. [Colour assignments and rational evaluations](sparse_source_ward.py) · [Expanded-polynomial and signed-letter checks](data/source-ward/independent.json)

For the pure target-31 source, take $y=0$. Prescribe the 269 rational coefficients on classical source profiles 41 and 53 in the packet below. Their images can occur only on targets 18, 21, 31 and 32. Direct substitution gives the prescribed source on all 480 coordinates of target 31 and zero on all 108 coordinates of target 18. The evaluation frames separate the two rational cochain spaces by minors of orders 434 and 73, with determinants 813115 and 241818 modulo 1000033. On targets 21 and 32 the first native coordinates are 190467 and 301239 at that prime. For any fixed first correction, take an extension at the original relative coefficient and add $\gamma-\alpha$ times this primitive to its second correction. This attains the minimum for that same first correction. [Rational coefficients](data/source-ward/conditions.json.gz) · [Original target checks and basis minors](data/source-ward/colour-rank.json)

The three second targets $\{19,31,32\}$ are inclusion-minimal for enforcing $\gamma=\alpha$ given the first equation. On removing 31 the two remaining right-hand sides vanish. On removing 32 the 269-coefficient primitive solves the remaining pair. On removing 19 a different primitive with 424 coefficients in classical source profile 38 solves the remaining pair. Its only possible targets are 16, 19, 24 and 31. Both primitives reproduce the target-31 source over the rationals. The second row of the colour table also forces $\gamma=\alpha$ by stage 41 of the original ordering. [Support inventories and exact substitutions](check_sparse_source_ward.py)

## The first stage that forces each coefficient

In the original production order, first target 9 enters last at stage 13. Through stage 12, scaling the original solution by $\beta$ solves every equation present. At stage 13 the nonzero first-order coefficient $2064805490/3$ forces $\alpha=\beta$.

To vary $\gamma$ with $\alpha=\beta$ fixed, add a second correction supported on classical source profiles 14 and 38. Their only possible targets are, respectively, $\{2,6,16\}$ and $\{16,19,24,31\}$. Of these six targets, only 2, 16 and 31 occur in the first 40 stages. The rational vector in the packet satisfies

$$
(Q_0z)_2=0,\qquad (Q_0z)_{16}=0,\qquad (Q_0z)_{31}=(-Q_2O_0)_{31}.
$$

Its 866 nonzero coefficients lie on an order-866 minor of determinant 350798 modulo 1000033. Direct substitution checks all $178+768+480=1426$ rational evaluations. On the three target spaces the evaluation maps have full-rank minors of orders 146, 734 and 434, with respective determinants 917319, 491432 and 813115 at the same prime. Hence the equalities hold as cochain identities. Adding $(\gamma-\alpha)z$ to the original scaled solution accommodates every rational $\gamma$ through stage 40. [Rational primitive and selected minor](data/source-ward/stage-40-primitive.json.gz) · [Separate substitution and target-frame checks](data/source-ward/stage-41-review.json)

Stage 41 adds target 24. The Ward evaluation with coefficient 4129056 then sees only targets $20,21,24,25,31$, all present. Any solution gives $4129056(\gamma-\alpha)=0$. The resulting exact conditions on the original three input coefficients are

| Production stages imposed | Necessary and sufficient condition |
|---|---|
| 1 through 12 | All rational triples are admitted |
| 13 through 40 | $\alpha=\beta$ |
| 41 through 50 | $\alpha=\beta=\gamma$ |

To reproduce, recover the four classical action blocks for the pairs (target, source) $(2,14),(16,14),(16,38),(31,38)$ with the rational action command below. Supply these blocks to the exact solve and independent check. [Rational solver](source_threshold.py) · [Independent checker](check_source_threshold.py)

~~~sh
package="$production/algorithms/su3_independent_prime_20261118"
reference="$production/data/N4_SU3_j30_independent_residuals_20261118.json"
for pair in '2 14' '16 14' '16 38' '31 38'
do
  set -- $pair
  python -B action.py --package "$package" --reference "$reference" --order 2 \
    --target "$1" --kind second_Q0 --source "$2" --chunk 8 --folder "$scratch/exact"
done
python -B source_threshold.py --repository "$production" --actions "$scratch/exact" \
  --out "$scratch/stage-40.json.gz"
python -B check_source_threshold.py --repository "$production" --actions "$scratch/exact" \
  --payload "$scratch/stage-40.json.gz" --out "$scratch/stage-41.json"
~~~

## A trace identity at three colours

The three-fermion part of $Q_0(-Q_2O_0)_{31}$ contains two letters of species $(0,2)$, seven of $(1,0)$ and one of $(2,0)$. Its only possible parents are 16, 17, 18 and 31. In these four profiles the image of the 269-coefficient primitive equals the pure target-31 source. Consequently its next projected derivative equals the corresponding component of $Q_0^2z=0$. This proves an identity of 37395 cyclic multitraces on arbitrary traceless $3\times3$ colour matrices with the original exterior signs.

Keep these same trace coefficients and evaluate on traceless $4\times4$ matrices. The top coefficient of three exterior generators at the supplied integral point is $3012705532/15$. Both direct differentiation of the 23055 source terms and evaluation of the expanded trace polynomial give this number. Restricting the three-colour identity to a smaller diagonal block proves vanishing for every matrix size at most three. Embedding the four-colour point as a diagonal block gives the same nonzero value at every larger size. This rank comparison concerns the fixed trace polynomial. [Integral assignment, direct checks and supporting frames](colour_rank_identity.py) · [Exact values](data/source-ward/colour-rank.json)

With the original production checkout in `production`, regenerated rational actions in `actions`, and their original-prime row batches in `native`, the following commands reproduce these certificates.

~~~sh
python -B sparse_source_ward.py --repository "$production" --actions "$actions" --out "$scratch/conditions.json.gz"
python -B check_sparse_source_ward.py --repository "$production" --actions "$actions" \
  --payload "$scratch/conditions.json.gz" --out "$scratch/independent.json"
python -B colour_rank_identity.py --repository "$production" --native "$native" --actions "$actions" \
  --payload "$scratch/conditions.json.gz" --out "$scratch/colour-rank.json"
~~~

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
