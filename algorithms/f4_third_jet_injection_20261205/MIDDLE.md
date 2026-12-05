# All 3720 native middle cochains and their outgoing differential

At level 36 the middle cochains have twelve first jets and one odd second jet. The ordinary flavour weight is $(4,4,4,2)$. Removing the two slots of the second jet leaves two first-jet shapes with the following exact [character multiplicities](SOURCE_TYPES.md).

| First-jet shape | Ordered trace products | Albert contractions | Dimension | Native minor modulo 1009 |
|---|---:|---:|---:|---:|
| $(4,4,3,1)$ | 1490 | 361 | 1851 | 349 |
| $(4,3,3,2)$ | 1507 | 362 | 1869 | 759 |

For each row the independent construction evaluates all 52 colour coefficients at each of 46 integral quadruples. It retains the actual alternating columns, ordered trace words, metric and cubic contractions. The two banks reconstruct $1851\cdot46\cdot52+1869\cdot46\cdot52=8898240$ original entries. [First bank](data/middle-4431.json.gz) · [Second bank](data/middle-4332.json.gz) · [Independent reconstruction](verify_covariants.py)

## A common native frame

Write $X_i$ for the four first jets and $Y_{ij}$ for the oriented second jet, with $0\leq i<j\leq3$. In the first bank the coefficient of $Y_{23}$ in the coupled cochain is four times the highest first-jet covariant. In the second bank it vanishes, and the coefficient of $Y_{12}$ is the highest covariant itself. These are the primitive integral solutions of the three simultaneous raising equations. [Flavour equations](coupling.py)

Take the first bank's 1851 pivot evaluations on $Y_{23}$ and the second bank's 1869 pivot evaluations on $Y_{12}$. The vanishing lower-left block gives the determinant in the native cochain frame.

$$
4^{1851}\cdot349\cdot759=102\pmod{1009}.
$$

All denominators are units modulo 1009. The nonzero determinant and the character dimension give a rational basis of the full middle space.

## The outgoing map on each representative

The rational evaluator substitutes $Q_0X_i=0$ and $Q_0Y_{ij}=[X_i,X_j]$ into every coupled row. A common integral assignment gives 3720 exact source values and 3720 exact image values. For example, the last row of the second bank evaluates to $96409960/3$ before substitution and $-155898834$ after it. The defining matrices and the adjoint structure constants give identical brackets in all six slots. [Rational evaluator](native_action.py) · [Exact values](data/middle-action.json.gz) · [Batch construction](middle_action.py)

The independent calculation reconstructs each marked coefficient by changing the four first jets in its highest covariant. The second bank needs three permutations. For the first bank the coefficient of $Y_{12}$ is the sum of a first derivative and a mixed second derivative of the highest covariant. In the first, replace $X_1$ by $X_1+tX_3$ and extract the coefficient of $t$. In the second, replace $X_1$ by $X_1+sX_2$, extract the coefficient of $s$, then replace $X_2$ by $X_2+tX_3$ and extract the coefficient of $t$. The other pairs follow by permutations of the first three labels. The dependence on $s$ is linear. For the polynomial in $t$, of degree at most three, its linear coefficient is

$$
\frac{8\bigl(p(1)-p(-1)\bigr)-\bigl(p(2)-p(-2)\bigr)}{12}.
$$

Expansion in the original alternating columns verifies these identities over the rationals. Evaluating the resulting 39 and three substitutions reproduces every source and image value modulo 1009. [Polarization calculation](middle_polarization.py) · [Independent receipt](data/middle-independent.json)

The [terminal right inverse](../f4_terminal_saturation_20261205/RIGHT_INVERSE.md) supplies 703 independent images and excludes the remaining terminal direction by Cartan evaluation. Thus the outgoing map in this basis has rank 703 and nullity $3720-703=3017$. To obtain every element of its kernel, start from any linear combination of the 3720 rows and subtract the terminal primitive of its image. The procedure fixes each closed cochain. The full incoming rank still depends on the 9103 two-second-jet predecessors and their intersection with the 904 third-jet images.

## Reproduction

Run from this directory with NumPy, SciPy and python-flint.

```sh
python -B verify_middle.py
scratch=$(mktemp -d)
for shape in 4431 4332
do
    for kind in graphs traces
    do
        python -B verify_covariants.py --packet "data/middle-$shape.json.gz" --kind "$kind" \
            --checkpoint "$scratch/middle-$shape-review-$kind.json"
        python -B middle_action.py --packet "data/middle-$shape.json.gz" --kind "$kind" \
            --checkpoint "$scratch/middle-$shape-action-$kind.json"
        python -B middle_polarization.py --packet "data/middle-$shape.json.gz" --kind "$kind" \
            --receipt "$scratch/middle-$shape-polar-$kind.json"
    done
done
python -B verify_middle.py --replays "$scratch"
```
