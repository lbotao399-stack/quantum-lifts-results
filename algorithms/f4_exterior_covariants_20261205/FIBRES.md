# Rational primitives in the full level-36 middle space

The classical differential $Q_0$ maps the 10007 native predecessors into two middle components of dimensions 1851 and 1869. Projecting its image onto the first and second components gives rational ranks $1845$ and $1865$. In the original bases the selected lower-rank determinants are $573$ and $820$ modulo $1009$. Six and four independent rational covectors annihilate every projected predecessor, respectively. Their values on selected middle basis vectors form identity matrices. The resulting upper bounds attain the two minor orders.

$$
1851-6=1845,\qquad 1869-4=1865.
$$

The original closed product evaluates to $(0,0,0,0,0,243/2)$ and $(-873/7,-261/40,62127/40,-10125)$ on those covectors. Its projection is outside the boundary image in each component. The [joint incoming rank](RATIONAL.md) is $3016$. By rank–nullity on the two coordinate projections of that image, its subspaces supported only on the first or only on the second component have dimensions $3016-1865=1151$ and $3016-1845=1171$. The quotient by their direct sum has dimension $3016-1151-1171=694$. [First projected minor and covectors](data/integral/projection-4431.json.gz) · [Second projected minor and covectors](data/integral/projection-4332.json.gz) · [Exact substitutions](check_projected_rank.py)

## All homogeneous predecessors

Prescribe the $10007-3016=6991$ free predecessor coefficients in their original order. Accumulate their images on 1845 first-component and 1171 second-component evaluations. On the remaining 3016 predecessor coefficients this system has determinant $121$ modulo $1009$. Solving for the negative accumulated image gives the unique homogeneous predecessor with those prescribed values. The selected evaluations are injective on the full image by its rational rank. Each of the ten source families has a restart checkpoint. [Selected frame](data/integral/frame.json) · [Rational solver](solve_fibre.py)

For the supplied assignment all 6991 free and all 3016 pivot coefficients are nonzero. A separate contraction of that vector with the original integer tables gives 1851 and 2236 zero coordinates. The tables separate both native middle spaces, with minors $756$ and $930$ modulo $1009$. After clearing denominators, the vector also vanishes on all 3720 original modular evaluations. Independent reconstruction from forward traces and signed Albert permutations covers all $1869\cdot2236=4179084$ second-component middle coordinates and $8654\cdot2236=19350344$ predecessor coordinates. The remaining $1353\cdot2236=3025308$ entries vanish by their exact flavour couplings. [Full-support relation](data/integral/pivot-solution.json.gz) · [Independent direct substitution](data/integral/review-fibre.json) · [Second-component native reconstruction](data/integral/native-review.json)

## An arbitrary middle cochain

In a closed cochain the coefficient on zero-based middle row 1850 is $243/2$ times the coefficient of the original product in cohomology. Subtract that multiple of the product, solve on the same 3016 pivots, and test the residual on both complete integral frames. The rank identity $3720-703=3016+1$ proves that this procedure succeeds for every cycle. A nonzero residual after this subtraction and pivot solve proves failure of closure. Every primitive of the boundary part differs from the pivot solution by one of the homogeneous predecessors above. [Decomposition and closure test](middle_coordinates.py)

The product has 1930 nonzero original middle coordinates. Adding the image of predecessor 3152 changes its representative and gives exactly $-1$ on pivot predecessor 2533, with the product coefficient still one. On middle row 1 the original differential has value $-122131597824$ at seed $202612053720$. [Product coordinates](data/integral/product-coordinates.json.gz) · [Product plus a boundary](data/integral/boundary-plus-product.json.gz) · [Nonclosed cochain](data/integral/nonclosed.json.gz)

## Reproduction

Use the dependencies and original basis packages in [the native rank calculation](RATIONAL.md). Run in this directory with a new writable `scratch` directory.

```sh
python -B review_integral.py
python -B integral_transport.py --component 1 --sparse-middle data/integral/middle.i64.gz \
    --second data/integral --write "$scratch/transport.json"
cmp "$scratch/transport.json" data/integral/transport-4332.json
python -B check_projected_rank.py --component 0
python -B check_projected_rank.py --component 1
python -B integral_solutions.py frame --second data/integral --points 43 --out "$scratch/frame"
python -B solve_fibre.py --frame "$scratch/frame" --free data/integral/all-free.json --out "$scratch/solved"
python -B check_fibre.py --free data/integral/all-free.json --solved "$scratch/solved" \
    --second data/integral --second-record data/integral/transport-4332.json
python -B middle_coordinates.py decompose --frame "$scratch/frame" \
    --middle data/integral/product-coordinates.json.gz --out "$scratch/product.json.gz"
cmp "$scratch/product.json.gz" data/integral/product-decomposition.json.gz
```

Starting from the published integer tables, constructing the selected frame, solving the full-support example and independently substituting it took $10.03+17.42+3.21=30.66$ CPU seconds. The largest process RSS for these three sequential stages was $972931072$ bytes on macOS. Construction of the native integer tables and their trace and Albert reconstructions precede this measurement.

To regenerate the independent second-component traces and graphs from the native recipes, run

```sh
for family in third-3332 third-4331 3322-sym 4222-alt 3331-alt 3331-sym 4321-alt 4321-sym
do
    for kind in traces graphs
    do
        python -B "review_integer_$kind.py" --component 1 --family "$family" \
            --archive "data/integral/$family.i64.gz" --detector data/integral/tests.json.gz \
            --checkpoint "$scratch/second-review-$kind-$family.json"
    done
done
for kind in traces graphs
do
    python -B review_integer_middle.py --component 1 --kind "$kind" --frame data/integral/middle.i64.gz \
        --detector data/integral/tests.json.gz --checkpoint "$scratch/second-review-middle-$kind.json"
done
python -B review_integral.py --replays "$scratch"
```

## Cost of the complete native solve

The measured replay starts with the original cochain recipes. It builds both integral middle frames and every incident predecessor action, constructs the separating covectors, solves for the prescribed 6991 free coordinates and checks the result on the native tables. It also decomposes the original closed product. All 34 trace and graph reconstruction passes agree with the published coordinates. The two rational projections and the original modular frame give respectively 1851, 2236 and 3720 zero coordinates on the recovered relation. [Measured commands and checks](data/integral/resource-costs.json.gz)

| Invocation | User plus system CPU seconds |
|---|---:|
| Initial run, including the interruption at stage 44 | 4166.01 |
| Restart through stage 106 | 13682.96 |
| Sixteen additional independent evaluations | 11776.76 |
| Total | 29625.73 |

The largest individual process used 1627586560 bytes of resident memory. The total includes the parent processes and the interrupted attempt. The nested child counters independently give 29621.540841 CPU seconds. Each integral table is compared with the original before the solution is accepted. [Restartable calculation](replay_fibre.py) · [Independent evaluations](parallel_reviews.py) · [Receipt check](resource_costs.py)

~~~sh
python -B replay_fibre.py run "$scratch"
python -B resource_costs.py verify data/integral/resource-costs.json.gz
~~~
