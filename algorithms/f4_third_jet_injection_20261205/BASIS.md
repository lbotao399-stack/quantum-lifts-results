# The 904 native third-jet cochains and their 904 independent images

At level 36 a cochain in this summand contains eleven first jets and one independent third jet. Removing the three antisymmetric marked flavour slots from $(4,4,4,2)$ leaves precisely $(4,3,3,1)$ and $(3,3,3,2)$. In each of the two first-jet types, keep an arbitrary independent native colour variable. The character multiplicities, recipe counts and determinants in original colour evaluations are

| First-jet type | Traces | Albert networks, including products | Dimension | Determinant modulo 1009 |
|---|---:|---:|---:|---:|
| $(4,3,3,1)$ | 572 | 98 | 670 | 870 |
| $(3,3,3,2)$ | 198 | 36 | 234 | 554 |

Each [670-row recipe](data/third-4331.json.gz) and [234-row recipe](data/third-3332.json.gz) stores the actual alternating columns and all 52 native colour evaluations at every specified quadruple. The full independent calculation retains the forward order of every trace and enumerates the signed permutations on each tensor column. Its row-by-row comparisons cover $670\cdot22\cdot52+234\cdot12\cdot52=912496$ entries. [Reconstruction](verify_covariants.py) · [Receipts](data/third-independent.json)

## Coupling to the independent third jet

Apply each elementary raising operator to the complete list of alternating flavour columns, including the three labels of the third jet. The joint rational kernel has dimension one for each first-jet type. In the 670-dimensional family the coefficient of $Z_{123}$ is five times the original highest covariant. In the 234-dimensional family the only term uses $Z_{012}$ with coefficient one. These integers are the coefficients of the primitive integral solutions of the raising equations. The [ten-term and one-term solutions](coupling.py) retain the original normalization of every jet and invariant tensor.

Order the first 670 source evaluations on $Z_{123}$ and the last 234 on $Z_{012}$, using the native colour and first-jet assignments of the two stored minors. The 234 rows vanish identically on the first 670 columns. Consequently the common native source determinant is

$$
5^{670}\cdot870\cdot554=794\pmod{1009}.
$$

These 904 cochains form a rational basis. The [rational action evaluator](native_action.py) accepts arbitrary native colour coordinates, applies the complete raising-kernel solution to the selected recipe, and returns its value and its literal $Q_0$ image.

The [exact-action controls](data/third-action-checks.json) compare the defining-representation commutators to the independent adjoint structure constants for every represented recipe family. They also compare the highest coefficients with their native evaluation rows and test rational rescaling of both trace controls.

## Evaluation on the incoming images

For each of the 18 first-jet quadruples used by the joint minor, the map sending the 312 second-jet components to the 208 Jacobi expressions is surjective. At each point the two independent native bracket constructions give the same integer matrix. For every selected third-jet coordinate solve the 208 equations for a rational second-jet assignment, using the recorded 208 pivot columns and setting the other components to zero. Evaluating $Q_0$ on that assignment reproduces the designated source evaluation for every native recipe. All $904\cdot208=188032$ rational coordinate identities hold. The common image determinant is therefore also **794 modulo 1009**. [Rational assignments and exact hashes](data/third-transport.json.gz) · [Reconstruction](transport.py)

The third-jet image contributes 904 independent middle boundaries. Its intersection with the image of the two-second-jet summand must be included when evaluating the full incoming rank.

```sh
python -B inventory.py
python -B coupling.py
python -B check_action.py
python -B transport.py
python -B native_action.py --packet data/third-3332.json.gz --row 0 --seed 20261205
scratch=$(mktemp -d)
for shape in 4331 3332
do
    for kind in graphs traces
    do
        python -B verify_covariants.py --packet "data/third-$shape.json.gz" \
            --kind "$kind" --checkpoint "$scratch/$shape-$kind.json"
    done
done
```
