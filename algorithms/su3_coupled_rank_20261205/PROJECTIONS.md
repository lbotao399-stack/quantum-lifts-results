# Exact projections of the level-30 correction equations

Each row below retains every original variable incident on the indicated map. A rational lift of the production evaluations uses the first two diagonal entries of each traceless matrix and sets its third diagonal entry to minus their sum. Reduction modulo 1000033 recovers each complete original matrix and right-hand-side file digest. A native target-basis minor is nonzero in this reduction, so equality at these evaluations detects equality of rational cochains in that profile.

| Order and target | Map | Incident variables | Target dimension | Rational rank | Free variables | Evaluation coordinates |
|---|---|---:|---:|---:|---:|---:|
| First, 1 | $Q_0$ | 840 | 181 | 181 | 659 | 213 |
| Second, 13 | $(Q_1,Q_0)$ | 490 | 73 | 73 | 417 | 108 |
| Second, 31 | $Q_0$ on second corrections | 1454 | 434 | 430 | 1024 | 480 |

For target 31 the ordered 430-row minor is $950575$ modulo $1000033$. Each of the 1024 complementary rows is an explicit rational combination of its pivot rows. Direct substitution gives $1024\cdot480=491520$ zero entries. The direct source $-Q_2O_0$ has 23055 native trace terms in this profile and all 480 of its evaluations are nonzero. A combination of 424 pivot rows reproduces it exactly. Thus its class in this four-dimensional projected cokernel is zero. This equation fixes the contribution $Q_1y$ to zero for this particular calculation. The coupled equations share $y,z$ with other targets. [Particular coefficients](data/solution-2-31-classical.json) · [Independent substitutions](data/review-2-31-classical.json)

For first target 1 the 659 homogeneous relations give $659\cdot213=140367$ zero entries. For second target 13 the 417 relations give $417\cdot108=45036$ zero entries, including both classical and quantum incident blocks. Complementary free coordinates form an identity matrix in each chart. [First target](data/review-1-1.json) · [Coupled target](data/review-2-13.json)

## Reproduction

Use the calculation checkout at commit `c778cd7c3ceb72ad8082d791b2aee5f0df082164`, Python 3.13, NumPy, SciPy, python-flint and C++17. The immutable package contains the seed lists, profile inventory, quantum source and native C++ kernels. [Calculation checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118)

From the current solver directory, set `baseline` to that checkout and `scratch` to a writable working directory. The example reconstructs both incident maps for second target 13. For first target 1 use `--order 1 --target 1`. For the classical part of second target 31 use `--order 2 --target 31`, pass `--kind second_Q0` to the action and `--classical-only` to elimination.

```sh
package="$baseline/algorithms/su3_independent_prime_20261118"
reference="$baseline/data/N4_SU3_j30_independent_residuals_20261118.json"
python "$package/build_native.py"
python -B action.py --package "$package" --reference "$reference" --order 2 --target 13 --folder "$scratch/actions"
python -B rhs.py --package "$package" --reference "$reference" --order 2 --target 13 --write "$scratch/rhs.json.gz"
python -B eliminate.py --package "$package" --reference "$reference" --folder "$scratch/actions" --rhs "$scratch/rhs.json.gz" --out "$scratch/solutions"
python -B check_projection.py --package "$package" --reference "$reference" --inputs "$scratch/actions" --rhs "$scratch/rhs.json.gz" --solutions "$scratch/solutions"
```

The independent check reconstructs the ordered determinant and substitutes every exported rational relation and the particular solution in every original evaluation coordinate. The action and elimination can resume from completed row batches. The [global rank and fibre proof](README.md) applies to the joint system. The registered full numerical solver comparison is open.
