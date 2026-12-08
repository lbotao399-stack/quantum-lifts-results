# Exact projections of the level-30 correction equations

Each row below retains every original variable incident on the indicated map. A rational lift of the production evaluations uses the first two diagonal entries of each traceless matrix and sets its third diagonal entry to minus their sum. Reduction modulo 1000033 recovers each complete original matrix and right-hand-side file digest. A native target-basis minor is nonzero in this reduction, so equality at these evaluations detects equality of rational cochains in that profile.

| Order and target | Map | Incident variables | Target dimension | Rational rank | Free variables | Evaluation coordinates |
|---|---|---:|---:|---:|---:|---:|
| First, 1 | $Q_0$ | 840 | 181 | 181 | 659 | 213 |
| Second, 13 | $(Q_1,Q_0)$ | 490 | 73 | 73 | 417 | 108 |
| Second, 31 | $Q_0$ on second corrections | 1454 | 434 | 430 | 1024 | 480 |
| Second, 31 | $(Q_1,Q_0)$ | 7080 | 434 | 430 | 6650 | 480 |

For target 31 the ordered 430-row minor is $950575$ modulo $1000033$. Each of the 1024 complementary rows is an explicit rational combination of its pivot rows. Direct substitution gives $1024\cdot480=491520$ zero entries. The direct source $-Q_2O_0$ has 23055 native trace terms in this profile and all 480 of its evaluations are nonzero. A combination of 424 pivot rows reproduces it exactly. Thus its class in this four-dimensional projected cokernel is zero. This equation fixes the contribution $Q_1y$ to zero for this particular calculation. The coupled equations share $y,z$ with other targets. [Particular coefficients](data/solution-2-31-classical.json) · [Independent substitutions](data/review-2-31-classical.json)

For first target 1 the 659 homogeneous relations give $659\cdot213=140367$ zero entries. For second target 13 the 417 relations give $417\cdot108=45036$ zero entries, including both classical and quantum incident blocks. Complementary free coordinates form an identity matrix in each chart. [First target](data/review-1-1.json) · [Coupled target](data/review-2-13.json)

For the full target-31 equation, the two incident first-correction profiles have dimensions $872$ and $4754$. Their $5626$ quantum images are all rational combinations of the same $430$ classical pivot images. Thus the four projected cokernel directions annihilate $Q_1y$ for every first correction $y$, even before imposing its first-order equation. They also annihilate the direct source. Any prescribed values on these $5626$ first variables and the $1024$ complementary second variables give a unique solution on the classical pivots. Direct substitution of every relation gives $6650\cdot480=3192000$ zero entries. The pivot coefficients of the particular solution agree exactly with those of the classical solve. [Full projected solution](data/solution-2-31.json) · [Independent direct substitution](data/review-2-31.json)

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

For the full target-31 result, use `--order 2 --target 31` in the action and RHS commands. The option `--project-target` applies the highest-weight projector after the equivariant differential and profile selection. Each profile fixes the derivative degree and the number of theta slots on each letter up to permutation of equal species. The dotted and flavour projectors preserve these data. The four classical and two quantum block digests agree with the original source-projected matrices.

The independent check reconstructs the ordered determinant and substitutes every exported rational relation and the particular solution in every original evaluation coordinate. The action and elimination can resume from completed row batches. The [global rank and fibre proof](README.md) applies to the joint system. The registered full numerical solver comparison is open.

## Twelve equations with shared correction coefficients

The [fourteen-target extension](WARD.md) identifies every compatibility condition with a classical Ward equation on two target profiles.

Use first targets 1, 5, 8 and second targets 2, 4, 13, 17, 18, 30, 31, 35, 36 in the original zero-based ordering. Their exact joint rank is **2037**. There are 15311 incident correction variables, of which 2126 enter several targets. Prescribe any rational values on 13274 incident free coordinates. The remaining 2037 coefficients are uniquely determined. The other 62328 native variables do not enter these twelve equations. [Chart](data/shared-targets/chart.json.gz) · [Dimensions](data/shared-targets/result.json)

In each local elimination, write every incident row as a rational combination of pivot rows. A pivot variable appearing only in this target is fixed by its own scalar equation after the shared variables are known. This removes 1629 scalar equations. Streaming the original variable indices through the other 408 equations gives a square with determinant 865681 modulo 1000033. Solve on that square and substitute in the twelve local equations. The independent determinant on the original evaluation rows is 58085 modulo 1000033. Direct substitution checks all 5034487 entries of the local homogeneous relations and all 2501 entries of a single rational solution with 15311 nonzero incident coefficients. [Solver](shared_targets.py) · [Local checks](data/shared-targets/local-review.json) · [Joint substitution](data/shared-targets/native-review.json)

For a second rational solution, prescribe on the incident free coordinates the least nonnegative simultaneous residues from the [three original primes](PRIME_LIFT.md). Recovering the other 2037 coefficients reproduces each archived vector at its own prime. A separate digit-by-digit solve modulo $1000033^3=1000099003267035937$ agrees on all 15311 coordinates. The rational vector has zero residual on all 2501 original evaluations from the 49 incident matrices. [Exact pivot coefficients](data/shared-targets/lifted-pivots.json.gz) · [Three-prime and prime-power checks](data/shared-targets/lift-review.json)

To regenerate the joint chart, run the local action, RHS and elimination commands above for each listed target with `--project-target` on the action. Pass the twelve resulting solution directories in the listed order to `shared_targets.py --charts <directories> --folder <joint-directory> build`. The independent review uses `check_shared_targets.py` with the original package, reference, solution archive, actions, named RHS files and those same twelve directories.

## Necessary support of every rational first correction

The two nonzero first-order target profiles are 9 and 12. On target 9, take the ordinary scalars and their first dotted jets diagonal. On target 12, take the ordinary scalars and first dotted ghosts diagonal. The full first quantum source on these integral assignments has top exterior coefficients $-546245336/3$ and $55044968/3$. Independent native evaluation gives 590916 and 681073 modulo 1000033. A classical split with both daughter species diagonal has zero graded colour bracket. Thus a solution needs a contribution from at least one of first source profiles $6,8,10,11$ and at least one of $14,15$. The two requirements apply before choosing any elimination gauge. [Exact colour assignments and signed trace evaluations](support_witness.py) · [Native receipts](data/first-correction-support.json)
