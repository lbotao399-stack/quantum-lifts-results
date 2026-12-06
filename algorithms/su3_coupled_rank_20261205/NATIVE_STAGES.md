# Original SU(3) correction coefficients at level 30

For the R-007 representative $O_0$, the corrections $y,z$ obey $Q_0y=-Q_1O_0$ and $Q_1y+Q_0z=-Q_2O_0$. The following computations use the original trace basis and evaluation coordinates over the field with 1000033 elements. Both reductions reproduce every archived row and column digest through the first 33 production stages. [Original source, frame and elimination inputs](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118)

| Equations solved jointly | Variables | Rank | Free coefficients | Original evaluations | Native minor modulo 1000033 |
|---|---:|---:|---:|---:|---:|
| All 13 first targets | 28311 | 18003 | 10308 | 34901 | 263720 |
| All first targets and the first 20 second targets | 77639 | 25811 | 51828 | 44953 | 520537 |

The first-order zero-free particular and the complete list of 10308 free indices match the original production files. The 20 second targets add $25811-18003=7808$ independent conditions on the joint variables. [First-stage certificates](data/native-stages/discovered-13.json.gz) · [Joint certificates](data/native-stages/discovered-33.json.gz)

For each target, substitute the earlier pivot equations into consecutive strips of the native evaluations, including the inhomogeneous column. Stream elimination selects independent original evaluation rows and the leftmost independent variable columns. Normalizing the resulting minor gives the new pivot equations. A second calculation uses the archived pivot indices, selects independent evaluations afresh and multiplies the normalized rows back into every original reduced strip. It verifies 1100691768 entries through stage 33. Each output stage has its own digest-checked restart point. Reverse substitution accepts arbitrary values on every free index. [Pivot discovery](stream_elimination.py) · [Reconstruction and substitution](native_stages.py) · [Second calculation](data/native-stages/recovered-33.json.gz)

A separate integer matrix multiplication, accumulated directly by source row, substitutes the zero-free particular, two prescribed homogeneous vectors and the archived solution into the original equations. It checks all 457297427 entries of 195 uneliminated action blocks and gives $4\cdot44953=179812$ zero residuals. [Independent computation](check_native_stages.py) · [All first-order residuals](data/native-stages/direct-13.json) · [Joint residuals](data/native-stages/direct-33.json)

## Reproduction

Use the [pinned calculation checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164) as `production`, an absolute path. Install its independent-prime requirements and ensure `scratch` is an absolute writable directory. From the directory containing this file, run

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python "$production/algorithms/su3_independent_prime_20261118/build_native.py"
python -B first_native.py --repository "$production" --folder "$scratch/native" \
  --targets 0 1 2 3 4 5 6 7 8 9 10 11 12
python -B first_native.py --repository "$production" --folder "$scratch/native" --order 2 \
  --targets 13 18 36 30 17 4 2 35 12 31 28 29 8 9 15 16 3 11 21 25
python -B native_stages.py --repository "$production" --inputs "$scratch/native" \
  --exact "$scratch/exact" --out "$scratch/recovered" --count 33
python -B native_stages.py --repository "$production" --inputs "$scratch/native" \
  --exact "$scratch/exact" --out "$scratch/discovered" --count 33 --discover
python -B check_native_stages.py --repository "$production" --native "$scratch/native" \
  --exact "$scratch/exact" --recovered "$scratch/recovered" --discovered "$scratch/discovered" \
  --count 33 --out "$scratch/direct-33.json"
```

The complete system has 50 original stages. Its full production replay and end-to-end resource measurement remain open.
