# Original SU(3) correction coefficients at level 30

For the R-007 representative $O_0$, the corrections $y,z$ obey $Q_0y=-Q_1O_0$ and $Q_1y+Q_0z=-Q_2O_0$. The following computations use the original trace basis and evaluation coordinates over the field with 1000033 elements. Both reductions reproduce every archived row and column digest on all 50 production stages. [Original source, frame and elimination inputs](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118)

| Equations solved jointly | Variables | Rank | Free coefficients | Original evaluations | Native minor modulo 1000033 |
|---|---:|---:|---:|---:|---:|
| All 13 first targets | 28311 | 18003 | 10308 | 34901 | 263720 |
| All first targets and the first 20 second targets | 77639 | 25811 | 51828 | 44953 | 520537 |
| All first targets and the first 27 second targets | 77639 | 33412 | 44227 | 54626 | 167148 |
| All first targets and the first 31 second targets | 77639 | 39060 | 38579 | 63359 | 172396 |
| All first targets and the first 32 second targets | 77639 | 40549 | 37090 | 67649 | 471941 |
| All first targets and the first 34 second targets | 77639 | 44572 | 33067 | 76313 | 690739 |
| All 13 first and all 37 second targets | 77639 | 50147 | 27492 | 100307 | 926115 |

Second targets 5, 22 and 23 add $3612,1963,0$ independent equations. The last target is fully implied by the preceding stages. Thus the total rank is $44572+3612+1963=50147$. The computed free indices and particular solution match the two original digests. Direct source-row multiplication in all 378 uneliminated matrices reads 1739328032 coefficients and gives $4\cdot100307=401228$ zero residuals. Both elimination methods verify 4889240847 reduced entries. [Full archived pivot computation](data/native-stages/recovered-50.json.gz) · [Independent pivot calculation](data/native-stages/discovered-50.json.gz) · [Original-coordinate check](data/native-stages/direct-50.json)

The successive ranks on second targets 6 and 7 are $135$ and $3888$, giving $40549+135+3888=44572$. Substituting the particular solution, two homogeneous vectors and the archived solution into all 338 original matrices checks 977569907 entries and gives $4\cdot76313=305252$ zero residuals. [Original equations](data/native-stages/direct-47.json) · [Archived pivot choice](data/native-stages/recovered-47.json.gz) · [Independent pivot discovery](data/native-stages/discovered-47.json.gz)

Second target 19 adds 1489 independent equations. Direct substitution checks 311 original matrices with 796046111 entries and gives $4\cdot67649=270596$ zero residuals. Each of the 45 normalized charts agrees entrywise in both reductions. [Original rows](data/native-stages/direct-45.json) · [Requested pivots](data/native-stages/recovered-45.json.gz) · [Pivots discovered from the matrices](data/native-stages/discovered-45.json.gz)

The next four original second targets, in order, add ranks $1977,1864,1384,423$. Both reductions agree through stage 44. Direct substitution into 297 original blocks with 672236711 entries gives 253436 zero affine and homogeneous residuals. [Original-coordinate check](data/native-stages/direct-44.json) · [Recovered chart](data/native-stages/recovered-44.json.gz) · [Independent pivot discovery](data/native-stages/discovered-44.json.gz)

The first-order zero-free particular and the complete list of 10308 free indices match the original production files. The first 27 second targets impose $33412-18003=15409$ additional independent conditions on the joint variables. [First-stage certificates](data/native-stages/discovered-13.json.gz) · [Joint certificates](data/native-stages/discovered-40.json.gz)

For each target, substitute the earlier pivot equations into consecutive strips of the native evaluations, including the inhomogeneous column. Stream elimination selects independent original evaluation rows and the leftmost independent variable columns. Normalizing the resulting minor gives the new pivot equations. A second calculation uses the archived pivot indices, selects independent evaluations afresh and multiplies the normalized rows back into every original reduced strip. It verifies 1622034474 entries through stage 40. Each output stage has its own digest-checked restart point. Reverse substitution accepts arbitrary values on every free index. [Pivot discovery](stream_elimination.py) · [Reconstruction and substitution](native_stages.py) · [Second calculation](data/native-stages/recovered-40.json.gz)

A separate integer matrix multiplication, accumulated directly by source row, substitutes the zero-free particular, two prescribed homogeneous vectors and the archived solution into the original equations. It checks all 551100575 entries of 254 uneliminated action blocks and gives $4\cdot54626=218504$ zero residuals. [Independent computation](check_native_stages.py) · [All first-order residuals](data/native-stages/direct-13.json) · [Joint residuals](data/native-stages/direct-40.json)

## Independent sources and prescribed free coefficients

For any supplied native right-hand side, solve the selected evaluation rows and substitute the result into every omitted row. Each omitted row minus its unique combination of selected rows annihilates the entire map. A nonzero pairing with the right-hand side certifies inconsistency. Its coefficient on that omitted row is one and its coefficients on all other omitted rows vanish. These covectors are independent and span the dual of the evaluation cokernel. When all pairings vanish, backward substitution gives the unique solution at the prescribed values of the free coefficients. [Affine solver](source_response.py) · [Original evaluation covectors](source_separators.py)

At stage 13 one such covector pairs with the separate first sources on targets 9 and 12 to give 775425 and 224608 modulo 1000033. Their sum vanishes. At stage 37 the same computation recovers the full 77639 coordinates of an independently prescribed solution. Direct multiplication into all 222 original action blocks verifies 195168 solution entries and 155278 zero evaluations on variables for two exported covectors. [Stage 13](data/native-stages/source-response-13.json) · [Stage 37](data/native-stages/source-response-37.json) · [Dual coefficients](data/native-stages/source-separators-37.json.gz)

Across all 50 stages the evaluation cokernel has dimension $100307-50147=50160$. Three dual covectors on original evaluation rows 27074, 56603 and 91712 annihilate all $3\cdot77639=232917$ coefficient columns tested with multiplicity. Their evaluations on the three native sources are

$$
\begin{pmatrix}
775425&224608&0\\
15362&147139&837532\\
906518&807597&285951
\end{pmatrix}
\pmod{1000033}.
$$

Every row sums to zero. The first two rows and first two columns have determinant $179826$ modulo $1000033$. The original solution realizes the equal-amplitude source, so the three amplitudes extend precisely on the line they span together, with 27492 free corrections. An independently prescribed vector was recovered in all 77639 coordinates. [Full dual covectors](data/native-stages/source-separators-50.json.gz) · [Direct original tests](data/native-stages/source-response-50.json)

The two source constructions start from the same 6139-term rational trace operator. The integer native kernel and the trace-splitting implementation separately reproduce all 213104 first-order and 23055 second-order terms, including signs and denominators. [Reconstruction](quantum_source_replay.py) · [Native coefficients](data/source-transfer/native-source.json) · [Trace coefficients](data/source-transfer/trace-source.json)

## Evaluating the original trace polynomials

A second implementation constructs the classical or quantum variation of each input trace, selects its target profile and applies the pinned highest-weight projector. The classical differential commutes with that projector. Both operations preserve the decomposition by profile after selecting the indicated classical letter replacement.

Rotate each trace and permute whole traces with their Grassmann signs. For a fixed list of trace lengths, group the resulting polynomial by its first letter. Continue recursively on the remaining letters. Two equal suffix polynomials up to a nonzero field coefficient share one evaluation. At the last letter of a trace, multiply the letter by the scalar already evaluated to its right. At the first letter take the trace of the matrix product. Thus every intermediate operation follows the original order of the colour matrices. Eight original evaluation points are processed together, with their original exterior basis. [Evaluator](trace_circuit.cpp) · [Source construction](circuit_rows.py)

For the native prime $p=1000033$, the absolute value of a balanced residue is at most $500016$. An exterior matrix multiplication uses at most $9\cdot8$ signed products per component. A linear combination branches on at most 255 distinct encoded letters. Both integer accumulations have magnitude at most $255\cdot500016^2<2^{46}$. Binary64 represents every such integer exactly. For these bounds the error in multiplying by the rounded reciprocal of $p$ is less than $2^{-24}$, while the distance of an integer divided by odd $p$ from a half-integer is at least $1/(2p)>2^{-24}$. Nearest-integer reduction therefore gives the exact balanced residue.

The two controls and the complete quantum matrices from source 11 to target 7 and source 14 to target 19 give

$$
30\cdot108+140\cdot108+4754\cdot4332+2965\cdot4290=33332538.
$$

Reassembling each original matrix as one ordinary NPY file reproduces all four production SHA-256 digests. The two large calculations used 126468096 and 139624448 bytes of peak process RSS, respectively. Their measured user plus system times were 230.85 and 320.94 seconds. These measurements cover the two individual source blocks. [Independent reassembly and counts](data/native-stages/circuit-four.json) · [Checker](check_circuit.py)

The circuit also reconstructs every classical and quantum input on second targets 5 and 22. Reassembling the eleven matrices on target 5 gives 190324890 entries, of which 186389849 are nonzero. On target 22, thirteen matrices give 280939425 entries, of which 280763097 are nonzero. All 24 full-matrix digests agree with the original release. Evaluating the two targets took $2722.25+39.92=2762.17$ and $3887.70+43.09=3930.79$ CPU seconds. Their peak process RSS values were 201736192 and 208814080 bytes. The independent reassembly of both targets took $0.93+1.03=1.96$ CPU seconds. [Every incidence and digest](data/native-stages/circuit-two-targets.json)

With the library built below and a fresh circuit directory, the two full targets reproduce with these commands.

~~~sh
for target in 5 22
do
  python -B circuit_rows.py --repository "$production" --folder "$scratch/all-circuits" \
    --library "$scratch/trace_circuit.so" --target "$target"
done
python -B check_circuit.py --repository "$production" --folder "$scratch/all-circuits" \
  --target 5 22 --scratch "$scratch" --out "$scratch/two-targets.json"
~~~

From this directory, with the native calculation checkout in <code>production</code> and an existing work directory in <code>scratch</code>, reproduce the four matrices as follows.

~~~sh
c++ -std=c++17 -O3 -ffp-contract=fast -shared -fPIC trace_circuit.cpp -o "$scratch/trace_circuit.so"
while read -r target kind source
do
  python -B circuit_rows.py --repository "$production" --folder "$scratch/circuits" \
    --library "$scratch/trace_circuit.so" --target "$target" --matrix "$kind" "$source"
done <<'MATRICES'
18 second_Q0 8
18 second_Q1 1
7 second_Q1 11
19 second_Q1 14
MATRICES
python -B check_circuit.py --repository "$production" --folder "$scratch/circuits" --scratch "$scratch" \
  --matrix 18 second_Q0 8 --matrix 18 second_Q1 1 --matrix 7 second_Q1 11 --matrix 19 second_Q1 14 \
  --out "$scratch/circuit-four.json"
~~~

## Reproduction

Use the [pinned calculation checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164) as `production`, an absolute path. Install its independent-prime requirements and ensure `scratch` is an absolute writable directory. From the directory containing this file, run

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python "$production/algorithms/su3_independent_prime_20261118/build_native.py"
python -B first_native.py --repository "$production" --folder "$scratch/native" \
  --targets 0 1 2 3 4 5 6 7 8 9 10 11 12
python -B first_native.py --repository "$production" --folder "$scratch/native" --order 2 \
  --targets 13 18 36 30 17 4 2 35 12 31 28 29 8 9 15 16 3 11 21 25 0 1 26 32 20 33 34 24 10 14 27 19 6 7 5 22 23
python -B native_stages.py --repository "$production" --inputs "$scratch/native" \
  --exact "$scratch/exact" --out "$scratch/recovered" --count 50
python -B native_stages.py --repository "$production" --inputs "$scratch/native" \
  --exact "$scratch/exact" --out "$scratch/discovered" --count 50 --discover
python -B check_native_stages.py --repository "$production" --native "$scratch/native" \
  --exact "$scratch/exact" --recovered "$scratch/recovered" --discovered "$scratch/discovered" \
  --count 50 --out "$scratch/direct-50.json"
```

The measured construction starts from the original basis recipes. It compiles the kernels, rebuilds the two source variations and their nonzero right-hand sides, and constructs all 378 incident maps. The 123 timed invocations include the circuit construction, restarts, both eliminations, the original affine tests and the dual tests. Their CPU times sum to 122733.06 seconds. The largest individual process used 7782006784 bytes of resident memory. The full count includes the repeated prefix work and the failed measured calls. It makes no timing comparison with another solver. [Original timing transcripts and full matrix inventory](data/native-stages/full-costs.json.gz)

~~~sh
python -B native_costs.py --repository "$production" --packet data/native-stages/full-costs.json.gz
~~~
