# SO(11) evidence for the registered timing panel

The three cold runs of [the frozen source](https://github.com/lbotao399-stack/quantum-lifts-results/commit/99bcc05862be86be7ddf4900fce6cd11fdb02434) ran after the [panel registration](https://github.com/lbotao399-stack/quantum-lifts-results/commit/3c6d074f2d83e5ce5179d6584be7b3325a368a69). All returned zero. Each read a clean, authenticated source tree. The same certificate and orbit table were regenerated with identical SHA-256 in all three runs. The timing panel retains per-execution receipts, logs and result files. build.sha256 records the two compiled kernels and all C++ and Python source hashes from this build.

| Run | Process tree CPU in ns | Elapsed ns | Sampled peak RSS in bytes |
|---|---:|---:|---:|
| Q1 | 5816553000 | 6884267889 | 31207424 |
| Q2 | 5503103000 | 6445734347 | 31207424 |
| Q3 | 5379272000 | 6310792559 | 31207424 |

The input-free mathematical solve gives the raw third pairing −17280 and finite correction +25920, hence the complete third differential 8640. Each timed run includes the independent polynomial-identity and contraction checks. There was a further, separate **development** comparison to the original Python Pfaffian code before registration of this solver version. The historical source calculation agreed in all 1841 contributing rows, including zero source coefficients. Its orbit-table SHA-256 was b1819745045424f6855a231c96778b04742d9c82c08df8004e1da7a93e4d6861, identical to the official reruns. This separate comparison is unnecessary to produce or verify the formal answer under the stated theorem and is outside both clocks. Reproduce it from the solver directory after building and obtaining the authenticated source tree.

~~~sh
python3 -B crosscheck.py /tmp/source-release/algorithms/dual_singlets_20261118 evidence/orbits.txt
~~~

Neither these three runs alone nor any single-task speed ratio certifies the cross-group performance gates.
