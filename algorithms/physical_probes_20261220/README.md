# A mixed spacing result for the first eligible SU(3) block

In undeformed four-dimensional $\mathcal N=4$ SYM take $E=11$, highest left spin $2$, dotted spin zero, $(R_1,R_2,R_3)=(3,2,2)$, flavour triplet, $C=-1$. The complete physical block contains 435 states. In the fixed-rank weak limit its 145 multiplicities give two isolated levels and **143 distinct levels** in one common symmetry sector for each of the two registered probes. The latter sector has one class outside the stable image and includes all mixed entries.

The observables are integrated three-point functions. The first weights energy by squared left angular weight on each elementary field, the second weights internal charge by its fourth angular moment. The exact BPS Hamiltonian gives no spacing sample. [The registration](REGISTRATION.md) preceded both measurements and the matched validation. The conclusion uses the [discrete weak-cusp assumptions and survival proof](PHYSICAL.md#survival-in-this-order-of-limits). Physical cohomology is taken at nonzero coupling before the limiting correlators. There is no inference at fixed nonzero coupling from numerical precision.

For the ordered levels $\lambda_i$, the local statistic averages the smaller divided by the larger of successive gaps. The long statistic averages the squared contrast between two successive ten-gap intervals divided by the squared total length of the two intervals. The following integer enclosures have common denominator $10^{16}$.

| Probe | 141 adjacent ratios | 123 long windows |
|---|---:|---:|
| Energy | $[5590992762848290,5590992762848292]$ | $[256196256291016,256196256291018]$ |
| Internal | $[5419393853809383,5419393853809385]$ | $[507045251096303,507045251096305]$ |

Both local means exceed $12/25$. Both local comparisons reject the structured reference and both long comparisons reject the random reference, each at two-sided rank probability $2/2049$ against a cutoff of $1/160$. The [complete eight tests](STATISTICS.md#decisions) give **mixed or inconclusive** under the registered rule. The control errors were 0 of 2048 structured and 70 of 2048 random, passing even the stronger joint calibration.

## Exact data and checks

* [Physical dictionary and survival](PHYSICAL.md) and [the full charge census](data/branch.json) give all five allowed lengths and the three nonempty spaces.
* [The two direct insertions](MARKS.md) give [all rational matrices](data/forms.json.gz). The keys `metric`, `energy` and `internal` are the covariant forms. Read the length keys 5, 7 and 9 as a direct sum in the weak limit. Repeat it three times on the ordered flavour weights. All other entries vanish by the stated symmetries or by the limiting Wick contraction. `origins` gives the offsets in the harmonic frame. The replay writes each exact frame to `<diagram>.kernel`, with row count, column count and common denominator on the first line, followed by all numerator rows.
* [Eigenvalue intervals and decisions](data/spectrum.json), [energy vectors](data/energy.vectors.gz), [internal vectors](data/internal.vectors.gz). Divide the stored columns and level integers by $2^{192}$. The singleton levels are separate rational strings. The physical interval radii are below $2^{-150}$ by the integer calculation and below $2^{-120}$ by a second check including a basis change.
* [Control outcomes](data/references.json), [structured spectra](data/structured.jsonl.gz), [random spectra](data/random.jsonl.gz), [numerical and statistical proof](STATISTICS.md).
* [Cold receipt](receipt.txt). The independent signed-word construction acts on all 13860 components in the main sector. Reversing the marked contraction reproduces every rational matrix. Direct Kronecker products, an interval pencil check and separate exact statistics verify all eight decisions. The underlying colour convention and charge census are shared.

Use a full checkout with [the registration commit](https://github.com/lbotao399-stack/quantum-lifts-results/commit/ecc91f109f0e77a4035b2ff86fefc9bea57a4837) available. Use Python 3.13 with NumPy 2.3.2 and python-flint 0.9.0, assertions enabled, C++20, GMP with its C++ bindings and Accelerate or OpenBLAS. Set `GMP_PREFIX` or `CXX` for nondefault installations. Run from this directory with a fresh destination.

```sh
python3 -B -u run.py /tmp/su3-physical-probes
python3 -B review_statistics.py data
python3 -B review_forms.py data /tmp/su3-physical-probes
```

The first command includes the two separate reviews. The destination is disposable after checking. This calculation addresses [L-G03](../../research-roadmap/unified/MILESTONES.md#l-g03) and [L-G04](../../research-roadmap/unified/MILESTONES.md#l-g04). It supplies no rank-scaling or black-hole claim.
