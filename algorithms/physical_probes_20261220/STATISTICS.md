# Fixed-size spectral test

The [precommitment](REGISTRATION.md) is at [ecc91f1](https://github.com/lbotao399-stack/quantum-lifts-results/tree/ecc91f109f0e77a4035b2ff86fefc9bea57a4837/algorithms/physical_probes_20261220). Both limiting three-point tensors act on the exact physical multiplicity with the [radial form](MARKS.md). The two isolated levels have no gap triples. The sample is the entire 143-dimensional common length sector, with the full flavour degeneracy removed once.

## Symmetries and positivity

Write $G$ for the physical form and $P$ for either limiting three-point form in this sector. Both are real symmetric. Use the pencil $P-\lambda G$, with $G>0$ verified below. For an invertible coordinate change the pencil transforms by congruence, giving the same zeros with multiplicities. Write $A=G^{-1}P$ for one probe and $B$ for the analogous second operator.

[The exact rank test](forms.py) uses the column $v$ with successive entries 1 through 143. For each ordering of the two probes the columns $A^i v$ have rank 143 and the columns $B A^i v-A^i Bv$ have rank 142, $0\le i<143$. The reductions at 1000003 and 1000033 certify the lower bounds. The first commutator column is zero. Any common intertwiner is a polynomial of degree at most 142 in the cyclic operator $A$, since its value on $v$ fixes it on the entire basis. The second test leaves only its constant coefficient. Thus after the stated compact symmetries and $C$, every common linear symmetry is scalar. Complex conjugation preserves both forms, squares to one and exhausts antiunitary symmetries up to a phase by composition. There is no finer common block. This test includes the fortuitous direction.

## Physical residuals

[The solver](spectrum.py) uses Cholesky reduction, a real symmetric eigensystem and simultaneous corrections. For columns $V$, set $D=V^t G V$ and $T=V^t P V$. In the correction step take $\lambda_j=T_{jj}/D_{jj}$ and use the off-diagonal update
$$
\frac{T_{ij}-D_{ij}\lambda_j}{\lambda_j-\lambda_i}
$$
in row $i$, column $j$, with diagonal $1/\sqrt{D_{jj}}$. Only the following **integer test** of the final columns and levels enters the conclusion.

The columns and levels have grid $2^{-192}$. Round each input form down to grid $2^{-352}$. If $L$ is the largest column one-norm of the rounded vectors in physical coordinates, every entry of either transformed matrix incurs an input error at most $2^{-352}L^2$. Add this to the maximum absolute entry in each integer calculation and multiply by 143. This gives upper bounds $e,r$ respectively on
$$
\|D-1\|_2,\qquad \|T-\operatorname{diag}(\lambda_i)\|_2.
$$
Here $\|\cdot\|_2$ is the operator norm. Since $e<1$, $V$ is invertible and $G$ positive definite. The difference between the Rayleigh quotient in the transformed pencil and that in the diagonal pencil is at most
$$
\frac{r+e\max_i|\lambda_i|}{1-e}.
$$
The min-max principle gives that bound for each ordered eigenvalue. [The raw data](data/spectrum.json) give radii $20344385182/2^{192}$ and $5071142522/2^{192}$ in probe order. The least gap exceeds $1/4096$ for each. Each spectrum has 143 distinct levels here and two further distinct levels on the singletons. [The independent test](review_forms.py) uses the full rational inputs in interval arithmetic at 384 bits. It bounds the infinity norm of $V^t(PV-GV\operatorname{diag}(\lambda_i))$ and of $D-1$. For the largest component of an eigenvector the ratio of the first bound to one minus the second encloses the distance to a diagonal entry. Disjoint discs, continued from zero residual, give one eigenvalue per disc. This calculation also passes in a sheared basis with the complete changed metric, with absolute error below $2^{-120}$.

## Matched references

Both [structured](data/structured.jsonl.gz) and [random](data/random.jsonl.gz) data contain 2048 full ordered spectra. Within each row `centre` and `radius` have denominator $2^{60}$. On the structured branch `exact_40` gives the original integer offsets from one, in units $2^{-40}$. Both statistics have denominator $10^{16}$ after outward rounding. [The results](data/references.json) retain every missed classification and both commutant checks.

[reference.py](reference.py) constructs the matrices from the fixed stream. The four orthogonal reflections have denominator 64, hence their exact product has denominator $2^{24}$. The numerical matrix need only propose a basis. The integer test uses the **exact** model against this basis. On the random branch the shifted entries have denominator $2^{20}$. The subtracted shifts are one and 144 respectively.

In [residual.cpp](residual.cpp) the columns have denominator $2^{51}$ and the shifted levels $2^{45}$. The maximum orthogonality entry has denominator $2^{102}$. The random residual has denominator $2^{96}$. For the structured case, transform the columns by the exact transpose of the orthogonal matrix and multiply each entry by the difference of its exact and proposed shifted levels. The denominator is $2^{120}$. The inner products of an exact and proposed column have numerator smaller than $2^{76}$ in absolute value by direct check, and all products fit signed 128-bit integers. Multiplying the entry maxima by 143 bounds the operator norms.

If the defect is $e<1$, the distance from the columns to their orthogonal polar factor is at most $e$ by the singular value bound. For residual norm at most $r$, replacing the computed columns by this factor therefore gives the ordered-level bound $r+2he$, with $h=1,143$ respectively bounding both shifted operator norms and shifted levels. All exact structured levels must be in their intervals. The first two pairs also pass the nonorthogonal coordinate test. The two random integer characteristic polynomials change sign across **each** proposed interval. A change in the number of machine digits used in the proposal need not reproduce the same grid points. The runner checks interval overlap and all decisions.

The first two complete references of each type have connected bipartite eigenbasis overlap graphs. For the structured pair use the exact reflections. For the random pair, divide the column residual bound by the least interval gap. This bounds the component perpendicular to the true eigenvector. Twice that bound plus the orthogonality defect bounds the distance up to sign. For distances $x,y$ a dot product can change by at most $x+y+xy$. The recorded edges exceed this error. A common symmetry of two simple spectra has equal diagonal values along every edge, hence is scalar. Both models are real with conjugation squaring to one. The protected two-state pencil has roots 40 and 112. The separate four-state control with spectrum $0,2,2,3$ and kernel vector $(1,-1,0,0)$ is rejected as a spacing sample.

## Decisions

The registered adjacent statistic is the mean of all 141 smaller-to-larger consecutive gap ratios. For the long-range statistic average the squared normalized difference of consecutive groups of ten gaps, using all 123 starting positions. Neither statistic uses the absolute energy scale. The exact binomial test for an error count $k$ at null probability $1/d$ is
$$
40\sum_{\substack{0\le i\le k\\\rm error\ counts}}\binom{2048}{i}(d-1)^{2048-i}\le d^{2048}.
$$
There are zero structured false positives and 70 random misses. The cutoffs for $d=100,10,20$ are $11,178,83$. Even the stricter joint test passes. Under independent uniform seed draws, the one-sided significance $1/40$ for each of false positives and the stronger miss test gives simultaneous coverage at least $19/20$. Both probes must exceed $12/25$ for joint local evidence. The chance of a joint false positive is at most $1/100$ and the joint power at least $9/10$ under the two respective finite marginal models, by inclusion and the union bound. Neither within-spectrum spacings nor the two probes are assumed independent. This is a calibration of the local classifier. It does not assign these probabilities to the long-range test or to SYM.

For each of the eight comparisons add the target once to each tail count, double the smaller count and divide by 2049, capping at one. Count overlaps against rejection. [The separate computation](review_statistics.py) reconstructs the seed matrices and sums the rational interval endpoints of all 577818 ratios and 504054 long windows, including both targets. No target-reference interval overlap remains. The following are the two-sided rank probabilities for exchangeability with the specified finite models.

| Probe | Statistic | Structured | Random |
|---|---|---:|---:|
| Energy | Adjacent | $2/2049$ | $540/2049$ |
| Internal | Adjacent | $2/2049$ | $1306/2049$ |
| Energy | Long | $148/2049$ | $2/2049$ |
| Internal | Long | $1534/2049$ | $2/2049$ |

The familywise cutoff is $1/160$ per comparison. Each local statistic rejects the structured reference. Each long statistic rejects the random reference. With the registered conjunction, the result is **mixed or inconclusive**. The long statistic can be sensitive to the global density as well as to correlations. No unfolding or further choice of window is made. The test says nothing about strong chaos or finite-coupling gaps.
