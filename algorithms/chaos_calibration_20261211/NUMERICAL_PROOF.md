# Complete spectral error bounds

The actual reference inputs are symmetric matrices of exactly represented
dyadic rational numbers. They are not the unknown real numbers that an
unrecorded random-number library intended to generate. Each input's integer
array, scale, deterministic generator, seed and hash are retained.

Let the returned real eigenvector matrix be `V` and the diagonal returned
eigenvalues be `Lambda`. Every stored binary64 number is treated as its
exact dyadic value in the proof. The following bounds concern all columns,
not a sample of eigenpairs.

## 1. Rounded matrix operations

The floating arithmetic model is IEEE binary64 with round-to-nearest,
unit roundoff `u=2^-53`, and no overflow. The code checks finiteness and
bounds on input magnitudes. The harmless additive one in the entrywise
bounds also dominates the total subnormal absolute rounding error.

A length-n dot product and the subsequent multiply/subtract require at
most `n+3` rounding factors. In the present range

\[
\gamma_{n+3}=\frac{(n+3)u}{1-(n+3)u}\le2(n+3)u.
\]

Fused multiply-add only reduces this upper bound. No particular summation
order is assumed. The positive row sums and positive sums of squared
column entries are bounded above by their computed values multiplied by
`1+4(n+3)u`, with outward rounding. This follows from
`1/(1-gamma) <= 1+2 gamma` for `gamma<=1/2`.

To improve the bound without changing the actual spectrum, the residual
calculation subtracts the same exactly represented integer from A and
Lambda. Exact rational checks verify every changed diagonal and every
changed eigenvalue. The operation is used only inside the error estimate;
the recorded spectrum and observable normalization remain unchanged.

Write `R` for the certified largest absolute row sum of that centered A,
`C` for the certified largest squared column norm of V, `v` for the
largest absolute entry of V, and `l` for the largest absolute centered
eigenvalue. Cauchy--Schwarz gives

\[
\sum_k|V_{ki}V_{kj}|\le C.
\]

The full entrywise roundoff bounds are therefore

\[
\begin{aligned}
|\text{roundoff in }AV-V\Lambda|
 &\le 2(n+3)u\,(Rv+lv+1),\\
|\text{roundoff in }V^TV-I|
 &\le 2(n+3)u\,(C+1).
\end{aligned}
\]

The program evaluates these expressions with `nextafter` outward rounding.
It adds the observed largest residual/defect entry and multiplies by n.
For any n-by-n matrix, its spectral norm is at most its Frobenius norm,
which is at most n times its largest absolute entry. Denote the resulting
two rigorous upper bounds by `e` and `delta`:

\[
\|AV-V\Lambda\|_2\le e,\qquad
\|V^TV-I\|_2\le\delta<1.
\]

## 2. A complete orthogonal eigenvalue certificate

In the proof only, take the polar orthogonal factor
`U=V(V^TV)^(-1/2)`. No such operation on physical states is part of the
physical diagnostic; this is a standard numerical matrix-error argument.
The singular values of V lie between `sqrt(1-delta)` and
`sqrt(1+delta)`, and hence

\[
\|V-U\|_2
\le\frac{\delta}{1+\sqrt{1-\delta}}\le\delta.
\]

As A is real symmetric, `||A||_2<=R`. Consequently

\[
\begin{aligned}
\|AU-U\Lambda\|_2
&\le\|AV-V\Lambda\|_2
  +\|A\|_2\|U-V\|_2+\|U-V\|_2\|\Lambda\|_2\\
&\le e+(R+l)\delta.
\end{aligned}
\]

Both `U^T A U` and Lambda are symmetric. The ordered-eigenvalue perturbation
inequality therefore puts every exact ordered eigenvalue in the interval
centered at its returned value with radius `e+(R+l)delta`. There are n
orthogonal columns and n intervals: this proves inclusion and completeness,
not merely existence of an eigenvalue near each approximate eigenpair.
All interval endpoints are rounded outward. Every interval must be disjoint
from the next one before a statistical reference is accepted.

The separate exact null control intentionally has a zero and a repeated
eigenvalue. It is checked with the same bound and its explicit exact kernel
vector. It is correctly rejected as a simple-spectrum spacing sample.

## 3. Ratios and decisions

For each positive consecutive gap, subtract the appropriate opposite
eigenvalue interval endpoints to obtain an outward gap interval. For two
successive gaps with intervals `[a,b]` and `[c,d]`, a valid ratio enclosure is

\[
\frac{\min(a,c)}{\max(b,d)}
\le\frac{\min(\text{gap}_1,\text{gap}_2)}
          {\max(\text{gap}_1,\text{gap}_2)}
\le\min\left(1,\frac{\min(b,d)}{\max(a,c)}\right).
\]

Every division, sum and final mean is rounded outward. The entire mean
interval must lie on one side of the exact threshold `12/25`; a threshold
intersection is counted as a classification error. The interval width must
be less than `1/1000000`. The independent script repeats every step as exact
rational inequalities and checks all denominators and all classifications.

## 4. The structured input's exact interpretation

Each Householder factor is `I-vv^T/64` with 128 signs in v. Its square is
exactly the identity. Four such factors and their product have dyadic
denominators at most `2^24`. At every product stage the exact intermediate
sums require fewer than 53 significant bits; that product is represented
exactly in binary64. The following product with the 40-bit dyadic levels
is then rounded to the declared input grid.

Its entrywise multiplication bound is
`4(n+3)u*(n*max(abs(Q))^2*max(levels)+1)`. Adding `2^-41` bounds the final
grid rounding. Multiplying by n gives an operator-norm bound on the
difference between the actual symmetric dyadic input and the ideal
orthogonal conjugation. The program checks all original ideal levels
against the computed intervals enlarged by this proved input displacement.
The statistical decision nevertheless always uses the **actual dyadic
matrix**, not the ideal levels.

## 5. Exact fixed-sample inference at the frozen scope thresholds

There are 1024 independent matrices of each reference type under the stated
uniform-seed model. Each entire spectrum gives one Bernoulli classification.
False positives and misses have distinct null error probabilities: `1/100`
and `1/10`, respectively. In either case the binomial lower tail is monotone
decreasing in the unknown error probability. Consequently a tail at the null
boundary at most `1/40` rejects the entire null above that boundary at
one-sided significance `1/40`.

For k false positives, the tail and exact integer test are

\[
\frac{\sum_{j=0}^{k}\binom{1024}{j}99^{1024-j}}{100^{1024}},
\qquad
40\sum_{j=0}^{k}\binom{1024}{j}99^{1024-j}\le100^{1024}.
\]

For k missed random references, they are

\[
\frac{\sum_{j=0}^{k}\binom{1024}{j}9^{1024-j}}{10^{1024}},
\qquad
40\sum_{j=0}^{k}\binom{1024}{j}9^{1024-j}\le10^{1024}.
\]

Exact integer arithmetic verifies the two acceptance boundaries:

\[
40\sum_{j=0}^{4}\binom{1024}{j}99^{1024-j}
\le100^{1024}
<40\sum_{j=0}^{5}\binom{1024}{j}99^{1024-j},
\]

\[
40\sum_{j=0}^{83}\binom{1024}{j}9^{1024-j}
\le10^{1024}
<40\sum_{j=0}^{84}\binom{1024}{j}9^{1024-j}.
\]

Every term in each tail is positive, so the limits are exactly four false
positives and 83 misses. Both tests must pass. A union bound gives simultaneous
confidence coverage at least `1-1/40-1/40=19/20`. There is no optional stopping,
post-outcome parameter selection, selected seed, or substitution of 126
within-matrix gap ratios for 126 independent trials.

Threshold `12/25` and the 1024-trial sample size were chosen before any new
reference matrix was generated. The December 4 sample is explicitly historical
development data, not part of this validation. Its failed one-percent inference
is preserved. These probability conclusions concern only the prospectively
specified finite seed ensembles under the independent-uniform-seed model;
they assert no probability law for a physical target.

## 6. Certified symmetry resolution of each reference family

Take the registered first two matrices. The first has a complete simple
spectrum. Its eigenvector columns have length error at most `delta`; after
normalizing a column, its residual is at most twice the certified column
residual because `delta<1/2`. The latter residual is bounded by
`ceil(sqrt(n))` times the full entrywise residual bound.

Let `s` be the smallest lower bound between neighboring eigenvalue
intervals of that first matrix. Every other exact eigenvalue lies at least
that far from the approximate eigenvalue of the chosen column. Expanding
the normalized residual in the exact orthonormal eigenbasis bounds the
sine of the angle by `2*column_residual/s`. After choosing the irrelevant
real sign, the Euclidean distance between the returned column and its exact
eigenvector is consequently at most

\[
d=\delta+4\,\text{column_residual}/s.
\]

For the second matrix, subtract an exact scalar multiple of the identity;
this changes neither the off-diagonal couplings in the true first eigenbasis
nor the commutant. If its row-sum norm bound is R, replacing the two exact
unit eigenvectors by the approximate columns changes any coupling by at
most `R*d*(2+delta)`. The two additional floating matrix products have
entry error at most

\[
2(2n+3)u\left(n^2\max|V|^2\max|B|+1\right).
\]

All these bounds are rounded outward. An edge is retained only when the
absolute computed entry strictly exceeds their sum; the positive remaining
margin is saved. A spanning tree on all 128 eigenvalue labels is required.

A unitary commuting with the first simple-spectrum matrix is diagonal in
that exact eigenbasis. Commutation with the second equates its diagonal
phases along every certified edge, and the spanning tree makes all phases
equal. Thus the common unitary commutant is exactly scalar. Any common
antiunitary is a unitary times the real conjugation, so the same calculation
fixes the antiunitary class to square +1. These two realized matrices belong
to the finite registered seed ensemble, so their scalar common commutant
also excludes a fixed nontrivial block symmetry of the entire ensemble.
This is not a theorem about symmetries of the one-sixteenth-BPS target.
