# A replacement first-order rule and three new tests

20 December 2026, Asia/Shanghai. The [original rule](../orthogonal_descent_20261219/PREDICTIONS.md) predicted five for $SO(17)$, $p=10$. The [actual order is four](../so_d4_20261220/PROOF.md). Its three reserved tests retain the status of [upper bounds only](../orthogonal_descent_20261219/power_bounds.json). They will not be counted for this replacement rule. The gate remains L-D09 with its original full domain, including all exceptional values.

Use $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ at $N\ge9$. At $p\ge N-2$ the power is already zero classically. At $2p\le N$ it survives by Cartan restriction. For the remaining powers use $c=N-p-2$, $d=2p-N$, both positive. The [proved upper order](../orthogonal_descent_20261219/ALL_POWERS.md) is $2\lceil c/2\rceil-1$.

For each fixed $c$ the proposed exact rule uses only a finite list of univariate integer polynomials in $d$. At each grade $r$ from $\lceil c/2\rceil$ through the upper order, strip out the unmarked mixed paths of the full determinant identities. Keep at most $2r-c+3$ pairs of gauginos in the remaining coefficients and retain the $3r$ scalar slots. Use the stable native adjacent cut sums with the symmetric-average section. The omitted paths return by a binomial power of the mixed resolvent. After row factorials and extracting the homogeneous $S$ powers this gives polynomial entries. Keep the earlier rows in every successive test. Compare the degrees in $t$ of the Gram determinants $\det(1+t A A^{\mathsf T})$ of these coefficients before and after appending the pure column. The first strict increase on appending the column predicts the first incoming order. The largest nonzero polynomial coefficients give the generic order at fixed $c$. Their positive integral roots and the lower coefficients resolve exceptional powers. The proof must give the finite sums and both directions of completeness for every $c,d$. A repeated solution of the finite-rank cochain problem at individual ranks would not prove this rule.

For explicit witnesses, the one-axis mixed variation of the fourth-order calculation suggests a second reduction. At grade $r$ with $w$ marked paths use the coefficients of
$$
 (1+2x)^{2r-c-w}(1+x)^{c+d-1-r-w}
 \big(b-x-2x^2/3\big)^w
$$
in $x^{r-s}b^i$ at even remaining grade $s$ and $0\le 2i\le s$. This uses an even shifted logarithmic variation $b$ in the paired spectral variable. It can give constructive bounds. Earlier inputs have to be excluded in the **full** relation space. Establish the representation of the marked rows before using this calculation.

| New group | Power | $c$ | $d$ | Predicted first order | Predicted earlier incoming maps |
|---|---:|---:|---:|---:|---|
| $SO(53)$ | 45 | 6 | 37 | 5 | zero through four |
| $SO(62)$ | 53 | 7 | 44 | 5 | zero through four |
| $SO(73)$ | 62 | 9 | 51 | 7 | zero through six |

Development used the known low-rank and named examples, reciprocal binomial matrices with $c,d\le24$, the family $c=5$, small-defect relation counts, axial exploratory coefficients and the proposed marked array for $1\le c\le18$, $1\le d\le11$. No entries or witnesses at these three specific pairs have been computed here. The root inventory, public research discussion, unified evidence, history and paths on [the current branch](https://github.com/lbotao399-stack/quantum-lifts-results/tree/dc97f9d) showed no previous decision at any of the three pairs. Keep failures and require independent verification with the native determinant factors, the complete lower freedom and the original comparison hypotheses.
