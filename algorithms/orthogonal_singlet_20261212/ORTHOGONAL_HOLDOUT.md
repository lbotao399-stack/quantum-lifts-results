# Prospective test of the orthogonal first-hit rule

Base [2cef463](https://github.com/lbotao399-stack/quantum-lifts-results/commit/2cef4637681ce963df7de83ac45ecc777122a351). This test uses L-D09 of the unchanged unified score. The three tests below have not been used in deriving the rule. No result of a benchmark discovery or timing trial is requested here.

For $d=N-p$, $h=\lfloor(d-1)/2\rfloor$, the rule is protection at $p\le d$ and a first hit between $h$ and $2h-1$ otherwise. For the latter use, at each fixed $d$, the grade-zero pivot criterion on the finite polynomial matrix of Pfaffian coefficients through $2h-1$ in the ordered singlet coordinates. This is the stabilized rule with the finite small-power branch split off when there are insufficient double paths. All exceptional powers are determined by the integer roots of the maximal-minor polynomials and the lower minors there. The determinant proof of the upper bound uses the change of variable $y=z/(1+2z)$ in the six-marker transfer. The actual lower decision uses all finite relations.

Test the following additional predictions in the full undeformed relative complex, without previously computed cochains, ranks or answer files for these three pairs. Use $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ and include every Taylor component within the singlet. Independent verification is to reconstruct the earlier obstruction quotient and the native chain coefficient, including the homogeneous freedoms.

| Test | Group | Target | Predicted first order |
|---|---|---|---:|
| O1 | SO(38) | $S^{31}$ | 5 |
| O2 | SO(41) | $S^{33}$ | 5 |
| O3 | SO(37) | $S^{28}$ | 7 |

For even $N$ the full orthogonal invariant channel suffices since odd reflection cannot reach the target. Use local computation and exact arithmetic. No numerical resource threshold is specified in L-D09. Keep a failed prediction visible. The power and rank parameters, and hence the tasks, are fixed by this registration.
