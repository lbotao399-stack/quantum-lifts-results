# The first incoming order for orthogonal pure powers

[Orders at scalar collisions](../centralizer_20261222/POWERS.md) · [All-parameter proof](RULE.md) · [Marked determinant and earlier-page exclusions](MARKED.md) · [Prospective registration](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c88b631de52dccebb61c0721303876af8136483a/algorithms/power_rule_20261220/REGISTRATION.md) · [Exact witnesses](tests.json) · [Replays](receipt.txt)

For $SO(N)$ with $N\ge9$ use $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ in the original relative holomorphic complex. For a nonnegative power $p$ the first two tests are
$$
 \begin{array}{c|l}
 p\ge N-2&S^p=0\ \text{classically}\\
 2p\le N&S^p\ \text{survives all formal orders}.
 \end{array}
$$
In the remaining range $c=N-p-2$ and $d=2p-N$ are positive. Put $a=\lceil c/2\rceil$. Construct the finite univariate coefficient lists of [equations (1)–(4)](RULE.md). They depend only on $c$. At the specified $d$ the first order is
$$
 a+\#\{r\in\{a,\ldots,2a-2\}:\deg_t G_r(t,d)=\deg_t F_r(t,d)\}.
$$
Here $F_r,G_r$ are the Gram determinants of the explicit Pfaffian coefficients without and with the pure column. The [finite divisor test](RULE.md) gives every exceptional $d$ at fixed $c$, including any drop of degree at small $d$. The size of the polynomials can grow rapidly with $c$. The rule avoids computing the colour cochains at each rank.

## Native tests

The earlier [odd-only prediction](../orthogonal_descent_20261219/PREDICTIONS.md) failed on the [fourth-order family](../so_d4_20261220/README.md). Its three prospective upper bounds of 15, 17 and 21 do not count as successful first-order tests. The replacement rule, marked coefficients and the three predictions below were [published before evaluation](REGISTRATION.md).

In dotted-first order the source $O_0$ is the sorting primitive of the leading term of [equation (2)](MARKED.md#full-columns-and-the-native-primitive). Its coefficients before every undivided Pfaffian are the `native` entries in [tests.json](tests.json). The order $R$ chain has
$$
 d_R[O_0]=-\tfrac14[S^p]\ne0.
$$

| Group | $p$ | $j$ | Source weight | Length | Predicted | First order | Determinant of the indicated minor |
|---|---:|---:|---|---:|---:|---:|---:|
| $SO(53)$ | 45 | 270 | $(40,40;5,5,5)$ | 94 | 5 | 5 | 1522175697640 |
| $SO(62)$ | 53 | 318 | $(48,48;5,5,5)$ | 110 | 5 | 5 | $-32922578304$ |
| $SO(73)$ | 62 | 372 | $(55,55;7,7,7)$ | 130 | 7 | 7 | $-45244798523030582736$ |

All three predictions hold on the full native relative spaces. The additional [closed ranges](MARKED.md) give order five at $c=6$ for every $d\ge1$, order five at $c=7$ for $d\ge3$, and order seven at $c=9$ for $d\ge3$. Outside those ranges the polynomial rule still applies.

The earlier positive-grade tests use the full relation filtration. Their even ranks are $5,2,13$. The remaining odd directions have multipliers $39$, none, and $56,53$, respectively, on independent ordered columns. The [proof](MARKED.md#exclusion-of-every-earlier-image) keeps every homogeneous correction. The one-second-jet count excludes bare $Q_k$ for $k\ge2$ in these particular chains. The [separate positive second differential](../g2_d2_20261219/README.md) uses a different sector with an essential $Q_2$. The formal orders in both problems use the stated comparison hypotheses. No physical energy or instanton claim is made.

## Reproduction

From this directory with Python 3.13 and assertions enabled run

```sh
python3 -B -S marked.py
python3 -B -S review.py
python3 -B -S check_cores.py
python3 -B -S cores.py 1 3 4 7
python3 -B -S cores.py 2 1 2 3 5
python3 -B -S cores.py 3 1 2 3 8 15 27
python3 -B -S cores.py 4 1 2 3 8 15 27
python3 -B family.py 1 2 3 4
```

The last command additionally uses python-flint. [marked.py](marked.py) reconstructs the 210 matrix entries, native weights and corrections, polynomial determinants, bound by contractions and independent plane multiplicities. It verifies the exact file without overwriting it. The optional `--record` regenerates it. [review.py](review.py) imports no producer modules. It uses repeated series multiplication, exterior products for determinants, cofactors for all 22 native weights, the Leibniz pairing and separate alternant characters. It shares the analytic trace, Ward and plane identities. A development check initially required strictly nonzero forward differences through a degree upper bound. The last two differences at $c=7,9$ vanish by cancellation. The proof and independent calculation require a nonzero constant and a common weak sign, which suffice on all nonnegative integral arguments. Both zero coefficients are retained.

[cores.py](cores.py) takes $c$ followed by one or more values of $d$. It lists all retained cores, omitting only identically vanishing repetitions and unbalanced auxiliary weights. It calculates every coefficient polynomial before specializing. The evaluator uses exact ranks for the equivalent degree test. It can stop one step before $2a-1$ using the [proved upper bound](../orthogonal_descent_20261219/ALL_POWERS.md). For signed traces the bit values 1 and 2 append $L,M$ respectively, and 3 appends $LM$. The cycle expansions move all odd markers to the front and permute them in their labelled order. [check_cores.py](check_cores.py) tests 13,128 adjacent exchanges plus cyclicity and reversal, and compares the first two full determinant projections against the [native pure cuts](../so_d4_20261220/PROOF.md#pure-entries) and [bilinear tests](../so_d4_20261220/PROOF.md#what-the-grade-two-calculation-must-retain).

[family.py](family.py) takes any list of positive deficits. First remove only constant rational dependencies between polynomial rows, an operation valid under every specialization. In the remaining polynomial elimination a pivot $u$ and entry $v$ replace a row by $u$ times that row less $v$ times the pivot row. Divide out a nonzero common polynomial factor if present. These operations are invertible off the roots of the pivots and removed factors. Enumerate their positive integral roots by exact factorization. At each candidate recompute the ranks on the original polynomial row span. This gives the same exceptional set as the divisor test, without computing the full Gram determinants. At $c=3$, 1,054 retained cores give generic full and positive ranks 35 and 35. The only candidate $d=1$ gives the same ranks. At $c=4$, 38 cores give ranks 5 and 5 without a positive exceptional candidate. Thus the respective first orders for $c=1,2,3,4$ are $1,1,3,3$ throughout. Direct enumeration at large deficit is expensive. The three new tests instead certify both inequalities in the rule by the small full-column cancellations and the complete lower bounds.
