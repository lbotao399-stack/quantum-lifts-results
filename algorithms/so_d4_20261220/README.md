# A nonzero fourth differential in undeformed four-dimensional $\mathcal N=4$ SYM

In the relative holomorphic jet complex of $SO(17)$ at $j=60$, put $S=\operatorname{Tr}_{17}(\lambda_+\lambda_-)$. With the native determinant derivative and primitive below,
$$
\boxed{d_4[O_0]=[Q_1O_3]=-14400[S^{10}]\ne0.}
$$
The first incoming order for this power is **four**. The [prospective odd-order rule](../orthogonal_descent_20261219/PREDICTIONS.md) predicted five here and is false. This is also a family. For defining dimension $N\ge17$, power $p=N-7$ and $d=2p-N=N-14$,
$$
d_4[O_0]=-\frac{2^{d-3}\,4!\,5!\,6!}{24(d+3)(d-3)!}[S^p]\ne0 .
$$

* [Proof and full determinant calculation](PROOF.md) including both lower-image directions and their independent leading coefficients.
* [Native calculation](native.py) and [shear and determinant calculation](verify.py) with [input hashes and replay](receipt.txt).
* [Original prospective scope](https://github.com/lbotao399-stack/quantum-lifts-results/blob/b0ab5c136704f8279777dfff9eb470f7069bcaa2/algorithms/orthogonal_descent_20261219/REGISTRATION.md) explicitly includes the fourth map. The [specific SO(17) test](https://github.com/lbotao399-stack/quantum-lifts-results/blob/d6919140920ae3cc386b6fc51d8777b9d0666dd0/algorithms/orthogonal_descent_20261219/EVEN_TEST.md) registered this source before the intermediate pairing. The candidate second obstruction is removable. The positive fourth map was absent from the [frozen public baseline](https://github.com/lbotao399-stack/quantum-lifts-results/tree/1ab48ec1e5bd34b0bbb972916d674199e4464318).

## The chain

At $SO(17)$ the five weights are in dotted-first order. The lengths count native jets, with a divided jet of any Taylor degree counted once.

| Term | Weight | Length |
|---|---|---:|
| $O_0$ | $(6,6;4,4,4)$ | 23 |
| $O_1$ | $(7,7;3,3,3)$ | 22 |
| $O_2$ | $(8,8;2,2,2)$ | 21 |
| $O_3$ | $(9,9;1,1,1)$ | 20 |
| $Q_1O_3$ | $(10,10;0,0,0)$ | 20 |

Use the [native Pfaffian](PROOF.md#finite-relations). $W_4$ uses three insertions of the skew path $(U_H LM-MLU_H)/2$, where $L=\lambda_+$ and $M=\lambda_-$. $R_3(p)$ uses the undeformed pencil. Write $h$ for the [sorting primitive](PROOF.md#corrections-and-the-page-quotient), applied before finite specialization. In this formula $S$ in stable traces has the original defining trace.
$$
\begin{aligned}
 O_0&=h(W_4),\\
 O_1&=h\big(5(R_3(10)-S R_3(9))-Q_1O_0\big),\\
 O_2&=h(-Q_1 O_1),\\
 O_3&=h(-Q_1 O_2).
\end{aligned}
$$
Each formula is a finite sum of native trace polynomials. At finite colour the first right-hand side under $Q_0$ vanishes. The next three are exactly $-Q_1O_0,-Q_1O_1,-Q_1O_2$. The target equation holds modulo $Q_0$. The proof takes the quotient by **every** homogeneous correction.

The four steps here all use the pair kernel. In contrast, the [level-36 $G_2$ lift](../g2_d2_20261219/README.md) requires the direct three-input kernel. Both results concern supercharge obstruction orders under the [specified comparison hypotheses](PROOF.md#terminal-complex).

## Replay

Run in this directory of a full checkout with Python 3.13 and its standard library.

~~~sh
python3 -B -S -u verify.py
python3 -B -S -u native.py
~~~

Both implementations compute the same fifteen rational entries. The first uses the shear recursion, the invariant polynomial of two scalar forms and a separate power-series extraction. The second imports the pinned divided-jet and pair actions, solves by all adjacent differences with symmetric mean zero, expands the auxiliary matrices and differentiates the scalar markers explicitly. It imports no orthogonal descent code. The methods share the terminal-sector proof, the choice of three finite relations, the symmetric-average section and the sufficiency of the four grade-two coefficients. The rational checks and the dependence on $N$ are detailed in [the proof](PROOF.md#two-exact-checks).
