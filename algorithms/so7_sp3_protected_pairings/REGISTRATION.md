# Three protected pairing predictions for the dual groups

Fix the compact groups $SO(7)$ and $Sp(3)=USp(6)$. For both, take the complete dotted-first charges $(0,0,q,0,0)$ for every integer $0\leq q\leq 8$. The scalar is the repository's $\Phi=\phi^1(0)$. Every trace below is the ordinary trace in the indicated group's defining representation. A row such as $(2,4)$ denotes the flat-space chiral product $(\operatorname{tr}\Phi^2)(\operatorname{tr}\Phi^4)$. Its two-point partner is the radial adjoint of the indicated column. We measure each degree-$q$ two-point coefficient relative to the $q/2$ power of the physical two-point coefficient of $\operatorname{tr}\Phi^2$. Both factors use the same group, coupling and scalar. This ratio cancels the scalar propagator and retains the defining traces.

The root-coroot map identifies the three orthogonal Cartan axes up to an overall scalar factor, permutations and sign reversals. In compact Cartan coordinates $x_1,x_2,x_3$ both defining traces of degree $2k$ are $2(-1)^k(x_1^{2k}+x_2^{2k}+x_3^{2k})$. On the integral split symplectic Cartan this uses the analytic continuation $x_i\mapsto i x_i$ from compact to split eigenvalues. The common Weyl denominator has descending exponents $(5,3,1)$. Its squared norm and the scalar scale cancel in each registered ratio. The invariant ring has independent trace degrees $2,4,6$. The predicted multiplicities at $q=0,\ldots,8$ are $(1,0,1,0,2,0,3,0,4)$.

| Degree | Row | Column | Predicted ratio in each group |
|---:|---|---|---:|
| 4 | $(2,2)$ | $(4)$ | $13/21$ |
| 6 | $(2,4)$ | $(6)$ | $325/588$ |
| 8 | $(4,4)$ | $(2,6)$ | $645/686$ |

The registration fixes every entry of the four positive-degree Gram matrices. The native check must independently construct all 21 complex colour coordinates in each algebra, expand the defining-matrix polynomials, contract with the inverse trace metric, and recover all entries and ranks. It must report discrepancies for either group. The earlier repository comparison tabulates page dimensions at physical charges. The held-out observables here are physical off-diagonal two-point coefficients. [Frozen matrices](prediction.json) · [Weyl calculation](predict.py) · [Earlier dimension comparison](../../data/sdual_SO7_Sp3.txt)
