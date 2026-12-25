# Rank change of a three-flavour current matrix

20 December 2026, Asia/Shanghai. Freeze this test for [L-F08](../../research-roadmap/unified/MILESTONES.md#l-f08) at [d28aa26](https://github.com/lbotao399-stack/quantum-lifts-results/tree/d28aa262a2d9df7ecdcdbf1c640b5b8a48911c57). No calculation on the three new pairs has been run. The [seven-colour physical map](../so7_recombination_20261204/README.md), [even-colour survival](../orthogonal_first_relation_20261212/PROOF.md), [eleven-colour census](../so11_window_20261220/README.md), [root Hessian](../orthogonal_descent_20261219/FIRST.md), [scalar Ward method](../su3_primary_20261220/WARD.md) and [instanton insertion](../instanton_current_20261220/INSERTION.md) are prior results. They are controls and inputs.

## Domain and prediction

Take undeformed four-dimensional $\mathcal N=4$ SYM with $SO(N)$ and defining traces. Use the reflection-even sector. At scalar-first weight $(a,b,c;0,0)$ take the highest flavour multiplicity of the partition $(a,b,c)$, with odd integers $a\ge b\ge c\ge3$. Write $d=a+b+c$ for Taylor degree. Take $Y=d-1$ letters, level $j=2d$, and defining dimensions $N\ge d-2$. Include all other lengths and derivatives at the same physical charges, also the neighbouring spin channels, in any physical statement. The native source is the [odd trace primitive](../orthogonal_first_relation_20261212/PROOF.md) of the degree-$d$ Pfaffian coefficient with ordinary marker differential
$$
G_{11}^{(a-b)/2}
(G_{11}G_{22}-G_{12}^2)^{(b-c)/2}
(\det U)^c
$$
evaluated on partial derivatives in the original $H,E,F$ coordinates. Use the original orthogonal trace rule with twice the skew projector for the formal pair. Convert it separately to the compact physical current.

Predict one primitive class modulo the stable image for $N=d-2,d-1$, and zero from $N=d$ on. The perturbative first map should have rank one at $d-2$ and vanish at $d-1$, where the class should survive, including the physical charge-one matrix. Test the following sharper coefficient. In the ordered first image replace the marker polynomial's last exponent $c$ by $c-1$, use the degree-$d-3$ scalar term, and differentiate once with respect to the mixed path $t(LM-ML)$ in the [Pfaffian of the root calculation](../orthogonal_descent_20261219/FIRST.md). The proposed multiplier of that whole marked expression is
$$
 (N-d+1)c(b+1)(a+2).
$$
This prediction is motivated by varying the number of available colour directions in the current contact while preserving the finite identity that supplies the class. An ordered zero needs an independent survival argument. Include the complete physical mixing. Do not infer a nonzero energy coefficient from the formal rank alone.

## Held-out inputs

Each row is one prediction. Check both dimensions, the disappearance on going up one further dimension, and the coefficient in the native convention.

| Flavour partition | Defining dimensions for hit, survival, disappearance | Level |
|---|---|---:|
| $(33,7,3)$ | $41,42,43$ | 86 |
| $(31,9,5)$ | $43,44,45$ | 90 |
| $(29,11,7)$ | $45,46,47$ | 94 |

These rows are not taken from the public inventories. Use a second calculation on the decisive matrix element that bypasses the root-sum reduction. Check all relations in the target of this test, the normalization and at least one microscopic instanton exclusion. Keep contradicted predictions. The physical limit is the positive weak-coupling ray at each fixed rank, under the weak-cusp and local Ward assumptions of the prior physical calculations. Compare charges along this family only after the fixed-rank calculation. No simultaneous large-rank, strong-coupling or black-hole extrapolation is presumed.
