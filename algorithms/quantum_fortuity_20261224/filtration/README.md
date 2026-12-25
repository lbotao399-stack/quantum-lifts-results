# Which order first detects fortuity?

[Quantum fortuity](../README.md) · [Matching several coefficients](MATCH.md) · [Exact rank calculation](CHECKS.md) · [Universal families](../TRACE.md) · [Physical pairings](../exchange/MULTIPLETS.md)

Take a finite BPS class at fixed charges. Ask how many terms of an operator at higher rank can agree with it, and how many more equations that ancestor can solve if allowed to change afterwards. The distinction is physical. A finite identity can let a different multiplet take a partner **before** the original multiplet would have recombined. The coefficient that has to change can precede the obstruction to the leading class.

For the [four-colour sum-of-cubes theory](../CENSUS.md) at energy and spins $(E,J_L,J_R)=(8,1,0)$, there are 797 formal survivors. The following results use the full ordered complex and its [regular colour comparison](../TRACE.md).

* All 403 independent extending directions admit regular ancestors. None requires division by the loop parameter.
* Of the 394 independent fortuitous directions, **372 already lack a tree ancestor, 10 first lose all ancestors at order one and 12 at order two**. This counts leading reductions of the quotient. The orders refer to the supercharge. Products and translations are included.
* After removing state torsion in the trace identities, the connecting map has **371 unit factors and 23 factors of the loop parameter**. Reading off the failure of tree extension from this last list alone would be wrong by one.

## Two successive maps

Work over formal power series in the loop parameter $\hbar$ in characteristic zero. Let $U$ be the universal complex, $F$ the finite one and $I$ the kernel of the surjective comparison $e$. In a comparison by traces, $I$ consists of identities. Denote inclusion by $i$. For cohomological degree $g$ the cohomology sequence contains
$$
 H^g(U)\xrightarrow{e} H^g(F)
 \xrightarrow{\delta} H^{g+1}(I)\xrightarrow{i} H^{g+1}(U)
 \xrightarrow{e}H^{g+1}(F),\qquad
 \delta[x]=[\mathbf Q\widetilde x].
$$
Here $\widetilde x$ is any lift of the finite cycle $x$. For any module $B$, write $T_B$ for its elements killed by some power of $\hbar$, and $\bar B=B/T_B$. A bar on a map means the induced map on these torsion-free quotients. Write $\operatorname{sat} M$ for the elements whose multiples by a power of $\hbar$ belong to $M$. Then
$$
 M=\operatorname{im}\bar e\subset\overline{H^g(F)},\qquad
 \ker\bar\delta=\operatorname{sat}M,\qquad
 \frac{\overline{H^g(F)}}{\operatorname{sat}M}
 \simeq\operatorname{im}\bar\delta .
$$
The middle equality follows by clearing the power killing $\delta[x]$ and using exactness. This is the regular form of the [rank criterion](../RANK.md). A nonzero coset is fortuitous. It can be a product or a translation. One must take another quotient to test primitivity.

For a map of finite free modules use its nonzero diagonal entries in Smith form, up to units. A factor $\hbar^k$ with $k>0$ means different things for the two maps.

| Map | What its factor measures |
|---|---|
| $\bar e$ | An extending state can be reached only after a combination of regular ancestors is divided by $\hbar^k$. |
| $\bar\delta$ | The state stays fortuitous. Its obstruction in the torsion-free cohomology of the identities is divisible by $\hbar^k$. |

These two effects occur on opposite sides of the same exact sequence. In the [three maximally supersymmetric families](../RANK.md#why-this-gives-protected-products) stable cohomology is free. Consequently $\bar\delta$ has **only unit factors**, by the argument below. The first map can still have positive orders, for example [23 factors of order two for $SO(9)$ through level 33](../CHANGE.md#a-constraint-from-maximal-supersymmetry). In the four-colour example here all the positive orders occur in the second map.

## What is lost on discarding torsion?

For any sequence $A\to B\to C\to D$ exact at $B,C$, there is a canonical isomorphism
$$
 \frac{\ker(\bar B\to\bar C)}{\operatorname{im}(\bar A\to\bar B)}
 \ \simeq\
 \frac{\ker(T_C\to T_D)}{\operatorname{im}(T_B\to T_C)} .
$$
Send a representative in $B$ to its torsion image in $C$. A change by torsion in $B$ has precisely the ambiguity on the right. If the image is zero there, subtract that torsion element of $B$ and use exactness at $B$. Every element on the right lifts by exactness at $C$.

Applying this twice gives
$$
\begin{aligned}
 \frac{\operatorname{sat}M}{M}
 &\simeq
 \frac{\ker(T_{H^{g+1}(I)}\xrightarrow{i}T_{H^{g+1}(U)})}
      {\delta T_{H^g(F)}},\\
 \frac{\ker\bar i}{\operatorname{im}\bar\delta}
 &\simeq
 \frac{\ker(T_{H^{g+1}(U)}\xrightarrow{e}T_{H^{g+1}(F)})}
      {i T_{H^{g+1}(I)}} .
\end{aligned}
$$
In the second line $\ker\bar i$ is the saturation of $\operatorname{im}\bar\delta$ by exactness after inverting $\hbar$. Each side of each line therefore records the positive powers in the corresponding Smith form. In particular a first loss of **leading** extension at order $r$ requires torsion of order at least $r$ in the universal target. The [coefficient matching theorem](MATCH.md) specifies which such pairs count and which are removed by other ancestors.

## The two-loop mechanism

Use the [two-column solution](../COLOUR18.md#a-finite-identity-in-the-first-correction) with the original nonzero tree and triangle factors $c_0,c_1$. In universal words let $a,b$ be the corrected sources, $z$ the common partner, and $\rho$ the tree variation of the second source with $c_0$ removed. The identity $\rho$ vanishes at four colours. For the twelve independent leading reductions,
$$
\begin{aligned}
 \mathbf Q a &= \hbar^2(c_1^2/c_0)z, &
 \mathbf Q b &= c_0\rho+\hbar c_1 z,\\
 \mathbf Q\left(a-\hbar(c_1/c_0)b\right)&=-\hbar c_1\rho, &
 i[\rho]&=-\hbar(c_1/c_0)[z].
\end{aligned}
$$
At four colours the combination is closed. The universal partner is killed by $\hbar^2$ and survives multiplication by $\hbar$. At finite rank it is killed already by $\hbar$. The leading class can use $a$ through first order. Its **finite completion** must instead change the first correction. The obstruction of that completion has one power of $\hbar$. The direct $Q_2$ on these sources vanishes by [slot counting](../CENSUS.md#the-ordered-matrix). The induced $d_2$ is supplied by $Q_1$ acting on the first correction.

The [94 first images](../exchange/README.md) and [two residual photons](../exchange/VACUUM.md) identify which finite states take the partners. All statements here concern the ordered supercharge. Interpreting a pairing as the recombination of physical short multiplets requires the [radial comparison](../exchange/MULTIPLETS.md).
