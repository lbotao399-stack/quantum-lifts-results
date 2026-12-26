# Quantum Cartan visibility of a class with zero classical restriction

[Three colours](README.md) · [First restriction](BLOCK.md#two-charged-letters) · [Rank definition](../../quantum_fortuity_20261224/RANK.md) · [Higher ranks](../../quantum_fortuity_20261224/SURVIVORS.md#detecting-each-root-hyperplane)

The [two-colour threshold](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md) $O_0$ at level 24 survives the full ordered perturbative differential. It has odd simple length seven, hence vanishes on commuting letters at tree level. The first corrected restriction has **no** choice of completion with zero Cartan value. In the [tilded expansion](BLOCK.md), on the simple diagonal output $(3,3,3;1,1)_6$ one gets
$$
 \lambda(\delta_0 X+\delta_1 O_0)=-10\,240,\qquad
 \widetilde q_0 X=-\widetilde q_1 O_0 .
$$
Here $\delta_i$ denotes the order-$i$ restriction and $\lambda$ is the [39-entry linear functional](cartan.txt). It kills the Cartan image of every classical cycle in the correction sector. Thus the value remains nonzero modulo all such images.

## A small transpose identity

The [187-entry row](split.txt) $B$ acts on full split outputs, including 29 terms containing a constant ghost. On **every** positive-jet polynomial $Y$ at the correction weight and length the identity is
$$
 B\widetilde q_0 Y=\lambda\delta_0 Y .
$$
To check it, include the 39 diagonal words. For each word of $B$ merge each pair of letters with disjoint exterior sets, disjoint dotted orders and nonzero colour bracket. The bracket fixes the possible input colour. Ignore candidates with an undifferentiated ghost and repeated odd letters. This gives 422 candidate inputs in total. Any other input pairs to zero on both sides by the split rule. [check.py](check.py) expands both sides on the entire list. Gauge invariance is unnecessary for this transpose identity. On the invariant inputs the full split agrees with the relative differential.

The [component calculation](components.py) gives
$$
 \begin{aligned}
 B\widetilde q_1 O_0&=5120,&
 \lambda\delta_1 O_0&=-5120,\\
 \lambda\delta_0 X&=-B\widetilde q_1 O_0=-5120,&
 \lambda(\delta_0 X+\delta_1 O_0)&=-10\,240 .
 \end{aligned}
$$
The [particular correction](correction.txt.gz) has 6,669 integer terms. The full split cancels all 3,465 terms of the first fan, including the requirement of zero undifferentiated-ghost output. The two diagonal polynomials have 40 and 13 terms, with 46 after collection. The correction is used to test descent in three colours. The functional value follows without choosing a particular correction. Changing the leading representative by a split and changing the first correction by the first fan on the same primitive gives zero change by the [chain identity](DESCENT.md#the-class-in-the-preceding-diagonal).

Every marked product restricts to the ordinary product of its restricted generators by [constant restriction](../../centralizer_20261222/RANK.md#products-and-divisibility). Its six-letter coefficient is therefore the diagonal of a classical cycle, killed by $\lambda$. The assertion holds coefficientwise under Laurent division by the loop parameter, since the abelian target has no product corrections. This detects the class outside the marked span on **separated eigenvalues**. Passing instead to rational functions of a scalar can change that conclusion about the span. The two localizations are distinct.

## Reading a collision coefficient on the full diagonal

Restrict a complete global cycle to a Levi with simple factor $\mathfrak{sl}_2$ and free centre, then restrict the simple factor to its Cartan. Keep just the undifferentiated first scalar in the centre. Use the induced form on the simple factor, transported to the tilded convention by the [change of jet coordinates](../../centralizer_20261222/VACUA.md#the-first-two-zero-blocks). At any fixed central monomial of degree $k$ let the simple undotted coefficient of the first restriction in classical cohomology be $a O_0$ at $(4,4,4;0,0)_7$. That space has dimension one. On the full diagonal read the **same central monomial** and apply $\lambda$ at $(3,3,3;1,1)_6$. Its first coefficient is
$$
 -10\,240\, a .
$$
Indeed the simple differential and the second restriction leave the central letters fixed. A term of order two or higher cannot produce dotted orders $(1,1)$. The order-zero term on one-dot corrections is covered by the transpose identity. [Transitivity](../../centralizer_20261222/RANK.md#two-independent-scalar-directions) identifies the answer with the direct global Cartan value. This proof also works coefficientwise for a Laurent family, shifting the output by one power of the loop parameter. State torsion has zero image in the free diagonal space.

* For $SU(3)$ this recovers on the fully abelian algebra the [entire projected family](../../quantum_fortuity_20261224/THRESHOLD.md) $t^3\mathbb C((\hbar))[t]O_0$, including the generators of the projection at levels 30 and 32. For its representatives with sign $(-1)^k$ the undotted diagonal vanishes by length $7+k$. The detected first coefficient for $t^kO_0$ is $-10\,240\,t^k$ in the indicated simple units.
* For the [graviton multiples of the three-colour brane](../../quantum_fortuity_20261224/BRANE.md#survival-and-the-obstruction-to-stable-rank), retain also the central field strength. The same argument reads the coefficient of $t^{m+3}(x_{123}^{\rm cen})^m$. It is nonzero at every graviton degree $m$, since its simple undotted input is a nonzero multiple of $6^m O_0$.
* For each [root hyperplane construction](../../quantum_fortuity_20261224/SURVIVORS.md#detecting-each-root-hyperplane) in $SU(N)$, $SO(2r+1)$ or $Sp(r)$, take the same central polynomial projection as there. The value is the previous threshold coefficient $|N_\alpha/W_L|(R|_{\ker\alpha})^{66} f$ multiplied by $-10\,240$ in transported simple units. Here $N_\alpha$ stabilizes the chosen hyperplane, $W_L$ is the Levi Weyl group, $R$ is the product of complementary positive roots and $f$ is the chosen invariant on that hyperplane. It vanishes on the other orbit. Thus both independent wall types in the signed groups can be read using the fully abelian restriction.

This distinguishes support of a **quotient by marked products** from vanishing of the **class itself** on separated eigenvalues. The [first signed primitive at ranks at least three](../support/README.md) admits an identically zero Cartan lift. The threshold families above have an unavoidable nonzero abelian coefficient. Both are quantum fortuitous in the same rank definition.
