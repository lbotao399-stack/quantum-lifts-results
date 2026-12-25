# Can a class become fortuitous as the coupling is turned on?

[Definition](README.md) · [Matching several coefficients](filtration/MATCH.md) · [Paired states at any page](MATCHING.md#a-test-at-any-page) · [Rank extension](RANK.md) · [Two-loop example with nine directions](BIRTH.md) · [Six-colour pair](SIX.md) · [Physical norm](PHYSICAL.md#a-test-using-two-point-functions-alone)

There are two distinct questions about a classical operator. Does it survive the supercharge? If so, does **some** higher-rank realization survive with the same finite leading class? The two operations can give different answers. In the three maximally supersymmetric trace families the lifting of every stable input gives a one-sided constraint. In the sum-of-cubes theory the second question can first fail at two loops.

## A comparison that does not choose a completion

Work at fixed charges with the power series parameter $\hbar$. Write $H$ for regular finite cohomology and $H_0$ for the classical cohomology of $Q_0$. Let $M_0\subset H_0$ consist of the classical classes extending in the chosen family. Use the following subspaces of $H_0$.

* $Z$ consists of reductions of all regular quantum cycles in cohomology.
* $T$ consists of reductions of regular cohomology classes killed by a power of $\hbar$.
* $A$ consists of reductions of all regular classes which extend after $\hbar$ is inverted. This includes $T$ because its generic value is zero.

Thus $T\subset A\subset Z$. A classical class with a nonzero image in $Z/A$ has a quantum completion and **every** completion with this reduction has a nonzero fortuitous coset. The quotient tests the reduction, without assigning a unique higher-order tail to it.

For the proof let $H_{\rm fr}$ be $H$ modulo state torsion, let $M$ be the regular image in $H_{\rm fr}$, and let $\operatorname{sat} M$ contain all classes whose multiples by some power of $\hbar$ are in $M$. Reducing a regular class to $H_0$ has kernel $\hbar H$. Indeed if its reduction is a boundary, subtract the full differential of a lift of the primitive. The remaining cycle is divisible by $\hbar$ on free cochains, so division gives a cycle. Consequently
$$
 Z/T=H_{\rm fr}/\hbar H_{\rm fr},\qquad
 Z/A=(H_{\rm fr}/\operatorname{sat} M)\big/\hbar(H_{\rm fr}/\operatorname{sat} M).
$$
The second quotient before reduction is torsion free. Its rank is exactly the dimension of fortuity at nonzero formal coupling. This equality uses the regular lattice. It does not supply a preferred identification of individual interacting vectors with their limits.

Write $\pi$ for projection from $H_0$ to $H_0/M_0$. Mapping a reduction to its classical coset gives the short exact sequence
$$
 0\longrightarrow\frac{Z\cap M_0}{A\cap M_0}
 \longrightarrow\frac{Z}{A}
 \longrightarrow\frac{\pi Z}{\pi A}
 \longrightarrow0 .
$$
The left term measures classes which were extendible classically and no longer have **any** extendible completion. The right term counts the surviving classical outside directions modulo the directions recovered by extending other quantum states. Exactness follows since the kernel of the last map is $((Z\cap M_0)+A)/A$. This statement remains valid when a stable supercharge differential is nonzero.

## A constraint from maximal supersymmetry

In the [three ordered Yang–Mills complexes](RANK.md), every classical stable input has a closed marked lift regular in colour. Therefore $M_0\subset A$. The left term vanishes. The interacting quotient is a subquotient of classical fortuity at the weak limit. This holds separately on every charge and for any compact symmetries respected by the chain and comparison maps.

There is a useful numerical identity. Let $m_r$ count the nonzero elementary divisors of $M\subset H_{\rm fr}$ that equal a unit times $\hbar^r$. Equivalently $m_r$ counts independent product directions whose least pole order of extension is $r$. Then
$$
 \dim(H_0/M_0)-\dim(Z/A)
 =
 \underbrace{\dim(H_0/Z)}_{\text{outgoing lifts}}
 +\underbrace{\dim\big(T/(T\cap M_0)\big)}_{\text{incoming outside the classical image}}
 +\underbrace{\sum_{\substack{r\ge1\\\text{positive product orders}}}m_r}_{\text{directions recovered by division}} .
$$
Indeed $(M_0+T)/T$ is the reduction of $M$ in the free cohomology, of dimension $m_0$. The reduction of its saturation has dimension $\operatorname{rank} M$. Subtract these and use $M_0\subset Z$. Each positive-order direction counts once, irrespective of the order.

Through $j=33$, every [orthogonal first image](../so9_sp4_33_20261221/FIRST.md#upper-bounds) is in the classical stable span. The [state ranks](../so9_sp4_33_20261221/README.md) and [product orders](../so9_sp4_marked_20261221/README.md#orders-of-the-product-zeros) therefore give

| Comparison | Classical outside | Removed by outgoing lifts | Removed by incoming outside | After state lifts | Recovered as products | Final outside |
|---|---:|---:|---:|---:|---:|---:|
| $SO(9)$ | 77,269 | 76,260 | 0 | 1,009 | 23 at order two | 986 |
| $Sp(4)$ | 7,717 | 0 | 0 | 7,717 | 6,731 at order one | 986 |

The orthogonal classical product image has dimension $118\,847\,807+76\,260=118\,924\,067$ inside $119\,001\,336$ classes. Each first pair removes two states. Only its source removes a component from the classical outside count. This is why 1,009 refers to the outside dimension after state lifts. These numbers count components, including descendants. Neither the dimension identity nor the equal final spectra proves S-duality.

## What changes when a stable factor lifts

At four colours in the [sum-of-cubes example](BIRTH.md), the nine independent [scalar dressings](DRESSING.md) lie in $Z\cap M_0$ and remain independent modulo $A$. Each is even a classical product on the second page, where the first differential has already been taken. The upper factor $O_0$ has a nonzero second differential. In the smaller theory its target multiplied by the spectator bilinear $J$ was already a first image. The leading product consequently survives at four colours with no higher-colour realization. The [full comparison](CENSUS.md#testing-the-leading-term) gives $249-227=22$ directions in the undotted projection which extend at tree level and lose every ancestor in the final test. Ten first fail at order one and twelve at order two. Of the latter, [eleven survive the further product quotient](MATCHING.md). The nine dressings supply nine of these eleven.

This is the physical distinction. In a recombining pair a positive supercharge norm removes BPS states. In the [orthogonal product zero](ONE_STEP.md#the-double-zero) a state remains short and can be prepared from protected factors at nonzero coupling. In the level-18 example the composite remains short in the formal calculation even though a constituent leaves the cohomology. A [radial Gram test](PHYSICAL.md#a-test-using-two-point-functions-alone), using the extending subspace as the comparison space, distinguishes the two surviving cases when a physical realization is available.
