# Leading rows, corrections and evaluation

[Main result](README.md) · [Four columns](OPERATORS.md) · [Physical hypotheses](PHYSICAL.md) · [Replay](verify.py) · [Checksums](inputs.sha256) · [Transcript](receipt.txt)

Run from the repository root with Python 3.13 and python-flint.

~~~sh
python3 -B algorithms/quantum_fortuity_20261224/ward/verify.py --check
~~~

Omit `--check` to print the full calculation. The verifier checks 26 inputs and rejects disabled assertions. All ranks use rational arithmetic with integer elimination. The [word tests](contour.py), [low-level cohomologies](low.py) and [open-colour determinants](current.py) precede the level-18 calculation.

## All possible leading rows

Use the [direct sum by dotted counts](../CENSUS.md#the-ordered-matrix) at $j=18$, right spin zero, $t=2J_L$. On row $p$ there are $p$ of each dot, $9-3p$ scalar slots and $9-t-p$ letters. Keep negative charge conjugation. In the subspace invariant under determinant-one cube-root phases the three perturbative phase triples have equal entries. Take the singlet of flavour permutations. [The program](channel.py) uses signed coinvariants of this finite group, equivalent to averaging in characteristic zero. The [right-spin quotient and finite identities](../CENSUS.md#trace-identities-and-spin) are imposed in every block. The computations labelled universal omit only the finite identities.

The raw tree dimensions at $t=2$ and ranks of total translations at four colours are

| Phase | $p=0$ | $p=1$ | $p=2$ | $p=3$ |
|---|---|---|---|---|
| $000$ | $9,0$ | $8,2$ | $1,1$ | $0,0$ |
| $111$ | $16,0$ | $15,6$ | $0,0$ | $0,0$ |
| $222$ | $7,0$ | $0,0$ | $0,0$ | $0,0$ |

At $t=3$ the tree space vanishes except in row two. There the three dimensions $2,2,0$ are exactly the ranks of the derivatives of closed parents, computed **inside** the tree quotient. At $t=1$ even just row one has $5-3=2$, $7-3=4$ and $12-5=7$ classes after removing translations. Thus one cannot deduce the fate of a specific source from the absence of outgoing states.

For a universal tree class in row zero require solvability of the first and second equations. For row one require only the first. This deliberately uses a necessary upper bound on the space of physical ancestors. All rows two and three have zero universal tree cohomology. Each triple in the next table lists

1. the universal tree dimension before any positive shift,
2. the rank of tree evaluation modulo finite boundaries and translations,
3. the dimension allowed by the specified equations, **equal to its evaluated rank modulo finite boundaries and translations**.

| Phase | Row zero | Row one |
|---|---|---|
| $000$ | $4,3,3$ | $3,3,2$ |
| $111$ | $10,10,7$ | $5,3,2$ |
| $222$ | $3,3,3$ | $0,0,0$ |

The third entry compares two different eliminations. The first uses universal incoming tree images alone. The second also imposes four-colour identities and finite translations. In particular a possible tree kernel at phase $000$ or $111$ cannot be discarded before doing the obstruction calculation. Once those obstructions are imposed there is no kernel. No subtraction of incoming positive orders is needed for this upper bound.

## Variation of colour

In [the weighted coordinates](../CENSUS.md#why-specializing-the-colour-works) give a $k$-trace word in row $p$ weight $(4/N)^k(N/4)^p$. Traceless completeness makes the split constant and the triangle affine in $N^{-2}$. In ordinary coordinates the transported leading word carries $(N/4)^k$ under the tree comparison. The extra row weight is common on each subspace.

The check compares **all** induced first maps on rows zero and one modulo split images at parameters $4,5,8$. They are constant by affinity. Use a fixed linear section of the middle split for the first correction. Then the next residual modulo the split and first images is quadratic in $N^{-2}$ with a fixed denominator subspace. It agrees on every first-kernel vector at the same three points. This proves equality for all nonzero parameters in the universal spaces. In particular it applies at actual sufficiently large ranks where no identity is present. For the full regular family statement the [kernel calculation](../CENSUS.md#why-specializing-the-colour-works) also extends solutions in colour through the last row.

## Fixing the ancestor

Use $x$ and its partner $z$ from [the explicit calculation](OPERATORS.md#the-missing-partner-of-the-product). The rational split and triangle are $D_0,D_1$. Let $\pi$ evaluate a universal cochain at four colours. The three unknown universal cochains $u_0,u_1,u_2$ obey the [stacked equations](partner.py)
$$
 \begin{aligned}
  D_0 u_0&=0,\\
  D_1 u_0+D_0 u_1&=0,\\
  D_1 u_1+D_0 u_2&=z,\\
  [\pi u_0]&=[x]\quad\text{in finite tree cohomology}.
 \end{aligned}
$$
Direct second action vanishes here by the [three-letter bound](CURRENT.md#counting-active-letters). The residual restores the factor $c_1^2/c_0$ with the original charge. The four equations have a solution. With $z$ replaced by zero the augmented rank increases by one, **even allowing identities in the third equation**. Allowing identities also in the second equation gives a solution with zero residual. This allows all choices of ancestor, tree boundaries and homogeneous first corrections.

The partner rank test adjoins the six symmetric targets, $z$ alone, and $z$ alone with translations included in the denominator in three separate calculations.

| Space | Six targets | $z$ | $z$ modulo translations |
|---|---:|---:|---:|
| Universal, modulo tree | 6 | 1 | 1 |
| Universal, modulo tree and first | 6 | 1 | 1 |
| Four colours, modulo tree | 6 | 1 | 1 |
| Four colours, modulo tree and first | 0 | 0 | 0 |

The target is closed already in universal words. A tree identity in the target would have given zero in the third row. At four colours it is a **first boundary of a new tree cycle**.

## Proper products

Use the actual [leading projection of the span of products](../CENSUS.md#testing-the-leading-term) in the ordered calculation. In the undotted row this is generated by the ordinary products of leading terms of lower survivors. All positive contact orders raise the dotted counts. The full leading projection is homogeneous and includes the arbitrary Laurent combinations, as in the [complete product test](../products18.py). The finite surviving dimension is 16 and the product dimension is 12.

The table uses only the undotted symmetric negative-transpose phase $111$. At each order take the evaluated universal kernel through that order, always modulo finite tree boundaries. A gain is the rank increment on adjoining the indicated columns. Products in the last two columns are the same final products at every order.

| Ancestor through | Extending | Gain of $x$ | Gain of $a,b,c,x$ | Extending plus products | Further gain of $a,b,c$ |
|---|---:|---:|---:|---:|---:|
| Tree | 10 | 0 | 3 | 15 | 1 |
| First | 10 | 0 | 3 | 15 | 1 |
| Second | 7 | 1 | 4 | 13 | 3 |
| Third | 7 | 1 | 4 | 13 | 3 |

At tree and first orders $a,b$ lie in the sum with products and $c$ has gain one. At second and third orders the three span all $16-13=3$ dimensions. The [relations with the single traces](OPERATORS.md#two-nested-integrals) are checked separately by adjoining the exact linear combinations.
