# Adjoint tensor paths from the quadratic Casimir

[Local recurrence](racah.py) · [Unfolded tables](table.py) · [Reflection signs](d4.py) · [Native check](native.py) · [Reproduction](receipt.txt)

The colour calculation for the relative Taylor complex needs the exchange of two consecutive adjoints and the insertion of a bracket. Both can be computed on the adjoint square, even when the preceding irreducible has very large dimension. This gives the colour frames for $SO(8)$ and $F_4$ and can also be checked against the [full highest-vector construction](../g2_d2_20261219/FRAMES.md#the-colour-paths).

## Highest component

Use the [Chevalley weight calculation](adj.py) for the adjoint $\mathfrak g$. For dominant weights $\lambda,\mu$, project a highest vector of weight $\mu$ in $V_\lambda\otimes\mathfrak g$ onto the highest line of $V_\lambda$. Write $\lambda_i$ for the Dynkin label at simple root $i$ and $E_i$ for its raising generator. The result ranges over precisely

$$
\{v\in\mathfrak g_{\mu-\lambda}\mid E_i^{\lambda_i+1}v=0\ \text{for every simple root }i\}.
$$

This is the tensor product multiplicity theorem in highest-component form. Indeed the highest vector, by evaluation, gives a map on $V_\lambda^*$ intertwining the positive nilpotent algebra with its action on $\mathfrak g$. The dual lowest line generates this module with defining relations $E_i^{\lambda_i+1}$. Its image gives the displayed conditions, and a map satisfying them reconstructs the vector. The same argument gives injectivity with $\mathfrak g^{\otimes 2}$ as second factor. The edge multiplicities are checked independently by multiplying the shifted Weyl alternant by the adjoint character.

## Two successive inclusions

Consider the path $\lambda\to\mu\to\nu$ and a chosen highest component on each edge. In the second inclusion $V_\nu\to V_\mu\otimes\mathfrak g$, separate the contribution with first weight $\mu-\delta$, where $\delta$ is a nonnegative combination of simple roots. Apply the first inclusion and project the initial $V_\lambda$ to its highest line. Denote the resulting adjoint tensor by $V_\delta$. Its adjoint weights are $\mu-\lambda-\delta$ and $\nu-\mu+\delta$. The term $V_0$ is the outer product of the two edge components.

Let $\rho$ be the half sum of positive roots. For each positive root $\alpha$ use the raising and lowering matrices $E_\alpha,F_\alpha$ from the Chevalley brackets. In the root coordinates of [adj.py](adj.py), $K_\alpha$ is the reciprocal pairing of this root pair. It is computed by adjoint traces, with $K_{\alpha_i}$ equal to the simple half squared length in those coordinates. With the same invariant form in both terms, the recurrence at positive depth is

$$
\frac{(\mu+\rho)^2-(\mu-\delta+\rho)^2}{2}\,V_\delta
=
-\sum_{\substack{\alpha>0\\\mathrm{positive\ roots}}}
 K_\alpha(F_\alpha\otimes E_\alpha)V_{\delta-\alpha}.
$$

Components of negative depth vanish. To derive this, put the Cartan term and the raising operators on the right in the quadratic Casimir of $V_\mu$. On weight $\mu-\delta$ its Cartan contribution is $(\mu-\delta,\mu-\delta+2\rho)$. On the second inclusion the action of a raising operator on $V_\mu$ is minus its action on the last adjoint. The remaining lowering acts through the first inclusion. Its action on the initial $V_\lambda$ has zero highest component, leaving the lowering on the first adjoint. This also fixes the sign.

For any actual lower weight, $(\mu-\delta)^2\le\mu^2$ by the weight polytope and $(\rho,\delta)>0$. A nonpositive gap at positive depth therefore selects zero. Every positive gap used in the two windows, after the displayed division by two, is an integer strictly below the checking prime. [delta](racah.py) tests this **also on zero right hand sides**. Ordering first-adjoint weights by depth gives a triangular contraction in each weight of the adjoint square.

## Exchange and split

The columns of the projected inclusions form the matrix $M$ of [expand](racah.py). Exchanging its two adjoints and solving in these columns gives the exchange $T$. For the split, transport the highest root operator in $\operatorname{End}(\mathfrak g)$ down the selected adjoint lowering words by commutators. Apply the resulting adjoint action to the inverse tensor of its trace form. This is equivariant and antisymmetric by invariance. Applying it to a single-edge column and solving in $M$ gives the split $B$. Check the full reconstruction equations, $T^2=1$ and $TB=-B$.

The alternating intertwiner is a nonzero multiple of the native bracket transpose. A common nonzero factor on every classical split preserves its kernel and image, hence every quotient rank used here. Positive-order tests use the ordered relative kernel separately. The auxiliary trace calculation assigns no new physical coefficient to $Q_0$ or $Q_1$.

## Rational ranks

The adjoint lowering-word pivots have the full expected dimensions, one at each root and the rank at weight zero. Apply the [local-ring argument](../g2_d2_20261219/FRAMES.md#rational-coordinates-of-the-finite-field-arrays) first to these pivots and then to the simultaneous raising kernels with the verified Weyl dimensions. The recurrence uses only units at the prime, including all adjoint trace denominators. Projection of the full path basis is injective by the highest-component argument. The left inverse uses a unit minor. This proves that the local exchanges and splits are reductions in compatible rational bases without needing a modular semisimplicity assumption for arbitrary intermediate weights.

Continue with the [Taylor prefix and tail projections](../g2_d2_20261219/FRAMES.md) and the [filtered split](../su_windows_20261220/PROOF.md#filtered-elimination). [path.patch](path.patch) constructs prefix branches on demand, allows reflection-odd scalar multipliers and bounds the on-disk cache. An image rank at a prime gives a lower bound. A rational equality still requires the length or Euler argument in each application. [ledger.py](ledger.py) verifies the routes of all selected parent columns. A generated column outside the marked space uses a positive-length multiplication or a translation of an earlier generated column. In particular it never silently treats a translate of a missing generator as a product.

The independent [native enumeration](native.py) uses the roots in Euclidean coordinates. It expands the Weyl denominator as a signed product and evaluates each cycle character by coefficient extraction. Signed permutations preserve the weight counts and are used to cache them. The dot and flavour powers of each nonempty letter are taken directly in the native variables. The second expansion takes the full Taylor rows and removes the two vertical and three horizontal strips. The checks compare every native cochain count, the full table of weights and their multiplicities, including zeros.

## Checks

Run `python3 -Bu check.py` with Python, NumPy and python-flint. For the old path computation [compare.py](compare.py) uses the original $G_2$ and $SU(4)$ codes. For $D_4,F_4$ it uses their adjoint data and the original simultaneous equations on the full weight spaces, applying the two Kronecker factors separately. It changes the edge bases and checks every exchange and split, with a single common split factor per root system. Both calculations share the Chevalley adjoint.

| Colour algebra | Maximum degree | Endpoint pairs | Two-edge paths | Old split divided by new |
|---|---:|---:|---:|---:|
| $G_2$ | 18 | 1,546 | 6,825 | 144 |
| $A_3$ | 15 | 1,870 | 7,702 | 8 |
| $D_4$ | 8 | 279 | 1,087 | 12 |
| $F_4$ | 6 | 37 | 100 | 72 |

These are tests of the local representation matrices. The [receipts](receipt.txt) time the two recoupling loops separately, excluding frame setup. These timings do not measure an end-to-end census.

## First differential

Run `python3 -Bu control.py` to check the three first differentials in [$SO(8)$](../so8_window_20261222/README.md) and [$F_4$](../f4_window_20261222/README.md) at both primes. To restrict to one case use, for example, `ROOTS=F4 PRIME=251 python3 -Bu control.py one`.

This check shares the Chevalley adjoint and the local exchange and split matrices. It independently builds the Taylor cochains and incoming and outgoing maps with the [Python labelled slots](../g2_d2_20261219/young.py). All floating-point matrix products used for finite-field multiplication have integral entries with the absolute dot sums bounded below $2^{53}$. FLINT supplies the kernels and ranks. Append a basis of the outgoing kernel to the incoming matrix and retain its new pivot columns. Apply the [ordered first kernel](../g2_d2_20261219/first_order.py) to precisely this complement. The increment in target rank is

| Source | Target | Source quotient | Target rank before | Target rank after |
|---|---|---:|---:|---:|
| $D_4$ $CCC_8$ | $BBBB_8$ | $57-29-26=2$ | 11 | 11 |
| $D_4$ $CCCB_{10}$ | $BBBBB_{10}$ | $649-504-144=1$ | 28 | 29 |
| $F_4$ $GCC_{12}$ | $FBBB_{12}$ | $969-705-259=5$ | 149 | 150 |

Letters encode transposed row lengths starting with $A=1$ and the subscript counts letters of the cochain. The C++ checks in the linked calculations also test descent on every incoming column. The rational upper bounds use triality and the marked subspaces as explained there.
