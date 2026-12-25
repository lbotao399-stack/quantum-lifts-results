# Both Taylor substitutions on the marked image

[Product comparison](SATURATION.md) · [Reverse moment construction](../so_sp_product_map_20261221/SHEAR.md)

Use the relative holomorphic theory with the [dressed bracket, twisted Jacobi and marked-product identities](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L2924-L3119). The following calculation allows **dotted** protected inputs at either end.

Write $C$ for the [odd superfield](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L4921-L4953), $\kappa$ for the invariant form and $\partial$ for either holomorphic derivative. The components of the [single graviton](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L4266-L4298) $\operatorname{Tr}(dC)^k$ and their simultaneous translations are closed. They obey the hook relations already on representatives by $d\operatorname{Tr}(dC)^k=0$. For even $k$ the corresponding transposed diagram at excess $q$ is $(k,1^q)$.

## The forward operation

For the first flavour take the quadratic current
$$
\frac12\int d^3\theta\,\kappa(C,\theta_1\partial C).
$$
We use its ghost-free representative at the moving vertex. Write $[\theta_i]$ for coefficient extraction at zero in all odd variables. With left derivatives this representative is
$$
-\frac12[\theta_3]\,\kappa(\partial_{\theta_2}C,\partial C)
+\frac12[\theta_2]\,\kappa(\partial_{\theta_3}C,\partial C).
$$
Indeed at $\theta_1=0$ the coefficient of $\theta_2\theta_3$ in $C$ is $-\beta_1$. Expansion gives for the representative
$$
\kappa(\beta_1,\partial(ig\,c))
-\frac12\kappa(\gamma^2,\partial\gamma^3)
+\frac12\kappa(\gamma^3,\partial\gamma^2).
$$
The integrated expression minus this representative is $\partial\kappa(ig\,c,\beta_1)/2$. A total derivative at the moving vertex has zero **tree** action by integration by parts. At positive orders we use only the displayed representative, a linear combination of translated quadratic gravitons.

Root its dressed bracket at the operand. The action anticommutes with $\mathbf Q$ by the two-insertion identity. Its tree variational derivative uses both factors. The odd vector field $\theta_1\partial$ is divergence free, so the two terms agree and cancel the half, exactly as for $\partial_{\theta_1}$ in the [reverse calculation](../so_sp_product_map_20261221/SHEAR.md#the-current-and-its-first-moment). On the generating field the action is $\theta_1\partial C$. Its derivation identity on marked-product cohomology follows by applying the [marked-edge Jacobi calculation](../so_sp_product_map_20261221/SHEAR.md#the-marked-edge) with this even insertion and no spectator. The representative contains no undifferentiated constant ghost. The relative-complex argument there applies unchanged to the bracket and its homotopies.

## No added terms on single generators

For the reverse operation take the first moment of the bracket of the odd-coordinate current $\frac12\int d^3\theta\,\kappa(C,\partial_{\theta_1}C)$ as in the [same construction](../so_sp_product_map_20261221/SHEAR.md). Its constant action replaces a dot by the first flavour. For both currents consider the bracket with one translated single graviton. Leave the odd coordinates of the two vertices independent until the end, before selecting components or total translations.

At positive order $n$ there are $n$ cubic vertices and $2n+1$ physical edges. Both current slots are contracted, by the minimum valence two. The root meets at most $n+1$ edges by simplicity. Each edge carries the product of three odd differences. The $n$ cubic integrations can remove at most $3n$ factors of these differences. The contracted root slots supply at most $n+1$ odd derivatives, and the current supplies at most one. Consequently at least
$$
3(2n+1)-3n-(n+1)-1=2n+1
$$
differences remain between the two odd arguments. To see the bound before any component extraction, use odd coordinates relative to the root at all other vertices. The kernel factors are homogeneous in these relative variables. Undifferentiated surviving fields can only increase their degree. After the cubic integrations only three independent relative variables remain. For $n\ge2$ the polynomial is zero. For $n=1$ the triangle contracts the two incident symmetric root colour slots against the antisymmetric cubic bracket, using the quadratic form at the current. This also vanishes. Holomorphic displacement, the spectator moment and simultaneous translations cannot change either zero.

Thus both substitutions act on every single graviton by the ordinary linear Taylor action. By derivation the map from the free graded symmetric algebra of these hooks to the marked ring intertwines both substitutions. Cyclic flavour permutations and the two choices of dot give the full set. No derivation identity for individual positive contact coefficients is used.

## Consequence for a vanishing leading product

Pass to the torsion-free part of regular cohomology, which injects into its Laurent extension. The operations preserve the regular lattice by construction. If a submodule of ordinary input expressions evaluates into $\hbar^r$ times this lattice, divide by $\hbar^r$ and reduce. The resulting linear map intertwines the **classical** substitutions on the input and the final page. Its kernel is again invariant. Starting from the whole input, this applies successively on each previous kernel.

At fixed Taylor degree, the compact even action and both odd actions give the covariant modules in [the page argument](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map). In order $r$ the product coefficient shifts the slots just as $Q_r$ does and lowers the length by $r$. Consequently the only possible target of a transposed type $t$ has
$$
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y-r},\qquad
t_3\ge 2+r .
$$
One may work on whole finite-degree modules before imposing the level cutoff. A matched pair has equal level on corresponding weights, so every candidate touching the window is in its two classical tables.
