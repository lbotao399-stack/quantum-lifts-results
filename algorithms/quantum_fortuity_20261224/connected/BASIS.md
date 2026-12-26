# A physical comparison on seventeen states

[Result and hypotheses](README.md) · [Trace expressions](columns.py) · [Lower spectra](factor_spaces.py) · [Product bound](PRODUCTS.md) · [Joint rank](joint.py)

Use the [rational trace columns and free residue](../ward/OPERATORS.md). A space separates traces. $A,B,C$ are the trace-dual fermions of $X,Y,Z$, each carrying $i$ in the physical dictionary. In jet expressions $F$ denotes the gauge antifield with its [original phase](../CUBIC.md#the-operator), and $L_\pm=\partial_{+\dot\pm}c$ are the differentiated ghosts. A plus or minus after a letter is a divided derivative. Write $h$ for the $Y,Z$ exchange, acting also on their duals, when used on columns. Use $W-hW$ with $W$ of [the product](../ward/OPERATORS.md#the-product). The column $U_Y$ is the cyclic image of $U_X$ and $K_{XY}$ the second cyclic image of $K_{YZ}$ there. All symmetric and alternating sums below run over the six permutations without division.

## Protected inputs

Use $j=2(E+J_L)$ and $t=2J_L$. Write $\ell=2J_R$ for twice the right spin. Keep eigenvalue one of the flavour rotation $\operatorname{diag}(1,\omega,\omega^{-1})$, with $\omega$ a primitive cube root. In the last column of the table, entries before and after the comma count the whole limiting tree primary space of the indicated type at sufficiently large colour and four colours respectively.

| $(j,t,\ell)$ | $\mathsf C$ | Exchange sign | Multiplicities |
|---|---:|---:|---|
| $(4,0,0)$ | $+$ | $+$ | $2,2$ |
| $(5,0,1)$ | $-$ | $+$ | $1,1$ |
| $(6,0,0)$ | $-$ | $-$ | $1,1$ |
| $(8,1,0)$ | $-$ | $-$ | $1,1$ |
| $(8,0,0)$ | $+$ | $+$ | $9,9$ |
| $(9,0,1)$ | $-$ | $+$ | $5,5$ |
| $(9,2,1)$ | $+$ | $+$ | $1,1$ |
| $(10,1,0)$ | $+$ | $-$ | $1,3$ |
| $(10,2,0)$ | $-$ | $+$ | $1,1$ |

Each row exhausts its signed primary index at the given level, right spin and symmetries. [The verifier](factor_spaces.py) computes the split quotient and independently the signed colour-permutation character. At $(9,2,1)$ the two competing $t=1$ states are translations of `XYZ` plus `XZY` and of `L-L+`. At $(10,2,0)$ the single competing $t=1$ state is a translation of `YZL+` plus `ZYL+`. [Their actual derivative columns](lower_factors.py) have the stated ranks. Translation subtraction and the [weak-limit argument](../ward/PHYSICAL.md#survival-at-four-colours) therefore give all the indicated short inputs. Within the five level-nine doublets of negative $\mathsf C$, three are cyclically invariant.

## Sixteen additive products

Take the symmetric flavour sum of each entry below. Where both factors are right doublets, use the minus component of the first times the plus of the second minus the opposite placement. Define the two bilinears $J$ to be $\operatorname{Tr}(X^2),\operatorname{Tr}(YZ)$. The alternating scalar $H$ is $\operatorname{Tr}(X[Y,Z])$. A symbol with a pair of entries in parentheses inside a product below uses the [first-descendant residue](../ward/OPERATORS.md#the-product).

1. Multiply $U_X$ by each of the following **nine** level-eight columns. In the fifth and eighth entries take the sum with the $Y,Z$ exchange.
   $$
   \begin{array}{lll}
    \operatorname{Tr}(Y^2)\operatorname{Tr}(Z^2)&
    \operatorname{Tr}(YZ)^2&\operatorname{Tr}(YZYZ)\\
    \operatorname{Tr}(X^2)^2& (1+h)\big(\operatorname{Tr}(XY)\operatorname{Tr}(Y^2)\big)&
    \operatorname{Tr}(X^2)\operatorname{Tr}(YZ)\\
    \operatorname{Tr}(XY)\operatorname{Tr}(XZ)&(1+h)\operatorname{Tr}(XYXZ)&
    \operatorname{Tr}\big(X(L_-L_+-L_+L_-)\big).
   \end{array}
   $$
2. Take the product of $W-hW$ with $K_{YZ}$. This adds one column.
3. Multiply $H$ by the alternating flavour sum of $(W-hW,U_X)$. This adds one.
4. Multiply each $J$ by $(1+h)(K_{XY},U_Y)$. This adds two.
5. For the remaining three take the level-nine stress-tensor doublet whose plus component in rational columns is
   $$
   3\operatorname{Tr}(F L_+)
   +\sum_{\substack{(\phi,\beta)\in\{(X,A),(Y,B),(Z,C)\}\\\text{matter flavours}}}
    \operatorname{Tr}\big(2(\partial_+\phi)\beta-\phi\partial_+\beta\big).
   $$
   Couple it to the three symmetric sums with plus components `XX XL+`, `XY ZL+`, and `XYZL+` plus `XL+ZY` respectively.

All factors are closed physical insertions under the stated hypotheses. For a residue one can project the result at fixed separation to the small spectral block and then use its cohomology class. Its boundary ambiguity drops out in a further closed product. The nonzero rank of the final products also proves that the intermediate classes used by them survive.

## The seventeenth state

Start with the one-dual column
$$
 \operatorname{Tr}(XYXAY-XYXYA).
$$
It is tree closed before identities. Its phase triple $(1,2,0)$ gives the eigenvalue $\omega^2$ of the flavour rotation. The conjugate eigenvalue has the same multiplicities by exchange. In this charge, negative $\mathsf C$ and right spin zero at $j=12$, the **only** tree cohomology has $t=1$. There are 21 such fermions at large colour and 24 at four colours, saturating the index. This agrees with the [broken-current calculation](../protected/PHYSICAL.md#integer-bounds-without-a-loop-current-comparison).

Take the residue of this column on $U_Y$. Then act on the result by the second cyclic rotation of $W-hW$. Take the symmetric sum of the output. This gives 96 terms in the undotted row of phase $(1,1,1)$. At the inner step one may keep a closed representative in the small spectral window, without an assumption about the full spectrum at that level. Indeed the projection discards an exact component. Its free limit differs from the given tree polynomial by a tree boundary, which can be restored by the divided charge on a continuing primitive. The outer contour is unchanged on cohomology. Equivalently the two contour radii can be kept strictly ordered.

## Exhaustion of the higher-colour space

For each of the three perturbative phase triples, [the rank calculation](joint.py) finds that every possible incoming class at $t=3$ is a spacetime translation, both at four colours and before identities. In order $000,111,222$ the counts are $2,2,0$, all in row two. A row $p$ has $p$ of each dotted sign. The nonzero minors persist on the small spectral spaces, and the supercharge commutes with translations. Thus none of the following independent closed columns can become exact modulo translations.

| Phase | Allowed higher-colour dimensions in rows 0, 1 | Products | Seventeenth state |
|---|---|---|---|
| $000$ | $3,2$ | $3,2$ | $0,0$ |
| $111$ | $7,2$ | $6,2$ | $1,0$ |
| $222$ | $3,0$ | $3,0$ | $0,0$ |

The upper bound uses the [necessary weak equations](../ward/PHYSICAL.md#necessary-equations-for-a-limiting-ancestor), with the second equation only on row zero. The other rows have no universal tree classes. The [weighted comparison](../ward/CHECKS.md#variation-of-colour) verifies the induced equations on every tree class. The joint rank on the seventeen explicit columns is 17 before identities, still 17 at four colours and still 17 after finite translations. Hence both the upper and lower bounds at sufficiently large colour are 17. The [factor calculation](PRODUCTS.md) bounds the proper products there by 16.

## The comparison

At each rank realize the stated short inputs by the unitary weak theory. For a fixed tree class choose a continuing representative with that limit in its saturated block. One prescription projects the tree harmonic vector in the common normal-product frame to the protected primary space and fixes its leading coefficient. For the charged level-twelve fermion allow translations as well. Restore a desired tree boundary when evaluating a separated formula. Use the same choices wherever an input recurs. All fixed phases or common flux factors in the recipes can be restored on both sides.

Identify the seventeen resulting independent higher-colour states with the seventeen finite recipes, including the trace transport factors. For a product whose inputs each have a fixed number of traces this is immediate. For a residue with input trace numbers $k,l$, the joined term has $k+l-1$ traces. The traceless subtraction has $k+l$ traces with coefficient $-1/N$. Transport to four colours multiplies the joined coefficient by $(N/4)^{k+l-1}$. On the subtraction the result is
$$
 -\frac1N (N/4)^{k+l}=-\frac14(N/4)^{k+l-1}.
$$
Thus each contour costs one trace in the overall transport exponent. This includes the nested recipe. The map determined by these basis images is regular on normalized weak states since the Gram matrices of the bases have nonzero limiting determinants. It maps the sixteen products to products. This constructs a physical linear comparison in this charge sector. Claims of compatibility with other sectors or a local interface would require more input.

More generally take any comparison on the whole higher-colour primary sector with the same tree transport on normalized vectors, taking products into finite products. The same proof works on any subspace to which such a comparison restricts. To test primitivity, subtract the products first. At most one independent higher-colour vector remains. Its limiting column is independent even of the [maximal possible product space](PRODUCTS.md#all-cancellations-at-once). The three new nested states remain independent modulo that sum. Exact images of individual basis vectors may depend on the choices of continuation. The rank and the exclusions just proved do not.
