# Can the rational formulas agree at larger rank?

[Rank criterion](RANK.md) · [The two coefficients of the singlet](CARTAN.md) · [A residual abelian gaugino](SQCD.md)

## Two scalar patches and a level-34 relation

In $SU(3)$ take the completed [level-24 singlet](CARTAN.md) $X_7$ and the scalar polynomials $p=\operatorname{Tr}x_1^2/2$ and $q=\operatorname{Tr}x_1^3/3$. The [stable cohomology](RANK.md#why-this-gives-protected-products) restricts by a map $\mathcal R$ to the finite state space modulo loop torsion. Denote its kernel by $K$. Use the marks at the same physical charges in the two theories. The same letters $p,q$ denote the stable scalar inputs. We first allow Laurent series in $\hbar$.

Choose **any** two stable preimages $A,B$ of $p\star X_7,q\star X_7$, respectively. They exist even over power series. On the open sets $p\ne0$ and $q\ne0$ respectively the stable rational expressions $A/p$ and $B/q$ each restrict to $X_7$. Nevertheless
$$
 \boxed{\quad q\star A-p\star B\ \in K,\qquad
 [q\star A-p\star B]\ne0\quad\text{in }K/(pK+qK).\quad}
$$
At $j=34$ this is a relation on restriction, with
$$
 (E;R_1,R_2,R_3;J_L,J_R)
 =(31/2;15/2,5/2,5/2;3/2,0),\qquad C=+1
$$
on taking charge-conjugation eigenvectors. A change of either preimage adds an element of $qK+pK$. Adding a marked state to $X_7$ allows a common change by the two scalar multiples of a single lift, leaving the obstruction unchanged.

To prove nonvanishing, the stable algebra is free graded commutative on its independent polarized single traces and their translation multiplets. Indeed its classical monomial basis lifts by marked multiplication with invertible reduction in each charge. In particular it is free as a module over the polynomial ring in the **two independent even** generators $p,q$. This also holds after reducing the regular stable algebra modulo $\hbar$.

If the boxed class vanished, change $A,B$ by kernel elements so $q\star A=p\star B$. In the free module, reduce modulo $p$ and use injectivity of $q$ there. Then cancel $p$. This gives $A=p\star U$, $B=q\star U$ for a common stable class $U$. In the smaller theory
$$
 p\star(X_7-\mathcal R U)=q\star(X_7-\mathcal R U)=0 .
$$
On restriction to the abelian jets, multiplication by $p$ is injective, even with all the exterior variables. This contradicts the [two-coefficient test](CARTAN.md#a-two-coefficient-test), which kills the entire abelian stable image and gives $-204800/3$ on the constant term of the specified $X_7$. This proves the assertion over the Laurent field. It also excludes every power of $\hbar$ times this relation from $pK+qK$ over the regular ring. The identical argument works in the classical limit with the classical kernel.

Thus the two expressions cannot agree on the overlap in the stable algebra. It has no $pq$ torsion. More generally any two expressions with finite powers of these respective denominators agreeing on the stable overlap would give a single polynomial expression by the same divisibility argument. The obstruction is already present *without inverting scalars* at any $SU(N)$ with $N\ge17$ for the two specified numerators, by stabilization through level 34. Agreement **after** scalar localization at a particular finite rank need not imply equality before localization at that rank. No uniformity assertion for unbounded denominators is needed here.

This is one test of the distinction between a rational expression on one open set and one family of local polynomial operators. It uses separate scalar patches at fixed charges. The [rational multi-graviton argument of Kibe, van Leuven and Mathieson, §§6–7](https://arxiv.org/abs/2610.22332) and [their perturbative and finite-coupling analysis, §§2–3](https://arxiv.org/abs/2612.11948) explain the role of scalar denominators and the distinction between Cartan visibility and monotonicity. Here the obstruction survives allowing loop poles as well.

## What changing the charge permits

A broader question was posed in [Choi, Choi and Kim, §3](https://arxiv.org/abs/2609.19297) for the conifold theory. Does a family of closed formulas with a uniform pattern exist when its charges can depend on the number of colours? The [orthogonal SQCD calculation](SQCD.md) separates this question from extension at a fixed charge.

* The primitive operator $\epsilon\,\bar\lambda^1_{\dot+}Q^{n-2}$ exists for every $n$. Its weight is $n$. It has a uniform construction and no fixed-weight ancestor at arbitrarily large $n$.
* Every nonzero component is torsion-free over the mesonic ring. Indeed the odd homology before taking invariants is torsion-free over the quark quotient, and the nonzero invariant scalars form a subring of that domain. Thus no nonzero polynomial in the mesons sends this component into the fixed-weight stable image. The image is even, while the product remains nonzero and odd.
* On a Higgs background the cost of descending $s$ colours is exactly $v^s$ for a fixed component. Dividing by this background is a different operation from inverting a meson of the smaller theory or the loop parameter.

Thus a nonzero class in the fixed-charge quotient alone does not exclude uniform constructions with growing charge. Nor is visibility at a generic vacuum sufficient to infer that a mesonic dressing can repair the obstruction. Here the generic vacuum still contains a photon.
