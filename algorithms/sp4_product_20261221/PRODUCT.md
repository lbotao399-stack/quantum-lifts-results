# The product and the 441 completion directions

[Prediction](REGISTRATION.md) · [Marking instructions](product.json) · [Integral identities](cycles.json) · [All dimensions](RANKS.md)

## A functional on the eleven relations

Retain the [ordered product and supercharge hypotheses](../quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md). Work in the universal trace complex $C$ with closed colour loops evaluated at eight in the symplectic formulas. Denote the finite-colour kernel by $I$. Let $Q_0$ be the classical differential and $Q_r$ the order-$r$ term of the supercharge $\mathbf Q$ in the native parameter $\hbar$. The identities for the differential and marked products hold before the finite quotient at this loop value. Indeed at any fixed coefficient only finitely many trace lengths occur. At arbitrarily large even defining dimensions these lengths are faithful, and each closed-loop coefficient is polynomial in the dimension. Specialize that polynomial identity. All operations here use the original defining trace.

In flavour-first order use $(8,3,3;0,0)_{12}$, where the subscript counts letters. [identities.py](identities.py) reconstructs the [195 Pfaffian recipes](../sp4_quantum_checkpoint_20261204/extended-rank.json), takes the eleven integral combinations in [cycles.json](cycles.json), and applies $Q_0$ and both simple raisings to every word. The eleven commuting projections have an independent minor modulo 1,000,003. Since all stable boundaries vanish on this projection and $311-116-184=11$, these are a rational basis of $H^{12}(I)$, injected into $H^{12}(C)$.

Apply $Q_1$ to a closed identity, then the [four parent return operations](../sp4_discovery_20261204/README.md#2-registered-parent-and-exact-return) in code order $(2,1),(2,0),(1,1),(1,0)$, with zero-based flavour and dot labels. Pair the result with the [55-word detector](../sp4_discovery_20261204/certificates/sp4_classical_20261204/README.md). It kills the differential of every identity at the return weight. This defines a functional on the eleven classes since $Q_1 Q_0=-Q_0 Q_1$ and the four classical odd operations together commute with $Q_0$. The order matters. There is [no assumption](../symplectic_family_20261204/README.md) that they commute individually with $Q_1$.

For the three commuting coefficients used in [cartan.py](cartan.py), encode the three singleton flavour subsets by $1,2,4$ and a subset by the sum of its codes. A space separates traces and adjacent digits list their letters in order. Prefix each of the following by three copies of the trace `11`. Let $u,v,w$ be the respective coefficients of

~~~text
22 25 45
16 22 45
11 26 46
~~~

All eleven exact evaluations give the same linear formula on the relation space,

$$
\text{detector after the return and }Q_1
=1728\,(6u-3v+w)/6 .
$$

For example on the first basis vector the left side is $1787259483989258260605919309393920$. [detector.py](detector.py) pulls the detector back through the four substitutions, then through all possible cuts, joins and reversals. [ordered.py](ordered.py) separately enumerates every forward ordered pair and includes the factor eight on an empty colour circle. The two values agree on **all 60,539** distinct input words, with 2,542 nonzero values there. [direct.py](direct.py) also expands the complete intermediate polynomials on the first and the last two basis vectors.

## Two specializations of the same product

For $P$ take [product.json](product.json) in the listed order. The labels X, Y, Z stand for the first, second and third scalar. A scalar string prescribes the polarized trace of its symmetric singles. In a marked pair the second string prescribes the Taylor translations of the first. Use ordered products of the corresponding [closed short generators](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md), with the marked factors first. Project each recipe to highest weight with the integer multiplier of [iproj](cartan.py) on its leading commuting polynomial, applying that **same** multiple of the projector to the full product. The multiplier is fixed by clearing denominators and dividing by the signed content at each raising step. This specifies the coefficients before either finite specialization. Use the same bracketing throughout, multiplying from the right.

The leading commuting polynomial $P_0$ has 1,885 terms, vanishes on four planes and has

$$
(u,v,w)=(39,-1,3),\qquad
(6u-3v+w)/6=(234+3+3)/6=40.
$$

The 95 universal product directions have diagonal rank 84 and finite symplectic rank 84 by [the two bounds](RANKS.md#products-on-four-planes). Hence the diagonal kernel equals the symplectic kernel. The displayed functional on that kernel has rank one.

For the orthogonal comparison take [the following ten relations](products.py). A scalar product of at least five even traces can be summed over distinct occupied planes by inclusion and exclusion. For the first trace multiply the remaining distinct-plane expression by it and subtract each merger with coefficient two. This two is the trace of the pair of eigenlines, since one merged factor has one trace instead of two. On four planes the expression vanishes. For every one of the 19 scalar weights used, the finite orthogonal stable dimension equals the diagonal rank. Thus the scalar relations are genuine cohomology relations there. Translating twice or distributing translations with a quadratic spectator gives nine independent leading relations at the tested weight.

At $(8,3,2;0,0)_{12}$ use the projected one-translation basis with 51 independent columns. The diagonal rank is 42, equal to the orthogonal stable image dimension. Solve for the nine-dimensional kernel over the integers and test every commuting coefficient on four planes. Translating in the third flavour and projecting gives one further independent relation. These ten directions also vanish in the symplectic quotient by its diagonal injectivity at the final weight. They all satisfy $6u-3v+w=0$. As $95-85=10$, they exhaust the orthogonal kernel. Consequently the nonzero value 40 proves $[P_0]_{SO(9)}\ne0$.

## Division by exactly one power

At eight symplectic colours write $P_0=A+Q_0 K$ in the universal complex, with $A$ a closed identity. Such $A$ exists by the exact sequence and its class in $H^{12}(I)$ is unique by injectivity. Use the full marked product $P$ with linear coefficient $P_1$. Closure gives

$$
Q_0(P_1-Q_1K)=-Q_1(P_0-Q_0K)=-Q_1 A .
$$

In the finite quotient $P-\mathbf QK$ has no constant term. The four returns and detector on the differential of its first coefficient give $-1728\cdot40=-69120$. On the [47,330-term parent](../sp4_discovery_20261204/parent_certificates/step_04_parent.jsonl.gz) the [direct re-evaluation](partners.py) gives 72. The intervening finite cohomology is one-dimensional. Therefore

$$
[P_1-Q_1 K]=-69120[O_0]/72=-960[O_0].
$$

The full incoming length-eleven source has $9389-3751-5638=0$, and any higher incoming order requires negative dots. The leading parent cannot be killed by a Laurent primitive. Removing its possible classical boundary fixes a completion with

$$
[P]_{Sp(4)}=-960\,\hbar[O_0+\hbar O_1+\hbar^2 O_2].
$$

This calculation fixes the class of the first coefficient without requiring a choice of contact representative for $P_1$. The relation uses the actual closed marked product. Arbitrary solutions of a first-order Ward equation alone would not specify a quantum product.

## All homogeneous completions

Fix the leading parent $O_0$ and the [native homogeneous grading](../sp4_quantum_checkpoint_20261204/SURVIVAL_PROOF.md). At the next two positions the dimensions are

$$
\begin{aligned}
(6,1,1;2,2)_{10}&:\quad 25785-14853-10491=441,\\
(5,0,0;3,3)_9&:\quad 2870-1672-1198=0 .
\end{aligned}
$$

At order three the second and third flavour counts are negative. For the difference of any two completions the linear coefficient is a classical cycle. All 441 classes are generated by the protected products with independent four-plane coefficients. Subtract their closed completions with the appropriate power of $\hbar$ and subtract a quantum boundary lifting the remaining classical boundary. The only remaining coefficient is closed in the zero-dimensional second row and is removed in the same way. Conversely none of the 441 leading directions becomes a boundary. The [Cartan image theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) annihilates every incoming image, while those directions are independent on the Cartan. This gives exactly 441 parameters modulo boundaries. After adjoining $\hbar^{-1}$ the product equation and these 441 directions exhaust the completion fibre.
