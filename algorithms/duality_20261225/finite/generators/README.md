# Parent products that become generators at both signed ends

[Question](../../SCALAR_GAUGING_TEST.md) · [First example](../README.md) · [Rotations and doublets](PROOF.md) · [All 49 projections](levels.csv) · [Checks](checks.txt)

Consider the [finite flavour gaugings](../README.md#the-local-comparison) of the four-dimensional $\mathcal N=4$ theories with $SO(9)$ and $Sp(4)=USp(8)$. Start with the ten level-30 components and **all** their parent scalar multiples. Keep invariants and take their image modulo the classes from stable colour, all products of positive-level daughter states and total holomorphic spacetime derivatives. Use the ordered perturbative cohomology after Laurent division.

The following generator counts in that image are exact and the same on both sides. No assumption of S-duality is used. A repeated level gives the indicated number of independent classes.

| Gauging | Supersymmetry | Levels with multiplicities | Total |
|---|---:|---|---:|
| Tetrahedral rotations | $\mathcal N=1$ | 30, 34 twice, 38 twice | 5 |
| Octahedral rotations | $\mathcal N=1$ | 34, 38, 42 | 3 |
| Icosahedral rotations | $\mathcal N=1$ | 38, 46, 54 | 3 |
| Binary tetrahedral | $\mathcal N=2$ | 30, 34, 38 twice, 42 three times, 46, 50 twice | 10 |
| Binary octahedral | $\mathcal N=2$ | 30, 34, 42 twice, 46, 50 twice, 54, 62 twice | 10 |
| Binary icosahedral | $\mathcal N=2$ | 30, 34, 50 twice, 54, 66 twice, 70, 86 twice | 10 |

A generator here is a nonzero class in the stated quotient. This counts just the image of this family. No quotient by general supersymmetry descendants is taken. At every level above 30 the displayed operators are **composites before gauging**. For cyclic and dihedral groups the highest level is unbounded as the group order varies.

## Why arbitrary daughter products are covered

Let $V$ be the parent flavour triplet. Write $P_4(v^3)$ for the level-30 primitive polarized along $v\in V$. Separate a single eigenvalue plane, retain just the triple of free undifferentiated scalars, and [restrict to the interacting rank-three theory](../../scalar/README.md#a-coefficient-that-detects-products-at-every-rank). Use the corrected restriction including all contact terms. For a state $U$ read two polynomials.

* The interacting identity coefficient is a scalar polynomial $s(U)$.
* In interacting level 26, project to the first unmarked triplet $P_3$. Its coefficient is a vector polynomial $p(U)$.

The fourth determinant power on this triplet is trivial under the flavour group. Free degree $d$ costs $2d$ levels. The independent plane sign makes $d$ even. At $p(U)$ the level and spins are
$$
 j=26+2d,\qquad (J_L,J_R)=(1,0),\qquad E=12+d .
$$
The [two restriction identities](../../../centralizer_20261222/RANK.md#products-and-divisibility) and the [tensor product over simple factors](../../../centralizer_20261222/FACTORS.md) imply
$$
 s(UU')=s(U)s(U'),\qquad p(UU')=s(U)p(U')+p(U)s(U').
$$
Indeed two positive interacting levels summing to 26 are both below the first unmarked level. Their product is marked. Taking the projection after any Laurent divisions is legitimate since these operations are linear over the Laurent field. Marked classes have $p=0$.

A spacetime derivative also has $p=0$. Total holomorphic translation commutes with the corrected map. In the [construction](../../../centralizer_20261222/CHAIN.md#solving-the-map-equation) it commutes with constant scalar translation, with the classical split and the ordered kernels, and with the contraction on the odd coordinates, which is independent of the dotted variables. The recursion therefore intertwines it term by term. On the free plane the derivative introduces a discarded jet. A derivative on the interacting factor reaching level 26 comes from a lower level, hence is marked.

Use $S^d V$ for polynomials of degree $d$ on the free triplet, retaining the polarization convention. Before gauging the **entire image** of $p$ is
$$
 \begin{aligned}
 d=0 &: \quad 0,\\
 d=2 &: \quad S^3 V\longrightarrow V\otimes S^2V,\qquad v^3\longmapsto v\otimes v^2,\\
 d\ge4,\ d\ \text{even} &: \quad V\otimes S^d V .
 \end{aligned}
$$
In fact the [full counts](../../level34/data/levels.csv) give zero outside below 30 and exactly ten at 30. At degree two the arrow is one third of the gradient with a common nonzero restriction factor. At higher degrees the [orthogonal](../../scalar/dressing/orthogonal/README.md) and [symplectic](../../scalar/dressing/README.md) calculations make $p$ an isomorphism on the parent scalar module in the unmarked quotient. Those calculations also rule out any extra part supported at the scalar origin.

For an explicit preimage write $L(u^r)$ for the defining scalar trace of even degree $r$ and use polarization in its inputs. For $d\ge4$ the following product combination has coefficient $v\otimes u^d$ up to the common nonzero primitive factor and defining-trace factor two:
$$
 3 P_4(vu^2)L(u^{d-2})-2 P_4(u^3)L(vu^{d-3}).
$$
Indeed $3P_4(vu^2)$ gives $v\otimes u^2+2u\otimes vu$. The pure powers span. Average any preimage for invariant output. This gives local representatives for the vector polynomials in the [classification](PROOF.md).

Let $\Gamma$ be the gauged group and $A$ the even invariant polynomials on the free triplet. All of $A$ occurs as $s$ on invariant scalar recipes, by polarizing even traces and averaging. Write $A_+$ for its positive-degree part. Let $M$ be the invariants in the displayed image of $p$. The product formula bounds the projected decomposables by $A_+M$. Conversely every element of $A_+M$ comes from invariant factors, one a scalar and one in the parent scalar module. Their product remains in that module modulo marked expressions. Since $p$ is injective there, subtracting these products leaves a marked class. Exact averaging makes it marked in the daughter. This proves that the desired space is precisely
$$
 M/A_+M .
$$
The proof allows unknown states at arbitrarily high levels in either factor. It also explains why counting invariant factors before taking parent products can miss generators.

## All orders of the cyclic and dihedral groups

In the polynomial below an exponent is the **free scalar degree** $d$, hence the corresponding level is $26+2d$. Add coefficients when powers coincide. The cyclic action has eigenvalues $\zeta,\zeta^{-1},1$ with $\zeta$ a primitive $n$th root. The rotation dihedral group $D_n$ has order $2n$ and the binary group $2D_n$ order $4n$.

| Group | Generator polynomial |
|---|---|
| Trivial | $10t^2$ |
| $C_2$ | $4t^2+6t^4$ |
| $C_n$, even $n\ge4$ | $2t^2+3t^4+4t^n$ |
| $C_n$, odd $n\ge3$ | $2t^2+3t^4+2t^{n-1}+4t^{n+1}+2t^{2n}$ |
| $D_2$ | $t^2+6t^4$ |
| $D_n$, even $n\ge4$ | $2t^4+2t^n+t^{n+2}$ |
| $D_n$, odd $n\ge3$ | $2t^4+t^{n-1}+2t^{n+1}+t^{2n}$ |
| $2D_n$, $n\ge2$ | $t^2+t^4+2(t^a+t^b+t^h)+t^{a+2}+t^{b+2}$ with $(a,b,h)=(4,2n,2n+2)$ |

For example, in every odd $D_n$ one new generator occurs at $26+4n$. The rotation group $D_3$ of order six already has generators above 34 although its first primitive survives at 30.

## Checks

From this directory run Python 3.11 or later with python-flint, SymPy and assertions enabled.

~~~sh
python3 -B counts.py | diff -u levels.csv -
python3 -B ranks.py
python3 -B molien.py
python3 -B rotations.py
~~~

[ranks.py](ranks.py) enumerates the invariant scalar and vector monomials independently of the classification, then row-reduces products over the rationals for the cyclic, dihedral, binary dihedral and tetrahedral projections. [molien.py](molien.py) checks rational character identities and the two Jacobians. [rotations.py](rotations.py) builds six finite matrix groups, checks their orders, solves for their fixed polynomials and counts products in a splitting field modulo $1\,000\,081$. These modular results are checks on the characteristic-zero proof. The [output](checks.txt) includes every even degree up to 34 in the binary icosahedral test.
