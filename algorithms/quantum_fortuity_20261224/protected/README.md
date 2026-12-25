# Broken flavour currents and four-colour BPS operators

[Definition](../README.md) · [Operators](OPERATOR.md) · [Proof for every symmetric cubic](PROOF.md) · [Complete counts](PENCIL.md) · [Restored currents](WALL.md) · [Physical test](PHYSICAL.md) · [Replay](CHECKS.md)

Take four-dimensional $\mathcal N=1$ gauge theory with colour $SU(4)$ and three adjoint chiral multiplets. Write $X,Y,Z$ for the antichiral scalars. Allow **any symmetric cubic** $\bar W$, using the defining trace with its three scalar positions symmetrized. Work in the ordered holomorphic complex at
$$
 (E,J_L,J_R,r)=(11/2,1/2,0,-3),\qquad j=2(E+J_L)=12,\qquad \mathsf C=-1 .
$$
Here $E$ is radial energy, $J_L$ the highest left spin component, $J_R$ the right spin and $r(Q_\alpha)=-1$ fixes the charge. The symmetry $\mathsf C$ transposes matter and gives negative transpose on the gauge antifield and ghost. For cubics without a conformal realization these are gradings of the complex.

## The result

Identify a symmetrized trace cubic with its polynomial in three commuting flavour variables. Let $L$ be a linear infinitesimal change of these variables and $L\bar W$ its action by the product rule. Use the [same-charge rank comparison](../TRACE.md) through trace families regular in colour. At the quantum step remove state torsion and allow division by the loop parameter $\hbar$.

| Quotient by the higher-colour image | Isomorphic space in the ordered flavour basis |
|---|---|
| Tree | $\{L\bar W:L\in\mathfrak{gl}_3\}$ |
| Quantum | $\{L\bar W:L\in\mathfrak{sl}_3\}$ |

The first line allows all linear changes. The second requires zero trace. **Every outside direction is primitive** in this sector. Proper products and translations contribute zero to both quotients. The isomorphism uses the ordered flavour volume form. Under a general change of basis the scalar identity carries one additional determinant factor.

For traceless $L$, the ordinary flavour current has variation $L\bar W$ up to the common tree factor. A [quartic change of scalar matrices](OPERATOR.md) has variation given by the **same cubic** inserted in the four-colour characteristic equation. This variation vanishes at four colours for every $L$. It vanishes before imposing the identity exactly for a symmetry of the cubic. The [two-gaugino Jacobian](PROOF.md#the-trace-of-the-change-of-variables) is what singles out the traceless changes.

## A flavour symmetry can change extension without removing a state

Use the [Leigh–Strassler convention](../LEIGH.md) at $q=-1$,
$$
 \bar W_h=\operatorname{Tr}(XYZ+XZY)+\tfrac h3\operatorname{Tr}(X^3+Y^3+Z^3).
$$
Also include the separate pure sum of cubes. On this pencil the quotient is the tangent space to the complexified $SU(3)$ flavour orbit. There is one primitive direction per broken complex generator. These infinitesimal changes are flavour redefinitions of the potential. Counting inequivalent marginal couplings would instead quotient them out.

| Cubic | Four colours | Extending | Outside at tree level | Outside after loops | Primitive outside |
|---|---:|---:|---:|---:|---:|
| $h(h^3+8)\ne0$ or pure cubes | 70 | 62 | 9 | 8 | **8** |
| $h(h^3+8)=0$ | 70 | 64 | 7 | 6 | **6** |

The first two counts are quantum and include translations. The [full calculation](PENCIL.md) includes the flavour-invariant sector. A traceful candidate there fails at first order. At pure cubes a second first-order image is independent of the first.

At $h=0$ the current $\operatorname{Tr}(XA-YB)$ is restored, with $A,B$ the [trace-dual fermions](../CUBIC.md#the-operator). Its corresponding level-twelve state still exists at four colours and has acquired a higher-colour ancestor. The [operator equations](WALL.md) exhibit the ancestor, the current product and the scalar partner. This variation in $h$ is independent of loop order.

The [symmetry-resolved index](PHYSICAL.md) forces all 64 four-colour fermions in the eight nontrivial characters under the stated weak spectral assumptions. With an appropriate physical rank and product comparison it forces at least eight or six primitive directions. The distinction between this bound and the exact ordered result is essential.

For a case where a higher-colour ancestor first fails at **second** order in $\hbar$, see the [invariant four-colour example at level 18](../discrete/README.md#a-two-loop-example).
