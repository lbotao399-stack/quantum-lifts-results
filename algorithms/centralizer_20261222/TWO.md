# The second correction cannot vanish

[Prediction](TEST.md) · [Map equation](CHAIN.md#solving-the-map-equation) · [Matrix calculation](two.py)

Use the invariant form $\kappa$, the [divided letters](../g2_d2_20261219/KERNEL.md#two-interactions) and flavour order $0,1,2$. Suppress the two zero dotted degrees on input. In
$$
O=\kappa(\Psi_{\{1,2\}},\Psi_{\{0,2\}})
  \kappa(\Psi_{\{0,1\}},\Psi_{\{0\}})
$$
take the coefficient of the two odd output letters with dotted degrees $(2,0),(0,2)$ and empty flavour set, in this order, followed by the undifferentiated scalar of flavour $0$. Denote their colour variations by $U,V,Z$ respectively, all in the retained simple algebra. Six odd slots must be consumed. Only the first three inputs can participate.

For a permutation $\sigma$ of these inputs the coefficient of the ordered product of the six odd differences is $-\mathrm{sgn}(\sigma)$. Indeed multiplying the three differences along each of the two path edges gives $-1$ in the identity order, and each of the three reduced incidence determinants changes by the sign. Interchanging the odd input letters supplies $\mathrm{sgn}(\sigma)$. With the reversal weight and [ordered integral](../n4_d2_20261219/WARD.md#the-ordered-integral), each labelled path carries
$$
-\frac12\left(-4\int_0^1 t_1\,dt_1
\int_0^1t_2\,dt_2\int_0^1 t_4(1-t_4)\,dt_4\right)=\frac1{12}.
$$

Take a basis $e_i$ and the $\kappa$-dual vectors $e^i$ under the given metric. For $R_X U=[U,X]$ write $C_{\rm ad}$ for the scalar in $R_{e^i}R_{e_i}=C_{\rm ad}\,\mathrm{id}$ on the simple algebra. The two dual colours from the first pairing occur together in four paths. For the other two,
$$
C_{\rm ad} R_Z
=[R_{e^i},[R_{e_i},R_Z]]
=2 C_{\rm ad} R_Z-2R_{e^i}R_ZR_{e_i}.
$$
Here the right adjoints have $[R_X,R_Y]=-R_{[X,Y]}$, giving two minus signs in the double bracket. The resulting operator is skew for the metric. The exchanged output therefore has the same sign after commuting the two odd letters. The two factorial coefficients give $4+4$. The result is
$$
\frac{8}{12}\left(4+\frac22\right)C_{\rm ad}\,\kappa([U,Z],V)
=\frac{10}{3}C_{\rm ad}\,\kappa([U,Z],V).
$$
Changing the units of the form cancels between the inverse form in $C_{\rm ad}$ and $\kappa$.

In defining trace units the respective Casimirs for $SO(N),Sp(r),SU(N)$ are $N-2,2(r+1),2N$. Indeed take the quadratic trace of the diagonal adjoint action in the exterior square, symmetric square and endomorphisms of the defining space. For eigenvalues $x_i$ of sum zero the sum of $(x_i+x_j)^2$ over ordered pairs is twice the dimension times the quadratic trace. Subtract or add the diagonal contribution $4\operatorname{Tr}(X^2)$ and halve. For endomorphisms use $(x_i-x_j)^2$ and drop the zero singlet. Polarization gives the three trace ratios.

For matrix units $E_{ij}$ use the skew differences in positions $12,23,13$ for $SO$, the traceless blocks $A,-A^{\mathsf T}$ for $Sp$ with $A=E_{12},E_{23},E_{31}$, and those three units for $SU$, in the order $U,Z,V$. With $\rho$ ordinary restriction to the centralizer and a prime denoting its charge, the exact components are

| Restriction to the simple block | $\operatorname{Tr}([U,Z]V)$ | $\rho Q_2 O$ | $Q'_2\rho O$ | Difference |
|---|---:|---:|---:|---:|
| $SO(9)\to SO(7)$ | $-2$ | $-140/3$ | $-100/3$ | $-40/3$ |
| $Sp(4)\to Sp(3)$ | $2$ | $200/3$ | $160/3$ | $40/3$ |
| $SU(4)\to SU(3)$ | $1$ | $80/3$ | $20$ | $20/3$ |

The central line has zero adjoint action. [The exact matrix test](two.py) checks every dual pairing, every basis Casimir and all six nested brackets with both output orders.

In fluctuations about $t\theta_1 J$, the positive charges are independent of $t$. If $R_1$ has strictly negative powers of $t$ then
$$
[t^0]\big(\rho Q_2-Q'_2\rho+R_1Q_1-Q'_1R_1\big)
=\rho Q_2-Q'_2\rho\ne0 .
$$
Thus $R_2$ is necessary in the shifted map equation. This test uses a cochain. For an induced second differential see the [independent $G_2$ cycle and quotient calculation](../g2_d2_20261219/README.md).
