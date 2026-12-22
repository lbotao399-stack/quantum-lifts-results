# Removing a quadratic trace through the first quantum order

[All-order extension](../../centralizer_20261222/RANK.md) · [Application to the missing relation](README.md#the-last-relation) · [Classical deletion](../../sp_product_family_20261221/DELETION.md) · [Signs of the ordered action](../../n4_d2_20261219/WARD.md#the-ordered-integral)

Use the same defining trace and inherited invariant pairing when removing a plane in either $SO(2r+1)$ or $Sp(r)$. If the two pairings are expressed in different units, the first charge and first marked coefficient both acquire the same nonzero factor. Only exactness is compared here.

For a marked polynomial $P=P_0+\hbar P_1+\cdots$ of even initial length, suppose in the finite relative complex
$$
P_0=Q_0 K,\qquad P_1=Q_1 K+Q_0 L .
$$
Then the quadratic deletion of the marked input has the same two properties at rank $r-1$. The first property alone passes down by ordinary block restriction. For the second one must account for the pair of contracted off-diagonal letters.

## A correction to restriction

First work with the constant ghost as in the [nilpotence proof](../../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map). Write $Q_i'$ for the lower-rank operators. With $J$ supported on the removed plane and eigenvalues $1,-1$ there, use the substitution $\rho$ on the odd generating series at Taylor argument $Z$,
$$
\rho\Psi(Z)=\Psi'(Z)+t\eta J,\qquad \eta=\theta_1 .
$$
Here $t$ is the scalar eigenvalue and the odd coordinates are numbered $0,1,2$. Since $J$ centralizes the smaller algebra and $\eta^2=0$, $\rho Q_0=Q_0'\rho$. The centralizer of $J$ is the smaller algebra plus the line spanned by $J$.

The difference $F=\rho Q_1-Q_1'\rho$ is a sum over pairs of input letters, applying $\rho$ to spectators. Its kernel on colour tests $X,Y$ at $Z_1,Z_2$ has three properties.

1. It is divisible by the product of the three odd differences. This is the [two-input kernel](../../n4_d2_20261219/WARD.md#the-ordered-integral) before taking any coefficients. Each output carries a dotted derivative, so the pair kernel is independent of $t$.
2. For two tests in the centralizer the smaller-algebra contractions agree. An input on the central line gives zero because its bracket with either differentiated output vanishes. For the other tests invariance under $J$ requires opposite nonzero eigenvalues of its adjoint action.
3. For a homogeneous map $B$ with parity $|B|$, let $D B=Q_0'B-(-1)^{|B|}B Q_0$. The two anticommutators give $D F=0$.

Consider pair kernels supported on opposite nonzero eigenvalues and divisible by
$$
W=(\theta_{1,0}-\theta_{2,0})(\theta_{1,2}-\theta_{2,2}),
$$
with vertex index first. Extend each to products by the signed sum on a selected pair and restriction on the other inputs. This space is a complex for $D$. On spectators the two split operations cancel. A split followed by testing both children contributes zero since the arguments coincide and $W$ vanishes. Testing one child brings down the restricted field at that endpoint. Its bracket preserves the eigenvalue and multiplication preserves the factor $W$.

On $[J,X]=\lambda X$, $[J,Y]=-\lambda Y$, the differential on this space is
$$
D=t\,\lambda(\eta_1-\eta_2)+D_0 ,
$$
where $D_0$ is independent of $t$. Indeed for the test $\Psi_X=\kappa(X,\Psi)$ the linear part of the split with one background field is $-\lambda t\eta\,\Psi_X$. The two terms on the product give $-\lambda t(\eta_1-\eta_2)$ before applying $B$. Moving the odd difference through $B$ cancels the parity sign in $D$. Use the left derivative
$$
s=\lambda^{-1}\partial_{\eta_1},\qquad
s\,\lambda(\eta_1-\eta_2)+\lambda(\eta_1-\eta_2)s=1 .
$$
This retains $W$. One can choose the positive eigenvalue first and extend by graded exchange. Equivalently average the two exchanged contractions.

Construct an even pair map $H$ in descending powers of $t$. If a closed remainder has highest term $t^k R_k$, then $\lambda(\eta_1-\eta_2)R_k=0$. Subtracting $D(t^{k-1}sR_k)$ cancels this term. Since $D^2=0$ the new remainder is closed. Start with $F$ and $k=0$. The resulting series in $t^{-1}$ obeys
$$
D H=F,\qquad
(Q_0'+\hbar Q_1')(\rho+\hbar H)
=(\rho+\hbar H)(Q_0+\hbar Q_1)\pmod{\hbar^2}.
$$
The maximal positive degree in the spectator factors is bounded by their number. Every coefficient used below is a finite sum. The maps are equivariant under the smaller group. The initial kernel contains no constant ghost. At each step the undifferentiated ghost part of $D_0$ is the simultaneous infinitesimal action on outputs minus the two input actions, zero by equivariance. The contraction $s$ acts on the argument variables only. Thus this construction applies to the relative complex.

## Effect on protected inputs

On a product of polarized symmetric traces and their simultaneous translations, $H P_0=0$. A trace with just one noncentral-weight insertion vanishes by invariance under $J$. On a single trace polarize its symmetric slots from one repeated direction in $d\Psi$. The two contracted slots can kill $W$ at equal arguments only by removing both of its factors. The alternating evaluation in flavours $0,2$ on the repeated direction is zero. With odd direction components use auxiliary exterior parameters as in [ordinary polarization](../../g2_d2_20261219/KERNEL.md#signs-and-ordinary-polarization). Simultaneous translation differentiates the zero identity at the common argument. The same reasoning gives $F P_0=0$ already by counting three differences against two derivatives.

It follows that
$$
\rho P_1=Q_1'\rho K+Q_0'(\rho L+H K).
$$
Take the coefficient of $t^2$. Only a whole quadratic trace of the selected scalar can give this term in $P_0$. The factor from the plane is two. Thus $[t^2]\rho P_0$ is twice the [quadratic deletion](../../sp_product_family_20261221/DELETION.md#descent-and-highest-weight) in the free trace labels, with the induced Leibniz rule on products.

To identify the first coefficient, use the [universal trace complex](../REMAINDERS.md#the-first-coefficient). Before finite evaluation, $Q_0'[t^2]\rho P_1=-Q_1'[t^2]\rho P_0$ by $F P_0=0$. Indeed the identity holds at arbitrarily large defining dimensions and the closed colour loops give polynomial coefficients in that dimension. Thus the difference from the first marked coefficient of the deleted input is a universal split cycle. Its length is the original even length minus three. Universal cohomology is generated by even hooks, so the difference is a split boundary. Specialize this boundary and divide both equations by two. This proves the claimed deletion rule, including for dotted inputs.

The correction $H$ is essential to the argument. Interchanging the raw derivative and $Q_1$ on an arbitrary word would omit the [contact terms](../../sp_product_family_20261221/CONTACTS.md#deleting-before-or-after-the-pair).
