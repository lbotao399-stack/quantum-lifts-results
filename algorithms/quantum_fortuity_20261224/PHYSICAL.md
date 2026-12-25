# What the two-loop calculations measure in radial quantization

[The two signs](PAIR.md) · [Closure without pairing](CLOSURE.md) · [Leigh–Strassler index bounds](INDEX.md) · [A surviving composite with a lifting factor](BIRTH.md) · [The product at 32](ONE_STEP.md#the-double-zero) · [Product ranks near the cusp](CUSP.md) · [Scope of the definition](RANK.md)

## A second differential and the sixth power of the coupling

Work on gauge singlets at the weak cusp. Use the [physical letter and radial dictionary](../su3_primary_20261220/CHANNEL.md#complete-cochains), the [unitary, local normal product and current assumptions](../g2_current_20261220/CURRENT.md) and the [comparison on all jets](../n4_current_20261221/README.md). This section is conditional on those physical inputs. Keep $Q=Q^4_-$ and the original Yang–Mills coupling $g_{\rm YM}$. The positive radial bound is
$$
 2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3 .
$$
Here $E$ is the energy, $J_L$ the left spin component and $R_i$ the three internal charges. Write $s$ for the change of **each** dotted count. For the divided charge $q=(4\pi/g_{\rm YM})Q$ one has
$$
 q=Q_0-\frac{i g_{\rm YM}}{8\pi} Q_1
   +g_{\rm YM}^2\left(-\frac{Q_2}{64\pi^2}+[g_{\rm YM}^2,s=0]q\right)
   +O(g_{\rm YM}^3).
$$
The bracket extracts a coefficient. The $Q_i$ are the ordered kernels with the supplied invariant form. For a connected residue with $r$ inputs and $t$ outputs at power $m$ in the **undivided** charge, $r-t=s-1$, $r+t\le m+2$ and $r+t\equiv m\bmod 2$. At $m=2$ the negative possibility is one to three, forbidden by the loss of dotted spin from a single input. At $m=3$ the negative possibility fails the same test. A first-order spectator is zero and a second-order spectator preserves length. Thus the unknown term in the display cannot enter the projection adding two of each dot.

Use the [factored three-colour source $U$](../su3_edge_20261224/README.md) at $j=72$, with three flavour counts, two dotted orders and the letter number as subscript,
$$
 (20,8,8;0,0)_{23}\longrightarrow (18,6,6;2,2)_{22}.
$$
Choose $X$ in the first shifted sector with $Q_0X=-Q_1U$. Project to the second page $E_2$, the cohomology of the first induced differential on $H(Q_0)$. In the indicated component,
$$
 \begin{aligned}
 &[g_{\rm YM}^3,s=2]\,
 Q\left(U-\frac{i g_{\rm YM}}{8\pi}X\right)
       =-\frac{Q_2U+Q_1X}{256\pi^3},\\
 &Q_0Q_2U=-Q_1^2U\ne0,\qquad
 \Lambda Q_2U=0,\qquad \Lambda Q_1X=17\,836\,277\,760 .
 \end{aligned}
$$
Here $\Lambda$ is the [coefficient test](../su3_collision_20261224/REVIEW.md#two-equations-in-three-colours) in the original fundamental trace. The two terms give a closed sum. Its class is independent of the first correction. Indeed the order-one map has only shift one, so its images form a direct sum by dotted degrees. Any first homogeneous addition changes the projected answer by an image of that map. There is no first incoming image at zero dots.

The [two invariant graph reductions](../g2_current_20261220/README.md#the-full-first-page-freedom) identify this cochain calculation with the leading physical matrix after eliminating the first pairs. To see why harmonic representatives are unnecessary, subtract the full charge on a primitive to change the leading representative. Projecting a residual beginning in order two of $q$ to the first graph takes its leading classical harmonic projection. The order-one change in the source on that graph contributes only a first image on the second graph. In particular a regular frame change cannot remove the displayed class.

In the full physical matrix, restrict the **source** on $E_2$ to this zero-dot subspace, allowing all target lengths. The outgoing rank is exactly one. Its lower bound follows from the projection above. For the upper bound use the [847 protected products](PAIR.md#every-compatible-even-component-is-already-stable) and the [90 independent leading products](../su3_residue_20261224/RANK.md#two-three-colour-inputs-for-all-90-classes). The two extra factors at levels 30 and 32 have [closed physical continuations](../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts) through the required order. Their centralizer translates are closed too. Insert each list of factors at distinct points. By the [separated Ward identity](../su3_primary_20261220/WARD.md#two-separated-ward-tests) the resulting functionals annihilate the image of the radial adjoint. Their limits give the free pairings with the ordinary products. On the second graph these are still independent since none of the leading zero-dot columns is a first image. Hence the leading outgoing matrix kills at least $847+90=937$ of the $938$ columns. This does not count incoming higher differentials from other dotted sectors in the physical theory.

Let $D$ be the coefficient of $g_{\rm YM}^3$ in $Q$ on this second graph, with **all** charge partners retained. The coefficient of $g_{\rm YM}^6$ in the radial bound there is $2(DD^\dagger+D^\dagger D)$, with the limiting radial adjoint. For each nonzero singular value $\sigma$ of $D$, nilpotence gives a pair with leading positive coefficient $2\sigma^2$. For example, on the relevant charge blocks the largest coefficient is at least
$$
 \frac{\|[Q_2 U+Q_1X]\|_{E_2}^{\,2}}{32768\,\pi^6\,\|[U]\|_{E_2}^{\,2}}>0 .
$$
Different lengths at the cusp are orthogonal and the first harmonic projection respects them. This justifies the lower bound from one output projection. It is not a claim that the particular polynomial $U$ diagonalizes the radial Hamiltonian.

The [common flavour directions](../collision_multiplets_20261224/FLAVOUR.md#the-common-flavour-direction) supply at least $\binom{14}{2}=91$ such pairs across weights. Under the [finite gauging](GAUGING.md) the even monomials in the two sign-changing flavours give at least $1+3+5+7+9+11+13=49$ pairs. Here “two-loop” labels the second induced obstruction of the divided charge. The energy shift starts at power six in $g_{\rm YM}$.


## An order-two zero of the physical product

This comparison uses an extra hypothesis about local operators. It can be formulated without assuming equality of physical and holomorphic multiplications.

Use the [short-operator sphere product, equations (2.28)–(2.35) of Kibe, van Leuven and Mathieson](https://arxiv.org/abs/2612.11948) at a weak end. For a **fixed list** of trace expressions require an expansion of its closed products **before** harmonic projection, in the same homogeneous local normal products as the charge. Through order two assume the following.

* Keep the component at the sum of the engineering dimensions, including mixing with all lengths. It represents the short product on the small graph. Its leading cochain is the ordinary product up to a split boundary.
* Use a common colour-tensor prescription, valid at the indicated finite dimension and at all sufficiently large dimensions of that family. Its coefficients before the trace quotient are rational in the defining dimension and regular at the dimension under study. The divided current has this property on arbitrary singlets too. Specialization commutes with the current. The current identity on each closed product holds in this prescription.

These are conditions on the weak expansion of a finite set of separated insertions. Wick contractions, vertex colour factors and unnormalized defining traces use precisely these colour operations. In the orthogonal and symplectic families a closed defining loop contributes the dimension, with the symplectic pairing sign. In $SU(N)$ the traceless completeness tensor also uses $1/N$. The normal-product inverse with leading identity preserves regularity coefficient by coefficient. Projecting at each rank with the inverse of a **finite-rank trace Gram matrix** need not have this property. We make the preprojection hypothesis explicit, including the operator matching and subtraction. The rank argument below does not construct the four-dimensional quantum field theory.

### Why only the current enters

Let $C$ be the universal trace complex at the selected value of the closed-loop parameter, $I$ its ideal of finite identities and $C/I$ the actual cochains. At sufficiently large defining dimension traces in the relevant tensor degrees are independent, modulo the universal symmetries. Thus the identities for the current and the closed product cochains hold in $C$ by rational continuation. In particular the leading differential in $C$ is $Q_0$, and the first correction is $-iQ_1/(8\pi)$. The second correction has component $-Q_2/(64\pi^2)$ at shift two. This step uses the current comparison at arbitrarily large ranks, even for an input which is identically zero after finite evaluation.

For readability in this calculation let $c=-i/(8\pi)$, the existing current coefficient. Take a classical universal product relation represented by a cycle $A_0\in I$. Every such class comes from ordinary products by stable cohomology. Use its closed physical combination $P$ in $C$ and subtract the divided charge on a primitive so $P_0=A_0$. Here $P_m$ is the coefficient of $g_{\rm YM}^m$. In $C/I$, $P_1$ is closed. Under the connecting map of $0\to I\to C\to C/I\to0$,
$$
 [P_1]\longmapsto [Q_0P_1]=-c[Q_1A_0].
$$
Equivalently the difference between $P_1$ and $c$ times the formal first correction is closed **in $C$**. Its finite image is already a leading product. This proves the first comparison modulo leading products, including the projections away from first state pairs. In particular it gives the [6,731 first-order gains for $Sp(4)$](../so9_sp4_marked_20261221/data/gains.csv) and the [positive-sign singlet at $SU(3)$ level 36](../su_quantum_20261221/singlet/README.md). The latter can be compared by subtracting the same universal primitive at the start of both constructions. It does not require the sign of the removed state pair to be changed.

At $SO(9)$ take the [two orthogonal relations](../so9_sp4_marked_20261221/REMAINDERS.md#the-second-coefficient) at $FEE_{14}$ and $EEEA_{14}$. In this notation letters denote row lengths starting with $A=1$, and subscripts count field letters. Solve
$$
 Q_0 A_1=-Q_1A_0,\qquad A_1\in I .
$$
Since $Q_0(P_1-cA_1)=0$ in $C$, subtract $g_{\rm YM}$ times a combination of closed products and a full boundary with that leading coefficient. Such a combination exists by the universal classical calculation. We now have $P_0=A_0,\ P_1=cA_1$. Both vanish at finite rank before projection. Therefore the finite $P_2$ is a cycle, and its component with two more of each dot has connecting class
$$
 [Q_0(P_2)_{s=2}]
  =-c^2[Q_2 A_0+Q_1 A_1]
  =\frac{1}{64\pi^2}[Q_1A_1].
$$
The last equality uses the five-slot bound on $A_0$. In particular the unknown shift-zero current at order two drops out of this calculation. The [finite test](ONE_STEP.md#the-double-zero) kills all first-image ambiguity. The leading class of the finite $P_2$ on the surviving graph is its projection modulo the first pairs. No singular change of the output frame is used.

The moduli of the resulting minors have no direct interpretation as energy coefficients. Their nonvanishing gives **at least** 23 independent columns with first new component at order $g_{\rm YM}^2$, namely three at level 32 and twenty at 33. All these columns test the same two-dot change at a given physical level. All first-order gains vanish in this family through 33. Indeed [all orthogonal harmonic lengths here are even](../so9_window_20261221/README.md). With the canonical simultaneous sign change of all fields and $g_{\rm YM}$, the protected recipe inputs are even. The invariant graphs can be taken equivariant under this sign change, since each graph is uniquely determined by its limiting summand and the radial bound. Thus the map between these two even frames has no odd power. Equivalently remove a first hit from a leading product by the divided graph charge on its first preimage. The next correction has odd length and projects to zero. This also treats leading relations created by first hits.

The [independent upper bound](CUSP.md) turns the 23 and 6,731 lower bounds into equalities under the conditions there. A double zero gives a singular value of order $g_{\rm YM}^2$ for the product map in nonsingular frames, and an eigenvalue of order $g_{\rm YM}^4$ for its Gram matrix. It leaves the energy on the BPS bound. The sixth power in the previous calculation belongs to a pair that leaves the bound.

## A test using two-point functions alone

At a fixed physical coupling and fixed charges, take any maximal independent list of the protected product states in the chosen comparison. Let $G$ be their radial Gram matrix and $G_x$ its enlargement by a particular BPS state $x$. The coefficient column $b$ contains the inner products of the list with $x$. Positivity and block elimination give
$$
 \frac{\det G_x}{\det G}
 =\langle x,x\rangle-b^\dagger G^{-1}b
 =\min_{y\ \text{in the product span}}\langle x-y,x-y\rangle .
$$
With no product states the denominator is one. The quotient coset is nonzero exactly when this number is positive. A change of basis of the list cancels from the ratio. Adding a product to $x$ does not change it. The test uses the full product image specified in the comparison, including descendants. Taking only the products which were independent at zero coupling can miss a direction.

In particular, let a further product have orthogonal remainder $g_{\rm YM}^2 x$ to leading order in a nonsingular state frame, with $x$ a nonzero limiting vector. The leading coefficient of its enlarged determinant divided by the previous determinant is $\langle x,x\rangle$ at power four. Keeping this additional column at nonzero coupling removes its entire direction from the quotient. No state needs to move off the BPS bound. In contrast, a state with a nonzero supercharge obstruction is absent from the physical BPS space on which the Gram test is performed.
