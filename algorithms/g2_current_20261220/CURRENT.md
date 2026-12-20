# Which physical current coefficients enter the second obstruction?

Use the [massless physical letters](../su3_primary_20261220/CHANNEL.md#complete-cochains) with the supplied compact invariant form $\kappa$ of $G_2$. Use the canonical coupling $g_{\rm YM}$ in that same action. A divided Taylor letter $(p,q,I)$ has $p,q$ dotted slots and the ordered flavour subset $I$ of $\{1,2,3\}$. Its size is $k=p+q+|I|$, its parity is $1+|I|$ modulo two, and its dotted spin is $(p+q)/2$. There is no size-zero letter. Write $\lambda_+,\lambda_-$ for the two dotted singles, and use $\phi^i$ for the three scalar singles in this frame. The bracket split is $Q_0\Psi=[\Psi,\Psi]/2$. The two formal operations $Q_1,Q_2$ are exactly [the ordered kernels](../g2_d2_20261219/KERNEL.md).

Assume the unitary perturbative theory with the restored superconformal and gauge Ward identities on local gauge singlets. Use the [normal-product prescription](../physical_block_20261124/f03/README.md#2-renormalization-and-the-operator-dictionary) with canonical fields, massless homogeneous subtraction, covariant jets and no extra finite mixing. The comparison below is at this weak cusp. The inputs of the calculation are the local Wick expansion with the ordinary Yang–Mills vertices, the physical elementary transformations and the calibrated quadratic residue. No assumption equating the second current residue with the holomorphic kernel is needed.

## Connected terms

Let $s$ be the increase in each of the two dotted counts for the action of $Q=Q^4_-$. The left weight drops by $1/2$, each $R_i$ increases by $1/2$, and the dotted magnetic weight is unchanged. For $r$ active input letters and $t$ outputs the [charge equations](../su3_primary_20261220/CHANNEL.md#complete-cochains) give

$$
\delta\theta_i=-s,\qquad \delta d=-s,\qquad
t-r=1-s,\qquad d=n_++n_-+\theta_1+\theta_2+\theta_3 .
$$

Here $\theta_i$ counts flavour $i$ and $n_+,n_-$ count the dots. Only the saturated free face enters. In particular one cannot restore a forbidden spin by including the antisymmetric dotted derivative of a gaugino. It is eliminated by the Dirac equation.

Compute the charge by the residue on a sphere around the normal product. For the local Wick expansion regard the individual letters at the insertion as separate legs, leaving the invariant colour tensor uncontracted until the end. A connected piece containing the current at power $g_{\rm YM}^n$ has

$$
r+t\le n+2,\qquad r+t\equiv n\pmod 2 .
$$

In fact the quadratic and cubic current vertices have respectively two legs at power zero and three at power one. Cubic and quartic action vertices have three and four at powers one and two. With $v$ such vertices including the current, at least $v-1$ internal edges are necessary. The bound is $n+2v-2(v-1)$. Ghost vertices obey the same count. Each additional contraction costs two legs. Each nonlinear term in a covariant jet is a replacement of one field by one more field per coupling, with a commutator at each step. The field equations have the same property, with two brackets in the cubic equation term. Treat these replacements as further vertices with one distinguished leg. Parity also follows by changing the signs of all canonical fields and the coupling together.

For the subtraction step shrink a divergent connected subgraph. Its local Taylor polynomial has exactly its external legs and the same perturbative power. Joining this polynomial to the rest along one edge adds the two leg bounds and subtracts two. This proves the bound recursively for forest subtractions, including subgraphs at the insertion. Equality requires a tree in the expanded fields. Each four-leg tree at power two has two structure constants, since a Yang–Mills quartic vertex already has two. This uses no identity for a fundamental matrix representation of $G_2$.

Here are details on spectator terms in this use of connectivity. In the local residue leave arbitrary background fields on the external lines. Components disjoint from the current after the individual letters have been separated have no current position in their integrand. They are precisely normal-product subgraphs. Disjoint Wick contractions multiply with the graded sign, with the factorial for identical vertices cancelled by their assignments to the components. Local subtractions of these components can be done first, or removed by the inverse output normal-product matrix. In a massless homogeneous prescription a component without the current preserves the engineering dimension and the internal and rotation charges on its own legs. There is no scale on that component to exchange a power of the sphere radius with the current. In particular for such a component $t-r=-s$. At power one its only nonvacuum possibilities are one to two and two to one. The first would lose two dots from a single input, the second gain two on a single output. Both violate the dotted spin inequality. At power two only length-preserving terms can act, since one to three and three to one fail the same inequality. A disjoint term multiplying the free action vanishes on the saturated letters. A power-two spectator dressing of the leading charge has $s=0$. Thus no spectator term affects the two coefficients tested below. This leg argument is for a local product frame. An arbitrary finite change to a basis of mixed operators need not obey it.

Vacuum components divide out. An improvement integrates to zero on the sphere. A distribution supported at its centre in the current product has no support on its surface, and a derivative contact in the divergence pairs to zero with a test function constant near the insertion. The undifferentiated delta coefficient in the divergence is the residue being computed. The conserved supersymmetry current has its normalization fixed by the elementary transformations. Gauge and field-equation terms are removed on the complete physical quotient. These statements use the nonanomalous physical supersymmetry Ward identity, allowing a nonzero residue on a composite operator.

For $s>0$ a single output has spin greater than the total input spin. For $s<0$ a single input has spin greater than the total output spin. The identity is killed and no positive-energy input can go to the vacuum. The remaining list is

| Coupling power | $(r,t,s)$ |
|---|---|
| 1 | $(1,2,0)$ |
| 2 | $(2,2,1)$ |
| 3 | $(1,2,0),(2,3,0),(3,2,2)$ |

Use the divided physical charge $q=(4\pi/g_{\rm YM})Q$ as in [the finite mixing equations](../su3_primary_20261220/WARD.md#the-finite-mixing-equations). Its constant term is $Q_0$, including the commutator terms on derivatives. We will only need the coefficient of $g_{\rm YM}$ on pairs of sizes $(1,2),(2,2),(1,3),(2,3)$ and the $s=2$ part of the coefficient of $g_{\rm YM}^2$ on the specified source.

## Fixing the size-three input

Dotted spin forces both outputs at $s=1$ to have at least one dot. Otherwise the other output already has spin larger than the input maximum. The total input size three therefore requires a complementary scalar and matter fermion and yields two gauginos. Their spin-zero contraction is symmetric in colour. By Jacobi the only colour tensor is the symmetric part of the crossed pair of brackets.

Let $C_A$ denote the adjoint Casimir for $\kappa$, so $\kappa([t_i,X],[t^i,Y])=-C_A\kappa(X,Y)$ for a basis $t_i$ and its metric dual $t^i$, with $X,Y$ arbitrary colour vectors. On the individual source with flavours $(1),(2,3)$ the ordered kernel gives $-2C_A$ on $\kappa(\lambda_-,\lambda_+)$, in **minus first** order. The coefficient of the physical charge from the [quadratic residue](../physical_block_20261124/f03/README.md#4-independent-point-split-residue-and-the-native-formal-differential) is $i C_A/(16\pi^2)$ at power two. In detail the two Wilson variations, Yukawa coefficient, propagators, convolution and spin contraction give

$$
2\,\frac{128}{g_{\rm YM}^2}
\left(\frac{g_{\rm YM}^2}{64\pi^2}\right)^2
\pi^2\,\frac12\,C_A=\frac{C_A g_{\rm YM}^2}{32\pi^2}.
$$

The covariant bilinear has twice the ordered coefficient in the trace polynomial, with phase fixed by [physical orthogonality](../physical_block_20261124/f03/README.md#3-independent-physical-determination-of-the-anomaly-including-its-phase). Equivalently, in the cubic-scalar and minus-first bilinear frame the two norms divided by $\dim\mathfrak g$ are $C_A/4$ and $1$, with no linear cross term because $\Phi_{44}=0$. The cubic here is $\kappa(\phi^1,[\phi^2,\phi^3])/2$. The classical coefficient is $2/(4\pi)$. The protected column has cubic coefficient $i g_{\rm YM}/(2\pi)$ for unit bilinear. The linear orthogonality equation for the bilinear at power two gives
$$
\frac{i}{2\pi}\,\frac{C_A}{4}\,\frac{2}{4\pi}
=\frac{i C_A}{16\pi^2}.
$$
Both arguments use only the metric and bracket. See also [the ordered control](../so7_recombination_20261204/calibration_receipt.json). Contraction with the invariant quadratic is nonzero on the unique tensor. Consequently the following difference vanishes on **open** input colours of total size three,
$$
D=[g_{\rm YM}]q+\frac{i}{8\pi}Q_1.
$$
The bracket with a coupling power denotes coefficient extraction. For the remaining sizes use $\{Q_0,D\}=0$ on singlets, by physical nilpotence and [the formal identities](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map).

[Derivative coefficients and the three-input residue](JETS.md)
