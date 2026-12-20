# Two three-point tensors on the complete level-26 block

Use the unitary $SU(3)$ theory at zero vacuum angle, with the [physical normalization](../su3_primary_20261220/CHANNEL.md) of $Q=Q^4_-$, $Q^\dagger=S^-_4$ and
$$
\Delta=2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3 .
$$
Here $E$ is radial energy, $J_L$ the highest left weight and the $R_i$ are the internal Cartan charges. Take the physical kernel at positive $g_{\rm YM}$ before letting $g_{\rm YM}$ decrease to zero. The conclusion uses the ordinary discrete weak-cusp hypotheses below.

## Survival in this order of limits

The [single-letter calculation](../su3_primary_20261220/CHANNEL.md#complete-cochains) gives the first divided charge $(4\pi/g_{\rm YM})Q$ on the free face. It is the full bracket split $Q_0$. Use the discrete spectrum on the sphere, the weak limit of the finite energy clusters with no extra branches entering, and the weak limits of the divided charge, radial form and separated short-multiplet correlators. In particular the positive part of the tree anticommutator of the divided charge stays separated from zero. These are physical weak-coupling assumptions, including for nonanalytic effects. The following argument does not assume an analytic expansion of a possible lift.

For each conserved charge through $j=2(E+J_L)=26$ take the small spectral cluster of the divided anticommutator, including any small positive eigenvalues. At the limit this cluster is precisely the joint kernel of $Q_0,Q_0^\dagger$. Its complement cannot contain a zero of $\Delta$. The charge preserves the cluster by nilpotence. Every centralizer lowering or raising commutes with $\Delta$ and maps the small cluster to the small cluster at its shifted charges. Smooth frames are unnecessary. The continuous limiting matrices suffice.

If a charge on these clusters is nonzero arbitrarily close to the cusp, take the least such level. On the finite sum at that level divide the charge by its matrix norm along a sequence tending to the cusp and take a convergent subsequence. The resulting nonzero map kills every raising from a lower level and lands in the joint kernel of every lowering to a lower level, by the superconformal commutation relations. It commutes with the compact group and preserves $C$, the charge conjugation sign. It also kills the entire stable span. Indeed the matrix element of the charge on each product of **separated** short factors vanishes by the physical Ward identity. Test with all target bras of the small cluster. The adjoint on a bra stays in the small cluster. After the same division the limiting pairing is precisely the free Wick pairing with the ordinary product, by the energy and separated-propagator test in [the Ward calculation](../su3_primary_20261220/WARD.md#two-separated-ward-tests). The full stable span is generated this way by polarizations and descendants of quadratic and cubic single-scalar traces.

The [two complete character calculations](../su3_primary_20261220/CHANNEL.md#primary-count) leave only one additional lowest source through 26. It is the $j=24$ dotted and flavour singlet, $C=-1$, with $(R_i+J_L)=(4,4,4)$ and $2J_L=3$. At twice the spin $4,3,2$ the multiplicities are $20,27,2$ and the **lowest** multiplicities are $0,2,0$. No neighboring lowest partner exists. This contradicts the norm-one limit. Thus throughout a sufficiently small positive interval the physical clusters through 26 are exactly harmonic. This shorter argument needs no uniform large-scalar-charge estimates and excludes an arbitrarily small splitting on this branch. It neither evaluates a microscopic instanton integral nor gives a numerical lower bound on the size of the interval.

The exact physical frames are obtained by the [complete normal-product mixing and metric transport](../su3_primary_20261220/WARD.md#construction-of-the-physical-operators), taking all the harmonic states here, including descendants. Equivalently continue the lowest states and act with the physical raising operators. A change of frame conjugates the pencil and leaves its generalized eigenvalues unchanged. A leading boundary cannot be added to an external harmonic state. Its inner product with itself would vanish by the incoming adjoint equation. Higher-order mixing contributes a vanishing term in the limit of the separated correlator.

## Complete space

At $J_L=2$, $J_R=0$ (dotted spin), $(R_1,R_2,R_3)=(3,2,2)$, $E=11$, flavour $(1,0)$ and $C=-1$, the dotted counts are $s,s$. The three flavour degrees are $5-s,4-s,4-s$ and the length $Y=9-s$ follows from $2J_L=13-s-Y$. The free-face table is

| $s$ | $Y$ | Finite cochains | Incoming | Outgoing | Harmonic | Stable | Proper products |
|---:|---:|---:|---:|---:|---:|---:|---:|
|0|9|708|356|351|1|1|1|
|1|8|5776|2658|3118|0|0|0|
|2|7|8125|3344|4638|143|142|142|
|3|6|2336|931|1405|0|0|0|
|4|5|104|29|74|1|1|1|

[branch.py](branch.py) checks all five rows by two vertical strips and the compact Weyl denominators on the [native census](../su_windows_20261220/data/su3.csv.gz). The complete finite-colour ranks use [the rational window](../frontier_20261220/SU3.md). The excess is the $(3,2,2,2,2)$ diagram at length seven. Its parent $(2,2,2,2,2)$ is the additional level-24 lowest state. Appending flavour one has nonzero lowering coefficient $10-2=8$ there. This exhibits the descendant inside the complete physical block. It has no stable preimage at the classical limit since the lowering preserves the stable modules. The limiting label distinguishes its origin only. At level 24 the corresponding compact block has 26 length-seven states. Through 25 its only additional raised compact type comes from one dotted substitution, giving 73 at length seven. Thus this is the first eligible level under the [selection rule](REGISTRATION.md). All 145 copies are retained, including every entry between the stable and additional directions. No rank classification is used as a symmetry of either probe.

The unit-normalized compact flavour components have the same multiplicity matrices. More explicitly, in the native highest convention act once by $1\to2$ or $1\to3$ to get the other two weights. The raising commutator gives one on each return. The three weights are orthogonal for an invariant insertion. In this order **each full tensor is three identical copies** of its 145 by 145 matrix with zeros between distinct weights. Only the chosen highest left weight saturates the bound.

## Integrated local insertions

On the unit cylinder use the time component of the energy current and that of the internal current with generator $R_1+R_2+R_3$. Take their quadratic parts in canonical fields. Use the covariant rotation along the Killing vector generating $J_L$, with spin action on the spinors and forms. Its free action on a creation mode of magnetic weight $m_L$ is $i m_L$ and on the dual annihilation mode is $-i m_L$. Take one such derivative on each elementary factor for the energy, two on each for the internal charge. In the curvature terms the factors are the two field strengths. For spacetime derivatives on fields use the Lie derivative on the differentiated tensor, including all its indices. This commutes with the free covariant gradient on the cylinder since the rotation is an isometry. The time derivative commutes too. This specifies the local quadratic operations without changing any coefficients of the parent currents.

To make the cylinder prescription explicit, polarize the free Hamiltonian in the velocities, spatial gradients and conformal mass term for the scalars, the Weyl kinetic Hamiltonian for the fermions and the electric and magnetic curvature terms. Evaluate that same quadratic form on the rotated fields just described. For the internal density use the Noether bilinear in scalar momenta and rotated scalars, and the Weyl charge bilinear, in both cases acting twice on each leg. At the interacting insertion replace ordinary gauge derivatives by covariant ones and use the curvature of the connection. Define the renormalized operator by vacuum subtraction and subtraction of local divergences with the specified free quadratic limit, keeping the full same-symmetry mixing space. Terms from covariantization beyond the free limit start at positive order in canonical coupling. Ordinary radial Ward normalization fixes the parent charges, not the norm of a new primary. Integrated improvements from spatial divergences vanish. There is no collision with either external normal product. At a fixed unit cylinder scale the weak limit of the renormalized insertion is its prescribed free quadratic expression. The claim uses this limit, without assuming protection of either composite probe.

Indeed the free Hamiltonian and internal charge on the orthonormal one-particle modes are diagonal with their respective energy and internal eigenvalues. The vacuum-subtracted quadratic charges are their sums over modes. The rotation lies in the spatial isometry group commuting with both, so one can diagonalize it on the same modes before applying the derivatives. Each creation-annihilation term picks up $m_L^2$ or $m_L^4$. Any two-creation or two-annihilation term has a nonzero energy shift and pairs to zero. Equivalently in each Wick matching one replaces one ordinary contraction by the marked contraction, summing over its position. Fermion reorderings retain their original signs. This is a direct integrated three-point function of the physical states.

On a letter of degree $k$ with $n$ dotted slots and $k-n$ flavour slots the charge equations give
$$
J_L=\frac{k-1}{2},\qquad
E=\frac{k+1+n}{2},\qquad
R_1+R_2+R_3=\frac{3-k+n}{2}.
$$
The respective factors are therefore
$$
\frac{k+1+n}{2}\left(\frac{k-1}{2}\right)^2,\qquad
\frac{3-k+n}{2}\left(\frac{k-1}{2}\right)^4 .
$$
Each preserves $Y$ on these limiting Wick entries. In particular all cross-length terms were resolved by the contraction rule. The zeros do not presume length conservation at finite coupling. The [marked calculation](MARKS.md) evaluates the complete forms, including the terms proportional to the number of dotted slots inside an individual letter. The exact pencil and its symmetry check refer to these limiting three-point functions, with no assertion about uncomputed spectral gaps at fixed nonzero coupling.
