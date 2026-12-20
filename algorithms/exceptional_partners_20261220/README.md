# No physical partner for the first invisible powers of $G_2$ and $F_4$

Take the ordered gaugino bilinear $S$ in the [seven-dimensional trace for $G_2$](https://github.com/lbotao399-stack/quantum-lifts-results/blob/97aafa6b253c479ef6370844151af51134b2684c/algorithms/verify_g2_superfield_sign.py) and the [form $B=\operatorname{Tr}_{26}/6$ for $F_4$](https://github.com/lbotao399-stack/quantum-lifts-results/blob/03fc9a5d8a68a1b70072242a0770335df1d862d3/algorithms/dual_singlets_20261118/f4/j36_source/first_page/README.md), plus gaugino first. The first invisible powers are $S^3$ and $S^5$ respectively. Restriction to a Cartan kills them by exterior degree. Their nonzero free radial norms on classical cohomology, squared, are
$$
\boxed{\|[S^3]\|_0^2=6552,\qquad
       \|[S^5]\|_0^2=\frac{84736491840000}{3719}.}
$$
The charge-one physical maps to and from the respective states are **zero** under the radial and weak-coupling assumptions below. The argument works for either topological sign. It needs no physical multiplication of the glueball factors.

* [Finite-colour calculation and two constructions of its matrices](COLOUR.md)
* [Harmonic representatives, two rational projections and direct G₂ Wick test](RADIAL.md)
* [Every singlet, including the positive eigenvalues](results.json) and [execution receipt](receipt.txt)

## The physical test

Use the unitary undeformed four-dimensional $\mathcal N=4$ theory in radial quantization. The supercharge is $Q=Q^4_-$, with radial adjoint $Q^\dagger=S_4^-$. Use the [physical letters and centralizer](../su3_primary_20261220/CHANNEL.md), the nonanomalous superconformal Ward identities and the [full renormalized mixing prescription](../su3_primary_20261220/WARD.md#construction-of-the-physical-operators). In a fixed finite face assume the discrete weak-cusp continuation of the free cluster with no additional states entering it. In perturbation theory the same construction is formal, with invertible constant blocks. For a separate instanton coefficient assume the ordinary sector expansion of the full matrix elements, with distinguishable exponential weights and topological Fourier modes. We do not assume convergence of perturbation theory.

For free energy $E$, left spin weight $J_L$ and internal charges $R_i$, the positive bound is
$$
\Delta=2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3.
$$
In the interacting identity use the actual energy operator. Write $Y$ for letter number, $d$ for total Taylor degree, $n_+,n_-$ for dotted degrees and $\theta_i$ for flavour degrees. On the free face,
$$
2J_L=d-Y,\qquad R_i+J_L=\theta_i+\frac{n_++n_-}{2},
\qquad j=2(E+J_L)=2d+n_++n_-.
$$
The target has $j=6p$, each $R_i+J_L=p$ and $2J_L=0$. $Q$ lowers $2J_L$ by one. No free jet has negative $d-Y$, so there is no outgoing harmonic partner. An incoming partner has $2J_L=1$ and must be a dotted and flavour singlet. At the free end the complete possibilities are
$$
(n_+,n_-;\theta_1,\theta_2,\theta_3)=(s,s;p-s,p-s,p-s),
\qquad 0\le s\le p,\qquad d=3p-s,\qquad Y=d-1.
$$
The corresponding target length is $d$. Dotted degrees and letter number need not be conserved by an interacting matrix.

For flavour $i$ and dotted direction $\dot\alpha$, use $P_{\dot\alpha i}$ for the forward operation of the centralizer, the action of $\overline Q_{\dot\alpha i}$ in the physical dictionary. The free operation replaces flavour $i$ by a dot with the right-insertion sign and one plus the old degree in that direction. Its adjoint reverses this with coefficient one besides that sign. The supplied single-letter norm factor $(k-1)!/(n_+!n_-!)$ for a size-$k$ jet gives precisely the adjoint ratio. Consider the **physical** positive operator
$$
 A=\sum_{\substack{\dot\alpha\in\{\dot+,\dot-\},\ i\in\{1,2,3\}\\
 \text{orthonormal spin and flavour components}}}
 P_{\dot\alpha i}^\dagger P_{\dot\alpha i}.
$$
The anticommutator of $Q^4_-$ with $\overline Q_{\dot\alpha i}$ has the factor $\delta^4_i=0$. Its anticommutator with the opposite-chirality conformal adjoint vanishes. The adjoint equations give the other two identities. Hence
$$
[A,Q]=[A,Q^\dagger]=[A,\Delta]=0 .
$$
$A$ preserves the compact singlets and the stated charges. Both factors in each summand are interacting generators. This commutation involves the entire renormalized matrix.

## Spectrum at the free end

Use the transposed Taylor diagram $t$ of the [signed slot construction](../g2_d2_20261219/FRAMES.md). In these slots the three flavours are even, the two dots odd. For a diagram $\lambda$, let $\operatorname{ct}(\lambda)$ be the sum of column minus row over its boxes. A compact singlet at $s$ selects the partitions $((p-s)^3)$ on the flavour slots and $(2^s)$ on the dot slots. The latter is transposed by the odd sign. In the product of the two substitutions the same slot contributes two for each flavour slot. Two different slots exchange a flavour and a dot. The second action crosses the new odd slot or the first crosses the old one, giving **minus** the signed transposition. The sum of cross transpositions is the full class sum minus the two within the separate sets. The central transposition sum has eigenvalue the total content, by successive one-box branching. Thus on the whole compact multiplicity
$$
 A(0)=6(p-s)+\operatorname{ct}((p-s)^3)+\operatorname{ct}(2^s)
                         -\operatorname{ct}(t).
$$
Here $A(0)$ is restricted to the classical harmonic space when testing physical partners. Both substitutions graded-commute with the classical bracket split $Q_0$ and preserve its harmonic representatives, so the same scalar applies before and after taking cohomology.

[run.py](run.py) enumerates all diagrams in these weights. For each, the singlet multiplicity is the number of two vertical strips of sizes $s,s$ from $((p-s)^3)$ to $t$, less the number for $s+1,s-1$. At $s=0$ the subtraction is absent. The native singlet cochain counts, in ascending $s$, are

| Group | $Y=d-1$ | $Y=d$ | Smallest positive eigenvalue among the Taylor types |
|---|---|---|---:|
| $G_2$ | $15,48,30,3$ | $9,20,11,4$ | 2 |
| $F_4$ | $1862,12353,17499,6862,745,20$ | $428,2333,3092,1278,144,12$ | 4 |

Positivity implies that $\ker A(0)$ is exactly the common kernel of the forward replacements. In a compact singlet this means a dotted-first highest vector. The highest weight of $t$ has dotted degrees equal to its first two column heights, and each of the first three row lengths contributes its excess over two to its flavour degree. Hence with $r=p-s$ the only partitions are
$$
 t=(2^p)\quad (r=0),\qquad
 t=((r+2)^3,2^{p-r-3})\quad (1\le r\le p-3).
$$
This gives the same list as the zero content eigenvalues on all eight and twenty-five singlet diagrams. In particular for $F_4$ one must allow the shifted copies, even though the requested free state has no scalar slots.

## No adjacent zero eigenvalue

For each diagram the middle column below is the **entire** dimension at $Y=d-1$ minus both adjacent $Q_0$ ranks. The last column is the dimension at $Y=d$ minus its incoming rank.

| Group | $t$ | $Y=d-1$ | Incoming partner multiplicity | Terminal multiplicity |
|---|---|---:|---:|---:|
| $G_2$ | $(2,2,2)$ | 5 | $3-0-3=0$ | $4-3=1$ |
| $F_4$ | $(2,2,2,2,2)$ | 9 | $20-9-11=0$ | $12-11=1$ |
| $F_4$ | $(3,3,3,2)$ | 10 | $138-102-36=0$ | $36-36=0$ |
| $F_4$ | $(4,4,4)$ | 11 | $141-80-61=0$ | $62-61=1$ |

The [two rank computations](COLOUR.md) give lower bounds on both ranks summing to the entire source dimension. Nilpotence gives the opposite inequality. Therefore each rank is exact over the rationals and so is the last column. The second terminal copy in $F_4$ is obtained from the square of the determinant of the three-scalar Gram matrix by all six forward replacements. The scalar highest vector is nonzero on three independent Cartan directions. It belongs to $(4,4,4)$ by the determinant character. The six replacements give its opposite highest line. Indeed the extremal transition pairs each of the three flavour rows with both distinct dot labels, with nonzero coefficient by antisymmetry on the odd parameters. Equivalently the leading scalar minor of size three in a fourth power of an ordinary determinant can put two strictly increasing dots in each row and two remaining scalars there. This is the unique dotted-first filling. The two free copies have different lengths and are orthogonal.

## Exact continuation and topology

Divide the physical charge by its leading $g_{\rm YM}/(4\pi)$ on the free face. Its limiting action is the bracket split with the gauge covariant derivatives included. First retain the small spectral subspace of $(4\pi/g_{\rm YM})^2\Delta$ tending to its zero eigenvalue. This is the graph over $H(Q_0)$ in the [full mixing equations](../su3_primary_20261220/WARD.md#the-finite-mixing-equations). At a fixed charge the complement has invertible constant term after removal of the free gap. $A,Q,Q^\dagger$ preserve the graph since they commute with $\Delta$. On that graph take the spectral space of $A$ tending to zero. Both restrictions can also be constructed by the graph equation there, order by order. A map intertwining two operators with disjoint limiting spectra is zero, since the leading Sylvester matrix is invertible. This argument requires only the spectral separation near the weak limit.

On the second space the dimensions at $2J_L=1,0,-1$ are respectively
$$
 G_2:\quad 0,\ 1,\ 0,\qquad
 F_4:\quad 0,\ 2,\ 0 .
$$
Since $Q$ and $Q^\dagger$ intertwine both operators exactly, each vanishes on the middle space. Thus $\Delta=0$ there. The two ranks adjacent to it are zero and the middle kernel is the entire indicated space with no incoming quotient. Equivalently, from **all** physical source singlets the component into this continued target space vanishes. The proof allows arbitrary mixing of both $F_4$ columns. It excludes all partners, including nonzero shifts of either sign, without assuming a perturbative arity bound for any instanton matrix.

To specify a representative, start with the harmonic column in [RADIAL.md](RADIAL.md) as a renormalized covariant normal product. Use the exact spectral spaces above on the complete charge block. The images of the initial independent columns give a frame by the nonvanishing constant minor. Use the [metric transport](../su3_primary_20261220/WARD.md#construction-of-the-physical-operators) of this entire frame, keeping the given free Gram matrix. No individual interacting trace is assumed harmonic. A rotation of this frame preserves the zero maps. In particular this does not equate a bare coincident power to a product of separated quantum operators.

Under the stated weak-cusp continuity this is an identity at every sufficiently small positive coupling and each vacuum angle. Equivalently the block elimination works over the sector expansion, with the leading zero-sector invertible matrices and the full lower-order mixing terms. For each topological Fourier mode the least exponential weight is independent of higher weights. Successive coefficient extraction therefore gives zero also at instanton charge one, for the opposite sign and at every higher distinguishable order. This is a symmetry exclusion. The Ward identities used here are those of **complete** renormalized charges. A current diagram, measure term, contact, operator variation or size boundary taken separately need not obey them. A microscopic prescription violating those identities would not establish this result. No separate instanton integral or claim of absence of nonzero maps elsewhere enters the proof.

## Formal comparison and the public record

In the relative holomorphic complex the [filtered shear identities](../n4_d2_20261219/WARD.md) make each page differential intertwine the leading replacements. The exact same zero source test applies on its invariant subquotients. This gives a separate formal all-order proof for $G_2 S^3$ and $F_4 S^5$ with the prescribed kernels. The $G_2$ [D014 announcement](../../RESEARCH_DISCUSSION.md#d014--2026-11-22--dot--orthogonal-first-invisible-glueball-conjecture) did not attach a complete calculation. [archive.py](archive.py) retrieves the published [current tests](https://github.com/lbotao399-stack/quantum-lifts-results/blob/97aafa6b253c479ef6370844151af51134b2684c/algorithms/G2_current_product_span_20261120.md). They independently give the four source upper bounds $0,0,2,0$. [The explicit operator test](RADIAL.md#the-two-g2-currents) eliminates the actual pair without needing a closed primary product. We have reconstructed the result independently and have not identified a separate original D014 code packet.

## Commands

From this directory with Python 3.13, NumPy, SciPy, python-flint, SymPy, C++17 and an exact conventional single-precision BLAS, run

~~~sh
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B run.py
python3 -B archive.py
~~~

The second command checks thirteen public [Git objects](archive.json) at `97aafa6b253c479ef6370844151af51134b2684c`. With a shallow checkout, supply `--archive PATH` to a local copy of that revision. The first command is independent of these historical files.
