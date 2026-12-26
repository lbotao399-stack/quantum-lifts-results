# S-duality with a line and two mass insertions

[Question](../DEFECT_TEST.md) · [Pole integrals](ROOT.md) · [Fourier identity](FOURIER.md) · [Screening](FIXED.md) · [Cubic residue](CUBIC.md) · [All minuscule cubes](LIMIT.md) · [Reproduce](CHECKS.md)

Consider the unit four-sphere mass deformation by a real adjoint hypermultiplet mass $m$. At $m=0$ the theory is $\mathcal N=4$ super Yang–Mills. For a line $L$ let $I_L=\partial_m^2\log\langle L\rangle|_{m=0}$, where the line integral is divided by the sphere vacuum integral. Write $\tau$ for the magnetic coupling in the upper half-plane and $n_{\mathfrak g}$ for the ratio of the long and short squared root lengths. In the localization prescription below, for every minuscule magnetic orbit $B$,
$$
 I_{T_B}^{G}(\tau)=I_{W_\lambda}^{{}^LG}\big(-1/(n_{\mathfrak g}\tau)\big).
 \tag{19}
$$
The group $\,{}^LG$ has the dual root datum, and the electric weight $\lambda$ corresponds to $B$. A minuscule orbit has only root pairings $0,\pm1$. The proof includes both signs of every pole instanton charge, with short roots entering at multiples of $n_{\mathfrak g}$. No duality or modular-kernel hypothesis enters the comparison.

| Magnetic side | Electric line | Inversion |
|---|---|---|
| $PSU(N)$ | Any exterior power of the defining $SU(N)$ representation | $-1/\tau$ |
| $SO(2r+1)$ | Defining representation of $USp(2r)$ | $-1/(2\tau)$ |
| $PSp(r)=USp(2r)/\{\pm1\}$ | Spinor of $\operatorname{Spin}(2r+1)$ | $-1/(2\tau)$ |
| Adjoint form of type $D_r$ | Vector or either chiral spinor of $\operatorname{Spin}(2r)$ | $-1/\tau$ |

Use the pure magnetic choice of the discrete line lattice. Other global forms must admit the displayed lines. The same proof for the minuscule weights of $E_6,E_7$ is conditional on the [exceptional measure](../fourpoint/GEOMETRY.md). There is no such nonzero weight for $E_8,F_4,G_2$.

## Which effects matter?

* [Pole instantons](WEAK.md#why-the-pole-instantons-matter) are required. On the imaginary weak magnetic ray the purely perturbative electric result diverges while the magnetic one stays finite. Omitting the magnetic equator changes even the leading constant.
* For [two minuscule insertions](SCREENING.md) the screened shifts and their mass derivatives restore equality in the composed prescription. For instance a defining line paired with its conjugate in $SU(N)$ has $N$ zero shifts and a nonzero equator derivative even there. The [unitary fixed-point theorem](FIXED.md) computes the entire resolved equator factor for any dominant charge.
* For [three defining insertions in three colours](CUBIC.md), the final real midpoint with all those factors still misses a strictly negative correction for every imaginary magnetic coupling. At $\tau=i$ the gap lies between $-0.080$ and $-0.079$. An explicit contour residue restores agreement. For [every nontrivial minuscule cube](LIMIT.md) the first exponential in this correction on the weak magnetic ray is $e^{-7\pi\Im\tau/4}$. The [composition formula](ARBITRARY.md) gives all residues at arbitrary pairing.
* The [first two coefficients](WEAK.md#the-factor-in-equation-34) of the defining three-colour magnetic line differ by a factor of six from the displayed expansion in equation (34) of [Phys. Rev. D 110, L121702](https://doi.org/10.1103/PhysRevD.110.L121702). The comparison uses the same logarithmic derivative and Laguerre normalization.

## Inputs and proof of (19)

Use [Gomis, Okuda and Pestun](https://arxiv.org/abs/1105.2568), equations (6.32), (6.59)–(6.62), (6.65)–(6.66), with the [classical sphere pole measures](../fourpoint/README.md) and physical mass continuation $i m$. Use the Gaussian Wilson insertion as in [Dorigoni et al.](https://arxiv.org/abs/2409.12786). At a minuscule charge no magnetic screening is possible. The magnetic numerator uses the two hemisphere functions at $a\pm iB/2$. At each active positive root $\alpha$ the equator factor is
$$
 \frac{\sqrt{\cosh\pi(s+m)\cosh\pi(s-m)}}{\cosh\pi s},
 \qquad s=\alpha\cdot a.
$$
It has value one and second derivative $\pi^2/\cosh^2(\pi s)$. The operator on the pole factors is [derived independently from their rational residues](ROOT.md).

Take long squared length $2n_{\mathfrak g}$ and dual roots $\beta=\sqrt{n_{\mathfrak g}}\,\alpha^\vee$ in the common Euclidean Cartan, with $\alpha^\vee=2\alpha/|\alpha|^2$. Thus $\lambda=\sqrt{n_{\mathfrak g}}B$. On a Cartan of rank $r$ transform the two pole functions with the opposite kernels
$$
 n_{\mathfrak g}^{r/4} \exp(\pm 2\pi i \sqrt{n_{\mathfrak g}}\,a\cdot b).
$$
The Gaussian $e^{\pi i n_{\mathfrak g}\tau |a|^2}$ times the Weyl discriminant becomes its dual at $-1/(n_{\mathfrak g}\tau)$ up to a scalar. In fact the discriminant is harmonic by divisibility of alternating polynomials, so every trace term from differentiating the transformed Gaussian vanishes. The two discriminants are constant multiples. All scalar factors and their mass responses cancel against the vacuum.

In the axial variables $s=\alpha\cdot a$ and $t=\beta\cdot b$, the phase is $\pm i\pi s t$. The Wilson exponential on that axis has exponent
$$
 \pi t\,\frac{2\lambda\cdot\beta}{|\beta|^2}=\pi t\,\alpha\cdot B .
$$
Sum over the reflected weights with equal perpendicular components. The resulting axial insertion is one or $\cosh(\pi t)$ after taking out the multiplicity. The perpendicular Fourier integrals shift the two bare arguments by opposite imaginary half-weights. These shifts can be made on the entire Gaussians before comparing axial integrals because the root operator acts only on the axis. At fixed perpendicular parameters each pole is still an odd polynomial times an axial Gaussian.

The [Fourier theorem (3)](FOURIER.md) now yields the magnetic half-shifts plus exactly the equator derivative above. To see the half-shifts in the pole terms, start with the real-axis expression $M_T$ of that theorem and move the contours halfway. The nearest pole of the response has imaginary height one. The bare comparison is the same Fourier transform without a response. Summing over root lines, dividing by the corresponding bare line integral, and subtracting the vacuum gives (19). The sign convention for the orientation of the whole orbit is immaterial by simultaneous reflection of the integration coordinates.

## Scope at a collision of lines

The proof with one line compares the two localization formulas for an ordinary minuscule defect. For products the magnetic observable is specified by [composition with the equator inserted at each step](SCREENING.md#composition-at-one-insertion), using the same pole integrals on the outside. The steps act on bare Gaussians, which fixes the contours. Fourier transformation proves the equality for those observables, and [Young diagrams](FIXED.md) separately verify the screened coefficients in the unitary resolution. For other groups the composed formula does not presume an independent measure for a higher singularity.

A single operator specified only by its highest singular charge needs a resolution and a contour prescription. The calculation exposes the consequence of moving the contours without their residues. It does not decide the microscopic definition at that singularity. The response is an integrated defect correlation function. The [local supercharge and product calculations](../README.md#local-operators) address different observables.
