# Physical ranks at the two weak cusps

[Charges and multiplicities](RANKS.md) · [First images](CURRENT.md) · [Product equation](PRODUCT.md)

Keep the [radial conventions](../su3_primary_20261220/CHANNEL.md#complete-cochains) of $Q=Q^4_-$, its radial adjoint $S^-_4$ and $2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3$. Assume the unitary weak branch, isolation of the finite spectral spaces at each fixed charge, the short single-scalar multiplets with their free limits, the renormalized [superconformal Ward identities](../su3_primary_20261220/WARD.md) and the [leading orthogonal current](../orthogonal_current_20261220/PHYSICAL.md#operator-comparison). The nonperturbative rank statement uses the same separated-insertion limits along a real sequence of couplings tending to zero at fixed theta angle. All ranks are per flavour component.

## Full mixing

In the canonical $(4\pi/g_{\rm YM})\Psi(2z,\theta)$ coefficients a letter of Taylor degree $k$ and dots $p,q$ has weight $(k-1)!/(p!q!)$ times the defining colour form. Use the compact adjoint real form of each group. Retain all singlets modulo the nulls of the Wick matrix. The linear term of the physical charge on the saturated free face is $g_{\rm YM}Q_0/(4\pi)$. On a closed column subtract the independent incoming boundaries with coefficients solving the free Gram equations. This gives its harmonic representative.

Take the [invariant graph and induced metric](../su3_window_20261221/PHYSICAL.md#complete-harmonic-spaces) for the charge divided by $g_{\rm YM}/(4\pi)$. The graph has the full harmonic space as limiting fibre. Its complement has invertible divided anticommutator and is contractible. Use all entries of the graph charge from $2J_L=3$ to 2 and from 2 to 1. At $R_i+J_L=(8,3,3)_i$ and dotted spin zero the compact multiplicities are

$$
SO(9)\colon 573\longrightarrow528\longrightarrow206,\qquad
Sp(4)\colon 573\longrightarrow526\longrightarrow204.
$$

Here $i=1,2,3$ labels the three internal charges. Neither the dot count nor the length is held fixed in these matrices.

In both groups take the short generators of degrees $2,4,6,8$, keeping all multi-trace mixing at each degree. Their polarizations, centralizer descendants and products span the classical stable image by the hook calculation and the characteristic polynomial. Insert the factors at separated points inside the radial sphere. Each exact bra obtained by applying the adjoint charge annihilates the insertion. At zero coupling the resulting tests are the independent radial pairings with the stable product columns, by the [energy selection and absence of internal free contractions](../su3_primary_20261220/WARD.md#two-separated-ward-tests). An independent minor stays invertible for sufficiently small coupling. The rank bounds on the two arrows are therefore

$$
SO(9)\colon(573-573,\ 528-526)=(0,2),\qquad
Sp(4)\colon(573-573,\ 526-525)=(0,1).
$$

## Orthogonal lower bound

For the length-ten source of type $(5,3,3)$ the coefficient of $g_{\rm YM}^2$ in the physical charge, in the [specified marked class frame](../orthogonal_current_20261220/PAIR.md), is

$$
-\frac{i}{64\pi^2}(9-11+1)\,3(3+1)(5+2)
=\frac{21i}{16\pi^2}.
$$

Here $i$ in the coefficient is the imaginary unit. To apply the same coefficient to multiplication by $\operatorname{Tr}(X^2)$, insert that short operator on a distinct inner sphere, with $X$ the first scalar. Project the external states to the complete graph spaces. The charge intertwines the projected insertion since it commutes with the separated scalar and preserves both spectral summands. On the graphs the coefficients through order one in $g_{\rm YM}$ vanish. Hence at order two only the constant insertion times the order-two charge remains on either side of the identity. The constant insertion is ordinary multiplication followed by harmonic projection, by the same energy selection. In particular no unknown coincident subtraction multiplies this coefficient.

Use the graded intertwining identity in the same way for the [physical centralizer generators](../su3_primary_20261220/CHANNEL.md#physical-centralizer-at-leading-order). Their constant terms are the first-row flavour translation and flavour-to-dot substitutions, up to common nonzero factors on the two sides. The [two terminal tests and lowering calculation](CURRENT.md#the-two-maps) then give nonzero images in different tree lengths 10 and 12. Their exterior square is nonzero. The physical rank is at least two on the weak ray. The upper bound is saturated, including perturbations smaller than every power of the coupling.

## Symplectic upper bound

The two outgoing lengths at $Sp(4)$ have [diagonal ranks](RANKS.md#products-on-four-planes) $178$ and $26$. Their diagonal images are independent since the two Taylor degrees differ. Thus every nonzero vector in the 204-dimensional limiting target is visible on diagonal jets.

Suppose the second graph arrow is nonzero at couplings tending to zero. Choose unit inputs whose nonzero images, divided by their norms, have a nonzero unit limit after passing to a subsequence. This uses the full positive graph metric. Insert ordered monomials in the four short scalar traces on distinct spheres. At added degree $24m$ the monomials with respective exponents $12i,6j,4k,3l$ for nonnegative $i+j+k+l=m$ give

$$
\binom{m+3}{3}
$$

independent tests on the limiting image. Indeed the four traces restrict to twice the first four power sums on the four squared eigenvalues. They are algebraically independent. Choose one nonzero exterior coefficient of the image. Multiplication by a nonzero polynomial in these traces cannot annihilate that coefficient. Boundaries vanish on the diagonal.

For the other side of the Ward equation, retain **every** shifted compact representation at these magnetic charges. At fixed transverse cost six each letter other than $X$ uses at least one transverse slot. The finite-colour cochains are finite modules over the four scalar traces by contraction with the symplectic form and Cayley–Hamilton. The classical cohomology modulo stable classes is a finite module too. Apply the [root-pair contraction](../orthogonal_current_20261220/PHYSICAL.md#physical-zero-at-nd-1) to $Sp(4)$ on the signed eigenvalue cover. The roots now evaluate to $\pm2x_i$ and $\pm x_i\pm x_j$ for distinct planes $i,j$ with eigenvalues $\pm x_i,\pm x_j$. All are invertible upon inverting the product of the squared eigenvalues and the squares of differences of squared eigenvalues. The leading split of a root jet carrying flavour one then removes the jet without that flavour. The remaining terms split into lower transverse costs. The four diagonal rows against $X,X^3,X^5,X^7$ have determinant up to sign

$$
16\prod_{\substack{1\le i\le4\\\mathrm{planes}}}x_i
\prod_{\substack{1\le i<j\le4\\\mathrm{planes}}}(x_j^2-x_i^2).
$$

Polarizing and translating the scalar traces supplies these rows, inductively subtracting terms with translations on more than one slot. Signed permutation descent gives the full stable span after localization. A common power of the inverted invariant therefore kills the quotient.

If its annihilator has degree $2v>0$, each shifted generator of the quotient contributes at most the corresponding shifted coefficient of

$$
\frac{1-z^v}{(1-z)(1-z^2)(1-z^3)(1-z^4)}
=\frac{1+z+\cdots+z^{v-1}}{(1-z^2)(1-z^3)(1-z^4)}
$$

in half-degree. At half-degree $12m$ plus any fixed shift this is bounded by a quadratic polynomial in $m$, by choosing the exponents of degrees two and three first. The finite sum is eventually smaller than the cubic count above. Fix one such finite $m$. The [separated charge identity](../instanton_current_20261220/DRESSINGS.md#the-coefficient-test) factors the matrix of insertions through the shifted graph charge. Its rank is bounded by that quadratic using the stable minor at the shifted source. Dividing the matrix by the common nonzero output norm preserves rank. Its limit has at least the cubic rank, impossible by continuity of minors. This excludes the sequence and proves rank zero on a sufficiently small positive weak ray.

## What the comparison decides

The physical numbers at the middle spin are therefore

$$
528-0-2=526,\qquad 526-0-0=526.
$$

The incident ranks leave no further loss on either weak ray under the assumptions above, including by instantons. This argument places no bound on a rotation among the surviving products or on their norms. The coefficient $-960$ belongs to the ordered relative product calculation. The physical rank calculation uses no equality between that product and a renormalized coincident product at finite coupling. These weak limits do not supply the finite-coupling S-duality map.
