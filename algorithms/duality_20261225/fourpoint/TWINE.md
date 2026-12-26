# What is needed at the other cusp

[Uniqueness argument](JACOBI.md) · [Root checks](strings.py) · [Twisted string conventions](https://arxiv.org/abs/2103.06044)

Use $N=2,3$, with $(C_r)_0$ in type $C$. In the variables of (40), the other expansion of the coefficient at $\gamma$ is defined by
$$
 \exp\!\left(-\frac{N I_\gamma(z)}{2\pi i t}\right)
 \mathbb E_\gamma\!\left(-\frac{1}{Nt},\frac{z}{t}\right).
 \tag{41}
$$
All three chemical potentials in $z$ are scaled by the same factor. This is a change of cusp. It does **not** assume invariance under this change, or identify the result with the spatial twist at the same fugacities.

## Minimal extra input

Require that the principal parts of the two mass derivatives at real rational rotation coordinates in (41) are those of the following elementary answer. Use the same mass values $1,D$ for the charged series. Multiply these values by the perturbative logarithmic derivatives at each $m\alpha$, $m>0$,
$$
 d_\alpha\left[J_0(d_\alpha mF)\ \pm\ J_0(d_\alpha mE)\right],
 \qquad d_\alpha=N/n_\alpha .
 \tag{42}
$$
Here the sign refers to $\epsilon_\pm$. Thus the additional condition concerns only the poles at constant rotation coordinates. It specifies no regular term at any positive degree.

Indeed in each Kronecker term the nome modulus becomes $-1/(d_\alpha t)$. Theta inversion in (41), including the derivative factor $1/t$, replaces
$$
 K(x,y;n_\alpha\tau)\quad\longmapsto\quad
 d_\alpha K(d_\alpha x,d_\alpha y;d_\alpha t).
$$
The same substitution holds for the two $J$'s on the orbit since the extra linear terms cancel the derivative of the prefactor by the [inversion sum](JACOBI.md#modular-transformation-of-the-proposed-answers). The pairing proof for the constant terms preserves the root length. Thus the degree zero is exactly (42) times the corresponding value. All other coefficients of the proposed derivatives are Laurent polynomials. This proves regularity of the difference at the required real divisors under the stated condition.

## A sufficient physical interpretation

The following is an **additional hypothesis**, not a conclusion of congruence covariance. Interpret (41) as the untwisted parent trace with a diagram automorphism inserted along time, after removing the neutral coefficient. Require a particle expansion with that insertion and its powers, finite reduced spin traces symmetric in mass, and unit charged instanton values at the two masses for each insertion. Assume the same regularity allowing extraction of principal parts as in [the first cusp](JACOBI.md#inputs). Here is why these data suffice. They isolate what one would need to establish from a microscopic string construction.

Use the **sum** of the simple roots in each orbit to embed the degree lattice as in [the twisted compactification, (2.19)–(2.20)](https://arxiv.org/abs/2103.06044). For the four admissible foldings the positive root orbits have the following sizes.

| Parent | String labels | Fixed positive roots | Remaining positive orbits | Size of each remaining orbit |
|---|---|---:|---:|---:|
| $A_{2r-1}$ | $B_r$ | $r$ | $r(r-1)$ | 2 |
| $D_{r+1}$ | $C_r$ | $r(r-1)$ | $r$ | 2 |
| $D_4$ | $G_2$ | 3 | 3 | 3 |
| $E_6$ | $F_4$ | 12 | 12 | 2 |

To see the root statement, the simple orbits have no adjacent nodes. In the parent metric of squared length two, their sums have exactly the Gram matrix with long squared length $2N$. The product of the commuting simple reflections of one orbit acts on this subspace by the corresponding reflection. Therefore every positive root in the folded convention is the sum of an orbit of orthogonal parent roots, of size $d_\alpha$. Positivity follows from the common sign of all members. Distinct sums use disjoint orbits. Counting roots exhausts the parent by the table. Pairing with the simple sums identifies the parent Weyl vector with the image of $\rho$.

For the pinned lift, the eigenvalue on a fixed root space is one. Indeed each nonfixed orbit already gives one invariant line, and the rank of the fixed Cartan is the number of node orbits. The fixed algebras $C_r,B_r,G_2,F_4$ have as many positive roots as the total number of orbits. The dimension count requires every fixed root space to occur. For the usual fixed-algebra and orbit-algebra distinction see [Fuchs, Schellekens and Schweigert](https://arxiv.org/abs/hep-th/9506135).

In the logarithm of the particle trace, an orbit of length $d_\alpha$ contributes only at cover degree $m d_\alpha$, when the permutation trace is $d_\alpha$. The logarithmic denominator cancels it to $1/m$. Its charge is $m$ times the orbit sum, and all chemical potentials are raised to the cover power. Substitution into the perturbative coefficient of [(34)](BLOWUP.md) gives $1,D$ and exactly (42) after differentiation.

At positive degree, for an insertion $\sigma$ and cover $\ell$, a one-particle space of parent charge $\beta$ contributes to the logarithm only when $\sigma^\ell\beta=\beta$. Its charge in the exponential is the sum of the $\ell$ successive translates of $\beta$. Its numerator is the reduced trace of $\sigma^\ell$ with scaled arguments. Use induction on the parent momentum for **all** insertions at once. Proper covers already vanish at both masses by the induction hypothesis for the corresponding power. Single covers at fixed charge then vanish by the two specializations of the charged instanton factor. The same polynomial divisibility as at the first cusp proves that every differentiated positive coefficient is regular at real rotation coordinates. This proves the sufficient condition.

The [folding replay](strings.txt) checks every orbit sum, orthogonality of members, lengths, the Weyl vector and the restricted metric for both exceptional diagrams and two ranks of each infinite family. These tests of the charge convention do not supply the assumed dynamical trace.
