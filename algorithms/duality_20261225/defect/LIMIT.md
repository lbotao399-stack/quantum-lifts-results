# A nonzero contour correction in every minuscule cube

[Three-colour formula](CUBIC.md) · [Composition](ARBITRARY.md) · [Coefficient checks](limit.py)

Let the magnetic gauge algebra be simple and let $b$ be any nonzero minuscule coweight. Cube the corresponding electric orbit character. Use zero theta angle and $y=\pi\Im\tau$ on the magnetic side. Write $\Delta I$ for the composed magnetic logarithmic mass response minus the response obtained by using the final midpoint integrals, with all screened weights and pole instantons included in both prescriptions. In the [root measure](ROOT.md) the limit is
$$
 \lim_{y\to\infty} e^{7y/4}y^{3/2-h^\vee}\Delta I
 =-\frac{32\sqrt\pi}{9}\left(\frac5{64}\right)^{h^\vee-2}
     \sum_{\substack{\alpha>0\ \mathrm{long}\\|\alpha\cdot b|=1}}
       \frac{c_{J_\alpha}}{c_K}<0 .
 \tag{18}
$$
Here $h^\vee$ is the magnetic dual Coxeter number. $K$ consists of the root lines orthogonal to $b$ and $J_\alpha$ consists of those lines in $K$ orthogonal to $\alpha$ too. For a root subsystem $R$ write $P_R$ for the product of its positive roots and $c_R$ for the normalized Gaussian expectation of $P_R^2$ in density $e^{-2 n_{\mathfrak g}|a|^2}$, using $c_\varnothing=1$.

| Magnetic algebra | Electric representation | Right side of (18) divided by $-32\sqrt\pi/9$ |
|---|---|---:|
| $A_{N-1}$ | Exterior power $k$ | $(5/16)^{N-2}/[(k-1)!(N-k-1)!]$ |
| $B_r$ | Symplectic vector | $2(5/16)^{2r-3}/(2r-3)!$ |
| $C_r$ | Odd spinor | $(5/8)^{r-1}/(r-1)!$ |
| $D_r$ | Vector | $2(5/16)^{2r-4}/(2r-4)!$ |
| $D_r$ | Either chiral spinor | $(5/16)^{2r-4}/[(r-1)!(r-2)!]$ |

At $D_4$ the last two coefficients coincide. At three colours the limit is $-10\sqrt\pi/9$, as follows independently from [the entire function of $y$](CUBIC.md#normalization-and-sign). At the two signed rank-four points with magnetic coupling $\tau=i$ the [direct enclosures](checks.txt) give
$$
 -0.257<\Delta I_{B_4}<-0.256,\qquad
 -0.263<\Delta I_{C_4}<-0.262 .
$$

## The exponential and the sign

In the cube the three steps are in the Weyl orbit of $b$. By the triangle inequality a maximal norm charge is $v=3b$ or its Weyl translate. Equality requires three identical steps. The bare exponential for $v$ is $e^{y n_{\mathfrak g}|v|^2/2}$. For a pairing of magnitude three, [the last term of (9)](CUBIC.md#the-third-shift) replaces the axial midpoint shift by evaluations at zero and $i$. It changes the axial exponential from $e^{9n_\alpha y/4}$ to $e^{n_\alpha y/2}$. Thus the smallest loss is $7y/4$, reached only at maximal norm and a long active root. There is such a root because the long roots span the Cartan space. All other contributions have strictly larger losses, and at each rank there are finitely many terms with polynomial prefactors.

Choose the sign of a long active $\alpha$ so that $\alpha\cdot b=1$. Write $s=\alpha\cdot a$ and remove the axial component of $3b$, leaving $w=3b-3\alpha^\vee/2$. For a different root line its pairing with $\alpha^\vee$ is zero or has magnitude one. Reflection pairs the nonorthogonal lines. In each pair choose the orientations so the pairings are $1,-1$. The pairings with $b$ then differ by one and have magnitude at most one. Reversing both and exchanging them if needed, they are $1,0$. Their two evaluations on $w$ equal $3/2$.

At the perpendicular saddle the derivative of the first discriminant at $s=0$ removes its axial factor. For a reflected pair the remaining two factors there give $(3i/4)^2=-9/16$. At $s=i$ in the other discriminant the same pair gives $(-3i/4+i/2)(-3i/4-i/2)=-5/16$. Compared with the bare active constant $9/4$, the pair therefore contributes
$$
 \frac{(-9/16)(-5/16)}{9/4}=\frac5{64}.
$$
Every perpendicular active root retains its bare constant. The axial factor gives $4/9$ from the bare denominator, and the two orientations of the derivative in (9) give $-8\pi$ after evaluating the other axial factor at $i$. Omitting the normalized axial integration supplies $\sqrt{y/\pi}$. All maximal contributions have the same negative sign.

## The power and the Gaussian constants

By the adjoint trace identity,
$$
 \sum_{\beta>0}(\beta\cdot\alpha^\vee)^2=2h^\vee .
$$
The axial root uses four units. The remaining nonzero summands come in pairs of ones, giving $h^\vee-2$ reflected pairs. Their inactive members account for all of $K$ outside $J_\alpha$. With perpendicular coordinates scaled by $y^{-1/2}$ the leading discriminant squares in the bare integral and in the residue are therefore $y^{-|K|}c_K$ and $y^{-|J_\alpha|}c_{J_\alpha}$, counting positive lines. The leading coefficient can be taken termwise since the shifted products are polynomials. The orbit multiplicity cancels in the ratio. This proves (18).

For the table, in coordinates of independent Gaussian variance $v_0$, the normalized expectations of the squared ordinary Vandermonde in $m$ variables and of the determinants of odd and even powers are respectively
$$
 v_0^{m(m-1)/2}\prod_{j=1}^m j!,\qquad
 v_0^{m^2}m!\prod_{j=1}^m(2j-1)!,\qquad
 v_0^{m(m-1)}m!\prod_{j=1}^m(2j-2)! .
$$
Replace each power column by its monic Hermite polynomial and expand both determinants, using the norm $j!v_0^j$. For the ordinary Vandermonde the mean coordinate drops out. The subsystems $K,J_\alpha$ use the following lists, omitting empty factors.

| Case | $K$ | $J_\alpha$ | Variance |
|---|---|---|---:|
| $A$ | $A_{k-1},A_{N-k-1}$ | $A_{k-2},A_{N-k-2}$ | $1/4$ |
| $B$ | $B_{r-1}$ | $B_{r-2}$ | $1/4$ in the coordinates of the short roots |
| $C$ | $A_{r-1}$ | $A_{r-2}$ | $1/8$ |
| $D$ vector | $D_{r-1}$ | $D_{r-2}$ | $1/4$ |
| $D$ spinor | $A_{r-1}$ | $A_{r-3},A_1$ | $1/4$ |

For $E_6,E_7$ the same limit in the root prescription uses (18) directly. Its physical interpretation has the [exceptional pole-measure assumption](../fourpoint/GEOMETRY.md).
