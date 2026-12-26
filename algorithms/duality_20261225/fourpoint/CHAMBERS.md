# The signed contour with colliding poles

[Result](SIX.md) · [Valuations](CURVATURE.md) · [Pole labels](arrangement.py) · [Local residues](chambers.py) · [Equal rotations](regulator.py)

With $F,V,P,e,\mu,b$ and the selections of [the two-variable integral](PINCH.md), put $\nu=0$ for $B,D$ and $k=2K+\nu,\ \nu=0,1$ for $C$. The full coefficient for $K$ variables is

$$
\begin{aligned}
Z_k={}&
\frac{(-b)^{K+\nu}}{2^\nu K!(1-e^2)^{K+\nu}(1-\mu^2)^K}
\left[\frac{P(\mu)}{P(1)}\right]^\nu\\
&\quad\times
\int\prod_{i=1}^K \frac{dx_i}{2\pi i}\,F(x_i)V(x_i)^\nu
\prod_{i<j}V(x_i+x_j)V(x_i-x_j).
\end{aligned}
$$

Use [the symplectic gauge prefactor](SP.md). The four pole labels initially have positive imaginary parts as in [Billò et al., (3.3)](https://arxiv.org/abs/1507.08027). After integration set $\epsilon_1=1+e,\epsilon_2=1-e,\epsilon_3=-1+\mu,\epsilon_4=-1-\mu$. At equal rotations $e=0$ and physical mass $\mu=i m$ one has $b=e^2-\mu^2=m^2$. There are two separate specializations to justify before extracting this coefficient.

## The chamber formula

Consider the covectors of the linear arguments $x_i,x_i+x_j,x_i-x_j$. At a selected pole $a$ of an even factor with argument $w$, use the two oriented denominators $w-a$ and $-w-a$, with the overall minus sign in the latter conversion from $w+a$. For the initial contours, each $1/(w-a)$ has the representation

$$
i\int_0^\infty e^{i(a-w)t}\,dt .
$$

Subtract the constant at infinity from each even factor when expanding by selected pole pairs. Terms with a missing integration direction have zero iterated finite residue. For a term spanning all directions, a basis of the subtracted factors gives an integrable bound by decay of degree two in each of its coordinates. The other factors are bounded. Thus its Fourier transform is continuous at zero. It suffices to approach zero along a generic direction $\xi$.

For a basis of oriented denominators with rows $A$, Fourier inversion imposes $A^{\mathsf T}t=\xi$, $t_i>0$. In the limit the weight is $1/|\det A|$ inside this cone and zero outside. For distinct affine hyperplanes the general result follows by partial fractions. A dependence of normals with nonzero affine constant expresses one as a linear combination of denominators, eliminating one of them in each term. Nonspanning terms have Fourier support on a proper subspace and do not occur in a generic direction. Equivalently, a simple vertex gives the regular factors evaluated there times the weight of its oriented basis. When the full even factors have nonzero constant parts, the omitted nonspanning terms still have no such vertex. These arguments first apply to independently displaced labels. The sum continues rationally.

Use the average over signs and orders of a superincreasing direction, each entry larger in magnitude than twice the sum of all smaller magnitudes. This average is allowed by signed permutation symmetry. Inverting a basis of this arrangement gives entries in $0,\pm1,\pm1/2$ by the graph description below. For each inequality the sign is decided by its largest nonzero entry. The routine `prob` in [chambers.py](chambers.py) removes that entry and counts the permitted signs recursively. Directions induced on disjoint sets of variables have independent signed orders, since the relative permutations of disjoint subsets in a uniform permutation are independent. The chamber functional therefore factorizes on a product of independent local arrangements. This step is important for several colours.

## Local calculation

At a vertex call the active oriented denominator rows $H$, and the numerator rows vanishing there $F_0$, both with multiplicity. In this paragraph $K$ counts the local variables. The surplus is

$$
d=|H|-|F_0|-K .
$$

A set of rows is pointed when some vector pairs strictly positively with every row. For signed edges this is a system of difference constraints on the signed coordinates and zero. The two edges for a row $x_i+x_j$ are $-x_i\to x_j,-x_j\to x_i$, and the other signs work the same way. A directed cycle obstructs strict feasibility. Conversely antisymmetrizing any strict ordering potential gives the required signed potential.

For a pointed cluster, the sum of its residues is regular in the offsets of the hyperplanes. Here is a direct Fourier justification. For a product of the local inverse linear factors, the fibre $A^{\mathsf T}t=\xi,\ t\ge0$ is bounded by pairing with the positive vector. Its integral against the exponential of the offsets is entire in those offsets. Along a generic ray to zero the fibre rescales, giving degree $|H|-K$ in the ray parameter before expanding the exponential. A polynomial numerator acts by differentiating in $\xi$ within the chamber. Degrees below $|H|-K$ therefore give zero in the limit. The statement for a regular factor follows by Taylor expansion on a fixed neighbourhood, or by grouping small displaced vertices. For the latter argument the offsets after rescaling are fixed, and every Taylor degree gains one power of the displacement. The same argument with distinct offsets gives the homogeneous functional at coincidence by continuity.

Consequently a pointed vertex of negative surplus gives zero. At nonnegative surplus take precisely the term of degree $d$ in the Taylor expansion of the regular product. Each resulting numerator row can be expanded in any chosen basis of the denominator rows. Cancel one denominator and continue. A rank drop gives zero. At a basis the cone formula above finishes the evaluation. This is `jk` in [chambers.py](chambers.py). It also proves that a pointed cluster at $e=0$ cannot generate negative powers of $e$ when the mass is generic.

### First specialization

For nonpointed intersections one cannot apply the coincident pointed rule. Keep $\epsilon_4=-1-\mu+\rho$ with the other three labels fixed. In particular the characteristic shifts are $\pm(\mu-\rho/2)$, and the last two numerator labels of $V$ are $\epsilon_1+\epsilon_3,\epsilon_1+\epsilon_4$. Use the same changes in the corresponding single-variable factors. These shifts come from the original measures before (3.5) and (3.15). The routine `shifts` also implements the alternative displacement of $\epsilon_3$.

At fixed generic $e,\mu$, rescale the displacements from the vertex by $\rho$. The common power is $\rho^{-d}$. The new local intersections are pointed, since any consistent dependence of denominator rows for independent pole labels holds also on the initial upper-half-plane contours. More explicitly, a positive dependence would imply a positive sum of selected labels equal to zero there. The parameters $1,e,\mu,\rho$ span the four equivariant labels linearly, and the Coulomb labels are generic. Thus negative surplus still gives zero. For $K\le6$ **every nonpointed vertex with nonnegative surplus has $d=0$** in each of the passes in [regulator.txt](regulator.txt).

One now needs the affine local sum with the regular factors held fixed. In `chamber`, expand an affine numerator in a basis of affine denominators plus the constant given by evaluating it at the basis vertex. This cancels a denominator or lowers the numerator degree. With only denominators left, a pointed set larger than a basis gives zero by the bounded-fibre argument. Otherwise subtract the basis expansion from a row with nonzero value at the basis vertex and divide by this constant. The resulting identity eliminates a denominator. This terminates at the basis rule or zero. Both choices of the independent equivariant displacement give identical answers on every nonpointed vertex of zero surplus. There is no negative power of $\rho$.

### Equal rotations at generic mass

At $e=0$ group the generic vertices at the same centre, retaining signed permutations. Compute the surplus $w$ there with **all** the colliding factors. A nonpositive surplus is harmless by scaling, and pointed clusters are regular as above. For each remaining cluster put $x=x_*+eY$ around its centre $x_*$. The singular factors and the volume form give $e^{-w}$. To prove regularity for arbitrary regular spectators it suffices to test the local residue on every monomial in $Y$ of degree below $w$. Any explicit powers of $e$ in a regular Taylor coefficient only decrease the required degree. It suffices to symmetrize exponents at equal positions and retain even powers at zero by the stabilizer of the centre.

[regulator.py](regulator.py) performs this test. At an individual generic vertex the local residue acts on a monomial by its value, gradient and, when the surplus is two, Hessian. In the nonpointed equal-rotation clusters the contributing generic vertices have surplus at most two. The code contracts these derivatives with the chamber moments of the remaining linear factors. All 12,593 symmetrized tests in the [output](regulator.txt) give zero. This proves the absence of a denominator $e$ in the full rational function at generic mass.

## Completeness for arbitrary rank

An independent set of $K$ denominators has one of two component types. A single-coordinate constraint anchors a tree. Otherwise a connected component has one cycle, unbalanced in signs, with trees attached. Following the cycle expresses the initial coordinate as half the sum of signed labels. A balanced cycle has deficient rank. Two edges between the same two vertices are allowed. Conversely trees are obtained by adding one leaf and cycles by listing their spacings. [arrangement.py](arrangement.py) does both, retaining a set of coordinates up to signed permutation and deduplicating a multiple intersection. The balanced radix encoding represents four times each coefficient in $1,e,\mu,u_1,\dots$ independently. Even for a difference of two coordinates and a further label the magnitude of each digit is at most $4(2K+2)<128$ in the tested range.

With algebraically independent Coulomb parameters each component is either fixed or translates by one signed colour. The same is true after identifying the rotations, since their identification cannot change a colour coefficient. Between distinct colours and between fixed and moving components every interaction is regular and nonzero at generic colours. One can keep all fixed components together, and group all components of each moving colour together. The singular arrangements then factorize. At a moving position only its own pair of characteristic factors and differences of moving coordinates are singular. Thus one formal colour label suffices, with identical singular data in all three families. The axial interaction of odd $C$ is regular at a moving colour. The checks for each separate group against arbitrary regular Taylor coefficients prove the equal-rotation assertion also for their products. The remaining [degree bound](CURVATURE.md) reduces the mass coefficient to one such group.
