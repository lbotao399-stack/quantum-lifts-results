# Chamber integral of a rectangle

[Which rectangles](GRIDS.md) · [Regular factors](TELESCOPE.md) · [Independent calculation](grid.py) · [Transcript](grid.txt)

Use the displacements $a,b$ in [the two-parameter specialization](GRIDS.md). Put $A=a/2,\ B=b/2$. To the displacement of site $(i,j)$ add $A(i-i_0)+B(j-j_0)$, calling the result $z_{ij}$. For a moving rectangle take $i_0=j_0=0$ and for a fixed one take the centre $((p-1)/2,(q-1)/2)$. In the latter case the site reflected through the centre has the negative variable. We first take $A,B$ with positive imaginary parts. These shifts preserve the cone formulas since they translate the affine vertices without changing their normals.

## Small linear factors

* Each ordinary horizontal edge has denominator $(z_{\rm right}-z_{\rm left})^2-A^2$ and each vertical one $(z_{\rm top}-z_{\rm bottom})^2-B^2$. The selected differences are $A,B$, respectively.
* Write the four corners of an elementary square as SW, SE, NW, NE. Its two numerator factors are
  $$
  (z_{\rm NE}-z_{\rm SW}-A-B)(z_{\rm SE}-z_{\rm NW}-A-B).
  $$
* In a fixed rectangle take each reflected pair of edges or diagonals **once**. For $p$ even and $q$ odd the central horizontal edge has a single denominator $z_{\rm right}-A/2$ for $C$ or $z_{\rm right}+A/2$ for $B,D$. The former pole is above, the latter below. The corresponding vertical edge uses $B$ and the upper vertex. When both sides are odd the central vertex is fixed at zero.
* For both sides even there is only one numerator in the central square. In $D,C,B$ respectively it is
  $$
  z_{\rm NE}-(A+B)/2,\qquad
  z_{\rm SE}-(A+B)/2,\qquad
  z_{\rm SE}+(A-B)/2 .
  $$
* In the moving case the lower left site has the single anchor $1/z_{00}$ with the positive prescription.

For example in the original displacements a horizontal difference has small denominators $y$ and $y+a$, and the SE minus NW difference has numerator $y-b$. In the central square the unshifted small single numerators for $D,C,B$ are $y_{\rm NE},y_{\rm SE}-b/2,y_{\rm SE}-(b-a)/2$. These follow from the single-variable factors **before** imposing the mass relation. The integral uses $dz/(2\pi i)$ for every independent variable and absolute Jacobians for changes of coordinates.

## Why we can choose the integration order

For an affine fraction as in [the chamber prescription](CHAMBERS.md), consider a generic crossing of a Fourier wall perpendicular to a direction $u$ in the variables. Its jump is obtained by taking the sum of the ordinary finite residues along $u$ and then the residual chamber integral on the quotient. To see this split all affine poles generically. A contributing basis at the wall has all but one row annihilating $u$. Fix these rows and their vertex in the quotient. The last row contributes with sign determined by its pairing with $u$ in the difference of cones, converting the absolute determinant into the ordinary signed one-variable residue times the absolute quotient determinant. Summing the last rows proves the assertion, which continues to coincident labels. Thus decay of degree at least two in that direction removes the wall. At degree one only the $1/t$ coefficient along $z+tu$ matters.

For a full rectangle without the anchor the degree of decay is twice the number of edges across distinct values of $u$ minus the number of diagonals across distinct values. Assign a distinct orthonormal vector to each distinct value, denoting the vector at a site by $v$ with its site subscript. The degree equals the number of boundary changes plus
$$
\frac12\sum_{\text{elementary squares}}
\|v_{\rm SW}+v_{\rm NE}-v_{\rm SE}-v_{\rm NW}\|^2 .
$$
Indeed each summand is the number of edge changes around that square minus its diagonal changes. In a strip count each boundary edge twice. A constant boundary and nonconstant interior give at least four nonzero mixed differences, by the first and last rows departing from the boundary value and the two ends of each departure. Otherwise a nonconstant boundary changes at least twice. Hence the moving case has just the common translation as a possible degree-one direction after including the anchor. In variables relative to the lower left site the anchor separates, and the signed average is $1/2$ times the relative integral.

For a reflected rectangle extend $u$ by antisymmetry and take half of the full degree. The central edge has exactly the halved degree. In an even-even rectangle the single central numerator can change it by at most $1/2$. Boundary changes and noncentral square contributions occur in pairs. The central square contributes $0,2$ or $3$ to the full sum. Hence a degree below two after folding requires full degree two, with exactly two boundary changes and every mixed difference zero. A changed horizontal edge then propagates identically up and down the rectangle, precluding all vertical changes. The analogous assertion holds after rotation. Antisymmetry puts the single cut at the middle of an even side, with opposite constant values on the two halves. For such a cut both central diagonals, if present, change, giving no half correction.

Across a middle cut the leading coefficient removes every crossing edge and diagonal, leaving a full half-rectangle modulo translation. It has no further wall. Therefore each jump is constant along its own wall, independent of the sign at the other wall. The chamber value is a constant plus a linear combination of the two sign functions. Any average splitting each of these signs equally gives the same answer. In particular the signed-order average can be computed by integrating outer columns first and averaging the remaining middle signs symmetrically.

For precision, setting an integrated subset of Fourier variables to zero first means approaching zero in that subset while the remaining direction is generic. For the outer column below the integral in that column is absolutely convergent, locally uniformly in the remaining real variables. Indeed the horizontal and diagonal factors are bounded in product by a polynomial in the inner variables times $(1+|y_1|)^{-1}(1+|y_q|)^{-1}$. The vertical edges give $\prod_{j<q}(1+|y_{j+1}-y_j|)^{-2}$. Integrate the common translation by Cauchy–Schwarz and then the differences. This bound also gives distributional convergence after testing in the remaining variables with a Schwartz function. Equivalently, on generic Fourier chambers affine partial fractions give finite sums of exponentials with polynomial factors. The zero-frequency boundary values on the remaining generic chambers are those of the partial integral. No middle cut is supported only on a peeled pair of columns. The signs are consequently the signs on the smaller grid. The one-dimensional relative integrals below that have degree two have the same justification.

## Remove an outer column

Let $y_j$ be a rightmost column and $x_j$ the neighbouring one. Use this step for a moving rectangle down to width one, or a reflected one down to width one or two. At generic $x_j$ close with all Fourier entries for the column positive. A basis is a forest of vertical paths, each component rooted at one horizontal pole. Positivity selects $y_j=x_j+A$ at each root and positive steps $B$ away from the root. But the first such vertical step gives $y_{j\pm1}=x_j+A+B$, killed by one of the diagonal factors. Only the all-horizontal choice remains. Each horizontal pole gives $1/(2A)$. At adjacent rows the two diagonals give the negative of the vertical denominator. The column therefore contributes
$$
\frac{(-1)^{q-1}}{a^q}.
$$
This is independent of the neighbouring sites, so continues through coincidences. In the reflected case this step removes two reflected columns using one independent column. In the moving case the remaining chain contributes $b^{1-q}$. In a fixed width-one strip the integral is $b^{-(q-1)/2}$ for odd $q$, and $\lambda b^{1-q/2}/2$ for even $q$, where $\lambda=1$ for $C$ and $-1$ for $B,D$.

## Width two

Pair the right-column sites starting from opposite ends as $t_j\pm r_j$. Each pair gives Jacobian two and a horizontal denominator $4t_j^2-A^2$. For adjacent means $x,y$ let $\eta$ be the difference of their $r$ variables. At an unpaired middle site take its relative variable to be zero. The two vertical denominators multiply to
$$
D(\eta)=((\eta+x-y)^2-B^2)((\eta-x+y)^2-B^2).
$$
The numerator is $(x+y-A-B)^2-\eta^2$. The integrals of $1/D$ and $\eta^2/D$ over $\eta$ are $1/[4B((x-y)^2-B^2)]$ and $1/(4B)$ by the two upper poles. Including the Jacobian two gives the kernel
$$
\frac{(2x-A-B)(2y-A-B)+B^2}{2B((x-y)^2-B^2)}.
$$

Start with $R_0=1$. Integrate $x$ with this kernel, $R_m(x)$ and the denominator $4x^2-A^2$. The upper poles $A/2,y+B$ give
$$
R_{m+1}(y)=
-\frac{R_m(A/2)}{2A(-A+2B+2y)}
+\frac{(2y-A)^2 R_m(y+B)}
 {4B^2(-A+2B+2y)(A+2B+2y)} .
$$
At $y=A/2-B$ the residues cancel. Inductively all poles are below, at $-A/2-jB$ for positive integers $j$. In particular
$$
R_m(A/2)=(-1/(4AB))^m,\qquad R_m(\infty)=(1/(4B^2))^m .
$$
All integrations in the recursion decay at least quadratically. They can be performed before the final common translation with the same polynomial bounds in the remaining variables.

* For $q=2m+1$ the middle site has the central edge. The upper-contour value minus half the coefficient at infinity gives $R_m(A/2)-R_m(\infty)/2$ for $C$ and $-R_m(\infty)/2$ for $B,D$.
* For $q=2m$ the final pair has the central vertical denominator $4r_m^2-B^2$ and the central square numerator. The part odd in $r_m$ drops out by the symmetric average. The constant part of the numerator is $t_m-(A+B)/2$ for $C,D$ and $t_m+(A-B)/2$ for $B$. With the last Jacobian two the $r_m$ integral gives $1/(2B)$. Applying the same symmetric rule to $t_m$ gives
  $$
  \frac{(2\mathbf 1_{g=B}-B/A)R_{m-1}(A/2)-R_{m-1}(\infty)}{16B},
  $$
  where $g$ denotes the family. These two symmetric integrations are along the two possible cuts. The term odd in $r_m$ has degree two in the common mean, so carries no mixed jump.

At $a=1,b=-1$ the width-two result for odd $q$ is $\lambda/2$. For even $q$ it is zero for $C,D$ and $-1/4$ for $B$. The calculation at independent displacements matters in particular at the central square. [The replay](grid.py) compares the formula before restriction against signed-order chamber fractions with unshifted affine vertices.
