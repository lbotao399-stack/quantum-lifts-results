# Six contour variables at arbitrary classical rank

[All charges by another method](ALL.md) · [Root coefficient](SHORT.md) · [Contours](CHAMBERS.md) · [Which terms survive](CURVATURE.md) · [Moments](moments.txt) · [Equal rotations](regulator.txt) · [Independent calculation](direct3.txt)

For the instanton measures specified in [the two-variable calculation](PINCH.md) and [the symplectic normalization](SP.md), the following table gives the **second physical mass derivative of the instanton coefficient minus the full sum of (10)**. The rank is $r$. The columns use the instanton numbers in their headings.

| Integration variables $K$ | $B_r$, $k=K$ | $D_r$, $k=K$ | $C_r$, $k=2K$ | $C_r$, $k=2K+1$ |
|---:|---:|---:|---:|---:|
| 1 | $-2r+3/4$ | $-2r-1/4$ | $-2r-3/4$ | $-4/3$ |
| 2 | $-3r+1/8$ | $-3r-3/8$ | $-3r-5/8$ | $-6/5$ |
| 3 | $-8r/3+1$ | $-8r/3-1/3$ | $-8r/3-1$ | $-8/7$ |
| 4 | $-7r/2-3/16$ | $-7r/2-7/16$ | $-7r/2-9/16$ | $-13/9$ |
| 5 | $-12r/5+9/10$ | $-12r/5-3/10$ | $-12r/5-9/10$ | $-12/11$ |
| 6 | $-4r+1/6$ | $-4r-1/2$ | $-4r-5/6$ | $-14/13$ |

For $C_r$ at charge one the difference is $-1$. Since the difference is independent of the Coulomb parameters, multiplying by the instanton phase and applying the coupling Laplacian kills it. Every positive charge in these ranges vanishes to at least second order in the mass before differentiation. Thus products of lower positive charges cannot change the second derivative of the logarithm. The conjugate modes follow by conjugation. The [Gaussian integral](UNITARY.md) applied to each orbit therefore gives exactly the corresponding mode of the proposed lattice for every $y>0$, with the short-root rescaling in [the pole test](SHORT.md).

These are finite ranges of instanton numbers with no rank cutoff. They include the moving square $2\times2$, the axial square $3\times3$ at symplectic charge nine and both moving rectangles $1\times6$ and $2\times3$. They test an integrated four-point function. The term carrying instanton number does not calculate a supercharge matrix element on local BPS states.

## From the contour moments to the answer

The calculation uses the following order.

1. [Localize the contour](CHAMBERS.md) before identifying the four pole labels. At generic mass check that the full coefficient has no pole at equal sphere rotations.
2. [Separate the centres](CURVATURE.md) and compute the two lowest orders along $e=t,\ \mu=s t$ as rational functions of the indeterminate $s$. Only a single colour or the fixed positions can contribute. All dependence on other colours stays in the regular product.
3. [Multiply these moments](principal.py) by that product and its first derivatives. Compare first at the pair poles and then at the single-colour poles. No interpolation in rank enters the calculation.

### Pair divisors

Let $p\le q$ and $pq=K$, with $h=p+q,\ d=q-p$. Write $v=\pm u_i$ and $P_0(x)=\prod_{j\ne i}(x^2-u_j^2)$. For $B,D$ and even $C$ the moving answer for this sign, colour and rectangle is the operator

$$
-\frac{h^2-2K}{K^2(1+\delta_{pq})}
-\frac{h d^2}{2K^2(1+\delta_{pq})}\,\partial_h\big|_K
$$

applied to

$$
\frac{4K}{h}\,
\frac{2v+h}{(2v+h+p)(2v+h+q)}
\,\frac{P_0(v+p)P_0(v+q)}{P_0(v)P_0(v+h)}
\begin{cases}
v+h & D,\\[2pt]
(v+p)(v+q)/v & B,C .
\end{cases}
\tag{15}
$$

For $p=q$ omit the derivative. For $p<q$, use $p'=-p/d,\ q'=q/d$. This equality is checked for every surviving moving profile by matching the scalar, every linear factor with its multiplicity, and every coefficient of a logarithmic derivative. The reversed profile gives the opposite sign of $v$. The odd symplectic calculation has no moving part at this order.

To see the pair residues, (15) is the moving residue of (12) with $z=h$ for $D$ and $z=d$ for $B,C$. For instance the two factors of the selected colour in the numerator give $pq(2v+p)(2v+q)$, while the two denominator factors give $2v\,h(2v+h)$ after differentiation in the argument of $P$. The change of variable supplies a factor of two. The extra factor from (12) cancels $2v+p,2v+q$. On adding the two colliding residues the calculation of [the pair hyperplanes](DOUBLE.md#pair-hyperplanes) gives

$$
\frac{4K^2}{h^2}\,\frac{P_\perp(d)}{P_\perp(h)}
$$

as the simple residue at $u_j-u_i=h$. The same cancellation holds for a square. The operator above gives precisely (11). These are long roots for $B,D$ and short roots for $C$. Unshifted pair poles are at most simple and cancel by permutation and sign symmetry.

### Single-colour divisors

Here [the comparison](principal.py) works in the variable $x=2u_i$ and uses a free spectator $u_j$. At each positive pole, a term in the principal part is stored as a scalar times a product of linear factors in the free spectator, with an optional sum of simple fractions in that spectator. Multiplication of the product over $j\ne i$ and addition of the logarithmic derivatives over the same colours extend the equality to any rank. Identical rational products are collected before the coefficients are compared. No presumption of linear independence is necessary.

More explicitly, for an axial root put $j_*=1$ for $C$ and $j_*=2$ for $B$. Its coordinate is $x/j_*$. Take $pq=k$ for $C$ and $pq=k/2$ for even $B$. The target pole is $x=j_* h$. With $P_0$ as above, its common spectator factor is

$$
\frac{P_0(j_*d/2)}{P_0(j_*h/2)} .
$$

Write $L_0=P_0'/P_0$. The required double and simple coefficients after dividing by this factor are

$$
-\frac{2j_*^2d^2}{h(1+\delta_{pq})},\qquad
-\frac{8pq\,j_*}{h^2(1+\delta_{pq})}
-j_*^2 d\,L_0(j_* d/2)
+\frac{j_*^2d^2}{h}\,L_0(j_* h/2).
$$

This is (11), including the Jacobian in each pole order. All remaining positive polar coefficients in the actual sum vanish. In particular there is no axial pole for $D$ or for odd $B$ charges. The program also checks that the unshifted axial poles are at most simple. Sign invariance removes them.

At generic common infinity each factor involving a spectator tends to one and its logarithmic derivative goes to zero. In (15) the scalar tends to $2K/h$. Summing over the two signs after applying the operator gives $-2(1/p+1/q)/(1+\delta_{pq})$ per colour. The fixed profiles give the rank-independent column entries. A rational function with no finite poles and a finite generic scaling limit is constant. This proves the table.

## Replay

Use Python 3.11 or later with python-flint and assertions enabled. Run from this directory.

~~~sh
set -eo pipefail
for name in regulator moments direct3
do
    python3 -Bu "$name.py" | diff -u "$name.txt" -
done
~~~

* [regulator.py](regulator.py) resolves the generic nonpointed vertices in two ways and checks the negative Laurent coefficients at equal sphere rotations. Its [transcript](regulator.txt) records 710 generic nonpointed vertices with nonnegative surplus, 3,692 potentially singular nonpointed equal-rotation clusters and 12,593 moment checks. Counts are sums over passes, including the families separately.
* [moments.py](moments.py) enumerates 3,584,653 candidate orbits across those passes. At each $K$ the first pass uses a single formal moving label and is shared by all even-contour families. The next four passes use fixed centres for $B,C,D$ and odd $C$. The [transcript](moments.txt) lists the nonzero order-one or order-two moments and the comparison after multiplying the regular factors. The largest common denominator degree in $s$ is 44.
* [direct3.py](direct3.py) computes the three-variable answer without curvature selection, orbit probabilities, partial-fraction chamber recursion or principal-part reconstruction. It enumerates all invertible triples of covectors by cofactors and displaces the pole pairs before combining them. Two displacements in signed orders of the same kind give identical weights. A direction across a wall changes the individual weights and preserves the summed Laurent coefficients through the required order. [Twenty-four comparisons](direct3.txt) use two rational Coulomb points and three slopes in each of four sectors. The earlier [two-variable Fourier tests](DOUBLE.md) and [odd tests](FIVE.md) supply separate checks at smaller charges.
