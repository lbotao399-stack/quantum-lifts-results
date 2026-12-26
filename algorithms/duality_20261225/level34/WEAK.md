# What the weak-coupling test excludes

[Counts](README.md) · [Formal first matrices](RANKS.md) · [Every residual partner](physical34.txt) · [Contour projections](contour34.txt) · [Physical relation ranks](weakrelations.txt)

The state and marked product dimensions in [the comparison](README.md) hold at each sufficiently small nonzero Yang–Mills coupling $g_{\rm YM}$ along either fixed weak ray, **under the following inputs**. The proof makes no assumption of analyticity at zero.

* Use the [finite spectral graphs, separated Ward identities and convergence](../../so9_sp4_window_20261221/PHYSICAL.md), including the gap, limiting metric and centralizer with radial adjoints. Include the graph after the first pairs and the finitely many additional scalar dressings used below. Exclude extra branches.
* Use the [renormalized current comparison](../../n4_current_20261221/README.md). For the product ranks use the [regular short product and contour Ward laws](../../quantum_fortuity_20261224/CUSP.md#physical-inputs) with their ordinary free limits, and the [common prescription before harmonic projection](../../quantum_fortuity_20261224/PHYSICAL.md#an-order-two-zero-of-the-physical-product) through first order in both families and through second order on the indicated orthogonal relations. The remainder divided by the last retained power tends to zero. Use the same weak limits for the quartic contour acting on the factors below. We derive the required dotted terms from ordinary free contractions.
* For a claim about a separately resolved instanton or anti-instanton coefficient add the [ordered sector hypotheses](../../instanton_current_20261220/DRESSINGS.md#the-coefficient-test). The continuous argument concerns the total rank on this branch.

## State differential

For $Q=Q^4_-$ the first split is $g_{\rm YM}Q_0/(4\pi)$. At power two the [active-leg count and parity](../RANK3.md#physical-inputs-and-the-first-charge) give $i-o=v-1$ with $i,o$ the numbers of active inputs and outputs and $v$ the change of each dotted count. At this order $i+o$ is even and at most four, and $v\le1$. The negative choice $i=1,o=3$ exceeds the total available spin on the outputs. First-order normal-product spectators vanish on saturated letters and graph changes on a cycle give a split boundary. Thus $v=1$ even at the new odd harmonic lengths. The orthogonal root coefficients are the [previous two coefficients](../../so9_sp4_33_20261221/PHYSICAL.md#the-first-loss)
$$
 -\frac{\mathrm i}{64\pi^2}(-84)=\frac{21\mathrm i}{16\pi^2},
 \qquad -\frac{\mathrm i}{64\pi^2}(-30)=\frac{15\mathrm i}{32\pi^2},
 \qquad \mathrm i^2=-1 .
$$
The resulting first ranks at level 34, by letter counts $10,12,14,16$, sum to
$$
 3\,459+48\,105+8\,694+45=60\,303 .
$$
The [symplectic first map](../../so9_odd_20261222/symplectic/README.md#all-state-shifts) is zero. Positivity removes both members of each orthogonal pair.

Suppose a residual matrix is nonzero on a sequence tending to the cusp. Choose the least such level, divide the entire residual matrix there by its norm and take a convergent subsequence. Its limit has unit norm. Separated insertions kill leading products, the centralizer intertwining law kills translates from lower levels, and any image vanishes on diagonal jets. For the last assertion use the [two separated tests](../../so9_sp4_window_20261221/PHYSICAL.md#diagonal-obstruction). A nonzero diagonal coefficient admits $\binom{m+3}{3}$ independent scalar dressings at added scalar degree $24m$. At fixed transverse charges the localized classical quotient is zero after inversion of the discriminant. Finiteness over the four power sums therefore bounds the shifted source rank by a finite sum of quadratics in $m$. Choose a single integer $m$ making the former count larger. The rank bound on the original shifted graph persists under the common division by the norm and passage to the limit, by vanishing of minors. No survival assumption on individual dressed classes is needed.

[physical34.py](physical34.py) indexes 9,476 Taylor diagram and length positions by 7,676 lowest physical labels. For row lengths $t$ and letter number $Y$, put $h=|t_{>3}|$ for the number of boxes below row three. The conserved doubled charges at the compact top are $2t_i+h$ for $i=1,2,3$ and the right spin doubled is the number of ones below row three. The excess $2J_L=|t|-Y$ decreases by one. Match every adjacent top including **arbitrary** change of dots. The same index reproduces all [earlier cases](../../so9_sp4_33_20261221/data/partners.csv). At the new level,
$$
\begin{array}{c|rrr}
 &\text{possible}&\text{nonempty}&\text{possible diagonal kernel}\\ \hline
 SO(9)&28&12&3\\
 Sp(4)&60&31&7
\end{array}
$$
The last column retains any target whose dimension exceeds the marked diagonal rank. Write $A=1,B=2,\ldots$ for the rows and subscript each diagram by its letter count.

| Source | Remaining targets | Lower origin of the source |
|---|---|---|
| $SO(9), FDDB_{12}$ | $ECCBB_{12},GEE_{14}$ | $FCCB_{12}$ |
| $SO(9), GDCB_{12}$ | $HED_{14}$ | $FCCB_{12}$ |
| $Sp(4), ECCBB_{11}$ | $DBBBBB_{11},FDDB_{13},GEE_{14}$ | $EBBBB_{11}$ |
| $Sp(4), FCBBB_{11}$ | $GDCB_{13}$ | $EBBBB_{11}$ |
| $Sp(4), FECB_{13}$ | $EDBBB_{13}$ | $FEBB_{13}$ |
| $Sp(4), GDCB_{13}$ | $FCBBB_{13}$ | Two lower products |
| $Sp(4), HCCB_{13}$ | $GBBBB_{13}$ | Two lower products |

In the first four rows each outside copy is a vertical extension of the indicated earlier primitive. Lowering and raising have positive composite on that strip, and all first hits lie in stable classes. The fifth is the [nonzero translated simple column](../../so9_odd_20261222/MARKED.md#first-coefficients). In the final two rows the [two independent products](../../so9_odd_20261222/symplectic/RANKS.md#proper-products) are a length-eleven state times a quadratic scalar or a translated quadratic. Their factors have survived at lower levels. Taking the weak limit of the corresponding products gives two independent closed vectors on the graph, exhausting each two-dimensional space. Every possible source is killed. This contradicts unit norm.

## Column lower bounds for the physical product

For a marked relation represented by $A_0$ in the ideal of trace identities, work first with the universal cochains. Align the product by a boundary so its constant term is $A_0$. With $Q_1$ the first ordered correction, the first physical coefficient has connecting image
$$
 \frac{\mathrm i}{8\pi}[Q_1 A_0].
$$
This is the [current identity before specialization](../../quantum_fortuity_20261224/PHYSICAL.md#why-only-the-current-enters). A difference closed in the universal complex gives a leading marked vector. Thus all 14,561 symplectic gains and the fifteen orthogonal components from $FECB_{14}$ are realized. The latter are already detected on classical identity cycles, without using the three leading relations created by state hits.

For the orthogonal double zeros at $FEE_{14},EEEA_{14}$ solve $Q_0 A_1=-Q_1 A_0$ in the ideal. Subtract the corresponding order-one products and boundaries before specializing. The component with two more of each dot in the second physical coefficient has connecting image
$$
 \frac{1}{64\pi^2}[Q_2 A_0+Q_1 A_1]
 =\frac{1}{64\pi^2}[Q_1 A_1] .
$$
Here $Q_2$ is the direct order-two term. Its vanishing on these particular inputs follows from the [five-slot test](../../quantum_fortuity_20261224/PHYSICAL.md#why-only-the-current-enters). The earlier tests supply at level 34 another $45+12$ components from these two Taylor types. The translations to $FFE_{14},GEE_{14}$ add $3+6$. Lowering recovers their parents, so the translated reductions remain independent modulo the earlier image. The lowest copies at $FEE,EEEA$ have excess two, and those at $FFE,GEE$ have excess three. At each of these lowest inputs at least one dotted count is zero. Negative shifts are impossible and the shift-zero component there is already leading marked. The higher substitution components can be taken by acting on these limiting vectors. The double zeros live at excess two or three and the new orthogonal simple zero at $FECB_{14}$ has excess two with different lowest compact labels. The column count uses the full substitution modules, including descendants. Thus the double gains give $23+45+12+3+6=89$ through the new cutoff.

## The ten possible extra inputs

On a sequence of fixed ranks take limiting images and kernels of marked evaluation. Continuity puts the leading image inside the limiting image and the limiting kernel inside the leading kernel. Rank-nullity gives equal characters for the two differences. The [adjoint and character argument](../../quantum_fortuity_20261224/CUSP.md#how-to-exclude-arbitrarily-small-additional-product-coefficients) gives equality also for lowest copies under the two substitutions of flavours and dots. In particular a new positive rank at 34 must use an input with the same compact lowest labels as one of the remaining outside types. No sign or magnitude condition on the change in dots is used. The old comparisons fix the multiplicities at all lower levels and therefore their descendant characters.

The complete test using all even input lengths is [listed here](physical34.txt). The two columns headed “used” count gains at the same lowest labels already forced by the preceding lower bounds. There are no other available inputs with a leading kernel at those labels except the ones displayed.

| Input | Free | Leading kernel $SO(9)$ | Used | Leading kernel $Sp(4)$ | Used | Limits of exact relations |
|---|---:|---:|---:|---:|---:|---:|
| $DDCBB_{12}$ | 62 | 10 | 0 | 10 | 0 | 10 |
| $ECCBB_{12}$ | 102 | 16 | 0 | 16 | 0 | 16 |
| $FDDB_{12}$ | 546 | 12 | 0 | 12 | 0 | 12 |
| $GDCB_{12}$ | 1142 | 23 | 0 | 23 | 0 | 23 |
| $GDCAA_{12}$ | 1730 | 45 | 0 | 45 | 0 | 45 |
| $HCCAA_{12}$ | 1116 | 31 | 0 | 32 | 1 | 31 |
| $GDCB_{14}$ | 422 | 160 | 0 | 161 | 1 | 160 |
| $HCCB_{14}$ | 289 | 93 | 0 | 94 | 1 | 93 |
| $FFE_{14}$ | 104 | 29 | 1 | 29 | 1 | 28 |
| $GEE_{14}$ | 197 | 64 | 1 | 64 | 1 | 63 |

[weakrelations.py](weakrelations.py) generates the last column from lower relations, using just the indicated products, translations and contour components. At a lower input having no possible gain and leading kernel equal to the full diagonal kernel, take that kernel. This is justified on the symplectic side by the earlier identification of the kernel after the simple coefficients, and on the orthogonal side by the [earlier exhaustion through 33](../../quantum_fortuity_20261224/CUSP.md#the-signed-families-without-a-dot-filtration). More explicitly, through 32 the only orthogonal loss from the leading kernel is at $FEE_{14}$, where we generate its 29 surviving directions instead. Use the equations on the actual components needed by the output. Removing a last translation costs at least two levels. Removing a positive product costs at least four. Thus those parents have level at most 32. The two computations use 251 and 239 with independent plane coordinates. These are lower bounds by lifting the minor solves for the known parent ranks.

The restricted contour choices and their effects are
$$
\begin{array}{c|l|rr}
 \text{row}&\text{parents at length twelve}&\text{before}&\text{after}\\ \hline
 FEE_{14}& EEC,FEB &28&29\\
 GED_{14}& GDB &82&84\\
 GDCB_{14}& GDB &158&160\\
 HCCB_{14}& HCB,FCBB &91&93 .
\end{array}
$$
Keeping only the first, third and fourth operations left just 61 of the required 63 columns at $GEE_{14}$. Including $GDB\to GED$ before translation supplies both missing columns. The first two rows are undotted and use the [earlier free contour calculation](../../quantum_fortuity_20261224/CUSP.md#the-29th-relation). Here is the check on the other two.

## The dotted terms use a scalar quartic

Take the constant-weight descent contour of the twice translated $\operatorname{Tr}(x_k^4)/4$, with the translations in the two flavours other than $k$. Use [Kibe, van Leuven and Mathieson](https://arxiv.org/abs/2612.11948), (3.34), (3.51)–(3.52) and (A.20)–(A.24). In a free descendant exactly one letter is transformed. The other separated BPS propagators vanish. Hence there is exactly one contraction. In each contraction the uncontracted factors at the moving point multiply the holomorphic weight of (3.52). On a diagonal plane write $X_k$ for the undifferentiated scalar. The part linear in the field strength $f$ is $X_k^3 f$. Thus for an incoming $\lambda_{\dot\alpha}$ the pairing with $f$ differentiates the **whole** spectator cube,
$$
 \partial_{\dot\alpha}(X_k^3)=3X_k^2\partial_{\dot\alpha}X_k .
$$
Each further holomorphic derivative at the origin differentiates that weight once more. Scalar and complementary two-flavour fermion pairings evaluate the weight itself. Their signs and the relative factor of the derivative pairing are fixed by the same quadratic contour giving the Poincaré supercharge. With the odd generating series $C$ the free variation therefore replaces $\partial_{\theta_k} C$ in the quadratic action by $(\partial_{\theta_k} C)^3$. The four cyclic choices cancel the fourth in the trace. The cube of an even Lie-algebra-valued field is again of negative form transpose for either signed group. This gives the [plane variation](../../so9_sp4_marked_20261221/CURRENT.md#tree-action) with the same derivation on all dotted jets. An independently dotted current has not been used.

It remains to check that taking **only flavours** on the inserted horizontal triple reaches the required projected component. The two dots at the lowest top form a horizontal pair on transposed paths. Interchange this pair and the three inserted boxes. [contour34.py](contour34.py) uses the ordinary rational matrices of adjacent transpositions, checks the Coxeter relations, and traces the product of the two rank-one projections after interchange.

| Flavour part of parent | Dotted parent | Target | Paths | Squared overlap |
|---|---|---|---:|---:|
| GD | GDB | GDCB | 5 | 1 |
| HC | HCB | HCCB | 5 | 1 |
| FCB | FCBB | HCCB | 30 | $154/243$ |

In the first two cases the skew diagram is $(3,2)$, containing just one copy of the product of the symmetric pair and triple. In the third the two sets of boxes have disjoint rows and columns. In an orthogonal path basis the complete interchange must use every crossing. The contribution of each crossed content difference $d$ to the squared coefficient is $1-1/d^2$, with content equal to column minus row. The two dots cross differences $(9,10,3)$ and $(8,9,2)$, respectively. The independent product is
$$
 \left(1-\frac1{81}\right)^2
 \left(1-\frac1{100}\right)
 \left(1-\frac1{9}\right)
 \left(1-\frac1{64}\right)
 \left(1-\frac1{4}\right)=\frac{154}{243} .
$$
This proves nonvanishing for precisely the needed polarizations.

At these parents $j=28$ and the excess is one. Leading multiplication is onto in that space in both groups. The simple symplectic gain at 28 has excess two. Lift the relations continuously by an invertible minor, using scalar identities to keep trace degrees at most eight in the correction. For a factor of degree $m$ and excess $h$ the hook has at most $2+h$ dots. With total excess one the bounds are
$$
 j_{\rm factor}\le2(m+h)+2+h\le21,\qquad j_{\rm after\ contour}\le27 .
$$
At those outputs leading multiplication is onto in both groups. For the prescribed free contour expression on a factor subtract the small discrepancy using an invertible leading minor. This gives a bounded expansion with the required limit. The contour derivation law on an exact relation now gives an exact relation with the computed reduction. This proves the last column of the ten-row table without assuming the positive-order contour formula. It exhausts every competing input. Thus no further product gains fit, including effects invisible to every power expansion.

## Mixed products at the physical ends

At level 30 choose continuous lifts with the indicated limiting primitive. In the first two channels of the [quadratic product](../mixed/README.md) the projection after restriction to one plane and scalar degree four already has nonzero **reduction** in the lower quotient: the factors are $1$ and $1/3$, and the rank descent is a unit. Thus the limiting products are independent modulo all leading and divided columns in these channels. This uses restriction on the formal limiting vectors alone. In the symplectic case any divided column at the same labels has the first physical reduction just computed. In the orthogonal case the only double columns in the comparison have higher left excess or other lowest labels. In particular a descendant of an earlier column cannot cancel a nonzero lowest projection. Independence on the physical quotient persists by continuity.

For the third channel the product in the quotient is killed by the reverse substitutions. They are contour derivations, the quadratic is killed, and the primitive maps into the wholly marked lower space. At the labels $(14,12,8,0)$ and excess two the only possible lowest types are $GFD_{15},FECB_{14},EDBBB_{13}$. None remains in the quotient. Thus the stack of reverse operations at that charge is injective on the limiting quotient and stays injective nearby. The fifteen components give no additional quotient products. This proves the quotient count $1\,659-45=1\,614$ under the same assumptions. It does not identify the physical structure constants in the marked image.

The argument compares two weak rays separately. It neither evaluates a fixed instanton integral nor transports operators between inverse couplings.
