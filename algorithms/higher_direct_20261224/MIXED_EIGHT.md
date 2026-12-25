# An eighth differential on a mixed target

[Direct actions](README.md) · [Pure-power exclusion](EIGHTH.md) · [Nonlinear substitutions](SHEARS.md) · [Exact calculation](mixed_eight.py)

In the [relative ordered complex](../so_d4_20261220/PROOF.md#terminal-complex) with its stated comparison hypotheses, fix
$$
 N=36+d,\qquad p=18+d,\qquad d\ge3 .
$$
The [pure powers](EIGHTH.md) of $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ never first receive $d_8$ for $N\ge9$. Here keep **four copies of each scalar flavour** in the target. At $SO(39)$ the level is 126. The three flavour counts, two dotted orders and length are
$$
 (12,12,12;9,9)_{53}\xrightarrow{\ d_8\ } (4,4,4;17,17)_{46}.
$$

Use the [shifted Pfaffian and columns](SEVENTH.md#full-residue). For $i=0,1,2$ take the classical part of $C_{4,i,0}^{(0)}$, where the superscript is the number of added planes. Equivalently take the coefficient $W_{4,i,0}^{(0)}$ at spectral argument one, with all six shifts and $i$ linear marks $X_H\lambda_+\lambda_-$ in the axial column. This is an actual first-jet target. Its mixed power is $m=p-7-i$, and the factor on the native coefficient is $i!m!/(2^mD_{4,0})$ with $D_{4,0}=4!5!6!/2$. At $d=3$ the factors for one and two marks are $3003/4096$ and $231/1024$.

For each of $i=1,2$ the construction below gives a leading primitive $V$ with
$$
 d_8[V]=-[C_{4,i,0}^{(0)}]_{\rm classical}\ne0 .
$$
Only the classical term is used inside the page class. These two nonvanishing tests do not by themselves determine the rank on their span.

## Isolating the two targets

Take [equation (1)](SEVENTH.md#full-residue) at $c=N-p-2=16$. For starting grade $j$, number $w$ of linear marks and choice $t=0,1$ of the original or [paired cubic](PAIRED.md) insertion, use the rows
$$
 8\le j\le12,\qquad
 0\le w\le\min(2j-16-3t,\ j-3t,\ 18-j-t).
$$
Order by $j,t,w$. The last bound fixes the same list at all $d$. Use every output $(s,i,h)$ in lexicographic order with $4\le s\le12$ even, $h=0,1$ and $2i+6h\le s$. The inputs index the columns of the resulting $35$ by $35$ matrix. The determinants at $d=3,4,5$ are respectively
$$
 -2785501930617752371200,\quad
 -3278558145649762212249600,\quad
 1364926057346579999394816000 .
$$
The entry degree bound $(j-w-2t)-(s-i-2h)$ gives determinant degree at most $46$. All forward differences at $5$ through order $46$ are nonnegative, with last nonzero order $40$. The binomial expansion proves invertibility at every integer $d\ge3$.

Use inverse column two or three. For example the only nonzero grade-twelve weights on the divided rows for one mark at $d=3$ are
$$
\begin{array}{c|rrr}
 (j,w,t)&(12,6,0)&(12,4,1)&(12,5,1)\\ \hline
 &5656802115/185720162&1885600705/557160486&507218609/557160486 .
\end{array}
$$
Attach $\hbar^{12-j}$ to each input. The combination removes all columns at $s>4$, with their entire quantum corrections, and leaves the indicated column in grade four. Grades two and zero start after order eight. Subtract the remaining order-eight term, then take the [symmetric sorting primitive](../so_d4_20261220/PROOF.md#corrections-and-the-page-quotient) degree by degree through order eight, subtracting the full variation of each primitive. Stable freeness gives zero ordered remainder at every step. At the finite dimension the inputs vanish. This gives the minus sign above. There is one second jet in each primitive, so the undressed chain uses only $Q_0,Q_1$.

## Why the earlier-image test is exhaustive

The grade-$j$ terminal weight has $j$ of each flavour, $p-j$ of each dotted first jet and length $2p+j$. A proposed earlier hit on the indicated target uses grades four through eleven. The [finite identity argument](../orthogonal_descent_20261219/RELATIONS.md#passing-to-stable-equations) applies through the first residual, now at grade four. Lift to stable words, reduce all single-second-jet equations and keep every finite first-jet identity. A classical derivative of a finite identity can be replaced by its negative first variation one grade below. At grade four such a derivative already has zero classical value.

Here is the extension of the [six-shift selection](../orthogonal_descent_20261219/RELATIONS.md#which-taylor-components-are-needed) to these mixed targets. Let $F$ be the ordered product of the six forward Taylor replacements. Each target lies in its image. In the pencil, shifting the three original scalars induces the column shifts multiplied by the marker matrix $X$. The two triples give $(\det X)^2$. Moving these factors to the derivative pairing converts order $j+2$ to order $j$ with a nonzero factor. The action includes the shifts inside every path. Both determinant characters are trivial on their special linear groups.

On the classical tensor slots the adjoint $F^*$ is the reverse product in reverse order for the positive tensor inner product. The operator $FF^*$ is invertible on the image of $F$. In the fixed finite tensor degree a polynomial in $FF^*$ gives that inverse on the image, by interpolation on the nonzero eigenvalues. This identity on tensor slots passes to invariant subquotients. In the proposed equations apply that polynomial with the [corrected reverse operations](../n4_d2_20261219/WARD.md), followed by the corrected reverse product. Lift the resulting singlet equations and apply the strict $F$. Projection to the two singlets is allowed before this final step by equivariance. The classical target is returned unchanged. Positive corrections on the target affect only later orders. On all earlier terms the corrected operations are retained. Thus an earlier hit would be witnessed in the full six-shift identity problem. Averaging over the colour reflection is allowed since the targets are reflection even.

The maximal defect is $2j-16$, so there is no grade below eight. The upper bounds from the [normalized chart](../orthogonal_descent_20261219/RELATIONS.md#bounding-the-entire-quotient-from-above) are

| Grade | Dimensions by defect from above | Total |
|---:|---|---:|
| 8 | $1$ | 1 |
| 9 | $1,1,3$ | 5 |
| 10 | $1,1,3,8,20$ | 33 |
| 11 | $1,1,3,8,20,52,142$ | 227 |

In grade eleven there are $143$ contractions at defect six. In the [corank-one calculation](ELEVEN_MORE.md#full-bound-through-grade-ten) the first test on the cube of the scalar quartic times the shifted mixed power has coefficient $2m$ at pole order $14$, where $m=p-14=d+4$. The determinant allows only $13$. Thus at least one condition is independent. No type needs more than six pairs, so the contraction counts are fixed. The total upper bound before adjoining a target is $266$.

## Two groups of independent values

Use all [null substitutions and closed spectators](SHEARS.md#application-to-normalized-pencil-components). Write $e$ for their defect and $b'$ for their number of gaugino pairs. In grade eleven the multiplier of the grade-ten classical value for divided rows is
$$
 2(6-e)+d+4-b'>0,\qquad b'\le e\le6 .
$$
The grade-ten values have rank at least $222$. Indeed the same ordered values at dimension $N-2$, with $p$ unchanged, have $c=14$ and $2p-(N-2)=d+2$. Their rank is at least $85+137$ by the [ordered character bound](ELEVEN_MORE.md#full-bound-through-grade-ten). The classical coefficients at spectral argument one contain no empty trace. They agree in the stable ordered basis at either dimension. The substitutions and spectators span that bound by the normalized-chart argument, including products with four single-gaugino entries.

For every type through $e=4$, subtract $2(6-e)+d+4-b'$ times the corresponding grade-ten input from the grade-eleven input, with the relative power of $\hbar$. The [common-column identity](SHEARS.md#common-columns) leaves zero grade ten and, in grade eight, the corresponding classical value multiplied by
$$
 P_3-P_1P_2-P_1^2<0,\qquad
 P_i=[x^i](1+2x)^{4-e}(1+x)^{d+4-b'} .
$$
The [angular ranks](ELEVEN_MORE.md#full-bound-through-grade-ten) through weight four in grade eight are $1,1,3,8,20$. In particular the resulting $33$ values are detected on the whole list of centered ordinary matchings through weight four. The [change to separate planes](../orthogonal_descent_20261219/AXIAL.md#a-sufficient-test-for-the-grade-six-subtraction) cannot decrease this cutoff.

## The remaining determinant

Use the [axial paths and divided coefficients](TENTH.md#thirty-seven-inputs). In the strings below $w,s,d,ab,v,q$ denote the linear mixed path, scalar cubic, mixed cubic, two odd quadratic paths, scalar quintic and mixed quintic. The letter $d$ inside a string is a marker. A blank string is written $1$. Use $z=S$ as a closed spectator. Denote the odd quartic paths $X_H^4L,X_H^4M$ by $i,j$ inside strings, with $L=\lambda_+$ and $M=\lambda_-$. Keep the plus marker before the minus marker. Attach $\hbar^{11-j}$ at starting grade $j$. Retain the ordinary $1/2!$ in the coefficient with two mixed cubics.

| Grade | Inputs in order |
|---:|---|
| 8 | $1$ |
| 9 | $1,w,ww,s,zz$ |
| 10 | $1,w,ww,s,www,ab,ws,d,wwww,wab,wws,ss,wd,v$ |
| 11 | All fourteen grade-ten strings followed by the next two lines |
| 11 | $wwwww,wwab,wwws,sab,wss,wwd,sd,wv,q$ |
| 11 | $wwwwww,wwwab,wwwws,wsab,wwss,wwwd,dab,wsd,wwv,dd,wq,ib+aj,wib+waj$ |

The sums with unlike odd paths are the dotted singlets. Taking each orientation separately would add two unwanted directions. Append $(zz)_{11}-(d+10)(zz)_{10}$, whose grade-ten value vanishes by the [spectator formula](SHEARS.md#common-columns) with $e=b'=2$. These are $57$ earlier inputs. Append just **one** of the two marked targets at grade four.

In grade ten use [separate-plane values](../orthogonal_descent_20261219/AXIAL.md#separating-the-two-directions-with-eight-scalar-slots). For axial entry $f(x)$ the grade-eleven input has the divided difference of $f$ on the two root planes. All deformed entries are in the same axial direction. For ten remaining scalar triples the angular multiplier on $2l$ axial slots is $(-1)^l5!/(5-l)!$ for $l\le5$, zero above. Thus zero on the collected axial coefficients implies zero of the entire grade-ten symbol. Divide by the common $2^d$. There are $33$ labels before identifying the two pairs exchanged by dotted symmetry. The paired rows are opposite by ordering the two odd moments. Retain $31$ rows. These rows are affine in $d$ because at most one mixed slot is distinguished on the root planes and the empty-plane factor is affine. A distinguished mixed slot requires both $LM$ pairs to be occupied, so those two factors do not multiply.

At lower grades evaluate all [centered ordinary matchings](../orthogonal_descent_20261219/AXIAL.md#a-sufficient-test-for-the-grade-six-subtraction) through the weights below with the [symmetric prefix recursion](PREFIX.md). The elementary scalar form is the unit form, $S=1$ and the single-gaugino linear moments vanish. Higher moments with $n$ scalar and $g$ gaugino slots have weight $n+g/2-2$. The [same degree cutoff](ELEVEN_MORE.md#ordered-checks-and-rank) applies. In the four-direction determinant, $ib$ uses the quartic plus direction and the quadratic minus direction. Exchange those choices for $aj$. For $sab$ differentiate the entire four-direction expression, including each cross entry. In $wsab$ this also differentiates the linear mark. The [direct comparison](prefix_check.py) checks the new coefficients by collapsing disjoint cyclic blocks in two word reductions.

| Grade | Cuts at most | Weight at most | Tests | Cumulative rank at $d=3$ |
|---:|---:|---:|---:|---:|
| 10 | 1 | full axial | 31 | 31 |
| 8 | 3 | 4 | 50 | 46 |
| 6 | 5 | 3 | 15 | 54 |
| 4 | 7 | 2 | 5 | $57$ before the target, $58$ with it |

Take the first $58$ independent rows at $d=3$ with the one-mark target, in the [replay order](mixed_eight.py). Use the same rows for two marks. The last column for two marks is constant in $d$ in these tests. Each linear mark already costs one weight at zero cuts, leaving only the unit term of the remaining mixed resolvent. The determinant for one mark at $3$ is
$$
 \frac{26402645604053738825}
 {9423680491889587326096623821847942940182887988186475915927416645615616}.
$$
For two marks it is $-137471/75310$ times this value. At $3$ the last row of the inverse of the first minor gives $0,1,-137471/75310$ on the three grade-four tests with zero, one and two marks. As a control, retaining just the $22$ earlier rows from the paired residue through grade eleven gives ranks $9,16,21$ through grades ten, eight and six. Appending the direct tests leaves each of these ranks unchanged. The combination from that residue giving the unmarked grade-four column agrees exactly with its independent ordinary coefficient extraction.

The entry degree bounds in $d$ are $1,7,8,9$. In the ordinary tests each empty-trace factor costs a cut, and each nonconstant mixed factor costs a cut or a unit of weight, including differentiated factors. The extra affine spectator multiplier uses one fewer cut. At $d=3,\ldots,13$ the differences of the entries give a sum of row degrees $187$ on the chosen minor. The sum of the largest $47$ row degrees on the first $81$ tests is $251$. At $252$ consecutive integers the first $81$ tests have rank $46$, proving the upper bound $46$ identically by the degrees of all size-$47$ minors. On $188$ consecutive values the one-mark determinant has nonnegative forward differences at $3$ and degree $91$. The two-mark determinant has nonpositive differences and degree $90$. Both are nonzero for every integer $d\ge3$.

The kernel of the first $81$ tests therefore supplies at least $58-46=12$ independent outputs, including the target. These have zero **whole** grade-ten value and zero on the $50$ grade-eight tests detecting the previous $33$. Hence
$$
 222+33+(57-46)=266,\qquad
 222+33+(58-46)=267 .
$$
The earlier upper bound is attained, and adjoining either marked target increases the dimension. This excludes every earlier image. The grade-four class has no outgoing differential since it uses only first jets. Nilpotence and the constructed continuation give a nonzero source on page eight.

## Necessity of the direct eighth action

Take one [additional plane](PLANES.md) and the same inverse column, now with the two additional derivatives $\partial_{1E}\partial_{1F}$. Multiply by eight copies of the closed translate $D=\operatorname{Tr}(\Phi f+x_{13}x_{12})$ using the [marked product](../centralizer_20261222/CHAIN.md#marked-multiplication). The leading representative is $D^8 V$ in the enlarged group. In $SO(41)$ at level 194 the map has
$$
 (30,20,20;9,9)_{71}\xrightarrow{\ d_8\ }(22,12,12;17,17)_{64}.
$$
Use scalar $t_c$ and field strength $f_c$ on the free plane. Extract $t_c^{10}f_c^8$, set all other free fields to zero and project the retained flavours onto their $SL(3)$ singlet. Each operation commutes with the induced differential by [filtered restriction](../centralizer_20261222/RANK.md) and flavour equivariance. The eight copies of $D$ supply $(2t_cf_c)^8$. The mixed marks and shifts all stay on the retained block. The free-plane quadratic is
$$
 -t_c^2(X_{1H}^2+X_{1E}X_{1F}).
$$
The retained degree-twelve polynomial after flavour projection is a multiple of $(\det X)^4$ by left $SL(3)$ invariance on invertible $X$. Acting by $\det(\partial_X)^4\partial_{1E}\partial_{1F}$ on the two quadratic factors times this polynomial gives respectively zero and $D_{4,1}$ times the same multiple. This follows by the column degrees and the [determinant pairing](PLANES.md#two-new-slots-per-free-plane). The native divisor cancels. With the initial minus sign the projected image is
$$
 256[C_{4,i,0}^{(0)}]_{\rm classical}\ne0,\qquad i=1,2 .
$$
The same argument works for higher $d$ at the level of this projected image. In the [mixed-input calculation](SHORTER.md#exterior-variables-and-finite-colour) the count of first plus ghosts is $p-12$. Thus the direct test applies for $38+d-2(p-12)=26-d\ge6$, in particular $41-2\cdot9=23$ here. It proves
$$
 Q_0Q_8(D^8V)\ne0 .
$$
For these leading representatives every solution of the earlier equations needs the direct $Q_8$ term for closure. The coefficient $256$ measures the **full page image** after projection.
