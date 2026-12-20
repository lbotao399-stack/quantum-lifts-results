# The rational primaries and their radial forms

## The columns

A string in [radial.json](radial.json) records successive transposed diagrams, with `A` through `G` for row lengths one through seven. The final integer in a matrix key is the native length. Use the complete path frames of [the three-colour calculation](../frontier_20261220/SU3.md). They already divide out the full trace radical. The labelled columns specify actual invariant tensors, not spanning dimensions alone.

[anchors.cpp](anchors.cpp) starts with the polarized defining quadratic and cubic. It adds one translated Taylor slot or multiplies by one symmetric quadratic or cubic, in the indicated branch of the Pieri rule. Take the [native embeddings and their left inverses](../g2_d2_20261219/FRAMES.md#the-single-letter-prefix). The symmetric strip has constant covector and embedding of total coefficient one. Thus each path defines its vector without an adjustable multiplier. For selection only, evaluate on traceless diagonal jets with the [Weyl group tensors](../frontier_20261220/cartan.py). In increasing diagram degree put every translation first. Replace the candidates by their first independent columns. The script reconstructs all candidate columns on all rows and checks that only translation pivots enter the reconstructions of the translations.

| Diagram, length | Cartan rows | Candidates | Rank at 251 | Translations | Remaining |
|---|---:|---:|---:|---:|---:|
| `EBBBB7` | 188 | 56 | 23 | 22 | 1 |
| `FCCB9` | 178 | 221 | 81 | 68 | 13 |
| `EBBBB9` | 28 | 61 | 18 | 10 | 8 |

The ranks are rational lower bounds. Each exhausts the independently computed cohomology multiplicity. The translation count exhausts the corresponding descendant multiplicity in [CHANNEL.md](CHANNEL.md#primary-count). Thus the selections work over the rationals, including after restoring all boundary columns. No assertion about a singular modular minor implying a rational zero is used.

The `GDD10` input is the [original 6139 terms](../../nonperturbative-lift/contributions/dot-r007-exact-input/README.md). [ordered.py](ordered.py) reads its rational coefficients with no overall change. It converts the three matter-fermion labels to the ordered complementary flavour pair with signs $+,-,+$. There are 635 slot words and 97 trace and degree patterns. The five size-two blocks have 250 antisymmetric branches. [ingest.hpp](ingest.hpp) evaluates all 1696902 colour paths, leaving 995 nonzero rational rows. The `BBBBB7` input below has been lowered from the full length-seven polynomial.

## From defining traces to the colour metric

Use the Chevalley construction in [colour.py](../su_windows_20261220/colour.py) and [tables.py](../frontier_20261220/tables.py) on traceless $3$ by $3$ matrices, with the two extensions under $C$. The adjoint highest matrix has a one in position $(1,3)$. For a simple lowering step take the commutator with the matrix with entry one at $(i+1,i)$. The radial metric on the resulting real matrices $A,B$ is $\operatorname{Tr}(A^tB)$, whereas the invariant tensor in a literal trace is lowered with $\operatorname{Tr}(AB)$. [colour_norm.py](colour_norm.py) checks the former on every adjoint pair. For each outgoing irreducible, the inner products of its embedded highest vectors give its edge matrix. They agree on conjugate weight components. This fixes the full form by lowering. The defining quadratic and symmetric cubic have edge coordinates $1,1/6$.

For two traceless matrices the ordered matrix product has scalar term $\mathbf1\,\operatorname{Tr}(AB)/3$, antisymmetric term $[A,B]/2$ and symmetric traceless term $(AB+BA)/2-\mathbf1\,\operatorname{Tr}(AB)/3$. In the ordered edge frames these are $1/3$ on an intermediate return to the scalar, $-1/2$ on the unchanged adjoint sign and $1/6$ on the switched sign. The terminal trace uses $1$ on the scalar return. [ordered.py](ordered.py) independently lowers and contracts every component for each of lengths two through five, for both initial signs, checks the ordered coefficients and iterates the product through length seven. This includes intermediate scalar returns inside a single trace. Consecutive traces concatenate their paths. Stable sorting of block sizes acts by the adjacent exchange matrices on the corresponding colour slots.

## The tableau and Wick factors

In row-reading normalization the Taylor exchange for neighbouring boxes at axial distance $r$ has diagonal $1/r$ and exchanged coefficient $1-1/r$. Reversing the two boxes changes $r$ to $-r$. Self-adjointness therefore fixes the ratio of the two tableau norms. Appending a box in row $i$ to shape $s$ crosses the existing lower boxes $(k,l)$. In the zero-based code the distance from the appended box is $r=s_i-i-l+k$. The norm relative to the new row-reading tableau acquires
$$
\prod_{\substack{k>i,\ 0\le l<s_k\\\rm lower\ boxes}}\frac{r-1}{r+1}.
$$
For an exterior strip use the sum of these path norms weighted by the squares of the alternating inclusion coefficients.

Let $E$ be a branch embedding and $D$ its left inverse. On the single prefix the parent form tensored with the colour edge matrix, multiplied by the tableau factor, gives the ambient block form $G$. The child form is $E^t G E$. [form.hpp](form.hpp) checks
$$
E^t G=(E^tGE)D
$$
and agreement of the resulting matrices at every removable corner. On the remaining blocks the same recursion starts at the final singlet and runs backwards, including the equal-letter permutation relations. The full metric block is the tensor product of the two resulting forms times
$$
\frac{\displaystyle\prod_{\substack{k\ge1\\\rm letter\ sizes}}m_k!\big(k!(k-1)!\big)^{m_k}}{f^s}.
$$
Here $s$ is the single-prefix diagram, $f^s$ its number of standard tableaux, and $m_k$ counts letters of degree $k$. The simultaneous prefix invariant is the identity tensor on the tableau factor divided by $f^s$, hence squared norm $1/f^s$. Equal-letter Wick matchings give $m_k!$. On an ordered exterior block the antisymmetric average contributes $1/k!$ for distinct slots or $p!q!/k!$ with repeated dotted slots. The literal divided coefficient brings $1/(p!q!)$ on each side. Combining these with $k!(k-1)!$ gives exactly the required $(k-1)!/(p!q!)$. For dotted words [seed.py](seed.py) extracts the auxiliary odd variables in [the original order](../g2_d2_20261219/KERNEL.md#signs-and-ordinary-polarization). On each block of dotted size $n$ with $h$ flavours, moving its odd coefficients past one another, the $h$ flavour variables and the preceding fields and flavours gives exponent $n(n-1)/2+n(h+\text{preceding fields and flavours})$. The permutations of dotted labels and of odd letters have their own signs.

To evaluate the compact highest component use the sorted word of the three flavour blocks followed by all plus and then all minus slots. Its squared norm in diagram $t$ is
$$
\frac{f^t}{d!}\,\theta_1!\theta_2!\theta_3!\,(s!)^2 ,
$$
where $s$ now denotes the number of dots of either kind. Indeed the diagonal entry of the central symmetric-group idempotent is $f^t/d!$ times the character sum over the word stabilizer with the dotted signs. The stabilizer multiplicity is one by successive strips. The surviving tableau has the three flavour rows in order and the two dotted columns in order. For $s=2$ its last four row labels are $4,5,4,5$. The swap from row reading has distance two and norm $1/3$. Divide by this last factor to express the metric per row-reading unit. This gives

| $t$ | $f^t$ | Sorted-word norm | Metric factor |
|---|---:|---:|---:|
| $(7,4,4)$ | 25025 | $1/18$ | $1/18$ |
| $(6,3,3,2)$ | 35035 | $1/96$ | $1/96$ |
| $(5,2,2,2,2)$ | 5005 | $1/648$ | $1/216$ |
| $(2,2,2,2,2)$ | 42 | $1/2700$ | $1/900$ |

## The complete boundary and descendant equations

Use $B$ for the independent incoming columns followed by the translation columns, $A$ for the remaining inputs and $G$ for the complete Wick metric just derived. The incoming indices are zero-based in `pivots`. Define the matrix $X$ of subtracted coefficients by the nonsingular equations
$$
(B^\dagger G B)X=B^\dagger G A,\qquad
U_0=A-BX,\qquad
\overline U_0^{\,t}G U_0=\overline A^{\,t}G A-\overline A^{\,t}G B X .
$$
In this formula the dagger on coefficient arrays denotes conjugate transpose. The metric has been written explicitly. The last two expressions are the literal tree representatives and their full multiplicity form. Each diagram is orthogonal to other diagrams by the compact tensor-power inner product, and different lengths are orthogonal by field count. Thus all cochains of the physical charges enter even though these tree equations decompose. At higher orders the construction in [WARD.md](WARD.md#construction-of-the-physical-operators) uses the entire mixed charge space.

| Block | Cochains | Boundaries | Translations | Primary columns | Exact closure rows | Scalar equations |
|---|---:|---:|---:|---:|---:|---:|
| `BBBBB7` | 68 | 42 | 0 | 1 | 28 | 42 |
| `EBBBB7` | 2059 | 467 | 22 | 1 | 3743 | 489 |
| `GDD10` | 2896 | 1073 | 0 | 1 | 3371 | 1073 |
| `FCCB9` | 10368 | 4048 | 68 | 13 | 11043 | 53508 |
| `EBBBB9` | 3683 | 2174 | 10 | 8 | 1990 | 17472 |

[The rational implementation](qpanel.cpp) tests closure and evaluates the lower triangle of the Gram on the joined columns by individual blocks. The pivot indices come from an independent incoming minor at 251, with its rank fixed over the rationals by the complete cohomology. [radial.py](radial.py) solves by rational reconstruction, clears all denominators separately and verifies every one of the 72584 equations by integer multiplication. It checks symmetry and every leading principal minor of the final forms. In the replay directory `rational/<block>.json.gz` contains the pivot list, the numerator matrix and the common denominator for $X$, and all entries of the form as rational strings. [radial.json](radial.json) contains all final forms, pivots, input hashes and hashes of the complete uncompressed coefficient files. This is also a small exact specification of every column by the displayed inverse.

[form.cpp](form.cpp) separately assembles dense maps over both fields, computes both adjacent ranks and acts on the actual subtracted vectors. It checks their full orthogonality, computes their forms again from scratch, and compares every entry to the reduction from the rational solve. It uses individual product paths instead of the rational batched multiplication. These calculations share the local exchange and Wick formulas. The following tests address that dependence.

## Literal checks and the length-seven quotient

* The 15 [control entries](controls.hpp) include $16,40$ for the scalar quadratic and cubic. The successive translated norms multiply by $i(k+i)$ on step $i$ from degree $k$. For $\operatorname{Tr}(X^2)^3,\operatorname{Tr}(X^3)^2$ the matrix has diagonal $46080,6800$ and cross entry $1920$.
* [lines.cpp](lines.cpp) uses the original R-007 species and coefficients with denominator 630. For each of 268924032 full Wick matchings it uses the two terms of the defining traceless covariance, keeping the fermion sign. After multiplying by $3^{10}$ each choice of $m$ trace subtractions carries $(-1)^m 3^{10-m}$ times three per closed colour line. Equal matchings under trace relabellings have the same colour sum. The raw squared norm is **2404682560**, equal to the rational path calculation. The first harmonic entry is strictly smaller and positive, with residues $161,150$ at $251,239$.
* The [published dotted candidate](../../nonperturbative-lift/contributions/dot-r007-t2-primary/PROOF.md) has 5080 terms. [fierz.py](comparison/fierz.py) uses the two trace identities for eliminating one generator in the same or different traces. All 1026660 matchings give the raw norm **5171748864**. [partner.cpp](comparison/partner.cpp) obtains the same result via 5005 tableaux. The three nonsingle signatures $(2,2,2,2),(2,2,3),(3,3)$ give 1794, 2724 and 562 terms. [check.py](comparison/check.py) solves against the full 2192 independent columns and verifies that the residual norm is zero. The coefficients on the eight primary columns, in order, are
$$
\left(\frac{244944}{5},\frac{1100736}{25},\frac{206388}{25},
-\frac{2612736}{25},-\frac{1439424}{25},-\frac{825552}{25},
\frac{5419008}{25},\frac{24966144}{125}\right).
$$
[The full decomposition](comparison/result.json) includes the 2174 boundary entries and all ten translations before the eight displayed entries. The candidate's harmonic norm uses the eight-dimensional matrix, including its off-diagonal entries.

For the last test [parent.py](parent.py) acts on the actual [length-seven generator](../su3_generator_20261124/README.md) using the coefficient rows in [CHANNEL.md](CHANNEL.md#physical-centralizer-at-leading-order). Remove flavour 1 with the degree-minus-one coefficient. Replace dotted $+,-$ by flavour 2 in that order, then dotted $+,-$ by flavour 3. Reverse by the radial adjoints. The successive numbers of terms are
$$
12224,\ 5893,\ 19000,\ 29621,\ 75673,\ 88204,\ 75673,\ 29621,\ 19000,\ 5893,\ 24999 .
$$
The middle term has weight $(2,2;2,2,2)$ and $Y=7$. Its two signatures $1^4 2^3$ and $1^5 2\,3$ have 71588 and 16616 terms. The final return has 1358 nonzero finite coordinates. [return.json](return.json) gives the actual equality in all 1896 rows. The coefficients consist of 819 nonzero incoming terms, 30 nonzero proper terms and **1920** times the generator. The original dual gives 1920.

Independently, use the graded commutators on the compact singlet $(2,2;2,2,2)$. Anticommuting a replacement through its adjoint gives the sum of the two occupation numbers, here $2+2=4$. The off-diagonal commutators are the two elementary flavour and dotted replacements. Commuting these through the remaining odd operations gives successive coefficients $4,20,60,240$, using antisymmetry of the odd raisings. The final flavour translation gives $10-2=8$. [return_test.py](return_test.py) checks all 24 orderings and the product $240\cdot8=1920$.

Let $v$ be the `BBBBB7` harmonic column from the lowered input, and $R$ the ordered return by adjoints. Its class is the full nonstable component of the lowered input, because every other direction there is stable. In the original outgoing weight the 33 proper classes are exactly the stable span. The adjoints preserve this span in both directions, so $Rv/1920$ represents the original quotient and is orthogonal to all proper classes. Consequently
$$
\langle v\mid v\rangle=\frac{918943467282315270553600000}{20864637144374383953},
\qquad
\left\langle\frac{Rv}{1920}\,\middle|\,\frac{Rv}{1920}\right\rangle
=\frac{1435849167628617610240000}{62593911433123151859}.
$$
The length-seven direction is a descendant of the $j=24$ primary. It cannot be added as a ninth outgoing primary.
