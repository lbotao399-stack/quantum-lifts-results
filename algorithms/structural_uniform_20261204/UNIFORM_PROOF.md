# Uniform nonzero third differential in the original SO(p+5) family

This supplement completes the unbounded scientific output contract of
`../structural_reduction_20261204/REGISTER.json`. Its numerical certificates
must pass before the result is accepted. The existing meanings of `p`,
`N`, `S`, `Q0`, `Q1` and the original source recipe are unchanged. Here the
reported `S` is `Tr_N(lambda_+ lambda_-)`; the internally canonical reverse
trace is its negative.

For every integer `p>=6`, set `N=p+5` and use the original determinant-cube
Pfaffian source with six single ghost markers and `p-6` unmarked mixed
double paths. The complete result is

\[
d_3[O_0]
=\frac{720\,2^{p-6}}{(p-6)!}
 (p-2)(p^2-7p+9)[S^p]\ne0.
\]

The source native weight is `(p-3,p-3;3,3,3)` in dotted-first order,
its length is `2p+2`, and the target weight is `(p,p;0,0,0)`, length `2p`.
The native level is `j=6p`. For even defining dimension, the entire
colour-reflection-even sector is included. The odd sector cannot map to
this even target. This is a complete first-hit statement for this target
family, not a census of every source or a primitive-family classification.

## 1. Exact polynomial extraction from the original coefficient

The nine-scalar source has at most eight ghosts in every queried active
core. Write a queried word as its bounded core and its literal number of
identical canonical pure factors. Each pure trace contributes exactly

\[
-2\,t+\text{a nilpotent polynomial in the six single ghost markers}.
\]

The fourth power of the second term is zero. For a local core term of
unmarked-double degree `a`, the exact remaining pure-factor expansion
selects a fixed number `k` of these nilpotent terms. Its scalar coefficient,
including the original divided multitrace multiplicity, contains

\[
\frac{(-2)^{p-6-a}}{k!\,(p-6-a)!}.
\]

Multiplication by the nonzero bookkeeping factor
`(p-6)!/(-2)^(p-6)` gives exactly

\[
\frac{(p-6)(p-7)\cdots(p-5-a)}{k!(-2)^a}.
\]

The remaining coefficient is a rational number computed from the complete
finite local catalogue and the generated determinant-cube projector.
There is no fitted coefficient in this extraction. Empty products equal
one. If `p-6<a`, the falling factorial is zero, accounting exactly for the
corresponding absent source template at the lower endpoint.

The complete incidence bounds are proved in [DUAL_PROOF.md](DUAL_PROOF.md).
They give the following exact maximum degrees after removing the explicit
pure-factor/factorial coefficients:

| Complete quantity | Degree in p at most |
|---|---:|
| Queried source coefficient | 4 |
| Entire first-image coordinate | 5 |
| Ordered finite-relation coordinate | 3 |
| Finite-relation second-adjoint score | 4 |
| Raw third pairing | 6 |

The literal bulk coefficients are `-2` in the canonical raw-trace basis,
`+2` in the ordered commuting-trace basis and `-4` on distinct Cartan
planes. Therefore the raw and ordered vectors use different explicit
bookkeeping signs. `normalized_coefficients.py` uses the actual local
coefficient in each mode. It changes neither the source nor the reported
supercharge normalization.

## 2. Uniform complete lower-target descent

The frozen finite-ideal straightening proof reduces every relevant
relation to its complete56-row presentation. The full grade0 and grade1
specialization kernels vanish by their strict whole-weight ghost bounds.
The complete lower adjoints, including every entering column, are checked
as polynomial identities over `Q[N]` by `symbolic_dual.py`:

\[
\lambda Q_1=\mathrm{first}\,Q_0,
\qquad -\mathrm{first}\,Q_1=\mathrm{second}\,Q_0.
\]

There are39 and1362 entering columns respectively. The script constructs
all of them, rather than inferring an identity from the support of a
chosen source. Every omitted pure factor is proved inert for both maps.

`build_relations.py` constructs all56 ordered rows and all56 second scores
over `Q[p]`. No numerical interpolation is used for this step. It retains
all257 ordered quotient coordinates. On rows1,9,18 and columns0,1,2,
the matrix is

\[
\begin{pmatrix}
-3&4&6p-4\\
-3&4&5p+1\\
0&-1&-1
\end{pmatrix}.
\]

Subtracting its first row from its second row gives

\[
\det
\begin{pmatrix}
-3&4&6p-4\\
0&0&5-p\\
0&-1&-1
\end{pmatrix}
=-3(5-p)=3(p-5)>0.
\]

All56 complete rows lie in this three-row span: every one of the
`56*257=14392` coordinate identities is checked over `Q[p]`. The complete
rank is consequently three for every integer `p>=6`, with no exceptional
rank hidden by a numerical minor.

The three corresponding normalized second scores are

\[
144(p-5)(p-4),\qquad192(p-5),\qquad-48.
\]

On the same three ordered coordinates the complete normalized functional
is

\[
48(5p^2-31p+24),\qquad48(17-3p),\qquad48(3p-16).
\]

For example its third-row value is

\[
-48(17-3p)-48(3p-16)=-48,
\]

and its second-minus-first value is

\[
(5-p)48(3p-16)
=192(p-5)-144(p-5)(p-4).
\]

All56 functional equalities are verified exactly, including their full
presentation kernel. To obtain the actual raw second-adjoint correction,
multiply this ordered-coordinate functional by `(-1)^(p-6)`, because its
rows were normalized with `+2` and its scores with `-2`.

This proves that the corrected second functional descends through every
finite relation and annihilates every allowed lower correction. It retains
all homogeneous freedom. Dotted singlet projection is applied to the
whole dual chain: it preserves the balanced flavour-singlet relation
space, whose entire annihilation has just been proved. Individual
unprojected row pairings need not be invariant under that dotted projector.

## 3. Uniform first continuation, in every coordinate

The correction uses precisely the frozen finite recipes1,9,18, with
coefficients

\[
\frac{15p(p-3)}{2(p-5)},\qquad
-\frac{15p}{p-5},\qquad -15p.
\]

These coefficients were prospective candidates in the independently
committed uniform registration. Acceptance requires their entire
257-coordinate identity, not just their three selected coordinates.

The full native construction is executed at every integer `p=6,...,13`.
For each point it regenerates the source, all finite relations, the full
first image, every entering adjoint column and the continuation. It reads
no predicted source vector or correction coefficient. Its numerical
solutions are compared against the displayed candidate only afterward.

After multiplication by `p-5`, the complete continuation residual has
degree at most six: the first-image term has degree at most `5+1`, and
each finite-row term has degree at most `3+2`. Its vanishing at the eight
distinct registered points therefore proves its identical vanishing.
`check_uniform.py` additionally prints every first-image polynomial and
checks each complete polynomial identity directly against the symbolic
finite rows. It also compares all complete numerical finite rows and
scores against their symbolic versions at every grid point.

The grid is a polynomial identity certificate because the degree bound
was independently derived from the original contractions. It is not an
extrapolation from a sequence of successful runs. The proof covers the
power-six boundary by the explicit falling-factorial zeros in Section1.

## 4. The complete third coefficient and its nonvanishing

The raw third pairing has degree at most six after its explicit canonical
factorial/marker coefficient is removed. The same eight exact values give
the identity

\[
\frac{(p-6)!}{(-2)^{p-6}}
 (\text{canonical raw third pairing})
=-360(p-2)(p^2-p-18).
\]

The finite correction is computed without interpolation from Section2:

\[
\begin{aligned}
&\frac{15p(p-3)}{2(p-5)}144(p-5)(p-4)
-\frac{15p}{p-5}192(p-5)
{}+(-15p)(-48)\\
&=1080p(p-3)(p-4)-2880p+720p\\
&=1080p\bigl(p^2-7p+12-2\bigr)\\
&=1080p(p-5)(p-2).
\end{aligned}
\]

The total normalized canonical pairing is consequently

\[
\begin{aligned}
&-360(p-2)(p^2-p-18)+1080p(p-5)(p-2)\\
&=360(p-2)(-p^2+p+18+3p^2-15p)\\
&=720(p-2)(p^2-7p+9).
\end{aligned}
\]

Conversion to the original target multiplies by `(-1)^p`, so

\[
(-1)^p(-2)^{p-6}=2^{p-6}.
\]

For every integer `p>=6`, all factors in the reported result are strictly
positive, since

\[
p-2\ge4,\qquad
p^2-7p+9=(p-6)(p-1)+3\ge3,
\qquad (p-6)!>0.
\]

This proves the uniform nonzero output, rather than merely the success
of the three benchmark tasks.

## 5. The actual finite chain and page statement

The generated Pfaffian relation has degree `p+9>N=p+5` and is identically
zero at the stated finite colour. Its total first-jet length is `2p+3`,
which is odd; hence the literal natural odd-trace primitive defines the
original leading source and obeys its exact classical closure identity.

The first continuation is the native homotopy of the finite relation
combination from Section3 minus `Q1 O0`. The second continuation is minus
the homotopy of its first quantum image; its whole first-jet length is
odd, so the complete stable commuting section vanishes. The third uses
the universal pure-target homotopy, retaining its full `S^p` section.
These are the unchanged executable DAG nodes in the frozen certificate.

Every chain coefficient has Taylor excess one. On `k+1` inputs there are
at most `k+2` scalar slots, whereas the native `Q_k` requires `3k`. Thus
every bare `Q_k` with `k>=2` vanishes on these exact source/correction
spaces. The terminal correction has no scalar slots, so its `Q1` image
vanishes as well. The complete finite chain gives

\[
Q(O_0+\hbar O_1+\hbar^2 O_2+\hbar^3 O_3)
=\hbar^3\frac{720\,2^{p-6}}{(p-6)!}
 (p-2)(p^2-7p+9)S^p.
\]

Apply the frozen finite singlet operator to every node and to the whole
dual chain. Its equivariance preserves the equation and fixes the target.
The complete descended lower adjoints exclude every first/second incoming
target image and every earlier homogeneous correction. Their target
functional is nonzero on `S^p`. The displayed nonzero third map also
certifies that its source has not become zero on an earlier page.

## 6. Algorithmic consequence and limitations

The entire frozen implementation now succeeds throughout its registered
unbounded family. The complete relation proof, bit-height proof and
reference audit remain those of the structural package, with this
supplement supplying the previously missing uniform successful output.
The explicit old-reference lower bound is `2^p`; the conservative complete
new bit-work upper bound, including independent verification, is
`2^8192*(p+1)^24`. Their ratio tends to zero in the same existing parameter.

This establishes the scientific condition behind F-B08 once the panel
and both prospectively selected harder tasks finish their full independent
replays. It is not a measured tenfold CPU claim, a Pro-budget discovery,
a new primitive fortuitous family, an undeformed-N4 second/fourth
differential, or an untwisted physical energy result.
