# Exact first differentials of the existing extremal orthogonal sources

## Scope and original notation

`N` is the defining dimension of `SO(N)`, `p` is the existing glueball-grading
parameter, and `r` is the scalar-marker determinant order in the published
Pfaffian source. **Here `r` is a source-recipe parameter. The calculation below
is of `d1`, not a claim of a nonzero `d_r`.**

The source, defining trace, odd-marker ordering, `H,E,F` auxiliary matrices,
and quantum kernel are unchanged. For even `N` all statements concern the
complete colour-reflection-even sector. An odd-sector predecessor cannot map
to an even target because the differential commutes with colour reflection.
The physical identification is the same conditional operator comparison as
in the pinned manuscript; this file does not establish a new untwisted
physical normalization or energy shift.

Inputs are the public [source prescription and isolated third-marker-order
examples](https://github.com/lbotao399-stack/quantum-lifts-results/blob/a90728a6ca04d74f5475adae4bf37c8d94f34ac0/algorithms/dual_singlets_20261118/orthogonal_glueballs/README.md),
the [published pure first-family formula](https://github.com/lbotao399-stack/quantum-lifts-results/blob/d320363f2eb54898e6ff554943b0d6d66705c120/algorithms/dual_singlets_20261118/orthogonal_glueballs/first_family.md),
and the [native first-pair calculation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/a90728a6ca04d74f5475adae4bf37c8d94f34ac0/algorithms/dual_singlets_20261118/orthogonal_glueball_first_pair.py).
The source template itself was already public. Its extension is not counted
as a new independent primitive family.

## The selected coefficient

Let `r` be odd and `p >= r+3`. The selected target coordinate is the coefficient of

\[
S^{p-r+1}\prod_{i=1}^{3}
\left[\operatorname{Tr}_N((\phi^i)^2)\right]^{(r-1)/2},
\qquad S=\operatorname{Tr}_N(\lambda_+\lambda_-).
\]

Its exact coefficient in the first differential of the specified source is

\[
\frac{3\,2^{p-r-4}}{(p-r-3)!}
\frac{r!(r+2)!}{6\,((r-1)/2)!\,8^{(r-1)/2}}
\left(2N-3p-3r-1\right).
\]

This is one coordinate in the complete classical target quotient. It is
not an assertion that every other coordinate is zero.

### Complete list of contributing local contractions

The target consists entirely of bilinears. Joining two source traces would
require more source traces than half its total letter count, so it cannot
contribute. The one active odd trace in the defining relation has length
three or five. All other trace factors are already bilinear. The three
contributions, after extracting their common factor displayed above, are

\[
\begin{aligned}
\text{three scalar letters:}&\quad 2N-4,\\
\text{three scalars and two gauginos:}&\quad -3(p-r+1),\\
\text{five scalar letters, all three flavours:}&\quad -6(r-1).
\end{aligned}
\]

Their sum is explicitly

\[
\begin{aligned}
&(2N-4)-3(p-r+1)-6(r-1)\\
&=2N-4-3p+3r-3-6r+6\\
&=2N-3p-3r-1.
\end{aligned}
\]

`verify.py` independently evaluates all 19 possible active orientations with
elementary skew generators at `N=7` and `N=11`, including the three zero
orientations. A one-trace output has at most one empty colour loop and is
affine in `N`. A two-trace output has no empty colour loop and is independent
of `N`. These two native generator sums therefore determine the entire
colour dependence of these local contractions. The theta pair rule itself
remains an explicitly attributed input from the pinned N4 superfield kernel.

### Scalar coefficient extraction

For flavour `i`, the scalar-bilinear log-Pfaffian polynomial in the original
`H,E,F` entries is

\[
-\frac12\left(X_{iH}^{2}+X_{iE}X_{iF}\right).
\]

The three-scalar active-trace polynomial is `det(X)`. The pure five-scalar
active trace with three copies of flavour `i` has polynomial

\[
\left(X_{iH}^{2}+X_{iE}X_{iF}\right)\det(X).
\]

It therefore contributes `-2` times that scalar-bilinear polynomial times
`det(X)`. Removing one identical scalar spectator changes its exponential
factorial by `(r-1)/2`; its relative coefficient is `-(r-1)`. Summing the
three flavours and their native quantum coefficient `-2` gives the third
line of the local-contraction table above, with the overall original
gaugino trace orientation restored.

The determinant differentiation identity is

\[
\det(\partial_X)\det(X)^r
=r(r+1)(r+2)\det(X)^{r-1}.
\]

The row-wise quadratic contraction of the remaining even determinant power is

\[
\left.
\prod_{i=1}^{3}
\left[-\frac12\left(\partial_{X_{iH}}^{2}
+\partial_{X_{iE}}\partial_{X_{iF}}\right)\right]^{(r-1)/2}
\det(X)^{r-1}\right|_{X=0}
=\frac{\left(((r-1)/2)!\right)^2(r-1)!r!}{8^{(r-1)/2}}.
\]

Consequently the active scalar extraction, including the three spectator
factorials, is

\[
\begin{aligned}
&\frac{r(r+1)(r+2)}{\left(((r-1)/2)!\right)^3}
\frac{\left(((r-1)/2)!\right)^2(r-1)!r!}{8^{(r-1)/2}}\\
&=\frac{r!(r+2)!}{((r-1)/2)!\,8^{(r-1)/2}}.
\end{aligned}
\]

The order-one value is `6`; dividing by that mathematical coefficient gives
the displayed scalar multiplier. This does not rescale any source or field.

For independent finite-order evaluation the new program does not assume
the closed scalar multiplier: it computes every coefficient of `det(X)^r`
from the six signed permutation multiplicities. A monomial fixes five of
the multiplicities in terms of the sixth, leaving a finite integer sum.
Factorials implement the original determinant differential. This avoids the
old radix-eight encoding and works for arbitrary marker order.

## Why the positive entries are complete cohomological statements

The defining relation has `2p+r` first-jet letters, `p-r` gauginos of each
dotted component and `r` scalars of each flavour. Its Pfaffian degree is
`p+2r+3`. It is therefore a genuine finite-colour relation when
`N < p+2r+3`. Since `2p+r` is odd, every multitrace term has an odd-length
trace. The published graded reversal homotopy is a literal stable identity
`Q0 h(R)=R`, so specialization of `h(R)` is a closed finite-colour source.

The first target has `2p+r-1` first-jet letters and `p-r+1` gauginos of each
dotted component. In an orthogonal determinant relation on these letters,
the number of ordinary metric edges outside the two antisymmetrized sets is

\[
(2p+r-1)-(N+1)=2p+r-N-2.
\]

For either dotted component there are only three single-letter path types:
left-left, left-right and right-right. Their odd coefficients allow at most
three single paths per dotted component. A path of length at least two
uses at least one ordinary edge and contains at most twice as many odd
letters as ordinary edges. The same bound holds for a closed component.
Thus every putative relation has at most

\[
6+2(2p+r-N-2)=4p+2r-2N+2
\]

gauginos. The required number is `2p-2r+2`. Existence of such a relation
would require

\[
2p-2r+2\le4p+2r-2N+2,
\qquad N\le p+2r.
\]

There are therefore **no finite-colour relations in the entire first target
weight** for `N >= p+2r+1`. This is an orthogonal second-fundamental-theorem
completeness argument, not a sampled matrix evaluation or a flavour slice.

Every classical predecessor in this target grading has exactly one second
Taylor jet and all remaining letters are first jets. Its native images
are precisely the adjacent graded commutator relations. In stable traces
their quotient has the usual ordered even traces, with no repeated odd
letter inside a trace and no repeated odd trace factor. The selected
bilinear product is a nonzero basis element. Since finite specialization
has zero kernel in the target weight and every reflection-even predecessor
has a trace lift, it cannot acquire a new finite classical boundary.

For the two ranks in this range at which the prescribed source is closed,

\[
\begin{array}{c|c}
N & 2N-3p-3r-1\\ \hline
p+2r+1 & r+1-p\\
p+2r+2 & r+3-p
\end{array}
\]

the first differential is nonzero whenever the corresponding entry is
nonzero. In particular it is nonzero throughout the unbounded domains
`N=p+2r+1, p>=r+3` and `N=p+2r+2, p>=r+4`, for every odd `r`.
These proposed higher-marker-order sources are therefore removed by `d1`.
The corner `N=3r+5, p=r+3` requires a full-image calculation; a zero in the
selected coordinate alone does not settle it.

## Prospective checks and limits

The 12-case local registration was frozen before new-case computation; its
exact bytes have SHA256
`2d2f79150e5d3fc5a5d9e65b091e2672ec050727a5ee93feb1ce2c4b1f3201ac`.
The remote seal precedes the calculation at commit
`ae0b6e5dad68d84df171d93af43ca415e302dba2`.
`prospective-coordinate-results.json` records all twelve exact coefficient
checks. Nine nonzero entries become nonzero `d1` classes by the complete
target argument above. The three initially zero coordinates were not
silently promoted to full zero differentials.

`first_image_slope.py` separately computes the complete `N` coefficient of
the 257-dimensional stable first target quotient for `p=6,r=3`. It checks
the local cyclic identity on every relevant scalar weight against every
actual cyclic/reversal word. Combining the resulting affine dependence
with the pinned complete SO11 first image gives **257 exact zeros at SO14**.
This is a zero class of `Q1 O0`, not an assertion that the literal polynomial
`Q1 O0` is zero. Its classical primitive is still needed for later pages.

The SO14 `d2` target contains five gauginos of each dotted component and one
scalar of each flavour, hence has total first-jet length `13`. Every trace
monomial has an odd trace, so the same literal reversal homotopy proves
the complete target `Q0` cohomology zero. This concerns this source grading;
it is not a general absence theorem for `d2` in N4.

The next and last possible outgoing obstruction of this source is `d3`
into `S^6`. The completed `native-third-images.json` calculation regenerates
the lower adjoints, verifies their complete 39 and 1362 entering columns,
and contracts all 17838 inverse parents. It gives exactly `0` at SO14 and
the independent control `-17280` for the uncorrected SO11 third pairing.
The SO14 terminal check includes all 127 orthogonal pure-target words and
233 primitive words. Therefore

\[
O_1=-h(Q_1O_0),\quad O_2=-h(Q_1O_1),\quad O_3=-h(Q_1O_2),\qquad
Q(O_0+\hbar O_1+\hbar^2O_2+\hbar^3O_3)=0.
\]

This is an **exact formal closed continuation**. The leading classical
class is nonzero: its length is `14=N`, where reflection-even trace
specialization is injective, whereas its stable derivative is the nonzero
degree-15 relation. For example the stable relation coefficient on
`ABC A+ A- B+ B- C+ C-` is exactly `540`. A finite classical primitive would
lift through the trace invariant theorem and force the stable derivative
to vanish, a contradiction.

This result does **not** prove that the continuation is a nonzero permanent
quantum class. Incoming differentials can originate in spaces with two
excess jet degrees. For incoming order `s=1,2,3`, their weights can be
`(3-s,3-s;3+s,3+s,3+s)` with length `13+s`. The one-second-jet argument for
the outgoing corrections does not control these incoming sources. Possible
incoming differentials and `hbar`-torsion remain unresolved. No all-order
physical protection, independent primitive family, or proper-product
independence is claimed. `so14-formal-closed-lift.json` records these limits
explicitly.

The short 10-coordinate first-image construction is compared with a new
direct calculation of every ordered representative of all 257 quotient
coordinates in `full_first_native.py`. This verification makes no
covariance assumption about the representative-dependent reversal
homotopy. The completed `full-first-direct.json` enumerates all 1972
ordered target words and all 181596 inverse parents at SO11 and SO14.
All 257 coordinates agree with the separate short reconstruction;
every SO14 coordinate is zero. The block-sum and coverage checks are
in `full-first-comparison-receipt.json`.

## The narrower fixed-order rule and its training sectors

The `F-D03` claim uses a separately stated complete-support rule with fixed
marker order `r=3`, `p>=6`, and `N=p+7` or `N=p+8`. Its selected coefficient is

\[
\frac{45\,2^{p-7}}{(p-6)!}(2N-3p-10).
\]

At `N=p+7` the final factor is `4-p`, which is nonzero for every `p>=6`.
At `N=p+8` it is `6-p`, which is nonzero for every `p>=7`. At the only
remaining point `(p,N)=(6,14)`, the **complete** first image vanishes.
Thus the rule is nonconstant on its whole declared domain. This is a rule
for the first-image support of the specified source family, not merely a
varying matrix coefficient and not a claim that every source in these
charge sectors has been classified.

For this fixed order the scalar multiplier `15` follows from the complete
finite determinant-cube expansion. The three local contributions are
`2N-4`, `-3(p-2)` and `-12`; all dependence on unbounded `p` comes from the
explicit gaugino spectators and their exponential factorials. The scored
fixed-order mechanism therefore does not depend on extrapolating finite
numerical checks. The original broader odd-marker positive theorem retains
its original domain separately; the narrower training rule does not replace
it. `mixed_polynomial_identity.py` proves the mixed and five-scalar active
identities before any marker-order projection, supplying the uniform
algebraic step for the broader theorem.

`r3-training-cohomology-certificate.json` contains 12 training sectors:
`p=6,7,8,9,10,11`, with both ranks in the stated domain. Their actual gauge
algebra ranks are `6,7,8,9`; their levels are `36,42,48,54,60,66`.
Every nonzero coordinate is upgraded to a complete cohomological statement
by the full-target injectivity argument. The exceptional zero is supported
by all 257 coordinates. These are **training data**, not a held-out trial.

The original sealed registration concerned twelve selected-coordinate
predictions across marker orders `3,5,7`. Its original bytes, predictions,
outcomes and unresolved full-zero corners remain unchanged. The narrower
fixed-order training rule does not retroactively turn that earlier batch
into a successful complete-support prediction, and no `F-D04` point is
claimed from it.

For every nonzero case the complete first-order equation is already
inconsistent, because its target class cannot be a classical boundary.
No choice of a later correction or of an earlier homogeneous solution can
remove a nonzero `d1`. Under the same native-to-physical comparison as the
source manuscript, these proposed later-page candidates instead participate
in first-supercharge-order recombination. No numerical physical anomalous
dimension or energy shift is inferred from the coefficient.
