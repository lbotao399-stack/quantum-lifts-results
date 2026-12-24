# Computing the sixth-order residues

[Result and lower bound](SIXTH.md) · [Cut recursion](cutseries.py) · [Marked products](series.py) · [Replay](sixth.py)

Use the [full stable trace equations](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators). In the native $H,E,F$ columns a cut has factor $-2\hbar\det X$ times the oriented permutation sign. Write $\zeta=\hbar\det X$. For a grade-$j$ identity a term with $h$ cuts has remaining grade $l=j-h$. The [Cayley pairing](PLANES.md#two-new-slots-per-free-plane) reduces its divided determinant to the divided order $l$ with the same two extra derivatives when $k=1$. The auxiliary contents still required are exactly
$$
 (l,l+k,l+k).
$$
The remaining total length is $2p+l+2k$. Odd grades vanish by ordered skew reversal, in the symmetric section and in the sections used below.

## Unprojected trace words

A positive power of $S$ is fixed by the charges of the other moments, so evaluate at $S=1$. Work first with the single moments $\tau_L(x_i)=\tau_M(x_i)=0$. This is sufficient by [centering after the six shifts](../so_d4_20261220/PROOF.md#what-the-grade-two-calculation-must-retain). In fact translating $\Phi$ by
$$
 -\frac{\tau_M(\Phi)}S L+\frac{\tau_L(\Phi)}S M
$$
sets both linear moments to zero and takes $\tau(\Phi^2)$ to $\tau(\Phi^2)+2\tau_L(\Phi)\tau_M(\Phi)/S$. It fixes $\tau_K(\Phi^2)$. Clearing this localization gives the two terms of (2) in [the result](SIXTH.md).

The computation works before pairing with the determinant. No upper bound on the lengths of individual symmetric moments, or projection to a selected list of angular contractions, is used for the upper identity. At each scalar content keep a reference **word** for every trace allowed by reversal parity. Use the defining trace itself on the reference word. Express the difference of any other word from it by adjacent transpositions and the cut rule. When reversal has negative sign there is no free reference. In that case take half the difference of the word from its reversal. This prescription is an identity modulo the equations. It does not require the words chosen to split the quotient to be equivariant. Every cut removes one occurrence of each of $H,E,F$ in total, so all terms with the same remaining grade are collected before the final derivative pairing.

The first pass sorts in $H,E,F$ order. The other sorts from the opposite end in $E,H,F$ order and expresses the reference by interleaving the column labels, taking one of each still present in turn. In a cut let $A,B$ be the two scalar arcs. With no gaugino inserted the entries before the factor $-2\zeta$ and its orientation are
$$
 \tau_K(A)\tau(B)+\tau(A)\tau_K(B)
 -\tau_L(A)\tau_M(B)+\tau_M(A)\tau_L(B)
 -4(-1)^{|A|}\tau_K(A^{\rm rev}B).
$$
The two odd products have the same sign after writing the plus trace first. For one gaugino keep the two splittings between its trace and a $K$ trace. The $K$ equation has just the product of the two $K$ traces. Empty traces give $N+2k,0,0,1$ in the order $\tau,\tau_L,\tau_M,\tau_K$. The total order on the arcs is one less than on the input. With $h$ cuts, the parity used for a free symbol is the parity after subtracting $3h$ scalar slots. At positive odd $h$ the constant is fixed by the reversed word, and at positive even $h$ the reference has no further correction by definition. The two recursions thus use different coordinates.

## Marker extraction

Use the [axial trace-log expansion](../orthogonal_descent_20261219/AXIAL.md#computing-the-ordered-coefficients). In the scalar half trace-log let $F$ be the defining trace and $\mathcal L$ the $K$ trace. Write $g=\partial_v\mathcal L$ at $v=1$, $J$ for the $H$ count of $\mathcal L$, and $D$ in this calculation alone for the first $s$ derivative of $\mathcal L$. The two mixed insertions give $2tg$ and $\delta D$. In a cyclic word of length $n$ the auxiliary trace has multiplier $(-1)^{n+1}/(2n)$. A cubic derivative counts cyclic consecutive triples of $H$ since $H^3=H$. With $i$ original $H$ letters, the corresponding variations of $J,g$ have factors $i-3,-(n-2)$ on $D$.

For constant shifts use the negative second derivatives of $\mathcal L$ and the first derivatives of its two single-gaugino analogues. The first differentiated letter can be brought to the origin of the cycle, cancelling $n$. For a second one sum over all the remaining positions. The trace of a word in the auxiliary matrices vanishes unless $E,F$ strictly alternate after deleting the $H$ entries. Its sign counts the $H$ entries on the second auxiliary index. This includes both starting indices for a pure $H$ word.

As in the [earlier calculation](../orthogonal_descent_20261219/AXIAL.md), take the determinant of the negative second derivative matrix less the outer product of the plus and minus first derivatives. In this determinant a term with $b$ pairs from the outer product must be divided by $b!$. Exchanging two of their columns changes both the permutation sign and the order of the odd minus factors. All $b!$ permutations therefore have the same sign, and the exponential has each single insertion just once. The coefficient with the native six markers is the **negative** of this corrected determinant, from moving the three minus markers after the three plus markers. Its initial value is $-\det B=1/4$.

Multiply the corrected determinant by $\exp(F)J^i(2g)^m/(i!m!)$. For the $s$ row differentiate the entire expression once. For the $\delta$ row multiply by $D$. The code removes the common minus sign until the end.

## Grade six and cutoff checks

At zero cuts, count unshifted $H$ slots. The first terms of $J,D$ have degrees two and four. Put $g_0=\tau_K((1-U_EU_F)^{-1})$. Write $J_2$ for the degree-two part of $J$, and $P_6$ for the unmarked Pfaffian after extracting its six single shifts. The relative $s$ derivative of $P_6$ starts with
$$
 \left[\frac{\partial_s P_6}{P_6}\right]_2=-12 J_2/g_0 .
$$
Indeed the cubic change gives $-\tau(X_H^4/(1-U_EU_F))$ to lowest shifted degree. The two $H$ shifts give $12\tau_K(U_H^2/(1-U_EU_F))=-12J_2$. At $U_H=0$ the $H$ shift pair in the unperturbed determinant separates with entry $g_0$ and zero off-diagonal entries. Single $H$ derivatives of the unperturbed log vanish there.

Thus $w^4$ starts too high. In $w\delta-w^2s$ the variation on $J$ leaves $J(4-i)D$ on a term of $D$ with $i$ unshifted $H$ slots. This kills degree four of $D$. Varying $g$ costs at least four slots as well. The degree-six term left is $+6J_2^3/g_0$ times the common mixed factor $(2g_0)^{d-1}/(d-1)!$ and $P_6$. The $w^3$ row gives exactly its negative. This proof keeps the entire transverse dependence and applies to both values of $k$.

At remaining grades $4,2,0$ the total cut counts are at most $2,4,6$ respectively. The following restrictions on an individual log factor suffice.

* In grade four the only two-cut possibility starts in grade six. If both cuts occur in one factor, the other factors consume at least four $H$ letters at zero cuts. In $J(4-i)D$ the exceptional allocation with both cuts on $D$ would have $i\le4$. Its $i=4$ term is zero, and $i=3$ is excluded by parity since $E,F$ balance and two cuts remove six scalar slots. Hence the two-cut factor has zero **remaining** $H$ degree.
* In grade two a four-cut factor from grade six would require at least four original $H$ letters in it. The same count leaves only the killed $i=4$ term. In grade zero a six-cut factor would have to consume every $H$, which leaves no room for the other marked factors. Hence individual cut maxima are $2,3,5$.
* No trace with one remaining scalar survives centering. The two transverse counts differ by at most two in each factor since at most two letters are added as constant shifts. No other word selection is imposed.

For a finite test at all $d$, take out the common $2^{d-1}/(d-1)!$ and multiply by $4(d+2)z$. After including the row factorials $2^m/(i!m!)$ the nine multipliers are polynomials of degree at most five. The constant of $g$ is one. Each use of a nonconstant part of $g$ costs a cut or at least two remaining scalar letters. This also counts the factor $m$ when one $g$ is differentiated. Every occurrence of the empty ordinary trace $N+2k$ costs a cut. Thus at remaining grade $l$ the extra degree in $d$ is bounded by
$$
 6-l+(3l+2k)/2\le9\qquad(l=0,2,4).
$$
The claimed residual after the same multiplication has degree at most six. Checking $d=3,\ldots,17$ therefore proves equality coefficient by coefficient for every $d\ge3$.

The two word sections yield respectively $97,3206,2960$ and $98,1381,2513$ nonzero log entries in grades $0,2,4$. The resulting coefficients at grades four and two all vanish. At grade zero, before restoring the marker minus, they are the positive coefficient of [equation (1)](SIXTH.md) in magnitude, times $1$ or $(d+12)\tau_K(U_E U_F)-\tau(U_E U_F)/2$ for $k=0,1$ with $S=1$. At zero remaining determinant order the two extra derivatives set both transverse labels to the first scalar.
