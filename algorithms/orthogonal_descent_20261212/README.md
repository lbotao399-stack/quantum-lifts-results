# The actual SO(19) relation differential at grade four

At dotted-first weight $(6,6;4,4,4)$ the flavour and dotted singlet of the **specialization ideal** has classical rank **78** from length 23 to length 24. Its kernel has dimension **117** and the cokernel of dimension **3** injects into the stable ordered quotient. This answers the raw map question in the [ordered calculation](../higher_lifts_20261211/README.md). No higher Taylor-Ward assumption is used.

| Taylor type | Length 23 | Length 24 | Rank | Kernel | Cokernel |
|---|---:|---:|---:|---:|---:|
| $(8,6,3,3,3,1)$ | 13 | 6 | 6 | 7 | 0 |
| $(7,6,3,3,3,2)$ | 82 | 25 | 25 | 57 | 0 |
| $(7,7,3,3,2,2)$ | 10 | 8 | 7 | 3 | 1 |
| $(6,6,3,3,3,3)$ | 90 | 42 | 40 | 50 | 2 |

The other six types vanish. Dimensions and multiplicity-one branching are from the [pinned inventory](https://github.com/lbotao399-stack/quantum-lifts-results/tree/7b0c12cf2cb885e9a8868c970e6e58b5885ae561/algorithms/so19_first_image_20261208). The upper bound below passes from ordered relations to the actual map. Three independent coefficients test the lower bound without reading an ordered frame.

## 1. The quotient of relations

A relation is a formal trace polynomial annihilated by specialization. Work over the rationals with empty loop equal to 19. Quotient first-jet relations by $Q_0$ of the relation space with one second jet. Inside any single determinant path an adjacent swap changes a relation by $Q_0$ of a **relation**. Insert the second jet at those same adjacent slots with the same minor and all other paths untouched. Its split gives the graded commutator, using the native square split for identical odd letters. The same holds in a closed component. Swaps between paths are not used.

By the orthogonal second fundamental theorem removing the 20 minor pairings leaves 20 open paths plus closed components. The [finite-ideal path argument](../higher_lifts_20261211/ORDERED_RELATION_PROOF.md) applies since it only needs within-path swaps. Each odd species has at most three single paths from the symmetric pair of endpoint colours. The four remaining edges allow at most eight further odd letters. Twelve odd letters leave defect two. Costs are one per missing single, one per scalar paired with a ghost, two for two scalars, two for a scalar with both ghosts, and two for a closed mixed ghost trace. Ordinary mixed ghost pairs cost zero.

Let $J$ be the alternating auxiliary matrix of the native Pfaffian tensored with the colour identity. For a sum of marked paths $B$, factor $J$ on the left and use the degree-$D$ part of
$$
 \operatorname{Pf}(J(1+B))/\operatorname{Pf}(J).
$$
Degree counts paths. In the exterior expansion choose the $D$ path terms. Contracting against the remaining copies of $J$ requires $D$ selected endpoints of each auxiliary colour and gives the signed sum of all bijections, exactly the minor. Conversely prescribe endpoints by polarized matrix entries and extract their markers. Taking the skew part adds the reversed path with the same signed value. Thus the coefficients span all minor diagrams. This construction is made in arbitrarily large defining dimension before specializing formal trace coefficients.

After sorting, odd-length words in $B$ have traceless two-by-two coefficients. Even-length words have scalar coefficients. This follows from skew transposition of $JB$ with a minus for each skew letter, including Koszul reversal. Put odd markers to the left of field letters. Write $x$ for the column of three scalars and $U,V$ for the plus and minus gauginos. In the native traceless directions $H,E,F$ the singles have coefficients $X^t x+aU+bV$, with scalar-marker matrix $X$ and triples of odd markers $a,b$. The only further terms needed are
$$
 \left(h(x)+c(x)U+d(x)V+zUV\right)1+L(x)UV ,
$$
with $h$ quadratic, $c,d$ odd linear forms, $z$ even and $L$ traceless and linear. Here $z$ is the sorted coefficient. In the native calculation below the unmarked parameter multiplies $UV-VU$, so sorting gives twice that parameter.

Apply a functional on the singlet quotient, extended invariantly by complete reducibility of the ordinary flavour and dotted groups. The resulting polynomial has flavour character $\det^4$. Hence it is determined on the chart $X=1$ with the other slots arbitrary. Use the inverse scalar matrix on the dense invertible locus, changing all scalar slots too, and extend by polynomiality. Constant auxiliary conjugation and a compensating flavour change act on this chart by the adjoint orthogonal group preserving $\operatorname{Tr}(AB)/2$. An orthonormal basis over the complex numbers suffices for counting since scalar extension preserves rank.

Let $a^3,b^3$ be the products of all three odd entries in basis order and $\widehat a,\widehat b$ the complementary two-entry products with alternating signs. The dot contracts by this orthogonal form. The defect list allows at most the following eight coefficients, even retaining both mixed single choices separately.

| Degree | Component | Possible marker dependence at $X=1$ |
|---|---|---|
|20|Two missing singles|$z^4\widehat a\cdot\widehat b$|
|20|Two scalars|$z^3a^3 b^3\operatorname{tr}h$|
|20|Two mixed slots|$z^2a^3 b^3 c\cdot d$|
|20|Missing plus|$z^3 b^3\widehat a\cdot c$|
|20|Missing minus|$z^3 a^3\widehat b\cdot d$|
|20|Triple path|$z^2a^3 b^3\operatorname{tr} L$|
|20|External $S=\operatorname{Tr}_N UV$|$z^2a^3 b^3$|
|21|No exceptional path|$z^3a^3 b^3$|

The traces of $h,L$ contract their two three-dimensional slots. Each line is unique since the invariant bilinear on the three-dimensional representation is unique and its second exterior power is its dual. The last line is a larger minor whose smaller defect leaves no further entries.

## 2. Cofactor equations eliminate five coefficients

Suppose the functional vanishes on the two-missing-single, external-$S$ and degree-21 entries. We prove it is zero. For a matrix $K$ of positive field degree and even parity differentiate congruence of the Pfaffian by $1+\epsilon K$ at zero. Include an extra odd parameter for an odd word. With $K^\ast=J^{-1}K^tJ$ the degree-20 identity is
$$
 D\operatorname{Pf}_{20}(B)[K^\ast B+BK]
 +D\operatorname{Pf}_{21}(B)[K^\ast+K]
 =\operatorname{Tr}(K)\operatorname{Pf}_{20}(B).
$$
This follows by comparing the twentieth power of a variable multiplying $B$ in $(1+\epsilon K)^t J(1+B)(1+\epsilon K)$. The normalized coefficients have the denominator above. Each multiplication joins ordinary segments within a path, so path sorting is legal. Below the second term vanishes under the functional by the degree-21 hypothesis. The right side is either zero or proportional to the external-$S$ entry.

1. Take $K=UV\,1$ with the mixed path symmetrized before sorting. The variation of $L(x)$ is $2X^t x$. All other products with nonconstant terms contain a repeated ghost. At $X=1$ the trace variation is 6. Hence the triple-path coefficient vanishes.
2. For traceless $T$ take $K=\epsilon' U T$ with a fresh odd marker $\epsilon'$. Its adjoint is itself since the linear field and the auxiliary adjugate each supply a minus sign. The anticommutator $TA+AT=\operatorname{Tr}(TA)1$ varies $c(x)$ by an arbitrary linear form times $\epsilon'$. It varies $z$ by a multiple of $\epsilon'\operatorname{Tr}(Tb)$ and can vary $L$ from the mixed slots. Set $c=d=h=L=0$ after differentiation. The two-missing-single coefficient is zero by hypothesis. Only the missing-plus coefficient remains, so it vanishes. Using $V$ instead forces the missing-minus coefficient to vanish.
3. Repeat the $U$ equation keeping $d$ arbitrary and $c=h=L=0$. The only remaining variation linear in $d$ comes from $c\cdot d$. Its coefficient vanishes.
4. Take $K=x_i T$. The variation of $h$ is $x_i\operatorname{Tr}(T X^t x)$. All other affected entries already vanish. Choose $T$ giving $2x_i$ in the second factor. The trace variation is 2, so the quadratic coefficient vanishes.

The functional is determined by at most three numbers. These are identities of actual alternating minors and require no assumption on independence of the presentation.

## 3. Independent lower bound and assignment to Taylor types

Take the full six single markers, the scalar determinant differential $\det(\partial_X)^4$ and three unmarked mixed paths. Call this row $G$. Write $F$ for the analogous row with two unmarked mixed paths and one external $S$. These are $R_{54}/3$ and $-R_{55}$ in the earlier convention. The full single markers give dotted determinant character three, so both are dotted singlets. For the third test $A$, omit the two $H$ singles and use four unmarked mixed paths. Auxiliary invariance and the scalar determinant contraction reduce the complementary marker tensor to the invariant pairing of the two exterior squares. This is a dotted singlet since replacing a plus single by a minus in the four-marker sum contracts a symmetric metric with an alternating pair, and likewise in the other direction.

In the commuting quotient the log is one half of the defining trace of the auxiliary log determinant. For $w$ the coefficient of one scalar in the $H,E,F$ basis put
$$
 q(w)=-(w_H^2+w_Ew_F)/2,\quad
 g=a_H b_H+(a_Eb_F+a_Fb_E)/2,\quad
 l(a)=-2w_Ha_H-w_Ea_F-w_Fa_E .
$$
Here $z$ is the native unmarked parameter. On one scalar letter $x$ the auxiliary determinant is
$$
 1+2q(w)x^2+l(a)xU+l(b)xV+(4z+2g)UV .
$$
Thus the log coefficients of $\operatorname{Tr}x^2,S,\operatorname{Tr}(x^2UV)$ are $q(w),2z+g,-q(w)(4z+2g)+l(a)l(b)/2$. In the last term moving $U$ through the odd marker reverses the sign. The exponential includes the factorial of every repeated trace. For $D_i=\operatorname{Tr}_N((\phi^i)^2)$ the two columns are
$$
\begin{array}{c|rr}
 &S^6D_1^2D_2^2D_3^2&S^5\operatorname{Tr}_N((\phi^1)^2UV)D_1D_2^2D_3^2\\\hline
G&-15/2&240\\
F&-45/4&315
\end{array}
\qquad
(-15/2)315-240(-45/4)=675/2 .
$$

Both $G,F$ vanish under every scalar-to-dotted raise because the single slots for that dotted species are full. This is a classical operation. The split of a second jet is the graded commutator of its two first slots, so $Q_0$ is Taylor-natural. Sorting and specialization are also natural. In the characteristic-zero tensor decomposition the dotted-first highest weight has the first two rows of the Taylor partition as dotted counts and the column lengths below them as scalar counts. Hence both rows belong to $(6,6,3,3,3,3)$.

For $A$ replace $\phi^3$ by $\phi^3+\alpha U+\beta V$ with exterior parameters $\alpha,\beta$. This shifts $a,b$ by the third row of $X$ times those parameters. The coefficient of $\alpha\beta S^7D_1^2D_2^2D_3$ is **$-5$**. In the four-type inventory the only diagram containing the dotted singlet subdiagram $(7,7)$ is $(7,7,3,3,2,2)$. Thus the third component occurs, exhausting the upper bound.

The ordered quotient kills every classical variation. It detects three independent relation classes and so is injective on the entire indicated cokernel. Subtracting the three multiplicities from the first-jet column gives the four ranks. In particular an ordered-zero finite relation here already has a primitive which is itself a relation. An arbitrary lift of a classical cycle at this grade can consequently be corrected to a stable cycle. Its quantum fate also needs a stable quantum chain argument. No final-page or physical instanton conclusion follows from this rank alone.

## Replay

```sh
python3 -B rank.py | diff -u result.json -
```

[The script](rank.py) expands the determinant-fourth differential, checks its contraction $1036800$, multiplies all odd markers in order and checks both one-sided controls on the double raise. Its [output](result.json) uses the four pinned dimension pairs and the proven split above. The script computes the nonzero minors. The upper bound is the cofactor proof in section 2.
