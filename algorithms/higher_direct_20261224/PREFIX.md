# Summing the ordered trace words with symmetric prefixes

[Tenth differential](TENTH.md) · [Coefficient recursion](prefix.cpp) · [Marker extraction](prefix.py) · [Checks](prefix_check.py)

Use the [native trace equations](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators) in $H,E,F$ order, with $L=\lambda_+$, $M=\lambda_-$, $K=LM$. Strip the common factor $-2\hbar\det X$ of each cut of the three scalar combinations $U_H,U_E,U_F$ with marker matrix $X$. The coefficient of a cut still includes the orientation of its three scalar directions. Here $\tau_K$ appends $K$ in the defining colour trace. The symmetric moment of each nonempty scalar content is a free coefficient before finite identities. The count below is at fixed power of $S=\tau_K(1)$, with that power suppressed.

## The split equation

Use the same letters $U_i$ with $i=0,1,2$ labelling $H,E,F$. To sum words weighted by matrices $A_i$ take
$$
 B=A_0 U_H+A_1 U_E+A_2 U_F,\qquad
 R=(1-B)^{-1},\qquad P=t_0 U_H+t_1 U_E+t_2 U_F .
$$
The $t_i$ commute. The ordinary moment of $P^m$ contains the multinomial factors of the symmetric section. Take the colour trace entrywise, so the auxiliary matrices remain in order. For any matrix-weighted letter $B$,
$$
 (m+1)P^m B =
 \sum_{\substack{i=0,1,2\\\mathrm{scalar\ labels}}} A_i\partial_{t_i}P^{m+1}
 +\sum_{\substack{p+r=m-1\\\mathrm{prefix\ positions}}}
   (r+1)P^r[P,B]P^p .
 \tag{1}
$$
Indeed move the distinguished letter from each position to the right endpoint. The commutator at position $r$ occurs $r+1$ times.

Let $F_m=\tau_K(P^mR)$ and denote the three-direction orientation by $\epsilon_{ijk}$, with $\epsilon_{012}=1$. Use $R=1+BR$ in (1). Cutting a second $P$ gives zero by antisymmetry. A cut inside $R$ separates two independent resolvents, giving
$$
\begin{aligned}
(m+1)F_m={}&(m+1)\tau_K(P^m)1
 +\sum_{\substack{i=0,1,2\\\mathrm{scalar\ labels}}} A_i\partial_{t_i}F_{m+1}\\
 &+\sum_{\substack{p+r=m-1,\ i,j,k\\\mathrm{prefix\ positions\ and\ orientations}}}
 (r+1)t_i\epsilon_{ijk} A_j F_p A_k F_r .
\end{aligned} \tag{2}
$$
Every term in the last line uses **one cut**, so at order $h$ keep orders summing to $h-1$ in the two factors. A coefficient with $h$ cuts and $l$ letters left in symmetric moments has total word length $3h+l$. It vanishes at $m>h+l$ because at most one letter of the first prefix can enter each nonzero cut. This gives a recursion by ascending cut order and descending $m$. Constant displacements inside powers of a scalar use the ordinary binomial translation of the moments. They preserve the split equation since a constant is never cut.

## The two sides of the orthogonal reversal

The ordinary trace has, in addition to the derivative of the split equation, the term
$$
 -4(-1)^{|A|}\tau_K(A^{\mathrm{rev}}B')
$$
for a cut with scalar words $A,B'$ on the two sides. In (2) the reversed side starts with $P^p$. After reversal this prefix separates the two resolvents. Use an independent second prefix $P'=t'_0U_H+t'_1U_E+t'_2U_F$ until all its letters are accounted for.

First set $F_{m,n}=\tau_K(P^m(P')^n R)$. For $n=0$ use (2). For $n>0$ apply (1) with distinguished letter $P'$. This gives the derivative of $F_{m+1,n-1}$ in the direction $t'$, plus the same sum of cuts as in (2) with
$$
 A_j F_p A_k F_r\quad\longmapsto\quad
 t'_j F_{p,n-1} A_k F_r .
$$
There is no initial term when $n>0$. No cut at a second $P'$ survives the alternating factor.

For the two separated segments let $\bar A_i=-A_i^{\mathsf T}$, with transpose only on the auxiliary matrices, and let $\bar R$ use these matrices. Write $Y_{m,n}$ for the trace of $P^m\bar R(P')^n R$ keeping the two sets of auxiliary indices in separate tensor factors. In these reversal terms all the symmetric moments have even degree and no constant shift. Skew reversal gives
$$
 \tau_K(P^m\bar R(P')^n)=(-1)^{m+n}F_{m,n}^{\mathsf T}.
$$
Expand the beginning of $\bar R$ and use (1). The initial term is $(m+1)1\otimes F_{m,n}$. The derivative acts by $\bar A_i\otimes1$ on $\partial_{t_i}Y_{m+1,n}$. In the cut sum in (2) substitute the following three contributions for $A_jF_pA_kF_r$, according to which segment is cut,
$$
\begin{array}{ll}
 \bar R &(\bar A_j(-1)^p F_p^{\mathsf T}\bar A_k\otimes1)Y_{r,n},\\
 (P')^n &
 \displaystyle\sum_{\substack{u+v=n-1\\\mathrm{second\ prefix\ positions}}}
 t'_k\big(\bar A_j(-1)^{p+u}F_{p,u}^{\mathsf T}\otimes F_{r,v}\big),\\
 R &(\bar A_j\otimes1)Y_{p,n}(1\otimes A_kF_r).
\end{array}
$$
This is closed under further cuts.

For the correction to the ordinary trace take (2) with zero initial moment, and linearize the product in each factor. In that product add
$$
 -4(-1)^p A_j\,
 \left.\mathcal C_k(Y_{r,p})\right|_{t'=t},
 \qquad \mathcal C_k(U\otimes V)=U^{\mathsf T}A_k V .
$$
The minus signs in $\bar A_i$ supply the rest of $(-1)^{|A|}$. This yields the full unmarked correction. Taking $t'=t$ before differentiating the first prefix would introduce spurious terms.

## Axial changes and marker coefficients

The [implementation](prefix.cpp) uses two states per remaining axial path length $0,\ldots,4$. At zero remaining length the matrices for the three single steps are $-H,-E,-F$. The extra transitions from length zero to lengths one, two and four are respectively $-\nu H,-sH,-vH$, each consuming one $U_H$. At positive length the only transition consumes $U_H$, acts by the identity and reduces that length by one. Eliminating the positive lengths therefore gives the original pencil with
$$
 U_H\longmapsto U_H+\nu U_H^2+s U_H^3+v U_H^5 .
$$
Here $v$ is the quintic marker, with spectral argument fixed at one. For the half trace-log take minus the auxiliary trace of the length-$n$ coefficient of $F_0$ divided by $2n$, $n>0$. In a cyclic word the factor $n$ counts all possible starts, including the internal letters of a marked path. Equivalently the trace-log identity follows by the Schur complement, whose eliminated triangular block has determinant one. Keep the constant, $s,s^2,v,\nu,\nu^2$ coefficients. Double each square coefficient for its second derivative.

For the [odd-marker determinant](../orthogonal_descent_20261219/AXIAL.md#computing-the-ordered-coefficients) take the three constant displacements and use $\nu$ as the fourth direction. Each cross entry is the negative second derivative of the $K$ log minus the product of the two first single-gaugino derivatives in order $L,M$. At the tested weights two such products cannot occur. The usual determinant thus gives the required extraction after the common marker sign is removed. An ordinary scalar moment differentiates a symmetric $K$ moment in the split equation, and a pair of single-gaugino moments uses the negative mixed derivative. With $a$ nonempty moments at $h$ cuts the empty-moment derivative has factor $N(h+1-a)$. Add the orthogonal correction computed above.

In the coefficient after $i$ cubic and $l$ quintic derivatives of the mixed log let $q$ be the number of axial letters before displacement and $n$ the total length. The linear mark differentiates the $q-3i-5l$ remaining axial positions. The mixed resolvent weights the same log by $-(n-2i-4l)$ on nonconstant terms. A mixed cubic or quintic inserts the corresponding derivative of the mixed log. These are the factors used in [the product derivatives](prefix.py). They use the original Taylor coefficients and the same marker order throughout.

For the grade-six, four and two tests the weight $n+g/2-2$ of a centered moment with $n$ scalar and $g$ gaugino arguments is bounded in total by three, two and one respectively. The elementary scalar quadratic has weight zero, and $S$ is assigned zero. After extracting the elementary Gaussian, each nonconstant ordinary log costs a cut or at least two weight units. The mixed factors cost a cut or at least one. The numbers of cuts are at most three, five and seven. The longest required undifferentiated scalar word has $3\cdot7+4=25$ letters.

For clarity, the moment lists for one split log before the ordinary and single-gaugino derivatives are given below. A list gives the scalar degrees, with empty factors suppressed. The last column is for the reversal source, which never receives these derivatives.

| Degrees | Largest cut order | Largest order needing reversal |
|---|---:|---:|
| empty, $2$ | 7 | 7 |
| $2,2$ | 7 | 5 |
| $2,2,2$ | 5 | 3 |
| $2,2,2,2$ | 3 | |
| $4$ | 5 | 3 |
| $2,4$ | 3 | |
| $3$ or $3,3$ | 3 | |

The extra degree-two slot on the split side permits a derivative in the elementary scalar moment. Each pair of single-gaugino moments already costs three. In a closed auxiliary trace the counts of $E,F$ agree after the shifts. A nonzero difference before shifts therefore needs both a shift on that log and a compensating moment elsewhere. Such a compensation costs at least one weight unit since ordinary logs are balanced. No unbalanced degree-two moment is required at grade two. Grade four needs at most one degree-two moment per unbalanced log. The [input lists](prefix.py) retain all these cases. The recursion stores only moment coefficients, auxiliary indices and the degrees in two commuting prefix variables per scalar direction.

## Direct comparisons

The [word replay](prefix_check.py) keeps the two original adjacent-inversion choices and adds cyclic block counts for a quintic and for two ordered, disjoint cubic blocks. At seven cuts the unshifted log terms agree as follows. Each pair gives the split value followed by the orthogonal correction before restoring the cut factor.

| Log derivative | Split | Reversal |
|---|---:|---:|
| none | $4845/7$ | $-267276/7$ |
| cubic | $255/4$ | $-4262$ |
| two cubics | $5/6$ | $-194/3$ |
| quintic | $1/8$ | $-109/10$ |

In total both reductions agree with the prefix recursion on 771 split coefficients and 102 reversal coefficients. These comparisons check common inputs. The length-25 evaluations use the recursion proved above.

## Additional directions for mixed targets

For the [mixed eighth differential](MIXED_EIGHT.md), the transition from remaining length zero to three represents a quartic in the axial column. Use one plus quartic and one minus quadratic or the opposite pair. The two even-length blocks lower the total word length by four. Their log coefficient uses one copy of each block. Also retain one cubic and one or two quadratic blocks, doubling the coefficient with two identical quadratic blocks. These are the cubic derivatives of the one- and two-direction entries. In the [independent calculation](prefix_check.py) choose ordered disjoint cyclic blocks and contract the literal two-dimensional matrices after collapsing each to one axial letter. The log sign uses the collapsed word length. Both inversion choices agree with the prefix recursion on 93 additional split coefficients through length fifteen.
