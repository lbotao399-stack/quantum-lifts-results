# A nonzero third map from the proposed fifth-order source

Let $O_0=h(R)$ be the original $SO(19)$ candidate for $S^{10}$ with $r=5$. In the ordered 22-letter quotient at dotted-first weight $(8,8;2,2,2)$ the coefficient of
$$
 S^8\,\operatorname{Tr}_{19}((\phi^1)^2)
       \operatorname{Tr}_{19}((\phi^2)^2)
       \operatorname{Tr}_{19}((\phi^3)^2)
$$
in its **third** differential is
$$
 \boxed{38556000}.
$$
This removes the particular leading source on the third page. Other source directions can still matter for $S^{10}$.

The [full first image](FIRST.md) gives $\pi Q_1 O_0=-840\pi R_{54}$. Use the negative sorting primitive $O_1$ of $Q_1O_0+840R_{54}$, and the negative odd-trace primitive $O_2$ of $Q_1O_1$. The homotopies specify the corrections as finite sums with the original factorials. In stable traces,
$$
 (Q_0+\hbar Q_1)(O_0+\hbar O_1+\hbar^2O_2)
 =R-840\hbar R_{54}+\hbar^3 Q_1 O_2 .
$$
The two relations on the right vanish after specialization. There is just one second jet in every correction and the rest are first jets. An order $k\ge2$ operation on $k+1$ of these letters can use at most $k+2<3k$ flavour slots. This is a complete kernel exclusion for this chain, distinct from the [three-input example](../n4_d2_20261219/README.md).

## Trace calculation

Use a functional with three formal commuting scalar labels and set $S$ to one in its evaluation. This is coefficient extraction at fixed gaugino counts. It sends a symmetrized trace with no gaugino and two scalars to the corresponding entry of a symmetric matrix $G$. The zero-letter trace is $N$. A trace with just $L,M$ in this order is sent to one. Every other positive-degree symmetrized trace has value zero. The functional multiplies over trace factors. At the end we extract the coefficient of $G_{11}G_{22}G_{33}$. Both gauginos can be moved to the end by the exact graded exchanges with a gaugino, whose first quantum action vanishes. Discard repetitions of the same gaugino. The functional vanishes on traces with just one gaugino.

Write $T(w)$ for the value on a scalar word $w$, and $T_K(w)$ for the value with $K=LM$ appended. We require a polynomial in $\hbar$ through degree three annihilating the stable equations on one-second-jet words. Within a cyclic trace an adjacent $[\phi^i,\phi^j]$ can be replaced by the negative first action on the corresponding second jet times $\hbar$. For cyclic $(i,j,k)$ sum over all cuts $w=A\phi^k B$ in the scalar word. The two recursions are
$$
\begin{aligned}
 T_K([\phi^i,\phi^j]w)
 &=-2\hbar\sum_{\substack{w=A\phi^k B\\\mathrm{cuts}}}T_K(A)T_K(B),\\
 T([\phi^i,\phi^j]w)
 &=2\hbar\sum_{\substack{w=A\phi^k B\\\mathrm{cuts}}}
 \left[4(-1)^{|A|} T_K(A^{\rm rev}B)
       -T_K(A)T(B)-T(A)T_K(B)\right].
\end{aligned}
$$
Here $|A|$ is the number of letters and $\mathrm{rev}$ reverses the scalar word. An opposite order of the flavour indices changes the sign.

To see both the sign and completeness, expand the native antisymmetric commutator pair with its defining completeness tensor. For scalar $A$ the result between the two positions, with the sign for the negative first action, is
$$
 2\left(\operatorname{Tr}(LA)M-\operatorname{Tr}(MA)L
 -\operatorname{Tr}(KA)1-\operatorname{Tr}(A)K
 +4(-1)^{|A|} A^{\rm rev}K\right).
$$
The first two terms have two one-gaugino traces when the rest is scalar. With $K$ already appended only $-\operatorname{Tr}(KA)K$ contributes. If the old gauginos lie in opposite arcs, moving the second new gaugino past the first old one gives the extra minus sign. The surviving two-trace term for arcs $LA,MB$ is again $-2T_K(A)T_K(B)$. Reversing the two old gauginos reverses the value. With any other gaugino count the answer is zero: an internal action produces at most two traces with at most one of each gaugino apiece, and a single unmatched gaugino has zero value. A join between two different traces vanishes before taking this functional because each opened trace contains a commutator with a gaugino after cyclic rotation. Moving that gaugino through the other first jets is exact. These are all complementary scalar positions. This explains why the multiplicative evaluation is allowed here.

At order $j$ in $\hbar$ the scalar multiset of $T_K$ or of the constant part of $T$ must be $(j,j,j)$. The coefficient of $G_{11}$ in $T$ has multiset $(j+2,j,j)$. Other linear coefficients follow by flavour substitution. The recursion is linear in $G$. A symmetric form is a linear combination of squares of linear functionals, and determinant-one flavour substitutions take the first coordinate to any nonzero such functional. They preserve the antisymmetric flavour tensor in the recursion. The zero symmetric averages and adjacent differences determine every word uniquely. Consequently this construction works for every $G$, including all off-diagonal components.

The [producer](moments.py) solves by an elementary shear. For a fixed occurrence of the third flavour replace it by the second and apply the operation changing the second back to the third in all possible positions. Both the constant test and $G_{11}$ are invariant under this shear. With $j$ original occurrences of the second flavour, $(j+1)$ times the desired value is the sum of the differences from the $j$ swapped words. Each difference telescopes along adjacent interchanges. The replay verifies every adjacent equation, cyclicity, signed reversal and zero symmetric sum on 13232 words. The [separate calculation](audit.py) instead sorts each word to a fixed one, uses the native SO action on each actual second jet, and subtracts the exact mean. There are 9542 distinct native evaluations.

The functional therefore annihilates all stable one-second-jet equations through order three. At grade two its leading multipliers are precisely the indicated bilinear trace test. The [congruences](FREEDOM.md) prove that it annihilates every earlier image in this channel after finite specialization. The scalar monomial test is applied to a singlet residual. If an arbitrary earlier image could cancel the residual modulo $Q_0$, its scalar and dotted average would do so as well.

## Determinant extraction

Use the generating series of [the first calculation](FIRST.md). For $U_i$ given by the scalar marker columns and $\sigma_i$ the three native auxiliary matrices in $H,E,F$ order, put
$$
 Z=\sum_{\substack{i\in\{H,E,F\}\\\mathrm{auxiliary}}}\sigma_i U_i .
$$
Each recursion consumes one antisymmetric triple, contributing $\det X$ in the original scalar labels. Write $z=\hbar\det X$ solely for coefficient extraction. Let $q_i=X_{iH}^2+X_{iE}X_{iF}$ and $q=\sum_{\substack{1\le i\le3\\\mathrm{flavours}}}q_iG_{ii}$ on diagonal $G$. The evaluated half trace-log has four kinds of terms:
$$
 A(z)+B(z)q+C(z)\,\eta^{\mathsf T}g\,\xi+D(z)t ,
 \qquad g_{ij}=\tfrac12\operatorname{tr}_2(\sigma_i\sigma_j).
$$
The triples $\eta,\xi$ are the plus and minus odd markers. The bilinear and the two-marker terms have the unique auxiliary invariant form $g$. Single-marker terms vanish, and higher terms in a single trace repeat a gaugino. Thus it suffices to compute the $HH$ coefficients in these two terms.

For $A$ and $B$ take the constant and $G_{11}$ parts of the scalar half trace-log at identity scalar markers. The $t$ coefficient uses $T_K\operatorname{tr}_2(1+Z)^{-1}$. For $C$ insert one $H$ in front and the second in every position of the remaining scalar word, with multiplier $(-1)^n/2$ on $n$ scalar letters. This follows by differentiating the logarithm twice and moving both odd markers to the left. The rational coefficients are

| $[z^j]$ | $A$ | $B$ | $C$ | $D$ |
|---:|---:|---:|---:|---:|
| 0 | 0 | $-1/2$ | 1 | 2 |
| 1 | $-34$ | $-2$ | 4 | 6 |
| 2 | $-158$ | $-14$ | 28 | 40 |
| 3 | $-3328/3$ | $-120$ | 240 | 336 |

The six single markers give $-\det g\, C^3=C^3/4$. There are two unmarked mixed insertions. The bilinear output uses $(Bq)^3/3!$. Its three distinct diagonal entries cancel the $3!$. Removing just the scalar-marker contractions gives
$$
 [z^3]\frac{\exp(A) B^3 C^3 D^2}{4\cdot2!}=-\frac{19}8,\qquad
 [z^2]\frac{\exp(A) B^3 C^3 D^3}{4\cdot3!}=-\frac38 .
$$
The second value uses the marked mixed path. Restoring its multiplicity and comparing the determinant extractions of orders four and five gives the relative factor $-840\cdot3/(5\cdot6\cdot7)=-12$.

Finally $\det(\partial_X)^2(q_1q_2q_3)=-12$ at zero. Equivalently the coefficient of $G_{11}G_{22}G_{33}$ in $\det(\partial_X)^2 q^3$ is $-72$. **With the three distinct diagonal coefficients counted once**, the first convention gives $-12$, and the exponential has no remaining factorial on that monomial. The ratio of determinant norms is $60\cdot120\cdot210$. The sign for the differential is minus the relation pairing by the stable equation at the start.

$$
 -60\cdot120\cdot210\cdot(-12)
 \left(-\frac{19}8-12\left(-\frac38\right)\right)
 =38556000.
$$
The independent first-order control with $N=11,p=6,r=3$ uses the same three distinct bilinears. Its coefficient is $-135$, in agreement with direct native reversal. The pure third-order controls for $p=6,\ldots,13$ reproduce all eight coefficients of the [earlier theorem](../structural_uniform_20261204/UNIFORM_PROOF.md).

The earlier development value $231336000$ used the contraction of $q^3$ after the exponential multiplicity had already been canceled. Both replays now test the distinct-flavour coefficient and the native first-order control.
