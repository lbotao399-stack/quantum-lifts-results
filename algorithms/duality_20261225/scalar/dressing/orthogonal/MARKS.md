# Four rational tests of the universal quotient

[Rank argument](README.md#four-first-state-images) · [Integer coefficients](series.txt.gz) · [Verifier](series.py) · [Endpoint coordinates](../../../mixed/orthogonal/SECTION.md)

At $IBBBB_{16}$ a universal dual class has one closed hook and scalar circles. In the [hook coordinates](../../../mixed/orthogonal/TRACE.md#the-one-hook-differential) use the symmetric slots of an even circle of length $k$ with one extra slot, in the kernel of total symmetrization. The four polynomials in the file use only these classes. Their weights are $(9,2,2,2,2)$. All ordinary Taylor raisings, all hook symmetrizations and the [polynomial section checks](../../../mixed/orthogonal/SECTION.md#why-restriction-to-three-singleton-vectors-is-exact) give zero. Their coefficient matrix has a minor of order four nonzero modulo 251. Thus they are independent over the rationals.

To generate candidate rows one can distribute two determinants of size five and seven copies of the first label on the factors, then project the hook by $k$ times the original term minus the sum of the interchanges of its extra slot with each symmetric slot. Look for linear combinations whose marked values are cuts. Only the four successful combinations and their preimages enter the proof.

## Marking without labelled interval lists

Work in the [reduced resolution](../../../../so9_odd_20261222/RANKS.md#the-marked-coefficients-and-the-transpose-calculation). Use the odd cut $\delta$ on open paths and scalar circles. On an unmarked formal hook $T$ take $\delta T=f$, the [one-pair transgression](../../../../so11_window_20261220/OPERATIONS.md#one-exterior-pair). For the hook $a_1\cdots a_k\otimes b$, unproject by extracting each $a_i$ in turn and forming $a_i\wedge b$, with weight $1/(k+1)$. The remaining singles divide into two ordered subsets. A subset of size $j$ gets weight $(j+1)(k-j)/\binom{k-1}j$ from the two derivatives and symmetric polarization. Apply the two endpoint contractions with the supertrace sign and the half-difference of orders. This is `onhook` in [transfer.py](transfer.py).

Write $U$ for changing an even end to an odd one, $\alpha$ for the reverse operation. Both kill the formal unmarked hook and scalar circles. The transgression is killed by $U$ and $\delta$. On the traceless-shift kernel with $m$ open paths one has $U\alpha+\alpha U=2m$. Start with the given universal row $R_0$. At positive mark count $n$ take
$$
 R_n=\frac{\alpha\delta R_{n-1}}{2m},
 \qquad m=
 \begin{cases}
 n &\text{on terms retaining the hook},\\
 n+1 &\text{on terms with the hook opened}.
 \end{cases}
$$
The denominator uses the **output** path count. Indeed $U\delta R_{n-1}=0$ by induction, so $UR_n=\delta R_{n-1}$. Every term produced by this recursion has positive path count at positive order.

The signed marking of the original trace satisfies the same equations after the [one-hook correction](../../../mixed/orthogonal/TRACE.md#a-representative-commuting-with-scalar-deletion). If two solutions differ by $D_n$ with $D_0=0$, write $D_{n-1}=UB_n-\delta B_{n-1}$. Then $U(D_n+\delta B_n)=0$. Applying $\alpha/(2m)$ gives $B_{n+1}$ with $D_n=UB_{n+1}-\delta B_n$. This starts with $B_0=B_1=0$. The coefficient at ten marks therefore gives the same cohomology class modulo the shift. The argument also works directly on products by the graded product rule.

Since $\alpha R_{n-1}=0$, the numerator can instead be evaluated by the even derivation $\alpha\delta+\delta\alpha$. This derivation acts separately on factors, replaces the formal hook by $\alpha f$ and kills any singleton with two even ends. One can specialize the three singleton vectors before starting the recursion. There is at most one path with an odd end and it never occurs together with the formal hook. Thus sorting the factors during the even substitution carries no sign. To use integers the verifier multiplies the entire step by $2n(n+1)\cdot30240$ and checks divisibility on every local coefficient. The product of these ten multipliers is restored in the final equation.

## Four zero remainders

The file alternates `H` for the original universal row with `V` for the cut preimage in the ten-path section. The two numbers in each header are the term count and the common denominator. Each subsequent line is an integer numerator followed by the factors in [section format](../../../mixed/orthogonal/SECTION.md#reading-the-certificates). Check the preimage as a highest polynomial with zero odd ends. All ten-mark outputs have zero retained-hook term. With the shift projector on eleven paths, the remaining equation is
$$
 R_{10}=\left(1-\frac{U\alpha}{22}\right)\delta V .
$$
It is an equation in the whole section, including terms with scalar factors.

| Row | Universal terms | Terms at ten marks | Preimage terms | Preimage denominator | Nonzero differences |
|---|---:|---:|---:|---:|---:|
| 1 | 9,906 | 0 | 0 | 1 | 0 |
| 2 | 15,318 | 0 | 0 | 1 | 0 |
| 3 | 26,012 | 1,304 | 540 | 5 | 0 |
| 4 | 7,202 | 11,700 | 2,212 | 35 | 0 |

This proves the upper bound $35-4=31$ on the rank of the inclusion of ideal cohomology in universal cohomology. No kernel modulo a prime is used for that upper bound.
