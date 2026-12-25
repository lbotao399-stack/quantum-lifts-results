# A first tenth differential

[Examples](README.md) · [Upper determinant](SEVENTH.md#three-other-eliminations) · [Ordered trace calculation](PREFIX.md) · [Replay](tenth.py)

For $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ in the [relative ordered complex of $SO(N)$](../so_d4_20261220/PROOF.md#terminal-complex), the family
$$
 N=30+d,\qquad p=15+d,\qquad d\ge3
$$
has **first incoming order ten** on $[S^p]$. Thus $N-p-2=13$ and $d=2p-N$.

## The full earlier quotient

Use the [finite identity reduction](../orthogonal_descent_20261219/RELATIONS.md). A grade-$j$ relation has maximal defect $2j-13$. All grades below seven are absent. In the identity quotient keep every lower grade, so a classical derivative of an identity is replaced by its negative first variation one grade below. This retains every homogeneous correction. The dimensions from above are

| Grade | Bounds in increasing defect | Total |
|---:|---|---:|
| 7 | $1,1$ | 2 |
| 8 | $1,1,3,8$ | 13 |
| 9 | $1,1,3,8,20,51$ | 84 |

At most five mixed pairs occur in higher components and the available count $p-j-3$ is at least six. Thus the [contraction dimensions](../orthogonal_descent_20261219/poles.py) are fixed. The last entry uses the $52$ contractions minus one regularity equation. Indeed the product of two scalar quartics and one mixed quadratic along the first axis is the second column of [the pole calculation](EIGHTH.md#the-possible-excess-at-c11). With mixed power $m=d+3$ the coefficient $4m+8$ gives a pole at order twelve, whereas the determinant allows only eleven. The axis contraction is nonzero on a single scalar direction. This supplies the needed subtraction for every $d$.

At grade nine reversal kills the ordered leading value. In grade eight the [null substitutions and closed spectators](../orthogonal_descent_20261219/NINTH.md#root-calculation-for-these-substitutions) give **eighty** independent values. The size is $p+21-e$ at defect $e$. If $b'$ mixed pairs enter the higher slots, the [root Hessian](../orthogonal_descent_20261219/FIRST.md) gives the multiplier
$$
 \left(5-e+\frac{d+3-b'}{2}\right)(d+4-b')>0,\qquad 0\le b'\le e\le5 .
$$
For each type polarize using the [grade-eight angular form](ELEVENTH.md#the-earlier-image-test). In increasing defect the ranks within the types of [the enumeration](../orthogonal_descent_20261219/poles.py) are
$$
 \begin{array}{c|l|r}
 e&\text{ranks}&\text{total}\\\hline
 0&1&1\\
 1&1&1\\
 2&2,1&3\\
 3&1,3,2,2&8\\
 4&2,4,5,1,5,3&20\\
 5&1,5,4,2,11,2,3,7,6,6&47
 \end{array}
$$
At defect five only the five fully symmetric ten-slot terms exceed width eight. The polarization test computes the actual pairing ranks. As in the [triangular argument](../orthogonal_descent_20261219/NINTH.md#independence), terms with fewer components at the same defect, or smaller defect, leave these ranks independent.

The upper dimension through grade nine is $99$. It suffices to produce $19$ more independent positive values **in the kernel of the entire grade-eight output**. The following minor does this without assuming which four additional grade-nine combinations suffice.

## Thirty-seven inputs

In the shifted axial entry $X_H$ of the [six-shift pencil](PAIRED.md) use the changes below. Here $L=\lambda_+$, $M=\lambda_-$ and $K=LM$. Use the reversal projection of each path before exchanges. The names are coefficient strings in [the replay](tenth.py).

| Marker | w | s | d | ab | v | q |
|---|---|---|---|---|---|---|
| Change | $X_H K$ | $X_H^3$ | $X_H^3 K$ | $X_H^2 L,\ X_H^2 M$ | $X_H^5$ | $X_H^5 K$ |

The two odd markers in `ab` occur in that order. Keep the actual remaining mixed power $m'=p-j-3-b'$. If the linear mark occurs $w$ times and the scalar cubic $i$ times, multiply the extracted coefficient by $w!i!m'!/2^{m'}$ and divide by the [native determinant pairing](PLANES.md#two-new-slots-per-free-plane) $j!(j+1)!(j+2)!/2$. Attach $\hbar^{9-j}$. The empty string is denoted by $1$. Take the following first 32 inputs in the displayed order.

| Grade | Strings |
|---:|---|
| 7 | $1,w$ |
| 8 | $1,w,ww,s,www,ab,ws,d$ |
| 9 | All eight strings of grade eight, then $wwww,wab,wws,ss,wd,v,wwwww,wwab,wwws,wss,wwd,sd,wv,q$ |

For the last five inputs use the [closed spectators](../orthogonal_descent_20261219/LOWER.md#explicit-spanning-pencils) in the shifted direction. Use $z=S$, $g=\operatorname{Tr}_N(X_H^2)$ and $o=\operatorname{Tr}_N(X_H L)\operatorname{Tr}_N(X_H M)$. Write the grade as a subscript. In the following order take
$$
 (T)_9-(d+13-2e-b')(T)_8+
 \begin{cases}
  2(zw)_8,&T=zww,\\
  0,&\text{otherwise},
 \end{cases}
 \quad
 \begin{array}{c|cc}
 T&e&b'\\\hline
 zz&2&2\\zzz&3&3\\zww&3&3\\zg&3&1\\o&3&1
 \end{array}
$$
Each summand is an actual identity of size $p+2j+3-e\ge N+1$. The full grade-eight values of these five combinations vanish. Indeed in the [spectator residue](../orthogonal_descent_20261219/LOWER.md#reduction-to-three-even-columns-of-trace-polynomials) the grade-nine multiplier on the common grade-eight column is
$$
 [x]\,(1+2x)^{5-e}(1+x)^{d+3-b'}=d+13-2e-b'.
$$
For $zww$ the two factors $b-x-2x^2/3$ of [the linear mark](PLANES.md#the-same-elimination-in-every-larger-dimension) also give $-2b$ at first order. This is exactly the additional subtraction shown above. The closed factors are independent of the spectral argument and are retained inside the six-marker extraction.

## Eighteen leading tests and nineteen lower ones

At grade eight use [the distinct-plane calculation](../orthogonal_descent_20261219/AXIAL.md#separating-the-two-directions-with-eight-scalar-slots). If the deformed axial entry is $f(x)$, extract from $\exp[-Y(f(x)^2-x^2)]$ with the two axial shifts. Here $Y$ is the distinct-plane moment. For grade nine include also the two-plane term there with the divided difference of $f$ and the empty-plane count $N/2$ minus occupied planes. This divided difference holds for the quintic as well, by differentiating at each of its five positions. All nonbasic scalar indices are axial. For $2k$ such indices the angular coefficient before the common mean is $(-1)^k4!/(4-k)!$ through $k=4$, and zero above. Remove the common $2^d$ and use the eighteen resulting monomial coefficients.

For precision, write $Y_n$ with the gauginos following $n$ for the nonbasic moment with $n$ axial slots. The list is given in its matrix order, writing products explicitly,
$$
 \begin{aligned}
 &1,\ Y_{2LM},\ Y_{2LM}^2,\ Y_{2LM}^3,\ Y_{2LM}^4,\
 Y_{2LM}^2Y_4,\ Y_{2LM}^2Y_{4LM},\ Y_{2LM}Y_{3L}Y_{3M},\\
 &Y_{2LM}Y_4,\ Y_{2LM}Y_{4LM},\ Y_{2LM}Y_6,\ Y_{3L}Y_{3M},\
 Y_4,\ Y_4^2,\ Y_4Y_{4LM},\ Y_{4LM},\ Y_6,\ Y_{6LM}.
 \end{aligned}
$$
These exhaust the leading output on the chosen inputs. Indeed after extracting the two axial shifts, one mixed pair, one ordinary or two single axial factors at a time, the terms are exactly the finite exponential and root products in [axis](tenth.py). Every coefficient is affine in $d$. The root can either consume one mixed power, supplying a falling factorial of length one, or use one empty plane, never both. Thus the list at $d=3,4$ suffices to verify the support for all $d$. Vanishing of all eighteen coefficients gives zero on the centered slice and hence the whole grade-eight output by shift invariance, the scalar determinant character and homogeneity.

At grades six, four and two use ordinary centered moments and [the prefix recursion](PREFIX.md). It evaluates every relevant ordered coefficient including the reversal term. The symbols $T_n,K_n,L_n,M_n$ below denote symmetric scalar moments of degree $n$ with respectively no insertion or $K,L,M$ appended. Use $S=1$ to read coefficients of the unique remaining mixed power, $T_2$ the unit test form, and $L_1=M_1=0$. In the three-direction determinant the two odd spectator traces in $o$ leave the axial cofactor, and $g$ gives its axial quadratic times the determinant minus twice that cofactor. For the scalar matchings take [the Gram coefficients](../orthogonal_descent_20261219/axial_tests.py) in the following order.

| Grade | Tests | Count |
|---:|---|---:|
| 6 | $1,K_2,K_2^2,K_2^3,K_2T_4,K_4,L_3M_3,T_4$ | 13 |
| 4 | $1,K_2,K_2^2,T_4$ | 4 |
| 2 | $1,K_2$ | 2 |

Within each moment type with two matchings, take the maximal internal pairing first. For the three bilinears take three separate loops, one loop with two crossed edges, then a triangle. At grade four take only the separate loops on the two bilinears. No completeness assumption on these nineteen lower probes is needed.

## The positive determinant

The resulting $37$ by $37$ matrix has the tests on its rows. Up to its positive constant denominator, its determinant is
$$
\begin{aligned}
 &d^9(d-2)^3(d-1)^2(d+1)^3(d+2)^{14}
 (d+3)^4(d+4)^3(d+5)^2(d+7)(d+11)(d+14)\\
 &\quad {}\cdot(d^2+3d-1)^2(d^2+7d+9)^4\\
 &\quad {}\cdot(2d^6+74d^5+1059d^4+7342d^3+25540d^2+42150d+26325).
\end{aligned}
$$
At $d=3$ its value is
$$
 \frac{1337111119097}{793474492545752566934742843789450569318400000}.
$$
The cumulative ranks through the successive tests are $18,31,35,37$.

Here is the finite polynomial verification. At $h$ cuts and total centered weight $e'$ an entry in the three lower blocks has degree at most $h+e'$ in $d$. Each factor of $N$ comes from an empty ordinary trace and costs a cut. Each nonconstant factor of the mixed resolvent costs a cut or a unit of positive weight. Its multiplicity supplies at most one degree in $d$ per factor, including the factors differentiated in a scalar path variation. The explicit affine multipliers use a grade with one fewer cut. The maximum entry degree is therefore eight. The [replay](tenth.py) takes the differences of each entry at $d=3,\ldots,14$. The actual row degrees sum to $111$. Exact determinants at $112$ consecutive values prove the displayed factorization including its constant. Each factor is positive for $d\ge3$.

Thus the eighteen leading tests have a nineteen-dimensional kernel on these inputs. The nineteen lower tests are injective on it. Together with the eighty grade-eight directions this gives $80+19=99$ independent positive outputs. The upper bound is attained. No combination of earlier relations can have zero positive value and a nonzero pure value.

## The tenth map

Take the [twenty-seven divided rows for $c=13$](SEVENTH.md#three-other-eliminations) through grade ten and the first column of the inverse coefficient matrix. The weighted [sorting primitive](SEVENTH.md#the-determinant-and-the-chain) gives
$$
 d_{10}[V]=-\tfrac14[S^p]\ne0 .
$$
At $d=3$ this is the $SO(33)$ level-108 map $(10,10,10;8,8)_{45}\to(0,0,0;18,18)_{36}$. The labels are the three flavour counts, two dotted orders and length.

After [one plane transfer](PLANES.md#the-surviving-coefficient), use the leading source in $SO(35)$, again denoted by $V$. With $D=\operatorname{Tr}_{35}(\Phi f+x_{13}x_{12})$ the level-192 map satisfies
$$
 \begin{aligned}
 (32,20,20;8,8)_{67}&\xrightarrow{d_{10}}(22,10,10;18,18)_{58},\\
 [t_c^{12}f_c^{10}]\,d_{10}[D^{10}V]&=256[S^{18}]\ne0 .
 \end{aligned}
$$
Here $t_c,f_c$ are the free scalar and field-strength coordinates. Since $35-2(18-10)=19$, [the mixed input](SHORTER.md) gives $Q_0Q_{10}(D^{10}V)\ne0$ independently of earlier corrections.
