# The eleventh differential at a second value of the deficit

[Examples](README.md) · [Ordered equations](../orthogonal_descent_20261219/RELATIONS.md) · [Replay](eleven_more.py)

In the relative ordered $SO(N)$ problem let $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ and take
$$
 N=32+d,\qquad p=16+d,\qquad d\ge3 .
$$
Thus $N-p-2=14$, $2p-N=d$. The first incoming differential of $[S^p]$ has order **eleven**.

## Full bound through grade ten

Use the [six-shift reduction](../orthogonal_descent_20261219/RELATIONS.md#which-taylor-components-are-needed) with all lower identities retained. This replaces each classical derivative of a one-second-jet identity by its negative first variation one grade below. No choice of homogeneous correction is fixed in the exclusion. The maximal defect of a grade-$j$ identity is $2j-14$.

| Grade | Upper dimensions by defect | Total | Independent leading values |
|---:|---|---:|---:|
| 7 | $1$ | 1 | 0 |
| 8 | $1,1,3$ | 5 | 5 |
| 9 | $1,1,3,8,20$ | 33 | 0 |
| 10 | $1,1,3,8,20,52,141$ | 226 | 222 |

Here leading means before any cuts. The ordinary mixed count $m=p-j-3$ is at least six. At most six pairs enter higher components. The [character lower bound](../orthogonal_descent_20261219/cartan_rank.py) at defect six is $137$, giving $85+137=222$. Check $m=6,7$. Once the unused quadratic tail is positive, the rotated complement and the lower two-column rectangle in the skew character are disjoint, so adding further tail rows changes no multiplicities.

At defect six there are $143$ contractions. Use the [corank-one slice](EIGHTH.md#the-possible-excess-at-c11) with scalar scale $h$, cubic parameter $f$ and two odd translations $\eta,\xi$. For the axial scalar quartic $s_4$, mixed quadratic $k_2$ and shifted mixed count variable $t'$ use
$$
 s_4=-h^{-4}+fh^{-3},\qquad
 k_2=-2t h^{-2}+(12h^{-4}-6fh^{-3})\eta\xi,\qquad
 t'=t-2h^{-2}\eta\xi .
$$
In $s_4^3(t')^m$ and $s_4^2 k_2^2(t')^{m-2}$ take the coefficients of $\eta\xi t^{m-1}$ at $h^{-14},fh^{-13}$. The two types admit contractions nonzero on a single axis. Their matrix and determinant are
$$
 \begin{pmatrix}2m&-8m-32\\-6m&16m+88\end{pmatrix},
 \qquad -16m(m+1).
$$
Both poles exceed the allowed degree $12$. Hence the upper bound is $143-2=141$.

On the lower grades it remains to find $1+5+33+(226-222)=43$ independent positive values with zero grade-ten symbol. In grade eight the [first values of grade nine](../orthogonal_descent_20261219/NINTH.md#root-calculation-for-these-substitutions) already give $33$. For defect $e$ and $b'$ pairs in higher components the multiplier in the root calculation is
$$
 (4-e+(d+4-b')/2)(d+5-b')>0,\qquad b'\le e\le4 .
$$
For the [angular tests](ELEVENTH.md#the-earlier-image-test) at grade eight all the scalar tensors have at most eight slots. Their ranks add to $1,1,3,8,20$ in increasing defect. Thus the $33$ values are independent even on the centered ordinary matching tests through weight four. Indeed the [passage to separate planes](../orthogonal_descent_20261219/AXIAL.md#a-sufficient-test-for-the-grade-six-subtraction) cannot lower this weight.

## Twenty-four combinations

Use the [marker strings and divided coefficients](TENTH.md#thirty-seven-inputs) at their actual mixed power. Thus $w,s,d,ab,v,q$ denote in order the linear mixed path, scalar cubic, mixed cubic, pair of odd quadratics, scalar quintic and mixed quintic. The letter $d$ inside a string is a marker. The empty string is $1$. For the repeated mixed cubic $dd$ retain its coefficient including $1/2!$. Use $\hbar^{10-j}$ on grade $j$.

| Grade | First nineteen inputs |
|---:|---|
| 7 | $1$ |
| 8 | $1,w,ww,s$ |
| 9 | $1,w,ww,s,www,ab,ws,d,wwww,wab,wws,ss,wd,v$ |

Use these four grade-ten combinations in order.

$$
\begin{aligned}
 & w^6,\\
 &48 w^5+4w^3ab+w^4s,\\
 &9w^5+w^3ab+w^3d,\\
 &-\tfrac{16}3w^2ab+4w^3s-\tfrac{52}3w^2d
   +\tfrac16 w^2ss-\tfrac23 wsd-\tfrac16 w^2v+\tfrac23 dd+wq .
\end{aligned}
$$

All four have zero **entire** grade-ten symbol. To verify this, on the [separate-plane slice](../orthogonal_descent_20261219/AXIAL.md#separating-the-two-directions-with-eight-scalar-slots) use the deformed axial entry $f(x)$, where $x$ includes the two axial shifts. Multiply $\exp[-Y(f(x)^2-x^2)]$ by $1+2\eta_H\xi_H$ and take the two shifts with the displayed markers. The grade-ten angular factor for $2l$ axial slots is $(-1)^l5!/(5-l)!$ up to $l=5$ and zero above. For actual remaining mixed power $m'$ the factor $4^{m'}/m'!$ combines with $m'!/2^{m'}$. Removing $2^d$ leaves a constant since $m'=d+3-b'$. The [separate-plane replay](eleven_more.py) checks zero for every remaining monomial, including the quintic contributions.

Lastly take $(zz)_9-(d+6)(zz)_8$ with $z=S$. Its grade-eight output vanishes by the [spectator residue](../orthogonal_descent_20261219/LOWER.md#reduction-to-three-even-columns-of-trace-polynomials), since $[x](1+2x)^2(1+x)^{d+2}=d+6$.

## Ordered checks and rank

Evaluate the [two-prefix recursion](PREFIX.md) with the defining empty trace $N$. The mixed cubic insertion is the scalar cubic derivative of the mixed log. In $wsd$ the scalar cubic derivative acts also on the linear mixed factor. In $dd$ multiply by the square of the mixed cubic insertion divided by two. For each grade below, use every matching of the centered ordinary species through the stated weight $n+g/2-2$, with $n$ scalar arguments and $g$ gauginos. Suppress $S$ and use the elementary quadratic as the unit form.

| Grade | Cuts at most | Weight at most | Tests including equivalent pairings | Cumulative rank at $d=3$ |
|---:|---:|---:|---:|---:|
| 8 | 2 | 4 | 50 | 14 |
| 6 | 4 | 3 | 15 | 22 |
| 4 | 6 | 1 | 2 | 24 |

Here is the cutoff for the log inputs. At $h$ cuts the split log has at most $h+1$ symmetric moments. A moment of positive even degree $n$ has weight $n-1$ in a mixed trace. An ordinary derivative lowers that by one. An odd degree $n$ uses a single-gaugino derivative with weight $n-3/2$. Two such moments cost at least three, so no two pairs occur. This gives scalar degrees at most six at the listed weights. The shifts have order at most two, one or zero according to the remaining odd directions. An ordinary log is balanced in the two transverse counts. An unbalanced log needs compensation of at least one additional weight elsewhere. These tests give the finite list in the replay. They retain the orthogonal reversal in every unshifted ordinary log.

Take the first $24$ independent tests at $d=3$ in the [replay order](eleven_more.py). Their determinant is a fixed negative rational number times
$$
\begin{aligned}
 &d^2(d+2)^6(d+3)(d+4)^4(d+5)(d+6)(d+7)(d+9)^2\\
 &\qquad\cdot(d^2+7d+9)^2(d^2+11d+27)
  (d^4+26d^3+236d^2+871d+1125).
\end{aligned}
$$
The denominator of the constant is printed by the replay. To verify this identity each entry has degree at most the cut order plus the weight, by the [empty traces and mixed multiplicities](TENTH.md#the-positive-determinant). The explicit $d+6$ uses one fewer cut. The bounds are $6,7,7$. Entrywise differences from $d=3$ through $12$ give actual row degrees summing to $87$ on this minor, and at most five per row on the first fifty tests. At $88$ consecutive integers the determinant has the stated value and the first fifty tests have rank fourteen. Every minor of size fifteen on those tests has degree at most $75$. This proves rank at most fourteen there and rank twenty-four overall for every $d\ge3$.

Consequently the kernel of the first fifty tests on the twenty-four combinations contributes at least ten independent positive outputs. These are independent of the $33$ grade-nine directions because the first fifty tests are injective on those directions. This argument does not require those tests to detect every conceivable grade-eight tensor. The bound is saturated by $222+33+10=265$. Every earlier relation combination with vanishing positive output therefore has zero pure value.

## The map

Take the [linear marked rows](PLANES.md#the-same-elimination-in-every-larger-dimension) in lexicographic order $7\le j\le11$, $0\le w\le\min(2j-14,16-j)$, omitting $(11,0)$. Take all columns $(s,i)$ with even $0\le s\le10$ and $0\le i\le s/2$. With input vectors down the columns of the resulting square matrix the determinants at $d=3,4$ are
$$
 -175905838080,\qquad 1217840357048320 .
$$
The degree bound is $47$ by the [marked count](../power_rule_20261220/MARKED.md#full-columns-and-the-native-primitive), and every forward difference at $4$ through that bound is nonnegative. The first column of the inverse and the [sorting primitive](PLANES.md#the-same-elimination-in-every-larger-dimension) give $d_{11}[V]=-[S^p]/4$.

At $d=3$ the retained group is $SO(35)$ at level 114. After one plane transfer and multiplication by eleven copies of the quadratic translate $D$, the map in $SO(37)$ at level 206 has
$$
\begin{aligned}
 (35,22,22;8,8)_{72}&\xrightarrow{d_{11}}(24,11,11;19,19)_{62},\\
 [t_c^{13} f_c^{11}]d_{11}[D^{11}V]&=512[S^{19}]\ne0 .
\end{aligned}
$$
The two coordinates on the free plane are its scalar $t_c$ and field strength $f_c$. The [mixed-input test](SHORTER.md) applies with $37-2(19-11)=21$. Thus $Q_0Q_{11}(D^{11}V)\ne0$ independently of the earlier corrections.
