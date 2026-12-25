# A first thirteenth differential

[Direct actions](README.md) · [Exact calculation](thirteenth.py) · [Earlier identities](../orthogonal_descent_20261219/RELATIONS.md)

In the [relative ordered complex](../so_d4_20261220/PROOF.md#terminal-complex) let $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ in the defining trace. For every integer $d\ge3$ take
$$
 N=38+d,\qquad p=19+d,\qquad N-p-2=17,\qquad 2p-N=d.
$$
The first incoming differential of $[S^p]$ has order **thirteen**. The smallest member of the family is the level-132 map in $SO(41)$
$$
 (13,13,13;9,9)_{56}\xrightarrow{\ d_{13}\ }(0,0,0;22,22)_{44},
 \qquad d_{13}[V]=-\tfrac14[S^{22}] .
$$
The entries are the three flavour counts, two dotted orders and length.

## The complete earlier space

Apply the [six-shift reduction and filtration by open paths](../orthogonal_descent_20261219/RELATIONS.md). A classical derivative of a one-second-jet identity is replaced by its negative first variation at the next lower grade. Keep every lower grade. The defect $e$ of a grade-$j$ identity satisfies $0\le e\le2j-17$. In particular the upper bounds before grade nine are zero.

| Grade | Upper dimensions in increasing defect | Total | Independent values before cuts |
|---:|---|---:|---:|
| 9 | $1,1$ | 2 | 0 |
| 10 | $1,1,3,8$ | 13 | 13 |
| 11 | $1,1,3,8,20,52$ | 85 | 0 |
| 12 | $1,1,3,8,20,52,143,387$ | 615 | 610 |

Here the number of mixed pairs before higher insertions is $p-j-3\ge7$. Every type through defect seven is allowed. For the [ordered lower count](../orthogonal_descent_20261219/RELATIONS.md#independent-ordered-lower-bound-at-even-grades), the skew characters give the same dimensions through defect six at grade twelve, followed by $382$. The replay checks mixed counts seven and eight. With at least one row left in the quadratic tail the rotated upper complement and the lower rectangle of width two are disjoint. Extending that tail makes no further change.

At defect seven there are $389$ contractions. For the [corank-one slice](ELEVEN_MORE.md#full-bound-through-grade-ten) with scalar scale $h$, cubic coefficient $f$, odd shifts $\eta,\xi$ and mixed coefficient $t$, use the scalar quartic $s_4$, mixed quadratic $k_2$ and translated coefficient $t'$ there. In
$$
 s_4^3 k_2 (t')^{m-1},\qquad s_4^2 k_2^3 (t')^{m-3},\qquad m=p-15=d+4 ,
$$
extract $\eta\xi t^{m-1}$ at $h^{-16}$ and $fh^{-15}$. Both contractions have a nonzero all-axial specialization. The two rows and determinant are
$$
 \begin{pmatrix}
 -4m-8&16m+96\\
 12m+30&-32m-264
 \end{pmatrix},
 \qquad -64(m^2+5m+12).
$$
Both poles exceed the allowed order fourteen. This proves the subtraction of two.

The first values of grade eleven give $85$ independent directions at grade ten. For the [null substitutions and spectators](SHEARS.md#common-columns) with $b'$ pairs in higher components the multiplier on the divided row is
$$
 2(5-e)+d+5-b'>0,\qquad b'\le e\le5 .
$$
The [angular pairing](ELEVENTH.md#the-earlier-image-test) retains all scalar slots since there are at most ten. Direct polarization gives ranks $1,1,3,8,20,52$. They are detected on the [centered ordinary matching tests](../orthogonal_descent_20261219/AXIAL.md#a-sufficient-test-for-the-grade-six-subtraction) through weight five. The passage to centered separate-plane variables does not lower weight. At this cutoff only one pair of nonbasic single-gaugino moments can occur, since each costs at least $3/2$.

## Five cancellations in grade twelve

Use the [shifted paths, strings and divided coefficients](MIXED_EIGHT.md#the-remaining-determinant) at their actual remaining mixed powers. In a string $w,s,d,ab,v,q$ denote the linear mixed path, scalar cubic, mixed cubic, two odd quadratics, scalar quintic and mixed quintic. The strings $ib,aj$ take one odd quartic and one odd quadratic in the two orientations, with the plus marker first. In particular $dd$ keeps its $1/2!$ while repeated $w,s$ use their derivative factors. Use these grade-twelve combinations in order.
$$
\begin{aligned}
 &w^7,\\
 &57w^6+5w^4ab+w^5s,\\
 &9w^6+w^4ab+w^4d,\\
 &-\tfrac{32}{9}w^3ab+\tfrac83w^4s-\tfrac{128}{9}w^3d
    +\tfrac19w^3ss-\tfrac23w^2sd-\tfrac19w^3v+\tfrac43wdd+w^2q,\\
 &\tfrac{68}{3}w^3ab-17w^4s+\tfrac{272}{3}w^3d-w^2sab
   -\tfrac13w^3ss+2wdab+w^2(ib+aj)+w^2sd+\tfrac13w^3v .
\end{aligned}
$$
All five have zero **entire** leading value. For the [separate-plane calculation](../orthogonal_descent_20261219/AXIAL.md#separating-the-two-directions-with-eight-scalar-slots), denote the shifted axial coordinate by $x$ and the changed coordinate by $f(x)$. Extract the two axial shifts from
$$
 (1+2\eta_H\xi_H)\exp[-Y(f(x)^2-x^2)] ,
$$
where $Y$ is the distinct-plane slot. For $2l$ axial scalar slots the angular multiplier is $(-1)^l6!/(6-l)!$ through $l=6$, zero above. An actual mixed power $m'$ contributes $4^{m'}/m'!$ before the factor $m'!/2^{m'}$. Dividing out $2^d$ leaves a constant since $m'=d+4-b'$. The [replay](thirteenth.py) collects all thirteen remaining labels for the seventeen strings and finds rank twelve. Its product with the five displayed columns is zero. Vanishing on these axial coefficients implies vanishing of the complete symbols by centering and the determinant character.

## Twenty more independent outputs

Multiply the grade-$j$ inputs by $\hbar^{12-j}$. Use the following list before the five grade-twelve combinations. The empty string stands for $1$.

| Grade | Inputs in order |
|---:|---|
| 9 | $1,w$ |
| 10 | $1,w,ww,s,www,ab,ws,d$ |
| 11 | The same eight, followed by $wwww,wab,wws,ss,wd,v$ |
| 11 | Continue with $wwwww,wwab,wwws,sab,wss,wwd,sd,wv,q,ib+aj$ |

After the five grade-twelve combinations, append five spectator combinations. With the [shifted spectators](TENTH.md#thirty-seven-inputs) $z=S$, $g=\operatorname{Tr}(X_H^2)$ and $o=\operatorname{Tr}(X_H L)\operatorname{Tr}(X_H M)$, use in order
$$
 (T)_{11}-(d+15-2e-b')(T)_{10}
 +\begin{cases}2(zw)_{10},&T=zww,\\0,&\text{otherwise},\end{cases}
 \qquad
 \begin{array}{c|cc}
 T&e&b'\\\hline
 zz&2&2\\ zzz&3&3\\ o&3&1\\ zg&3&1\\ zww&3&3
 \end{array}
$$
The term $2(zw)_{10}$ cancels the two first-order contributions from differentiating the factors $b-x-2x^2/3$ in the [linear residue](PLANES.md#the-same-elimination-in-every-larger-dimension). The whole grade-ten value of each spectator combination vanishes.

This gives $2+8+24+5+5=44$ inputs. Apply the [two-prefix recursion](PREFIX.md) and retain the orthogonal reversal. Match every centered ordinary moment with $n$ scalar and $g$ gaugino slots through the stated total weight $n+g/2-2$. Suppress the fixed power of $S$ and use the elementary scalar quadratic as unit form. The same [log cutoff](ELEVEN_MORE.md#ordered-checks-and-rank) applies. At weight five include both assignments of the two odd labels to scalar degrees three and five. The degree of one scalar moment is at most six.

| Remaining grade | Cuts at most | Weight at most | Tests | Cumulative rank at $d=3$ |
|---:|---:|---:|---:|---:|
| 10 | 2 | 5 | 205 | 24 |
| 8 | 4 | 4 | 50 | 41 |
| 6 | 6 | 2 | 5 | 44 |

Each entry has degree at most cut order plus weight by [empty traces and the mixed multiplicity](TENTH.md#the-positive-determinant). In the spectator combinations the affine multiplier uses one fewer cut. Differences at $d=3,\ldots,13$ give actual row degrees at most $6,7,7$ in the three blocks. The first $44$ independent tests at $3$ in the replay have total degree bound $189$. The largest $25$ row degrees on the first $205$ probes sum to $150$. Exact ranks at $151$ consecutive values imply rank at most $24$ on those probes for every $d$.

The determinant of the chosen minor is a positive rational constant times
$$
\begin{aligned}
 &d^2(d+2)^6(d+4)^{12}(d+5)(d+6)(d+7)^3(d+9)^5(d+10)^2(d+11)(d+12)^2\\
 &\quad{}\cdot(d^2+7d+9)^3(d^2+11d+27)^6(5d^2+115d+632)\\
 &\quad{}\cdot(d^4+26d^3+236d^2+871d+1125)
             (d^4+34d^3+416d^2+2159d+4035)\\
 &\quad{}\cdot(6d^6+265d^5+4667d^4+42152d^3+207049d^2+526899d+544842).
\end{aligned}
$$
The replay prints the constant and verifies the identity at $190$ consecutive integers. The numerator of the reduced determinant at $3$ is $1036627358626059759627679$.

Thus the kernel of the grade-ten tests on these inputs has at least $44-24=20$ independent outputs in positive grades. All have zero grade twelve and are independent of the $85$ detected at grade ten. This gives
$$
 610+85+(44-24)=715=615+85+13+2 .
$$
The entire earlier bound is saturated on positive outputs. No earlier combination with zero positive output can have a nonzero pure value.

## The thirteenth map

Take all rows in [equation (1)](SEVENTH.md#full-residue) at $c=17,d=3$ through grade thirteen, omitting only $(j,w,t)=(13,w,1)$ for $w=2,3,4,5$. Keep this list at all larger $d$. Order by $j,t,w$. The $38$ output coordinates $(s,i,h)$ are all permitted ones in lexicographic order. With inputs down the columns the determinant at $d=3$ is
$$
 -3859495403928107876352000 .
$$
The entry bound $(j-w-2t)-(s-i-2h)$ gives total degree at most $95$. Reconstruct each entry from its differences through degree thirteen. The determinant differences through degree $95$ give actual degree $85$. Its sign on integer arguments changes at $5,7,158$. The replay checks nonvanishing from $3$ through $157$ and a positive value with nonnegative forward differences at $158$.

Use the first inverse column, multiplied by $\hbar^{13-j}$ on the divided row of grade $j$, and the [native sorting primitive](SEVENTH.md#the-determinant-and-the-chain). The remaining pure column is $S^p/4$. Finite specialization therefore gives $d_{13}[V]=-[S^p]/4$. The undressed chain has only one second jet in each primitive.

For $d=3$ add [one free plane](PLANES.md#the-surviving-coefficient) and multiply by thirteen copies of the closed quadratic translate $D=\operatorname{Tr}(\Phi f+x_{13}x_{12})$. Denote the transferred leading primitive again by $V$. In $SO(43)$ at level $240$ the free scalar and field-strength coefficient is
$$
\begin{aligned}
 (41,26,26;9,9)_{84}&\xrightarrow{\ d_{13}\ }(28,13,13;22,22)_{72},\\
 [t_c^{15} f_c^{13}]\,d_{13}[D^{13}V]&=2048[S^{22}]\ne0 .
\end{aligned}
$$
The count $43-2(22-13)=25$ gives $Q_0Q_{13}(D^{13}V)\ne0$ by the [mixed-input calculation](SHORTER.md). Hence omission of the direct action breaks closure for every earlier correction of this leading polynomial.
