# The seventh differential occurs before the proposed eighth

[Question](EVEN.md) · [Resolvent calculation](PAIRED.md) · [Replay](seventh.py)

Let $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ in the [relative terminal complex](../so_d4_20261220/PROOF.md#terminal-complex) with its formal hypotheses. For $d\ge3$ and
$$
 N=24+d,\qquad p=12+d,\qquad N-p-2=10,\qquad 2p-N=d,
$$
the first incoming order of $[S^p]$ is **seven**. At $d=1,2$ it is [nine](../orthogonal_descent_20261219/NINTH.md). At $d=4$ the pencil with only linear marked paths gives a successful eighth-order elimination, but the target has already disappeared.

## Full residue

Use the [two extra derivatives per plane](PLANES.md) in dimension $N+2k$ and put $c=N-p-2$. Write $j$ for the grade, $w$ for the number of linear marked paths and $t=0,1$ for the choice between the basic coefficient and the sum of the two coefficients in [the cubic calculation](PAIRED.md). Here $t$ is an index. Extract the original mixed marker to power $m$, with
$$
 m=p-j-3-w-t,\qquad \delta=2j-c-w-3t .
$$
Use $m,\delta\ge0$ and $w+3t\le j$. Keep the $\rho^w$ coefficient, the six original markers in their stated order and the indicated extra coefficients for $t=1$. Call the result after $\det(\partial_X)^j\partial_{1E}^k\partial_{1F}^k$ at zero $W_{j,w,t}^{(k)}$. Both choices at $t=1$ have open degree
$$
 3j+2k+6+m-2t=N+2k+1+\delta .
$$
Thus every row vanishes at finite colour. Divide by $D_{j,k}=j!(j+1)!(j+2k+2)!/(2k+2)!$ and multiply by $w!m!/2^m$.

Under the change of variable in the [paired residue](PLANES.md#the-same-elimination-in-every-larger-dimension), a new path coefficient inserts $T(v)=u^4a$ times the right side of [equation (1)](PAIRED.md). This restores exactly the power of $u$ and the factor of $a$ lost by decreasing $\delta$ by three and $m$ by one. Hence the full ordered value of a divided row is
$$
 \sum_{\substack{s\le j,\ s\ \mathrm{even},\ 0\le h\le1\\
          i\ge0,\ 2i+6h\le s\\\mathrm{residue\ columns}}}
 \hbar^{j-s} C_{s,i,h}^{(k)}\,M_{(s,i,h),(j,w,t)} ,
$$
where $C_{s,i,h}^{(k)}$ is the column of [the plane construction](PLANES.md) with $b^i$ replaced by $b^i C^h$. In particular $C_{0,0,0}^{(0)}=S^p/4$. The matrix entry is
$$
\begin{aligned}
 &[x^{j-s} b^i C^h]\,
 (1+2x)^\delta(1+x)^m(b-x-2x^2/3)^w\\
 &\hspace{12mm}\cdot
 \left(C-9b^2-4x^2+14x^2 b-10x^4/3+14xb-25x^3/3\right)^t .
\end{aligned} \tag{1}
$$
The columns retain any internal quantum terms. The count of $H$ slots forces the indicated cutoff even with all extra derivatives present. At most one $C$ occurs. The six-marker factor in the column cancels the denominator of $T$. For the minors below there are enough powers of $a$ in every column since $p-s-3\ge i+2h$.

## The determinant and the chain

For $c=10$ take $j=5,6,7$ with the following $(w,t)$ in order,
$$
 (0,0)\qquad
 (0,0),(1,0),(2,0)\qquad
 (0,0),(1,0),(2,0),(3,0),(4,0),(0,1),(1,1).
$$
Order the eleven columns $(s,i,h)$ lexicographically. In (1) the columns label the output coordinates. The determinant is
$$
 \frac{d^4(d-2)^2(d-1)(d+1)^2(d+2)^3(d+3)(d+4)^2
       (d+11)(d^2+7d+1)}{212625}.
$$
For a finite verification each entry has degree at most $(j-w-2t)-(s-i-2h)$ in $d$ by inspecting the powers of $x$. This bounds the determinant degree by twenty. The [exact replay](seventh.py) evaluates both sides at all integers from 3 to 23.

Let the row weights be the first column of $M^{-1}$. At $SO(27)$ they are
$$
 \left(-\frac{2101}{248},\frac{102815}{1736},\frac{16064}{31},
 \frac{1219107}{868},-\frac{3695}{248},-\frac{3765}{28},
 -\frac{65511}{217},\frac{181473}{868},-\frac{755259}{1736},
 \frac{13805}{868},\frac{41415}{434}\right).
$$
Multiply the divided rows by their weights and $\hbar^{7-j}$. Subtract $\hbar^7 C_{0,0,0}^{(k)}$ and take the [native symmetric sorting primitive](../so_d4_20261220/PROOF.md#corrections-and-the-page-quotient) at each successive coefficient, subtracting its entire $Q_0+\hbar Q_1$ variation before the next step. Equation (1) gives zero ordered remainder at every step. At finite colour all the $W$ terms vanish. At $k=0$ the resulting map on the leading primitive $V$ is
$$
 d_7[V]=-\tfrac14[S^p].
$$
For the $SO(28)$ test one may instead divide all the weights **after** multiplying by $w!m!/2^m$ by the coefficient of $(7,4,0)$ at that stage. This divisor is $-8608/5$. The resulting coefficient on $[S^{16}]$ is $5/34432$.

## Earlier images and the direct term

Apply the [full finite-identity reduction](../orthogonal_descent_20261219/RELATIONS.md) to a putative earlier hit. The largest defect is $2j-10$, so no grade below five occurs. At grade six the defect bounds $1,1,3$ are saturated by the ordered symbols. These are precisely the first three entries of the [even-grade character test](../power_rule_20261220/MARKED.md#exclusion-of-every-earlier-image), with $p-9=d+3$ mixed slots available before higher insertions. The rotated complements have first row at most four and at most two mixed pairs are needed. Thus the five dimensions persist for every $d\ge3$. A zero leading term at grade six pushes the entire relation to grade five. This keeps its first quantum remainder in the lower space.

Grade five has just the elementary direction. Its first value in grade four is $(d+4)C_{4,0,0}^{(0)}$ since $[x](1+x)^{p-8}=d+4$. The classical part of that column is nonzero by the [Gaussian determinant test](SIXTH.md#all-earlier-images). No earlier relation combination with nonzero pure value remains. This excludes homogeneous corrections, proves the first order and gives both nonzero endpoints by nilpotence.

At $d=3$ the undressed map is in $SO(27)$ at level 90. Take $k=1$ and use the leading primitive of the transferred chain in $SO(29)$, again denoted by $V$. The marked product with $D^7$ uses $D=\operatorname{Tr}(\Phi f+x_{13}x_{12})$. The [free-plane projection](PLANES.md#the-surviving-coefficient), with scalar and field-strength coordinates $t_c,f_c$, gives at level 150
$$
 \begin{aligned}
 (23,14,14;8,8)_{52}&\xrightarrow{d_7}(16,7,7;15,15)_{46},\\
 [t_c^9 f_c^7]\,d_7[D^7 V]&=32[S^{15}]\ne0.
 \end{aligned}
$$
Since $29-2(15-7)=13$, the [mixed-input argument](SHORTER.md) applies. Thus $Q_0Q_7(D^7 V)\ne0$ and every choice of earlier corrections needs the direct $Q_7$ for closure.

## Three other eliminations

For each line take every row in (1) permitted at $d=3$ through the indicated grade, with just the omission in the last line. Retain these choices at every larger $d$. Order them by $(j,t,w)$. Take every permitted output coordinate in lexicographic order through the same grade.

| $c$ | Grade | Omission | Size | Determinant at $d=3$ | Degree bound |
|---:|---:|---|---:|---:|---:|
| 8 | 6 | none | 11 | 240 | 9 |
| 13 | 10 | none | 27 | $-63922176$ | 36 |
| 15 | 11 | $(j,w,t)=(11,4,1)$ | 27 | $642292205486080$ | 63 |

At $c=8$ the determinant is $d^2(d-2)(d+1)(d+2)^2(d+9)/45$. This gives a second independent choice of sixth-order rows with [the same full earlier exclusion](SIXTH.md#all-earlier-images). At $c=13$ the determinant at $d=4$ is $-303613083648$. Starting at $d=5$ for this case, and $d=3$ for the others, all forward differences up to the degree bound are nonnegative and the initial values are positive. This proves nonsingularity by the binomial expansion. The [integer and rational checks](seventh.py) compute all the necessary values. For $c=13,15$ this yields upper bounds **ten and eleven**. The earlier-image calculations for [$c=13$](TENTH.md) and [$c=15$](ELEVENTH.md) prove both bounds sharp.

## Check with the original words

At $c=8$ the top rows with nonzero weights use just $\rho^3,\rho^4$ and $\rho(\delta+\alpha\beta)$, where the last expression denotes a sum of two coefficient extractions. In the full [cut calculation](CUTS.md), a fourth direction collapses two neighboring $H$ labels to one. Count both orders of disjoint collapses for its repeated derivative. The first three directions are constant shifts, including shifts inside the quadratic. The test of the resulting four-direction determinant divides by the factorial of the number of odd outer products, as for the three directions. The [literal two-dimensional matrix replay](seventh.py) checks the collapse counts through length eight.

For the top grade at zero cuts the two terms of $D_{22}-l_3$ at four axial slots cancel directly by commuting the scalar letters. The remaining leading ratio is $-9b^2$ at four slots, also obtained by the two $H$ cross derivatives of the quadratic. The weights cancel the degree-six term against $\rho^3$. For remaining grades four and two, if one log gets all two or four cuts, at least two $H$ letters are still required elsewhere. Indeed either the uncut $\rho$ factor needs two or the uncut combined variation needs four. At grade zero no factor can receive all six cuts. This gives the cutoffs in [the word program](cutseries.py). At $d=3,4,7$ the two word sections give zero at grades four and two and $-1/4$ at zero before restoring the common marker minus. These direct tests use no paired change of variable.
