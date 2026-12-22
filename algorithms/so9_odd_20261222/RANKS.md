# The three orthogonal first images at length fourteen

[Compact comparison](README.md) · [Endpoint complex](../so11_window_20261220/RESOLUTION.md) · [Lower degrees](../so9_window_20261221/RANKS.md) · [Exact first lines](../so9_sp4_window_20261221/FIRST.md) · [Reproduction](receipt.txt)

Write $I$ for the ideal of identities at nine colours and $C$ for the stable trace complex. Use the [same relative theory and first-page derivation](../so9_sp4_33_20261221/FIRST.md). The stable image in $H^Y(C/I)$ consists of the specializations of classes in $H^Y(C)$. In transposed Taylor degree $d$, a slot on a positive closed hook contributes to its excess $q$ if it is in addition to its $k$ letters. Add these excesses over all such hooks. In the dual identity complex $p$ counts odd ends, so $Y=d-p-q$. A drop in $q$ belongs to the calculation of classical cohomology.

## The orthogonal source bound

For $GFD=(7,6,4)$ take ten marked edges. The endpoint dominance bound is $Y-10\le7<10$. Both the character calculation and the auxiliary spin count give the first numeric column below. [group.hpp](group.hpp) subdivides the paths at each change of slot width or of scalar-circle status. It retains the intermediate Taylor shapes at those changes. The endpoint shifts change neither the widths nor those intermediate shapes. Each nonzero shift submatrix is checked for coincident labels. The cut is allowed to join **different** labels. At 251 take the four shift kernels with the scalar projector. At 239 quotient by the scalar shift on the traceless kernel first. [rank.cpp](rank.cpp) removes the preceding pivot rows before reducing the next matrix.

| $p$ | Open and scalar dimension | Preserving rank out | Remaining |
|---:|---:|---:|---:|
| 0 | 1822 | 1822 | 0 |
| 1 | 11137 | 9268 | 47 |
| 2 | 24444 | 15176 | 0 |
| 3 | 27771 | 12576 | 19 |
| 4 | 17963 | 5387 | 0 |
| 5 | 6460 | 1073 | 0 |
| 6 | 1147 | 74 | 0 |
| 7 | 74 | 0 | 0 |

Use unit pivots over the rationals localized at either prime. Each remaining entry bounds a free module before any residual differential. Tensor the surviving modules with the positive closed factors, using the [verified lower-degree data](../so9_window_20261221/data/so9.json.gz).

| $Y$ | $(p,q)$ and multiplicity before the first drop | Upper bound after the displayed pivots |
|---:|---|---:|
| 16 | $(1,0):47,\ (0,1):55$ | 102 |
| 15 | $(1,1):3,\ (0,2):4$ | 3 |
| 14 | $(3,0):19,\ (2,1):50,\ (1,2):30,\ (0,3):5$ | 100 |
| 13 | $(3,1):1,\ (2,2):1$ | 2 |
| 12 | $(3,2):1$ | 1 |

[drop.cpp](drop.cpp) uses $EDC,FCC,GDC$ with one positive hook in the first three columns at length fifteen. Projection to the first three of the nineteen open rows gives
$$
\begin{aligned}
\det\begin{pmatrix}44&54&42\\87&54&89\\-19&-102&9\end{pmatrix}
&=-42\,396\equiv23\pmod{251},\\
\det\begin{pmatrix}28&-54&108\\56&-91&-13\\65&-36&55\end{pmatrix}
&=479\,798\equiv125\pmod{239}.
\end{aligned}
$$
For the fourth pivot take $ECC$ with two copies of $BA=(2,1)$. The factors are odd. [exchange.hpp](exchange.hpp) exchanges the two packets by adjacent Young transpositions, checks the inverse and projects onto their exterior square. The five channels have alternating rank three. The row through $EED$ is nonzero, starting with $95$ and $-29$ in the two fields. The cut $ECC\cdot BA\to EED$ has an entry $101$ and $-47$, respectively. With the other $BA$ retained this gives a pivot in $(2,1)$ independent of the three pivots in $(3,0)$. Hence the upper bounds are
$$
4+3-3-1=3,\qquad 19+50+30+5-3-1=100 .
$$

## Restricting the even lengths

Use the [unit elimination and saturation argument](../so9_window_20261221/RANKS.md#saturation). Each open parent at degree sixteen used in [sector.py](sector.py) has at most one box below three rows. None belongs to the exceptional kernel or its translates. The lower-degree proof permits lifting these reduced classes to total cycles, including the reductions of cancelled inputs by their actual boundaries. The dual of restriction to $I$ is calculated by marking ten edges.

For $Y=16$ the 113 exterior-pair substitutions from $FEE,FFD,GED,GFC,HEC,FFCA$ reach $55+47=102$. For $Y=14$ the 205 substitutions from the first five reach all 50 one-hook coordinates before the spectator pivot. On their kernel remove the exact part by the section for the preserving cut. Subtract the hook transgression of the preimage. Appending the three open pivots gives rank 19 there. Thus the surviving ranks are $50-1=49$ and $19-3=16$. Both primes give these ranks.

At $Y=14$ the five coordinates of closed excess three have scalar bases of length ten or twelve. At closed excess two a single hook leaves a base of degree eleven or thirteen with $p=1$. Its dual can have total excess only one. Marking the prescribed hook would leave closed excess at most one. For two hooks the only possibility is $BA,BA$ on a degree-eleven base of length ten. [short.cpp](short.cpp) obtains all five base restrictions from a quartic hook $DA$ and a scalar dual.

| Base | $FE$ | $FDA$ | $FCB$ | $EDB$ | $DDC$ |
|---|---:|---:|---:|---:|---:|
| Scalar type | $DB$ | $DB$ | $BBB$ | $DB$ | $DB$ |
| Rank | 1 | 1 | 1 | 1 | 1 |

Leaving $DA$ and one $BA$ unmarked would allow at most $14-4-2=8$ marked edges. Thus the two unmarked hooks give precisely the required exterior square. This accounts for the remaining $30+5$ directions.

At $Y=12$ only $EEC$ with $BAA=(2,1,1)$ contributes. First take $EEC$ with $BA$ at degree sixteen. In the three possible parents $FFD,GED,GFC$ the one-hook term with $p=3$ has no drop to $p=5$. A first drop onto it would require two $BA$ hooks and a degree-ten open base with $p=1$. This base would have only nine letters for ten marked edges. Thus every such leading projection lifts by the earlier saturation. Apply the [dual Taylor lowering](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) to the closed factor. The contraction and reinsertion give $2(2+2)=8$. Terms acting on the base cannot leave a second hook since the base already has the minimum ten letters. A zero-hook correction contributes at most one positive excess.

The even residual modules are therefore spanned by actual cycles. For the odd lengths we next force both upper bounds by first images.

## Two translated quadratics

At $FECB_{14}$ the [known restriction](../so9_window_20261221/RANKS.md) has rank
$$
\dim H^{14}(I)=27+65+(40-3)=129 .
$$
Take the first line at $DBBB_{10}$ fixed by the [quadratic annihilator at $DDBB$](../so9_sp4_window_20261221/FIRST.md#locating-the-first-line-without-a-fit). Its two coordinates reduce to $(100,1)$ in each field. Only its line enters the test. Multiply this first image by two translated quadratics. The first differential is a derivation and each quadratic is closed. Every tested column is therefore a first image.

To evaluate the columns take scalar duals with two positive hooks $(k,1),(l,1)$ for $k,l$ in $2,4,6$. Include all branches selected in [products.cpp](products.cpp). For equal lengths use one minus exchange. For $k=l=2$ take the kernel of the open scalar restriction on the two-unmarked-hook part separately at each base. For larger total lengths there are too few letters to leave both hooks unmarked. In order of decreasing closed excess the calculation is
$$
\begin{aligned}
\text{remaining columns}&=257,\\
\text{one-hook rank}&=65, &257-65&=192,\\
\text{zero-hook rank with four drop columns}&=40,&40-3&=37.
\end{aligned}
$$
For each one-hook term in the kernel solve the exact part by the stored section. The code multiplies the preimage back and checks the equation modulo the scalar shift before subtracting its cut on the closed factor. Append the four drop columns, which have rank three. Appending the evaluations on the products of the first line with two $BA$ factors now raises the rank from 40 to 42. On the kernel the minors are
$$
\begin{aligned}
18(-56)-(-84)21&=756\equiv3\pmod{251},\\
(-104)58-87\cdot8&=-6728\equiv203\pmod{239}.
\end{aligned}
$$
Equivalently, include the known 27 pivots at excess two. The restriction rank is $27+65+37=129$ and the augmented rank is at least 131. The full restriction rank is independently fixed in characteristic zero. Thus the two product directions survive on the rational kernel. The intermediate kernel calculations serve to exhibit minors and require no inference from a modular zero.

## The marked coefficients and the transpose calculation

For clarity, use the scalar shift $U$, its contraction $\alpha$ and the cut $\delta$ of the [resolution](../so11_window_20261220/RESOLUTION.md#exact-resolution-by-opening-edges). For one corrected positive hook take the [unmarked transgression](../so11_window_20261220/OPERATIONS.md#one-exterior-pair) $f$. If $X_n$ is the open coefficient at $n$ marks, restriction satisfies
$$
U X_1=f,\qquad U X_n=\delta X_{n-1}\quad(2\le n\le k),\qquad \delta X_k=0 .
$$
These follow by expanding the marked restriction and correcting the nonsymmetric open words by the joining contraction, which graded-commutes with $U$. All traceless shifts annihilate the coefficients. The twenty tests of the staged `ident.cpp` check these equations and the transgression conditions at both primes.

To see why these equations suffice after reduction, let $D_n$ be the difference of two choices with the same unmarked term. On a traceless invariant with $m>0$ open paths, $U\alpha+\alpha U=2m$ and $U\delta+\delta U=0$. Thus $D_1=U B_2$ with $B_2=\alpha D_1/(2m)$. If $D_{n-1}=U B_n-\delta B_{n-1}$ then
$$
U(D_n+\delta B_n)=\delta D_{n-1}-\delta U B_n=0.
$$
Applying $\alpha/(2m)$ gives $D_n=U B_{n+1}-\delta B_n$. The difference is a boundary modulo $U$. The same calculation inside products follows by the graded Leibniz rule on the full series of marked coefficients. This proves that the tested arrays compute the reduction of the required restriction.

[backward.hpp](backward.hpp) records the nonzero transitions in the forward hook recursion. It starts from the desired dual rows and applies the transposed transitions in reverse order of path length. Each addition of a path becomes removal with the same scalar and Koszul sign. The separate [array comparison](time_paths.py) takes $DB$ through $DDBA$ to $FECB$ with $k=l=4$ and compares all four positive mark counts before summing.

The [timed replay](timing.txt) gives identical arrays at each of the four steps. The projected calculation takes 13.2764 CPU seconds in reverse order and 2,563.24 in forward order. For this channel the measured ratio exceeds 193, since $193\cdot13.2764=2562.3452<2563.24$. The comparison excludes the common preparation of the basis.

## Completing the first ranks

For the third image multiply $DBBB_{10}$ by the twice translated quartic of type $(4,1,1)$. The Littlewood–Richardson multiplicity at $FECB$ is one. Pair the first line nontrivially with a scalar dual at $DBBB$. This scalar has zero ten-mark restriction since $H^{10}(I)$ there vanishes. The product dual therefore has only a zero-hook restriction. Use the 37 directions on the preceding one-hook kernel to cancel this restriction. The paired-hook duals vanish on the single quartic. Their joint restriction and evaluation rank increases by one on adding this dual, to at least 132. The three products exhaust the bound from $H^{15}(I)$ at $GFD$.

At $EDBBB_{14}$ the [rational restriction](../so9_window_20261221/RESTRICTION.md) has rank thirteen on seventeen columns. The [one-hook calculation](../so9_sp4_33_20261221/FIRST.md#length-fourteen) applied to that same space has product rank one on the kernel. The sole class outside the stable image at $FECB_{14}$ therefore has a nonzero first differential.

At length twelve [arrows.py](arrows.py) starts with the [two Hessians and scalar products](../so9_sp4_window_20261221/FIRST.md#two-degree-eleven-sources-of-length-ten). Iterate the transposed exterior substitution through four steps. A retained path removes a vertical pair at the output and adds back the contracted box. Keeping paths leading to the two targets suffices for lower bounds. In each seminormal basis the ranks are
$$
GFD_{12}\xrightarrow{\,2\,}FECB_{12}\xrightarrow{\,7\,}EDBBB_{12}.
$$
The source bounds are two from $H^{13}(I)$ and $866-859=7$ from the earlier table. The independent strip count gives $1+1=2$ from $EDBB,EDCB$ and $2+1+2+1+1=7$ from $DCBBB,DDBBA,ECBBA,ECBBB,EDBBA$.

Both odd bounds at $GFD$ are attained, so all residual differentials there vanish. The exact sequence of $I\to C\to C/I$ now gives the complete table. Every omitted length has zero finite cohomology.

| $Y$ | $H^Y(C)$ | $H^Y(I)$ | Stable image | Outside | $H^Y(C/I)$ | First rank out |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 11 | 0 | 11 | 0 | 11 | 0 |
| 12 | 166 | 1 | 165 | 2 | 167 | 2 |
| 14 | 403 | 100 | 303 | 3 | 306 | 3 |
| 16 | 144 | 102 | 42 | 0 | 42 | 0 |

All five additional directions have product representatives by the very first images used to force their ranks. The stable classes are proper products by the degree-nine characteristic equation and translation. No order remains on the complement of the stable image. For $FECB_{12}$ this leaves $866-2-7=857$, for $FECB_{14}$ it leaves $194-3-1=190$. The $EDBBB$ rows have no outgoing order.
