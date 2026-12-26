# The least central power in the three-colour restriction

[Second lift](SHORT.md) · [Classical extension](../../su3_edge_20261224/EXTENSION.md) · [Comparison](ORIGIN.md) · [Exact output](residues.txt)

Use the classical split of the ordered relative complex of $\mathcal N=4$ $SU(3)$. Restrict by $\rho$ to the two-colour simple factor and its free centre. Write $t$ for the coefficient of $\operatorname{diag}(1,1,-2)$ in the first scalar $x_1$. Let $O_m$ be the [simple primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary) of excitation $m$ and $w=(w_2)^1$ its first graviton multiplier. The simple graviton is $w=L_3L_2s$ for the quadratic simple scalar invariant $s$ and odd translations $L_i$ appending flavour $i$. Both $m$ and the number $\ell$ of gravitons can be any nonnegative integers. The **least** $k$ for which a polynomial class has restriction exactly $t^k w^\ell O_m$ is
$$
 k=3+4m+\ell .
$$
At one power less put $k_0=2+4m+\ell$ and $B=4+2m+\ell$. The first flavour count is $d=3B-6$ and the weight is $(d,B,B;0,0)_{d+3}$, with three flavour counts, two dotted orders and length as subscript. Set $D_3=L_3L_2q$ for $q=\operatorname{Tr}x_1^3/3$. There is a **unique** coefficient permitting extension of the combination
$$
 \begin{aligned}
 \rho[U]&=t^{k_0}w^\ell O_m+c\,t^2(\rho D_3)^{B-4}O_0,\\
 c&=-\frac{B}{4(m+1)3^{B+2m-4}}
 \left[\binom{B+m-1}{m}+3\binom{B+m-2}{m-1}\right].
 \end{aligned}
$$
The second binomial is zero at $m=0$. At $B=4$ the combination is zero. At $m=1,\ell=2$ the level-68 input has $c=-11/729$. The minimum concerns the specified pure restriction. It does not bound the level of every second image.

In fact for $B\ge8$ and **every** $d\ge3B-6$ the whole undotted source at this weight with charge conjugation $C=(-1)^d$ injects under classical restriction. Its image has codimension one at $3B-6$ and zero thereafter. In this sign the simple length is odd, so its diagonal vanishes.

## A necessary condition on the block value

Write the undotted superfield $\Psi$ as $Y'+\theta_1 X$. Restore the constant ghost in $Y'$ temporarily. The remaining two exterior variables are on the left, with the coefficient labels $0,1,2,3$ denoting the empty set, flavour two, flavour three and both in order. For a jet $X$ use $p=\operatorname{Tr}X^2/2,\ q=\operatorname{Tr}X^3/3$ including all their coefficients. Thus $D_3=q_3$. The polynomial invariant base has coordinates $p_0,q_0$. To avoid confusion use $Q_0$ for the classical split on either colour algebra.

A polynomial cycle $U$ in the indicated sign has zero diagonal since its length is $d+3$. Away from the discriminant $\Delta=4p_0^3-27q_0^2$, the [charged-pair contraction](../../su3_collision_20261224/POLYNOMIAL.md#restriction-and-the-three-eigenvalue-choices) gives
$$
 U=Q_0 P,\qquad \delta P=0
$$
with $\delta$ ordinary diagonal restriction. Indeed the diagonal quasi-isomorphism permits subtraction of a closed lift of $\delta P$. Take the primitive over the localization by $\Delta$ only. Fix its first degree and residual charges.

Take a traceless companion matrix $X$ of $\lambda^3-p\lambda-q$ and two independent odd jets $R,Z$. Evaluate on
$$
 Y'=R X+Z(X^2-2p\,\mathbf1/3).
$$
This kills the full split. Every coefficient of the evaluated primitive is polynomial in the positive jets and in the coefficients of $R,Z$, with scalar denominators only in $\Delta$. Conjugation by a constant matrix fixes the value. For an even infinitesimal conjugating jet $A$ the odd insertion is $\iota_A Y'_J=(-1)^{|J|}A_J/2$, $\iota_A X=0$, where $|J|$ counts the exterior variables. In the [tilded conventions](BLOCK.md) the full split acts by the superfield bracket with itself. Thus
$$
 \{Q_0,\iota_A\}\Psi=[A,\Psi],\qquad
 \frac{d}{du}P(\Psi(u))=(\iota_A U)(\Psi(u))
$$
on a path of split zeros with $\dot\Psi=[A,\Psi]$. This follows first for independent parameters and then by substitution. The relative invariant polynomials remain closed for the full differential when they are closed for the relative one.

In the two-plus-one block write the scalar jet as $t\operatorname{diag}(1,1,-2)+S$ and $s=\operatorname{tr}S^2/2$, with the block trace. Then
$$
 \begin{aligned}
 p&=3t^2+s,& q&=-2t^3+2ts,\\
 Y'_{\rm c}&=Rt+Z(s/3-t^2),&Y'_{\rm simple}&=gS,\qquad g=R+2tZ .
 \end{aligned}
$$
Near $s_0=0,\ t_0=1$ take $S=e+s\,\mathrm f$, with $e=E_{12},\ \mathrm f=E_{21}$ matrix units. This block matrix and the three-colour companion are conjugate over the local jet ring. A cyclic vector in the two-colour block together with a nonzero component in the singleton gives a cyclic vector for their sum because the two factors are coprime, including at $s_0=0$. After constant conjugation the remaining change of basis is a nilpotent jet with a regular logarithm. The insertion of $U$ along that change is regular. Thus the two primitive values have the same principal part at this wall.

To reach the block companion from the diagonal on $s_0\ne0$, take $0\le u\le1$ and
$$
 \begin{aligned}
 S(u)&=e(s/s_0)^{(1-u)/2}+s_0\,\mathrm f(s/s_0)^{(1+u)/2},\\
 A&=-\tfrac14\operatorname{diag}(1,-1)\log(s/s_0).
 \end{aligned}
$$
The initial value is constant-conjugate to $\operatorname{diag}(\sqrt{s},-\sqrt{s})$, and the endpoint is regular. All powers of the unit jet use finite Taylor series. If $\rho U=v+Q_0 K$ with $K$ polynomial, then, modulo terms regular at the wall, the global primitive has value
$$
 \int_0^1(\iota_A v)(u)\,du-\delta K .
$$
Here $\delta K$ is evaluated on the diagonal jets of $t,\sqrt{s},Y'_{\rm c},g\sqrt{s}$. In particular the constant coefficient of $g$ must be retained in every positive coefficient of $g\sqrt{s}$. The formula follows by applying the same path identity to $K$, whose endpoint value is regular.

## The residue vector

At $t_0=1$ write $r=9-s_0$. Invert the jet change of variables using $8t^3-2pt+q=0$ and $s=p-3t^2$. The derivative in the first equation is $2r$. Expand in monomials of
$$
 p_1,p_2,p_3,\quad q_1,q_2,q_3,\quad R_0,R_1,R_2,R_3,\quad Z_0,Z_1,Z_2,Z_3
$$
in this order. The four jet families have first weights $2,3,-1,-2$ respectively. Keep the scalar coefficient of each monomial of weight $d+5$ and also that of weight $d+7$ after multiplying the latter by $p_0=3+s_0$. For each retained coefficient $F$ take
$$
 \operatorname{Res}_{s_0=0} r F\,ds_0 .
$$
Only the coordinates used below are needed. The powers of $\sqrt{s_0}$ cancel by block reflection.

This vector vanishes for the global primitive. Every coefficient now has weight $-5$. On $p_0=1$ it is an odd rational function of $q_0$ with poles possible only at $q_0=\pm2/\sqrt{27}$. In a numerator monomial above $\Delta^N$ the exponents satisfy $2i+3j=6N-5$. Thus $j\le2N-2$ and there is no residue at infinity. The two finite residues are equal and sum to zero. Under $q_0=(2s_0-2)/(3+s_0)^{3/2}$ on this normalized slice, the derivative is $r/(3+s_0)^{5/2}$. Homogeneity gives exactly the displayed residue.

The same vector vanishes on full Weyl-invariant diagonal polynomials. Indeed on the diagonal substitute the three roots of the cubic jet and $Y'$ above. The positive root coefficients have denominators only in root differences, and taking symmetric invariants leaves denominators only in $\Delta$. The vector also vanishes on diagonals of polynomial block cycles by the path identity with zero differential and regular endpoint. It thus factors on reflected words through the [preceding diagonal quotient](ORIGIN.md), at length $d+2$. The vector of the integral for an extendible $v$ must belong to the span of the vectors of these words.

### The dimension for all $B$

Write $d=3B-6+j$. For $B\ge8$ the upper bounds on the preceding quotient are
$$
 \begin{array}{c|ccccc}
 j&0&1&2&3&4\\ \hline
 \text{bound}&14&4&1&0&0 .
 \end{array}
$$
Here $j$ is the degree increment. The last two entries cover all larger degrees by multiplication with $p_0$, which is triangular on the required Taylor coefficients with nonzero diagonal.

Use the [pair elimination](../../su3_lower_20261224/WALLS.md#leading-diagonal-products) and [division by the invariant pairing](../../collision_multiplets_20261224/WALLS.md#local-division-check). The species other than the scalar and field strength give twelve lists. Indeed only two letters lack the first flavour and each exterior species with the first flavour has multiplicity at most two. Removing one field strength therefore gives a bijection from $B+1$ to $B$. Denote the scalar and field-strength degrees by $D,f$. At pairing degree $i$ the restriction to the graph orthogonal to the scalar is a binary form of degree $D+f-2i$ with determinant character to the power $l=f-i$ in addition to the other species. For a fixed choice of $a$ traceless components of the other species let $P(l)$ be the maximal number of disjoint eligible pairs after adjoining $l$ traceless field strengths. The orders required in the graph are strictly below
$$
 M_l=\max(0,a+l-2P(l)-1)
$$
in the reflection parity. Lifting the graph leaves a remainder divisible locally by the pairing. Even if some graph jets cannot be lifted, the dimension of the unmatched data is at most the sum of the graph deficits by this filtration.

At $B=8$ the [integer matrices](graphs.py) give the five bounds in the table, independently by the graph sum and by full three-cycle averaging on 691 rows. At $j=0$ the graph deficits by pairing degree are $10,3,1,0,\ldots$. For $B+1$ the degrees become $D+2,f+1$. At the same $i$ interpolate the values at the three projective walls, then divide the residual jets by the alternating cubic. The degree drops by three and the character changes by one determinant, giving the old graph problem since $M_{l+1}\le M_l+1$. Thus the deficit cannot increase. At the new last pairing degree $i=f+1$ the degree is $D-f+1\ge5$ and $M_0\le2$. Interpolation at the three points suffices. All these lifts may be averaged over the Weyl group.

Conversely [the residue calculation](residue.py) at $B=4$ uses respectively $306,399,488$ reflected words at $j=0,1,2$. The ranks are $14,4,1$. Multiplication by $D_3^{B-4}$ appends the same power of the independent jet $q_3$ to every monomial and increases the first weight by $3(B-4)$. The ranks persist. Hence the vectors detect the entire preceding quotient for $B\ge8$.

If $\rho U=Q_0K$, the integral can be taken zero. The preceding class of $\delta K$ then vanishes. Thus the comparison cone class of $U$ is zero. The [column-one sign](ORIGIN.md#four-units-of-each-residual-flavour) injects the polynomial source into the punctured comparison for all these $B,d$, so $[U]=0$. Surjectivity above the exceptional degree follows successively from [$3B-5$](../../su3_edge_20261224/EXTENSION.md), [$3B-4$](../../su3_residue_20261224/SOURCE.md) and multiplication by $p_0$. Indeed a block basis element has excitation $m$, $l$ gravitons and a subset of the three translations. Its simple counts are $4+2m+l$ plus the graviton multiplicity and translation indicator for each flavour. In particular $l\le B-4-2m$. Central letters other than $t_0$ contribute at most $B-(4+2m+l)+1$ first indices, since only the single central $x_{13}$ can contribute one without a second index. Thus the total first degree away from $t_0$ is at most $2B-2$. Each next basis element has at least two copies of $t_0$. Multiplication from two degrees below by $p_0=3t_0^2+s_0$ is triangular with diagonal three in decreasing central power. At $3B-6$ the first of these arguments leaves at most the single complementary direction determined below.

## The one missing direction

At $d=3B-6$ take the eight residue coordinates below after including a further factor $q_3^{B-4}$ in each monomial. The first coordinate uses the factor $p_0$ in the residue prescription. All odd coefficients occur in the displayed order.

| Monomial | Weight in the linear combination |
|---|---:|
| $p_1p_2q_1q_2q_3^2 R_0 Z_0$ | 1 |
| $p_1p_2q_1q_2q_3 R_0 R_3$ | −1 |
| $p_1p_2q_1q_3^2 R_0 R_2$ | 1 |
| $p_1p_2q_2q_3^2 R_0 R_1$ | −1 |
| $p_1q_1q_2q_3^2 R_0 Z_2$ | 1 |
| $p_1q_2q_3^3 R_0 Z_0$ | 2 |
| $p_2q_1q_2q_3^2 R_0 Z_1$ | −1 |
| $p_2q_1q_3^3 R_0 Z_0$ | −2 |

This combination kills the 306 old vectors. They give 14 independent rows in 15 coordinates, so the same combination kills every reflected word at $B\ge8$ by the bound just proved. At smaller $B$ multiply the putative extension and its primitive by $D_3^{8-B}$ before taking the test. This leaves all selected coordinates unchanged.

For the path integral, [direct insertion](insertion.py) in the 117 terms of $O_0$ gives at $s_0=1$
$$
 8\,\iota_A O_0=-320u\,s_1s_2g_0g_3s_3^2 .
$$
In the primary formula the other two structures contain seven or nine two-index fermions. After one insertion they vanish. The off-diagonal components of $x_{12},x_{13}$ use only $s_1,s_2$ respectively, and $x_{23}$ has just two off-diagonal components. All remaining diagonal components vanish along this path. The field-strength square in the first structure is $4((x_{123}^h)^2+x_{123}^e x_{123}^{\mathrm f})$ with $h=\operatorname{diag}(1,-1)$ in the simple block. Modulo the terms killed by $s_1s_2$ it evaluates to $(1-u^2)s_3^2/s_0$. The graviton is the jet $s_3$ and has zero insertion. Integrating $u(1-u^2)^m$ gives $1/(2m+2)$. Restoring scalar degree at $t_0=1$ gives
$$
 \int_0^1\iota_A(t^{k_0}w^\ell O_m)\,du
 =-\frac{20}{m+1}\frac{s_1s_2g_0g_3s_3^{B-2}}{s_0^{m+1}} .
$$
Here and in the restriction formula the unadorned central power means the power of the constant scalar coefficient. The 289 terms of $O_1$ and the 1,846 terms of $w^2O_1$ also give the formula directly.

Set $n=B-2$. Before taking the residue, the table applied to $s_1s_2g_0g_3s_3^n$ gives
$$
 (3/r)^n\left[72(n+2)r^{-3}-6(n+2)r^{-2}\right].
$$
With the additional multiplier $p_1p_2$ and the table at $B+1$ it gives $-108(3/r)^n r^{-3}$. To check these identities at every $n$, use the jet equations above. The linear even part of $s_3$ is $(3q_3+(3-s_0)p_3)/r$. No selected monomial contains $p_3$. Only one quadratic correction in the four odd variables $p_1,p_2,q_1,q_2$ can survive the two factors $s_1s_2$. After removing $(3/r)^n$ the dependence is affine in $n$. The [two expansions](residue.py) at $n=2,3$ therefore suffice. The calculation repeats them at $4,6$.

Divide by the value on $t^2(\rho D_3)^{B-4}O_0$, which is $-20\cdot8/81$. The resulting value on the pure input is
$$
 \begin{aligned}
 \frac{81\cdot6B\cdot3^{B-2}}{8(m+1)}
 [s_0^m]\frac{3+s_0}{(9-s_0)^B}
 &=\frac{B}{4(m+1)3^{B+2m-4}}
 \left[\binom{B+m-1}{m}+3\binom{B+m-2}{m-1}\right].
 \end{aligned}
$$
It is strictly positive. Thus the complement cannot extend and the correction coefficient is its negative. As a check the two [independent columns at 68](SHORT.md#two-columns-suffice) give
$$
 189\cdot\frac{2}{81}+648\cdot\frac{-11}{1944}=1 .
$$

## Sharpness

For a putative pure extension at $k=k_0-2i$ multiply by $p_0^i$. The last coefficient extraction has an extra $(3+s_0)^i$, so remains strictly positive. At $k=k_0-2i-1$ multiply by $p_1p_2p_0^i$. The new first degree is $3(B+1)-6$. The second projection formula gives a nonzero multiple of
$$
 [s_0^m]\frac{(3+s_0)^i}{(9-s_0)^{n+2}}>0 .
$$
This excludes every smaller nonnegative power. The multipliers are polynomial three-colour cycles and do not change the insertion except by multiplication.

For $B\ge6$ existence of the adjusted class and of the pure class one power later follows from [polynomial extension](../../su3_edge_20261224/EXTENSION.md). At four use the [$t^3 O_0$ seed](PRODUCTS.md). At five, [ten of the eleven independent block directions](FIFTEEN.md#transport-to-level-68) already extend. This proves existence of the adjusted class since the complementary vector fails the test. For the next power let $D_2=L_3L_2p$ and $c_{12}=L_2t$. The [translated invariant formulas](../../su3_edge_20261224/README.md#the-dressing) on the threshold give
$$
 3t^4 w O_0=(\rho D_3)t^3O_0+(\rho D_2)t^4O_0+(\rho L_3p)t^3c_{12}O_0 .
$$
All three seeds on the right [extend](PRODUCTS.md#a-central-fermion-from-a-level-34-polynomial). This finishes the two small cases.

[Replay](README.md#replay) includes the minimal checks. The optional command `python3 -Bu residue.py --all` also expands all 2,574 reflected words at $B=8$. The rank in 15 coordinates is 14 and adding the threshold column raises it to 15.
