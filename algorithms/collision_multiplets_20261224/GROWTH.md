# A single weight with many second images

[Results](README.md) · [Independent images modulo translations](JETS.md) · [Two character calculations](spin.py) · [Exact small singlets](jets.py)

Fix a simple gauge algebra of rank $r\ge2$ and dimension $d_{\mathfrak g}$. For a given level $j$ let $R(j)$ be the maximum rank of the induced second differential **in one weight pair**, after removing both total spacetime derivatives on $E_2$. Restrict to right spin zero at even levels and spin one half at odd levels, taking one highest magnetic component. The letters and charges are those of the [ordered relative complex](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/BPS.md#1-conventions). No bound on jet orders is imposed. The following inequalities hold, with natural logarithms and $\zeta(3)$ the sum of the inverse cubes:
$$
 \frac32\left(\frac{4(r-1)\zeta(3)}{9}\right)^{1/3}
 \ \le\ \liminf_{j\to\infty}\frac{\log R(j)}{j^{2/3}}
 \ \le\ \limsup_{j\to\infty}\frac{\log R(j)}{j^{2/3}}
 \ \le\ \frac32\left(\frac{14d_{\mathfrak g}\zeta(3)}9\right)^{1/3}.
$$
These are bounds for formal perturbative ranks. Removing total derivatives does not remove multiplication by protected operators. No primitive-generator count follows.

## Finite examples

Let $j_*=52+2k$ be one of the starting examples in [the jet injection](JETS.md). In $SU(3)$ take $k=11$ or, to require the direct term on the product representatives, $k=15$. Use the two quadratic invariants $P,S$ in flavours two and three. For each integer $L\ge1$ use exactly $u$ copies of order-$u$ jets of each invariant for every $2\le u\le L+1$. For **each** invariant, the number of copies $s$ and the total derivative count $D$ are
$$
 s=\frac{L(L+3)}2,\qquad
 D=\frac{L(2L^2+9L+13)}6 .
$$
At right spin zero the source and level are
$$
 (10+k,8+2s,8+2s;D,D)_{13+k+4s},
 \qquad j=j_*+8s+6D=j_*+L(2L^2+13L+25).
$$
The second map subtracts two from each flavour, adds two to each dotted order and lowers length by one. The following bounds are for this one pair, in the translation quotient.

| $L$ | $SU(3)$ level at $k=11$ | $SU(3)$ level at $k=15$ | Right-spin singlet images at least |
|---:|---:|---:|---:|
| 1 | 114 | 122 | 2 |
| 2 | 192 | 200 | 49 |
| 3 | 320 | 328 | 55,628 |
| 4 | 510 | 518 | 1,106,564,962 |
| 5 | 774 | 782 | 357,475,325,324,718 |

For $L=1$ two explicit factors use the Hessian triples $(p,q,r')=(P_{2,0},P_{1,1},P_{0,2})$ and $(x,y,z)=(S_{2,0},S_{1,1},S_{0,2})$:
$$
 (pr'-q^2)(xz-y^2),\qquad (pz-2qy+r'x)^2 .
$$
They are singlets by the determinant and its polarization. The [free-line calculation](jets.py) checks that their Euler derivatives have rank two after multiplication by $t_1^k$.

## Counting at fixed charge and spin

Write $V_h=\operatorname{Sym}^h\mathbb C^2$ for the spin-$h/2$ representation of the right rotation group. For one of the two quadratic invariants the jet space of the specified content is
$$
 W=\bigotimes_{\substack{2\le u\le L+1\\\mathrm{derivative\ orders}}}
       \operatorname{Sym}^u V_u,\qquad
 \dim W=\prod_{\substack{2\le u\le L+1\\\mathrm{derivative\ orders}}}\binom{2u}{u}.
$$
Both together give $W\otimes W$. All monomials are independent under $d_2$ by [the jet injection](JETS.md), which is equivariant on the span of these products since the starting class is undotted. If $m_h$ counts copies of $V_h$ in $W$, the exact singlet multiplicity in the constructed span is $\sum_{h\ge0,\ \mathrm{spins}}m_h^2$ by the tensor rule. To obtain the table first count magnetic coefficients with $u$ repetitions in the $u+1$ modes and subtract adjacent weights after squaring the character. Independently count partitions in a $u$ by $u$ rectangle, subtract adjacent weights there and tensor using the full angular momentum ranges. The [two computations](spin.py) agree.

To reach **every sufficiently large level** add $b$ first derivatives of $P$ and $a$ undifferentiated copies of $P$, with $0\le b\le3$, $a\ge0$. The added level is $7b+4a$ and the additional representation is $V_b$. For any excess at least 21 there is such a choice. In the source add $2(a+b)$ to flavour two and to length, and $(\lceil b/2\rceil,\lfloor b/2\rfloor)$ to the dotted orders. Every $V_h\otimes V_h$ for $h\ge1$ contains $V_0$ and $V_2$. For $b=0,1$ take $V_0$ and for $b=2,3$ take $V_2$. Tensoring with $V_b$ then contains the required smallest spin. Thus the count is at least $\sum_{h\ge1,\ \mathrm{spins}}m_h^2$.

For a uniform estimate remove the first factor $\operatorname{Sym}^2 V_2=V_4\oplus V_0$ from $W$, leaving $W'$. Every $V_h$ of $W'$ contributes a copy of $V_{h+4}$ to $W$. Cauchy–Schwarz therefore gives
$$
 \sum_{\substack{h\ge1\\\mathrm{spin\ labels}}}m_h^2
 \ \ge\ \frac{(\dim W')^2}{(D+1)^3}
 =\frac{(\dim W)^2}{36(D+1)^3}.
$$
The denominator bounds the sum of the squared dimensions of the possible irreducibles of $W'$. The inequalities $2^{2u}/(2u+1)\le\binom{2u}{u}\le2^{2u}$ imply that the logarithm of this lower bound divided by $L^2$ tends to $2\log 2$. In particular the family exceeds $2^{L^2}$ for sufficiently large $L$. Taking the largest allowed $L$ leaving at least 21 levels of excess proves a lower logarithmic coefficient $2^{1/3}\log 2$ at all large levels.

## Improving the lower coefficient

Use $r-1$ independent restricted scalar invariants in each of flavours two and three as in [the scalar transfer](TRANSFER.md#extra-scalar-products). Include the quadratic. It is nonconstant on the wall and can be extended to a transcendence basis from the remaining basic invariants. For this argument retain the **whole centre** in [the jet injection](JETS.md). The restricted invariants have independent differentials on a dense open set by algebraic independence in characteristic zero. The highest new jets enter with this same Jacobian at each derivative order. Hence the full collection of invariant jets is algebraically independent. The Euler derivative in a first-flavour direction with nonzero derivative of the detected polynomial $F$ still proves independence modulo total derivatives. Thus we have $r-1$ copies of the construction per flavour, with the same product space for both flavours.

Keep one fixed factor $\operatorname{Sym}^2 V_2$ per flavour for the spin bound, and reserve orders zero and one of the quadratic for the level adjustment. Let $0<\alpha<\beta$ be fixed. For a positive integer $A$ large enough that $\alpha A>2$, use in **each** series of jets
$$
 n_u=\left\lfloor\frac{u}{e^{u/A}-1}\right\rfloor
 \quad\text{copies at each integer derivative order }
 \alpha A\le u\le\beta A .
$$
Let $W_A$ be the resulting one-flavour space, $D_A$ its total number of derivative slots and $j_A$ the level of the two-flavour construction including $j_*$. The number of added scalar letters divided by $A^3$ tends to zero because the degrees of the invariants are fixed and the sum of the multiplicities grows at most quadratically. By Riemann sums and the factorial formula for $\dim\operatorname{Sym}^{n_u}V_u=\binom{u+n_u}{u}$,
$$
\begin{aligned}
 \lim_{A\to\infty}\frac{j_A}{A^3}
  &=6\lim_{A\to\infty}\frac{D_A}{A^3}
    =6(r-1)\int_\alpha^\beta\frac{x^2}{e^x-1}\,dx,\\
 \lim_{A\to\infty}\frac{\log\dim W_A}{A^2}
  &=(r-1)\int_\alpha^\beta
    \left(\frac{x^2}{e^x-1}-x\log(1-e^{-x})\right)\,dx .
\end{aligned}
$$
For the second limit, the factorial integral bounds put the error in each logarithm below a constant times $1+\log A$ on this compact interval. Replacing $n_u/A$ by $y=x/(e^x-1)$ then gives $(x+y)\log(x+y)-x\log x-y\log y$ in the integrand. The polynomial loss in the spin estimate has zero logarithmic contribution on division by $A^2$.

For each sufficiently large $j$ choose the largest $A$ with $j_A\le j-21$ and fill the excess by the preceding quadratic factors. Since $j<j_{A+1}+21$ and both $j_A/A^3$ and $j_{A+1}/A^3$ have the same positive limit, the bound applies along every level. Let $\alpha$ decrease to zero and $\beta$ increase without bound. The integrals are then $2\zeta(3)$ and $3\zeta(3)$ by expanding the two positive series and integrating termwise. The lower coefficient is
$$
 \frac{6(r-1)\zeta(3)}{(12(r-1)\zeta(3))^{2/3}}
 =\frac32\left(\frac{4(r-1)\zeta(3)}9\right)^{1/3}.
$$

## Independent upper bound

In the full relative jet algebra a letter with $h$ flavour indices and total dotted order $n$ has level $2h+3n$, with $n+1$ dotted choices. The zero-slot ghost is omitted. Before taking colour invariants there are $d_{\mathfrak g}$ colours, four commuting species at $h=1,3$ and four exterior species at $h=0,2$. With $t>0$ and $x=e^{-t}$ use their one-colour letter series
$$
 B(t)=\frac{3x^2+x^6}{(1-x^3)^2},\qquad
 F(t)=\frac{1+3x^4}{(1-x^3)^2}-1 .
$$
The full unsigned cochain series $Z(t)$ at $x$ satisfies
$$
 \log R(j)\le jt+\log Z(t),\qquad
 \log Z(t)=d_{\mathfrak g}
 \sum_{\substack{n\ge1\\\mathrm{logarithm\ series}}}
 \frac{B(nt)+(-1)^{n+1}F(nt)}{n}.
$$
In fact an exterior generator contributes $1+x^l$ in level $l$. Passing to invariants, cohomology, the translation quotient and the specified spin can only decrease the upper bound.

Both $t^2 B(t)$ and $t^2 F(t)$ are bounded on the positive axis and tend to $4/9$ at zero. The subtraction of the constant ghost matters for boundedness at infinity. After multiplication by $t^2$ the series is dominated by a constant times the inverse cubes. Using the alternating inverse cubes, whose sum is $3\zeta(3)/4$, gives
$$
 \lim_{t\downarrow0} t^2\log Z(t)=\frac{7d_{\mathfrak g}\zeta(3)}9 .
$$
Take $t=(14d_{\mathfrak g}\zeta(3)/(9j))^{1/3}$ to get the stated upper coefficient.
