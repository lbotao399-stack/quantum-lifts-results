# Fourier transformation of the two mass insertions

[Root response](ROOT.md) · [Contour calculation](COTANGENT.md) · [Application to lines](README.md)

Take the odd Gaussian test functions $f,g$ of [the pole calculation](ROOT.md#poles-and-convergence). Use the bilinear integral and put the conjugation, if needed, in $g$. The two Fourier transforms are
$$
 \widehat f(t)=\frac1{\sqrt2}\int_{\mathbb R} e^{i\pi t u}f(u)\,du,\qquad
 \check g(s)=\frac1{\sqrt2}\int_{\mathbb R} e^{-i\pi s v}g(v)\,dv .
$$
Use $W f(s)=\cosh(\pi s) f(s)$ and $Tf(s)=(f(s+i)+f(s-i))/2$. For $O=1,W,T$ define
$$
 M_O(f,g)=\int_{\mathbb R}\big[(Lf)(s)(Og)(s)+(Of)(s)(Lg)(s)\big]ds.
$$
With $L$ from [equation (1)](ROOT.md#the-response), we prove
$$
\begin{aligned}
 M_1(\widehat f,\check g)&=M_1(f,g),\\
 M_W(\widehat f,\check g)&=M_T(f,g)
   +\pi^2\int_{\mathbb R}
     \frac{f(s+i/2)g(s-i/2)}{\cosh^2(\pi s)}\,ds .
\end{aligned}
\tag{3}
$$
The second summand has the sign and coefficient of the magnetic equator. The proof uses no duality transform for conformal blocks.

## A lattice with two orderings

Write $t=x+y$, $s=x-y$, and $F(x,y)=f(t)g(s)$. Then $F(y,x)=-F(x,y)$. Acting on the $s$ argument of the product means acting on $g$ and acting on $t$ means acting on $f$. Denote the half-sum of these two actions by $U$, the half-difference in that order by $V$. For $O=1$ these are $1,0$. For $W$ they are multiplication by
$$
 \cosh(\pi x)\cosh(\pi y),\qquad -\sinh(\pi x)\sinh(\pi y).
$$
For $T$ they are $C_x C_y,-D_x D_y$ where $C$ is the average of the shifts by $\pm i/2$ and $D$ their half-difference, positive shift first.

Consider the integral for $0<\epsilon<1$,
$$
 B_O^\epsilon(F)=\frac12\int_\epsilon^{1/\epsilon}
 \frac{4(r^2-1)}{(r^2+1)^2}
 \sum_{\substack{p,q\in\mathbb Z\\\mathrm{rectangular\ lattice}}}
 [(U+\operatorname{sgn}(pq)V)F]\big(p r,q/r\big)\,dr.
 \tag{4}
$$
Use $\operatorname{sgn}(0)=0$. For $p,q>0$, $s=pr-q/r$ runs from minus to plus infinity, $t=pr+q/r$ and $ds/t=dr/r$. To compute the positive-pair term of $(Lf)(s)(Og)(s)$, multiply by $s r_{pq}(s)$ from (1). With $\alpha=\arg(r+i)$ and $\theta=\arg(p+i q/r)$ one has
$$
 s+i h=(r+i)(p+i q/r),\qquad t+i d=(r-i)(p+i q/r),
$$
$$
 s r_{pq}(s)=\sin(2\alpha+2\theta)\cos(2\theta-2\alpha)
   =\tfrac12(\sin 4\alpha+\sin 4\theta).
$$
Interchanging the ordered pair and replacing $r$ by $p r/q$ preserves $s,t,dr/r$ and interchanges the two angles. Thus the average can be replaced by $\sin 4\alpha=4r(r^2-1)/(r^2+1)^2$ in the integral over the full positive ray. Absolute convergence follows from Gaussian decay in $p^2 r^2+q^2/r^2$ for nonzero $p,q$. Reversing both signs duplicates the result. Reversing just $q$ exchanges $s,t$, giving the other pole term. This proves the non-axis part of (4) in the limit. In particular the insertion acts on the smaller absolute argument.

## The axes and the subtraction

For a distribution acting by integration or evaluation write its argument in square brackets. Let $\delta$ in the next display denote the Dirac measure, and use the symmetric principal value for $1/x$ and $1/y$. Put
$$
\begin{aligned}
 B_0&=\delta(y)-\delta(x),\\
 C_0&=\log|x|\,\delta(y)-\log|y|\,\delta(x),\\
 \Lambda&=\tfrac12\left(\operatorname{Fp}\frac1{|y|}-
                         \operatorname{Fp}\frac1{|x|}\right),\\
 A_0&=\frac{\operatorname{sgn}x}{y}-\frac{\operatorname{sgn}y}{x}.
\end{aligned}
$$
The finite part $\operatorname{Fp}$ in one variable integrates $(h(u)-h(0))/|u|$ for $|u|<1$ and $h(u)/|u|$ outside. In particular $B_0[UF]=2\int f(s)(Og)(s)\,ds$.

For $h>0$ an integer set $r_{h0}(s)=2h(s^2-h^2)/(s^2+h^2)^2$. Each pole receives from the axes the multiplier
$$
 \sum_{\substack{\epsilon |s|\le h\le |s|/\epsilon\\ h\ {\rm positive\ axis\ index}}}
 r_{h0}(s).
$$
Indeed $s r_{h0}(s)=2r(r^2-1)/(r^2+1)^2$ at $s=h r$. The two axes agree by $r\mapsto1/r$ and oddness. To restore $G(s)$ one adds $2(\log|s|-\log\epsilon+\gamma)$ in the integral, up to a term tending to zero. This follows by summing $2/h$ and using $|r_{h0}(s)+2/h|\le 6s^2/h^3$. On $|s|<\epsilon$ the logarithmic error is integrable with integral tending to zero, and $|s|>1/\epsilon$ has a Gaussian tail. The total addition is $2 C_0[UF]+2(\gamma-\log\epsilon)B_0[UF]$.

Now consider the two $J$ integrals before subtraction. In $Jf$ substitute $w=t^2-s^2$ and extend the integral from positive to both signs of $t$ by oddness. The kernel in $ds\,dt$ becomes $s\operatorname{sgn}(t)/(t^2-s^2)$ on $t^2>s^2$. On the complementary region use the other integral. With the Jacobian two the combined integral is
$$
 \frac12\int_{|xy|>\delta/4}
 \left(\frac1{|y|}-\frac1{|x|}\right)
 [(U+\operatorname{sgn}(xy)V)F]\big(x,y\big)\,dx\,dy
 +(\log\delta+\gamma)B_0[UF].
$$
Here $\delta>0$ is the lower cutoff of $J$. Subtract the value on $y=0$ for $|y|<1$ in the first absolute denominator. Its integral against that value contributes $\log(4|x|/\delta)$ for $4|x|>\delta$. The excluded interval in $x$ contributes a vanishing error. Apply the same operation on $x=0$ with opposite sign. In the signed part take the odd projection in each variable first, which removes the singularities. The limit is
$$
 [\Lambda+C_0+(\log4+\gamma)B_0][UF]+\tfrac12 A_0[VF].
$$
We obtain the precise regularized expression
$$
 M_O(f,g)=\lim_{\epsilon\downarrow0}
 \left(B_O^\epsilon(F)+
 [C_0-\Lambda+(\gamma-\log4-2\log\epsilon)B_0][UF]
 -\tfrac12 A_0[VF]\right).
 \tag{5}
$$

## Poisson transformation

The product $\widehat f(t)\check g(s)$ is the transform of $F$ with kernel $\exp(2\pi i(x y'+y x'))$ in $dx'\,dy'$. Denote this transform by $\mathcal F$. The electric $U,V$ pass through to the magnetic $U,V$ by Gaussian contour shifts. The ordinary rectangular lattice in (4) is self-dual for this transform. So is $B_0$. With $c=\gamma+\log(2\pi)$,
$$
 \mathcal F\Lambda=-C_0-c B_0,\qquad
 \mathcal F C_0=-\Lambda-c B_0,\qquad
 \mathcal F A_0=-A_0 .
$$
The first formula follows from the constant term at $z=0$ of the transform of $|u|^{z-1}$, namely $2\Gamma(z)\cos(\pi z/2)|2\pi\xi|^{-z}$. The second follows by squaring the transform. In the third use $i/(\pi\xi)$ and $i\pi\operatorname{sgn}\xi$ for the transforms of the sign and principal value. This proves the vacuum identity.

For the signed lattice write $D_r$ for the sum of the point measures at $(pr,q/r)$ weighted by $\operatorname{sgn}(pq)$. Its transform is $-\operatorname{pv}\cot(\pi x/r)\operatorname{pv}\cot(\pi r y)$ by Abel summation of the two signed Fourier series. On subtracting magnetic from transformed electric, the signed contribution in (5) is therefore
$$
 A_0[VF]-\frac12\int_0^\infty\frac{4(r^2-1)}{(r^2+1)^2}
 \left[D_r+\operatorname{pv}\cot(\pi x/r)\operatorname{pv}\cot(\pi r y)\right][VF]\,dr .
$$
The [cotangent integral](COTANGENT.md) cancels $A_0$ and leaves
$$
 \pi^2\,[X(x)Y(y)-Y(x)X(y)][D_xD_y F],
 \qquad Y(x)=\coth(\pi x),\quad X(x)=x/\sinh^2(\pi x)
 \tag{6}
$$
with principal values at zero.

For a test function $h$ set $e(h)=(h(i/2)+h(-i/2))/2$. Moving the two shifted contours onto the real axis, with half residues at the starting endpoints, gives
$$
 Y[Dh]=-i e(h),\qquad
 X[Dh]=\frac i2\int_{\mathbb R}\frac{h(u)}{\cosh^2(\pi u)}du
           -\frac i\pi e(h).
$$
Indeed the shifted $\coth$ becomes $\tanh$ and the shifted inverse squared $\sinh$ becomes minus the inverse squared $\cosh$. The residues at zero of $Y,X$ are $1/\pi,1/\pi^2$. In (6) the two double evaluations cancel. The two remaining integrals agree by $F(y,x)=-F(x,y)$, and the signs of the imaginary shift agree after real reflection. This proves (3).
