# A single operator for both pole measures

[Result](README.md) · [Fourier identity](FOURIER.md) · [Classical instanton measures](../fourpoint/README.md)

Use the physical mass $m$ on the unit sphere. Throughout, a response means the **second derivative**, without division by two. At zero mass all first derivatives vanish in the even prescription. The hemisphere wavefunction is the Weyl discriminant $P(a)$ times $\exp(\pi i n_{\mathfrak g}\tau |a|^2)$ up to an overall factor. Here $P$ is the product of positive roots evaluated on the Cartan variable $a$, $\tau$ has positive imaginary part and $n_{\mathfrak g}$ is the ratio of the long and short squared lengths. Use [long squared length](../fourpoint/ZERO.md) $2n_{\mathfrak g}$.

Fix a positive root $\alpha$, coordinate $s=\alpha\cdot a$ along its line and all perpendicular coordinates. Write $n_\alpha=2 n_{\mathfrak g}/|\alpha|^2$. The wavefunction in $s$ is an odd polynomial times $\exp(-A s^2)$ with $A=-i\pi n_\alpha\tau/2$. The opposite pole uses the conjugate Gaussian. The following calculation applies to either pole.

## The response

For an odd polynomial times a Gaussian $f$, put
$$
\begin{aligned}
 G(s)&=\sum_{\substack{h\ge1\\\mathrm{Barnes\ factors}}}
 \left(\frac2h+\frac{2h(s^2-h^2)}{(s^2+h^2)^2}\right),\\
 (Jf)(s)&=\lim_{\delta\downarrow0}\left[
 \int_\delta^\infty\frac{s}{\sqrt{s^2+w}} f(\sqrt{s^2+w})\frac{dw}{w}
 +(\log\delta+\gamma)f(s)\right] .
\end{aligned}
$$
Here $\gamma$ is Euler's constant. The odd quotient is entire in the squared argument. For each **ordered** pair of positive integers $p,q$ set $h=p+q$, $d=q-p$, $t^2=s^2+4pq$ and
$$
 r_{pq}(s)=\frac{2h(t^2-d^2)}{(s^2+h^2)^2}.
$$
The operator needed below is
$$
 (Lf)(s)=G(s)f(s)-(Jf)(s)+
 \sum_{\substack{p,q\ge1\\\mathrm{ordered\ divisors}}}
 r_{pq}(s)\,\frac{s}{t}f(t).
 \tag{1}
$$

**Claim.** Sum (1) on the bare hemisphere over positive roots. The result is its localized mass response up to a scalar times the bare hemisphere. Such a scalar cancels between the line and vacuum in the logarithmic derivative. For $A,B,C,D$ use the [unitary](../fourpoint/POLES.md) and [signed](../fourpoint/ALL.md) instanton measures. The same assertion for an exceptional algebra uses the [additional measure hypothesis](../fourpoint/GEOMETRY.md).

The pole determinant (6.32) of [Gomis, Okuda and Pestun](https://arxiv.org/abs/1105.2568) gives $G(s)=-(\log H(s))''$ up to a constant. Indeed the Barnes product has log terms $h\log(1+s^2/h^2)-s^2/h$. The two poles together give $2G(s)$ on the vacuum contour. In the convention of [the bulk calculation](../fourpoint/CLASSICAL.md) the mass in the instanton measure is continued to $i m$.

## Instanton divisors

Multiply the contribution of a root line by the discriminant. Hold perpendicular coordinates fixed and write $v=i s$ and $P(v)=v P_\perp(v)$ in this paragraph, absorbing a constant. The factor $P_\perp$ is even by reflection. For an unordered pair $p\le q$ the two signs of the root in [the polar formula (11)](../fourpoint/SHORT.md#test-by-principal-parts) give the following singular terms at $v=h$, before restoring the Gaussian:
$$
 -\frac{2}{1+\delta_{pq}}
 \left(\frac{d P(d)}{(v-h)^2}+
       \frac{h P'(d)}{v-h}\right).
 \tag{2}
$$
Here $\delta_{pq}$ is one for a square and zero otherwise. To obtain the simple coefficient, differentiation of the multiplying discriminant cancels both occurrences of the logarithmic derivative at $h$. The remaining scalar simplifies by $8pq/h+2d^2/h=2h$. This also gives the limit at $d=0$.

In (1) the two orders of the divisors contribute the factor $2/(1+\delta_{pq})$. In the variable $v$, the remaining polynomial is
$vP_\perp(\sqrt{v^2-4pq})$. Multiplying it by $r_{pq}$ gives (2) exactly. The opposite pole follows by reflection. The Gaussian supplies the phase
$$
 e^{-4A pq}=e^{2\pi i n_\alpha pq\tau}.
$$
The rational difference after multiplying by $P$ has no unshifted poles, since every spectator denominator in (10) cancels. At a generic shifted divisor the principal parts agree by (2). At fixed charge sum over the root lines. After removing the known Coulomb-independent terms, the result is an alternating polynomial of degree strictly smaller than $\deg P$. Indeed (10) decreases under generic common scaling and the new rational coefficient decreases by two powers. Every alternating polynomial is divisible by $P$, proving zero. This step uses the **sum** of the lines. A single line may leave a polynomial.

## The scalar subtraction

For $f(s)=s e^{-A s^2}$ one has $Jf=-(\log A)f$ by the exponential integral, with the logarithm on the right half-plane. For higher odd powers differentiate this identity in $A$. All terms other than $-(\log A)f$ lose at least two polynomial degrees. Summing the lower terms on the bare hemisphere over each orbit gives an alternating polynomial of degree below $\deg P$ after removal of the common Gaussian, hence zero. The subtraction in (1) therefore changes only the scalar. It makes the Fourier statement hold on a larger test space.

## Poles and convergence

Use finite sums of odd functions made from polynomials times $\exp(-A s^2+b s)$, $\Re A>0$, with arbitrary complex $b$. This space is preserved by opposite imaginary shifts averaged together, by multiplication by $\cosh(\pi s)$ and by Fourier transformation. On every fixed horizontal strip the terms of (1) away from their poles have Gaussian decay in the real direction. For the positive pairs the shifted argument has bounded imaginary part and the exponential has an additional factor bounded by a constant times $e^{-c pq}$ for some $c>0$. The subtracted integral at zero converges by analyticity. These bounds also hold after a finite number of derivatives on smaller strips. They allow the contour moves and absolute summations used below.

In particular the first upper pole comes solely from the Barnes determinant:
$$
 (Lf)(s)=\frac{f(i)}{(s-i)^2}+\frac{f'(i)}{s-i}
 +\text{a holomorphic function near }i .
$$
At the lower pole the double coefficient changes sign and the simple one is unchanged. At a general positive integer $h$, the two coefficients are
$$
 \sum_{\substack{d=-h,-h+2,\ldots,h\\\mathrm{divisor\ differences}}}^{\prime}
 d f(i d),\qquad
 \sum_{\substack{d=-h,-h+2,\ldots,h\\\mathrm{divisor\ differences}}}^{\prime}
 h f'(i d),
$$
where the prime gives half weight to each endpoint. The endpoints come from $G$, the interior from $p+q=h$. This follows by expanding (1) on an arbitrary odd function and also verifies the two coefficients in (2).
