# A contour formula at every integer pairing

[Composition](SCREENING.md) · [Unitary fixed points](FIXED.md) · [First discrepancy](CUBIC.md)

Fix the perpendicular weight and one root. Take a reflected pair with axial factor $\cosh(n\pi s)$ of positive integer frequency $n$. With $F_j(z)=f(z+ij/2)g(z-ij/2)$, set
$$
 H_n(z)=-\pi^2/\sinh^2(\pi(z+in/2)),\qquad
 B_n(z)=\sum_{\substack{j=n,n-2,\ldots,2-n\\\mathrm{screened\ shifts}}} F_j(z).
$$
The exact composed contribution [beyond the two real-axis pole integrals](SCREENING.md#composition-at-one-insertion) is
$$
 E_n(f,g)=
 \sum_{\substack{l=-(n-1)/2,\ldots,(n-1)/2\\\mathrm{contours,\ step\ one}}}
 \int_{\mathbb R+i l} H_n(z) B_n(z)\,dz.
 \tag{12}
$$
No contour in (12) passes through a pole. The two real-axis pole integrals here are $M_{T_n}(f,g)$, with all shifts on the bare arguments. These formulas require no finite-part prescription.

## Derivation

Let $P_n$ be the Chebyshev polynomial with $P_n(\cosh t)=\cosh(nt)$. In the composition formula (8) the two arguments of $E_1$ receive the divided difference $(P_n(X)-P_n(Y))/(X-Y)$, with $X,Y$ acting as $T$ on the first and second arguments. This follows on monomials by telescoping. Replace $X,Y$ by $(u+u^{-1})/2,(v+v^{-1})/2$, with $u,v$ the respective shifts by $i$. Then the quotient is
$$
 \left(\sum_{l\in S_n}(uv)^l\right)
 \left(\sum_{k\in S_n}(u/v)^k\right),\qquad
 S_n=\{-(n-1)/2,\ldots,(n-1)/2\}
$$
by two finite geometric series, with unit step in $S_n$. The combined powers of each shift are integers. In $E_1$ the arguments now have common centre $z=x+i l$ and difference $i(1+2k)$. Periodicity gives $H_1(x)=H_n(z)$. This proves (12).

## Conversion to a common midpoint

The following explicit correction makes it possible to use a single real integral. Take the symmetric finite part if a pole lies on it. For the equator the midpoint expression is $n\int H_n B_n$. Add
$$
 2\pi i
 \sum_{\substack{0<l<n/2,\ l-n/2\in\mathbb Z\\\mathrm{crossed\ equator\ poles}}}
 (n/2-l)[B_n'(i l)-B_n'(-i l)] .
 \tag{13}
$$
There are $n/2-l$ upper contours above $i l$ and the same number of lower ones below $-i l$. Each double coefficient is $-1$. If $n$ is even the opposite half residues at zero cancel.

For the pole response the midpoint integral has integrand
$$
 (Lf)(z+in/2)g(z-in/2)+f(z+in/2)(Lg)(z-in/2).
$$
Add the following term to that integral:
$$
\begin{aligned}
 2\pi i\!
 \sum_{\substack{1\le h\le n/2,\ h\in\mathbb Z\\\mathrm{crossed\ hemisphere\ poles}}}^{*}
 \sum_{\substack{d=-h,-h+2,\ldots,h\\\mathrm{divisor\ differences}}}^{\prime}
 \big\{&
 h[f'(id)g(i(h-n))-f(i(n-h))g'(id)]\\
 &+d[f(id)g'(i(h-n))+f'(i(n-h))g(id)]\big\}.
\end{aligned}
\tag{14}
$$
The star gives half weight only for $h=n/2$. The prime gives half weight at either end of the inner sum. Indeed move the first contour from $\mathbb R-in/2$ upwards and the second from $\mathbb R+in/2$ downwards, using the [two principal coefficients](ROOT.md#poles-and-convergence). This yields (14), including the derivative of the other factor at a double pole. For $n=1,2$ the sum of (13) and (14) vanishes. At $n=3$ it is the last term of [equation (9)](CUBIC.md#the-third-shift). For large $n$ the separated real integrals can have uncanceled divergences. Equations (12) and the unrearranged $M_{T_n}$ avoid this issue altogether.

## Comparison to screening before contour deformation

Write $m_n$ for the multiplicity of a given weight of pairing $n\ge0$ at fixed perpendicular component. At a real midpoint, the total coefficient of $H_n$ per weight obtained from (12) is
$$
 n m_n+2\!
 \sum_{\substack{k>n,\ k-n\in2\mathbb Z\\\mathrm{higher\ pairings}}} k m_k.
 \tag{15}
$$
For $k>0$ there are two reflected weights, contributing $2m_k E_k$. At any lower positive pairing the two orientations in $B_k$ coincide after integration. At zero there is just one orientation and one weight. This gives (15) in both cases.

Independently, fix a sequence of unitary columns in [the fixed-point problem](FIXED.md), and forget which of two colours was used at each of the $b$ steps containing exactly one. With the other colours fixed this preserves the perpendicular weight. All $2^b$ choices occur. For this group of paths, $m_n=\binom b{(b-n)/2}$ on the allowed parities and vanishes otherwise. Then
$$
 (b-n)m_n=(b+n+2)m_{n+2}
$$
implies by telescoping that (15) is precisely $b m_n$. This is the exponent count in (11) after the second mass derivative. Sum over all families of paths. Thus the fixed-point measure supplies the full midpoint **coefficient**, independently of the contour corrections (13) and (14).

For sequences of minuscule weights in another root system use the same partition into paths. Each nonzero step has pairing $\pm1$. Reflecting this step changes only its sign along the root and preserves its orbit. This proves the same identity for the composed minuscule prescription. No separate moduli-space computation for a single higher singularity in those groups is assumed.
