# A nonzero contour residue for three insertions in SU(3)

[Question](../SCREENING_TEST.md) · [Two insertions](SCREENING.md) · [Direct computation](CHECKS.md)

At pairing three, the root contribution from composition differs from moving every integral to the final midpoint **without residues**. The difference survives the full weight sum. This distinction matters when using a product of shift operators. Compare the contour assumption preceding (8.31) of [Gomis, Okuda and Pestun](https://arxiv.org/abs/1105.2568). We compute the two prescriptions separately. This test cannot determine by itself which contour a microscopic path integral at coincident defects selects.

## The third shift

Use the notation of [the composition rule](SCREENING.md#composition-at-one-insertion). Since $W_3=4W^3-3W$,
$$
\begin{aligned}
 E_3(f,g)
 &=4[E_1(T^2 f,g)+E_1(Tf,Tg)+E_1(f,T^2g)]-3E_1(f,g)\\
 &=\sum_{\substack{l=-1,0,1\\\mathrm{shifted\ contours}}}
 \int_{\mathbb R+i l} H(z)[F_3(z)+2F_1(z)]\,dz .
\end{aligned}
$$
In the last line use $H(z+i)=H(z)$ and real reflection to replace the opposite orientation of the unit shift. For a holomorphic factor $F$ the upper and lower contours together differ from two real contours by
$$
 2\pi i\,[F'(i/2)-F'(-i/2)],
$$
because the double coefficient of $H$ at either crossed pole is $-1$.

The polar contributions from moving $M_{T_3}$ to its midpoint cross $i$ in $Lf$ and $-i$ in $Lg$. By the [first pole formula](ROOT.md#poles-and-convergence), they sum to
$$
 2\pi i[-f'(i)g(2i)+f(i)g'(2i)-f(2i)g'(i)+f'(2i)g(i)].
$$
This cancels exactly the $F_3$ residue. The $2F_1$ residue remains. Thus the transformed electric response equals the midpoint pole response plus
$$
 3\int_{\mathbb R} H(z)[F_3(z)+2F_1(z)]\,dz
 \quad+\quad 4\pi i[f'(0)g(i)+f(i)g'(0)] .
 \tag{9}
$$
The midpoint equator already includes screening to pairing one. All its denominators are regular on the real axis in this calculation. The final term is a separate contour contribution.

## The complete three-colour sum

Take the electric character $(\operatorname{Tr}_{\mathbf 3}e^{2\pi a})^3$ and the dual magnetic group $PSU(3)$ with its pure magnetic choice of line lattice. Take $\tau$ purely imaginary on the magnetic side and put $y=\pi\Im\tau>0$. The dual coupling is $-1/\tau$. Let $h_i$ be the defining weights, obtained by subtracting the mean from each coordinate unit vector. All 27 ordered paths give

| Charge | Orbit size | Multiplicity per weight | Maximum absolute root pairing |
|---|---:|---:|---:|
| $3h_i$ | 3 | 1 | 3 |
| $2h_i+h_j=h_i-h_k$ for distinct $i,j,k$ | 6 | 3 | 2 |
| $0$ | 1 | 6 | 0 |

Only the first row contributes the last term in (9). For each of the three positive roots there are two such extremal weights with opposite pairing. The other weights have at most the double shift, for which there is [no extra contour term](SCREENING.md#the-first-screening-term). In particular a unit coefficient elsewhere cannot cancel the third-shift residue. The ordinary equator at pairing one from the lower weights must still be included.

Choose the root $e_1-e_2$ and the shift $3h_1=(2,-1,-1)$. With real variables $s,r$ write
$$
 a=(r+s/2,r-s/2,-2r),\quad |a|^2=s^2/2+6r^2,\quad
 P(a)=s(9r^2-s^2/4).
$$
The perpendicular midpoint shifts are $r_\pm=r\pm i/4$. The two functions in (9) are
$$
 f(s)=s(9r_+^2-s^2/4)e^{-y(s^2+12r_+^2)/2},\qquad
 g(s)=s(9r_-^2-s^2/4)e^{-y(s^2+12r_-^2)/2}.
$$
The perpendicular contour shift is entire here. Use $ds\,dr$ throughout, dropping the same constant Jacobian from all integrals. The residue for one weight and root is
$$
 -8\pi e^{5y/4}\int_{\mathbb R}e^{-12yr^2}
 \left[81(r^2+1/16)^2+\tfrac94(r^2-1/16)\right]dr.
$$
The normalized Gaussian integral of the bracket is $45/256+33/(64y)+27/(64y^2)$. The vacuum is
$$
 Z_0=\sqrt{\pi/y}\sqrt{\pi/(12y)}\,\frac3{16y^3}.
$$
Multiplying by six and dividing by $Z_0$ gives the missing **unnormalized line response in vacuum units**
$$
 -\sqrt{\pi}\,y^{3/2}\,e^{5y/4}(45 y^2+132 y+108).
 \tag{10}
$$

## Normalization and sign

For a fixed magnetic weight $v$, integrate $P(a+i v/2)P(a-i v/2)$ against the real Gaussian and multiply by $e^{y|v|^2/2}$. Dividing by the vacuum gives the following bare expectation for the entire electric cube at the dual point:
$$
 D(y)=3 e^{3y}(1+9y+27y^2/2)
       +18 e^y(1+3y+3y^2/2+y^3/3)+6 .
$$
Multiplying the defining trace by a constant changes the numerator and denominator in the same way. For $\partial_m^2\log\langle\text{line}\rangle$ the vacuum response cancels in the difference. Therefore
$$
 I_{\rm electric}(-1/\tau)-I_{\rm midpoint}(\tau)
   =-\frac{\sqrt{\pi}\,y^{3/2}e^{5y/4}(45y^2+132y+108)}{D(y)}
   <0
   \qquad(y>0).
$$
The composition prescription includes (10) and has zero discrepancy. The difference decays with exponential factor $e^{-7y/4}$ at weak magnetic coupling, distinct from the ordinary bulk instanton factors $e^{-2ky}$ at integer charge $k$. It arises when deforming contours in a defect integral. There is no inference of a new bulk instanton or of a nonperturbative local supercharge differential.
