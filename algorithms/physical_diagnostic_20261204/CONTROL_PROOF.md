# Independent invariant-radial calculation of the protected control

The scalar is in the existing convention `Tr(T_A T_B)=delta_AB`; its eight
SU(3) colour coordinates have unit radial form. In this file `u=Tr X^2` and
`v=Tr X^3` are polynomial coordinates only. Multiplication by `u` has adjoint
the colour Laplacian, since the adjoint of multiplication by a canonical
complex scalar oscillator is differentiation in that coordinate.

The exact traceless-matrix completeness identity is

\[
\sum_{A=1}^{8}\operatorname{Tr}(T_A B)\operatorname{Tr}(T_A C)
=\operatorname{Tr}(BC)-\frac13\operatorname{Tr}B\operatorname{Tr}C.
\]

For a traceless three-by-three matrix Cayley--Hamilton gives

\[
X^3-\frac12\operatorname{Tr}(X^2)X
   -\frac13\operatorname{Tr}(X^3)\mathbf1=0,
\quad
\operatorname{Tr}(X^4)=\frac12u^2.
\]

Consequently

\[
\begin{aligned}
\sum_A(\partial_Au)^2&=4u, &\quad \sum_A\partial_A^2u&=16,\\
\sum_A\partial_Au\partial_Av&=6v,
&\sum_A\partial_A^2v&=0,\\
\sum_A(\partial_Av)^2
 &=9\left(\operatorname{Tr}X^4-\frac13u^2\right)
 =\frac32u^2.
\end{aligned}
\]

The complete invariant radial differentiation rule is therefore

\[
\sum_A\partial_A^2 f(u,v)
=4u\,\partial_u^2 f+12v\,\partial_u\partial_v f
 +\frac32u^2\,\partial_v^2 f+16\,\partial_u f.
\]

There is no colour-matrix import or reuse of the Wick implementation in this
calculation. It gives explicitly

\[
\begin{aligned}
\sum_A\partial_A^2u^3&=4u(6u)+16(3u^2)=72u^2,\\
\sum_A\partial_A^2v^2&=\tfrac32u^2(2)=3u^2,\\
\sum_A\partial_A^2u^4&=4u(12u^2)+16(4u^3)=112u^3,\\
\sum_A\partial_A^2(uv^2)
 &=12v(2v)+\tfrac32u^2(2u)+16v^2
 =40v^2+3u^3.
\end{aligned}
\]

Thus the intrinsic multiplication-adjoint matrix in the ordered basis
`(u^3,v^2)` is exactly `[[112,3],[0,40]]`.

## Independent physical form

Repeated radial differentiation gives

\[
\|u^3\|^2=4^3\,3!\,(4\cdot5\cdot6)=46080,
\]

\[
\langle u^3,v^2\rangle
=3\,(4(8+2))\,(2\cdot8)=1920.
\]

For the remaining entry write the symmetric cubic colour tensor as
`t_ABC=Tr(T_(A T_B T_C))`. The same colour completeness identity gives

\[
\sum_{A,B,C}t_{ABC}t_{ABC}=\frac{20}{3},\qquad
\sum_{C,D}t_{ACD}t_{BCD}=\frac56\delta_{AB}.
\]

Explicitly, use
`t_ACD=Tr({T_A,T_C}T_D)/2`,
`sum_C T_C B T_C=Tr(B) 1-B/3`, and
`sum_C T_C^2=(8/3)1`. Summing the `D` index first gives

\[
\begin{aligned}
\sum_{C,D}t_{ACD}t_{BCD}
&=\frac14\sum_C\left[
 \operatorname{Tr}\bigl(\{T_A,T_C\}\{T_B,T_C\}\bigr)
 -\frac13\operatorname{Tr}\{T_A,T_C\}
           \operatorname{Tr}\{T_B,T_C\}\right]\\
&=\frac14\left[
 -\frac13\delta_{AB}+\frac83\delta_{AB}
 +\frac83\delta_{AB}-\frac13\delta_{AB}
 -\frac43\delta_{AB}\right]
=\frac56\delta_{AB}.
\end{aligned}
\]

Taking `A=B` and summing the eight colours gives `8*(5/6)=20/3`.

In the norm of the square of the cubic, let `k` contractions join the first
bra cubic to the first ket cubic. The four possible values are `k=0,1,2,3`.
Every bijection is counted by

\[
\frac{(3!)^4}{(k!)^2((3-k)!)^2}
=36,324,324,36.
\]

The total is `36+324+324+36=720=6!`, so no pairing is omitted. For `k=0,3`
the colour contraction is `(20/3)^2=400/9`. For `k=1,2`, contracting the two
shared tensor indices first gives `8(5/6)^2=50/9`. Hence

\[
\|v^2\|^2
=72\frac{400}{9}+648\frac{50}{9}
=3200+3600=6800.
\]

Applying multiplication and its radial adjoint now gives every target entry:

\[
\begin{aligned}
\|u^4\|^2&=112\cdot46080=5160960,\\
\langle u^4,uv^2\rangle
 &=3\cdot46080+40\cdot1920=215040,\\
\|uv^2\|^2&=3\cdot1920+40\cdot6800=277760.
\end{aligned}
\]

The source determinant is `309657600>0` and its first leading minor is
`46080>0`; the source radial form is positive. Both eigenvalues of the
intrinsic observable are positive. The characteristic polynomial is

\[
(x-40)(x-112)=x^2-152x+4480.
\]

The degree counts are exact: `2a+3b=6` has the two solutions `(3,0),(0,2)`;
`2a+3b=8` has the two solutions `(4,0),(1,2)`. The invariant-theory statement
is the one-matrix SU(3) conjugation theorem, here obtained directly by the
three eigenvalues with zero sum and their elementary symmetric polynomials.
Thus the control has both complete invariant spaces, not two selected
vectors from a larger protected block.

`check_radial_algebra.py` checks these rational identities and compares only
the final results with the independently generated Wick receipt.
