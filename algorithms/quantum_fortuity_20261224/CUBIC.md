# Four colours and the singular cubic

[Meaning and counts](LEIGH.md) · [First obstruction matrix](DIRECTIONS.md) · [Exact calculation](cayley.py) · [Trace complex](leigh.py)

## The operator

Use $X,Y,Z$ as in [the superpotential](LEIGH.md). Put $L=\partial_{+\dot+}c$ for the differentiated ghost. Use $A,B,C$ for the **trace duals** of the three fermions. For example $\operatorname{Tr}(A\,\delta X)=\beta^i\delta\gamma_i$ in the first flavour, so the defining form $\operatorname{Tr}(t_I t_J)=\delta_{IJ}/2$ is unchanged. In the geometric gauge convention $Q_0c=-ic^2$. With undifferentiated ghost terms cancelled inside traces,
$$
 \begin{aligned}
 Q_0 L&=0,\qquad Q_0\partial_{+\dot+}X=-i[L,X],\\
 Q_0 A&=-F_X+\tfrac14\operatorname{Tr}(F_X)\,1,\qquad F_X=YZ-qZY+hX^2 .
 \end{aligned}
$$
The other two lines for matter are cyclic. The gauge part follows from $Q_0\gamma_i=i\gamma_j(t_I)^j{}_i c^I$ using the adjoint pairing. The $F$ term is the negative variation of $\bar W$. This specifies the phases independently of the earlier coupling convention in [Li, Liu and Chang, (2.5)](https://arxiv.org/abs/2611.24160).

Here is the coefficient table for $U_+$. In the word column lowercase denotes one plus derivative, each uninterrupted word is one trace, and spaces separate factors in the printed order. A comma starts another term carrying the same coefficient. Write $D=(1-q)^3+h^3$. Multiply **each term with a fermion $A,B,C$ by $i$** in addition to the printed scalar. This instruction uses the matter fermion, excluding $L$. It implements the two displayed phases in the rational coefficient table.

| Coefficient | Words |
|---|---|
| $-24qD$ | `XXZy`, `XXzY`, `XxZY` |
| $6D$ | `XY Xz`, `XZ CL` |
| $-6D$ | `XY BL` |
| $18hD$ | `XYYy` |
| $12hD$ | `XYyY` |
| $6qD$ | `Xy XZ` |
| $-3hD$ | `Xy YY` |
| $6hD$ | `XyYY` |
| $-18hD$ | `XZZz` |
| $-12hD$ | `XZzZ` |
| $-24D$ | `XZCL` |
| $3hD$ | `Xz ZZ` |
| $-6hD$ | `XzZZ` |
| $-6h^3$ | `XB YL` |
| $24D$ | `XBYL` |
| $6h^3$ | `XC ZL` |
| $2D$ | `XL YB` |
| $-2D$ | `XL ZC` |
| $-6h^2(1-q)$ | `YA ZL`, `YL ZA` |
| $-6h(1-q)^2$ | `YC YL` |
| $6h(1-q)^2$ | `ZB ZL` |

The rational split in the code removes common factors by diagonal scalings on the complex. In detail, insert one $i$ per trace-dual matter fermion and one $i$ per trace-dual gauge antifield, leaving the other letters unchanged. The physical $Q_0$ on that column is $-i$ times the resulting row scaling of the split. This follows also for the gauge antifield since its trace dual has matter variation $-i[\gamma,\beta]$ summed over the three corresponding flavours, with $\beta$ in the trace dual. No rescaling of the invariant form or superpotential is used.

## What makes it closed

For a scalar matrix $M$ let $C_Y$ be the linear coefficient in $u$ of
$$
 \operatorname{Tr}\!\left[L\left(M^4-\tfrac12\operatorname{Tr}(M^2)M^2
                    -\tfrac13\operatorname{Tr}(M^3)M\right)\right],
 \qquad M=Y+uX .
$$
Replace $Y$ by $Z$ for $C_Z$. In the universal trace space with the projection denominator set to four,
$$
 Q_0 U_+=-6i hD(C_Y-C_Z).
$$
This is an identity in words, verified **before** imposing any dimension-four relations. The two polarizations are Cayley–Hamilton for a traceless four by four matrix, contracted against the traceless $L$. Thus both vanish at four colours. In the universal space they are distinct nonzero polynomials.

Only a scalar and its complementary matter fermion can contract at order one. Each cubic vertex must leave one ghost, so both vertices are gauge vertices. In the [Konishi kernel (8.7)](https://arxiv.org/abs/2611.24160) the two input colour slots are symmetric since the antisymmetric spin pairing contracts two odd outputs. Their coefficient is the same for the three flavours. The eight matched pairs in the table cancel already as tensors. The terms with `XY BL`, `XZ CL` cancel after contraction, as do `XZCL`, `XBYL` and `XL YB`, `XL ZC`. The two remaining terms are `YC YL`, `ZB ZL`. The check replaces the matched slots by two arbitrary even matrices and symmetrizes, with the sign of removing the odd letter. Hence
$$
 Q_1 U_+=0,\qquad Q_{r\ge2}U_+=0
$$
where the second statement uses $4-3r<0$. [cayley.py](cayley.py) verifies both polynomial cancellations and the antisymmetric derivative on a five by five rational grid. The degree in each variable is at most four, so interpolation is exact.

Suppose $hD\ne0$. In the row with no minus dot there is no incoming positive shift. There is no four-letter trace identity at four colours. Consequently the variation of that row in universal words is unchanged by adding a finite boundary, since its primitive has only three letters and $Q_0^2=0$ before finite evaluation. Changing a colour family by a multiple of $z-4$ also has zero variation after specialization. A Laurent family of universal cycles could only give a universally closed row there, at every coefficient. The same holds for a product of two length-two cycles and a derivative of a scalar word, as their closure never needs five-letter identities. This proves both failures of extension in [the criterion](LEIGH.md).

## Why the polynomial factor is necessary

Set $a=1-q$. Common nonzero zeros of the three commuting equations
$$
 a Y Z+hX^2=a Z X+hY^2=a X Y+hZ^2=0
$$
exist precisely when $h(a^3+h^3)=0$. At $h\ne0$ all three variables must be nonzero, and multiplying the equations in the form $hX^2=-aYZ$ and its cyclic copies gives the cubic factor. Its sufficiency follows from the lines below.

In fact every polynomial $f(q,h)$ such that $f(C_Y-C_Z)$ is $Q_0$-exact in the universal words with denominator four is a multiple of $hD$. Test the polynomial on five diagonal entries without imposing the four-colour identity. Take the disjoint blocks $P=\operatorname{diag}(1,-1)$ and $S=\operatorname{diag}(1,1,-2)$ extended by zeros, and $L=P$ times an odd variable. Drop that variable when reading coefficients. Set all other jets and fermions to zero.

* At $h=0$, take $X=P,Y=S,Z=0$. All three $F$ terms vanish and $C_Y-C_Z=4$.
* At $D=0$, $h\ne0$, let $\xi=-h/a$ and take a primitive cube root $\omega$ of unity. Put
  $$
   X=P+S,\qquad Y=P+\omega S,\qquad Z=\xi(P+\omega^2 S).
  $$
  Here $\xi^3=1$. Again the three $F$ terms vanish and $C_Y-C_Z=12(\omega^2-\omega)$.

All incoming variations vanish on both evaluations. This argument works with the projection denominator kept at four since the unprojected $F$ terms are zero. Thus $f$ vanishes on four distinct lines, forcing divisibility by their reduced product. The displayed $U_+$ attains the bound. These are tests on polynomial words, with no identification of five-colour and four-colour states.

## Restored currents

For $h=0$ define $J=\operatorname{Tr}(YB-ZC)$. This is the current of the opposite phase rotations of $Y,Z$. Its two $Q_1$ contractions cancel. Write $\partial$ for $\partial_{+\dot+}$. Modulo a specified classical boundary the leading row is
$$
\begin{aligned}
 U_+={}&2i a^3\operatorname{Tr}(XL)J\\
 &+6a^3\big(
 \operatorname{Tr}(X^2)\partial\operatorname{Tr}(YZ)
 +\operatorname{Tr}(X\partial X)\operatorname{Tr}(YZ)\\
 &\hspace{38pt}-\partial\operatorname{Tr}(XY)\operatorname{Tr}(XZ)
 -q\operatorname{Tr}(XY)\partial\operatorname{Tr}(XZ)\big)
 \pmod{\operatorname{im}Q_0}.
\end{aligned}
$$
The function `singular_cubic()` gives and verifies the boundary polynomial. For $D=0$ and $h\ne0$, let $s=a/h$. The currents
$$
 J_Y=\operatorname{Tr}(XB-sZA+s^2YC),\qquad
 J_Z=\operatorname{Tr}(-XC+sYA-s^2ZB)
$$
have classical variations $-h(1+s^3)\operatorname{Tr}(XY^2)$ and $h(1+s^3)\operatorname{Tr}(XZ^2)$ respectively. Their flavours exclude matched contractions. On $1+s^3=0$ the table gives exactly
$$
 U_+=-6ih^3\big(J_Y\operatorname{Tr}(YL)+J_Z\operatorname{Tr}(ZL)\big).
$$
These are genuine currents of the cubic since their variations vanish as polynomials. Replace the products in these formulas by their marked lifts and subtract the full differential of the indicated primitive. The possible residual row has one scalar slot and is always generated by a translation as [computed at level 11](LEIGH.md#counting-the-full-spin-sector). Subtract that translation and its boundary. The grading allows no further row. Thus the equalities give membership in actual quantum products and translations, including at special couplings.

To check nonvanishing at four colours repeat the two diagonal tests with $S=\operatorname{diag}(1,-1)$ on the second pair of colours. Put $L=P\ell$, $B=S\eta$ for independent odd variables $\ell,\eta$. All other jets and fermions vanish. These values kill incoming variations and scalar translations. The first case yields $8i a^3\ell\eta$. The second gives $-24ih^3(1-\omega^2)\eta\ell$. Both are nonzero on their respective punctured lines. The origin $q=1,h=0$ gives the zero representative.
