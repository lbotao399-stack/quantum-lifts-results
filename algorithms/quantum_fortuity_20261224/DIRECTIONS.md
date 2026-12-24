# The class selected by a superpotential deformation

[The four-colour polynomial](CUBIC.md) · [Two-loop relation at three colours](RELATION.md) · [Orders on curves](ARCS.md) · [Exact ranks](directions.py)

## The four initial states

At the enhanced $\mathcal N=4$ point $q=1,h=0$ the polynomial $U_+$ is zero. Its first nonzero coefficients specify **four independent classes**. For $a=1-q$ write
$$
 U_+(1-a,h)=a^3 U_0+a^2h U_1+ah^2U_2+h^3 U_3
                     +\text{terms of total degree four}.
$$
Here $U_i$ are the coefficients of the [explicit table](CUBIC.md#the-operator), including its phases. They all have level 11 in the row $(4,0;1,0)_4$ of [the charge convention](LEIGH.md#counting-the-full-spin-sector). We keep the charges preserved by the deformation, allowing distinct flavour weights at the enhanced point. The subscripts in this expansion count powers of the superpotential parameter $h$, unrelated to the loop variable $\hbar$.

Take the space of universal words with colour parameter four, before imposing trace identities. All four coefficients are closed there at the enhanced point, by the homogeneous terms of degree three in the variation. Their one-loop terms vanish separately. Every higher term has negative scalar degree. The incoming rank on this row is 22 and becomes 26 after adjoining the four columns. There is no incoming positive loop shift. All four states are monotone there, including after evaluation in four colours.

## The missing equation

Vary $(a,h)$ in a fixed nonzero direction. Write $F_a,F_h$ for the coefficients of $a,h$ in the classical differential, and take brackets in its cohomology at the enhanced point. Use the following four target classes in the universal words,
$$
 -[F_a U_1],\qquad -[F_a U_2],\qquad -[F_a U_3],\qquad
 -6i[C_Y-C_Z].
$$
The last entry is the difference of the [two polarized characteristic identities](CUBIC.md#what-makes-it-closed). In this order the first obstruction to extending $U_0,U_1,U_2,U_3$ in the superpotential parameters is
$$
 \boxed{\begin{pmatrix}
 h&-a&0&0\\
 0&h&-a&0\\
 0&0&h&-a\\
 h&0&0&h
 \end{pmatrix}},
 \qquad \det=h(a^3+h^3).
$$
Indeed the degree-four term of $Q_0U_+$ is $-6ih(a^3+h^3)(C_Y-C_Z)$. The variation of the quartic terms of $U_+$ by the undeformed differential is a boundary. Matching the five coefficients gives the four columns. The independence check uses all 87 incoming words. The last two columns of the table give the ranks after adjoining the first three and then all four target classes.

| Target space | Rank of boundaries and identities | With the first three | With all four |
|---|---:|---:|---:|
| Universal, colour parameter four | 29 | 32 | 33 |
| Four-colour quotient | 34 | 37 | 37 |

These ranks are computed by [integer elimination](directions.py), including a check that all five polynomial discrepancies are already in the 29-dimensional boundary space. The universal test at colour four is equivalent in this row to a test at any $N\ge5$ with the trace weights $(4/N)^k$ for $k$ traces. The [classical split](TRACE.md#a-failure-of-naive-deletion) intertwines these weights, and no length-five relation occurs there. The one-loop cancellations for this particular polynomial hold separately on each trace profile.

In four colours only the last row disappears. The first three rows have rank three in every nonzero direction, since their outer minors include $h^3$ and $-a^3$. Their kernel is exactly
$$
 \langle (a^3,a^2h,ah^2,h^3)^t\rangle .
$$
The superscript denotes transpose. Along the line with coordinates $(1-q,h)=(t a,t h)$ the polynomial $U_+(1-ta,th)/t^3$ is regular and realizes that kernel to every order. For $h(a^3+h^3)\ne0$ the same initial vector has no continuation in universal words already at first order, even with an arbitrary first correction. For $h(a^3+h^3)=0$ the last equation imposes no further condition on the kernel and the same formula continues universally. The variation is an obstruction for the superpotential, distinct from the induced loop differential $d_1$.

## A primitive monotone can become fortuitous

Project at the enhanced point onto commuting scalar matrices and their first plus jets. Take each equal to an independent scalar variable times the same traceless diagonal matrix. Read twice the coefficient of $X^2(\partial Y)Z$ minus the coefficient of $X(\partial X)YZ$ in those variables, where $\partial=\partial_{+\dot+}$. Then take four times the answer for $\operatorname{diag}(1,-1,0,0)$ minus the answer for $\operatorname{diag}(1,-1,1,-1)$.

The test kills classical boundaries since all commutators vanish. It kills translations because differentiating $X^2YZ$ gives the two coefficients in ratio $1:2$. Every double trace has colour factor $4\cdot 2^2-4^2=0$. Only length splits $2+2$ can contribute to this zero-minus row, even with Laurent coefficients. The single-trace colour factor is $4\cdot2-4=4$. Reading the table gives
$$
 (U_0,U_1,U_2,U_3)\longmapsto(-96,0,0,-96).
$$
Thus the direction selected above is already independent of proper products and translations at the enhanced point whenever $a^3+h^3\ne0$. The rank of incoming columns, all double traces and translations increases from 60 to 61 on adjoining the four initial states. When $a^3+h^3=0$ the [current identity](CUBIC.md#restored-currents) expresses the leading row entirely in current products. These three distinct cubic directions are independent and exhaust the kernel of this linear test on the four classes.

For a smooth direction with $h(a^3+h^3)\ne0$ the same primitive state therefore changes from extendible to fortuitous. The word “primitive” here excludes proper products and spacetime translations. It does not exclude supercharge descendants. On the line $h=0$, $a\ne0$, the limiting class is also primitive, yet at every nonzero point it becomes a current product modulo translations. The boundary formula on that line has a coefficient $a^2$ before division by the third power. A relation that is singular in the deformation parameter need not give a relation between the limiting states.
