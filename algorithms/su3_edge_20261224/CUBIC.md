# Why the direct action cannot be dropped

[Degree-eight product](README.md) · [Polynomial and colour checks](dressing.py) · [Ordered paths](../su3_lower_20261224/DIRECT.md#an-isolated-component)

Let $f=x_{123}$ be the field strength, and fix the first scalar $\Phi=x_1$ on a regular diagonal with distinct real entries. It suffices to work on the conjugates of such scalars, which are Zariski dense. Use the fundamental trace throughout. The proof is coefficientwise in the exterior letters.

## Highest field-strength degree

Write $p=\operatorname{Tr}\Phi^2/2$, $q=\operatorname{Tr}\Phi^3/3$ and $\Delta=4p^3-27q^2$. The linear field-strength terms of $D_2,D_3$ are
$$
 A=\operatorname{Tr}(\Phi f),\qquad B=\operatorname{Tr}(\Phi^2 f).
$$
The other terms of the [dressing](README.md#the-dressing) have at most one field strength in total. With $u$ the diagonal part of $f$, its quadratic part is exactly
$$
 \frac p3 B^2-qAB+\frac{p^2}{9}A^2
   =\frac{\Delta}{18}\operatorname{Tr}u^2 .
$$
Indeed the trace Gram matrix of $\Phi,\Phi^2-\tfrac23p\,\mathbf1$ has rows $(2p,3q)$ and $(3q,2p^2/3)$. Its determinant is $\Delta/3$, and its adjugate divided by six gives the displayed quadratic. These matrices span the traceless diagonals. This equality also follows by the [direct eigenvalue expansion](dressing.py).

Let $V$ be any [undressed input](README.md#the-input-and-the-two-images) with the stipulated primary coefficient. At excitation $m$ it contains $t^{k-4}O_m$, with $k-4\ge 2+4m$. At equality the [extension](EXTENSION.md) permits an additional term. Keeping only undifferentiated central scalars in that term gives
$$
 t^2(2t w)^{2m} O_0
$$
up to the initial constant. Its central power $2+2m$ is smaller. Thus the displayed primary is present in every representative after extracting that coefficient in block cohomology. It requires a positive power of $f$. At $m\ge2$ this follows from the excess $2m-2$ of its total flavour count over twice its length. For $m=1$ a word without $f$ would use all nine simple two-index fermions and their top exterior product is not closed, by the [independent split argument](../su3_lower_20261224/DIRECT.md#why-it-is-nonzero-on-every-displayed-product). Restriction does not introduce a field strength into a word without one.

Consequently the leading part in $f$ of the product is a nonzero scalar times $\operatorname{Tr}(u^2)V_d(f)$ on some exterior coefficient, with $V_d$ homogeneous of degree $d\ge1$ in $f$.

## The cubic on a Cartan quadratic times a polynomial

Use $R_H A=[A,H]$. The [isolated double-plus ghost and double-minus field strength](../su3_lower_20261224/DIRECT.md#an-isolated-component) give the constant-coefficient cubic with trace symbol $-\tfrac23 R_H^3$. Splitting the double-plus ghost tests this operator on brackets, which span the colour algebra. No other ordered terms contribute to that component. We show it is nonzero on the leading part just found.

Write $f=u+v$ with $v$ off-diagonal. Take the least degree $s$ of $V_d$ in the two diagonal coordinates of $u$. First suppose $s\ge1$. The least possible output degree in $u$ is $s-1$, from the three derivatives in the diagonal plane alone. On each matrix unit $E_{ij}$ the symbol restricted to that plane is a nonzero fixed multiple of the cube of the difference of eigenvalues $i,j$. The trace-dual direction is $E_{ii}-E_{jj}$ up to sign. Set
$$
 u=x(E_{11}-E_{22})+y(E_{22}-E_{33}).
$$
A zero output would require the degree-$s+2$ polynomial in $x,y$ to be killed by
$$
 \partial_x^3,\qquad \partial_y^3,\qquad(\partial_x+\partial_y)^3 .
$$
The first two leave exponents at most two in each variable. In degree four the sole monomial $x^2y^2$ fails the third test. In degree three the common kernel is the line $xy(x-y)$. It contains no nonzero multiple of $x^2-xy+y^2=\operatorname{Tr}(u^2)/2$. This rules out all $s\ge1$.

Suppose $s=0$. Evaluate the matrix operator on a diagonal test matrix $A$ and keep diagonal polynomial degree zero in the output. The purely diagonal cubic kills $A$. The only possible contribution takes two derivatives of the quadratic and one off-diagonal derivative of the value $V_d(v)$ at $u=0$. Denote its off-diagonal trace gradient by $K$. Omitting the common nonzero cubic and differentiation factors, this is
$$
 \sum_{\substack{i=1,2\\\mathrm{trace\ orthonormal\ Cartan\ basis}}}
 R_{H_i}^2[A,K]=2[A,K].
$$
Indeed only the ordering with $R_K$ acting first survives, and every root has squared length two in the trace pairing. The [mixed-symbol test](dressing.py) uses the inverse Gram matrix of the two specified coroots and has rank six on the six off-diagonal directions. Vanishing for every $A$ forces $K=0$, impossible for the nonzero homogeneous degree-$d$ polynomial $V_d(v)$ with $d>0$.

The isolated coefficient therefore survives. Lower powers of $f$ cannot contribute to the same remaining degree because all three selected inputs are field strengths. It follows for the ordinary factored representative $U$ that
$$
 Q_0Q_2U=-Q_1^2 U\ne0.
$$
For every $Q_0X=-Q_1U$, anticommutation gives $Q_0Q_1X=Q_1^2U$. The second obstruction is closed only after including the direct contribution. This conclusion is stronger than nonvanishing of the ordered cubic as an operator, and is scoped to the specified products.
