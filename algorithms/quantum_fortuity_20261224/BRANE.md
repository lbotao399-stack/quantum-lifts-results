# A direct two-loop coefficient on the three-colour brane operator

[Two-colour result](CLOSURE.md) · [The threshold projection](THRESHOLD.md) · [Three-colour coefficient check](closure/three.py) · [A second-order state lift](PAIR.md)

Take the [6,139-term $SU(3)$ representative R-007](../../nonperturbative-lift/contributions/dot-r007-exact-input/README.md) at level 30, denoted here by $V$. It uses the highest component of [de Mello Koch et al., Eq. (2.24)](https://arxiv.org/abs/2412.08695) with the signs and trace subtractions of the linked certificate. This is a known class. The calculation below concerns the direct terms on this specified choice of polynomial. A [separate calculation](THREE.md) proves necessity at order two for every representative, including all flavour components and translations at every graviton degree.

## Survival and the obstruction to stable rank

Use $\Phi=x_1$, $f=x_{123}$ and the protected graviton
$$
 D=L_3L_2(\operatorname{Tr}\Phi^2/2)
   =\operatorname{Tr}(\Phi f)+\operatorname{Tr}(x_{13}x_{12}).
$$
For every integer $m\ge0$, the leading term $D^m V$ has
$$
 (7+2m,4+m,4+m;0,0)_{10+2m},\qquad j=30+8m .
$$
It has a completed representative by [the all-order argument](../../nonperturbative-lift/contributions/dot-r007-all-order/ALL_ORDER_PROOF.md), independently by [the full small-level calculation](../su3_window_20261221/level36/README.md) for the undressed input, and then by marked multiplication.

Restrict the undotted terms to the traceless two-colour block and the central direction $\operatorname{diag}(1,1,-2)$. Retain central coefficients $t$ for $\Phi$ and $f_{\rm c}$ for $f$, setting all other central letters to zero. The source $V$ has no field strengths. Thus the coefficient of $f_{\rm c}^m$ selects the central factor $6t f_{\rm c}$ from every graviton. The [block certificate](../../nonperturbative-lift/contributions/dot-r007-exact-input/block_witness.py) gives, in its unscaled Pauli coordinates,
$$
 [t^{m+3} f_{\rm c}^{m}]\,D^m V
 =-6^m\frac{5184i}{5}\,O_0,\qquad
 \text{classical dual pairing}=6^m\cdot31104i .
$$
Here the brackets extract the central monomial after restriction. The projected simple length is seven. Any protected product has even simple length in the zero-dot projection, including after division by powers of the loop variable. This proves fortuity for all these classes. Those with $m>0$ are products.

## A coefficient at every order

For the direct action take $r=m+2$. Use the native ordered charge and the fundamental trace in three colours. Take the output with a ghost of pure plus order $r$, then a ghost of pure minus order $r$. Test the two colours with $E_{12},E_{21}$ in that order, where $E_{ij}$ are the usual matrix units. For the remaining two fermions $\psi_1=x_{23}$ use independent exterior variables in the directions $E_{12},E_{21}$ in that order. Set the other spectator fermions and field strengths to zero and set
$$
 \Phi=\operatorname{diag}(t+h,t-h,-2t),\qquad x_2=x_3=0 .
$$
At $t=h=1/2$ the selected coefficient is
$$
 \boxed{\left.Q_r(D^m V)\right|_{\rm selected}=-360\cdot 2^r .}
$$
The first three values are $-1440,-2880,-5760$ at levels 30, 38, 46. Splitting the plus ghost and choosing two tests whose bracket is $E_{12}$ gives the same nonzero coefficient in $Q_0Q_r(D^m V)$. For instance the tests $\operatorname{diag}(1,-1,0)/2$ and $E_{12}$ suffice. At equal orders the exterior coefficient cancels the half in the split. Thus the direct term is forced for this specified leading product and every choice of lower corrections. On the completed state all induced differentials vanish.

## Reduction to 49 words

The $r+1$ active inputs must supply precisely $3r$ flavour slots. With at most $m=r-2$ field strengths available, the only possibility is all $m$ strengths and one each of $\psi_1,\psi_2,\psi_3$, where $\psi_2=-x_{13}$ and $\psi_3=x_{12}$. Every graviton thus contributes $\operatorname{Tr}(\Phi f)$. Exactly 49 source words have five first scalars and these three active fermions besides the two test fermions.

In these words take the coefficient of the five exterior variables in the order $\psi_1,\psi_2,\psi_3,\psi_1,\psi_1$, with the last two tests fixed as above. This defines a trilinear function of the first three colour matrices. The [direct expansion](closure/three.py) gives zero whenever any of those matrices is off-diagonal in this basis. It tests all $9^3$ ordered triples of matrix units, retaining the trace directions because commutators remove their contribution. On three copies of $\operatorname{diag}(-1,1,0)$ the result is
$$
 1152\,t h^2 (9t^2+h^2).
$$
Each entry is homogeneous of degree five in $t,h$, so six distinct values at $h=1$ prove the identities. The two specializations $t=h=1/2$ and $t=3/2,h=-1/2$ give $360$ and $8856$. The calculation also contracts the two internal matrix-unit edges explicitly at order two, giving $-1440,-35424$.

To insert the field strengths, use the [ordered colour rule](../su3_lower_20261224/DIRECT.md#an-isolated-component). With $R_H A=[A,H]$, successive trace contractions produce $(-1)^r$ times the ordered product of the $r+1$ operations $R_H$ tested on the first and last matrices. The first step gives $[A,H]$, every interior trace reverses that bracket, and the last trace moves the last bracket by skewness. The three active directions are diagonal by the preceding calculation and the other directions are $\Phi$. On $E_{12}$ these operations therefore commute. Their three active factors supply exactly the diagonal difference used above. Every additional factor is $-2h$.

The exterior sign of the three complementary fermions cancels the sign in $\psi_2=-x_{13}$. Each extra active $x_{123}$ gives a minus sign in the complementary extraction. Their sign $(-1)^m$ cancels $(-1)^r$ from colour. The reversal of the two ghost tests gives the same contribution after the exterior swap and the dotted sign. Multiplying the [ordered volume](../pure_jet_orders_20261205/FANS.md), the labelled paths and the divided factorials gives
$$
 \frac{(-1)^{r+1}2^{r-1}}{(r!)^3(r+1)}
 \cdot(r+1)!\cdot(r!)^2\cdot2
 \cdot(-2h)^m\cdot1152\,t h^2(9t^2+h^2).
$$
At $t=h=1/2$ this is the stated answer. The proof uses the full three-colour paths. Classical restriction alone would not establish a direct quantum coefficient.
