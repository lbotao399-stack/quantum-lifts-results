# When the direct higher operation is forced

[Examples](README.md) · [Two-scalar transfer](PLANES.md) · [Coefficient replay](direct.py)

Use the [relative ordered operations](../n4_d2_20261219/WARD.md#the-ordered-integral) and the [orthogonal terminal conventions](../so_d4_20261220/PROOF.md#terminal-complex). Write $x_I$ for the undotted letter of flavour set $I$, $\Phi=x_1$, $f=x_{123}$, and $L_i$ for the [odd translation](../collision_multiplets_20261224/PRODUCT.md) inserting flavour $i$. The protected quadratic has twice-translated leading term
$$
 D=L_3L_2(\operatorname{Tr}_N\Phi^2/2)
  =\operatorname{Tr}_N(\Phi f)+\operatorname{Tr}_N(x_{13}x_{12}).
$$
It has length two, weight $(2,1,1;0,0)$ and level eight. It is classically closed by translation. In the [pair rule](../so_d4_20261220/native.py) the two terms have opposite coefficients on the divided outputs consisting of a scalar derivative and a ghost derivative, with the same colour contraction. This cancels $Q_1D$. Higher operations require at least three inputs.

Let $V$ be a nonzero classical cycle in the relative invariant polynomial complex of $SO(N)$, with one second jet and all other jets first. Write $p-r$ for its plus degree and assume $p-r<2(N-2)$. For every $r\ge3$ and $q\ge r+1$ the ordinary polynomial
$$
 U=D^q V
 \qquad\text{satisfies}\qquad Q_0Q_r U\ne0 .
$$
The proof keeps the dotted and exterior variables of $V$.

## The extreme two outputs

The divided jets have Taylor factorials in the denominator. Let $H$ be a fixed skew matrix and put $R_H A=[A,H]$. On $(\operatorname{Tr}_N(H f))^{r+1}$ keep the ghost of dotted orders $(r,0)$ and $f$ of orders $(0,r)$, testing their colours by $A,B$ in this order. The coefficient is
$$
 \boxed{(-1)^{r+1}4^r\operatorname{Tr}_N((R_H^{r+1}A)B)}. \tag{1}
$$
Here the colour convention matters.

* The [ordered volume](../pure_jet_orders_20261205/FANS.md) is $1/((r!)^3(r+1))$. Its multiplier per reversal pair is $(-1)^{r+1}2^r$. There are $(r+1)!/2$ pairs and the two extreme derivatives give $(r!)^2$.
* In the [exterior incidence rule](../pure_jet_orders_20261205/fan_action.py) the two placements with flavour lengths $(0,3),(3,0)$ have signs $(-1)^r,(-1)^{r+1}$. In the first placement all edges use their left end. Moving the ghost past the last three odd coordinates multiplies the input sign $(-1)^{3(r+1)}$ by $-1$. In the second placement all use the right end. The $3r$ choices of a minus sign cancel the permutation of the remaining triple through these slots. Reversing the dotted orientation multiplies by $(-1)^r$ and swapping the colour tests by $(-1)^{r+1}$. Thus the placements give $2(-1)^r$ together.
* The native ordered commutators are $[T_1,A],[T_1,T_2],\ldots,[T_{r-1},T_r],[T_r,B]$, where edge labels indicate paired generators. After the first trace the carried vector is $[A,H]$. Each interior trace sends a carried vector $C$ to $[H,C]$. The last trace pairs against $[B,H]$, so there are $r$ minus signs in total. Each [orthogonal completeness contraction](../orthogonal_descent_20261219/FIRST.md#a-trace-identity-from-root-derivatives) is twice the skew projector under the defining trace. The colour factor is $(-2)^r$ times the trace in (1).

The first two full coefficients are $4,-16$. The ordered volume and exterior factors alone give $-2^r$ before including the colour factor. The replay contracts the two terms of each orthogonal edge directly and also uses the native pair and triple routines.

## Independent check by two successive operations

Write $k,m>0$ for the two plus orders, $k+m=r$. Now let $A,B$ denote the ghost tests of these orders, with the final minus field strength paired last. Acting first at order $k$ must leave the plus ghost of order $k$ and pass the divided minus field strength of order $k$ to the operation of order $m$. Indeed the spectator cannot be the final field strength of order $r$. Every plus derivative from the first operation must be on that spectator since the first stage has no minus input and each endpoint takes $k$ derivatives. This also excludes any other flavour placement.

Let $j$ be the position of the carried input on the second path, counted from the plus output, and let $b_j$ be its barycentric weight at the minus output. In the ordered product of simplexes the normalized moment is
$$
 \langle b_j^k\rangle
 =\frac{(k+1)!(j+k-1)!}{(j-1)!}
   \frac{(m+1)!\,m!}{(r+1)!\,r!}.
$$
To derive this, realize the two simplex points by separately normalizing two lists of $m+1$ independent unit exponentials. Their totals are independent of both normalized lists. Sort pairs in decreasing order of the ratio of the first entry to the second, unchanged by normalization. Within a pair the sum and the fraction supplied by the second entry are independent, of gamma shape two and uniform law respectively. The sorted fraction in position $j$ is the $j$th smallest, of beta parameters $j,m+2-j$. Multiply its moment by $(k+1)!$ and divide by the moment $r!/m!$ of the original second total. The [replay](direct.py) instead integrates the resistance monomials.

There are $\binom{r+1}{k+1}$ choices of the first inputs. The marked position takes $1/(m+1)$ of the paths, counting both orientations with half weight. The extra divided factorial gives $\binom rk$. Thus
$$
 \frac{\binom{r+1}{k+1}\binom rk}{m+1}\langle b_j^k\rangle
 =\binom{j+k-1}{k}.
$$
Write $R=R_H$. Passing the first odd spectator and then reversing the bracket at the marked position gives two minus signs. Removing the product of the two coefficients (1), the carried colour is
$$
 \sum_{\substack{1\le j\le m+1\\\mathrm{marked\ positions}}}
 \binom{j+k-1}{k} R^{m+1-j}[R^{k+1}A,R^{j-1}B]
 =
 \sum_{\substack{k+1\le i\le r+1\\\mathrm{derivative\ placements}}}
 \binom{r+1}{i}[R^i A,R^{r+1-i}B].
$$
Indeed $R$ is a derivation. Classify a word with $i$ actions on $A$ by the position $j+k$ of its $(k+1)$st action on $A$. The opposite spectator, with the exterior sign, supplies precisely $0\le i\le k$. When $k=m$ these are the two evaluations of one exterior coefficient. Thus the composites give $(-1)^r4^r R^{r+1}[A,B]$. This cancels the split of (1). A classical split first would leave an undotted spectator, excluded here. This check uses the ordered jets before any gauge-specific trace identities.

## Extracting this coefficient in the full polynomial

Select the jet $f$ of orders $(0,r)$ in $Q_0Q_r U$. It cannot be a spectator or come from splitting a spectator. A positive fan carrying all three flavours on one output requires at least $3r+3$ input flavours. This saturates all $r+1$ inputs, so they must be undifferentiated field strengths from distinct copies of $D$. There is no field strength in $V$. Consequently no higher derivative of this output could have split down to the selected jet. Splitting the jet itself cannot leave it unchanged in the relative complex, which has no undifferentiated ghost. The first output must have empty flavour and orders $(r,0)$.

The untouched factors $D^{q-r-1}V$ and the remaining $\Phi$'s are classically closed. The only split left is that of the plus ghost. Keep plus orders $1,r-1$. For $r=3$ there is only this unordered split. For $r\ge4$ a spectator has order at most two and cannot supply the order $r-1$. Taking also the highest undifferentiated $f$ degree gives (1) with $A$ replaced by the ghost bracket, $H=\Phi$, multiplied by
$$
 \binom q{r+1}\big(\operatorname{Tr}_N(\Phi f)\big)^{q-r-1}V .
$$

It remains to exclude a zero exterior product. Put $\Phi$ in the block Cartan, at generic distinct nonzero plane eigenvalues up to sign. The restriction with all **other** colours arbitrary remains nonzero by equivariance and density of the regular semisimple elements. On the trace-orthogonal complement of the Cartan, $R_\Phi^{r+1}$ is invertible. By choosing the minus field test, the transferred colour can therefore be the elementary rotation in coordinates 1 and 3 from distinct planes. Its centralizer has dimension $1+(N-2)(N-3)/2$. The resulting bracket form on the two distinct ghost orders has alternating rank $4(N-2)$, twice the adjoint rank.

On a symplectic space of dimension $2l$, wedge multiplication by its form is injective in degrees below $l$. In a paired basis the commutator of contraction with this multiplication acts by $l-i$ on degree $i$, as follows by counting empty and occupied pairs. Taking the two operations adjoint in that basis proves the assertion. Kernel variables and all other spectators can be separated coefficientwise. Here $l=2(N-2)$ and the degree in the two ghost orders in $V$ is at most $p-r<l$. This proves the claimed nonzero product.

## Independence of the earlier corrections

Write $U_0=U$ and let the positive $U_i$ solve every coefficient of the chain equation below $r$. For the loop marker $\hbar$, the ordered charge is $\mathbf Q=Q_0+\hbar Q_1+\cdots$. Apply $\mathbf Q^2=0$ to the chain truncated after $U_{r-1}$. For any scalar $z$,
$$
 Q_0\left(zQ_rU+
 \sum_{\substack{1\le i<r\\\mathrm{earlier\ corrections}}} Q_{r-i}U_i\right)
 =(z-1)Q_0 Q_r U .
$$
Hence closure forces $z=1$ on every such chain. The [page calculation](README.md) independently proves nonzero induced images. This argument concerns the stated factored representatives. It gives no invariance of the direct summand under adding an arbitrary leading classical boundary.
