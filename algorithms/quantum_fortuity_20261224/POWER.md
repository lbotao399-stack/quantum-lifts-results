# The first scalar power admitting a different product ancestor

[The six bilinears](DRESSING.md) · [Twenty-one two-loop pairings](MATCHING.md) · [Changing the colour](COLOUR18.md) · [Every entry of the scalar](SUPPORT.md) · [The third map](THIRD.md) · [Checks](powers18.py)

At what power can a product of a lifting operator be rewritten using only surviving factors? For one distinguished flavour in the sum-of-cubes theory this has an exact answer **at every $N\ge3$** for a specified replacement. Take the trace-dual fermion $A$ paired with the scalar $X$ and put
$$
 t=\operatorname{Tr}X^2,\qquad
 U=-\operatorname{Tr}(X A A),\qquad
 O_0=-\operatorname{Tr}(X^2 A X A).
$$
The common minus signs keep the [rational trace convention](CUBIC.md#the-operator) with one $i$ per dual. Both $t$ and $U$ admit universal quantum completions. The [undressed second differential](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) of $O_0$ is nonzero at every $N\ge4$.

Write $q=\lfloor N/2\rfloor$ for the integer part of half the colour dimension. In classical cohomology the **first** relation between $t^m O_0$ and $t^{m+1}U$ occurs at $m=q-1$. Both sides there are nonzero and
$$
 [t^{q-1}O_0]=
 \begin{cases}
 -\dfrac{1}{2q}[t^qU] & N=2q,\\[4pt]
 -\dfrac{9q+5}{7q(2q+1)}[t^qU] & N=2q+1.
 \end{cases}
$$
Thus this leading term extends by a marked product of surviving factors at level $14+4(q-1)$. At every earlier power the two displayed classes are independent. This last assertion is about the specified replacement. Other ancestors and higher obstructions require their own tests. At $m=2$ the [full test](THIRD.md) shows why. Multiplying by the second copy of $t$ delays the first obstruction from order two to order three whenever $N\ge8$.

| $N$ | First $m$ | Level | Coefficient |
|---:|---:|---:|---:|
| 3 | 0 | 14 | $-2/3$ |
| 4 | 1 | 18 | $-1/4$ |
| 5 | 1 | 18 | $-23/70$ |
| 6 | 2 | 22 | $-1/6$ |
| 7 | 2 | 22 | $-32/147$ |

## Reducing the two-fermion traces

In rational columns use the tree split $D_0 A=X^2-a1$ with $a=t/N$ and $D_0X=0$. For nonnegative integers $i,j$ write $T_{ij}$ for the column of the trace with $i$ copies of $X$, one $A$, $j$ copies of $X$, then one $A$. The two subscripts count powers. These traces are closed by cyclicity, $T_{ij}=-T_{ji}$, $T_{10}=U$ and $T_{21}=O_0$. Work in tree cohomology in the following identities.

For $S_{ij}=T_{i+2,j}-aT_{ij}$ the split on the three-fermion trace with scalar runs $i,j,k$ gives
$$
 S_{i+j,k}+S_{j+k,i}+S_{k+i,j}=0 .
$$
At fixed $s=i+j+k$ the function $f(k)=S_{s-k,k}$ therefore has $f(i)+f(j)=f(i+j)+f(0)$ whenever $i+j\le s$. Taking $j=1$ recursively fixes $f$ to be affine. Substituting back gives
$$
 S_{ij}=(i-2j)\kappa_{i+j},\qquad
 \kappa_1=-\tfrac12(O_0+aU).
$$
Here $\kappa_s$ are classes determined by this equation for $s>0$ and one can set $\kappa_0=0$. Applying the two shifts by two in opposite orders gives
$$
 (s+8)\kappa_{s+2}=as \kappa_s,\qquad
 \kappa_{2r}=0,\qquad
 \kappa_{2r+1}=\frac{105a^r \kappa_1}{(2r+1)(2r+3)(2r+5)(2r+7)} .
$$
In fact $S_{i,j+2}+S_{j,i+2}=a(S_{ij}+S_{ji})$ by antisymmetry. For $r\ge1$ the first-index recursion now gives
$$
 T_{2r+1,0}=a^r U+b_r a^{r-1}\kappa_1,\qquad
 b_r=105\sum_{\substack{0\le k<r\\\text{recursion steps}}}
 \frac{1}{(2k+3)(2k+5)(2k+7)}
 =\frac74\left(1-\frac{15}{(2r+3)(2r+5)}\right).
$$
The last equality follows by subtracting $1/((2k+5)(2k+7))$ from $1/((2k+3)(2k+5))$ and dividing by four. Put $b_0=0$.

## The characteristic polynomial

Splitting the rational trace with $j$ copies of $X$ followed by $A$ gives $\operatorname{Tr}(X^{j+2})=a\operatorname{Tr}(X^j)$ in tree cohomology. Thus odd traces vanish and even traces of degree $2j$ are $Na^j$. The logarithm of the determinant then gives
$$
 [\det(1-zX)]=(1-az^2)^{N/2}
$$
as a formal series in the auxiliary variable $z$. Equivalently each coefficient on the right is the reduction of the corresponding elementary symmetric function. For odd $N=2q+1$ the coefficient of $z^{2q+2}$ gives $a^{q+1}=0$.

Use Cayley–Hamilton of degree $N$, multiplying by $X$ first when $N=2q$. Multiply by $A^2$ inside the trace. Every trace factor left after taking a coefficient is a closed $T_{ij}$, so the reductions above apply. Writing $x=N/2$ gives
$$
 0=\sum_{\substack{0\le i\le q\\\text{characteristic coefficients}}}
 (-1)^i\binom{x}{i}a^i T_{2(q-i)+1,0}
 =a^{q-1}\left(A_q aU+B_q \kappa_1\right)
$$
with
$$
 A_q=(-1)^q\binom{x-1}{q},\qquad
 B_q=\sum_{\substack{0\le i\le q\\\text{characteristic coefficients}}}
 (-1)^i\binom{x}{i}b_{q-i}.
$$
The possible degree-zero trace of $A^2$ vanishes. For the second sum use $(y)_k=y(y+1)\cdots(y+k-1)$, with $(y)_0=1$. Since $b_{k+1}-b_k=(3/2)_k/(9/2)_k$, the Gauss hypergeometric series gives
$$
 B_q=[u^{q-1}]\,(1-u)^{x-1}\,{}_2F_1(1,3/2;9/2;u).
$$
Here the bracket extracts a coefficient. For $x=q$ use Pfaff's transformation with prefactor $(1-u)^{-1}$ and new upper parameters $1,3$. For $x=q+1/2$ use the prefactor $(1-u)^{-3/2}$ and upper parameters $3/2,7/2$. Both have new argument $-u/(1-u)$. The outer power is then $(1-u)^{q-2}$. Terms of series degree $k<q-1$ are polynomials of degree at most $q-2$ after multiplication. Only $k=q-1$ contributes. Hence
$$
 B_q=(-1)^{q-1}
 \begin{cases}
 (3)_{q-1}/(9/2)_{q-1} & N=2q,\\
 (3/2)_{q-1}(7/2)_{q-1}/((q-1)!(9/2)_{q-1}) & N=2q+1 .
 \end{cases}
$$
This never vanishes. The ratio $2A_q/B_q$ is zero for even $N$ and $-(2q+5)/(7q)$ for odd $N$. Substitution of $\kappa_1$ gives the claimed coefficient $(2A_q/B_q-1)/N$.

## Excluding earlier relations

The undotted one-flavour test is a retract of the full tree problem. Substitute $Y=-X$, $B=A$, $Z=C=0$ for the other scalars and their duals and set the gauge antifield to zero. The two squared scalar variations agree and the two commutators in the variation of the gauge antifield cancel. This commutes with the tree split and fixes the one-flavour columns. No incoming positive shift reaches an undotted word.

Before finite identities, two independent functionals suffice at every power. Give even scalar traces the value $N$, odd scalar traces zero and evaluate products of them multiplicatively. On words containing two $A$'s in different traces set the value to zero. For a trace containing both, give $U,\kappa_1$ arbitrary independent values, set $a=1$, and use the two shifts for $T_{ij}$ above. Their compatibility is exactly $(s+8)\kappa_{s+2}=s \kappa_s$. Start on $0\le i,j\le1$ using antisymmetry. Multiply by the values of all scalar spectator traces. The functional kills the split of every three-fermion input. In one trace this is the cyclic three-term relation. With a single $A$ on a separate trace the scalar split on that trace has zero value, and a split leaving two separate odd traces also gives zero. Thus the two tested values are $N^m(-U-2\kappa_1)$ and $N^{m+1}U$ and are independent.

For $m<q-1$ the two-fermion words have length $2m+5\le 2q+1$. At length at most $N$ there is no additional identity. At $N+1$ the alternating sum on all defining lines is symmetric under relabelling the letters. The two identical odd slots therefore make its projection zero. This proves independence before the specified power.

## Why the replacement is nonzero

For even $N$ put equal numbers of $+1$ and $-1$ on the diagonal of $X$ and use the retract above. With independent odd variables $\xi,\eta$ take $A=\xi E_{12}+\eta E_{21}$ across two opposite signs, where $E_{ij}$ are matrix units. The split vanishes, $t=N$ and $\operatorname{Tr}(X A A)=2\xi\eta$. Every power of $t$ times $U$ is detected.

For odd $N$ the first relation occurs at word length $N+2$. The space of additional trace relations in this one-flavour component has dimension at most one. To see this, start with labelled slots and use the fundamental antisymmetrizer on $N+1$ defining lines. At length $N+2$ it suffices to fix one source line and one target and sum all signed permutations with that assignment. Then identify identical letters, keeping the odd signs. A fixed edge between two scalar slots leaves the identical odd slots interchangeable and gives zero. A self-loop vanishes by tracelessness. For a fixed odd source, summing over targets gives the full antisymmetrizer, again zero. The $N$ terms ending at scalar slots are equal, so each is determined by the term ending at the other odd slot. The column sum gives the same reduction for an edge from a scalar to an odd slot. The two possible odd-to-odd edges differ by sign. This proves the upper bound. Projecting to traceless matrices is legitimate because each slot has an equivariant trace subtraction.

The two independent universal directions can consequently lose at most one dimension. The displayed relation has nonzero coefficients on both. Hence $[t^q U]\ne0$ even though $t^{q+1}=0$. Its nonzero value is invisible on ordinary scalar vacua, where traceless $X$ with scalar square in odd dimension necessarily has $t=0$.

The resulting tree module over the scalar trace has a simple description. The difference of $O_0$ and the displayed coefficient times $tU$ is killed first by $t^{q-1}$. The $U$ tower is free for even dimension and stops at $t^{q+1}$ for odd dimension. Only the common two-generator submodule is being described. Dividing by $t$ would erase this information and change the charges. Inverting the loop variable preserves the charges. At the replacement itself the universal completion of $t^q U$ survives because its undotted projection is nonzero and no positive incoming shift reaches that projection.
