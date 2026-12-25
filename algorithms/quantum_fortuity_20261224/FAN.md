# The direct two-loop action in the level-14 complex

[Sum of cubes](FERMAT.md) · [All couplings](COLOURS.md) · [Path calculation](fan.py) · [Triangle](triangle.py)

In the [Leigh–Strassler grading](LEIGH.md#counting-the-full-spin-sector) the zero-dot source $(7,0;0,0)_5$ has **zero** direct $Q_2$. An active triple carries at most five scalar slots. The adjacent incoming space $(7,0;0,0)_4$ is different. For the full cohomology calculation it requires a three-input action. In this note the second entry of a sector is the cyclic charge. We include all finer characters.

## One output tensor

Use the [trace coordinates](CUBIC.md#the-operator) with one $i$ per matter fermion or gauge antifield. Write $c_0,c_1$ for the original common tree and triangle factors in those coordinates as in [the matrix comparison](RELATION.md#how-to-check-the-matrices). Use $L_{pm}=\partial_+^p\partial_-^m c/(p!m!)$ for a divided differentiated ghost. The only uncontracted input is a scalar $X$. Six of seven slots are consumed by the two internal edges. Both endpoint letters are ghosts with two derivatives each. The unique invariant of the two spin-one representations, with the exterior order of the fields retained, is
$$
 \operatorname{Tr}\!\left[X\big(L_{11}L_{11}-2L_{02}L_{20}-2L_{20}L_{02}\big)\right].
$$
No double trace of three traceless letters exists. We give the coefficient of this tensor in $Q_2$, in units of $c_1^2/c_0$. The output has no further phase. In the table $F$ in a word denotes the trace dual of the gauge antifield $b$. The other names follow [the operator table](CUBIC.md). Spaces separate traces.

Use the potential $\operatorname{Tr}(uXYZ-vXZY)+w\operatorname{Tr}(X^3+Y^3+Z^3)/3$. The original chart is $(u,v,w)=(1,q,h)$. For the sum of cubes use $(0,0,1)$.

| Three times the coefficient | Words |
|---|---|
| $20N$ | `XX AF`, `XA XF` |
| $2(N^2+6)$ | `XXAF`, `XXFA`, `XAXF` |
| $10N$ | `XY BF`, `XZ CF`, `XB YF`, `XC ZF`, `XF YB`, `XF ZC` |
| $N^2+6$ | `XYBF`, `XYFB`, `XZCF`, `XZFC`, `XBYF`, `XBFY`, `XCZF`, `XCFZ`, `XFYB`, `XFZC`, `XFBY`, `XFCZ` |
| $-5N(u+v)$ | `XA BC`, `XC AB` |
| $5N(u+v)$ | `XB AC` |
| $(N^2-4)w$ | `XAAA`, `XBBB`, `XCCC` |
| $-5u-(N^2+1)v$ | `XABC`, `XBCA`, `XCAB` |
| $(N^2+1)u+5v$ | `XACB`, `XBAC`, `XCBA` |

The other 43 words give zero. In particular for $K$ the `XX AF` column and any $N\ge3$,
$$
 Q_2 K=\frac{c_1^2}{c_0}\frac{20N}{3}
 \operatorname{Tr}\!\left[X\big(L_{11}L_{11}-2L_{02}L_{20}-2L_{20}L_{02}\big)\right],
 \qquad Q_0 Q_2 K=-Q_1^2 K\ne0.
$$
On this input $Q_2 Q_0 K=0$ by the five-letter bound. In the rational split of the tensor the word $\operatorname{Tr}(X L_{01} L_{10} L_{11})$ has coefficient one. The tensor's split is independent of the three-colour identities by a rank increment of one. At four and more colours there is no four-letter identity. This check fixes the absolute sign of the table relative to the tree and triangle even if one starts from unoriented paths. The example concerns an incoming cochain. A nonzero $d_2$ on a surviving first-page cycle requires a different test.

## Derivation

The [ordered integral](../pure_jet_orders_20261205/FANS.md) has magnitude $1/6$ per path before the reversal weight $1/2$. The dotted symbol is the square of the antisymmetric derivative. On divided letters its three coefficients are $4,-2,4$. For the $(02,20)$ component this gives $4/12$ per oriented path with the vertex signs below. Divide by $-2$ to read the coefficient in the displayed invariant tensor.

Label the chosen inputs $i,j,k$ in path order. Use even matrix tests $U,V$ for the ordered pair of odd outputs and $T_1,T_2,T_3$ for the input colours in that order. Let $p_k$ denote parity, and let $\eta_i$ be $+1$ for a trace-dual fermion or gauge antifield and $-1$ for a scalar or ghost. The hat exchanges paired species. The right derivative on the first split gives $-[U,T_1]$. The left derivative on the last gives $(-1)^{p_k}[T_3,V]$. The edge signs are $\eta_i\eta_{\widehat k}$. These are the two derivatives and the pairing of [the triangle](RELATION.md#how-to-check-the-matrices).

In the middle split, a term with species $(\widehat i,\widehat k)$ gives the trace of $T_2[U,T_1][T_3,V]$. The reverse species order gives $T_2[T_3,V][U,T_1]$ inside the trace with the additional sign $(-1)^{p_{\widehat i}p_{\widehat k}}$. Keep both placements for equal species. The trace projection of this middle split drops out against $T_2$. Include the sign of bringing the three active letters to the front in path order. The spectator is even.

Contract the three input tests against the original traces by traceless completeness. A pair on one trace splits it and subtracts $1/N$ times the unsplit trace. A pair on different traces joins them and subtracts $1/N$ times the unjoined pair. Empty cycles count $N$. Read the coefficient of $XUV$ minus that of $XVU$ because both outputs are odd. For `XX AF` the two choices of $X$ give the same contraction. For either choice four paths contract the adjacent dual pair to the adjoint Casimir $2N$ and two contract the separated pair to $N$, by [the double commutator](../centralizer_20261222/TWO.md). Thus the coefficient is
$$
 \frac{2}{3}(4\cdot2N+2\cdot N)=\frac{20N}{3}.
$$

## Independent check

[fan.py](fan.py) computes these paths and separately squares the complete triangle. The path calculation uses only the cubic splits and inverse pairing. It never calls the triangle to obtain a two-loop coefficient. It checks all 78 columns before trace identities at $N=3,4,5$, including the sign of the entire residual.

For a word with $k$ traces, giving it weight $N^{-k}$ makes the split constant. Each triangle changes normalized powers by $+1$ or $-1$. For the path start with one extra trace and contract its three inputs. Each contraction changes the power by $+1$ or $-1$, with the first necessarily $-1$ because the first contraction links different traces. Thus both answers have only the powers $N^2,1,N^{-2}$ after weighting. The direct operation is affine in $q,h$ and the square has degree at most two. The six points $(0,0),(1,0),(2,0),(0,1),(0,2),(1,1)$ determine these coefficients. The sum of cubes is checked separately. This proves the equality for every colour dimension $N\ge3$ and every displayed coupling. In the sum-of-cubes character of $X$ there are 26 nonzero columns out of 34. [singlets.py](singlets.py) uses the **path** columns in the incoming matrix and checks that the full outgoing matrix kills it.
