# The cut matrices and the operation on a marked Taylor slot

Continue the [resolution](RESOLUTION.md). In the proof and the code, $p$ is the number of $\xi$ ends and $q$ on a closed factor is its excess of slots over letters. In a product add the excesses. A reduced word in Taylor degree $d$ then contributes at **original identity length** $d-p-q$.

## Symmetric open paths

Write $P_{ij}(x)$ for the series of nonempty open paths of singles with the same Taylor vector $x$. Its degree-$k$ coefficient means a length-$k$ path. Endpoint labels $0,1,2,3$ stand in order for the two components of $z$ and the two of $\xi$, with parity $|i|=\lfloor i/2\rfloor$. The endpoint matrix $W$ has nonzero entries $W_{i,3-i}=(-1)^i$ in the code's row and column order. The matrix $Z$ has $Z_{01}=1$, $Z_{10}=-1$, all other entries zero. These are coefficient tables for ordered contractions. For the ordinary closed trace of $k$ singles write $L_k$. At degree $k$ write $D_k$ for the difference of the $(0,3)$ and $(1,2)$ entries of $P$. Reading a path backwards and cutting an edge give

$$
\begin{aligned}
(P_k)_{ji}&=(-1)^{k-1+|i||j|}(P_k)_{ij},\\
\delta P_{ij}&=(-1)^{|i|}(PWP)_{ij},\\
\delta L_k&=k\,{\rm tr}(P_kW)=-2kD_k .
\end{aligned}
$$

Each cut leaves two nonempty words. Moving the cut past the first endpoint supplies the first sign in the second equation. On the circle all $k$ cuts agree. In the trace, $(P_k)_{21}=-(P_k)_{12}$ and $(P_k)_{30}=-(P_k)_{03}$ for even $k$. The anticommutation with $U$ makes these formulas well-defined in the quotient. Scalar traces and symmetric open words already form a subcomplex, with no homotopy needed.

For each positive hook take a closed representative for the join $\mu$. Its first cut belongs to the purely open complex. The quotient of the open complex by symmetric open singles is acyclic for $\mu+\delta$ by filtration in the number of cuts and the open bar contraction. Thus one can correct each closed representative by purely open terms so that its differential is a polynomial in symmetric open paths only. Explicitly cancel the nonsymmetric part of the cut with the $\mu$ contraction, cut the correction and repeat. Each correction has one additional odd end, so the procedure terminates. The contractions act only on the bar words, with the graded sign through the endpoints. They preserve the traceless kernels and graded-commute with $U$, as do the inclusions and projections. One can perform this construction before taking the quotient by $U$. In particular the corrections and their differentials are killed by $U$. They can multiply any class in $F_{12}$. Replacing each hook by its corrected representative, extending by products and including symmetric open words is a comparison isomorphism on the page taking $\mu$ first. It therefore computes the whole complex.

Filter this reduced complex by total positive hook excess. The degree-preserving differential is precisely the cut on the scalar and open subcomplex above. A cut of a corrected hook $(k,1^q)$ drops the filtration by $q$ and adds $q+1$ odd ends. We need an explicit formula only for $q=1$. [RANKS.md](RANKS.md) controls every further drop by independent dimension bounds.

## Scalar restriction

For the stable dual under restriction, take the coefficient of $t^{12}$ in the product of the marked factors of [the endpoint proof](RESOLUTION.md). For $L_k$ the marked factor is

$$
L_k+\sum_{\substack{1\le m\le k\\m\ {\rm marked\ edges}}}
 t^m\,\frac{k}{m}\,[x^k]{\rm tr}\big((PZ)^m\big).
$$

Here $[x^k]$ selects total degree $k$ in the common vector $x$ by scalar dilation. Cutting at $m$ chosen edges leaves $m$ ordered paths with $Z$ contractions. Designating the first cut gives $k$ possible starts and counts each selection $m$ times. Terms of excess $k-m>6$ can never contribute to the final coefficient through degree 18. [scalar.hpp](scalar.hpp) builds all remaining products by removing one horizontal strip at a time. Retaining independent arrays of **all** the coefficients together preserves their span on multiplication by any further factor. Early termination in [scalar.cpp](scalar.cpp) occurs only at full target rank.

For a positive hook the unmarked term remains that hook with coefficient one. Every marked term is purely open. This triangular statement still holds after reducing to symmetric open words, since the joining contraction on an open word never produces a closed trace. More explicitly, filter by the total excess of the closed traces that remain. In the highest possible part of the restriction of a product, mark none of its positive hooks. Its image on that part is the restriction of the other factors tensored with those same hooks. This will be used for a pair of positive hooks.

## One exterior pair

Work in the polarized ordinary slot space before returning to the three even and two odd labels. On the exterior algebra substitute a linear functional times $v\wedge w$ for a single slot, extending by odd Leibniz. Call the resulting derivation $\rho$. On a homogeneous packet $A$ the sign in $\mu(A,B)$ is $(-1)^{\deg A-1}$. If $\rho$ acts on the first packet the sign flips. On the second packet the exterior sign $(-1)^{\deg A}$ is opposite to the preceding packet parity. Hence $\{\mu,\rho\}=0$. Also $\{\delta,\rho\}=0$ and marking commutes with substitution. Thus the operation preserves the image of stable restriction.

Evaluate on equal singles $x$, suppressing the common value of the functional on $x$. For the even word homotopy $H$ on a path of size $k$, put $k-1$ copies of $x$ and the two singles $v,w$ in all positions with $v$ before $w$. Antisymmetrize the two labels by half the difference of the two orders. Use zero on closed words and extend by the even product rule. The reversal sign of the extra edge cancels the reversal of the two marked slots. On open singles

$$
\mu H=\rho .
$$

Indeed $x\wedge x=0$. Each merge of a marked and an unmarked slot has an opposite term with those slots interchanged. The remaining adjacent marked merges give $(v\wedge w-w\wedge v)/2$. The sign through the initial endpoint is identical in both operations.

Write $\partial_v P$ for the directional derivative in the common argument. On open singles the induced action of $\rho-(\mu+\delta)H+H(\mu+\delta)$ is

$$
-(-1)^{|i|}\,\frac{1}{2}
\left(\partial_v P\,W\,\partial_w P
      -\partial_w P\,W\,\partial_v P\right)_{ij}.
$$

In $-\delta H+H\delta$ all cuts with the two marks on the same side cancel. At a separating cut the two sizes $a,b$ have $a+b=k+1$, with $ab$ choices of marked positions. These are exactly the factors in [insert.py](insert.py). The homotopy respects the endpoint shifts. Only its values on symmetric open words and on the scalar traces are needed.

On $L_k$ the same action is $k$ times the corrected hook representative
$$
T_{k,1}=\frac{\rho L_k+H\delta L_k}{k}.
$$
The uncorrected term is the circle with $k-1$ singles and one exterior pair. Its hook component is nonzero. For example summing over substitutions $x\mapsto x\wedge w$ is dual Taylor lowering, whose composite with translation on the added bottom box is $k+1$. The product of the symmetric $k-1$ singles and the exterior pair also contains $(k-1,1,1)$. Its closed part is a join boundary. Subtract the total differential of that primitive. The remainder in that summand has one open path and only singles. Its join must vanish, so it lies in the symmetric row, which excludes $(k-1,1,1)$. Equivalently the alternating differential of the two-form below is zero by equality of mixed partial derivatives. One may therefore project to the hook or use the overcomplete set of exterior-pair columns.

Applying the anticommutation with the total differential gives the cut of $T_{k,1}$. Write $\mathrm{str}$ for the trace with a minus sign on the two $\xi$ coordinates. The initial endpoint sign just computed gives

$$
(\mu+\delta)T_{k,1}=
[x^{k-1}]\,\frac12\,{\rm str}
\left(\partial_v P\,W\,\partial_w P\,W
     -\partial_w P\,W\,\partial_v P\,W\right).
$$

The right hand side is denoted by $f$ below. The same sign and exterior projection enter both the hook differential and the correction to the operation on paths. The identities are unchanged by polarization. The two possible endpoint orders and the entire hook projection are evaluated in [hook.hpp](hook.hpp) and [insert.hpp](insert.hpp).

## Projection and removal of a boundary

[local.py](local.py) uses auxiliary spin zero and one on the antisymmetric and symmetric endpoint pairs. The letters `A,B,D,C,L` are $zz$, symmetric $z\xi$, alternating $z\xi$, $\xi\xi$ and a scalar loop. For $zz$ the spin is one at odd length and zero at even length. For $\xi\xi$ it is reversed. Their numbers of odd ends are $0,1,1,2,0$. The spin-one marker of length zero imposes all three traceless shifts. Coupling two spins $i,j$ to $l$ inserts the alternating bracket to power $i+j-l$ and distributes the remaining $2l$ variables by the binomial rule. The highest term has coefficient one. Expanding it after exchanging or splitting a pair gives the triangular solve in `coordinates`. The Taylor factors use the [Young paths](../frontier_20261220/slots.cpp) with horizontal symmetric and vertical exterior strips. If a letter has multiplicity $r$, average the first $r-1$ copies first. On that subspace the last average is the compression of
$$
\frac{1+(r-1)(-1)^{\text{parity of the letter}}\,(r-1,r)}{r}
$$
where the last pair denotes the transposition. This gives `basis` in [core.hpp](core.hpp). To act on any one copy, move it to the end and move its outputs back, including the Koszul signs and the number of identical choices. The normalized inclusion for a horizontal strip has sum of coefficients one. A vertical strip uses the alternating inclusion and its left inverse. Composing the two Pieri projections on $k-1$ singles and one exterior pair through $k$ singles and a last slot selects the unique common hook. The code divides by the nonzero scalar of the composite and checks both projections.

The unprojected word coordinates are used for the two different endpoint reductions. At 251, [frame.hpp](frame.hpp) solves all four shifts and uses $1-U\alpha/(2m)$ on the target. At 239, [alternate.hpp](alternate.hpp) solves just the three traceless shifts at one fewer $\xi$ end, applies $U$ and removes independent rows of its image from the current variables. It then solves the three traceless equations on the remaining variables. This constructs a section of the quotient directly. It suffices to use the monomials reached by $\alpha$ at the preceding step, since every vector in the required image has preimage $\alpha/(2m)$ applied to that vector. The retraction subtracts the unique combination of pivot columns clearing the selected rows. The degree-one tensor factors are also taken in a different order at 239. The two implementations check their sections and the induced differential before passing to cohomology.

[base.cpp](base.cpp) uses a preceding boundary minor to omit its pivot rows from the next domain. These coordinates can be cleared by boundaries, so the image is unchanged. At 239 it also factors the **full transpose** with none omitted. Each step tests the vanishing compositions, cycle representatives $R$, linear functionals $L$ annihilating boundaries, and $LR=1$. Here $L$ denotes the matrix in `Plane`, distinct from a scalar loop $L_k$. Store a section on exact vectors by inverting the restricted pivot minor. This is ordinary elimination into pairs of basis vectors mapped isomorphically onto one another and their complement.

For an operated class of total excess $p$ the single-hook term has open excess $p-1$. Write $X$ for the corresponding coefficient array. Keep $LX$ as its coordinate and apply the section to $X-RLX$. If the preimage is $B$, its open excess is $p-2$. Subtracting the full boundary of $B\,T_{k,1}$ changes the zero-hook term by
$$
-(-1)^{p-2} B f .
$$
At $p=1$ there is no such preimage to take and the remainder must vanish. Only after this correction is the zero-hook term evaluated against its functionals. At $d=18,p=2$ also adjoin every incoming $f$ column and quotient its rank. [fast.cpp](fast.cpp) computes the two ranks simultaneously, by projection onto the hook coordinates and restriction to the kernel of that projection. It terminates early only at full combined rank. [transpose.hpp](transpose.hpp) applies the two final contractions to the linear functionals in reverse order. The direct computation in [deform.hpp](deform.hpp) checks selected full arrays, closure, the preimages and the final projections. The rational calculation in [RANKS.md](RANKS.md) also uses a separate construction without either endpoint frame.
