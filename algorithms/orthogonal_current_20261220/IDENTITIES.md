# One ordinary edge beyond the first orthogonal relation

Use [the registered partition](REGISTRATION.md) $(a,b,c)$ of $d$ and the [stable trace complex](../so11_window_20261220/README.md) with $Q_0\Psi=[\Psi,\Psi]/2$ and no constant ghost. A stable class means the specialization of stable trace cohomology. Write $I_Y$ for the kernel of the trace specialization on $Y$ letters. We take the complete reflection-even subspace. This is the full space in odd defining dimension since $-1$ acts trivially on the adjoint. Two orientation tensors reduce to pairings. The fundamental theorems for the orthogonal group then give surjectivity and $I_Y=0$ for $Y\le N$. The same statements hold after imposing all graded exchanges and the flavour and spin symmetries. All dimensions here are over characteristic zero.

## The connecting map

At zero dots, $Y=d-1$, there is exactly one second jet. Take a stable lift, apply $Q_0$ and reduce modulo $Q_0 I_{d-1}$. This gives an isomorphism from finite cohomology modulo the stable image onto
$$
 I_d/Q_0 I_{d-1}.
$$
Indeed changing the lift adds precisely such a derivative. Any finite boundary lifts to a stable boundary. A zero value gives a stable cycle after subtracting the corresponding identity. Conversely every first-jet trace polynomial of odd degree contains an odd trace. The [reversal primitive $h$](../orthogonal_first_relation_20261212/PROOF.md#from-a-finite-identity-to-a-detector-on-the-whole-source) gives a stable preimage by merging adjacent scalars on reversing the first such trace. Both signs of the commutator and the division by two are necessary. This proves surjectivity. At $N\ge d$ the result is zero.

Take the marker $U$ of [the first relation construction](../orthogonal_first_relation_20261212/PROOF.md#computing-the-complete-identity-character-and-a-nonzero-coefficient) with three rows specifying traceless auxiliary matrices $U_i$ in the $H,E,F$ basis. Write $G_{ij}=\operatorname{Tr}_2(U_iU_j)$ for their Gram entries, so $\det G=-2(\det U)^2$. The ordered Pfaffian generator with constant one is
$$
 P=\exp\left(\frac12\operatorname{Tr}_{2N}\log
 \left(1+\sum_{\substack{i\in\{1,2,3\}\\\rm flavours}} U_i\otimes\phi^i\right)\right).
$$
Its degree-$d$ terms vanish in $N<d$ colours. Write $R$ for the result of applying the registered differential to $P$ at zero. At $N=d-1$ all terminal identities are coefficients of this degree. Under constant auxiliary conjugation their possible tensors are the orthogonal invariants of three vectors under $SO(3,\mathbb C)$. At odd degree they are $\det U$ times Gram polynomials. All occur by taking the cubic trace and quadratic traces in the logarithm. The first, second and third leading minors of $G$ generate the highest lines in the Gram ring by triangular elimination. This gives one line in the specified type. The ordinary derivative pairing is nonzero by the factorial sum of squares on the real coefficient array of the registered polynomial.

## The extra edge when $N=d-2$

The determinant presentation now has $d$ open paths, or $d-1$ paths and just one ordinary edge. The latter joins two letters, since a self-contraction vanishes. Modulo $Q_0 I_{d-1}$ the two letters of this path commute. Their difference is the same determinant with their two-jet primitive differentiated. By [endpoint reversal](../orthogonal_descent_20261219/RELATIONS.md#the-path-filtration), the symmetric two-letter path therefore has an auxiliary scalar coefficient, while the one-letter paths are traceless.

Take any functional on this quotient vanishing on the $d$-path coefficients. Its remaining polynomial is linear in the scalar two-letter entry. Write $x_i$ for commuting path labels. For a linear traceless change $Y(x)$ the positive congruence on the pencil adds
$$
 Y(x)\left(\sum_{\substack{i\in\{1,2,3\}\\\mathrm{flavours}}} U_i x_i\right)
 +\left(\sum_{\substack{i\in\{1,2,3\}\\\mathrm{flavours}}} U_i x_i\right)Y(x)
 =\operatorname{Tr}_2\left(Y(x)\sum_{\substack{i\in\{1,2,3\}\\\mathrm{flavours}}} U_i x_i\right)1_2 .
$$
The term from the identity in the pencil is a coefficient with one more path, hence killed. This follows by differentiating the Pfaffian under congruence before sorting. The change of the overall Pfaffian factor has zero trace. When $U$ is invertible the right side gives every quadratic by choosing the linear coefficients of $Y(x)$. The functional is zero on a dense set, hence zero. Thus the quotient has multiplicity at most one. [The current calculation](PAIR.md) detects $h(R)$ on that quotient, proving equality.

### The dimensions before removing boundaries

Let $k$ be the number of distinct rows among $a,b,c$. At $N=d-2$ the multiplicities in the indicated scalar type satisfy
$$
 \dim I_{d-1}=k,\qquad \dim I_d=k+1,\qquad
 \operatorname{rank}(Q_0:I_{d-1}\to I_d)=k .
$$
Here is a character calculation of both dimensions independent of the congruence argument. Use an ordinary three-dimensional flavour space $V$ and the auxiliary spin-one representation of $SL_2$. In the symmetric algebra of $V$ tensored with that representation, a shape with at most three rows has
* one spin-zero multiplicity for rows all of the same parity and zero otherwise,
* one spin-one multiplicity for mixed parity and zero otherwise.

For the second assertion introduce one marked auxiliary vector and pair to a scalar. At even total degree the invariant is its pairing with one of the three vectors times an arbitrary Gram polynomial. These three generators are free over the Gram ring on the invertible chart. At odd total degree use its volume with two of the three vectors. The three cross products are again independent on the chart. The invariant contractions with metrics and at most one volume span. In the odd case a volume of the three unmarked vectors times a marked pairing is expressed using the three cross products by expansion in the reciprocal frame. Pieri addition of one box or a vertical pair to even rows proves the assertion, with zero rows included.

The first relation at $d-1$ has one marked two-flavour jet, of type $\bigwedge^2 V$. It receives a spin-one end. From the remaining $d-2$ letters use the spin-one multiplicity. Removing a vertical pair from the three odd rows leaves mixed parity. There are $k$ choices, proving the first dimension.

For $I_d$ use the sign twist of the [two-endpoint calculation](../so11_window_20261220/RESOLUTION.md#all-endpoint-relations). Before symmetrizing each letter's endpoints the two possible partitions are
$$
 (d,d),\qquad (d-1,d-1,1,1).
$$
These are all paired-row partitions of $2d$ with first row at least $d-1$. Their sum as a character is
$$
 (d-1,d-1)\otimes\bigwedge^2
 -(d,d-1)\otimes(1)+(d+1,d-1)+(d,d).
$$
Here tensor products are of polynomial functors on the endpoint space. Adding a vertical pair to the first shape and a single box to the second verifies the equality by Pieri.

* The first term has one ordinary antisymmetric edge. With two identical endpoints of a letter symmetrized the edge joins **distinct** letters. Its path splits into a symmetric flavour pair with auxiliary spin zero and an antisymmetric flavour pair with spin one. Indeed reversal negates the edge and exchanges the free ends. This gives $k$ for the exterior choice as above. Removing a horizontal pair to leave uniform parity means removing two boxes in one row. There are $k$ choices since $c\ge3$ and distinct row sizes differ by at least two.
* The subtracted term has an ordinary marked endpoint. Its letter carries one other auxiliary doublet. The remaining spin half from $(d,d-1)$ coupled with this doublet gives spins zero and one. Removing one box from $(a,b,c)$ leaves mixed parity. There are $k$ choices.
* In the two final terms the auxiliary spins are one and zero. Uniform odd parity gives just the zero spin, once.

This gives $2k-k+1=k+1$. The quotient calculation now proves injectivity of the identity differential here. In particular **no stable class is lost** in this source slot. [verify.py](verify.py) uses the auxiliary torus weights $1,0,-1$ followed by the flavour Weyl denominator to check these characters. It includes the equal-row cases.

## Other lengths and all compact partners

Keep the physical charges $R_i+J_L$ equal to the three row sizes, the dotted singlet, and the flavour representation with Dynkin labels $(a-b,b-c)$. For a dotted pair count $s$ and twice the left spin $2J_L$, [the free-face calculation](../su3_primary_20261220/CHANNEL.md#complete-cochains) gives
$$
 (n_+,n_-;\theta_1,\theta_2,\theta_3)=(s,s;a-s,b-s,c-s),
 \qquad Y=d-s-2J_L,\quad 0\le s\le c .
$$
Take the highest flavour multiplicity and all its components. At $Y\le N-1$ closure and exactness use only faithful lengths. At $Y=N$ in odd dimension the only additional closure test needed for the positive-spin slots is a first identity at $N+1$:

* For $s=1,2J_L=1$ this identity contains only first jets. Its expansion into maximal products of pairs is injective. In even length all the $SO(3)$ auxiliary invariants are generated by Gram entries, attained by just these maximal terms of the Pfaffian logarithm. This proof works on polarized slots, so it survives the dotted signs. A stable boundary cannot have any such product since splitting preserves trace count and a one-letter trace vanishes.
* For $s=0,2J_L=2$ the identity has one two-flavour jet. The same maximal terms still span the dual. In the polarized picture the single marked vector is paired to a single unmarked one, with all remaining slots paired. Equivalently use the three free generators above. Again a derivative from one fewer letter has too few traces.

Thus these lengths acquire no additional cycles. At $N=d-1$ or higher, all other positive-spin lengths use faithful closure. For $2J_L\ge3$ every source is stable throughout the declared range. At spin zero all classes are terminal and hence stable. The $s=0$ length $d$ vanishes by odd reversal after graded ordering.

At the terminal $s=1$, length $d-1$, before finite specialization the kernel of restriction to $(d-3)/2$ diagonal planes consists of the assignments to $(d-1)/2$ distinct planes. Indeed expand products of traces by coincidences of their assigned planes, an invertible triangular transformation. Repeated identical odd factors vanish. On sufficient planes the remaining orbit sums have disjoint support. At maximal count all factors are quadratic. Their character is the symmetric algebra of a symmetric square, with every even-row partition once before specialization. The two odd dotted labels in the dotted singlet put back a horizontal pair in ordinary slot notation. Starting with the three even rows $(a-1,b-1,c-1)$ we can add both boxes in a single row, in $k$ positions in the first three rows or once in a fourth row. No separated addition gives even rows.

For $N=d-2$ the first identities have exactly the even-row types of at most three rows, by the auxiliary Gram description. Hence they remove $k$ copies and leave **one** Cartan-invisible direction, of type $(a-1,b-1,c-1,2)$. The other terminal $s$ have either zero cohomology by parity or length at most $N-1$, hence inject on the Cartan by the same distinct-plane argument. For $N\ge d-1$ there are enough planes already at $s=1$. Every terminal direction is then detected by restriction.

## Products and translations

Both positive factors in a trace product of length $d-1$ have length at most $d-3$. Their closure equations are faithful and their product comes from stable cohomology. In even dimension a pair of orientation-odd factors must use at least $N/2$ letters each. Only $N=d-1$ can contribute. They use exactly the two orientation tensors with no other contractions. At excess one their product is contained in
$$
 \operatorname{Sym}^{N/2}V\otimes
 \operatorname{Sym}^{N/2-1}V\otimes\bigwedge^2 V .
$$
Its third row has size at most one. A dotted translation or a replacement of a flavour by a dot cannot reach zero dotted weight. A flavour translation at that length comes from a terminal parent, hence lies in the stable image in the even sector. This proves primitivity jointly modulo products, translations and the stable span.
