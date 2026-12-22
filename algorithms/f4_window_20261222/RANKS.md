# The exceptional product quotient

[First image](README.md) · [Character and product checks](verify.py) · [Cartan evaluations](ordinary.py) · [Native rows](data/native.csv.gz)

## Exact incident ranks

Take every transposed Taylor diagram $t$ of lowest level $2|t|+|t_{>3}|\le27$ with fourth row at most two. Here $|t_{>3}|$ is the number of boxes below the first three rows. The [adjoint paths](../adjoint_paths_20261222/README.md) use all finite-colour intertwiners. The independent Euclidean Weyl-denominator calculation checks every native cochain dimension. At the two primes both incident ranks and both product ranks agree at all 2,994 multiplicity positions.

For each length subtract the two computed $Q_0$ ranks. The remainder is an upper bound in characteristic zero. Vanishing remainders fix both adjacent ranks, since each modular rank gives a lower bound separately. The last outgoing rank is zero. Use increasing Taylor degree, and at fixed diagram use increasing length.

* Once the incoming rank is fixed, an independent product column modulo the incoming image yields a rational class. The incoming image has a unit minor of full rank over the local ring, and the parent cycles lift from smaller diagrams. The [record of each last multiplication or translation](../adjoint_paths_20261222/ledger.py) distinguishes the marked columns from products with arbitrary factors. If these columns attain the remainder, the outgoing rank is fixed as well.
* Where the outgoing rank is still undetermined and the columns fall short, the only case is one copy at length nine translated from $CCC$. Its nonvanishing follows below. The check in [verify.py](verify.py) verifies this order of inference before accepting a rank.
* The marked upper bound is the free graded product of the hooks on the basic invariant polynomials of degrees $2,6,8,12$. The hook at degree $d$ and length $Y$ has shape $(Y,1^{d-Y})$ and parity $d-Y$ modulo two. The calculated marked rank attains the smaller of the cohomology and [free hook](../adjoint_paths_20261222/hooks.py) dimensions in every position.

## A nonzero nilpotent class

Consider the three scalar flavours at degree nine, length nine and type $CCC=(3,3,3)$. The [complete scalar calculation](verify.py) gives
$$
\dim C^9=11,\qquad \operatorname{rank}Q_0|_{C^8}=10,\qquad
\dim H^9=11-10=1.
$$
Here $C^Y$ is the invariant cochain space of length $Y$ at this type. The preceding cochain dimension is 16, with incoming rank six and zero cohomology. Hence the rank ten is exact by the preceding induction. No odd shorter factor occurs. Lowering kills the copy by degree. [Taylor lowering](../su_windows_20261220/PROOF.md#taylor-lowering) gives one independent class for each allowed vertical strip, including the positions with nonzero cohomology at both nine and ten.

The scalar quotient is the invariant coordinate ring of the commuting-triple scheme. In fact the only source immediately below top length has one double letter, and splitting it inserts a pairwise commutator. Invariants are exact by reductivity. The resulting classical class is nonzero in this ring, but its Cartan restriction vanishes. The Weyl group of $F_4$ contains minus the identity, whereas the polynomial has odd degree.

Every commuting triple over the complex numbers lies in a common Borel subalgebra, since it spans an abelian subalgebra. Contraction by a strictly dominant cocharacter sends the triple to its Cartan projection in the orbit closure. Every invariant polynomial takes the same value there. Thus the class vanishes on all complex points. The Nullstellensatz puts a positive power in the commutator ideal, proving nilpotence. This argument determines neither the minimal exponent nor the order of any relation for the quantum product.

## Two classes with nonzero Cartan restriction

At the scalar types $DD=(4,4)$ and $IC=(9,3)$ the full dimensions are $6-4=2$ and $17-13=4$. The marked dimensions are one and three. Through length twelve the only smaller independent factors that could enter are $DD_8$ and $CCC_9$. The latter cannot reach twelve by a product with any length-three class. A product of $DD$ with the two remaining quadratics cannot lie in $IC$, since the second row would have to shrink.

The ordinary [integer evaluation](ordinary.py) also distinguishes these classes from polarized Casimirs. For two Cartan elements $x,y$, write $\alpha(x)$ for a root evaluation. The code uses the integral root coordinates displayed there, and the root-string integers $p,q$ counting steps from $\beta$ along $-\alpha,+\alpha$. For total degree $n$ and second row $m$, evaluate
$$
\sum_{\substack{\alpha,\beta\\ \mathrm{roots},\ \alpha+\beta\ \mathrm{a\ root}}}
(\alpha,\alpha)(p+1)q\,
\big(\alpha(x)\beta(y)-\alpha(y)\beta(x)\big)^m
\alpha(x)^k\beta(x)^{n-2m-k}.
$$
The weight is Weyl invariant. Up to the common root-form factor it is the squared bracket coefficient from the root string. To obtain the invariant polynomial on the whole Lie algebra, pair two copies of the bracket with the supplied invariant form. Act on the two input lines by the adjoint operators of $x,y$ in the displayed determinant and remaining powers, and contract the corresponding ends. On the Cartan these operators commute. Each term contains positive powers on both lines, so Cartan input lines give zero. Opposite roots have zero determinant. This gives the displayed restriction after the same common factor. The determinant power selects the highest component of shape $(n-m,m)$.

On forty integer pairs, append the displayed column to every polarized product of adjoint traces of degrees $2,6,8,12$ at the indicated bidegree. The bidegrees $(4,4)$ and $(9,3)$ give
$$
(n,m,k)=(8,4,0)\colon 7\longrightarrow8,\qquad
(12,3,1)\colon16\longrightarrow17.
$$
The original columns have full rank among the formal monomials, so in those bidegrees they exhaust the marked evaluations. The additional class has nonzero diagonal value in each case. Both classes are killed by lowering at their first degree.

## The three length-twelve generators at 26

The only nonbasic factor needed in a proper product here is the extra copy of $DD_8$. It can be multiplied by two quadratics. There is one excess Taylor slot at degree thirteen. At the three candidate shapes the relation count is

| Shape | Full | Marked | Translate on $DD$ | Translate on a quadratic | Translated relations | Further relation | Proper |
|---|---:|---:|---:|---:|---:|---:|---:|
| $FDC$ | 7 | 4 | 3 | 2 | 2 | 1 | 6 |
| $HDA$ | 17 | 14 | 2 | 1 | 1 | 0 | 16 |
| $GCC$ | 5 | 4 | 0 | 0 | 0 | 0 | 4 |

Here is the upper-bound calculation. Modulo the marked algebra, take the formal product of the $DD$ generator with the symmetric square of the quadratic rows. At zero excess that square has shapes $(4)$ and $(2,2)$. The immediate scalar parents needed are $HD,GDA,HCA,EDC,FDB,FCC$. The full dimension minus the marked dimension exhausts the additional formal products except for a single relation at each of $HD,EDC,FDB$. The lower product bounds attain these dimensions. Another relation is present already at $DDB_{10}$, since the product of $DD$ with a single quadratic occurs once and the one-dimensional cohomology is marked.

At one extra slot the translated $DD$ contributes $ED$ and $DDA$, and the translated quadratic is $BA$. Differentiate the three scalar relations. Projection onto the part with the derivative on $DD$ is injective on the indicated one-box branches. Indeed the unprojected translation $DD\otimes(1)\to ED\oplus DDA$ is an isomorphism on these formal copies by the nonrow injection. The remaining relation, multiplying the $DDB$ relation by $BA$, has zero projection there. It is independent because the two quadratics now have distinct Taylor degrees. [The Littlewood–Richardson calculation](verify.py) gives the two relation columns in the table. Subtracting them gives the computed lower bounds exactly.

In each row one copy is left. These copies have no lower predecessor in the quotient by proper products. The only earlier generator of length twelve is $IC$, whose first row is longer than any of theirs. The vertical strips of all six starting copies exhaust the remainder at every length after subtracting generated columns. As in the [proper-product argument](../g2_window_20261221/RANKS.md#proper-products), remove the unit and one connected hook per basic invariant from the generated ranks to obtain proper-product ranks. The connected hooks are independent modulo products by invariant-polynomial independence and lowering.

Finally [the dotted translation intersection](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) gives, including the unit,
$$
2\,140\,953-2\,118\,255-(836\,781-821\,821)=7\,738.
$$
