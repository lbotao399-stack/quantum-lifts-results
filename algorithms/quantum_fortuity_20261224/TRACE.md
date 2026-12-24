# When a rank restriction is unavailable

[Rank cover](RANK.md) · [Change of classification](CHANGE.md) · [A product obstruction to adjacent maps](FERMAT.md#a-rank-step-that-cannot-preserve-products) · [Leigh–Strassler calculation](LEIGH.md) · [Gauge theories with quarks](GAUGING.md)

## A test using the same local operators in every colour dimension

For a theory with adjoint fields in defining traces, keep the colour parameter as a variable. Write $N$ for the dimension under test and $z$ for the defining dimension in contractions. Let $C$ be the complex of formal trace words, with graded cyclicity, the prescribed traceless and transpose symmetries and the Lie brackets, **before** finite-dimensional trace identities. Work at fixed charges over rational functions of $z$ regular at $N$, then take formal power series in the loop parameter $\hbar$. The physical constants in the kernels are kept throughout. The test applies under the following conditions.

* At fixed charges there are finitely many words. In all sufficiently large allowed dimensions the universal word spaces evaluate isomorphically after specialization.
* The kernels of the differential and the prescribed product have rational colour contractions regular at $N$. They descend under evaluation in every dimension where they are used. For $SU(N)$ adjoints in the defining trace the completeness tensor introduces $1/z$ and every unoccupied closed colour line gives $z$.
* The chosen finite operator space $C_N$ is spanned by these words with all its identities imposed.

In this setting nilpotence and the marked chain identity hold before the finite trace relations. At each order their entries are rational functions vanishing at infinitely many dimensions. Evaluation $e_N$ is a surjective chain map. The same argument works with the loop parameter already inverted. One may use finitely many powers at fixed charge for the homogeneous calculations here.

Call a class extendible in this prescription if it is the evaluation of a closed family with these coefficients. It is essential that the family be regular in **colour** before evaluation. A pole in $\hbar$ is allowed on the generic fibre. The prescription forbids choosing an unrelated class at each larger rank. It does not require a map of the physical theories at adjacent ranks.

For $I=\ker e_N$, the long exact cohomology sequence over Laurent series gives
$$
 \frac{H(C_N)}{\operatorname{im} H(e_N)}
 \ \simeq\
 \ker\big(H^{\bullet+1}(I)\longrightarrow H^{\bullet+1}(C)\big),
 \qquad [x]\longmapsto [\mathbf Q\widetilde x].
$$
Here $\widetilde x$ is any word lift and $\bullet$ is the cohomological degree. A nonzero class on the right is an identity needed to make the operator closed which cannot be removed by changing the lift. In particular, detecting a nonzero polynomial before imposing a trace identity is insufficient by itself. One must exclude $\mathbf Q I$. The kernel includes $z-N$ times all words. Testing at $z=N$ **before** finite identities gives a necessary condition for extension, often enough to prove failure. The converse needs a regular family.

The regular version explains the two uses of a loop correction. Write $\delta$ for this connecting map over power series. For a nontorsion class $x$,
$$
 \hbar^k x\in\operatorname{im} H(e_N)
 \quad\Longleftrightarrow\quad
 \hbar^k\delta x=0 .
$$
This equality is in cohomology before removing state torsion. In $H_{\rm fr}$ one minimizes over representatives differing by state torsion. A finite power kills a product obstruction that is invisible after Laurent extension. An obstruction of infinite order in this sense remains a fortuitous coset. A state killed by a power of $\hbar$ has zero generic class to start with.

## Agreement in the three Yang–Mills families

In the [three families of the rank theorem](RANK.md), the leading differential in the universal words is independent of $z$. The classical cohomology has the stable basis of products. Its basis vectors have regular closed lifts directly from the marked rules with the inherited form. Subtracting those lifts and boundaries at each power of $\hbar$ gives the full regular cohomology over the local colour ring. Hence
$$
 \operatorname{im}H(e_N)
   =\operatorname{im}\big(H_{\rm stable}\longrightarrow H_N\big)
   =\text{span of the marked products}
$$
with the usual passage to the free part if desired. This proves agreement of the two tests there. It does not identify the value of any one adjacent map on an arbitrary finite-rank class. It explains why explicit deformations of *relations* yield information even without a formula for an interacting Hilbert-space restriction.

## A failure of naive deletion

In the Leigh–Strassler theory let $X,Y,Z$ be its three scalar matrices, $q,h$ the superpotential parameters and $F_X=YZ-qZY+hX^2$. The traceless projection in $Q_0$ makes
$$
 \operatorname{Tr}(F_X X^2)-\frac1N\operatorname{Tr}F_X\,\operatorname{Tr}X^2
$$
a boundary. Keeping its coefficients unchanged on going from four colours to three would give the class of
$$
 \frac1{12}\big((1-q)\operatorname{Tr}(YZ)+h\operatorname{Tr}X^2\big)\operatorname{Tr}X^2 .
$$
At the [rational couplings](LEIGH.md) this increases the incoming rank by one in a three-dimensional scalar cohomology, by [leigh.py](leigh.py). There is no incoming positive shift on the zero-dot row.

At order zero a $k$-trace word from $N$ to $n$ colours can instead be weighted by $(N/n)^k$. The projection term adds one trace, and $(N/n)^{k+1}/N=(N/n)^k/n$. At positive integer multiples this is literal evaluation on repeated diagonal copies of the smaller fields. On the universal trace spaces it gives a classical chain isomorphism between nonzero parameters. It need not respect all finite identities for arbitrary $N,n$ or commute with the loop kernels. Below we use the regular family criterion, and separately compute the span of products and translations. At [level 11](LEIGH.md) these tests agree on the displayed operator. At level 14 a derivative of that operator lies outside the universal image.
