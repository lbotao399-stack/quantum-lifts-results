# How a protected product acquires a simple zero

[Prediction](REGISTRATION.md) · [Identity ranks](RANKS.md) · [Ordered pairs](forward.cpp) · [Transpose](transpose.py) · [Receipt](receipt.txt)

At $Sp(r)$ use the [ordered relative product hypotheses](../quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md), $Q_0$ for the classical split and $Q_1$ for the first correction. The [stable circle calculation](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations) gives each positive hook by translating terminal traces. Indeed the relative angle cycles are the individual label windings modulo the diagonal winding. Translating distinct labels gives the exterior products of those windings, by intersecting the corresponding collision walls with their ordered normal signs. On several circles use the product. Thus every stable cohomology class is a sum of products of descendants of symmetric traces. A trace of any fixed length is available stably. Short generators and the product have closed completions under the stated hypotheses. These identities hold before specialization at any given loop value by the [polynomial argument](../sp4_product_20261221/PRODUCT.md#a-functional-on-the-eleven-relations). In particular $Q_1$ of a stable cycle is a stable boundary. Finite evaluation commutes with the ordered rule at its own loop value.

## Deleting before or after the pair

In the next formulas $D$ denotes the [derivative in the variable $\operatorname{Tr}(X^2)$](DELETION.md) before highest projection. On undotted words write $Q_1^{(N)}$ for the same symplectic pair with an empty circle evaluated as $N$. Let $A$ be its coefficient of $N$, and let $B$ count exactly the cuts that **create** a pure quadratic trace, deleting that created trace in the output. Both include the original signs and pair normalization.

Each ordered pair replaces the two marked letters by two dotted ones. A join cannot create the pure trace. A split yielding it cannot also have an empty circle. An empty circle can occur only on the same trace, and there is at most one. Differentiating after a cut gives either an untouched quadratic spectator or the new pure trace. The first choice is exactly differentiating before the pair. On a pure quadratic trace the two marked inputs cannot supply all three flavours. Hence $A$ and $B$ commute with $D$ on these inputs, including multiplicities of repeated factors. Consequently

$$
\begin{aligned}
DQ_1^{(N)}&=Q_1^{(N)}D+B,\\
DQ_1^{(10)}-Q_1^{(8)}D&=2AD+B,\\
D^{r-4}Q_1^{(2r)}
&=Q_1^{(8)}D^{r-4}+(r-4)(2AD+B)D^{r-5}.
\end{aligned}
$$

The second equality defines a map of ideal cycles and of boundaries between the two ranks, since both compositions do so separately. The individual contact terms need not have this property. The last equality follows by commuting the derivative past the pair one occurrence at a time.

## Exact rank-five evaluation

Use flavour-first weight $(10,3,3;0,0)$ at $Y=14$. [contacts.py](contacts.py) forms all 4701 signed path recipes of the [six-path construction](../transfer_20261212/paths.cpp), with 526 independent highest combinations before trace expansion. Either the six paths have two extra positions, or there is a spectator of length two. The first term of a recipe in [relation.json](relation.json) is that spectator, empty if absent. The following six terms are the open paths. The bits $1,2,4$ denote the three flavours, and the code of an exterior subset is their sum.

The raw, split and augmented minors have sizes $315,188,199$, residues $778479,156149,149555$ modulo $1000003$. Choose the 188 independent split tests, then append eleven commuting coefficients giving a nonsingular square matrix on the selected columns. Invert this matrix over $\mathbb Q$, take the last eleven columns and clear their denominators separately. Each has zero differential, checked again without truncation by enumerating every Pfaffian pairing, cyclic rotation, reversal and ordered split. The eleven commuting pivots are independent. They give a basis of the [full ideal cohomology](RANKS.md) at this weight.

After one deletion in the output use the [rank-four return and functional](../sp4_product_20261221/PRODUCT.md#a-functional-on-the-eleven-relations). This is the four odd substitutions followed by the 55-word functional. It annihilates ideal boundaries. On stable-exact identity cycles it factors through the finite length-eleven quotient by stable classes. It also kills all components removed by the final compact highest projection. Indeed the four substitutions produce the dotted singlet at $(7,0,0;3,3)$. Its only finite quotient line has [Casimir $-37$](../sp4_discovery_20261204/PRIMITIVE_EXCLUSION.md#2-which-complete-covariant-module-contains-omega), hence transposed Taylor diagram $(7,2,2,2)$. With just two dotted slots they must exhaust the fourth row. The flavour type is forced to be $(7,2,2)$ and the input weight is its highest. This reasoning requires stable exactness only for the full pair and for the difference of compositions.

Pulling back the functional through the four substitutions gives 968 nonzero entries, 584 with denominator three. The integer calculation clears this denominator and the original factor $1/2$ in the colour rule, then divides by six. For the eleven columns in pivot order the result of applying the functional to $Q_1^{(8)}D$ is

$$
18247680\,(1,0,0,0,0,-1,0,1,0,0,0).
$$

The result on $2AD+B$ is zero on all eleven. For column eight the full expansion gives

$$
\begin{array}{c|r|r}
 &\text{retained contributions}&\text{pairing}\\ \hline
Q_1^{(8)}D &42290&18247680\\
2AD &1948&1929416380\\
B &1840&-1929416380
\end{array}
$$

[transpose.py](transpose.py) recovers the same two orders independently. Starting from the output, undo all allowed splittings, joinings and reversals, and contract the native rule on the 2785 possible inputs at each size. To read the coefficient of a given input, segment its cycles into open paths of lengths two to four, allowing one spectator and dividing by the oriented dihedral stabilizers. The two supports have sizes 2567 and 2565. Both pairings are $18247680$.

A first forward input writer assumed integral entries and stopped before emitting the full detector. That run is discarded. The supplied reader rejects incomplete streams. Appending a pair of $X$'s to a list of paths also failed the classical closure test. Neither procedure enters the proof.

## Passing to every rank

By [classical rank descent](DELETION.md) take the unique class of closed identities at $(2r,3,3;0,0)_{2r+4}$ whose successive projected derivatives give column eight at rank five. Here the subscript is length. Choose any closed representative $R$. It has nonzero stable class since column eight does. The last term of the iterated formula above has zero pairing. To see this, project to the rank-four highest weight at the end and apply Pieri to both compositions in the second equality. Only the rank-five highest type can contribute, including after the weight shift by $Q_1$. The complete eleven-column calculation therefore applies to $D^{r-5}R$ modulo boundaries. The first term pairs to $18247680$ at every rank.

It follows that $Q_1^{(2r)}R$ is a nonzero ideal cohomology class and a stable boundary. The [upper bound](RANKS.md#identity-ranks) on this kernel is one, hence the kernel has dimension one. Its finite primitive has length $2r+3$. In the full transposed Taylor diagram, each derivative removes two boxes. Reaching $(7,2,2,2)$ requires the starting first row to be at most $7+2(r-4)=2r-1$. The weight requires at least that many. Thus the only contributing diagram is $(2r-1,2,2,2)$. This is its minimum-dot component. The [lower product and translation exclusions](../transfer_20261212/SP.md#5-complete-primitive-exclusions) apply at this rank. In particular at length $2r+2$ the leading product of $r+1$ pair traces detects every identity, whereas a differential from length $2r+1$ has at most $r$ traces. This excludes the last possible product split. All one-excess predecessors are stable. The finite line is classically primitive.

## The same protected product

Use the native loop parameter $\hbar$. For $P$ take the ordered protected completion of a product expansion of the stable class of $R$. A construction is to use the polarized circle windings above in each trace and bracket from the right. Write $P_0,P_1$ for its first two coefficients and choose $K$ with $P_0=R+Q_0K$. Then

$$
Q_0(P_1-Q_1K)=-Q_1(P_0-Q_0K)=-Q_1R .
$$

At $Sp(r)$ the constant term of $P-\mathbf QK$ vanishes. The divided product is closed and its leading class maps to $-[Q_1R]$ by the connecting homomorphism. The [incoming space](RANKS.md) is entirely stable, so it cannot be killed at any order. The zero is exactly simple. The only independent changes of completion occur at $s=2$, where all classes are stable and detected on the diagonal. The $s=3$ middle length is odd and its space vanishes. Successive subtraction of the closed products and quantum boundaries therefore exhausts every completion, as in the [rank-four argument](../sp4_product_20261221/PRODUCT.md#all-homogeneous-completions).

On the orthogonal side use the same marked generators. If $P_0$ were a finite boundary, the successive projected derivatives, which commute with $Q_0$ and send orthogonal identities to orthogonal identities, would give a finite boundary at nine colours. The projected rank-four relation instead pairs to $18247680$ after the eight-colour symplectic current. The [ten common relations](../sp4_product_20261221/PRODUCT.md#two-specializations-of-the-same-product) annihilate that functional and exhaust the nine-colour kernel. This proves nonvanishing in the orthogonal theory.

For the two groups the leading symbol of $P$ restricts to zero on the same $r$ diagonal planes. It is therefore independent on the orthogonal side of any basis of products selected by independent diagonal coefficients. On the symplectic side the divided column supplies the missing direction. This argument uses the identity map on marked recipes at the two ranks of defining colours. It never equates the two quantum differentials.
