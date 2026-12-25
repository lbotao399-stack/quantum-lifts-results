# A second quantum fortuitous generator at level 38

[The positive triplet](../triplet/README.md) · [Representative](IEE.cycle.gz) · [Quadratic lowering](quadratic_lower.hpp) · [Replay](fifteen.py) · [Receipt](fifteen.txt) · [Nonzero discriminant multiple at 50](DISCRIMINANT.md)

In the ordered relative complex of $SU(3)$, take charge conjugation $-1$, twelve letters and the compact top with charges $(0,0;9,5,5)$ in dotted-first order. In [transposed Taylor rows](../../su_windows_20261220/PROOF.md) write $A=1,B=2,\ldots$, so this is IEE. At $j=2(9+5+5)=38$ one copy lies outside all proper products and translations. Its flavour dimension is
$$
\frac{(9-5+1)(5-5+1)(9-5+2)}{2}=15.
$$
Under the [ordered product hypotheses](../../su_quantum_20261221/SATURATION.md#the-two-complexes) this copy survives every formal differential and remains independent after Laurent division.

## Five classical copies and four proper products

Use the [signed split ranks](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds). At IEE the two ranks of the classical differential $Q_0$ incident to length twelve give
$$
23\,332-7\,204-16\,123=5 .
$$
At lengths eleven and thirteen the upper bounds are $8\,858-1\,649-7\,204=5$ and $37\,057-16\,123-20\,932=2$. Diagonal products attain both. Hence both incident ranks are exact over the rationals.

The [last-operation reduction](../primaries/PROOF.md#upper-bound-of-one-at-gff) applies since $38<2\cdot24$. The [census through level 36](../../su3_window_20261221/level36/data/su3-36.json.gz) gives all parents after Leibniz and traceless Cayley–Hamilton reduction.

| Last operation | Parents | Letters | Available multiplicities |
|---|---|---:|---|
| One translation | HEE, IED | 12 | 1, 2 |
| Quadratic scalar | GEE, HED, IEC | 10 | 1, 1, 0 |
| Cubic scalar | FEE, GED, HEC, IEB | 9 | 0, 0, 0, 0 |

The HEE and IED copies are proper products. At ten letters GDD is killed by all Taylor lowerings since FDD and GDC vanish in this sign. The [exterior strip injection](../../su_windows_20261220/PROOF.md#taylor-lowering) from GDD therefore exhausts GEE and HED. Modulo translations of the whole product move both appended slots off GDD onto the quadratic. Its two translated slots alternate. Of the two three-flavour types
$$
(2)\otimes(1,1)=(3,1)\oplus(2,1,1)
$$
the first vanishes. Its highest vector appends the first and second flavours to the scalar quadratic in the first flavour, and appending the first flavour there gives zero. The second type is a determinant times the fundamental. In its product with $(7,4,4)$ the multiplicity of $(9,5,5)$ is one. Thus the two quadratic products add at most one copy modulo translates.

[Direct multiplication](ancestor.cpp) and [split elimination](kernel.cpp) give the following successive ranks modulo 251 after quotienting by all $7\,204$ incoming pivots. Use the two IED columns in their solver order.
$$
\begin{array}{c|rrrrrr}
 &\mathrm{HEE}&\mathrm{IED}_1&\mathrm{IED}_2&
   \mathrm{GEE}&\mathrm{HED}&\text{saved cycle}\\ \hline
\text{rank}&1&2&3&4&4&5
\end{array}
$$
The signed parent ranks are fixed over the rationals by the census. The [representative](IEE.cycle.gz) is a fixed column of $23\,332$ centred signed bytes, one per coordinate in the order of the length-twelve packets, including the single-letter prefix. Lift its free entries and solve the outgoing unit pivot minor. The exact rank makes all remaining equations hold. The resulting determinant and the preceding upper bound give rational multiplicities $5,4,3$ for all classes, proper products and translates, respectively. By length parity no class here is in the stable trace image.

## Quadratic vector fields on the first page

By the [Taylor selection rule](../../su3_window_20261221/level36/PARTNERS.md) the first induced image of the undotted top can lie only in HDDB, with charges $(1,1;8,4,4)$. To restrict that image further use the following substitutions on the generating series in [the ordered action](../../n4_d2_20261219/WARD.md). The variables $z^+,z^-$ commute and the three $\theta$ variables anticommute.

For three distinct flavour labels $i,j,k$ replace $\theta_k$ by $\theta_k+\epsilon\theta_i\theta_j$ with odd infinitesimal $\epsilon$. Every edge already contains all three flavour differences. The change of the $k$th difference is a multiple of the other two differences in their ideal, hence drops out. Modulo the old differences the two endpoint arguments have the same flavour coordinates as every input. The affine substitution therefore agrees with substitution after evaluation. Dotted derivatives are unchanged. This proves graded commutation with $Q_0,Q_1$ and hence with the first induced differential $d_1$.

The leading [reverse shear](../../n4_d2_20261219/WARD.md#the-line-integral) $z^+\partial_{\theta_i}$ commutes in the graded sense with $d_1$ because its first failure on cochains is a $Q_0$ commutator. Its graded bracket with $\theta_i\theta_j\partial_{\theta_k}$ gives $z^+\theta_j\partial_{\theta_k}$. Both dotted choices are allowed. Flavour rotations give the full traceless part, including the diagonal differences. For the trace use the [dotted lowering](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels) $z^+E$ with $E$ the total Euler operator. Its purely dotted part needs two dotted slots on the same letter, which is impossible in the alternating two-dot singlet. Thus on this top we also have the flavour trace. All these operators remove a dot, so they kill the undotted source. Their joint kernel contains every possible first image.

### Two independent components at HDDA

Project the operators $z^+\theta_j\partial_{\theta_k}$ to HDDA, with one remaining dotted slot. In the transposed convention expose two slots on the same letter as a vertical pair, keep the spectator type and restore one slot to that letter. The only common spectator types of HDDB and HDDA are
$$
(7,4,4,1)=\mathrm{GDDA},\qquad (8,4,3,1)=\mathrm{HDCA}.
$$
Indeed remove the last fourth-row box and one of the two removable flavour corners. Both components occur independently on the compact tops. The spectator has a fourth row and therefore needs at least one dot. Of the two original dots exactly one remains there. Restricting the flavour tensor $(8,4,4)$ to a distinguished slot gives $(7,4,4)$ and $(8,4,3)$, each once. The two angular maps are the projections onto these distinct summands followed by reinsertion. Their coefficients are nonzero. In the Young path basis move the distinguished flavour box past the fourth-row boxes. With content equal to column minus row, its content is $7$ or $1$, and the fourth-row contents are $-3,-2$. All differences have absolute value greater than one, so each required exchange and the alternating projection of the exposed pair have nonzero coefficients. The outgoing exchange past the single dotted box obeys the same test. Varying the removed and returned flavour independently tests the two projections separately.

On a letter with $k$ slots there are $k(k-1)$ ordered choices. [The calculation](quadratic_lower.hpp) splits off the last two slots after alternation, transports the pair across the spectators, and returns a single slot along the inverse path, with the sign of the graded derivation. It uses both branches of the original colour paths at every equal-letter projection. The [check](lower.cpp) tests $1\,315\,294$ entries of anticommutation with the split on four smaller diagrams in both signs.

At HDDB the signed bounds at length twelve give
$$
306\,366-138\,073-168\,290=3.
$$
Apply both components to the three computed cycles modulo 251. At HDDA the incoming rank is exactly $30\,982$ by the census. Adjoining the six columns raises it to $30\,983$. The kernel of the augmented split is projected onto these six coordinates. Its annihilator has dimension one. Reshaped into two rows of three, the resulting functional has rank **two**. All $62\,869$ equations of the augmented kernel and all $51\,538$ closure equations per component are checked. A second calculation with GDDB as output gives joint rank three for the four branch maps. Only the HDDA rank two is needed.

To see why this upper-bounds the rational joint kernel, stack the outgoing split and the two HDDA maps. Adjoin a separate HDDA boundary matrix to each of the last two outputs. A minor has rank at least
$$
168\,290+2\cdot30\,982+2 .
$$
Subtract the two exact HDDA boundary ranks and at least $138\,073$ incoming HDDB pivots. The common cohomology kernel over the rationals thus has dimension at most
$$
306\,366-168\,290-2-138\,073=1 .
$$
This argument needs no rational lift of an arbitrary modular HDDB cycle.

### The last direction

Take the unique GDDB class $w$ of this sign at twelve letters. Every ordinary lowering kills it since FDDB, GDCB and GDDA vanish. Appending the first flavour by $T_1$ gives the HDDB top. In fact the append commutes in the graded sense with the reverse shears and adds a highest flavour slot. For the corresponding lowering $L_1$,
$$
L_1T_1w=(17-7)w=10w .
$$
Both projections to HDDA above kill $T_1w$. Move the append past the quadratic substitution. The bracket is a linear reverse shear or zero, so it stays in the GDDB Taylor diagram. In the other term the final append would have to come from GDDA, HDCA or HDD at twelve letters. All three multiplicities vanish in this sign. This proves that the common kernel just bounded is precisely the line of $T_1w$.

For a class $x$ at IEE, $L_1d_1x=-d_1L_1x=0$ by the [level-36 calculation](../../su3_window_20261221/level36/PARTNERS.md). The only lifting pair through level 36 is at eleven letters. Since $L_1$ is injective on the remaining line, $d_1x=0$. Independently, [direct application of the first kernel](ancestor.cpp) to five representatives gives augmented incoming rank $138\,073$ at HDDB modulo 251. All five images reduce to boundaries on the original $306\,366$ rows. The rational zero follows from the lowering test.

## The two remaining pages

There is no positive-order input at an undotted top. At order $r$ the compact output loses $r$ slots of each flavour, gains $r$ of each dot and has length $13-r$. The third flavour row must still have length at least two for the shifted Taylor diagram to exist. Thus $5-r\ge2$.

| Order | Top | Length | Signed upper bound | Diagonal lower bound |
|---|---|---:|---|---:|
| 2 | GCCBB | 11 | $380\,852-179\,694-200\,534=624$ | 624 |
| 3 | FBBBBB | 10 | $71\,599-35\,481-36\,118=0$ | 0 |

By the [Cartan restriction theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) an induced image on either page restricts to zero. At order two the restriction is already injective on the entire signed classical target, so no earlier image there can remove a direction and the residual vanishes. At order three the target is empty. This argument retains every homogeneous first correction. It makes no claim that either summand of the second cochain equation vanishes separately.

Finally the [undotted projection argument](../triplet/README.md#independence-after-division) applies. Every positive-order term adds both dotted degrees, so a Laurent coefficient with no dots is a classical product or boundary in the corresponding projection. A Laurent shift cannot supply negative dotted slots. The independent fifth direction remains outside products and translations. This yields one new lowest generating copy with fifteen components, in addition to the positive triplet at the same level.

## Reproduce

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) with assertions enabled. Run from the repository root

~~~sh
python3 -Bu algorithms/su_obstructions_20261223/transfer/fifteen.py
~~~

The [record](fifteen.txt) lists the two rows for each predecessor in block order. Their common scalar and the basis of modular cycles depend on pivots. The rank tests use the whole projected kernel. The saved generator is an explicit additional input whose closure and independence are rechecked.
