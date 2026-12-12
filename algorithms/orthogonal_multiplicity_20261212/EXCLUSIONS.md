# Joint primitive quotient and equivalence audit

This argument applies to the ten simultaneously registered lines at
each of the three defining dimensions. It uses the full cochain
spaces. The numerical separation input is the nonsingular pairing
with the eleven channels in the registration, including the uncounted
control. The descent of those functionals to actual finite trace
identities, including all syzygies, is a necessary algebraic input.
A list of independent symbols before that descent would not suffice.

## Native domain of the separating functionals

Use the repository letter count $Y=N+10$ and total Taylor degree
$L=Y+1$, with no dotted degrees. This fixes one exterior two-flavour
letter and $Y-1$ elementary scalar letters. There are no other letters:
the excess over length is one, and every letter carries at least one
coordinate. At length $L$ the same degree allows only elementary
scalars. These are classical homogeneous grades. If one instead
collects different classical grades using physical charges, the fixed
Taylor and length component is taken first. The classical differential
preserves Taylor degree and shifts length by exactly one. A classical
product in the selected component splits into homogeneous products
with nonnegative degrees. Nothing is truncated using a physical
translation quotient.

Take the reflection-even part of any finite closed input and lift it
to the stable trace covering. This is onto at the cochain level by
orthogonal invariant theory: a pair of epsilon tensors expands as a
determinant of metric contractions. Apply the **stable** $Q_0$ to the
lift. The answer is a length-$L$ finite trace identity since the
original input was closed. Changing the lift adds $Q_0$ of a length-$Y$
identity, which the descended functionals kill. A finite boundary has
a stable boundary lift, using the same surjectivity one length below.
A stably closed specialization has a closed lift. Thus both are killed
on the entire finite space, without assuming stable-range injectivity
at length $Y$.

Use the highest multiplicity test of the registered flavour partition
$(N-71,41,41)$. It is sufficient to restrict all exclusions to its
isotypic component: all the excluded spans are flavour invariant when
their full multiplets are included. Finite-dimensional polynomial
$GL_3$ representations split in characteristic zero. Equivalently
one may extend the highest-line functionals by zero on other
isotypic summands and non-highest weights. The rank comparison uses
this extended domain. A vector at just the selected torus weight
could otherwise come from a different highest multiplet.

## Every proper product

Group any proper product into two positive-length invariant factors.
Reflection commutes with the differential. The even component is a
sum of even-times-even and odd-times-odd products. This reduction is
valid for arbitrary closed factors and their linear combinations.

**Two reflection-even factors.** Exactly one has Taylor degree
equal to length. It is an all-scalar invariant, represented by a
linear combination of nonempty trace monomials, all stably closed.
Lift both factors separately. In the derivative of their product,
the other derivative is an actual finite identity and each term has
a nonempty closed scalar trace spectator. The determinant functional
assigns zero to every such term. In fact a determinant presentation
of the smaller identity can be multiplied by the spectator
unchanged, retaining at least one closed component. Descent makes
this independent of the presentation. This handles smaller factors
with their own nonzero finite-identity kernels. It does not assume
the two factors are in a stable range.

**Two reflection-odd factors.** The following bound works for general
excess $e=Y-N$. Reduce pairs of epsilons within each factor to metric
tensors. A surviving contraction contains exactly one epsilon in
each factor. Each skew adjoint letter has two fundamental ends.
The metric edges therefore form paths between the epsilon slots
and disjoint closed loops. A direct metric joining two epsilon slots
vanishes by antisymmetry. There are exactly $N/2$ nonempty paths
in each factor. Write its length as $N/2+e_i$. Then
$e_i\ge0$ and $e_1+e_2=e$. Counting path lengths $m$ and loop lengths
$k$ in each factor gives

$$
\begin{aligned}
e_i&=\sum_{\rm paths}(m-1)+\sum_{\rm loops} k,\\
\sum_{\rm paths,\ m\ge2}m+\sum_{\rm loops} k
&\le 2\sum_{\rm paths}(m-1)+2\sum_{\rm loops} k=2e_i.
\end{aligned}
$$

Set aside the unique two-flavour letter wherever it occurs, even
when it is a singleton path. **Scalar** singleton paths at one
epsilon are symmetric in their flavours. Interchanging two such
paths exchanges two pairs of indices, an even permutation, and
the scalars commute. Thus these scalar slots in the two factors
together contribute two symmetric powers of the flavour fundamental.
Their tensor product has at most two rows by Pieri. All remaining
scalar slots together contribute at most $2e$ individual boxes.
The set-aside letter contributes the exterior square, a vertical
two-strip, with **at most one** additional box in row three.
Consequently the third row of any irreducible in this full product
space is at most $2e+1$. At $e=10$ this gives $21<41$.
The proof bounds the entire cochain span before closure or quotient,
so neither a Pfaffian relation nor a hidden cancellation among cycles
can evade it. Pairwise reduction of epsilons also covers products
with more than two reflection-odd factors.

## Every positive descendant

Use the [native residual generators and PBW ordering](../sp4_discovery_20261204/PRIMITIVE_EXCLUSION.md#3-all-native-descendant-generators).
Positive linear dotted supercharges insert a dotted degree, and the
two spacetime translations do too. No positive generator can remove
one. Compact rotations preserve total dotted degree. An undotted
superspace translation preserves length and adds one Taylor degree,
so its last possible parent has degree $Y$ at length $Y$, entirely
elementary scalar letters. The even part of such a parent has a
stably closed lift. The relative translation commutes with the
differential on invariant traces, because their commutator on letters
is the inner gauge action, whose trace vanishes. Hence its translated
class remains in the stable image. The odd part remains reflection
odd. No further positive translation can precede this one because
degree below length is impossible. These cases exhaust products
of positive generators. Compact flavour changes act on the
irreducible factor alone and cannot mix the multiplicity lines.

For full linear Taylor multiplets, the zero-dotted subspace of a
covariant diagram, when nonempty, has exactly the transposed flavour
diagram. This follows by restricting the super Schur character to the
odd alphabet. It has no positive dotted predecessor. In particular
allowing changes of representative within such a multiplet does
not invite a second independent copy at zero dots.

## Frozen public families

Use the [frozen comparison and its public pins](../orthogonal_first_relation_20261212/NOVELTY.md)
and [all 247 claim and 191 evidence IDs](../orthogonal_first_relation_20261212/inventory.json).
The [archived metadata](../pro_discovery_20261211/registry-review.json)
supply the linked public record, independently of the SU-specific
decision rules in that earlier archive. We compare to this project
inventory only. The present statement makes no priority claim about
the literature.

* The finite orthogonal examples in those inventories have defining
  dimension at most 26. At the registered dimensions the algebras
  are of type D, far from the low-rank coincidences and triality.
  Other fixed gauge algebras and unbounded unitary or symplectic
  series give no isomorphic case. The new physical Schur table is
  for SU(4). The first-relation experiment has $Y=N$, even if one
  extends it to all even defining dimensions. The present domain
  has $Y=N+10$. Linear residual symmetries and translations preserve
  length. Spectator additions have already been excluded.
* Terminal trace classes, including Gram powers and their descendants,
  have stably closed even lifts or land in the descendant case above.
  Reflection-odd constructions stay odd under the residual action,
  while pairs are covered by the path bound. A universal vanishing
  statement on scalar multiples, a Cartan restriction theorem,
  or a rank algorithm does not itself supply a primitive class here.
* The [orthogonal first family](https://github.com/lbotao399-stack/quantum-lifts-results/blob/d320363f2eb54898e6ff554943b0d6d66705c120/algorithms/dual_singlets_20261118/orthogonal_glueballs/first_family.md)
  has $Y=2p$ and requires $N<p+5$. Equality $2p=N+10$ would give
  $N<20$. The two mixed first-image families in the inventory
  (claim suffix `quadratic-so13-readme-md`) have length $2k$ and
  $N=k+3$ or $k+4$, giving $N=16$ or $18$ at the selected excess.
  The [uniform third family](../structural_uniform_20261204/README.md)
  has $N=p+5$ and source length $2p+2=2N-8$, giving $N=18$.
  Its terminal target and all proper multiplications are already
  excluded. Different corrections of one primitive do not create
  additional seeds.
* For the [general determinant-marker source](../orthogonal_extremal_first_20261203/README.md),
  allow even the broader degree-argument range $N<p+2r+3$
  and $p\ge r+3$. Here $r$ denotes the old determinant order.
  Matching the length gives
  $N=2p+r-11$, hence $p-r<14$. It follows that
  $N+11=2p+r=3r+2(p-r)\le3r+26$.
  For every registered $N\ge150$ this gives $r\ge45$.
  On its stable derivative the old marker transforms as determinant
  to the power $r$, with flavour rectangle $(r,r,r)$. A zero-dotted
  diagram reached in the same linear Taylor multiplet must contain
  this rectangle: branching to the two alphabets removes boxes from
  the transposed zero-dot diagram by the Littlewood–Richardson rule.
  Thus its third row is at least $45>41$. Use the derivative here,
  since a particular choice of trace homotopy need not itself be
  an exact singlet. Stable-closed changes to the lift are killed
  independently. Any translation to the selected sector has the
  terminal predecessor already treated above.

## The complete pairwise test

At a fixed gauge dimension, all ten lines are tested **simultaneously**
at the same flavour partition, length, Taylor degree, determinant
size and quartic power. The decomposition of that fixed power
uses inequivalent irreducible harmonic summands under the rotations
preserving the quadratic form. Their Casimir eigenvalues $j(j+1)$
are distinct for the ten registered positive spins. These auxiliary
rotations label the tensor contractions and are not an extra physical
symmetry or a new normalization. The eigenvalues alone would not
establish independence after the trace relations.

Use the inverse of the full pairing including the control. The
resulting functionals on the ten representatives have unit diagonal
and zero off-diagonal, and all ten vanish on the *joint* previously
excluded span. Adjoining nine of the ten families thus leaves the
remaining pairing equal to one. This proves the same decision for
every distinct pair in a given group, including arbitrary changes of
sources and representatives. An invertible common basis change
preserves the matrix rank and gives no additional counted line.
For the repeated flavour irrep any linear symmetry acts on its
representation factor and as the identity on its multiplicity
space. Gauge automorphisms act trivially in the even sector, since
the only outer involution is reflection. None can identify two
distinct detected lines.

Across groups the ranks distinguish the members. The rank parameter
in the registered construction preserves the harmonic summand and
the whole diagonal pairing. Varying it along a fixed line therefore
gives one family, while different summands coexist and remain
independent at **every** common parameter value. The registry has no
second rank, charge or polarization parameter whose substitution can
move one line to another. The same-index pairs at different ranks are
the only family identifications among the thirty labels. In unordered
pairs this gives $10\binom32=30$ same-family pairs,
$3\binom{10}2=135$ distinct-family pairs at the same rank, and
$\binom32\,10\cdot9=270$ distinct-family pairs at different ranks,
in total $435=\binom{30}2$. No other rank range, row subdivision,
spin-zero control, linear recombination or choice of primitive is
counted. Every lift decision remains unknown.
