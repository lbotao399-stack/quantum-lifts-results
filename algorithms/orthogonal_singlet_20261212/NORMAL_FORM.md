# Orthogonal terminal relations at arbitrary path excess

Work in characteristic zero with the original reflection-even trace complex.
Use the native $N$, $D=N+1$, $Q_0$, $S$, and defining colour trace.
At fixed first-jet length $L$ write $I_L$ for stable trace identities
in dimension $N$. Divide them by $Q_0$ of the identities of length $L-1$
with one second jet in the same Taylor weight. A spanning assertion below
concerns this quotient, before taking its image in the stable ordered
quotient. In particular it is applicable even when that image is zero.

## Pfaffian coordinates

Use the path convention of the [cofactor lemma](../orthogonal_multiplicity_20261212/CONGRUENCE.md).
The three scalar markers $x$ commute and the two dotted markers
$\theta_+,\theta_-$ anticommute. Take a series $M$ of two by two matrices
without constant term and with $M(-x,-\theta)^t=-M(x,\theta)$.
Each coefficient has parity equal to its dotted degree modulo two.
All entries thus have even total parity. At fixed $L$ only terms up to
degree $L$ are required. Put $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$.
The degree $k$ coefficients used below are those of
$$
 [s^k]\,\exp\!\left(\tfrac12\operatorname{Tr}_{2,N}
             \log(1+s J^{-1} M(\Phi))\right)=\mathcal P_k(M).
$$
Here $\Phi$ means physical first jets. For a path monomial in $M$, take its
graded symmetrization in physical letters. This is a section of the
ordered projection and makes $M(\Phi)$ skew under the combined transpose.
The display agrees with the normalized Pfaffian in every defining
dimension by squaring and taking the branch with constant term one.
Its trace polynomial is stable.

By the orthogonal second fundamental theorem the marked $D$-row
determinants with ordinary edges span $I_L$. Cutting away the marked
edges leaves open paths and closed traces. Interchanging adjacent letters
of an open path changes the diagram, with the Koszul sign, by $Q_0$ of
the same marked relation with those two letters contracted to a second
jet. This also applies in closed factors and to identical ghosts, using
the native nonzero divided-jet coefficient. A path with a repeated ghost
therefore vanishes. This argument takes place in the relation ideal.

Each sorted marked diagram with $k\ge D$ paths is a coefficient of
$\mathcal P_k$ times its closed factors, up to a nonzero rational factor
or a zero direction. In fact, polarize the open paths by separate
coefficients and give their endpoints the two minor colours. A path of
length $m$ from $a$ to $b$ contributes
$e_a e_b^t+(-1)^{m+1}e_b e_a^t$ to its auxiliary matrix. Expanding
the polarized Pfaffian pairs all remaining endpoints by $J^{-1}$.
The alternating sum is the marked determinant with its path-pair
permutation sign. A diagonal odd-length direction contributes a factor
two. A diagonal even-length direction gives zero by reversal. For dotted
paths move odd coefficient markers to the prescribed order with the
Koszul sign. This is the same coefficient extraction as in the cofactor
lemma. The polarized identity follows in stable traces by taking
arbitrarily large defining dimensions, where the formal endpoint
matchings are independent. Conversely $\mathcal P_k$ is an identity in
dimension $N$ whenever $k\ge D$.

## A triangular congruence identity

Take a positive-degree homogeneous graded monomial $h$ of degree $q$
and a constant two by two matrix $B$. If $h$ is odd in the dotted
markers, include a fresh odd scalar so the total is even, then extract
that coefficient. Write $H$ for its graded-symmetrized evaluation
on physical letters. Thus $H^t=(-1)^q H$. Apply the congruence
$1+\epsilon B\otimes H$, $\epsilon^2=0$, to $J+s M(\Phi)$.
The Pfaffian is multiplied by
$1+\epsilon\operatorname{tr}(B)\operatorname{Tr}_N(H)$.
Extracting $\epsilon s^k$ gives the stable trace identity
$$
 d\mathcal P_k[BH M+M H^t B^t]
 +d\mathcal P_{k+1}[BH J+J H^t B^t]
 =\operatorname{tr}(B)\operatorname{Tr}_N(H)\mathcal P_k.
$$
The derivative notation means insertion in every slot with the original
multiplicity. Stability again follows in arbitrarily large dimensions,
with no dimension factors from empty traces since $q>0$.
Inside $I_L/Q_0 I_{L-1}$ each displayed product within an open path may
be sorted. Its symbolic direction in the first term is therefore
$h(B M+(-1)^q M B^t)$. The $k+1$ term must be retained in the identity.

For $B=1$ and $q$ even this expresses any nonzero closed sorted spectator
times $\mathcal P_k$ as a sum of $d\mathcal P_k[hM]$ and
$d\mathcal P_{k+1}[hJ]$. Odd closed traces vanish by reversal. Iteration
removes all closed spectators if desired.

## Spanning theorem

At every $k\ge D$ it suffices to retain, in addition to closed traces,

* the linear matrix $M_1=Ax+\eta_+\theta_++\eta_-\theta_-$ in the
  three-dimensional space of symmetric auxiliary matrices,
* the one skew entry $t\theta_+\theta_- J$,
* odd open paths of degree $m\ge3$. Each one contains at least one
  scalar. In the frame $A=1$, the auxiliary vector together with the
  $m-g$ scalar indices of a path with $g$ dotted letters can be taken
  totally symmetric and traceless for the auxiliary quadratic form
  $\det$.

There is a second valid version omitting every closed trace and allowing
the totally symmetric tensors in the last item to have their traces.

To prove the assertion let a functional on the relation quotient kill
the proposed generators. If it is nonzero, choose the **largest** $k$
at which its pairing with $\mathcal P_k$ times spectator traces is nonzero.
For the second version omit spectators altogether. This maximum exists
since $k\le L$. For the first version choose in addition the largest
number of spectator factors at that $k$. The resulting polynomial in the
path coefficients is invariant under
$$
 M\longmapsto \exp(Bh) M \exp((-1)^q B^t h)
$$
for all traceless $B$, by the triangular identity and maximality.
In the first version it is invariant for scalar $B$ as well, since the
spectator on the right increases their number. Infinitesimal invariance
implies invariance under exponentiation in the degree-truncated algebra,
by differentiating at every point of the orbit. Fresh odd parameters
allow all coefficient parities. For fixed Taylor weight extend the
functional by zero on the other weights. These are identities in all
independent coefficient variables.

Invert $\det A$ and use $Ax$ as scalar coordinates. For $q$ odd and
$B$ traceless, $B M_1-M_1 B^t$ runs through all linear forms in the
three entries of $M_1$ times $J$. Indeed with
$B=\left(\begin{smallmatrix}a&b\\c&-a\end{smallmatrix}\right)$
and $M_1=\left(\begin{smallmatrix}u&v\\v&w\end{smallmatrix}\right)$
the upper right entry is $2av+bw-cu$. The ideal of those three entries
has quotient the exterior algebra in two dotted markers by setting
$x=-A^{-1}(\eta_+\theta_++\eta_-\theta_-)$. Hence the degree $q+1$
skew term can be removed except for $t\theta_+\theta_- J$ at degree two.
No smaller degree changes.

For $q$ even identify symmetric matrices with vectors for the determinant
quadratic form. First set $\eta=0$ and $A=1$. Traceless $B$ acts on
$M_1$ by infinitesimal rotations since $B M_1+M_1 B^t$ preserves the
determinant and the three-dimensional action is faithful.
At fixed dotted monomial the degree $q+1$ vector correction $W$ maps to
the scalar form $x\cdot W$. Its kernel consists of skew linear
combinations of the coordinates, with polynomial multipliers, by the
Koszul complex of the three independent coordinates. These are exactly the
rotation corrections. The map is onto by Euler differentiation. Thus
totally symmetric tensors suffice. Scalar $B$ in the first version
adds every multiple of $x\cdot x$ of the given degree, leaving the
harmonic tensors. For nonzero $\eta$ the same complement works.
The tangent map with the complement is onto modulo the ideal of the
six odd coefficients of $\eta$. Correct the error successively modulo
each higher power of that ideal, which has seventh power zero. Each
correction in degree $q+1$ fixes every earlier degree. This proves the
normal form in increasing order through $L$.

The functional now vanishes after localization. The coefficient algebra
is a free module over the polynomial ring in the entries of $A$, so
localization at $\det A$ is injective. This contradicts the chosen
nonzero pairing and proves spanning. A scalar frame change here means
that all transformed coefficients are allowed. In a selected flavour
type apply the corresponding projection to these generators. For
flavour singlets this just retains the determinant weight.

## Nonlinear substitutions

In the version with spectator traces the top symmetric traceless
tensor of degree $m+1-g$ is spanned after scalar extension by
$v^{\otimes(m+1-g)}$ with $v\cdot v=0$. An annihilator of the powers
vanishes on the irreducible null quadric, hence is divisible by
$x\cdot x$. This proves the span by harmonic decomposition.
Such a direction is produced in the linear slot by
$$
 x\longmapsto x+\epsilon v(v\cdot x)^{m-g}\theta_{i_1}\cdots\theta_{i_g}.
$$
The linear form $v\cdot x$ is fixed. In scalar coordinates adapted to
the null vector this replaces one scalar by a monomial in a distinct
scalar and the indicated ghosts. Extract the coefficient of $\epsilon$
with its matching parity. 
It remains to check that iterated substitutions really generate and
that no collision terms have been suppressed. Let a functional kill
every iterated shear derivative of the linear, mixed and closed-trace
generators, including the empty sequence. Each derivative is well
defined on the relation quotient. Indeed the substitution of a skew
symmetrized word preserves defining-dimensional identities. The
image of an adjacent commutator difference is a sum of commutator
differences by telescoping along the substituted word, still within
the marked relation. Equivalently, for the present proof it suffices
to apply the substitution to the displayed stable identities and to
sort again inside their marked paths. Give the parameter the parity
of the inserted monomial so that each substituted field is even.

Among nonzero pairings with **arbitrary** diagrams followed by sequences
of shear derivatives choose successively the largest $k$, the largest
number of spectator traces and the largest number of applied derivatives.
All bounds are finite since each derivative increases length by at
least two. Fix the sequence and compose it with the functional.
The two earlier maximalities still imply all the endpoint invariances
proved above. The last maximality says that this composed functional
kills any one additional shear of any diagram. If spectator traces
are present, maximize also their total length among such nonzero
pairings. The terms in which that additional shear acts on any
spectator now vanish since they strictly increase the spectator
length before the fixed sequence. Hence the polynomial in the open
paths alone is invariant under the infinitesimal substitution
$M(x,\theta)\mapsto M(x+\epsilon v(v\cdot x)^{m-g}\theta_{i_1}
\cdots\theta_{i_g},\theta)$. This statement allows all scalar frame
changes of each shear. Commutative substitution in a path is valid
by the same within-relation sorting used above.

For degree $m\ge3$ odd these directions supply precisely the previously
retained harmonic complement at $\eta=0$, and the nilpotent lifting
argument still applies. They do not affect any degree below $m$.
Apply the same increasing-degree elimination, now including the
substitutions. It leaves just linear paths and the mixed skew entry,
together with the fixed closed traces. The composed functional kills
these by hypothesis, a contradiction. This proves generation by all
iterated shear derivatives of the stated base generators. Scalar
extension does not change ranks.
