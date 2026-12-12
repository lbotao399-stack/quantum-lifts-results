# Three gaugino traces in the physical SU(4) Hall–Littlewood ring

[Prospective registration](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ca24e177ba511dc069f24ebbb59e200e9e6b4dca/algorithms/schur_products_20261212/REGISTRATION.md)
· [All products](products.json) · [All bracketings of three basis elements](associativity.json)
· [Native matrices](sectors.json) · [Independent determinants](review.json) · [Replay](receipt.json)

The three registered pair products and their triple are perturbative
survivors. In the defining trace, with the canonical letters of the
[physical packet](../physical_block_20261124/README.md), the exporter
codes `A,B,C` mean respectively
$\operatorname{Tr}(\lambda_+\gamma^1)$,
$\operatorname{Tr}(\lambda_+(\gamma^1)^2)$,
$\operatorname{Tr}(\lambda_+(\gamma^1)^3)$.
The codes `2,3,4` denote $\operatorname{Tr}((\gamma^1)^k)$ at the
indicated power. The empty string denotes the unit. These are file
labels and introduce no rescaling.

| Ordered product | Squared radial norm | First positive incoming map |
|---|---:|---|
| `AB` | 720 | None |
| `AC` | 1260 | None |
| `BC` | 9450 | None |
| `ABC` | 75600 | None |

The complete physical matrix in the order `2AB,BC` is

$$
\begin{pmatrix}30240&-12600\\-12600&9450\end{pmatrix},
\qquad 30240\cdot9450-12600^2=127008000.
$$

In particular the two products are independent and have a substantial
cross pairing. The complete ring in the window is exterior on the three
odd generators over the polynomial algebra on the three even ones.
There are 151 ordered basis pairs, 127 nonzero, and 454 ordered triples,
329 nonzero, including the unit. The test is on all products in a
protected subring. There is no positive differential claim here.

**One ancillary prediction failed.** I predicted a strictly positive loss
of squared norm on removing classical boundaries for at least one of the
four displayed products. In fact every loss matrix is zero. Section 3
explains the cancellation. This additional prediction is retained as a
failure, separately from the four successful prospective lift checks.

## 1. Complete native and physical charges

Write $a$ for the number of positive dotted gauginos and $n$ for the
number of first-flavour scalars. Include all $0\le a\le3$ and
$0\le n\le6$. The defining charges are

$$
2E=2n+3a,\quad 2J_L=0,\quad 2J_R=a,\quad
(2R_1,2R_2,2R_3)=(2n+a,a,a).
$$

Subtract $s$ elementary supercharges from these charges. The right-hand
sides of the energy and three R equations each decrease by $s$, and
$2J_L$ becomes $s$. Use the
[complete Taylor equations](../physical_block_20261124/f03/README.md#1-complete-native-spaces-including-every-derivative-alternative).
The R differences fix the flavour degrees to $(n+h,h,h)$, and the last
R equation gives length $n+a+h-s$. Writing the dotted degrees as
$(a+b,b)$, the left-spin equation then reads

$$
s=a+2b+n+3h-(n+a+h-s)=s+2b+2h.
$$

Thus $b=h=0$. In particular no same-charge mixing with another Taylor
slot is allowed, even before calculating the native differential.
Each relative letter has total degree at least one. At $s=0$ every
letter has degree one and must be one of the two specified letters.
At $s=-1$ the length is too large. At $s=1$ there must be exactly one
degree-two letter, either the first scalar jet or the second divided
ghost jet, with every other letter of degree one. Empty or length-one
traces of that exceptional letter add no column. The unit has no source.

By the additive free BPS bound, letters off the saturated face cannot
give extra local operators at these classical charges. This is the
full physical leading mixing problem. No conformal-primary quotient
or removal of total derivatives was made.

The file codes `X,L` denote the scalar and gaugino. With the divided
Taylor coefficients, $Q_0$ of the two exceptional letters in the order
just listed is `LX-XL` and `LL`. These follow respectively from
$[c,\gamma^1]$ and $c^2$ with the undifferentiated ghost removed.
All other letters have zero relative variation. The exceptional letter
can always be written first in the first trace with the corresponding
graded signs. We enumerate every ordered suffix and every spectator
multitrace. This includes incoming cancellations and all relations
among the sources. Its complete image is recorded rather than just
the effect of a predetermined list of candidate relations.

In the native perturbative complex, every order $r>0$ increases both
dotted degrees by $r$ and decreases each flavour degree by $r$.
A putative incoming term needs second dotted degree $-r$ and an outgoing
term needs spectator flavour degree $-r$. This excludes both at all
orders, including any term applied to a homogeneous correction.
The argument uses the charge rule of
[Li–Liu–Chang, equation labelled eq-sum-N4](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex).
It does not posit this additional grading for physical renormalization.

## 2. Native multiplication and finite-colour exhaustion

The marked bound in the same manuscript, label
`local-ch8-finite-product-bound`, requires at order $r$ at least
$r$ fields of type $b,\beta$ in the two inputs together. Every
factor here has zero. This counts cross-factor contractions as well
as internal ones. Even the order-one triangle has no allowed content.
Thus both bracketings on these representatives coincide term by term
with the ordinary polynomial and their difference has the zero
primitive. This is a strict choice of associativity homotopy on this
closed subalgebra, without asserting a vanishing universal double-marked
operation on other inputs. There is no positive-order replacement
of a repeated odd factor. The same identities apply to every subtree,
since the leaf charges are nonnegative and every partial sum lies in
the registered window.

Rows of [products.json](products.json) and [associativity.json](associativity.json)
give the ordered input labels, the sign (zero for a vanishing product)
and the sorted output label. This also specifies any longer word by
iteration. In [sectors.json](sectors.json), each block exports every
graded-cyclic trace word, its complete raw radial matrix, every source
and sparse boundary column, independent column indices, basis labels,
the harmonic columns in the raw frame, their matrix and the Gram
matrix lost in removing the boundaries. Indices are zero-based. Each
source lists the degree-two letter, its own trace suffix, then the
spectator traces. `DL` denotes the divided second ghost jet.

| $a$ | Finite dimensions at $n=0,1,2,3,4,5,6$ | Incoming ranks at those charges | Survivor dimensions |
|---:|---|---|---|
| 0 | 1,0,1,1,2,1,3 | 0,0,0,0,0,0,0 | 1,0,1,1,2,1,3 |
| 1 | 0,1,1,2,2,4,4 | 0,0,0,0,0,0,0 | 0,1,1,2,2,4,4 |
| 2 | 0,1,1,4,4,8,8 | 0,1,1,3,3,6,6 | 0,0,0,1,1,2,2 |
| 3 | 1,1,4,7,12,16,26 | 1,1,4,7,12,16,25 | 0,0,0,0,0,0,1 |

The total is $169-53=116$ finite cochains and $116-86=30$
survivors. All 358 source columns were kept. For matrices in the
adjoint of SU(4), invariant contractions are spanned by traces.
Pairs of fundamental epsilon tensors expand in Kronecker deltas
because the numbers of upper and lower slots are equal. Exterior
statistics impose the graded signs. The kernel of the full positive
semidefinite free radial matrix is exactly the space of finite-colour
identities. Neither the character upper bound nor the calculation of
the image assumes formal trace independence.

There is a second useful test of independence. Put the scalar and
gaugino on the diagonal with entries $x_i,\eta_i$, separately traceless.
The three odd rows then have entries $x_i^k-x_4^k$ for $i,k=1,2,3$.
Their determinant is the four-variable Vandermonde up to sign, so the
rows and all of their exterior powers are independent at distinct
eigenvalues. The gradients of the three scalar traces supply precisely
the same matrix with row factors $2,3,4$. This proves polynomial
independence over characteristic zero. The diagonal test kills both
types of classical boundaries. This lower bound is saturated by the
complete finite computation above, so there is no invisible extra class.

## 3. Why the norm-loss prediction failed

The adjoint of the boundary insertion contracts a gaugino and a
scalar derivative into a colour commutator, or two gaugino derivatives
into the corresponding structure tensor. The gradients in the
gaugino slots are powers of the scalar, so the second contraction
vanishes. In this calculation subtracting a multiple of the identity
from a matrix gradient has no effect on a commutator. On a single
gaugino trace the two derivative slots are symmetric in their colour
indices, since that trace is a first variation of a scalar power sum.
The contraction across an even trace and a gaugino trace also vanishes
by commutation of scalar powers.

For two odd traces with exponents $i,j$, the two cross terms enter
with opposite signs. Keeping the file letters for the matrices, one
term is

$$
\begin{aligned}
[X^i,\sum_{k=0}^{j-1}X^k L X^{j-1-k}]
&=\sum_{k=0}^{j-1}X^k [X^i,L] X^{j-1-k}\\
&=\sum_{k=0}^{j-1}\sum_{h=0}^{i-1}
 X^{k+h}[X,L]X^{i+j-2-k-h}.
\end{aligned}
$$

This is symmetric in $i,j$, so the two terms cancel. Spectators
only supply the common Koszul sign. Thus the raw products are already
harmonic, despite the nonzero classical image and the nonzero radial
cross pairing. This identity explains all 70 entries of the zero
loss matrices. It is independent of the determinant calculation.

## 4. Independent physical protection

A finite native table by itself would leave an interacting comparison
problem. We use two separate physical arguments, first for the ranks
and then for the operator coefficients. We work perturbatively on
the nonzero weak-coupling ray in undeformed unitary N=4 SYM. We use
the usual exact superconformal Ward algebra, unlifted commuting
scalar vacua and weak-coupling limits of canonically normalized
protected operators. The free theory at the endpoint has additional
short states. We do not include those automatically.

For the upper bound, take the leading nonzero term of any harmonic
state in the saturated physical block. It is in the kernel of the
leading interacting charge and its radial adjoint. Their common
normalization is fixed by the canonical superfield, with the first
charge coefficient $g_{\rm YM}Q_0/(4\pi)$ as in the
[physical letter dictionary](../physical_block_20261124/README.md).
Equivalently one can take an orthonormal basis at nonzero coupling
and take limits of the entire subspace. Its dimension cannot exceed
the last column of the table. No assumption that higher physical
charge operations vanish as matrices is needed.

Here is a lower bound that uses only **ordinary scalar** expectation
values and exact supercharges. For each listed word make a scalar
parent as follows.

* For one odd factor of exponent $i$, replace it by
  $\operatorname{Tr}(\gamma^2(\gamma^1)^i)$.
* For two distinct odd factors replace the first that way and the
  second by $\operatorname{Tr}(\gamma^3(\gamma^1)^j)$.
* For three distinct odd factors keep those two replacements and
  replace the last by $\operatorname{Tr}((\gamma^1)^{k+1})$.
  There are no additional scalar factors in this case, since
  $1+2+3=6$ already exhausts the window.

Keep every other scalar factor. Each individual scalar trace is a
polarization of a half-BPS power sum. Take their separated
four-dimensional (anti)chiral product. In a generic supersymmetric
commuting vacuum the expectation of this product equals the product
of the one-point functions by the translation Ward identity and
clustering, with exact insertions decoupled
([Cachazo et al., §2](https://arxiv.org/abs/hep-th/0211170),
with chirality conjugated as needed). The leading value is the
ordinary product of the trace polynomials on the three scalar diagonals.
Thus the protected representative of this parent has precisely that
leading scalar restriction. The statement follows pointwise for every
generic diagonal, hence as a polynomial. One can hold the unrescaled
commuting background fixed while sending $g_{\rm YM}$ to zero.
After removing the common power of the canonical scalar conversion,
fluctuation contractions cost positive powers of the coupling.
Fermion terms have no scalar tree expectation. The vacua and
scalar-ring interpretation are reviewed in
[Berenstein, §3](https://arxiv.org/abs/hep-th/0507203).
This argument never assigns a vacuum expectation to a fermion.
It also does not require every three-flavour trace relation to have
a unique quantum completion.

In the $Q^4_-$ convention of
[Chang–Yin, §2](https://arxiv.org/abs/1305.6314), apply the dotted
Poincaré charges $\bar Q_{i\dot+}$ with $i=2$, then $3$ if needed,
then $1$ for the triple. Each anticommutes with $Q^4_-$ and
$S^-_4$ by the superconformal algebra. Equivalently its energy shift
is $1/2$, its left spin is zero and its three R shifts sum to $1/2$.
It preserves the exact zero eigenspace of the positive BPS
Hamiltonian. In the free limit the variation of $\Phi^{4j}$
is the nonzero elementary supersymmetry coefficient times
$\delta_i^j\bar\Psi_{4\dot+}$. The coefficient is common within
each action and only its nonvanishing enters this rank bound.
Restricting that action to the commuting diagonal differentiates the
corresponding scalar variable and inserts the odd diagonal entry.
This is legitimate on scalar polynomials vanishing on the traceless
diagonal as well, because the variation is tangent to that diagonal.
At leading order no other terms of the scalar parent can contribute
to this restriction. Its zero left spin permits only scalar and
gaugino letters, and a pre-existing gaugino costs $3/2$ in energy.
The free charge preserves length. Only an all-scalar parent has
length equal to its energy, which is the required final length.

The first two replacements thus give precisely the requested
gaugino rows on the diagonal. For the triple, differentiation of
either previously varied trace produces two identical odd entries on
one axis, hence zero. Differentiation of the last scalar trace gives
$k+1$ times its desired row. Up to the elementary nonzero factors and
a fixed ordering sign the results are exactly the independent
exterior monomials of Section 2. The upper bound is therefore attained
in every block. In particular an additional physical incoming map,
even one respecting only physical gradings, cannot remove any of
these states. This protection argument uses no all-order
formal-to-physical comparison conjecture.

## 5. Matched quantum product

In the N=2 embedding with $R=(R_1+R_2)/2$ and $r=R_3$,
the charges obey

$$
R=(n+a)/2,\qquad r=a/2=J_R-J_L,\qquad
E=n+3a/2=2R+J_L+J_R,\qquad J_L=0.
$$

These are Schur operators of the Hall–Littlewood **anti-chiral**
orientation in [Beem et al., table 1 and §3.1.1](https://arxiv.org/abs/1312.5344).
They have no Schur translation parent since $P_{+\dot+}$ would
increase the left spin. The physical multiplication is the regular
four-dimensional chiral-ring product at separated points followed
by the chiral limit. A generic two-dimensional normal-ordered VOA
product need not be this operation.

Fix the symmetry-preserving conformal perturbation connection by
the usual excision of balls around separated insertions and the
metric-compatible operator mixing subtraction. Parallel transport
the **whole** protected basis from the weak limit along the chosen
ray. The initial vectors are exactly the harmonic columns from the
Gram calculation. Neither parallel transport nor the initial vectors
are defined using the interacting multiplication coefficients.
No path independence around the conformal manifold is required.

Apply the Schur three-point nonrenormalization Ward identity of
[Beem et al., §3.4.2, eq. (3.66)](https://arxiv.org/abs/1312.5344)
to the two highest inputs and the radial adjoint of each allowed
output. In this statement the derivative is covariant, as in the
conformal perturbation prescription of
[Baggio–de Boer–Papadodimas](https://arxiv.org/abs/1203.1036).
The marginal insertion is exact under the plane supercharges, and
the separated four-point insertion vanishes for the Schur
polarizations. Single-insertion contact terms are the connection
on each operator index. The same statement with the identity
fixes the radial form. The two incoming highest R weights add to
the output highest R weight, and the two dotted spins also add.
The extremal SU(2) couplings have multiplicity one. Thus the plane
matrix element with a conjugate bra at infinity reads precisely
the desired extremal four-dimensional coefficient. In the chiral
cohomology translations are exact, so no direction-dependent
descendant coefficient is being used to determine that constant.

For clarity, a contact distribution supported at the collision of
the two inputs would need energy $E_1+E_2-4$ or less at the same
total R charges. Adding the two undotted BPS inequalities gives
$E\ge R_1+R_2+R_3$, here equal to the sum of the input energies.
Such a contact is excluded. A finite same-energy redefinition of
a local basis is a separate issue. The chosen observable is a
separated three-point tensor with all three indices transported,
so changing a coincident normal-product convention cannot affect it.

At weak coupling all input-input Wick contractions vanish by the
charges. **All** assignments from both inputs into a common bra,
including permutations across trace boundaries, are present in the
calculated Gram matrix. For example the bras `2AB,BC` paired with
the ordered inputs `B,C` give $(-12600,9450)$, the complete second
column, not a diagonal approximation. The Ward identity transports
this column and the entire matrix. Inverting the full two-by-two
form gives

$$
\frac{1}{127008000}
\begin{pmatrix}9450&12600\\12600&30240\end{pmatrix}
\binom{-12600}{9450}
=\binom{0}{1}.
$$

In every block the same argument gives the indicated column times
the Koszul sign or the zero vector. Positivity of every determinant
fixes the full tensor without an undetected mixing direction.
This proves matching in the registered physical frame to every
perturbative order. It does not compute a fixed minimal-subtraction
conversion for other sectors such as the SO gluino powers or solve
a generic instanton problem.

## 6. Independent calculations and replay

[produce.py](produce.py) expands the traceless propagator on the ket
by deleting any subset of slots and adjoining singleton traces with
the signed powers of $-1/4$. Idempotence allows this on one side
alone. The unrestricted Wick sum counts independent closed colour
loops from permutations preserving species, weighted by the odd
permutation sign. There are at most $3!6!$ assignments per pair,
each bounded by $4^9$, safely within the signed 64-bit inner sum.
All subsequent rational matrix calculations are exact.

[review.py](review.py) uses the standard library and imports no
producer code. It recomputes each of 3697 raw entries using the
SU(4) completeness tensor. A contraction in one trace splits it
and one between traces joins them, minus one quarter times the
unjoined contraction. Odd signs follow from moving the two fields
together. It independently generates traces and sources, reconstructs
all classical columns and checks their orthogonality to every
harmonic column. An adjoint Weyl character calculation uses the
twelve roots and three zero weights, the full root denominator and
division by 24. In each block the positive boundary and harmonic
minors saturate this independent dimension. Finally the reviewer
re-evaluates every product and triple directly as a trace polynomial
and checks 1148 nonzero-product/bra assignments, including all bras
in the corresponding mixing block. [review.json](review.json)
records the exact determinants and retained failed prediction.

From this directory, run with Python, NumPy and SymPy as pinned
in [receipt.json](receipt.json).

~~~sh
python3 -B replay.py
~~~

The runner copies only the two programs to an empty directory,
rebuilds and checks every scientific output byte and reports
process exits, timings, memory and digests. The first development
producer using the generic SymPy matrix rank was interrupted in
the last block. The completed producer uses exact domain-matrix
elimination throughout. The receipt covers the finished replay only.
No speed or resource gate is claimed.
