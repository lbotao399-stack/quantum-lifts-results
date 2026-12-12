# F4 seventh-power extension and complete next-page inputs

## Review decision and evidence scope

The [seventh-power extension](../f4_seventh_extension_20261212/README.md)
proves the required complete zero incoming second differential, provided
its pinned first Ward identity and complete tensor certificates are used
with their stated domains. The dimension argument has no missing choice
of homogeneous correction. The archived independent Gram calculation is
decisive for the marked linear maps: it checks their complete raw factor
rows, rather than only the rows selected by the first solver.

This review checked the native source equations, the factorization logic,
the independent Gram implementation and its exact acceptance bounds.
[f4_archive.py](f4_archive.py) freshly authenticates the original algebra
archive, the full type table, both solver logs and the integer kernel.
It reconstructs all type arithmetic and proves the five saved kernel
columns independent modulo both 1000003 and 1000033. It does **not**
regenerate the marked tensor factors or rerun their 76,018,121 row pairs.
Those results remain the specifically identified archival independent
calculation. No representation-selection operation was executed here.

The [fresh receipt](f4-archive-review.json) separates the checks performed
now from that retained evidence. A hash agreement by itself is not the
mathematical verification of a tensor identity. The original Gram code,
its all-row sum-of-squares argument and the reviewed factor conventions
are the required evidence for that identity.

## Full second source and correction freedom

The native order-two source has charge and length

\[
(5,5;2,2,2),\qquad 15,
\qquad5+5+2+2+2=16.
\]

Every relative letter has positive Taylor degree. Hence a source word
contains exactly one second jet and fourteen first jets. The exceptional
letter is a matter fermion, a dotted scalar derivative, or a second ghost
jet. Their classical splittings exhaust respectively the scalar-bracket,
differentiated-scalar and pure-ghost bracket rows. All mixed cycles are
retained: only the **sum** of these images is required to vanish.

The complete singlet counts at adjacent lengths are

\[
2558557,\qquad663400,\qquad79101.
\]

The correction charge is \((6,6;1,1,1)\) at length 14. The established
terminal surjectivity gives

\[
\dim\ker Q_0=23895-2959=20936.
\]

Using the packet's original \(\lambda,\eta\), the identities are

\[
\lambda Q_0=0,\qquad
\lambda(S^7)=-194893931232000,\qquad
\lambda Q_1=\eta Q_0.
\]

For every first correction, including every homogeneous addition,

\[
Q_0X_1=-Q_1X,\qquad
\lambda(Q_2X+Q_1X_1)=-\eta Q_1X.
\]

Here \(Q_2X=0\) term by term: its three contracted inputs require six
flavour slots, whereas a single second jet and two first jets supply at
most four. For any homogeneous correction \(Z\),

\[
\lambda Q_1Z=\eta Q_0Z=0.
\]

The full correction kernel is therefore accounted for without choosing
a preferred representative.

## Why the extension covers all sources

Keep \(H,k,D,W,h\) with exactly the meanings in the source packet.
The pure-ghost conditions define the whole 239-dimensional dual domain.
The scalar restriction has kernel dimension 87. The spectator restriction
obeys

\[
\ker D\subseteq\ker W,\qquad
\ker k\subseteq\ker W.
\]

The first is restriction of the differentiated-scalar equation. The
second follows because its tested spectator scalar bracket remains a
scalar-bracket image after the marked split. For the prescribed scalar
functional, replacing that spectator bracket by its matter primitive
produces the two terms \(T,M\) of \(Q_0A\). The native identities give

\[
\begin{aligned}
\eta Q_1M
 &=\eta Q_1Q_0A
 =-\eta Q_0Q_1A
 =-\lambda Q_1^2A\\
 &=\lambda(Q_0Q_2+Q_2Q_0)A=0.
\end{aligned}
\]

The first equality uses \(Q_1T=0\); the last uses \(\lambda Q_0=0\)
and the same one-second-jet exclusion on \(Q_0A\). Thus \(h\in\ker W\)
on all spectator colours, before any finite-colour relation is imposed.

The archived full-row Gram results and five independent exact null
columns supply

\[
\operatorname{rank}D=234,\qquad
\operatorname{rank}W\ge149,\qquad
\dim\ker k=87,\qquad
\dim k(\ker D)\ge3.
\]

Consequently

\[
3\le\dim k(\ker D)
\le\dim k(\ker W)
=\dim\ker W-87
\le239-149-87=3.
\]

The image equality follows. A single \(\widehat h\in\ker D\) therefore
extends the prescribed scalar values, vanishes on the differentiated
scalar images, and already kills the pure-ghost images. On the entire
663400-dimensional source cochain space,

\[
\eta Q_1=\widehat hQ_0,
\qquad
\lambda(d_2[X])=-\widehat hQ_0X=0.
\]

The target is one dimensional and \(\lambda(S^7)\ne0\). This proves the
zero incoming map on the full required second page. It does not require
the dimension of the source quotient or an independent choice of
correction for each source class.

The joint annihilator has dimension

\[
(239-234)-3=2.
\]

Thus the source image, source cycles and admissible source/correction
pairs have dimensions

\[
\begin{aligned}
\operatorname{rank}Q_0&=(79101-239)+(239-87)+(87-2)=79099,\\
\dim\ker Q_0&=663400-79099=584301,\\
\dim\{(X,X_1):Q_0X=0,\ Q_0X_1=-Q_1X\}
 &=584301+20936=605237.
\end{aligned}
\]

These are cochain and solution-space dimensions. They are not the
dimension of the second-page source quotient.

## Independent third- and fourth-order branching

[f4_branching.py](f4_branching.py) independently reproduces the complete
branching for orders one through four. It uses integer polynomial
arithmetic: the two-row Schur polynomial is computed from the
two-by-two Jacobi–Trudi determinant, multiplied by the flavour alternant,
and its strictly decreasing exponent coefficients are extracted. It
imports neither the symmetric-group character engine nor the F4 native
backend. Every multiplicity agrees, including the four first-correction
types and all ten types at each of orders two, three and four.

The [new complete colour inventory](../f4_higher_inventory_20261212/REGISTRATION.json)
and these independently checked branching coefficients give:

| Incoming order | Full Taylor types | Adjacent lengths | Full cochain dimensions |
|---|---:|---|---|
| 1 | 4 | 13, 14, 15 | 93168, 23895, 2959 |
| 2 | 10 | 14, 15, 16 | 2558557, 663400, 79101 |
| 3 | 10 | 15, 16, 17 | 21346195, 5584247, 658486 |
| 4 | 10 | 16, 17, 18 | 62411166, 16449134, 1946077 |

The two possible higher Taylor source types that match the target's
shifted highest weight are

\[
(4,4,3,3,3),\qquad(3,3,3,3,3,3).
\]

Their adjacent dimensions are respectively

\[
(333841,101602,14062),\qquad(88602,29305,4707).
\]

Every other Taylor type remains listed in the full inventory. The F4
colour character dimensions themselves are inherited from the new
inventory engine; this independent review checks their branching
weights and sum, not a second implementation of the F4 Weyl calculation.

## All higher correction slots and the actual remaining equations

For incoming order \(r\) and correction number \(k\), with
\(0\le k\le r-1\), the native charge, length and Taylor degree are

\[
\begin{aligned}
&(7-r+k,7-r+k;r-k,r-k,r-k),\\
&13+r-k,\qquad14+r-k.
\end{aligned}
\]

Every correction again has exactly one second jet. On each of these
corrections, an order-\(j\) bare kernel with \(j\ge2\) contracts
\(j+1\) letters. The available flavour degree is at most \(j+2\), and

\[
j+2<3j\qquad(j\ge2).
\]

All such bare actions vanish term by term. The complete third-order
problem therefore has the exact equations

\[
Q_0X_0=0,\qquad
Q_0X_1=-Q_1X_0,\qquad
Q_0X_2=-Q_1X_1,
\]

with terminal obstruction \([Q_1X_2]\); the fourth-order problem adds

\[
Q_0X_3=-Q_1X_2
\]

and terminal obstruction \([Q_1X_3]\). All allowed homogeneous
corrections and earlier-page images still enter these coupled equations.
The vanishing of the bare higher kernels does not decide these induced
maps.

In particular the first correction for order three lies in the complete
663400-dimensional order-two slot. Its classical image has codimension
\(79101-79099=2\). Those two terminal classes can obstruct the next
correction. The established second differential at \(S^7\) does not
assert that these new obstructions vanish.

Finally the full Taylor Ward selection would require the highest
partition \((7-r,7-r,3^r)\). For \(r=5,6,7\), its first two rows have
length below three and cannot contain the required lower rows. For
\(r\ge8\), the dotted source charges are negative. Thus, under the
same native Taylor Ward identity, only orders three and four remain
after the established first- and second-order results.

## Exact routing of the next third-order calculation

The existing identities do not prove that the third differential is
zero. Its allowed Taylor type has 101602 source cochains. The three
second-jet alternatives have respectively nine, seven and seven
fermionic letters, so their odd parity permits the action into the even
target. Neither the known covariance nor this parity test removes the
third-order channel. A cochain count also does not prove that its
classical source cohomology vanishes.

There is a precise next test that uses the existing certificate. The
five saved columns span \(\ker D\). Their scalar restrictions have rank
three. Impose the actual prescribed scalar values \(k(h)\), retaining
the entire two-dimensional affine family of possible \(\widehat h\).
Those prescribed values must come from the first Ward data; an arbitrary
saved kernel column is not a normalized solution.

The two homogeneous directions \(\ker D\cap\ker k\) are exactly the
dual classical cokernel in the 79101-dimensional intermediate terminal
space. Composing them with \(Q_1\) supplies the two tests for whether a
third-order source has a first correction. Their composed rank on the
third-order source is not known and need not be two. Once those tests
vanish, terminal surjectivity in the 2959-dimensional next slot guarantees
the second correction. Thus a complete zero decision can be made by
adjoining those two compatibility rows to the complete third-order
\(Q_0\) matrix and asking whether the row \(\widehat hQ_1\) lies in its
row space. The uncompressed matrix has 658488 rows and 5584247 columns;
no dense assembly is required by this formulation.

Equivalently, allow both homogeneous changes of \(\widehat h\) and seek
a covector on the complete length-17 space whose composition with
\(Q_0\) is \(\widehat hQ_1\). The new terminal tensors have nine first
scalars, four first ghosts of each dotted species and the scalar flavour
shape \((3,3,3)\). Such a covector must kill every pure-ghost bracket,
match the prescribed values on every matter-fermion split, and vanish
on every differentiated-scalar split. This is the exact next native
extension problem. Its tensor matrix is not contained in the old
six-scalar, five-plus-five-ghost certificate.

Changing \(\widehat h\) by a homogeneous direction changes its target
row by a compatibility row. On any source admitting a correction that
change is zero, since \(Q_1X_0=-Q_0X_1\). Therefore an obstruction found
for a fixed \(\widehat h\) on unrestricted classical cycles is not yet
a positive third differential. A nonzero certificate must also satisfy
both compatibility tests and survive the earlier source quotients.
Conversely membership in the augmented row space proves zero on every
admissible source and hence on the complete third-page quotient.

## Reproduction

```sh
python -B algorithms/physical_products_20261212/f4_archive.py
python -B algorithms/physical_products_20261212/f4_branching.py
```

The [archive receipt](f4-archive-review.json) and
[branching receipt](f4-branching-review.json) contain the exact pins and
outputs. This review adds no separate score and makes no physical energy,
instanton, positive third-order or positive fourth-order claim.
