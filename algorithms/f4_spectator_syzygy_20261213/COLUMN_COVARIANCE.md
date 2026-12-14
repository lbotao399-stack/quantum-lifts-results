# Full-column covariant inhomogeneous matter equation

This is a direct equivalent normal-equation formulation of the
remaining matter/straightening problem, not a new rank bound. It avoids
the separate transfer-correction equation for a particular solution of
the three uncoupled matter contractions. The actual old five-column
coefficients have not been assembled, and the third-order augmented
membership is still open. Canonical score: 76/100.

## Full exterior presentation and its literal brackets

Use the native colour algebra, metric, exterior convention and old
affine family of THREE_COLUMN_MATTER.md. Temporarily concatenate the
three exterior species in their original column order. Let
\(a_{i,b}\) remove the colour \(b\) in species \(i\), with the
literal global exterior sign, and let \(c_{i,b}\) insert that colour.
They obey the ordinary exterior creation/annihilation relations.
The scalar column transfer is
\[
T_{pq}=\sum_b c_{p,b}a_{q,b}.
\]
For \(i,j\in\{1,2,3\}\), define the adjoint-marked contraction
\[
B_{ij}=\sum_{a,b}[e_a,e_b]\otimes a_{j,b}a_{i,a}.
\]
Here the bracket is an *external output mark* and the other seven
scalar slots are not contracted. The original ghost factors are
untouched. The ordered definition gives \(B_{ij}=B_{ji}\) and
\(B_{ii}=2K_i\), with the complete native \(K_i\) of the earlier
local proof. The factor of two is literal double counting, not a
change to the original matter equation.

The anticommutation relations give the entire operator identity
\[
[T_{pq},B_{ij}]
=-\delta_{pi} B_{qj}-\delta_{pj}B_{iq}.
\]
This can also be checked on the complete degree-two exterior domain:
the commutator is itself an operator with exactly two annihilators,
so those coefficients determine the identity on every exterior
degree, with all spectator signs. No colour or flavour component of
the unknown is discarded.

On a straightened tensor \(H\), the off-diagonal \(T_{pq}H\) all
vanish. Thus if the actual same-column data are \(K_iH=R_i\), the
*only* possible complete mixed data are
\[
B_{ii}H=2R_i,\qquad
B_{ij}H=-T_{ij}R_i=-T_{ji}R_j\quad(i\ne j).
\]
These are exact identities between full coefficient tensors, not
additional independent unknowns or a replacement of finite-colour
relations.

## The flavour relations of the actual RHS

The RHS here is the pullback of the actual functional
\(\widehat h Q_1\) on the invariant matter source, not an arbitrary
collection of three compatible local tensors. The two unmarked
determinants and the scalar paired with the complementary matter
fermion span the invariant source flavour contractions. In the
dual exterior presentation the unmarked columns are already
straightened. In addition
\[
T_{pq} R_i=0\quad(p\ne q,\ p\ne i).
\]
For \(q=i\) this is the adjoint of the transfer from the full column
into the singleton. In the source presentation that transfer
alternates four scalar flavour labels, three of the unmarked
determinant and the one paired with the matter letter. The alternating
sum vanishes because the flavour space has dimension three. For
\(p,q\ne i\) it is ordinary determinant straightening. These are
literal flavour identities on the source, so they hold for its
evaluation by *every* old functional, before numerical expansion of
its colour coefficients. They do not require discarding the
one-loop terms in which the active scalar is a spectator.

Exchanging two column blocks acts on the concatenated exterior
presentation with the sign from swapping their odd lengths. The
ordinary determinant factors are symmetric under exchange and the
same matter mark is relabelled. For distinct \(i,j\) the signed
column exchange
\(\exp(T_{ij})\exp(-T_{ji})\exp(T_{ij})\)
therefore carries \(R_i\) to \(R_j\): the odd-length block sign
and the sign on the exchanged column cancel. All these operators
are finite on the exterior algebra. The weight of \(R_i\) on
columns \(i,j\) is \((1,3)\), and \(T_{ji}R_i=0\).
The elementary two-column raising/lowering relations then give
\[
T_{ij}^2R_i=2R_j,\qquad
T_{ij}R_i=T_{ji}R_j .
\]
Indeed \(T_{ij}\) raises a vector of lowest weight \(-2\);
the third raising is zero, the signed exchange is the second
raising divided by two, and lowering that second raising gives
twice the first. The two other scalar columns' transfers remain
literal operators. This proves the consistency of the mixed
definition above without invoking a state-selection operator.

Denote the prescribed full pair-valued family by \(A_{ij}\),
where \(A_{ii}=2R_i\) and \(A_{ij}=-T_{ij}R_i\) for \(i\ne j\).
The same transfer commutator and the preceding relations give
\[
T_{pq}A_{ij}
=-\delta_{pi}A_{qj}-\delta_{pj}A_{iq}\qquad(p\ne q).
\]
For example \(T_{ji}A_{ij}=-2R_i\);
\(T_{ij}A_{ij}=-2R_j\); and for \(i,j,q\) distinct,
\(T_{iq}T_{ij}R_i=T_{ij}T_{qi}R_q=-T_{qj}R_q\).
If \(p\notin\{i,j\}\), the transfer commutator and the
unmarked annihilation relations give zero. This proves every
off-diagonal case; the diagonal weights are fixed by the seven
remaining letters. These relations should still be checked
coefficientwise when the actual RHS is assembled.

## Direct complete normal equation

Use an auxiliary positive rational word form, identical on all
three scalar species, with the external mark carrying the same
colour form. For the gauge-equivariant implementation one can use
the positive contravariant colour form \(B(x,\theta y)\) from
../f4_seventh_extension_20261212/TENSORS.md. Its transpose
preserves gauge intertwiners. In the executed checks below the
ordinary coordinate word form is used only for verifying the
exterior identities; it is not a new physical normalization.
In either form \(T_{pq}^{\dagger}=T_{qp}\); dagger in this
section denotes the transpose for the positive solving form,
not the original physical metric transpose.

On the full nine-scalar domain form
\[
\mathcal N=\sum_{i,j} B_{ij}^{\dagger}B_{ij},
\qquad
F=\sum_{i,j}B_{ij}^{\dagger}A_{ij}.
\]
The ordered sum contains each mixed pair twice. The commutator
above and its transpose prove
\[
[T_{pq},\mathcal N]=0,\qquad T_{pq}F=0\quad(p\ne q).
\]
In the first identity the four sums cancel in pairs after renaming
indices, and in the second the derivative of \(A_{ij}\) cancels
the commutator of the transpose. The balanced diagonal weights
are also preserved. Thus the normal equation with the *actual*
inhomogeneous data takes place directly on the complete straightened
scalar domain, rather than requiring a non-straightened local
particular solution and a separate correction for its transfer
residual.

This is a linear equation, not a spectral selection or a claim
that the normal equation by itself solves the matter equation.
For any rational solution \(\mathcal N H=F\) in the complete
straightened domain the identity
\[
\sum_{i,j}\|B_{ij}H-A_{ij}\|^2
=\sum_{i,j}\|A_{ij}\|^2-\langle H,F\rangle
\]
holds. The nonnegative left side is exactly zero if and only if
every original matter equation holds. Conversely a full matter
solution satisfies the normal equation and the norm identity.
The exact scalar equality is a complete consistency test, not
a partial rank witness. Every solution of the homogeneous normal
equation is in the full common kernel of all six contractions,
by positivity. It must remain free when imposing the other equations.

For a simultaneous solve, append the differentiated-scalar rows
with zero RHS and all original ghost, spin and invariance equations
if those have not already been included in the domain. On the
complete straightened domain one may equivalently form the Gram
system of this stacked literal map in any complete rational
coordinate basis, using the same positive form on the complete
row data. The same identity checks the whole stacked residual;
no representative of the homogeneous kernel is fixed. Both old
homogeneous parameters can be included as unknowns by putting
the two corresponding RHS columns on the left side of the stacked
map. The three prescribed old scalar values and both compatibility
rows remain mandatory. This is an exact route to the original
augmented membership, not its completed solve.

No claim is made that applying the normal operator to an
arbitrary non-straightened tensor selects the required module.
The point is its commutation with the literal transfers and the
covariance of the inhomogeneous data. Nor is a measured resource
improvement claimed: applying the normal equation on nine scalar
colours and eight ghost colours may itself be expensive.

## Executed native checks

[column_covariance_control.js](column_covariance_control.js)
authenticates the pinned 52-colour input and constructs the
ordered and unordered annihilator formulas independently. All
12,090 degree-two global exterior words, 435,240 complete
transfer/bracket coefficient comparisons and 312 complete
transpose columns pass. The full transpose check enumerates the
literal degree-two bracket outputs independently of insertion.
The local execution decoded the native compressed input with
length and CRC checks; the portable replay checks its SHA-256.

The three original native controls from THREE_COLUMN_MATTER.md
were then evaluated on all six bracket maps and all 36 transfer
commutators. The mixed RHS reconstructed solely from the
same-column data agrees coefficientwise with the direct
annihilator calculation. The full normal RHS is straightened
under all six transfers in every control; the independently
computed sum of squared RHS coefficients gives exactly the same
integer as the direct normal pairing.

| Cube in native colour words | Source terms | Normal RHS terms | Normal pairing |
|---|---:|---:|---:|
| (0,4,7) | 1 | 136 | 24 |
| (0,4,8) | 1 | 139 | 24 |
| (0,4,7)+2(0,4,8) | 8 | 1067 | 3000 |

All arithmetic on coefficients is BigInt. The controls verify
literal normal RHS covariance and signs on actual F4 brackets;
they do not purport to be the actual old invariant affine
functionals or an independently reviewed page-map certificate.

Reproduce from the root:
~~~sh
node algorithms/f4_spectator_syzygy_20261213/column_covariance_control.js
~~~
Compare with [column-covariance-control.json](column-covariance-control.json).

The actual next calculation is to assemble the original five
old-functional matter RHS, verify their native flavour relations,
and solve the stacked normal equation with both free parameters
and all original rows. The resulting full residual must be zero,
or a nonmembership certificate must cover the actual source page.
The fourth-order chain remains contingent on third-page survival.
The full SU3 second-order window through level 30 is already
decided on PR22, so no duplicate level-29 computation is made.
No score, gate, budget or ledger changes.
