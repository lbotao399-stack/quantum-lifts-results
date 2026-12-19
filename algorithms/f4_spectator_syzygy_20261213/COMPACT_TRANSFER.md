# Compact exact three-column transfer operator

This calculation supplies the previously proposed compact transfer operator in
GLOBAL_EXTENSION.md, including the literal native exterior signs. It is an
equivalent kernel equation on the complete first-pair spectator domain,
not a projector, and not an augmented rank or differential result. It
does not remove any spectator copy or homogeneous dual coordinate.

## Derivation

Use the same ordered three exterior columns of degree (3,3,3). Write
\(E_{ij}\) for the existing column transfer from column \(j\) to column
\(i\), implemented as insertion after removal in the full exterior word.
Let \(e_{ab}^{(i)}\) be insertion of colour \(a\) after removal of colour
\(b\) in column \(i\) alone, and \(N_i\) its degree operator. The colour
labels range over all 52 native basis colours. Define the following
two-column exchange operator (the notation is local to this derivation):
\[
 \Omega_{ij}=\sum_{a,b=1}^{52}e_{ab}^{(i)}e_{ba}^{(j)}.
\]
For \(i\ne j\), the exterior creation/annihilation anticommutation
identity in the complete ordered exterior word gives
\[
 E_{ij}E_{ji}
 =\sum_{a,b}c_{ia}^{\dagger}c_{ja}c_{jb}^{\dagger}c_{ib}
 =N_i-\sum_{a,b}c_{ia}^{\dagger}c_{ib}c_{jb}^{\dagger}c_{ja}
 =N_i-\Omega_{ij}.
\]
There is no colour metric insertion in this identity: the paired
indices are the canonical identity on the colour vector space, and
the formula holds in every native basis. Both exterior factors
preserve degree and hence have no residual inter-column sign.

Consequently on the full balanced domain,
\[
 E_{13}E_{31}+E_{31}E_{13}
 +E_{23}E_{32}+E_{32}E_{23}
 =12I-2(\Omega_{13}+\Omega_{23}).
\]
The first-pair spectator satisfies both \(E_{12}=E_{21}=0\).
On this domain the displayed operator is exactly the full column
quadratic Casimir minus 27. Choose the auxiliary positive Hermitian
form in which the literal ordered exterior words are orthonormal.
This is used only to prove a kernel identity, and does not alter
the physical/native metric in any other equation. Here
\(E_{ij}^{*}=E_{ji}\), so
\[
 \langle v,(12I-2\Omega_{13}-2\Omega_{23})v\rangle
 =\|E_{31}v\|^2+\|E_{13}v\|^2+
   \|E_{32}v\|^2+\|E_{23}v\|^2 .
\]
Over the rationals, the complete zero equation is therefore
equivalent to all four literal remaining transfer equations.
At equal column degrees the adjoint transfer equations follow
also from \([E_{ij},E_{ji}]=N_i-N_j=0\) on the balanced domain.
This is precisely the full three-column kernel, with all native
coordinates available. No polynomial spectral idempotent is used.

In addition,
\[
 \Omega_{13}+\Omega_{23}
 =\sum_{a,b}(e_{ab}^{(1)}+e_{ab}^{(2)})e_{ba}^{(3)}
\]
commutes with the two first-pair transfers, since the simultaneous
colour action on the first two columns commutes with their column
action. It commutes with the simultaneous colour action on all three
columns by contraction of the complete pair of colour indices.
Hence its output on any complete F4 highest tensor remains in the
same full highest domain and the first-pair spectator kernel. This
justifies computing a square endomorphism on the **entire** existing
highest-coordinate domain rather than writing the oversized transfer
codomain. In particular the output may be read back with the complete
spectator seed coordinate inverse already proved in PR22. The full
matrix must sum all spectator types and copies before any equation
is tested; the exchange can couple different spectator types.

## Concrete integer implementation and independent controls

In the compact operator on one balanced exterior basis word, iterate
the three occupied colours of the third column and the three occupied
colours of the first or second column. Apply each pair of replacements
with its exact local insertion/removal sign, and add the diagonal
contribution. This requires at most 18 candidate paired replacements,
independent of the colour dimension. Repeated colours are included:
equal colours give diagonal terms, while a replacement creating a
duplicate exterior letter is zero. The output lies in the original
balanced exterior domain.

The accompanying JavaScript is executed using BigInt coefficients and
bit masks. A separate direct implementation uses the full global
exterior word of three blocks and computes the sign of each literal
transfer by counting occupied earlier slots. It does not use the
exchange formula. Exact sparse output equality is tested, rather
than a selected minor or a modular residue.

* On the complete five-colour balanced exterior domain, all 1000
  basis words pass 6000 two-transfer composition identities, 1000
  full compact identities and 2000 first-pair commutator identities.
* For 52 colours, all 39 possible incidence patterns of three
  three-element colour subsets are enumerated (by the seven
  nonempty membership masks), with three distinct native colour
  labelings of every pattern. All 702 two-transfer identities,
  117 full compact identities and 234 commutator identities pass.
  Colour permutation equivariance also follows from the exterior
  derivation identity; the incidence check is not a claim that all
  52-colour words were individually enumerated.

From the root of this branch:
~~~sh
node algorithms/f4_spectator_syzygy_20261213/compact_transfer_control.js
~~~

See compact-transfer-control.json for the executed receipt. The
identity, positive-form kernel proof, and independent literal
composition implementation are separate from the older Weyl dimension
or rank calculations.

## Next integration and limits

The next step is to assemble this compact operator on each full
highest seed space, using the complete coordinate identification
of TEN_TYPE_SPECTATOR_PROOF.md. The existing exact inverse can
reconstruct needed input coefficients; the native exchange formula
can then compute the output coefficients in those same complete
coordinates. As a first actual F4 control, reproduce the full
296-column kernel and its 37 independent scalar copies against the
already published literal transfer solution, then the 1276-column
case. The operator equality above does not itself construct these
coupled matrices or substitute for checking their full native
residuals.

This checkpoint chooses the compact-transfer construction rather
than duplicating the active long scalar generation. It supplies
an exact operator and reproducible sign checks, not a measured
speedup, a complete F4 scalar kernel, a full matter match, an
augmented membership decision, or a fourth-order result. The two
old homogeneous dual freedoms and both compatibility rows remain
mandatory; all 30117 augmented variables remain available. No
canonical gate or score changes. The SU3 level-29 chain and the
through-level-30 second-order window are already decided on PR22;
no duplicate computation is made.
