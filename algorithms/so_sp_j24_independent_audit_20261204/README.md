# SO(7)/USp(6), j=24: independent verification and integration

> **Subsequent strict replay, 2026-12-04:** [the full quantum-ring audit](../quantum_ring_strict_audit_20261204/README.md) now reruns the finite-colour primitive, the −112 relation, the upper/lower cohomology ranks and the empty incoming source. It also evaluates the direct marked product and supplies a 9,638-term boundary after explicit highest-weight projection. The raw ordered correction is not literally highest-weight; the follow-up records and repairs this omitted comparison step. The older worker limitations below are retained as historical provenance.

2026-12-04. This is an additive audit of the user-supplied packet
`so_sp_j24_verification_2026-12-03.zip` (2,166,653 bytes, SHA-256
`17f3d66130d98421fdb4111d023e89558d08f928623ecaf420b87f1a4038732f`).
The original packet remains the external input; the multi-megabyte raw operator arrays
are not duplicated in this commit.

## Prior result versus new evidence

The core operator relation is **not a new discovery**. It was already proved over Q in
[the historical BMN 633 release](https://github.com/lbotao399-stack/quantum-lifts-results/blob/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/README.md).
In its exact normalization, Q0 K = P0 in USp(6), and
[P1 - Q1 K] = -112 [omega_low]. The historical proof already includes the
formal H^9 = 7760-4492-3268 = 0 argument, exact 2689-coordinate returned
primitive, and all-order formal survival by the ring theorem and the incoming
source exclusion. See also the [rational omega and dual](../fortuitous_duals_20261123/positive_sector/README.md).
The uploaded packet builds on those fixed commits. The SU(2) j=24 contributions
in nonperturbative-lift are a different charge/group problem.

New independently checked evidence: an offline character calculation with two
finite-field primes and explicit trace-word upper bounds; literal signed
cyclic/reversal Q0 and three raising equations for 156 supplied integer
polynomials; exact Cartan polynomial expansion (no random matrix evaluation);
and an additional SO BMN 3680-term polynomial closure and Cartan-zero check.
The input archive manifest has 141 matching entries; 58 included historical
inputs also match the archived SHA-256 and Git blob IDs. The historical manifest
lists 229 inputs, 171 not physically present in the packet and intended to be
restored by its pinned setup. These 58 matches are against the packet manifest,
not an assertion that all 229 remote files were independently downloaded.

## Exact character calculation

For the physical charges Delta=11, J1=J2=1, R=(5,2,2), each slice has
mu=(s,s;6-s,3-s,3-s) and central letter length 10-s. The character calculation
also evaluates the neighboring lengths in the Q0 complex. The complete
28-entry table, computed anew on the review worker:

| s | lengths | SO(7) | USp(6) |
|---|---|---|---|
| 0 | 8,9,10,11,12 | 929,1863,1837,772,107 | 929,1861,1832,770,107 |
| 1 | 8,9,10 | 7146,7306,3622 | 7142,7294,3610 |
| 2 | 7,8,9 | 4216,4683,2418 | 4216,4678,2412 |
| 3 | 6,7,8 | 386,476,250 | 386,476,249 |

Two primes 998244353 and 2013265921, exact 32^3 torus average, exponent
bounds 17 (B3) and 30 (C3). The largest independent word upper bound is
166440960, less than either prime. Count ordered letter sequences and all
cuts into traces, using the classical invariant-theory trace spanning property
for adjoint matrices of B3/C3 (an odd-dimensional SO epsilon must occur in
pairs). The Weyl highest-weight projection uses the shifted weight
lambda+rho-w(rho), rather than w(lambda+rho)-rho, which is equivalent by Weyl
invariance. This is a character certificate, not a differential rank
certificate. The 28 entries are cochain dimensions, not 28 complete sectors.

## Integer operator checks

| packet certificate | polynomials | total trace terms | literal Q0,E1,E2,E_L zero | Cartan rank mod 1000003 |
|---|---:|---:|---|---:|
| reversal_Sp_r0_Y10_seed3 | 20 | 1506 | yes | 20 |
| reversal_Sp_r2_Y8_seed2 | 129 | 6576 | yes | 129 |
| reversal_SO_odd_r3_Y8_seed3 | 7 | 20 | yes | 6 |

The last row is the SO target, not seven independent Coulomb classes.
The Cartan map has rank six; the archived integer kernel vector
(0,0,-1,2,1,0,0) is an additional useful non-Cartan control. The seven
finite-colour class independence claims use the packet's boundary-rank
evidence, not the Cartan rank. All 156 literal closure and raising identities
were recomputed in the rank-independent graded cyclic/reversal algebra.
Cartan restriction annihilates Q0 boundaries, since Cartan letters mutually
supercommute. Thus the first two ranks give rational cohomology lower bounds
20 and 129 and exhibit ordinary trace-covering monotones. No inference
"Cartan-zero implies fortuitous" is allowed.

The separate 3680-term SO BMN integer representative was converted using the
declared Taylor signs for (phi1,phi2,phi3,psi1,psi2,psi3,f):
(+,+,+,+,-,+,-). Exact Q0 and raising residuals and rank-three Cartan
polynomial are all zero. Non-exactness uses the archived finite-colour
augmented-rank proof (1151 to 1152), not this Cartan-zero test.

## Scope of the classification

The supplied Sp ranks imply upper bounds (20,1,129,0) on the four central
cohomology dimensions. Combining the independently verified 149 monotones
with the archived rational returned dual certificate for the exceptional
nine-letter class gives the stated exact split, conditional on the saved
finite-colour rank witnesses. The rank-bound-to-Q argument is valid only for
integer/rational highest-weight input lifts, as the packet explicitly audits.
The independently replayed character dimensions alone do not certify
4336,2957,2591,1958,267,209 as differential rank lower bounds.
The fresh packet receipts for the 1832-coordinate primitive and 2689-coordinate
returned relation are secondary verification evidence, not newly executed
finite-colour replays on this review worker.

The SO source H=21 follows from the previously certified boundary ranks and
Q0^2=0. The full SO cohomology/survivor table (21,0,130,0)->(21,0,129,0)
is from the cited historical/literature computation, not reconstructed here.
No entire j=24 census is claimed. No new primitive fortuitous family, positive
higher differential, new held-out duality prediction, or score increment.
L-F06 still requires a complete matched window and three prospectively
frozen and independently verified new predictions.

The quantum-product argument is conditional on the formal ring theorem and
its physical identification; S-duality further needs the protected-generator
dictionary and product covariance. Dividing P-QK by hbar produces a closed
formal series whose leading class is nonzero. Ingoing differentials must be
excluded separately, as in the archived proof. The result is not an instanton
calculation and not an unconditional global identification along the physical
conformal manifold.

## Replay

`python replay.py` (Python 3, NumPy) computes all 28 character dimensions offline.
`python replay.py /path/to/extracted/so_sp_j24_verification` additionally replays
the literal integer identities and Cartan polynomial ranks from the original
packet's four JSON operator files. The original worker executed a stand-alone
implementation of these tests successfully. The packet's complete rank and
quantum-product replay still requires its pinned upstream repos and FLINT
3.6.0; DNS/network and python-flint were unavailable on the review worker.
Do not substitute saved booleans for fresh full finite-colour replay.

## Transferable methods

1. Use exact Weyl character dimensions and modular lower-rank witnesses with
   rational HW lifts to close characteristic-zero cohomology dimensions.
2. Impose rank-independent graded trace reversal before formal kernels.
   Q0 preserves the unordered per-trace total spacetime/flavour bidegrees;
   compute each signature block separately, reconstruct rational kernels,
   and verify every closed representative over Z. This reduces memory
   without dropping homogeneous solutions. It does not yet establish a
   benchmarked speedup on the generic solver.
3. For descendant transport, a certified return functional can establish
   non-exactness without a new full rational solve. Equivariance and exact
   normalization must be checked.
4. For S-duality, compare actual quantum products rather than just survivor
   dimensions. A classical product relation can become a nonzero quantum
   class after subtracting its classical primitive and removing a formal
   coupling zero. Keep this mechanism distinct from a positive lift.

Provenance: supplied 2026-12-03 archive; historical commits
9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9 and
8f546baf1b60121e15b0806ef87f02aeee190068; upstream fortuity-ai
4256f207986029540060fb44dd494746828f65ce. Independent review performed
2026-12-04; no upstream modules imported by the independent replay.
