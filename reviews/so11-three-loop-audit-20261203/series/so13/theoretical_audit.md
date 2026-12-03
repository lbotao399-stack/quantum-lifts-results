# SO(13), level 42: fresh replay and mathematical scope

Audit date: 2026-12-03. Scope: undeformed N=4 SYM in the pinned relative holomorphic-jet complex. The notation Ga, Gb, R, h, H, T, x0, x1, x2, x3, P, Gamma, zeta, lambda, m and S retains the meanings and normalizations in the archived `README.md` and `CHAIN_CERTIFICATE.md`.

## 1. Authenticated inputs and freshly executed work

The evidence commit is `e1d184d388c588c0a5a825a19ecbca4e24427242`, path `reviews/dot-orthogonal-d3/so13-j42-replay.tar.gz.b64`, Git blob `c07145ad147a8a9f0e7f77439db283e295f88640`. The decoded archive has SHA256

    66e1080b0f98d83688e0545730aa1103fd0ea435e8a8b8c81077f4185c61bfeb

All 32 member hashes in its manifest were checked. The pristine extracted copy is `so13-j42`; all computation took place in separate copies. `bash replay.sh full` exited with status zero. It compiled the original endpoint walker, regenerated both Gram14 sources, differentiated both graded reversal primitives, evaluated the native N=13 one-loop contraction and strict six odd return operations, projected both symmetries, checked the full Gamma vector against the literal finite tail, repeated this with the alternative primitive, and checked three raw P/Q1 interchange controls.

The following quantities were recomputed, not copied from historical output:

| Quantity | Ga | Gb |
|---|---:|---:|
| Weighted matching continuations | 2736464640 | 15186666240 |
| Emitted raw words | 102341 | 205640 |
| Orthogonal canonical source words | 1203 | 3280 |
| Primitive terms, first choice | 7449 | 20112 |
| Active matter-fermion terms, first choice | 4985 | 13768 |
| Primitive terms, alternative choice | 8643 | 24863 |
| Active matter-fermion terms, alternative choice | 5189 | 15305 |
| Nonzero full Gamma coordinates | 89 | 122 |
| Published zeta score | 1843200 | -5529600 |

All four freshly generated score payloads agree exactly with their pinned archived payloads. The two different primitives give identical complete Gamma vectors and identical scalar scores, despite having different primitive supports and intermediate contractions.

The finite-tail coefficient source, which `replay.sh` normally reads from its archive, was also rebuilt separately. The nested authenticated `saturation-weighted-generators.tar.gz.b64` contains the original weighted Gram12 constructor. Running `coefficient_saturated.py` rebuilt all nine endpoint templates and all 21 terms of the determinant-squared flavour invariant. All nine template hashes match the archived manifest. The regenerated singlet archive is byte-identical to the pinned one, with SHA256

    b68375297c0c976846dd7a972dfc1bb4326a3ee9a4c49bd9f3b86b97499a4720

The four coefficient supports are 255,156,48,5. Fresh `verify_singlet.py` gives zero for every one of the 32 flavour and dotted generator residuals. Fresh `enumerate_saturated.py` reproduces the exact signed endpoint orbit catalogue. Thus the finite-tail calculation does not rest only on stored numerical coefficients.

Machine-readable evidence is in [full_replay_receipt.json](full_replay_receipt.json). Raw output and source-rebuild logs are retained alongside it. The portable [replay_saturation.py](replay_saturation.py) rebuilds the complete finite-tail source offline from the authenticated nested archive.

## 2. Exact third-page coefficient in the existing convention

The actual unpadded p=7 tail has 255 inert terms and 122 complete Gamma coordinates. Its native score is

    n64(T) = -147456,
    Gamma(T)[AB.AB.AB.AB.AB.CC.DD.EE] = -24576,
    (-147456)/(-24576) = 6.

Consequently the archived finite covector is exactly

    64 zeta = -n64 + 6 Gamma[AB.AB.AB.AB.AB.CC.DD.EE].

The implementation explicitly removes the old high-factor-only Gamma guard before calculation. The matched vector is the complete union of all 122 coordinates; no missing lower trace-count coordinates are assumed zero.

The common integer projector scale is 298598400. The published scalar denominator is

    2 * 4 * 64 * 298598400 = 152882380800.

The factors are the original half reversal primitive, the original raw-to-published Q1 convention, the n64 convention, and the exact projector scale. No audit rescaling is introduced. The two raw scores give

    281792804290560000 / 152882380800 = 1843200,
    -845378412871680000 / 152882380800 = -5529600.

For the actual combined leading relation R=Gb+(5/2)Ga, both primitive choices satisfy

    Gamma(Q1 x0^s) = 2400 Gamma(T),
    (5/2)*1843200 - 5529600 = 4608000 - 5529600 = -921600.

At the common integer denominator the numerator is

    (5/2)*281792804290560000 - 845378412871680000
      = 704482010726400000 - 845378412871680000
      = -140896402145280000,

    -140896402145280000 / 152882380800 = -921600.

The first seed alone is not claimed to define an E3 source: its 89-coordinate Gamma defect is not in the required tail direction. The two-seed combination is necessary and is explicitly tested.

## 3. The source projection does not remove relevant correction freedom

The chain slots are

| Cochain | Flavour degrees | Dotted degrees | Number of letters |
|---|---|---|---:|
| x0 | (3,3,3) | (4,4) | 16 |
| x1 | (2,2,2) | (5,5) | 15 |
| x2 | (1,1,1) | (6,6) | 14 |
| x3 | (0,0,0) | (7,7) | 13 |
| S^7 | (0,0,0) | (7,7) | 14 |

For x0,x1,x2, total flavour-plus-dotted degree exceeds the letter count by one. Thus every admissible monomial in each entire native slot contains exactly one second jet and otherwise first jets. This holds for homogeneous correction changes as well. An r-loop bare coefficient consumes 3r flavour degrees from r+1 inputs, whereas any such subset here has total degree at most r+2. For r>=2, r+2<3r, so every higher bare Qr vanishes on these complete slots. Only the complementary underived beta/scalar pair contributes to Q1. The first-scalar-derivative and second-ghost-derivative marks are inactive. The x3 slot has flavour degree zero, so every positive-order bare coefficient vanishes there too.

Both leading Gram14 determinants are literal alternating endpoint identities in physical defining dimension thirteen. Their total arity is seventeen, so every trace monomial has an odd-length trace. Reversal with all adjacent graded swaps gives Q0 hR=R. The code checks Q0(2hR)=2R on every retained canonical word, including every inactive mark. The same telescoping identity establishes the omitted terms analytically.

The raw endpoint output retains at least four trace factors. This is justified for the computed functionals. A sorted stable trace contains at most one ghost of each dotted sign; five ghosts of each sign therefore require at least five trace factors. This gives the full Gamma support floor. The iterated dual n64 has the same floor: its two intervening Q1 operations can each increase factor count by at most one before reaching the seven-factor pure target. Q0, the tree primitives, symmetry projectors and strict odd return operations preserve factor count. Q1 increases it by at most one. Leading source terms with fewer than four factors consequently contribute zero to both the complete Gamma vector and zeta. They remain part of the defined source and its exact tree primitive; the calculation does not define a different truncated cochain complex.

Passing to the inert quotient is also appropriate for these two functionals. Moving a ghost past a scalar, or exchanging two first ghosts, differs by the Q0 image of an inactive second jet. The stable Cartan map kills these images; nQ0=-mQ1 kills them because Q1 on the inactive jet is zero. Thus the quotient preserves both relevant evaluations. The subsequent scalar ordering in Gamma is the full stable tree quotient, rather than an assumption that the ordered matrix words themselves commute.

## 4. Why the finite tail is an actual relation

The weighted Gram12 base is the actual 21-term determinant-squared singlet with its signed role assignments. Appending the two specified crossed ordinary ghost edges also adds their marked endpoints to opposite determinant sides. The resulting object is a Gram14 circuit in arity sixteen, so it vanishes at N=13.

The insertion rule in the archived atlas is a literal matching recurrence: a new crossed edge contributes either the spectator trace AB or a cofactor insertion with a minus sign. Its insertion on a ghost-bearing trace vanishes in the inert quotient. On a scalar-only trace the coefficient is the number of its marked determinant edges. With two insertions the existing polynomial convention gives

    AB * G7 = C0 - 2 C1 + C2.

Every surviving term of the right side carries the displayed spectator AB. `tail_p7.py` removes that formal normalization factor and reconstructs the inert image of the directly defined Gram14 circuit. This is not an inference that AB times a physical relation equals zero and hence that the relation may be divided by AB. Such a cancellation would be invalid in general. The independent endpoint definition supplies finite-relation membership.

The audit freshly rebuilt the base coefficients and exact symmetry conditions. It did not independently enumerate every permutation of this terminal Gram14 circuit. A further independent cross-implementation comparison closes the stable finite-relation membership test: `../../independent/so13_tail_pfaffian_comparison.py` rebuilds the genuine degree-fourteen Pfaffian relation at N=13, with recipe `pattern=['pm','pm']`, `indices=[]`, `plus=[0,1,2]`, `minus=[0,1,2]`. It compares all 257 sorted commuting coordinates with the Dot tail after converting odd-factor signs and the factor of two per trace. Exactly 122 coordinates are nonzero and all 135 zero coordinates agree. The literal equality is

    Gamma(T) = -64 Gamma(the degree-fourteen Pfaffian relation).

All 257 independently rebuilt distinct-plane coordinates also agree with the archived Pfaffian row. Combining this with the source fit gives

    Gamma(Q1 x0^s)
      = 2400 * (-64) Gamma(the degree-fourteen Pfaffian relation)
      = -153600 Gamma(the degree-fourteen Pfaffian relation).

This is an alternative complete finite-relation witness for the first correction. It identifies the entire stable image, not the unprojected ordered trace polynomials; any difference with the historical tail is in the stable Q0 image. The receipt is `../../independent/so13_tail_pfaffian_comparison.json`.

## 5. Existence of the two corrections and complete earlier-page survival

The full Gamma equality permits the source's explicit stable recipe

    x1 = sp13[-H(Q1 x0^s - 2400 T)],
    x2 = sp13[-H(Q1(-H(Q1 x0^s - 2400 T)))].

Here H is the archived universal tree primitive on the kernel of the stable Cartan map. Sorting each trace by adjacent graded swaps, killing repeated odd letters with their quadratic primitive, and using odd-trace reversal leaves products of sorted even traces with locally distinct odd letters. Those stable remainder monomials are independent on arbitrarily many separate Cartan planes by the usual occupied-plane triangularity. Therefore the tested complete Gamma cancellation is sufficient for stable exactness. The next output has odd total arity fifteen and hence has no such stable remainder. Since sp13 T=0, the formulas give the literal finite equations

    Q0 x1 = -Q1 x0,
    Q0 x2 = -Q1 x1.

Earlier-page survival has an independent fresh certificate at Codex evidence pin `9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`. The receipt `../../receipts/relations/fresh_relation_replay_receipt.json` reconstructs all three SO13 finite relation rows on all 100 recorded ordered probes, obtains nonzero minor 9289728, checks the corrected second row on the full finite relation space, and tests both complete inverse-support adjoint identities on 39 and 1362 columns. An independent actual-cell rim-strip calculation gives relation dimensions 0,0,3, with 225,121,441 weighted cycle summands; see `../../independent/independent_so13_character_check.json`. Its correction subtracts the site functional at column zero with weight 1/320.

The same completeness argument detailed in the SO11 theoretical note applies: inverse support includes every possible nonzero entry of the composed covectors; character dimension plus exact independent finite relations proves quotient descent; flavour averaging preserves any possible incoming chain; odd-dimensional adjoint invariants coincide for SO and O. Thus the finite target S^7 is nonzero on E3, not just on a selected family of sources.

The numerical convention bridge between this finite dual certificate and the scored Dot source was checked directly. Evaluating Dot's `soN64` on all 432 native candidates of the Codex second row, including its 251 nonzero entries and 181 zero entries, gives

    n64 = 16 * second.

Here `second` is the archived uncorrected Codex second functional. The complete column-zero Cartan transformation has its only nonzero entry 30720 on the pivot row, whose Dot Gamma coefficient is 256. Hence the existing `site0` evaluation is

    site0 = (30720/256) Gamma[pivot] = 120 Gamma[pivot].

The corrected Dot and Codex functionals therefore agree with the exact factor

    zeta
      = -n64/64 + 6 Gamma[pivot]/64
      = -second/4 + (3/32) Gamma[pivot]
      = -(second - site0/320)/4.

Thus the full finite-relation annihilation and earlier-image test is transported to precisely the functional used to compute -921600. This is stronger than observing that some correctly normalized covector exists. The complete numeric bridge is `dual_bridge_complete_scores.json`; the complete 257-entry Cartan-column check is `../../independent/so13_site_coordinate_bridge.json`. The two programs `prepare_dual_bridge.py` and `check_dual_bridge.js` preserve both source conventions. Both stored rows operationally normalize the canonical trace tr(lambda_minus lambda_plus)^7, even though the Codex prose uses the opposite ordering.

In the archived Dot convention, the dual equations give

    lambda Q1 x2 = -m Q1 x1 = zeta Q1 x0 = -921600.

For two choices of corrections, Q0 delta x1=0 and Q0 delta x2=-Q1 delta x1 imply that the change of this pairing is zero by these complete finite dual identities. Thus homogeneous changes cannot remove the obstruction. Together with nilpotence of the declared quantum differential, the nonzero E3 target also proves nontriviality of the source on E3. The optional terminal pure-ghost primitive gives

    Q0 x3 = -Q1 x2 - 921600 S^7,
    Q1 x3 = 0,
    Q(x0+hbar x1+hbar^2 x2+hbar^3 x3) = -921600 hbar^3 S^7.

## 6. Precisely bounded conclusion

No discrepancy was found in the exact SO13 coefficient, complete first-correction moment test, second-correction existence argument, or fresh finite earlier-page certificate. The original full replay and the finite-tail source reconstruction both passed, using the original normalization.

The grouped Gram14 enumeration was freshly executed and its grouping rule was checked algebraically: it groups only unvisited identical even vertices with both marked endpoints on the same determinant side; exchanging vertices changes two determinant endpoint pairs and has even sign, while reversing one local edge changes both the determinant sign and skew-transpose sign. The historical grouped-versus-ungrouped m13 comparison was not freshly repeated by this audit. The full endpoint walker was not independently rewritten.

The value -921600 is quoted in the original Dot target convention. Its `soTail4` explicitly normalizes tr(lambda_minus lambda_plus)^7 to one. The Codex README and companion manuscript use the opposite ordered bilinear; their seventh powers differ by a minus sign. This prose orientation does not change the stored canonical row bridge above, but it must be included when quoting the same fixed source against the manuscript's target ordering. Unlike the sixth power in SO11, the seventh power retains that sign. No redefinition of S is made here; the stated -921600 remains the archive's exact scalar.

The conclusion is a d3 and exact order-three torsion statement in the pinned holomorphic complex. The companion manuscript explicitly treats the comparison with the renormalized untwisted physical local-operator complex as a further assumption. This audit does not supply a separate proof of that comparison or an anomalous dimension.
