# Actual prescribed scalar compatibility: exact zero

This is a continuation of [the old affine matter restriction](OLD_AFFINE_MATTER_COMPATIBILITY.md). It decides the actual value compatibility for the twelve independently completed matter systems, not the global third differential. The canonical score remains 76.

## Full literal invariant source tests

Use the native invariant metric B, the ordered matter/complementary-scalar pair, and the exterior cube representing the spectator scalar determinant. Let K be the cyclic bracket merge from the exterior cube to the ordered pair, with metric transpose K* given by the native cobracket followed by exterior multiplication. Let C be the two-leg quadratic Casimir, in the convention where the adjoint Casimir is 18. Form four invariant sources I_m (m=0,1,2,3) by using the whole dual pair metric, applying C^m on the ordered pair and K* on the paired spectator leg. These are literal native inputs; no cochain is replaced by an irreducible component. They can be multiplied by arbitrary old five-plus-five ghost spectators.

The five multiplicity-one branches of the exterior cube in the original native order have dimensions (1,324,1274,1053,19448), Casimirs (0,26,36,40,54), and eigenvalues of 4 K*K equal to (-108,-56,-36,-28,0). The lowering equations and these eigenvalues are checked on every coefficient of the original normalized lowest lines. The invariant scalar pairing restricted to each such line is a scalar times its native metric pairing, by equivariance. The unique type-0000 ghost pairing is the same for every branch. Thus on I_m the scalar Ward left side is the trace of K*K C^m multiplied by those branch scalars and the common ghost pairing. The harmonic branch contributes zero by K*K=0, not by deleting its variables. The trace matrix below uses 4 K*K; the source integer numerator uses 16 I_m, so the overall factor 4 is shared by all four rows.

## Why the actual first Ward solution is tested

The original first Ward identity and the particular colour tensor are as in the pinned [first-page calculation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/f4/j36_source/first_page/README.md). The remaining homogeneous first Ward scalar tensor annihilates the bracket image; its exterior-cube dependence is confined to the harmonic 0020 branch. After the first quantum fan on I_m, the emitted ordered pair is symmetric and the remaining three scalar colours are alternating. This entire emitted colour tensor is invariant. There is no invariant pairing between Sym^2(g) and the 0020 branch: Sym^2(g) has only the branches of dimensions 1,324,1053 (Casimirs 0,26,40). Hence the homogeneous part contributes zero on these four invariant tests for all old ghost spectators. This is an equivariance identity, not a projection or a choice of homogeneous first Ward coefficients.

The native particular tensor mu equals the symmetric fan composed with the symmetric merge and the inverse 2/(C-54) on the symmetric pair. The inverse is given on the entire symmetric pair by -(C^2-12C+392)/10584. The producer uses F2=2F and muN=42336 mu, and checks muN(4 K*(a,b))=42336 F2(a,b) on all 2704 ordered inputs for each of the four required emitted Cartan pairs. In the first fan on I_m there are three contributions from consuming the complementary scalar and one from each of the three determinant positions; exterior replacement signs are kept. The second contraction gives an invariant four-emission tensor in the two exterior squares of the colour algebra. Its invariant space has dimension two (the adjoint and the 1274 in the exterior square, each with multiplicity one). The invariant adjoint pairing is in the same-dot bracket ideal and is killed by the original lambda even with arbitrary spectators. The other invariant is represented modulo that ideal by S^2. Its coefficient on U_0 U_1 V_0 V_1 detects it, since 0 and 1 are commuting Cartan colours, the metric has no Cartan-root entries, and the native S^2 has a nonzero coefficient there. Reading this coefficient of the invariant emitted tensor determines the needed pairing modulo the bracket ideal; no cochain selection is used in the source or correction system.

The old ghost functional lambda(S^2 times the spectators) is nonzero, as lambda(S^7) is nonzero, and satisfies the old ghost constraints. It is a nonzero multiple of the original unique invariant ghost pairing. Consequently the four traces below determine the actual old scalar values up to ONE common nonzero factor, including the common native Q1 and Q0 coefficients and ghost normalization. This factor does not affect a homogeneous linear compatibility condition on prescribed values. It has not been independently recovered here; absolute native scalar values are not claimed.

## Exact output

The full trace matrix (ordered by m) is

    -108       -18144      -45864       -29484
       0      -471744    -1651104     -1179360
       0    -12265344   -59439744    -47174400
       0   -318898944 -2139830784  -1886976000

The four signed Cartan coefficient numerators are

    0
    -2926264320
    -87787929600
    -1802578821120

The source term counts are 37084,185602,196596,196596. Solving the invertible trace system gives the four branch scalars in a common scale:

    (-9144576, -129024, 186624, -177408)/13.

The three original literal value keys decode to native words (3,27,28), (17,18,30), (0,11,12), with normalized lowest-line coefficients -4,1,4. The actual prescribed values in the same common scale are therefore

    (36578304, -129024, 746496)/13
    = (9216/13) (3969, -14, 81).

The exact primitive compatibility test is

    -1033*3969 - 127008*(-14) + 28665*81
    = -4099977 + 1778112 + 2321865
    = 0.

Thus the first nontrivial restriction on the old scalar image is satisfied by the ACTUAL prescribed values. It does not give an obstruction to the third differential. Both original homogeneous directions still survive this restriction. The entire old affine family has extensions for these twelve matter systems, by the prior exact augmented-system rank and residual checks.

## Reproduction and independent review

From the repository root:

    node algorithms/f4_spectator_syzygy_20261213/prescribed_scalar_trace.js

[Producer receipt](prescribed-scalar-trace-receipt.json), [producer](prescribed_scalar_trace.js), [independent implementation](review_prescribed_scalar_trace.py). The latter consumes the authenticated old packet from run 49238080514, artifact old-dual-word-receipt; it reconstructs the original lowest lines using the literal lowering equations, verifies 1100 original scalar coefficients and all 10816 Ward comparisons, and obtains the four traces by independently transporting the dual ordered pair before splitting. It uses a direct 34-dimensional symmetric weight-zero rational solve instead of the producer's inverse polynomial; the remaining weights are absent by native weight conservation. It reproduces all term counts, numerators, the trace matrix, literal ratio and the zero exactly. The underlying native input and original first Ward identities are shared.

[Successful independent workflow 49729296579](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49729296579), [artifact 16967830507](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49729296579/artifacts/16967830507), SHA256 of artifact zip 1441f4e2d737ca27b8020e04591e3e497e71c39dde14dc52751af16456b0dfd3.

## Continuation

Do not repeat the first scalar compatibility rank restriction or treat it as a failed lift. Continue the full inhomogeneous matter system and differentiated-scalar coupling, retaining both original homogeneous dual directions and both composed compatibility rows. A global homogeneous membership test can use the primitive ratio with the common nonzero scale explicitly carried: simultaneous scaling of all unknowns and prescribed values leaves membership unchanged. This is not permission to change the native target pairing or discard the homogeneous variables. The absolute scale must be restored if absolute coefficients of a witness are needed. The fourth-order chain is still conditional on the full third-order result. No score credit, no new SU3 scan, no physical product, instanton, or chaos claim.
