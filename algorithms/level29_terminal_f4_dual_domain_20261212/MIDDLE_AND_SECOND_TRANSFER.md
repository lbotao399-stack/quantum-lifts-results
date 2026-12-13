# Middle terminal bracket certificate and a further F4 third-order spin constraint

Continuation of ea11381da93979333c7d6919b7eccf7c3ccc178b. Current main remains 76/100. This is partial research, not a newly passed gate.

## SU3: complete middle charge (2,1;6,3,1), length 13

The full terminal space is the invariant part of
`exterior^2(adj) tensor adj tensor Sym^6(adj) tensor Sym^3(adj) tensor adj`.
The first two factors are the two first-ghost species; the final three factors are the three scalar flavours. Its dimension is exactly 6118, matching SECOND_DIFFERENTIAL.md. No terminal cochain has a classical successor at length 14. No conjugation parity is removed.

Use the actual degree-two primitives for the same-plus and mixed first-ghost brackets, and the actual degree-two matter primitive for the bracket of scalar flavours 1 and 3. At terminal length all spectator letters are degree one, hence classically closed. The classical differential of each such primitive times arbitrary spectators is precisely its bracket times those spectators. The ghost ideal and scalar ideal act on disjoint factors. Over characteristic zero the quotient by their sum has the tensor product quotient character; exactness of taking invariants identifies its invariant dimension with the quotient of the invariant space by these boundary submodules. This construction gives a lower bound on the complete incoming rank without deleting any equations or restricting a cochain to a Cartan slice.

| Factor | Ambient dimension | Exact bracket-ideal rank | Quotient dimension |
|---|---:|---:|---:|
| First-ghost bidegree (2,1), same-plus and mixed brackets | 224 | 119 | 105 |
| Scalar flavours 1 and 3, bidegree (6,1) | 13728 | 5886 | 7842 |

The rational sparse elimination in the complete polynomial factors agrees at both primes 1000003 and 1000033. The ghost block is independently checked by literal exterior bitmasks and dense modular elimination. The scalar block has an independent rational upper rank certificate: the source is the adjoint-valued degree-five polynomial in the first scalar; multiplication by its adjoint matrix X and by X^2-tr(X^2)I/3 gives kernel submodules with degrees four and three of scalar polynomial multipliers. These two covariants are independent over the rational function field: the generic diagonal traceless matrix has three distinct eigenvalues, so a quadratic of degree at most two cannot vanish on all three unless its coefficients vanish. Their complete characters subtract from the source character. In particular the upper bound is 8*792-330-120=5886; the complete weight-by-weight upper bound agrees with the computed ranks. No centralizer-generation conjecture is needed.

The exact invariant count after taking these two disjoint full bracket ideals and all degree-three scalar spectators is 938. The signed Weyl permutation sum and positive-root denominator product agree. Therefore the full classical incoming rank at middle length 13 is at least 6118-938=5180 and its classical cohomology dimension is at most 938. The remaining 938 is an upper bound only; more mixed scalar/ghost relations can reduce it. In a separate exploration, combining the mixed ghost-scalar brackets with a single scalar spectator gave factor quotient dimension 499 in the 1792-dimensional ghost/one-scalar factor, but its invariant residual bound 1155 is weaker. A larger three-scalar-degree ghost ideal attempt did not complete within the 120-second command cap; no rank from it is claimed.

This new bound is for the complete middle terminal length, not the middle length-11 first-correction slot needed to decide the remaining target length-11 second differential. It neither decides the first-page images nor the induced second differential. The previous target length-11 H upper bound 392, and the target length-12 vanishing certificate, are unchanged.

## F4: fourth-transfer-independent second-transfer type

Keep the full nine-scalar flavour singlet, both four-ghost harmonic factors, their exchange condition and every homogeneous parameter and compatibility row. The following additional equation arises from the same homogeneous pure-ghost system, not from imposing an arbitrary representative. Use the root labels of CONTINUATION.md. Take the original four-root upper ideal A and its Weyl translate B:

```
A = {(1,0,0,0),(0,-1,2,0),(0,0,0,1),(-1,1,0,0)}
B = {(0,0,0,1),(0,1,-2,2),(1,-1,0,2),(1,0,0,0)}
```

The complete Weyl orbit of A contains 192 subsets and contains B. Their intersection has two elements. The literal twice-raised sum of the exchanged exterior words is +4 times the exterior word with plus set A union B and minus set A intersection B, using the sorted root ordering of the script. Both tuple insertion signs and independent bitmask crossing signs give the same result. Its weight is (2,0,0,6).

Compute the complete character of exterior^6(adj) tensor exterior^2(adj) from all 48 roots and all four Cartan colours. The weight (2,0,0,6) occurs with multiplicity one; the unique irreducible whose highest weight dominates it is (1,1,0,5), of multiplicity one. The same weight is absent from the complete exterior^8(adj), and (1,1,0,5) is absent as a highest type there. Hence the second-transfer image contains this irreducible independently of every fourth-transfer image type and the already counted distinct second-transfer type (0,2,1,2).

The nine-scalar Schur character has multiplicity exactly four of (1,1,0,5). The direct elementary-symmetric Jacobi--Trudi convolution agrees with the independent Adams-character extraction. The Weyl denominator is also checked both by its positive-root product and by the signed Weyl orbit. Thus there are four additional independent scalar-paired constraints, giving 68+4=72 in total. The full third-order terminal dual-domain upper bound is now 306184-72=306112 and the classical rank lower bound is 658486-306112=352374.

This is a rigorous necessary-equation bound, not the complete augmented row-space calculation. The two composed compatibility rows and both homogeneous dual coefficients have not been eliminated or solved; the inhomogeneous matter equations and the third/fourth induced maps remain undecided. No fourth-page survival is inferred.

## Reproduction and scope

Run from this directory:
```sh
python -B middle_terminal_su3.py
python -B second_transfer_extra_f4.py
```

The calculations were completed in local standalone exact implementations with the same literal brackets and full characters; the scripts here factor out the already published helper routines. They include the rational, two-prime, independent exterior and two character checks described above. The full exterior-pair exploratory rank inventory also reproduced the earlier fourth-transfer lower bound; it is not claimed as a new fourth-transfer result. Independent decisive checks here certify the stated restricted boundary/constraint ranks only, not the missing full gate. No projection, prohibited rank scan, quarantined work, ledger change, repeated family credit, physical-product, instanton or chaos claim was made. Keep PR18 as a draft pending the full augmented and native chain decisions.
