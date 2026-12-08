# Fresh replay of the complete SO6 wrapped-brane block

**L-F07 satisfies its unchanged complete-finite-block alternative.**
The reviewed source is the published `algorithms/so6_wrapped_giant`
packet at `5d25d68cb6f429dbe7dd91bab70d427ce432848e`, with native inputs
at `c778cd7c3ceb72ad8082d791b2aee5f0df082164`.

At scalar charge eleven the complete SO6 invariant space has four states.
Factoring the degree-three Pfaffian leaves degree-four symmetric
polynomials in three squared Cartan variables. Its four partitions are
`(4), (3,1), (2,2), (2,1,1)`. Nonnegative conserved charges exclude all
other letters and derivatives from this scalar block.

The wrapped-brane oscillator has four corresponding occupation lists and
exact norms, in units of the common scalar propagator to degree eleven:

| Occupations | Exact factorial quotient | Norm |
|---|---|---:|
| (13,3,1) | 13! 3! 1! / (4! 2! 0!) | 778377600 |
| (11,5,1) | 11! 5! 1! / (4! 2! 0!) | 99792000 |
| (9,7,1) | 9! 7! 1! / (4! 2! 0!) | 38102400 |
| (9,5,3) | 9! 5! 3! / (4! 2! 0!) | 5443200 |

The original locally frozen prediction and independently written native
Wick construction were executed afresh. All fifteen symmetric pairings
agree. The union of the five full native polynomials has 104625 monomials;
their Gram matrix has rank four and primitive null vector
`(1,-12,12,32,-48)`, which vanishes on every native monomial. The four
polarized double-translation descendants have independent Cartan
restrictions, all with multiplier `11*11*10=1210`.

The physical protection argument uses the half-BPS scalar correspondence,
flavour and translation symmetry, and the pinned reflection-odd pagewise
Cartan theorem. It concerns the complete scalar block and the specified
four-dimensional descendant subspace. It does not claim that the latter
exhausts its larger charge block or supply an unprotected brane excitation.
The published paper references and physical conventions remain explicit
in the original scientific packet.

[Fresh executed receipt](giant-replay.json) · [Complete output](giant-replay.log).

The initial local invocation encountered an unmaterialized pinned helper
in the sparse checkout and performed no mathematical calculation. Its
setup-failure log is retained. Restoring that exact published helper
allowed the unchanged verifier to pass. No scientific file or pin was
modified.
