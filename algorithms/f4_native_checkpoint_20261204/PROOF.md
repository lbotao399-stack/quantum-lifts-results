# Complete native third-jet source and action

The notation and normalization are the published four-coordinate auxiliary
model in `f4_complete_action_20261204/native_jets.py`: first jets `X_i`, odd
second jets `Y_ij`, and independent third jets `Z_ijk`. In particular `Z_ijk`
retains the archived minus sign relative to its native Taylor coefficient.
The native 52 generators act on the complete 26-dimensional representation.

The exact rules used here are

\[
Q_0X_i=0,\qquad Q_0Y_{ij}=X_iX_j-X_jX_i,
\]

\[
Q_0Z_{ijk}=X_iY_{jk}-Y_{jk}X_i-X_jY_{ik}+Y_{ik}X_j
            +X_kY_{ij}-Y_{ij}X_k.
\]

All fourteen labelled Taylor slots are retained, with the same four epsilon
alternations of heights `(4,4,3,3)`. A recipe contains one `Z` and eleven
`X` letters, possibly in several trace factors. Every letter is even, so
cyclically putting `Z` last and moving its trace factor first has positive
graded sign. `validate_recipe` retains the original labelled-slot signs.

For each of the four triples, opening the `Z` occurrence gives an actual
26-by-26 matrix: the sum of its preceding eleven first-jet matrix factors
and spectator traces, with every specified epsilon permutation and its
integer sign. Contracting that matrix with each of the 52 native generators
gives every coefficient of the independent `Z` variables. No restricted
colour subspace or interpolation is involved.

The classical action follows term by term from ordinary trace cyclicity:

\[
\begin{aligned}
\operatorname{tr}((X_iY_{jk}-Y_{jk}X_i)M)
 &=\operatorname{tr}(Y_{jk}MX_i)-\operatorname{tr}(Y_{jk}X_iM),\\
\operatorname{tr}((-X_jY_{ik}+Y_{ik}X_j)M)
 &=-\operatorname{tr}(Y_{ik}MX_j)+\operatorname{tr}(Y_{ik}X_jM),\\
\operatorname{tr}((X_kY_{ij}-Y_{ij}X_k)M)
 &=\operatorname{tr}(Y_{ij}MX_k)-\operatorname{tr}(Y_{ij}X_kM).
\end{aligned}
\]

Summing these contributions over all four triples therefore gives six
complete matrices, one per independent `Y` pair. Contracting each with every
native generator gives the full 312 action coefficients. This derivation
does not divide by any Taylor factorial, form entry, or operator coefficient.

Nilpotence holds as a noncommutative polynomial identity. For each triple,
the uncontracted expression is

\[
\begin{aligned}
Q_0^2 Z_{ijk}={}&X_iX_jX_k-X_iX_kX_j-X_jX_kX_i+X_kX_jX_i\\
 &-X_jX_iX_k+X_jX_kX_i+X_iX_kX_j-X_kX_iX_j\\
 &+X_kX_iX_j-X_kX_jX_i-X_iX_jX_k+X_jX_iX_k=0.
\end{aligned}
\]

Every first-jet factor is closed, so this cancellation holds inside every
retained trace recipe, before Taylor alternation, for every matrix
assignment. Numerical zeros in the control are checks of this proved
identity, not its proof.

## Integer arithmetic and scope

The computation is exact modulo 1009 or 1013. Matrix factors are reduced
after every multiplication; each contracted entry has at most 26 products,
and `26*(1013-1)^2 < 2^63`. The final native-generator contraction is bounded
by `676*max(abs(generator entry))*(1013-1) < 2^63`, with the generator
maximum authenticated in the source. Coefficient extraction therefore
introduces no floating arithmetic or overflow.

The algebraic formulas are identities over the integers. The saved control
values are finite-field evaluations of those identities. Their number is
not a claim of injectivity: a complete invariant basis of dimension 904,
the remaining 9103-dimensional two-second-jet predecessor space, and the
complete 3720/704 adjacent action frames remain additional obligations.
The preceding conditional Hessian trial is not executed by this packet.

The independent scalar action check expands all six `Q0Z` terms before
running the original scalar trace evaluator. It shares the pinned native
generators and Taylor convention but does not use the opened matrix
formula. Thus the check isolates the new cyclic opening and commutator
construction; it is not an independent reconstruction of the entire F4
representation theory.
