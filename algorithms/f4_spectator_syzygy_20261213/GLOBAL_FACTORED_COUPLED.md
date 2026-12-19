# Exact factored global coupled operator — continuation, 2026-12-14

Canonical main remains **76/100**. This is an implementation and exact
algebraic continuation of the full third-order augmented system, with
no score or differential claim.

## Preserve the failed expanded run

The [expanded coefficient run](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49349926121)
terminated at the 2 GiB file limit (gzip file-size-limit signal,
pipeline exit 153); the C++ stream assertion was a consequence.
The log records 80 fully emitted input headers (42 active), 56215
of 126002 active raw seed/copy coordinates, 710 routes, and 6037513
nonzero product rows through input 1012. The next input was incomplete.
The independent replay was skipped. These are producer counters,
not verified coefficients or differential ranks. The failed ZIP is
[retained](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49349926121/artifacts/16790229995),
2145739136 bytes, SHA-256
`7c1c761e4b8ce04420585acd8eaab23d67530c5ca0f3b2f864cac8e9d803b420`.
Do not accept the truncated gzip as a full matrix.

## Exact replacement, not a smaller native space

For one input, output, spectator type and copy, write the existing
marked scalar factor as A(m,c,h), where m identifies the marked
adjoint colour and exterior pair, c runs over all adjoint coupling
copies, and h runs over every raw highest exterior-cube seed.
Write the authenticated ghost factor as G(w,c,j), where w is the
selected original exterior-four word and j is the original ghost
column. In the expanded operator the entry at row (m,w), column
(h,j) is

    sum_c A(m,c,h) G(w,c,j).

The exact factor presentation retains A for every literal marked
word and the complete G from the independently certified ghost
artifact. A zero A row is a zero product row; a zero G row is
covered by the complete original ghost row identities. All other
product rows, including rows that become zero only after the
coupling sum, are specified by this formula. There is no new
projector, independent coupling coefficient or removed native
direction. The input header still retains all 190 types, 97 active
types, 182 ghost columns, 126002 active raw seed/copy coordinates,
1897 routes, 2029 coupling copies, and 30112 final paired variables.

For a candidate whose raw coefficient at a fixed spectator copy is
R(h,j,k), where k indexes the candidate columns, its full row
residual is exactly

    sum_{h,j} (sum_c A(m,c,h) G(w,c,j)) R(h,j,k)
    = sum_{c,h} A(m,c,h) (sum_j G(w,c,j) R(h,j,k)).

The equality is finite rational distributivity with all indices
unchanged. It permits the inner sum to be computed once for each
spectator copy and ghost word, without storing each Cartesian
product coefficient. The transfer kernel still maps all original
paired variables into R, and every cross-input contribution is
added under its original output/spectator-copy/marked-word/ghost-word
key before any residual is tested.

The new [factor producer](global_factored_coupled.cpp) stores exactly
these marked scalar factors. The [independent reviewer](global_factored_coupled_review.py)
reconstructs every factor in the native tuple arithmetic, checks
every coefficient and zero row, authenticates the ghost archives
and verifies every header. The [candidate evaluator](global_factored_apply.py)
uses the second expression and checks the SHA-256 of each required
complete transfer kernel and its independent review. It retains
the exact SQLite cross-input summation. Neither program presumes
the missing scalar kernels or declares a solution. The independent
integer control `node factored_contract_control.js` performs 82944
exact comparisons across 432 configurations, including 20718
nonzero signed cancellations between input types. This is a control
of the contraction identity, not a native F4 witness or a timing
measurement.

The [new full native production and independent replay](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49374644248)
has passed preparation and is producing factors at the time of this
checkpoint. It retains the 95-minute cap, one mathematical CPU
core, 12 GiB address space and 2 GiB file cap of the preceding
continuation. Its native output and review are not yet complete.
The control and receipt are committed; the exact factor identity
is proved above, but no measured resource improvement is claimed.

## Actual remaining decision

Use the latest PR22 scalar transfer kernels (including the newly
reviewed 0104 type) and the independently accepted full marked
ghost equations. Apply the complete factor operator to every
transfer coordinate and match the complete matter RHS for all five
old columns. Both compatibility rows and both homogeneous dual
directions are mandatory. The actual full augmented membership
decision and the fourth-order chain remain open. The factor
operator is an equivalent exact representation, not an augmented
membership certificate. No new SU3 computation: PR22 already
settles the registered chain and complete second-order window
through level 30 with zero maps. No ledger update, physical
instanton claim or chaos claim.
