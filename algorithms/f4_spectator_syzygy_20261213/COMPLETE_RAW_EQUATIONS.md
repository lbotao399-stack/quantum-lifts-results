# Complete factored replay accepted; coupled original-row equations — 2026-12-14

Canonical main is still **76/100**, 46/67 gates met. This checkpoint adds no score.

## Completed independent acceptance of the full coefficient operator

All four independent review shards and their coverage combiner passed in
[run 49399303037](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49399303037).
The [full combined receipt](factored-full-review.json) is the exact JSON
printed by the successful combiner at commit
`56833e91461de3f1dbb89980579ecc96e9153198`; the archived receipt is
[artifact 16816460782](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49399303037/artifacts/16816460782).
The combiner checked the four disjoint input lists and every source/native
table digest. The factor archive hash is unchanged:
`c224afe781a2139903282f93e179bf5601779bfae25091a5064a21ef32a3f8b1`.

The exact completed counts are:

| Quantity | Count |
|---|---:|
| Input types | 190 |
| Active types | 97 |
| Original paired variables | 30112 |
| Active raw scalar width | 126002 |
| Routes | 1897 |
| Adjoint coupling copies | 2029 |
| Independently reconstructed factor blocks | 46005 |
| Independently reconstructed factor rows | 6818346 |
| Compared coefficient positions, including zeros | 197594820 |
| Nonzero factor coefficients | 110880356 |
| Virtual expanded product rows | 15223160 |
| Virtual expanded coefficient positions | 1171275676 |

The last two counts describe the full factored presentation, not a claim
that the Cartesian expanded matrix was stored or separately replayed.
This is accepted coefficient-level evidence, not a differential decision.
The previous capped failed combined run remains a failed run.

## Produce complete actual homogeneous equations, not another rank bound

The full scalar transfer kernels are being constructed in PR22. One can
prepare the entire differentiated-scalar row space before those kernels
are available. Fix an output weight and a spectator type. For each input
type with a route to that output, take all its highest exterior-cube
seeds and ghost columns in their original order. For each marked colour,
exterior pair and ghost word, concatenate the coefficients

    sum over all coupling copies c of A(mark,pair,c,h) G(word,c,j)

for each incident input, seed h and ghost column j. Contributions from
different inputs lie in the same equation, rather than in independent
equations. For each of the distinct original spectator copies apply that
same literal equation to its own raw seed coordinates. Nonincident
variables have zero coefficients and remain available globally.

The exact column label is (input, h, j) at fixed spectator type and copy.
In the existing transfer presentation the raw index of seed h and copy k
is `raw_offset + h * copies + k`. The full scalar transfer kernel acts
on that raw index with its complete original column set. No scalar kernel,
candidate solution or projected cochain is needed to construct the row
basis. No restriction is imposed on the two old homogeneous directions.

Let M be the complete rational row matrix of one such output and spectator
type, with all incident input columns. Choose independent original rows
B using rational elimination on the transpose. Let J be the pivot columns
of the selected rows and write B_J for their square minor. Verify exactly
that det(B_J) is nonzero and that for every original row m,

    m = m_J (B_J)^(-1) B.

The identity proves the upper rank and gives each original equation as an
exact linear combination of selected **literal original equations**. The
nonzero minor proves the matching lower rank. Thus the recorded equations
B, with no projected coordinates, are equivalent to the entire homogeneous
equation M for every candidate, including cross-input cancellations.
The 125 independently certified ghost row identities restore all 28981
original ghost equations; omitted zero factor rows have zero coefficients
by the complete factor replay. This argument applies independently to
every spectator copy, but the eventual transfer equations still couple
all those copies and input types.

The new [driver](full_raw_row_equations.py) records the actual selected
native rows and all original row labels, input/seed offsets, ghost
multiplicities, spectator copy counts, exact determinant and a full
rational reconstruction check. It does not merely report a dimension
or modular lower bound. Row selection uses transpose elimination;
verification uses the independent square-minor reconstruction formula
above, in bounded batches. The full factor archive is authenticated
against the completed independent review before constructing any rows.

The [new workflow 49421613032](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49421613032)
was launched on commit `384fc852660786760146ceba61b259c65bbeede8`.
It covers the 72 nonzero ghost output types in four disjoint jobs,
prioritizing the full output (1,0,0,6) with all ten inputs, rather than
another one-input pilot. Each job uses a separate nonbenchmark cap of
95 minutes, one core, 12 GiB address space, and 2 GiB per file.
An output receipt is written only after all its spectator equations
have passed the exact checks. Partial output files are not acceptance
receipts. The original caps and failed attempts remain unchanged.
The jobs have started; **the native equation production and its exact
row reconstruction are not yet complete**.

## Remaining work

After the complete raw row equations, use PR22's reviewed scalar
transfer kernels to impose them in the full 30112 paired coordinates.
The actual matter RHS for all five old columns and both composed
compatibility rows from PR23 remain indispensable. Neither the
rank of the differentiated-scalar operator nor the complete augmented
membership is claimed. The fourth-order chain remains conditional on
the third-page outcome. The registered SU3 level-29 chain and complete
second-order window through level 30 were already decided in PR22;
no duplicate calculation was made.

No projections, physical instanton/chaos conclusions, performance
credit or ledger changes.
