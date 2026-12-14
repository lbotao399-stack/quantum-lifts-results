# Actual local matter block: complete input and literal equations

Canonical main remains **76/100**. No gate or ledger change.

The all-input restoration [run 49238080514](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49238080514) completed successfully. All 35 original nonempty types are restored and authenticated against their original ghost digests and reconstructed scalar digests. The subsequent [actual native integration run 49256742928](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49256742928) passed ten nonempty simple-root Ward identities (all five old columns), then found a genuinely nonzero matter row. Its source is

```
45 33 4398046517248 4398046517248 105553653661696 637534209
```

There were 255 incident same-column candidates. The first evaluated row contains 149 distinct old words after combining all seven active scalar positions, and four of the five old coefficients are nonzero. The complete [receipt](ACTUAL_MATTER_RECEIPT.json), including all 149 word coefficients and their five actual values, is permanently saved. An independent exact integer recombination of all 745 contributions reproduces every returned coefficient; the residues are

| prime | first | second | third | fourth | fifth |
|---:|---:|---:|---:|---:|---:|
|1009|0|135|234|478|200|
|1048571|0|155300|375191|178267|666048|

These are the original integral fan numerator values, not a physical matrix element.

## Complete local inhomogeneous solve

The next computation is not another isolated row or rank. Fix the four literal spectator words of that actual row, leaving the two marked colours unrestricted. Evaluate the actual five old columns on **all 2704 ordered pair inputs**; independently regenerate every weight-compatible fan row, including all seven active scalar positions, and confirm each coefficient. Weight-incompatible coefficients are checked as literal zeros in the complete C++ output. Then form the entire native metric split on every ordered pair and every exterior-cube word.

For clarity, use the native maps of [MATTER_LOCAL_SOLVER.md](MATTER_LOCAL_SOLVER.md). In covector coordinates the equation for this block is
`h (4K*) = 4 r`, where r is the five-column actual fan numerator evaluated on the pair and contracted with the five unknown old coefficients. This is the numerator convention of the evaluator; it is not a new normalization of Q1. The common loop/split coefficient must still be carried when assembling the original coupled Ward equation.

[ACTUAL_LOCAL_BLOCK.py](ACTUAL_LOCAL_BLOCK.py) eliminates the literal source equations, with all 22100 cube coordinates before the five free old coefficients. It independently tests the local predecessor relation via the full 52 columns of 4J*, compares the complete compatibility solution spaces, back-substitutes each admissible old direction, and checks every original split equation on every witness. All free cube indices are recorded. Setting them to zero in the particular witnesses is not a constraint on a future solution. The old scalar-value constraints, other spectator words, full scalar straightening, differentiated-scalar equations and both global compatibility rows are not replaced by this local test.

The [local block workflow 49257786131](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49257786131) consumes the authenticated all-type packet and prior actual row without restoring them again. The result is not yet asserted at this checkpoint. Reproduction on the downloaded artifacts:

```sh
python3 -B algorithms/f4_spectator_syzygy_20261213/ACTUAL_LOCAL_BLOCK.py --packet /tmp/old-packet --previous /tmp/previous/actual-matter-receipt.json --work /tmp/local-block
```

The next global task is to express and impose these actual coefficient equations in the complete straightened paired coordinate domain, retaining every old and new homogeneous freedom and both compatibility rows. The fixed-spectator test neither restricts that domain nor establishes a third-page map. The SU3 second-order candidate window is already decided on PR22; no duplicate computation was started. No claims are made about physical products, instantons or chaos.
