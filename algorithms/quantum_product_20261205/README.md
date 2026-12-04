# A concrete physical-product mixing coefficient

The existing SO7/SO8/SO9 pure-gaugino product table has a complete native
construction, but its all-order physical composite dictionary is open.
This package identifies a specific nonzero mixing direction in each of
its four torsion targets:

\[
S^{p-2}\det\bigl(\operatorname{Tr}_N(\gamma^I\gamma^J)\bigr)_{I,J=1}^3.
\]

It has exactly the physical charges of `S^p`, is a flavour and dotted-spin
singlet, and is literally closed at every native order. Its exact Cartan
coefficients are **-64,384,384,-3072** for `(SO7,p4)`, `(SO8,p5)`,
`(SO9,p5)`, `(SO9,p6)`. Complete Cartan polynomials are exported.

In the already adopted canonical physical free Wick form, all288 scalar
contraction graphs and an independent determinant-square expansion give

\[
\left\|S^{p-2}\det\bigl(\operatorname{Tr}(\gamma^I\gamma^J)\bigr)\right\|_0^2
=144\binom{N(N-1)/2}{3}((p-2)!)^2
\binom{N(N-1)/2}{p-2}.
\]

The four values are **160876800**, **55635600384**, **264278246400**, and
**34884728524800**. Free cross-pairings with the corresponding `S^p`
vanish by their different scalar/gaugino occupations. No interacting
orthogonality or completed harmonic projection is inferred.

[PROOF.md](PROOF.md) uses the manuscript's existing finite-redefinition
theorem to show why Ward identities and the leading accepted physical
channel leave a higher-order product-conversion coefficient undetermined.
This is coordinate freedom, not a different physical theory or a failure
of the quantum ring. A fixed minimal-subtraction prescription still has
a definite conversion coefficient that must be computed.

## Reproduce

Python standard library only; run from the repository root:

```sh
python3 -B algorithms/quantum_product_20261205/verify_mixing.py \
  --output /tmp/product-mixing-replay.json
```

The verifier authenticates all frozen input documentation, expands the
complete Cartan polynomials, checks all stated raising/lowering actions,
enumerates all scalar Wick graphs and every signed fermionic Wick pair,
and compares two separate exact norm derivations. `RESULT.json` retains
every graph and polynomial term, not only the final coefficients.

`REGISTER.json` was written before this calculation. The executed receipt
records integer CPU/wall nanoseconds and peak process RSS under the
300-second CPU/512MiB virtual-memory envelope. Rerun timing fields vary;
all mathematical fields must agree.

**L-F05 remains open; score change is0.** This package is an exact new
mixing-direction calculation and proof of the remaining matching
obligation. It is not a complete physical product table, new fortuitous
discovery, or all-order physical comparison theorem.
