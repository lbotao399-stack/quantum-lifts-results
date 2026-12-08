# Complete F4 terminal-basis attempt

The target is the full 704-dimensional terminal space of the native
`10007 -> 3720 -> 704` classical complex. This registered attempt retains
all fourteen first-jet slots, the complete full26 representation and all
52 native colour directions. No complete basis or score point is yet claimed.

## Exact frame and arithmetic

Every actual trace recipe is differentiated at all fourteen occurrences.
At each of eight fixed assignments the frame retains all `4*52=208`
derivatives, as well as the original scalar value. The implementation is a
batching of the unchanged `OpenedTerminal.evaluate` formula: cyclic rotation,
the full labelled epsilon sum, native generator contraction and literal
trace products. Every opening's epsilon phase is recomputed. All physical
letters are even; no physical exterior sign is introduced by rotation.

The full26 word cache uses signed integer products bounded by
`4*26*1012^2 = 106510976 < 2^31`. Batched additions and contractions hold
integer residues in binary64 with every partial sum below `2^53`; reduction
occurs after each product and addition. Gaussian elimination is over the
field with1009 elements and uses no floating tolerance or numerical rank.
The native trace and Taylor normalization remain unchanged.

At a generic point, gauge and flavour relations leave at most
`208-64=144` independent derivatives. Eight points permit at most1152
independent functionals. This is only an upper bound: a nonzero order704
minor of actual native recipes is the required completeness witness.
For a homogeneous polynomial of degree14, all derivatives zero as
polynomials imply the polynomial zero by Euler's identity; no evaluated
zero is used as a polynomial identity in this attempt.

All first jets have zero classical differential. Thus each complete terminal
recipe has exactly zero classical image by the derivation rule. The incoming
map from the3720-dimensional middle space remains a separate obligation.

## Complete bank and controls

`bank.py` computes the universal signed-dihedral trace cycle indices for
every partition of14 without singletons and takes the exact Schur
multiplicity of `(4,4,4,2)`. There are34 positive cases with total upper
bound1663. These numbers allocate a fixed4096-recipe workload; they do not
assert that full26 traces span the F4 invariant space. Each positive case
receives at least one recipe. Native evaluations never influence generation.

Before registration, public pilot recipes0and1 were checked at two points
and primes1009/1013. All1664 derivative coefficients and8 scalar values
agree with the unchanged integer Python reference. Its gauge, highest-weight
and Euler checks also pass. The complete controls took4.174525075 CPU seconds
and70139904 bytes peak resident memory. These are development checks, not
a performance campaign or independent proof of the future complete minor.

`plan.json` freezes the workload, points, CPU/address limits and acceptance
conditions. Each completed vector is durable; every32-row block saves
its complete reduced basis and original recipe indices. Resume authenticates
all code, inputs and already completed blocks. Every new interpreter and
the native build are included in the cumulative CPU charge. The wall clock
starts after imports, as stated in the receipts. Completed trials are immutable.

The selected minor will be checked entry by entry with the unchanged
Python integer terminal oracle and an independent determinant. The complete
904 and9103 predecessor spaces, full incoming/outgoing maps, rational relations
and homogeneous freedom still have to be supplied before L-C04 can pass.

## Replay

Compile the dependency `../f4_complete_source_20261205/native_words.cpp`
with its registered `build.py`, preserving a fresh build receipt. Then:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B \
  algorithms/f4_terminal_basis_20261205/run.py \
  --output /tmp/f4-terminal-basis --library /tmp/f4-native-words.so \
  --build-receipt /tmp/f4-native-build.json --max-blocks 1
```

Use the same arguments without `--max-blocks 1` to authenticate and resume.
