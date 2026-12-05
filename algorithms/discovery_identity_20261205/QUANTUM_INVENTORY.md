# Generic native quantum inventory and stable trace characters

This component supplies exact charge inventories and character computations.
It does not construct a new finite-rank class or decide its quantum fate.
The prospective controls are `QUANTUM_CONTROL_REGISTER.json`. No Sp(5)
task-dependent computation belongs to that control domain.

All machine weights retain the repository order
`(n_plus,n_minus,theta_1,theta_2,theta_3)`. The displayed letter count is the
existing `Y`. No field, trace, divided Taylor, or differential normalization
changes. The physical parity of a monomial is
`(Y+theta_1+theta_2+theta_3) mod 2`.

## Complete allowed quantum channels

For the already proposed parent charges, the machine weight and length are

```text
(1,1,2N-1,2,2), Y=2N+3.
```

The complete coefficient and residual inventory is

| Existing cochain | Machine weight | Length |
| --- | --- | ---: |
| O0 | (1,1,2N-1,2,2) | 2N+3 |
| O1 | (2,2,2N-2,1,1) | 2N+2 |
| O2 | (3,3,2N-3,0,0) | 2N+1 |
| Q1 O0 | (2,2,2N-2,1,1) | 2N+3 |
| Q1 O1+Q2 O0 | (3,3,2N-3,0,0) | 2N+2 |
| Only positive incoming source | (0,0,2N,3,3) | 2N+3 |

Outgoing order `r>=3` has `theta_2=theta_3=2-r<0`. Incoming order
`r>=2` has `n_plus=n_minus=1-r<0`. These exact inequalities terminate the
inventory. They do not prove that any listed class or correction exists.
This is the same charge argument already published in
`../symplectic_family_20261204/README.md`.

## Stable Sp cohomology and odd letter count

The formal complex here imposes graded cyclicity and the native symplectic
reversal, but no rank-dependent identity. Its connected generators are the
single-trace words of length at least two. A general formal multitrace is
their free supercommutative product. The native `Q0` acts inside one trace
at a time and obeys the graded product rule. Consequently its cohomology is
the free supercommutative product of connected cohomology, by the exact
Kunneth theorem over the rationals. This assertion concerns this formal
algebra, not its finite-rank quotient.

For an ordered trace of `Y` letters with `n_f` odd letters, the existing
reversal sends the trace to the reversed trace with coefficient

```text
(-1)^(Y+n_f*(n_f-1)/2).
```

The `n_f*(n_f-1)/2` term is exactly the Koszul sign for reversing the odd
entries. This is the rule in the pinned native `sp_environment.canonical`.
It squares to the identity and commutes with `Q0`. One can see the latter
directly by reversing each two-letter insertion in `Q_letter`: the extra
minus sign from the increment of `Y` is accompanied by the reversed
commutator sign, while the odd-letter crossings reproduce the product-rule
sign. The registered symbolic controls check every coefficient of this
identity on their complete declared input domain; the algebraic rule is
not inferred from sampled zeros.

In characteristic zero, quotienting a complex by this involution's
anti-invariant subspace commutes with cohomology: averaging a cycle or a
primitive with its reversal preserves the relevant equation. Thus one may
apply reversal to the complete connected cohomology before taking products.

[Chang and Yin, arXiv:1305.6314, Section 4, equations (4.5)--(4.7)](https://arxiv.org/pdf/1305.6314)
give the complete stable connected classes as superspace derivatives of
traces of first derivatives of the superfield. The factors inside each
trace can be graded symmetrized modulo `Q0` boundaries. Superspace
derivatives preserve the number of superfields. Reversal of that graded
symmetrization cancels its Koszul factor, leaving exactly `(-1)^Y` on
the connected class. Derivatives of an identically vanishing odd-length
graded-symmetric trace remain zero.

Therefore the native Sp connected cohomology contains only even `Y`.
Products of those generators also have even `Y`, and hence

```text
H^Y(formal Sp trace complex)=0 for every odd Y.
```

This removes a large universal-matrix calculation when an exact finite
identity argument only needs formal acyclicity. It does **not** remove any
finite identity or establish acyclicity at finite rank: the known odd-length
Sp(3) and Sp(4) fortuitous classes are precisely permitted by that distinction.
The only outside completeness input is the stable connected-cohomology
result above. No Cartan-image or finite Cartan-injectivity hypothesis is used
in this argument.

## Exact even-length stable character implementation

`single_trace_coefficient` expands the complete character in Chang--Yin
equation (4.6). Its first two terms are combined using the exact identity
`(1+u)-u=1`; the remaining four coefficient counts are integers. The two
first-derivative dotted occupations range over `{0,1}`; the external dotted
derivatives range over every nonnegative value permitted by the requested
weight. The three first-derivative flavour occupations are unrestricted.
The external flavour derivatives have the original exterior statistics.

Only even connected lengths at least two are retained for Sp. If a given
native multidegree has multiplicity `m`, the contribution of `n` copies is

```text
binomial(m+n-1,n) for even parity,
binomial(m,n)     for odd parity.
```

All coefficients are stored as arbitrary-precision integers. Truncating the
finite multidegree box is exact because every generator has nonnegative
weights and positive length. Highest-weight multiplicities use every one
of the existing two dotted and six flavour Weyl differences, including
their signs. A negative output is an error, never clipped to zero.

The registered nonzero controls are useful checks of the full character,
beyond the odd-length theorem:

```text
stable H12 at (2,2,6,1,1) = 18;
stable H10 at (3,3,5,0,0) = 1455-1198-228 = 29;
stable H8  at (3,2,3,1,0) = 1170-865-272 = 33.
```

Those published values are comparison data only. No archived differential,
kernel, candidate, identity, frame, or detector enters their character
construction. The finite Sp(4) value `26` for the second displayed sector
is not substituted for its stable value `29`.

The original control registration mistakenly used the finite terminal
dimension `227` in that stable calculation, declaring the value `30`.
Its first execution failed with actual value `29`. Both registrations and
the failure are preserved. A separate complete character diagnostic gives
finite terminal dimension `227` and stable terminal dimension `228`; the
independent superform calculation also gives `29`. The amended control
changes that one expected comparison value after documenting the error;
the producer source and every scientific target remain unchanged.

### Separate coefficient verifier

`verify_quantum_inventory.py` uses different formulas and loops. At positive
coordinate weight, contraction with the Euler vector field makes the
polynomial super de Rham complex exact. Trace length `Y` corresponds to
cyclic degree `Y-1`: its dimension is that of
`Omega^(Y-1)/d Omega^(Y-2)`, equivalently the kernel of
`d:Omega^Y -> Omega^(Y+1)`. This degree shift matters. Thus its connected
coefficient is the alternating tail

```text
dim Omega^Y - dim Omega^(Y+1) + dim Omega^(Y+2) - ... .
```

The tail terminates at the total coordinate degree. The verifier enumerates
the two exterior `dz` occupations and three exterior base-theta occupations
to obtain every form dimension. It never imports the producer's connected
coefficient function. Instead of multiplying bosonic and fermionic binomial
factors, it differentiates their generating product with respect to the
existing length variable and recursively recovers coefficients in increasing
`Y`; exact integer divisibility is checked at every step. It expands the
four positive-root factors directly, independently of the producer's Weyl
permutation loop.

The outside stable-cohomology theorem and the connected even-length
projection are the same mathematical assumptions in both calculations.
Independent arithmetic does not turn these assumptions into an additional
finite-rank theorem.

## Terminal Cartan characters: precise scope

`terminal_cartan` reuses the exact power-sum orbit characters and independent
Murnaghan--Nakayama recursion in
`../sp4_discovery_20261204/terminal_cartan_characters.py`, replacing its fixed
rank and two fixed diagrams by arguments. All even set-partition block
types at the requested total degree are retained. At rank `N`, at most `N`
blocks survive. The global native parity shift transposes the coordinate
diagram before pairing it with the orbit character. The full character
norm and hook dimension are checked exactly.

This computes the signed-permutation **Cartan ring** and its specialization
kernel. It does not identify arbitrary finite matrix cohomology with that
ring. A use in a quantum decision still requires an accepted theorem in its
exact domain or a full combined `Q0`/Cartan minor, complete dimensions, all
finite identities, and all lower-page freedom. The program labels this
limitation in every output.

## Commands

```sh
python -B algorithms/discovery_identity_20261205/quantum_inventory.py channels \
  --rank 4 --out /tmp/sp4-quantum-channels.json
python -B algorithms/discovery_identity_20261205/quantum_inventory.py stable \
  --weight 3 3 5 0 0 --lengths 9 10 --out /tmp/sp3-stable-character.json
python -B algorithms/discovery_identity_20261205/quantum_inventory.py terminal-cartan \
  --rank 4 --diagram 4 3 1 1 1 1 1 --out /tmp/sp4-terminal-cartan.json
```

Run the published control suite only after its prospective registration is
fixed. Its fresh output records the registration hash, all imported source
hashes, exact comparisons, integer CPU/wall nanoseconds, and peak process
RSS. Those resource observations are not a 10-times speed claim or a
complete discovery benchmark. This component alone earns zero points.

## Recorded control outcome

The original registration was public at
`494c5b92254ab0d159036f154ecd3ff0256ecb82`. Its documented expected-value
failure is retained in `QUANTUM_CONTROL_FAILED_ATTEMPT.json`, and the
independent original-domain comparison remains `passed: false` in
`quantum-independent-original.json`.

The corrected registration was frozen publicly at
`6185e983adf222a1bc21e2586cd8a55f8827e3b4` before the successful rerun.
`quantum-controls.json` passes all seven stable character comparisons,
both terminal Cartan comparisons, and all 5202 symbolic reversal checks.
The independent character receipt `quantum-independent.json` agrees on

```text
0,0,0,0,18,29,33.
```

| Complete control calculation | CPU nanoseconds | Wall nanoseconds | Peak process RSS bytes |
| --- | ---: | ---: | ---: |
| Producer, terminal characters, and reversal controls | 1766872188 | 1769114963 | 14811136 |
| Independent superform/logarithmic recurrence | 712998355 | 713315125 | 12058624 |

The original producer file is unchanged between the failed and passing
runs; only the separately documented expected-value registration changed.
