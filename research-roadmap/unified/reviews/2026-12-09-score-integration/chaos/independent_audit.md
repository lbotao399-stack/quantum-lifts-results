# Independent audit of the stacked L-G01 and L-G02 awards

Audited stack: `research/quantum-lift-score-100` at
`5d25d68cb6f429dbe7dd91bab70d427ce432848e`.

## Decisions under the unchanged tests

| Gate | Decision | Earned points | Reason |
|---|---|---:|---|
| L-G01 | Accept the intrinsic-endomorphism definition | 1 | Physical multiplication descends before its adjoint is taken; the exact complete physical block is its domain, and the physical normalization, symmetry, mixing, Hermiticity and prospective hypotheses are specified. |
| L-G02 | Revoke the previous award | 0 | The experiment certifies its registered five-percent error threshold, while the frozen programme requires a one-percent false-positive probability. |

The displayed stack total was66. These two decisions alone change it to65,
conditional on the independent validity of the other scored gates. This
review does not certify those other gates or edit any ledger.

## L-G01: exact domain and physical well-definedness

The packet at `algorithms/physical_diagnostic_20261204` uses the
intrinsic-endomorphism alternative explicitly allowed by the unchanged
L-G01 source test. It does not substitute the known69 leading-order zero
modes for an exact physical basis.

Its domain is the entire exact physical cohomology at the declared USp(4)
charges: energy9, left spin and left highest magnetic weight1, dotted
spin0, and flavour highest weight `(1,0)`, with the complete triplet
retained. All native lengths, descendants, physical mixing directions and
both stable and fortuitous classes belong to that domain when present.
The exact dimension is not asserted. The target of each quadratic scalar
probe includes the entire exact physical target, including both flavour
summands in `(1,0) tensor (2,0) = (3,0) direct-sum (1,1)`.

This is a definition on a complete exact space, not a computed numerical
basis for that space. That distinction satisfies the intrinsic-map
alternative of this definition-and-well-definedness gate. Constructing the
entire numerical survivor block and its matrices is an additional
requirement of L-G03. The present acceptance does not prove a fortuitous
class's exact survival or supply a chaos sample.

### Descent and a finite separated prescription

The six fixed quadratic scalar probes are the protected holomorphic
components of the dimension-two stress-tensor multiplet, in the inherited
physical normalization. Their exact separated Q Ward identity makes
multiplication preserve both closed states and exact states. This descent
holds before any radial metric or adjoint is introduced.

The normalized scalar sphere mode preserves the source's Lorentz spin and
its selected highest magnetic weight. It adds two units of total R charge.
The exact supercharge anticommutator therefore bounds each target energy
below by11. Every radial expansion power is consequently nonnegative.
At any fixed admissible radius, radial OPE convergence gives a summable
sequence of squared coefficients. Reducing the radius multiplies these
terms by numbers between zero and one. Dominated convergence gives the
zero-power limit, with no negative-power subtraction or finite local
counterterm freedom.

Positive-energy Q-closed terms are exact by the physical radial-adjoint
identity. The assumed discrete finite-multiplicity radial spectrum gives
a positive gap above zero at these fixed charges, so the corresponding
preimage also exists for the convergent expansion. The zero-energy term
is annihilated by both Q and its radial adjoint by positivity.

These arguments use the explicitly stated ordinary unitary N=4
superconformal framework, already assumed by the physical programme.
They do not use a conjectural all-order identification of a native formal
product with a physical product. They define the physical product directly.

### Hermiticity, normalization and mixing

After multiplication has descended, its adjoint is taken between the
complete physical cohomology spaces with their fixed positive radial
forms. The sum of the six multiplication-adjoint squares has diagonal
probe weights1 and off-diagonal weights2; equivalently it is the ordered
two-index flavour sum. This is the invariant contraction on the symmetric
square of the flavour fundamental.

Its quadratic form is the sum of the six physical target norm forms, with
the specified off-diagonal multiplicities. It is Hermitian and positive
semidefinite. Product and adjoint have opposite charge shifts. The
two-index unitarity identity proves flavour invariance, and the scalar
sphere mode preserves the declared Lorentz labels. Every mixed pairing
is retained. Source and target coordinate changes transform the radial
forms and multiplication maps together and give a similarity transformation
of the complete observable.

The construction never uses an ambient cochain projector. Its physical
content is the squared BPS product amplitude of fixed simple quadratic
probes. It is not an arbitrary Hermitian coefficient matrix, an ordinary
unseparated quartic insertion, or the degenerate BPS Hamiltonian. The
ordinary physical metric is not adjustable to fit a spectrum.

The packet fixes structured versus random-matrix hypotheses, the exact
cohomology at fixed nonzero weak coupling, symmetry-resolution conditions,
and inconclusive outcomes before computing any target spectrum. These
are the remaining prospective requirements of L-G01.

### Fresh decisive checks

The independent radial checker and flavour checker were executed in fresh
processes on the stack's unchanged files. The first accounts for all720
Wick pairings through the four complete contraction types and reproduces
the two-dimensional physical source and product forms:

\[
\begin{pmatrix}46080&1920\\1920&6800\end{pmatrix},
\qquad
\begin{pmatrix}5160960&215040\\215040&277760\end{pmatrix}.
\]

Their generalized characteristic polynomial is

\[
x^2-152x+4480=(x-40)(x-112).
\]

The complete physical mixing is retained. The independent flavour check
verifies all36 entries of an exact nontrivial unitary control and rejects
equal weighting of all six probes. The general invariance follows from
the full two-index unitarity proof, not from one numerical example.

The fresh receipts are `g01-radial.json` and `g01-flavour.json`. This
half-BPS calculation is a normalization/mixing control and is not used
as a substitute for the prescribed genuine one-sixteenth-BPS target.

## L-G02: correct numerical experiment, wrong frozen probability threshold

The frozen `research-roadmap/scope.json` at the audited stack still fixes

\[
\text{maximum false-positive probability}=\frac1{100},
\qquad
\text{minimum power}=\frac9{10}.
\]

The registered calibration instead tests an error probability of1/20
for each reference at a one-sided significance level1/40. Its1/20
miss probability is stricter than the required1/10, but its1/20
false-positive probability is weaker than the required1/100. No
versioned change of the frozen scientific scope occurred.

### What the complete archived experiment actually proves

The original archive and every extracted data file were authenticated.
Fresh exact rational replay verifies all256 spectra, all32768 eigenvalue
intervals, all32256 adjacent-gap ratios, and every classification. It
reproduces one false positive among128 structured trials and zero misses
among128 random trials.

The separate integer residual audit freshly verifies all262144 residual
and orthogonality entries in the eight prospectively selected numerical
controls, all254 exact connected-graph coupling edges, and the complete
physical determinant. Its new receipt records a successful replay.

Those numerical and physical controls pass. The script's own
`calibration_passed:true` is correct **for its five-percent test** and
cannot certify the frozen one-percent requirement.

### Exact failure at the required threshold

At false-positive probability1/100, the exact binomial lower tail for
at most one false positive in128 independent trials is

\[
\frac{99^{128}+128\,99^{127}}{100^{128}}
=\frac{227\,99^{127}}{100^{128}}.
\]

The experiment's declared one-sided test would require this to be at
most1/40. Exact integer arithmetic gives the opposite inequality:

\[
\boxed{40\cdot227\cdot99^{127}>100^{128}.}
\]

Even zero false positives in128 trials would not pass that test:

\[
\boxed{40\cdot99^{128}>100^{128}.}
\]

The original five-percent test does pass:

\[
40\cdot147\cdot19^{127}\le20^{128}.
\]

The required ninety-percent power condition also passes with zero misses:

\[
40\cdot9^{128}\le10^{128}.
\]

The observed inequality `1/128 < 1/100` compares an empirical fraction
with the required ensemble probability. It is not a certified upper
bound on that probability. The stored experiment therefore does not
satisfy all conjunctive conditions of the unchanged L-G02 gate.

`check_binomial.py` reads the unchanged scope and the original complete
results archive, recomputes the error counts, and verifies every displayed
inequality with integers. `binomial.json` retains both complete tail
numerators and denominators and their signed test differences. No new
sampling, retuning, optional stopping, or ledger modification is performed.

The previous one-point award should be marked **revoked**, while preserving
the valid numerical evidence and the historical five-percent result. A
future restoration needs a separate prospective experiment or a rigorous
bound satisfying the original one-percent criterion.

## Coexistence with the December8 Konishi calculation

The two physical-observable constructions address different obligations:

| Packet | Mathematical assertion |
|---|---|
| `physical_diagnostic_20261204` | An intrinsic observable is well defined on the complete exact physical cohomology, without claiming its target dimension or target spectrum. |
| `chaos_observable_20261208` | A different direct sphere-average Konishi correlator is completely computed on the supplied23 leading-order harmonic states; exact interacting-survivor completeness remains unproved. |

The later exact conserved-charge-line coefficient
`2−28+31−2=3` rules out a naive absolute-index-equals-23 saturation
argument. It does not contradict the intrinsic physical definition and
does not prove any of the23 states lifts. Thus L-G01 can remain met,
L-G02 must lose its unsupported award, and the later target-spectrum
gates remain open.
