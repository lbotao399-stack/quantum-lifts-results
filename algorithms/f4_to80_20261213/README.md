# Complete F4 four-ghost and dotted-spin equations

**The complete invariant domain after the pure-ghost and dotted-spin
equations has dimension 30112 over the rationals.** Every nine-scalar
partner and every ghost multiplicity is retained. This is an intermediate
step in the third incoming differential on the seventh glueball power;
the differentiated-scalar and inhomogeneous matter equations remain open.
The canonical score stays **76/100**. The current user target is **80**.

## Exact result

The scalar flavour singlet has shape `(3,3,3)`. In the original native
52-colour F4 conventions, its complete decomposition has 190 irreducible
types, 16151 copies and colour-space dimension 321034823460. The four-ghost
bracket kernel of each dotted type is the irreducible `(0,0,2,1)` of
dimension 205751. The adjacent three-ghost kernel is `(0,0,2,0)` of
dimension 19448.

For all 190 scalar types, the calculation imposes the full second-leg
bracket equation, every simple-root presentation relation, the mixed
bracket equation and the complete dotted-spin transfer. There are 97
nonzero ghost-partner types and 182 independent rational ghost columns.
Pairing every scalar copy with every ghost copy gives exactly

\[
\sum_{\text{all 190 types}}
\text{scalar multiplicity}\,\text{ghost multiplicity}=30112.
\]

The full classical target has 658486 coordinates. Consequently its
classical incoming rank is at least

\[
658486-30112=628374.
\]

This is a lower bound on that **full** classical rank: the remaining
matter equations have not been solved. It improves the previous necessary
domain bound 306112 by exactly `306112−30112=276000` dimensions. Neither
number is the rank of an induced higher differential.

## Complete native equations

The lowest three- and four-ghost words are `(11,12,42)` and
`(11,12,18,42)`. The latter is obtained by prepending colour 18 and sorting
with positive sign. For any scalar highest weight, a highest ghost tensor
is specified by its contraction against the first four-ghost lowest line.
The seed is a complete exterior-four vector of the complementary weight,
subject to all four simple raising powers `(1,1,3,2)` and the second-leg
bracket equation. The lowest-weight presentation proves that these are
precisely the relations needed for the entire tensor. No seed family or
homogeneous solution is selected in advance.

The original Casimir recurrence reconstructs all 52 contractions against
`e_a wedge (11,12,42)`, retaining the native factor `2 B^{-1}`. Direct
interior multiplication maps the first four-ghost bracket kernel into the
complete three-ghost bracket kernel. The latter is irreducible, so a
highest output tensor is zero exactly when its contraction with the lowest
line is zero. This proves completeness of the literal mixed and spin
tests used here. At equal dotted degrees `(4,4)`, a weight-zero vector
killed by raising is exactly a dotted-spin singlet.

The [independent proof and exact review](../physical_to80_20261213/F4_REVIEW.md)
establish these statements from the original bracket and metric, including
the positive bracket-Casimir identity and complete exterior characters.
It also verifies all reconstructed second-leg bracket equations. No
projection is constructed or applied.

## Rational certification and independence

Eight declared primes give the same complete kernel dimension in every
type:

`1000003,1000033,1000037,1000039,1000081,1000099,1000117,1000121`.

Modular kernels give upper bounds in characteristic zero. Chinese
remainder reconstruction supplies rational candidate columns; the largest
numerator and denominator bit lengths are 61 and 55. The exact C++ verifier
then checks every original seed, presentation relation, reconstructed
mixed equation and spin equation. Declared coordinate minors are identity
matrices, proving independence. Thus the rational lower and modular upper
dimensions agree in all 190 types, including zero-dimensional types.

A separate Python implementation uses sorted tuples and inversion signs,
not the production bit-mask arithmetic. It verifies 182 rational columns,
19777 seed bracket rows, 728 simple-root equations, 1266212 reconstructed
word coefficients, 140126 mixed rows and 276777 spin rows. These are
equation counts, not matrix ranks. Its independent scalar character uses
the exterior-character determinant and full 1152-term Weyl alternant;
every scalar multiplicity agrees with the production calculation.

## Reproduction and complete archives

Required tools are Python 3, SymPy, a C++17 compiler and GMP. The separate
character reviewer also requires python-flint. From the repository root:

```sh
python -B algorithms/f4_to80_20261213/replay.py --work /tmp/f4-ghost4-check --restore-only --independent
```

This restores every saved modular seed, verifies every archived SHA-256,
compiles the rational verifier and runs both complete exact verifiers.
To rebuild all inputs and all eight modular kernels, omit `--restore-only`.
All commands, return codes and resource measurements are written in the
selected work directory. The independent exterior and scalar calculations
are reproduced by:

```sh
python -B algorithms/physical_to80_20261213/f4_schur333.py
python -B algorithms/physical_to80_20261213/f4_exterior_review.py
```

The nine compressed archives in `data/` preserve 1552 individual input,
seed, log and resource files. Their compressed sizes total 3760859 bytes.
The rational certificate SHA-256 is
`75c2103c137bc11427a3a3fa388ad89c0406bcec80d9587284e9098369eff98c`.
The original preparation receipt retains the exact inputs of the first
calculation. The standalone character helper is copied from the pinned
public PR18 helper; regenerating its inputs gives byte-identical
`colour.dat` and `types.dat`. No unrelated draft result is required.

The initial two-prime rational reconstruction was insufficient: 18055
coefficients failed its bounded reconstruction test. No exact claim was
made from that attempt. The eight-prime reconstruction and both complete
rational verifiers resolve that specific failure. An unavailable
`/usr/bin/time` wrapper also failed before executing any science; the
published resource measurements use Python's operating-system counters.

## Remaining decisive calculation

The full source dimension remains 5584247. The dual extension must retain
the 30112 variables found here and **both** old homogeneous dual variables,
giving 30114 coefficients before the remaining equations. The two
composed first-correction compatibility rows must both be included; their
rank is not inferred from their number.

Solve the full differentiated-scalar and matter equations together with
the required inhomogeneous first-kernel functional. This is equivalent to
the original `(658486+2) by 5584247` augmented membership question. Only
after that decision may the fourth-order source of dimension 16449134 be
used to decide the next incoming map. All endpoint classes and lower-page
images remain required. This packet awards no gate or score point.
