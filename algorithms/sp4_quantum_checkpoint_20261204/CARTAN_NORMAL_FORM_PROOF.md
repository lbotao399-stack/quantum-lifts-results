# Exact normal form for the Cartan functionals

This reduction is used only after a complete native source polynomial and
its complete native `Q0` image have been reconstructed. The native colour
algebra remains noncommutative. No source coefficient, image coefficient,
derivative distribution, trace identity or homogeneous correction is removed.

## 1. Inside one Cartan trace

At a fixed registered point every native matrix is diagonal. Its six
positive entries and six negative entries belong to the same exterior
algebra on two generators. The original native letter parity is
`(len(theta)+1) mod 2`: singleton flavour subsets are even, two-index
subsets are odd, and the three-index subset is even.

Two homogeneous diagonal entries commute with the sign dictated by these
parities. Swapping two odd entries changes the sign; swapping an even
entry past any other entry does not. Therefore sorting a trace's native
letters into their existing lexicographic order gives exactly the sign
of the inversions of the odd-letter subsequence. This identity holds
separately at every one of the twelve signed diagonal positions.

If the same odd native letter occurs twice, bring its two occurrences
together using those signs. The repeated odd entry squares to zero:
graded commutativity makes its square equal to minus itself, and two
is invertible both in characteristic zero and modulo 1000003.
Consequently that trace is exactly zero at every registered Cartan point.
This is an algebraic zero, not an inference from sampled evaluations.

No shortcut based on even or odd trace length is needed. After sorting,
the independent evaluator still multiplies dictionary exterior entries
and sums all twelve signed diagonal positions.

## 2. Between Cartan trace factors

The value of each trace is homogeneous, with parity equal to the sum of
its original letter parities. Trace values therefore obey the same
graded commutation rule. Sorting the trace factors contributes the
inversion sign of the odd-trace subsequence. If two normalized odd
trace factors are identical, their product vanishes by the same exact
odd-square identity.

This accounts separately for every crossing inside a trace and every
crossing between trace factors. Even three-index letters remain even
throughout; their exterior degree two is not confused with odd parity.

## 3. Aggregating the complete source

Apply the preceding two identities to every term of the complete source
polynomial and add its coefficient, with the exact combined sign, to its
normalized word. The operation is linear. All original coefficients are
included; terms that acquire the same Cartan word are summed, including
every cancellation. Reduction modulo the registered prime occurs only
after these signed sums.

At each registered Cartan point the value of this collected polynomial
equals the value of the original full native polynomial. This equality
holds for arbitrary homogeneous supercommutative diagonal entries, so
the finite controls check the implementation rather than supply the proof.

The differential is computed from the original full source before this
operation. All 384 full-image functionals continue to use every word
of that unaltered native differential. All sixteen Cartan values are then
independently evaluated, and every one of the 400 row entries is compared
with the frozen production certificate.

## 4. Independence and scope

The constructor uses packed noncommutative words and four-component
exterior arithmetic. The revised verifier reconstructs the full source
from the independent 945-matching expansion, uses the native tuple-word
differential, collects only the Cartan words by the identities above,
and evaluates them with dictionary exterior multiplication on all twelve
signed colours. It imports no packed arithmetic to reconstruct source,
image, or Cartan coefficients.

The interrupted literal verifier and its seven completed rows are retained.
The normalized verifier starts a new, separately pinned verification run;
old rows are not silently relabelled as products of the new implementation.
The original construction goal remains 196, and a fully verified order-195
minor still proves only the lower bound needed for the stated upper bound
of one on the incoming cohomology. The normal form adds no score by itself.
