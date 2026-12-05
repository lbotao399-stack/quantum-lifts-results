# Opening both odd second jets

The native second jets and the two exterior bookkeeping parameters are exactly
those of `f4_complete_action_20261204/literal_trace.py`. Each scalar source
cochain contains two odd second jets and ten even first jets; all fourteen
labelled Taylor slots remain in the original epsilon alternations.

Place one native odd-coordinate vector in the coefficient of `epsilon1` and
another in the coefficient of `epsilon2`. There are two placements in every
ordered trace product. Assigning `epsilon2` to the first odd occurrence gives
`epsilon2*epsilon1 = -epsilon1*epsilon2`; assigning it to the second gives
`epsilon1*epsilon2`. These are the `-1,+1` coefficients in the two opening
terms. They also apply when the odd occurrences lie in different traces:
the original order of the trace factors fixes the exterior sign.

For each placement, cyclically move the opened matrix occurrence to the end
of its trace and multiply by the spectator trace values. After extracting
the exterior parameters the coefficient matrices have ordinary commuting
entries, so this matrix rotation has no additional sign. The original
`validate_recipe` call keeps the epsilon-slot permutation sign. The other
odd occurrence is replaced by the fixed native generator; every colour of
the opened occurrence is recovered by the unchanged native trace pairing.
Adding both placements therefore computes the complete `epsilon1*epsilon2`
coefficient, with no factor `1/2`.

The single-coordinate implementation fixes one of the312 native variables
and returns the312 coefficients of the second variable. The batched
implementation performs exactly the same operations on all52 native colours
of one Taylor pair. Matrix multiplication distributes over this extra array
axis. All six pairs are evaluated, so the full312-by312 matrix is retained.
No colour slice is used to represent the rest of a polynomial.

## Complete action and nilpotence

The original graded differential is expanded before applying the already
checked one-second-jet opening. For the two odd occurrences, its terms are

```text
Q0(Y first ... Y second) = (Q0Y first) ... Y second
                         - Y first ... (Q0Y second).
```

Each `Q0Y` is the native commutator of its first-jet pair. All four resulting
one-second-jet trace recipes remain present. This gives all312 coefficients
of the action. Applying `Q0` again gives

```text
(Q0Y first) ... (Q0Y second)
- (Q0Y first) ... (Q0Y second) = 0.
```

The code verifies this cancellation as an exact integer trace-word identity,
before any matrix assignment. The full generic scalar source is also
reconstructed from the exterior coefficient matrix and the original two
native odd-input vectors. The original literal scalar evaluator independently
checks selected exterior entries, every action coordinate in the first case,
the fixed remaining action coordinates, and the full generic source/action.

## Cache validity and arithmetic

Only first-jet word and even spectator-trace caches survive a change of the
fixed native odd input. Every dependent mixed-word and mixed-trace cache is
cleared. The batched mixed-word cache is capped at512 entries, each having
at most52*26*26 signed64-bit integers. The separate scalar-row implementation
caps its mixed-word cache at16384 ordinary26-by26 matrices. All cached
values are reduced modulo the registered prime.

Every matrix product contracts26 entries. Each entry is between0 and
`p-1`, so the absolute integer sum is at most `26*(p-1)^2 < 2^63` at both
registered primes. Trace extraction and subsequent scalar multiplication
are also performed before modular reduction with explicit finite bounds.
The native-colour contraction is bounded by
`676*max(abs(native generator))* (p-1) < 2^63` and checked in code.

The batched/row comparison changes the implementation but shares the same
mathematical decomposition. It is not described as an independent derivation
of the whole F4 theory. The literal scalar checks and this termwise proof
are the decisive checks of signs and contractions. The finite evaluations
never prove an assumed zero polynomial or a complete invariant basis.
