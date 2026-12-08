# Separate odd traces: exterior outer products

Take a literal native trace product with its two odd second jets in distinct
trace factors. The other factors contain only even first jets. Put the two
odd factors first, preserving their relative order, and cyclically put the
unique odd letter last in each. Every crossed spectator and every crossed
letter within either odd trace is even; these rearrangements therefore have
positive graded sign. The original labelled Taylor-slot permutation sign is
retained by `validate_recipe`.

For each complete division of the14 epsilon slots among the two marked
traces and the even spectators, open the unique odd occurrence in each
marked trace. This gives the complete312 coefficients of that partial trace
on the native second-jet variables. The two possible exterior placements
contribute, for each ordered pair of native coordinates,

```text
left[first coordinate] * right[second coordinate]
- right[first coordinate] * left[second coordinate].
```

The remaining spectator trace value and both exact epsilon-division signs
multiply this expression. Sum over every allowed division. This is exactly
the original `epsilon1*epsilon2` coefficient of the complete trace product.
The algorithm is valid for any number of even spectator traces, provided
the two odd occurrences lie in different trace factors. It is not used for
a connected trace containing both odd jets.

This formula removes repeated propagation of every fixed odd colour through
matrix words. Only first-jet word products, the two partial native gradients,
and complete exterior outer products are needed. It retains every one of
the312 rows and312 columns and introduces no factor1/2. The identity is
algebraic over the integers, before evaluating the first jets or choosing a
prime. No numerical rank or trace-spanning hypothesis is used.

The independent reference for new cases is the preceding scalar-row opening:
it fixes each native odd coordinate and propagates the fixed native matrix
through the original ordered word. It does not use this factorized
outer-product construction. Original literal scalar-coordinate checks supply
another direct test of the exterior signs. The published four-matrix source
controls serve only as comparison data in the two explicitly reused cases;
they are not treated as new discovery outputs.

Each matrix factor is reduced before multiplication. The final outer-product
entries are bounded by `(p-1)^2`; multiplying an even spectator residue gives
at most `(p-1)^3`, below2^63 for the registered primes. Every addition is
reduced again. The same pinned native-generator bounds apply to each partial
gradient. No floating arithmetic is used.
