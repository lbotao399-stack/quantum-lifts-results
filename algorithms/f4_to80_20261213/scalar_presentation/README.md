# Complete native exterior-cube frame and six-scalar highest tensors

This calculation supplies the complete scalar input for the remaining F4
third-page equations. It changes no gate or score.

## Full native frame

All `C(52,3)=22100` exterior-cube words are retained. The five colour
summands, in the inherited Dynkin convention, have dimensions

```
0000:1, 0002:324, 0100:1274, 2000:1053, 0020:19448.
```

The stored columns are literal integer raising words from native lowest
vectors. Every one of the 1465 complete weight matrices is square and
invertible. A separate bit-parity implementation reconstructs all 22100
columns and all 759726 nonzero integer coefficients, verifies their
weights and independence at a second prime, and checks every one of the
104 rational equations for `e_a wedge u2_low`. This is a full change of
coordinates, with no isotypic projection or omitted native direction.

## Complete S222 tensors

For each of the 53 colour types and each of the five first-cube summands,
the second-cube seed obeys all four complete simple-root power relations.
Its values on every needed first-cube word are determined by the stored
literal raising words. The first-to-second transfer is then evaluated on
both exterior-square summands and every one of the 52 adjoint colours,
with all inverse-metric wedge terms retained. The equal-degree kernel is
the complete Schur functor of shape `(2,2,2)`.

The sixteen registered prime calculations all give the full 202 columns.
After rational reconstruction, the native GMP verifier checks

```
53 colour types
202 independent rational columns
56649 simple-root equations
161913 transfer equations
0 residuals
```

Identity coordinate minors establish independence. The complete modular
rank and the independent full character give the matching upper bound.
The largest reconstructed numerator and denominator use 36 and 39 bits.

The archive contains the full native frame, all sixteen modular outputs,
every exact scalar column, the exact replay logs and measured resources.
It does not replace the unresolved differentiated-scalar and matter
equations on the previously certified 30112 invariant parameters.

## Reproduction

From the repository root, with Python, SymPy, a C++17 compiler and GMP:

```bash
python algorithms/f4_to80_20261213/scalar_presentation/archive.py --restore --output /tmp/f4-scalar
python algorithms/f4_to80_20261213/scalar_presentation/review_frame.py --frame /tmp/f4-scalar/frame/cube-frame.json --output /tmp/f4-scalar/frame/replayed-review.json
g++ -O3 -std=c++17 algorithms/f4_to80_20261213/scalar_presentation/scalar_exact.cpp -lgmpxx -lgmp -o /tmp/f4-scalar/scalar/scalar_exact
cd /tmp/f4-scalar/scalar
./scalar_exact
```

`frame.py`, `prepare.py`, `scalar_mod.cpp` and `reconstruct.py` regenerate
the archived inputs and columns. Their registrations preserve the full
domains, native input pins, resource limits and prime list. The separate
S333 continuation is not an exact result until its complete equations
and independent checks finish.
