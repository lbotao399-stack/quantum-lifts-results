# Exact CPU-addition-order correction

The frozen producer accumulates cumulative process CPU as the previous
stored total plus the current stage. Its third-stage total is
`1512.9382160589998`, binary64 encoding `0x1.7a3c0bbb5e7f2p+10`.
The frozen checker's call to the current Python built-in `sum` instead gives
`1512.938216059`, encoding `0x1.7a3c0bbb5e7f3p+10`. Their exact difference is
`1/4398046511104` seconds. They use different addition parenthesizations.

The original checker therefore exited with an assertion failure at its
CPU-total equality after traversing every preceding native, inverse,
sampled-row reconstruction, gauge, flavour and resource-cap assertion.
The frozen producer, original checker, registration and receipts remain
unchanged. The failure is retained in `accounting-failure.json`.

`verify_accounting.py` is a separate copy of the frozen checker with one
accounting correction: an explicit left-associated sum reproduces the
producer's declared sequence of binary64 additions. It changes no native
arithmetic or rank test, introduces no tolerance, and keeps both resource
ceilings. The correction is checked on the same frozen evidence.

The failed checker's actual CPU duration was not captured. Its frozen
source sets a 600-second hard process CPU limit. The later independent
coefficient replay conservatively charges that entire 600-second bound
inside the unchanged 1200-second validation allowance; it does not invent
an observed duration.

The still-unexecuted separate coefficient replay had the same prospective
receipt-check idiom. Its v1 runner, checker and registration are preserved
as `independent_replay/*-v1.*`. The pre-execution v2 uses fixed sorted-key,
left-associated CPU aggregation and identical left-associated budget
subtractions in producer and checker. It also deducts the explicit
600-second conservative charge. No candidate, prime, point, coefficient,
rank target or resource allowance changes.
