# Independent complete-I10 differential review

The complete length-ten identity bank has dimension 16 at native dotted-first
weight `(0,0,8,3,3)`. I authenticated its source hash and every native source
pin, then decoded all 54659 source coefficients in the unchanged exported
`[coefficient, word]` order.

`verify_i10_independent.py` applies the upstream `sp3_native.q` implementation
and separately applies the literal differential to every source. It compares
all 274429 nonzero image coefficients exactly over the integers, checks the
full native second differential on all sixteen images, and independently
reconstructs all 256 entries of the coordinate Gram matrix. These are
arithmetic coordinates, with no physical-inner-product claim.

The independent standard-library determinant of the retained sixteen native
word coordinates is 372995 modulo 1000003. This is nonzero, so the rational
image rank is at least 16. The source dimension is exactly 16, giving the
matching upper bound without any sampled-zero inference. Thus

```text
rank Q0 on I10 = 16,
rank Q0 on I11 <= 132 - 16 = 116.
```

The independent receipt is `i10-independent.json`; the check used
50017179577 process CPU nanoseconds and 538152960 bytes peak resident memory.
The source decoder and native representation definitions are shared inputs;
the two differential implementations and final determinant operation are
the separately executed decisive checks.

Accepted only for the complete I10 differential. This does not improve the
existing 115 lower bound on the I11 image, prove finite incoming cohomology
zero, or decide the Sp4 class's perturbative fate. No score points follow.
