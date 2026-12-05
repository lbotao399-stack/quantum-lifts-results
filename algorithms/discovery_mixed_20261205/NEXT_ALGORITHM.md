# Two proved zero-only reductions for a future constructor

**Status: mathematical reductions only; not implemented or benchmarked.**
The executed constructor in this package still constructs the complete
source and outgoing bases, both finite frames, and the complete rational
stable-image rank before applying its modular zero test.

Use the existing notation of [PROOF.md](PROOF.md): `V,W` are the complete
stable source and outgoing spaces, `I,J` their finite identity kernels,
and `D` is the unchanged literal `Q0`. The complete classical fortuitous
quotient is

```text
(D(V) intersect J) / D(I).
```

Every fermion degree and every native derivative distribution remains
included. These reductions decide zero only; an unsaturated bound is
unknown and falls back to the complete constructor.

## 1. A complete outgoing frame is unnecessary for the rank upper bound

Retain the complete source basis and its character-saturated integer
frame. Its nonzero minor modulo the base prime identifies the complete
rational identity kernel `I`. The unit-minor argument in the modular
zero proof shows that the full modular source kernel is the reduction
of a basis of `I` whose denominators are invertible at that prime.
Consequently, the modular rank of its literal `D` images is a lower
bound for `rank_Q D(I)`.

Now evaluate the complete stable image at **any** valid native integer
matrix/exterior samples. These evaluations factor through finite
specialization. Their modular rank is therefore a lower bound for the
rational finite-image rank, even when the samples do not span an
injective frame on all of `W/J`.

Thus the existing inequality remains valid:

```text
fortuitous dimension
  <= complete rational stable-image rank
     - modular rank of the sampled finite image
     - modular rank of D on the complete modular source kernel.
```

When the right side is zero, the quotient is zero. No complete outgoing
highest-weight basis or injective outgoing frame is needed for this
conclusion. A future constructor can add outgoing samples adaptively
until the lower rank saturates this bound, then stop. Every evaluated
row must still contain all its coupled degree components.

A positive remaining upper bound does not decide the quotient. The
constructor must then use the existing complete outgoing construction
and rational representative/detector path. A resource limit also leaves
the result unknown.

## 2. Saturating the outgoing identity dimension removes more work

The exact characters give the complete dimension of `J`. Because
specialization commutes with `D`,

```text
D(I) is contained in J.
```

If the modular lower rank of `D` on the complete source identity kernel
equals that character dimension, then

```text
dim_Q J
  <= rank_Q D(I)
  <= dim_Q J.
```

Both inequalities are equalities, so `D(I)=J`. Since also
`D(I)` is contained in `D(V)`,

```text
(D(V) intersect J) / D(I) = J / J = 0.
```

This test needs neither outgoing evaluation nor the full rational rank
of `D`. To certify the needed lower rank, apply the complete modular
source-kernel basis to the literal native `D` coordinates and find a
minor of the required size. Any projection onto literal coordinate
columns gives a valid lower bound. The future implementation must not
first compute the full stable rank merely to choose those columns.

The registered `Sp(3)` stress task at weight `(3,3,4,1,0)`, source length
`10`, demonstrates algebraic eligibility:

```text
outgoing stable dimension  = 1171;
outgoing finite dimension  = 941;
outgoing identity dimension = 1171 - 941 = 230;
modular source-identity-image lower rank = 230.
```

Its executed relative-image calculation also gives

```text
1171 - 941 - 230 = 0.
```

The current run already built both complete maps and the stable rank.
Those observations establish applicability of the proved shortcut;
they do not demonstrate its prospective runtime or memory saving.

## Proposed order and remaining cost

After complete characters and source construction, first build the
complete source frame and try the outgoing-identity saturation test.
If it does not saturate, compute the exact stable-image rank and try
adaptive outgoing evaluations. If that bound remains positive, perform
the complete rational fallback. Preserve every unsuccessful attempt
and all source, output and timing receipts.

The source-frame construction remains an observed bottleneck and is
retained by both reductions. Adaptive sampling has its own cost. A
future implementation therefore needs complete end-to-end paired
measurements, including verification, before making a performance
claim. Neither reduction presently establishes a tenfold speedup or a
new scoring gate.
