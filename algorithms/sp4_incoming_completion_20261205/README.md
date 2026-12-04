# Sp(4) incoming boundary rank: the missing 116th image

Date: December 5, 2026, Asia/Shanghai.

The new certificate supplies **116 independent complete native `Q0` images**
of literal finite-rank Sp(4) identities at `(8,3,3;0,0)`, length eleven.
The displayed minor has determinant **877617 modulo 1000003**. The first 115
images agree exactly with the previously independently verified public packet.
The additional source contains **9159 integer trace words**, its full image
contains **28582 integer trace words**, and its next differential is zero
coefficient by coefficient over the integers. No fermion component of its
image is omitted.

The former target of 116 was not attained by the earlier random trial. Its
rank-115 observation was a lower bound; it was not an upper bound. A new
complete-source sampling order found the extra direction at fresh attempt 43.
The current source-basis search is an intermediate computation: it need not
saturate all 132 identities to certify these 116 independent images.

## Exact inputs and independent evidence

- `boundary-rank116.json` contains all 116 recipes, all 384 full-image integer
  functionals per recipe modulo the prime, every selected minor column, and
  the exact determinant.
- `new-boundary-exact.json.gz` contains the complete new source and image
  over the integers, their hashes and the normalization comparison. The
  source uses the repository's existing primitive integer highest projector.
  Its reduction equals `-144` times the modular source in the rank packet;
  the same factor is checked for every output coefficient.
- `replay_boundary_extension.py` authenticates every part of the inherited
  public archive, checks the first 115 recipes and feature rows against the
  old certified packet, reconstructs the new source and image, and recomputes
  the complete 116-by-116 determinant.
- Independent verification is recorded separately under `independent/`.
  It uses the original tuple representation and literal native operations;
  the new packed arithmetic is not its differential implementation.

The frozen earlier archive has SHA256
`94aabf0a4588a985b18337d83b31b3232e88f9c973de85d1cbaab0746077bc1d`.
Its accepted independent rank-115 replay has SHA256
`00d38581cf40856f47b73911bade843cb4bd211271b319dbd333342daf975ffe`.
The absent uncommitted sixteen-point calculation mentioned in the former
continuation file is not used as an input.

## Mathematical meaning

Use the existing universal complex `C`, finite-rank identity subcomplex `I`
and finite quotient `C/I` from the incoming-identity review. All spaces here
have the same stated weight. The previous complete character calculation gives

```text
dim I11 = 132,
dim I12 = 311,
dim (C/I)11 = 9389.
```

The new nonzero minor proves the characteristic-zero statement

```text
rank(Q0 : I11 -> I12) >= 116.
```

Each source is an explicit rationally defined highest projection of a literal
symplectic Pfaffian identity. Its projector denominators are invertible at
1000003. The 384 feature coordinates are fixed integer linear functionals on
the **entire** native image polynomial. A nonzero minor of these functionals
proves independence of the underlying complete images, without assuming an
injective evaluation frame or making any claim from a modular zero.

The joint `Q0` and universal-Cartan map on `I12` kills every image of `I11`.
Consequently its rank is at most

```text
311 - 116 = 195.
```

**Conditional until the separate full joint-rank certificate is independently
accepted:** if that map has a nonzero order-195 minor, its kernel is exactly
`Q0(I11)`. Every universal boundary in `I12` lies in this kernel. Thus the
intersection of the universal image with `I12` is precisely `Q0(I11)`.
Using the already independently certified universal map ranks 3767 and 5754,

```text
rank(Q0 : (C/I)10 -> (C/I)11) = 3767 - (132 - 116) = 3751,
rank(Q0 : (C/I)11 -> (C/I)12) = 5754 - 116 = 5638,
dim H11(C/I) = 9389 - 3751 - 5638 = 0.
```

This closes the only possible incoming classical source for the published
Sp(4) parent when the separate joint-rank certificate is accepted. Its outgoing
closure is a different calculation. A formal survival conclusion must also
retain the exact hypotheses of the existing outgoing Cartan-image theorem.
This packet does not claim a physical anomalous dimension, an unregistered
Pro-budget discovery, a new primitive family, or additional score points.

## Reproduce the new decisive minor

From the repository root, with Python3, NumPy, SciPy and python-flint0.9.0:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B \
  algorithms/sp4_incoming_completion_20261205/replay_boundary_extension.py \
  --out /tmp/sp4-boundary116-replay.json
```

The complete source search is separately reproducible with
`complete_identity_bank.py --length 11 --work WORK`, after restoring the
checked public split archive into the adjacent `sp4_incoming_work` directory.
The search preserves selected recipes, all source and image functional rows,
random state, input pins and bounded execution receipts. The new minor needs
only the explicit published selected recipes and their independent replay.
