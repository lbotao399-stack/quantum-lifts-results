# Independent audit of the generic quantum preparation

**Assessment:** the correction-family algorithm and the complete finite-strip
check agree mathematically, within the pinned native relative holomorphic
complex and the stated complete classical-space inputs. The two-slice Sp3
control supplies exact implementation evidence. This review does not
authorize a new target calculation, claim a new primitive state, or award
any scientific point.

The reviewed execution is
`runs/sp3-quantum-complete-control-02`, whose 28 source snapshots were
independently authenticated against its receipt. Later provider/LES
integration changes are a separate version.

## Pinned definitions and analytic premise

| Reviewed file | SHA256 |
|---|---|
| `quantum_lift.py` | `52651569070b8b835bd1829b4ce090e7e77a31fd2726220f060aeed3cb5b150f` |
| `quantum_native.py` | `9093181822b196af9f6c4a05f07785b3a53d04b6c1f801651c50e887ef1cb620` |
| `quantum_verify.py` | `cd336ee81b06e91b3740afc65c7dc97bcb4d6d9ce78b5ccd259467bbc22397b3` |
| `q1_sp.py` | `05fe5d72df92c6441b881a0237486ade74b40f31052447e37480e143a33fee99` |
| `q1d_sp_exact.py` | `cdbab37a109f30f0507bf2f5a348ca92786ebb81661e707b69eb85936a7ed3c9` |
| `q2d_sp_exact.py` | `f2a4e7f8b3cdc7c3df6c95b6379007d015ae7d5c040d02d7271d1335460b4386` |
| Imported `q2bmn.py` | `c7cf501e540c80ac89913e60a0832d179e397901ab5e19bfac51303859ed8c69` |

The three extracted kernel files are fixed at repository commit
`9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`. The exact source snapshots also
retain the runtime theta/word definitions, sign routines and native trace
backend. Their import paths do not supply a sector answer.

I separately verified through the GitHub repository metadata that
`lbotao399-stack/All-loop-holomorphic-kernels` is public, and fetched
[`main.tex` at `dcab65c7d758aef018b61e0b71ce398dca20c4d4`](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex).
The returned Git blob is
`5dc8fa2bcf1c95ad82994e01f7d2b32081fc7af0`.

The required arity statement is Proposition `b-00210`, with Lemma
`b-00213`: every nonzero connected positive-order graph for the specified
cubic interaction is a fan, with one spoke at every interaction vertex,
`n+1` selected input letters and two outputs. This is a premise from the
fixed scheme, not an extrapolation from Q1 and Q2 tests. The odd factor
`eq-graviton-odd-factor` and the charge calculation
`eq-graviton-differential-degree` supply the loss of `n` copies of each
theta flavour. The published appendix gives length shift `1-n` and the
two dotted shifts `+n`.

## Complete order and derivative coverage

Every relative letter uses at least one Taylor/odd slot. After selecting
`r+1` letters from a cochain of native excess `e`, the selected letters
contain at most `r+1+e` slots. A nonzero order-r fan needs `3r` theta slots.
Consequently

```
3r <= r+1+e,
2r <= e+1.
```

Corrections preserve `e`; a quantum differential decreases it by one.
Thus an excess-two centre and every homogeneous correction require only
bare Q0/Q1. All possible incoming cochains have excess three and require
Q0/Q1/Q2. No Q3 or higher bare term is silently set to zero. Induced d2 or
d3 maps can still occur through the retained lower corrections.

For an excess-three Q2 input, the three selected letters must use all six
available slots as theta indices. They therefore have no input jets.
The installed `q2d_sp_exact.py` is stronger than that restricted need: it
implements the exact general input-jet moments, importing only theta
rules and a permutation sign from `q2bmn.py`. Its zero-jet moment is
checked directly:

```
24 * integral_0^1(t1 dt1) * integral_0^1(t2 dt2)
   * integral_0^1(t4(1-t4) dt4)
= 24 * (1/2) * (1/2) * (1/2-1/3)
= 1.
```

The three Taylor-output factors are exactly

```
  1 * 2! * 0! * 0! * 2! =  4,
 -2 * 1! * 1! * 1! * 1! = -2,
  1 * 0! * 2! * 2! * 0! =  4.
```

These agree with the existing native two-loop theta kernel before its
already fixed `-1/6` coefficient and two Sp completeness factors `1/2`.
No coupling or cochain normalization is changed. Both reconnection terms
of each symplectic completeness relation, all choices of the middle
selected input, all commutator placements, and the native Grassmann signs
are retained.

## Complete homogeneous freedom

At each order the algorithm pairs the entire residual against every
classical cohomology dual, takes the exact kernel of the full obstruction
matrix, transforms all earlier corrections by that same kernel, and adds
every new homogeneous cohomology class as an independent zero-leading
parameter. Those parameters participate in every later obstruction.

Exact homogeneous terms are not being declared irrelevant without proof.
An added `Q0 B` in correction order `k` is removed by subtracting

```
Q(hbar^k B)
= hbar^k Q0 B + hbar^(k+1) Q1 B + hbar^(k+2) Q2 B + ... .
```

The earlier coefficients are unchanged, later changes are explicit, and
Q squared zero preserves every equation. Their profiles are precisely the
allowed correction profiles. Repeating in increasing order gives a finite
triangular reconstruction at the charge endpoint. Therefore using full
classical cohomology for homogeneous parameters retains all solvable
corrections and every obstruction.

## Incoming sources have full boundary completions

An incoming source family is solved through order `r-1`. It is not necessary
to make that source itself survive beyond order `r`. Its truncated
polynomial has a full quantum image whose lower coefficients vanish and
whose first possible coefficient is at order `r`. Q squared zero makes
that entire image closed, including every higher coefficient.

If the order-r residual is a target cohomology representative plus
`Q0 P`, subtract `Q(hbar^r P)` from the full image. The result is still a
full quantum boundary and has exactly the recorded leading target class.
Conversely, any source with its first nonzero image at order r satisfies
the preceding equations and belongs to the complete source family, up to
the exact gauge reconstruction above. The charge bounds enumerate every
incoming r. This establishes both inclusion directions for the final
incoming span.

The output is the associated-leading spectral-sequence quotient. This
argument does not replace the formal power-series torsion module by an
untwisted physical cohomology statement.

## Decisive control and its limits

The recursive construction is compared with an independently assembled
full finite-strip matrix calculation. That checker constructs all 17
incoming and 53 outgoing columns, verifies the full matrix product is
zero, and computes the complete cycle and earlier-boundary-prefix kernels.
The three full strip dimensions are `17 -> 53 -> 36`. It compares both
leading subspaces with the recursion, rather than comparing only their
dimensions.

| Already-known Sp3 control | Complete classical H | Complete all-order leading H | Homogeneous correction dimensions |
|---|---:|---:|---|
| `(1,1,2,1,1), L4` | 8 | 8 | `0` |
| `(0,0,3,2,2), L5` | 0 | 0 | `8,0` |

The second slice checks that a zero initial cohomology does not cause the
eight allowed first homogeneous corrections to be dropped before solving
the next order. The separate 67-word kernel controls have 66 nonzero Q1
actions and 36 nonzero Q2 actions, and check every Q-squared coefficient
through order four. First-jet dressings are included.

Receipt SHA256:
`b17492e1c82e17405f337af0f6816ac60f66c6a100eab54f6dded060882f5d99`.
Kernel-control SHA256:
`e06d3e1ebc0c34a51766b47a634a3e3d95fb3a1f76c6bfc8a276c61f7d207193`.
The two complete matrix-check hashes are
`2702319d0ce5bf6cd998c07980aa4a86f2fec822c3dccd9a5b6cab717bfd293d`
and
`11203cec7620dccf44d8c5d20e1d03b24564679e806ff6b60c4e0451602cb25a`.

The colour/Taylor kernels and native basis realization are shared inputs;
the recursive correction elimination and the full strip construction are
separate checks. These short control spaces lie below the first Sp3
identity degree, so nonzero finite-identity preservation is not exercised
by this control. Its general validity comes from the exact polynomial
matrix-coordinate differential-operator interpretation. For a new finite
task the direct checker also explicitly acts with each required positive
kernel on **every** source identity and verifies zero in the complete
target quotient. That coverage must remain in the task certificate unless
replaced by an independently sufficient exact proof.

No odd quantum Ward transport is assumed, no product completeness is
inferred from this calculation, and no absence of a native space or higher
kernel is converted into a zero answer. Such a missing input raises an
error. This audit is preparation evidence only.

## Final block-checker and runtime integration review

The preserved v2 control above is distinct from the final v5 control at
`quantum-controls/accepted_sp3_v5/`. The v5 manifest has SHA256
`d81ca6c6d75370ec886bc817a0a3248a6971bba5058f18cc8a3769a7d894d14c`;
its receipt has SHA256
`ccbb4e455e2c91d498d8dbc03ce196ae0d361aaa0e5dc78bf31cdd803cd6d4ba`.
It preserves 80 artifact members and the exact source snapshot, including
the lazy identity-cohomology module and generic runtime dependency.

The independently reviewed block checker is `quantum_block_verify.py`,
SHA256 `4fc84112e7a17e3377c1ad982bdc6981d498b07f22c31d7e0bee4fdfe8e4ff13`.
The corresponding lift producer is
`5c377ad043152d950a0924e4fa2ab972ded51d350f7c231ed40191a8a0989b33`;
the native positive-kernel wrapper is
`498a1f017a7efde725d0282c4ac1d0f86c98bd62ac1529c9c1597d3c48a3d4ed`.

The block checker imports no `LiftFamily`. It separately reconstructs every
coupled residual, checks its exact boundary/cohomology split, verifies the
full obstruction kernel by rational annihilation and an identity minor
with a matching modular rank, then extends with every homogeneous class.
It checks the entire allowed incoming-order list, the full outgoing
annihilator, the final quotient kernel/duals, and the literal completed
representatives. The same logic checks a supplied candidate with a nonzero
classical exact part, so the candidate is not silently replaced by a
preferred cohomology representative.

The classical input check separately authenticates all formal words,
character-saturated native frames, complete finite identities, native
projections, literal Q0 columns and all kernel/dual certificates. The review
identified and closed a shape-validation omission: finite differential
column counts must equal the full source dimension, formal column counts
must equal both the source row count and declared dimension, projections
must have exactly one column per formal row, and the finite rows must equal
the declared selected formal rows. Extra unused incoming columns therefore
cannot alter a certified cohomology rank.

The v5 control passed both full 17/53-column strip calculations, the block
checker, all 67 kernel-word controls and literal-candidate linkage, using
the strict precompiled runtime frame backend. It generated only the same
12 already-known Sp3 spaces. Its wall time was 7.240952824 seconds; its
reported process CPU time was 8.405776999999999 seconds. These are controls,
not a performance comparison or a new target computation.

The mathematical premise concerning all positive kernels is explicit:
they are the pinned polynomial matrix-coordinate operators, preserve every
finite polynomial identity, and satisfy the pinned full-Q nilpotence
theorem. The scalable block checker uses this exact premise for unqueried
positive identity directions; it does not independently recompute all of
those columns. The direct small-control checker does compute them, but
these control spaces have no nonzero finite identities. Thus the final
review accepts complete block elimination conditional on the stated native
operator theorem, without claiming that the small controls themselves
prove that theorem or verify a new finite-rank identity sector.

One subsequent source-provenance-only change in `quantum_native.py`
(SHA256 `9e63c6e1f681f113d5831726f8997ef78ec56f3e98e577c42bbf20d42aa9a7f2`)
imports supplied authenticated kernel definitions directly from their
read-only source root. Copies in the writable output tree are artifacts
only. The operators, charge cutoffs and exact arithmetic are unchanged.
The preserved v5 execution remains pinned to its earlier wrapper hash;
the later sandbox-control receipt authenticates the admitted loader path.
