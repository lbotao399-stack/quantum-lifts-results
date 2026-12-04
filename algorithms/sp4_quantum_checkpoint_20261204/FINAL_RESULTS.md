# Sp(4): complete incoming vanishing and formal survival

The published primitive parent at flavour-first weight `(7,2,2;1,1)` and
native length11 has a nonzero all-order formal completion under the
manuscript's explicitly retained full-kernel and pagewise Cartan-image
hypotheses. The only possible positive incoming source is now proved
acyclic. Every outgoing order is decided by the separate complete target
certificates and the finite native charge bounds.

The full proof is [SURVIVAL_PROOF.md](SURVIVAL_PROOF.md). Its numerical
composition is checked by [verify_closure.py](verify_closure.py), with
the retained output [closure-verification.json](closure-verification.json).
The decisive independent assessment is [FINAL_REVIEW.md](FINAL_REVIEW.md).

## Exact incoming calculation

The source is the complete native sector `(8,3,3;0,0)` at length11. The
published universal complex `C`, finite-colour identity subcomplex `I`, and
finite quotient `C/I` retain their original definitions and normalization.

| Native length | Universal dimension | Finite Sp(4) dimension | Identity dimension |
|---:|---:|---:|---:|
| 10 | 5039 | 5023 | 16 |
| 11 | 9521 | 9389 | 132 |
| 12 | 9466 | 9155 | 311 |

The complete universal ranks give

```text
9521 - 3767 - 5754 = 0.
```

The independent boundary extension gives an order116 minor with determinant
877617 modulo1000003. The independently replayed augmented map on length12
identities gives an order195 minor with determinant919103 at the same prime.
These are rational rank lower bounds from actual native Pfaffian recipes.

Every identity boundary is killed both by the full classical differential
and by universal Cartan restriction. Hence

```text
116 <= dim Q0(I11)
    <= dim (I12 intersect Q0(C11))
    <= dim ker(augmented map on I12)
    <= 311 - 195
     = 116.
```

Every inequality is an equality. The complete finite ranks and cohomology
are therefore

```text
finite incoming = 3767 - (132 - 116) = 3751,
finite outgoing = 5754 - 116 = 5638,
finite source cohomology = 9389 - 3751 - 5638 = 0.
```

The first116 boundary images and the195 selected identity sources form an
explicit complete rational recipe basis: applying the augmented map to a
linear relation first removes all195 source coefficients; the boundary
minor then removes all116 remaining coefficients. Their total is311.
The deterministic archive is [identity-basis-311.json.gz](identity-basis-311.json.gz).

The original construction goal196 is preserved as unmet. It is now proved
impossible for this complete domain and this class of functionals:
every augmented map has a116-dimensional kernel and thus rank at most195.
The verified195 witness reaches the exact upper bound. The observed184
image-feature rank is not assigned as the full native Q0 rank, and the
identity cohomology at length12 is not claimed to vanish.

## Complete independent replay

The replay constructs all195 complete native sources and all195 complete
native images with the separate literal tuple/projector/differential path.
All400 functionals on each row agree with the construction certificate.

| Independently completed operation | Exact count |
|---|---:|
| Native source coordinates reconstructed modulo1000003 | 4614471 |
| Native image coordinates reconstructed modulo1000003 | 3941062 |
| Complete-image functionals compared | 74880 |
| Universal Cartan functionals compared | 3120 |
| Total functional entries compared | 78000 |
| Retained rational identity-basis recipes | 311 |

The native polynomials are reconstructed in full. Equality to the frozen
construction is checked on all78000 functional entries; it is not described
as a separate coefficient-by-coefficient comparison to unstored producer
polynomials. The nonzero independently recomputed minors themselves certify
the ranks of these actual native sources and images.

The adopted native replay uses2967.240926717 process CPU seconds. Its largest
individual-process peak RSS is429864KiB. The49-row prefix and six bounded
worker executions retain their separate receipts; all six worker exits are0.
Overlapping wall times are not summed, and the individual memory maximum
is not presented as simultaneous aggregate memory. Earlier slow attempts,
the188/195 construction attempts, and the stopped123-of132 source search
remain separately recorded. No end-to-end speed or Pro-budget claim is made.

All native rows, recipes, plans, source pins, stage logs, exit codes,
resource receipts and restart snapshots are authenticated by
[INDEPENDENT_REPLAY_MANIFEST.json](INDEPENDENT_REPLAY_MANIFEST.json).
Replays should write to temporary output paths so frozen resource-bearing
receipts retain their exact hashes.

## Outgoing completion and scope

The complete first target has zero cohomology:

```text
13035 - 10491 - 2544 = 0.
```

The complete second target has26 classes and injective Cartan restriction,
certified by the inherited order253 combined minor, determinant217073
modulo1000003:

```text
1451 - 1198 - 227 = 26.
```

The adopted pagewise theorem makes every induced obstruction Cartan-null.
The first and second corrections therefore exist with all homogeneous
freedom retained. Higher outgoing orders have negative flavour counts;
higher incoming orders have negative dotted counts. Consequently

```text
Q(O0 + hbar O1 + hbar^2 O2) = 0.
```

The completed class is nonzero over formal power series and remains nonzero
over Laurent series, using the bounded native filtration and the exhaustive
absence of incoming pages. The proof explains exact highest-weight projection
of the raw parent and restoration by a full Q-boundary.

The result supplies existence and nonexactness. Complete coefficient arrays
for O1 and O2 are not supplied. Quantum-product independence, instanton
protection and an untwisted physical operator dictionary remain separate
questions. The manuscript hypotheses are pinned by the composition receipt.

## Historical checkpoints and scoring

`README.md`, `UPPER_BOUND_PROOF.md` and the nested replay review preserve
their earlier checkpoint statuses. This final result supersedes those
pending status statements without modifying their frozen evidence.

This is further mathematics for an already known classical parent. The
existing formal-survival gate does not award another point for this result;
the unchanged single score remains57/100. The requested65 target is open.
