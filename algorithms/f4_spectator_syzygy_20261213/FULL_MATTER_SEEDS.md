# Complete factored matter restriction (2026-12-15)

This checkpoint supplies the homogeneous left-hand matter operator for the full third-order F4 augmented problem, not its inhomogeneous solution.

## Construction and completeness

Retain the complete two-column spectator module of shape (2,2,2), with all 53 highest types and 202 multiplicity copies. For each ghost-active terminal highest weight and each spectator highest weight, use the complete exterior-cube weight space, imposing every raising-power condition in the same native order as the scalar-transfer construction. The contraction against the lowest spectator line and its inverse by raising operations identify these highest seeds faithfully. There is no removal of any native multiplicity or correction direction.

On the last cube the matter map is the equivariant contraction
```
K(x wedge y wedge z) = [x,y] tensor z - [x,z] tensor y + [y,z] tensor x.
```
It commutes with the colour action and hence with the highest-seed coordinate identification. Every compatible ordered pair of bracket output and remaining colour is recorded, including zero entries. The spectator and ghost multiplicity coordinates remain untouched. Multiplying these factors by the complete scalar-transfer kernels gives the homogeneous matter operator on the original paired variables; no additional restriction is imposed on those variables.

The independent replay uses tuple exterior arithmetic instead of the producer's bitmask arithmetic, enumerates the entire cube and ordered-pair spaces, computes multiplicities by Weyl reflection independently of the producer, verifies the full raising-power equations and seed independence, and computes each coefficient by inverse preimages. The common native weight ordering and original highest-seed normalization are inherited. The reviewer verifies the supplied seed basis, rather than choosing a new basis and comparing unlike coordinates.

## Extra matter source type

An independent character count of the full spectator module tensored with the ordered colour pair gives 160 highest types and 50,674 multiplicities. Exactly one highest type is absent from the terminal scalar module: (0,0,5,0), with multiplicity one. All 97 active terminal types have a matter partner. The CI verifier independently confirms the 160 labels and the unique extra type.

The extra type cannot pair with the dotted-spin-zero ghost domain after the separate pure-ghost bracket conditions: each four-ghost factor is the irreducible (0,0,2,1). The extra highest weight is twice this weight minus the fourth simple root, whose Dynkin coordinates are (0,0,-1,2). At this weight the two possible tensor vectors are obtained by applying the fourth lowering operator on either highest factor. Their raising images agree and are nonzero, so their highest kernel is the antisymmetric difference. All other simple raising operators annihilate both vectors. The dotted-spin-zero subspace is symmetric under interchange of the two degree-four exterior factors: the signed SL2 column exchange acts trivially on singlets, and both the exterior-block sign and the fourth-power sign are positive. Thus this extra type is excluded by the exact ghost conditions, not by a projection or a numerical rank guess. The analogous inherited ghost conditions on the old matter RHS must still be respected during the actual coefficient assembly.

## Accepted native replay

Run [49579279449](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49579279449), head 086a6c957fd33e54b9cdb7c96cf625bc8cfd7cca, independently verified all 5,141 blocks, 26,459 ordered-pair rows, 716,051 factor positions, 228,968 nonzero factor positions, 3,834,514 seed positions and 2,747,471 raising-power presentation positions. The expanded raw paired position count is 4,975,162. The verified dimensions remain 126,002 raw scalar columns, 294,994 raw paired columns and 30,112 final paired columns. See [receipt](full-matter-seeds-accepted.json) for exact hashes and artifact provenance.

## Remaining obligation

Assemble the actual old matter RHS with all colour replacements and both homogeneous dual directions; combine these factors with the complete scalar transfers, differentiated-scalar rows and both compatibility rows. Decide membership in the full augmented row space, then, if the class survives, solve the full fourth-order chain. The current result does not establish that either higher differential is zero or nonzero. No gate or ledger changes. The level-29 SU3 chain and through-level-30 second-order window are already covered by PR22's later completed calculation and were not repeated.
