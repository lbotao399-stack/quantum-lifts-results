# F4 complete-action construction: bounded native pilot

**Status: incomplete; zero score credit.** The published prospective plan
is pinned at `d4e24a898bfbc3770c0a1daff61a0567ca79452d`. This package now has
an executable native first/second/third-jet trace evaluator, an exact
auxiliary-to-native Taylor conversion, and a completed bounded pilot. It
does not yet have the complete invariant bases or incoming kernel required
by **L-C04**.

Only the existing public F4 packet and its explicitly allowlisted inputs
were read. No private or quarantined work and no new SU2 scans were used.

## Exact block and existing knowledge

The sixth-power second source has native dotted-first weight
`(4,4,2,2,2)`, Taylor type `(4,4,3,3)`, and ordinary four-coordinate
highest weight `(4,4,4,2)`.

| Length | Retained independent jet content | Exact dimension |
|---:|---|---:|
| 12 | One third jet and eleven first jets | 904 |
| 12 | Two exterior second jets and ten first jets | 9103 |
| 13 | One second jet and twelve first jets | 3720 |
| 14 | Fourteen first jets | 704 |

`refined_inventory.py` retains the jet inventory in the published exact
cycle-index computation and derives **904+9103=10007**. These are dimensions,
not differential ranks. The incoming images of the first two rows must be
combined in the same full 3720-dimensional middle space.

The historical published theorem gives outgoing rank **703**, hence middle
kernel dimension **3017**. The archived 3016 independent boundaries and one
closed product span that kernel. The closed product may itself be a
boundary. Therefore the current justified incoming rank bounds are

\[
3016\leq\operatorname{rank}Q_0\leq3017,
\]

and the middle classical cohomology dimension is **0 or1**. The number of
homogeneous predecessor directions is correspondingly **6990 or6991**.
Neither choice is assumed by this package. See the explicit qualification
in `../f4_complete_source_20261124/D03_PROOF.md`.

## New executable pieces

`native_jets.py` supplies the literal existing auxiliary X/Y/Z word action,
graded trace products and raising actions. The independent third jet is
retained. The archived convention has the third jet equal to minus the
three-odd-coordinate Taylor coefficient; the code preserves that sign.

`polarization.py` converts every such letter to the pinned native `(a,b,S)`
Taylor coefficients using an explicit coefficient substitution with eight
exterior bookkeeping parameters. It applies no colour or Taylor projector
and performs no normalization division. The exact checks cover all14
auxiliary letters, all37 native letters of degree at most three, and all42
auxiliary raising commutators. The highest-Taylor-factor calculation is

\[
4!^3\,2!\,4!^2=15925248=3456\,(2!^3\,4!^2).
\]

The nonzero integer factor proves that the conversion cannot lose any
colour multiplicity in the selected Schur component. The odd-superfield
parity shift and the natural-functor argument are detailed in
`POLARIZATION.md`; letter-level intertwining alone is not used as a
completeness argument.

`literal_trace.py` reads all52 full26 generators at their pinned native
normalization. Each assignment has four independent first jets, twelve
independent second-jet matrix directions (two exterior coefficients for
each of six second jets), and four independent third jets. The third jets
are not replaced by their Jacobi images. A further odd bookkeeping
parameter evaluates the full graded derivative of each literal cochain.

Every recipe retains all14 labelled Taylor slots. Its four epsilon
contractions have heights `(4,4,3,3)`. This constructs actual invariant
highest-weight polynomials: raising an auxiliary index repeats an index
inside its epsilon contraction and vanishes. The implementation uses
finite alternating sums and full matrix multiplication. It imports none
of the historical colour-selection decorators.

The matrix products use integer arrays. Every factor is reduced modulo the
prime before multiplication, so each contracted sum has the certified
bound **26(p−1)²<2⁶³**. Products of exterior coefficients retain their
Koszul signs. Random assignments supply coordinate functionals; a zero
on those assignments is never promoted to a polynomial identity.

## Completed frozen pilot

The immutable pilot allowed16 recipes for each of the four jet contents,
four fresh point seeds, primes1009 and1013, one worker, at most240 process
CPU seconds and at most2GiB address space. The process limits were enforced.
All requested data finished:

\[
4\times16\times4\times2=512
\]

native source/action evaluations. The32 prescribed comparisons with a
separately expanded symbolic derivative all passed. The durable receipt is
`pilot-receipt.json`, with status `complete_bounded_profile` and the explicit
flag `complete_C04:false`.

The recorded computation stage used **106.212946666 CPU seconds**, with
**106.61024688199905 wall seconds** and **115965952 bytes peak resident
memory**. These are the bounded pilot measurements, not an end-to-end
performance claim; public-input materialization and pre-pilot imports are
not included in that stage timer. The process CPU limit nevertheless
applied to the whole worker.

Each four-point frame gives a certified lower bound of four independent
sampled directions in each declared space at both primes. This is far
below the required dimensions **904,9103,3720,704**. The pilot proves that
the previously absent independent-third-jet evaluation and two-fermion
evaluation are executable. It does not justify extrapolating a completion
time or treating these sampled spans as full cochain spaces.

## Complete reconstruction and solver route

1. **Generate literal native invariant banks.** Enumerate full trace
   products and closed networks of the full invariant metric, bracket and
   Albert cubic. Keep every jet content above. No old colour idempotent may
   be imported, expanded or renamed. The current pilot implements only
   full26 trace products; the Albert-network bank remains to be built.
2. **Build separate predecessor frames.** Saturate independent minors of
   orders904 and9103, and middle/terminal orders3720 and704. Jet content is
   a genuine direct-sum grading of the predecessor polynomial space. It
   cannot be used to separate their overlapping incoming images. Save the
   complete rational recipes and every frame functional; modular nonzero
   determinants only establish independence over the rationals.
3. **Keep the exact action.** Apply the literal graded differential to
   every basis recipe, use the same complete middle/terminal coordinate
   frames, and construct rational coordinates or an exact complete action
   oracle. Sampled zero residuals are insufficient. Required finite
   relations must be proved symbolically or by a full coefficient bound
   and enough CRT primes. In particular, a modular inverse is not a
   rational dual.
4. **Resolve the incoming rank and all freedom.** Decide3016 versus3017
   and retain respectively6991 versus6990 predecessor kernel directions.
   Retain all3017 middle cycles and the complete outgoing image. An exact
   annihilating functional must vanish on all10007 predecessors if used
   to claim the product is non-exact.
5. **Stream the later full-family solve.** A solver can then consume the
   same rational basis/dual/action interface, checkpoint elimination, and
   return an affine solution with every free parameter or a separating
   witness. Count native generation, certificates, restart and final
   verification in its resource receipt.

The present independent-recipe evaluator is a correctness reference. A
practical full search needs shared half-network feature banks and batched
contractions before evaluating tens of millions of frame entries. No
proof currently guarantees that a small fixed trace/Albert bank will
saturate every required space. The remaining large run is not started
under the bounded pilot's registration.

## Frozen score dependencies

| Gate | Unchanged required scientific output | Current status |
|---|---|---|
| L-C04 | Character-complete3720 source and complete10007 incoming/704 outgoing native spaces, full action, relations and homogeneous freedom; a certified complete action oracle is allowed | Open |
| L-C05 | Full solution family or complete separating witness for both the SU3 second-correction task and this F4 source task, all original variables, exact streamed/sparse/action elimination and restart | Depends on L-C04; open |
| L-C08 | Candidate-free complete full-jet and derivative-free blocks, all native cochains/relations/classical cohomology/allowed quantum equations, positive or zero certificates, resume and a reviewable result ledger | Depends on L-C05; open |
| L-D06 | Generic complete finite-order correction engine, known first/third replays, plus a completely decided native case with allowed order at least five | Depends on L-C05; open |

L-C04 also retains its frozen dependencies **F-A02,L-C03**. L-C05 retains
**F-A03,L-C03,L-C04**; L-C08 retains **F-A05,L-C03,L-C05**; L-D06 retains
**F-A03,L-C03,L-C05**. This sixth-power target only allows orders at most
three. Completing it would not satisfy L-D06's order-at-least-five case.

## Replay

From the repository root:

```bash
python -B algorithms/f4_complete_source_20261124/survival_inputs.py --repository . --destination algorithms/f4_complete_action_20261204/inputs
python -B algorithms/f4_complete_action_20261204/refined_inventory.py
python -B algorithms/f4_complete_action_20261204/polarization.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/f4_complete_action_20261204/run_pilot.py --out /tmp/f4-pilot-independent.json
```

The existing materializer authenticates exactly100 public files,
2724659 bytes. It does not execute downloaded code. The bounded pilot
checks its frozen plan hash before running and retains attempted rows if
it stops early. Replay to a new receipt path preserves the published run.
