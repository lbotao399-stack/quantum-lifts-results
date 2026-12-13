# Independent review of durable selected minors

The separately registered `streamed_cartan_checkpointed.cpp` retains the
complete source basis and every evaluation operation of the earlier frozen
driver. Its focused diff adds output streams and atomic checkpoint writes.
No generator, skeleton, source coordinate, evaluation seed, pivot update,
or determinant operation changes. `RowProfile` insertion and determinant
arithmetic are byte-identical before the serialization member function.
The earlier independent integer-minor and overflow audit therefore applies.

After each completed target skeleton, the checkpoint records the selected
minor of the classical rows evaluated so far. During the subsequent Cartan
sweep, it records the selected minor of the stacked rows evaluated so far.
All rows have the same complete source-coordinate domain. A nonzero partial
minor proves a rational rank lower bound without requiring completion or
injectivity of the family of target functionals. The file is closed before
renaming the adjacent temporary file; an interrupted write leaves the
previous complete JSON checkpoint intact on this filesystem.

The `classical_partial` and `classical_complete` stages supply lower bounds
on the outgoing classical rank. The `joint_partial` and `joint_complete`
stages supply lower bounds on the stacked classical-and-Cartan rank. A
joint-stage checkpoint must not be used as an outgoing-only minor. Because
the current snapshot replaces the previous one, a final joint snapshot by
itself does not retain a separate outgoing determinant. Recovering the
outgoing lower bound requires a retained complete output or another
independently authenticated classical-stage minor. Partial bounds must
never be described as completed native maps.

The wrapper validates the prime, seed, sector, letter length, determinant,
and minor row/column ranges; it saves the checkpoint digest even when the
process times out. A consumer must additionally match the complete source
dimension to the independently certified character and use the stage
semantics above. Exact Cartan-kernel vanishing still requires saturation by
the complementary incoming and joint lower bounds, together with the exact
native annihilation identities.

The completed length-three control uses the same frozen seed as the prior
driver. Independent comparison gives equality of **every final field except
elapsed seconds**. The checkpoint equals the final joint minor:

- Complete source dimension: **44**.
- Literal evaluated rows: **676**.
- Selected rank: **42**.
- Determinant modulo 1,000,003: **586,519**.

This is the same selected minor already recomputed from all literal matrix
entries by the independent integer Bareiss audit in `review_streaming.json`.
The focused automated receipt is `review_checkpointed.json`, reproduced by
`python -B algorithms/su3_native_continuation_20261213/review_checkpointed.py`.
No new rank assertion or score change follows from checkpointing itself.
