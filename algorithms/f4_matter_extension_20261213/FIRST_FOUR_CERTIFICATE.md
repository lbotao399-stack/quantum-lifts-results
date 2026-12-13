# Complete frozen coefficient packet for four scalar inputs

The archive `data/first-four-complete-certificate.tar.gz` contains the
complete compact tensor data for inputs (0,0,0,6), (0,0,0,8), (0,0,1,5)
and (0,0,2,4): respectively 37,2,44,39 scalar copies, totaling122.
These are the four fully completed types at the end of the original
one-hour campaign. Its incomplete status and every original raw log
and resource receipt remain in the archive. No coupled rank or score
is claimed by this packet.

## Actual coefficient payloads

`coefficients/complete-spectator-basis.txt` stores every coefficient of
the complete shape-(2,2,2) basis in the native first-cube extremal
coordinates: all53 types, all202 copies, all five exterior-cube
branches, and6603 nonzero coordinate rows. Its header gives53 and202.
For each type its next line gives the type index, four Dynkin labels
and copy count. Each branch then gives its index and row count,
followed by the complete second-cube mask and all copy coefficients
on each row.

`coefficients/exterior-extremals.txt` contains all two exterior-square
and all five exterior-cube lowest and highest lines and their exact
native metric norms. Each record gives degree, four labels, norm,
lowest-row count and highest-row count, followed by mask/coefficient
pairs for both complete extremal tensors.

The four `highest-seeds-*.txt` files contain the complete third-cube
weight spaces and all highest seed coefficients for every spectator
type, including zero-coupling types. The header gives53, full source
width, and final scalar copy count. Each type line gives index, four
labels, spectator copies, weight-space size, coupling count, full
column offset and full column width. Each following weight-space row
gives its cube mask and every coupling coefficient. The full source
widths are296,11,496,391.

For each input, `inputs/` contains the complete plan, every selected
native equation, the entire integer scalar kernel, its exact
coordinate-independence receipt, and every marked spectator row.
The integer kernel's free-coordinate minor is diagonal with the
positive denominator-clearing entries in its receipt. The unscaled
rational basis has an identity minor. All spectator multiplicities
and cross-type variables retain their original order and scale.

The full marked-ghost factors for these four inputs are also included.
The complete ten-type18 ghost coefficients, their independently
checked decomposition, and all592 retained ghost-null directions are
included as inherited packet sources. All1117 original variables
are still required for the eventual coupled equation.

## Exact reconstruction of complete native tensors

The complete scalar tensor is specified by the archived spectator
basis, full highest seeds, native Casimir recurrence and integer
kernel. The complete marked tensor is specified by its archived
spectator rows and the explicit inverse in
`TEN_TYPE_SPECTATOR_PROOF.md`. All native brackets, metrics, raising
indices, extremal lines and source files needed for both inverses
are actual archive payloads.

The large expanded candidate and transfer files are not archive
payloads. `MANIFEST.json` explicitly separates them under
`reproducible_precursors_not_bundled`, with both original compressed
and uncompressed hashes and byte counts. They are reconstructed
exactly from the bundled complete dictionaries and sources.
Original expanded scalar and marked hashes appear separately for
comparison. The interrupted bounded0024 marked output is recorded
as a failed attempt in the original logs; it is not treated as a
complete tensor.

From the repository, authenticate every payload without expansion:

```bash
python -B algorithms/f4_matter_extension_20261213/restore_first_four_certificate.py \
  algorithms/f4_matter_extension_20261213/data/first-four-complete-certificate.tar.gz \
  /absolute/empty/verification-directory
```

To reconstruct every native coefficient of one complete input, add
`--expand 0008`; the other accepted labels are0006,0015,0024.
The restorer compiles only the archived sources. It first reconstructs
and compares all six complete coefficient dictionaries, then rebuilds
every candidate and transfer file for the selected input and checks
their original uncompressed hashes. It applies the full integer
kernel, tests the complete native transfer and highest equations,
and compares the complete scalar file. It then reproduces every
marked spectator row and applies the complete native inverse.
The default one-core restoration cap is900 elapsed seconds with
12GiB address space and2GiB per file; this is a reproduction limit,
not a claimed performance result.

The full0008 restoration is run as a same-input archive control.
The four original independent compact reviews remain separate
evidence: every complete source kernel, every literal transfer
preimage, every globally merged transfer row and every marked
coefficient passed for all122 scalar copies.

## Original failure and remaining work

The original campaign stopped at its unchanged3600-second ceiling.
Its0104 whole-transfer check had not completed, so its first four
finished branches were not accepted as a complete certificate.
`original-logs/` preserves every file authenticated by that closeout,
including the elapsed-ceiling failure and the earlier interrupted
marker attempts. A separately registered phase2 continuation does
not change those original results.

The remaining six types, the complete merged1117-variable marked
kernel, all other global output equations, both old homogeneous
dual directions, and both compatibility rows remain obligations.
The canonical score remains governed by the complete gate.
