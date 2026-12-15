# Generic discovery runtime: retained controls

This package prepares a separately frozen engine. It selects no new quantum
task, imports no case-specific answer, and earns no scientific gate point.
The earlier SU7 trial remains failed under its original clock and sources.

The current runtime, dependency checker, synthetic probes, storage policy and
allocation guard are readable source files. All eight earlier runtime versions
and their complete executed workspaces are retained in
`controls/runtime-controls-v1-v8.tar.xz`. The archive has 204 files, with
33,490,986 uncompressed bytes and 157,696 compressed bytes. Its SHA256 is
`4b920b698964ef442715117652af76a7e847ee4283393d31ba3beb9f07fba80e`.
The adjacent manifest gives every member's byte count and SHA256. Every member
was read back and compared after packaging. No interrupted or failed control
was removed or changed.

From the repository root, restore the retained control directories with:

```bash
tar -xJf algorithms/pro_discovery_streamed_20261211/controls/runtime-controls-v1-v8.tar.xz -C algorithms/pro_discovery_streamed_20261211/controls
```

The independently written receipt checker is
`research-roadmap/unified/reviews/2026-12-11-streamed-runtime/verify_runtime_v8_receipts.py`.
Its saved receipt authenticates all 2,348 installed dependency files
(195,133,213 bytes), all 43 version-8 archive files, every worker and controller
reservation, and the full 1,074,790,400-byte compressed test artifact. It imports
no production controller or dependency helper. The exact CPU charge is

```text
4 + (1+5) + 3 + (1+5) + (1+5) + (1+5) + (2+6) + 5 = 44 seconds.
```

The final synthetic run retained five worker stages and seven controller
invocations over 35,781,219,739 elapsed nanoseconds. Failed and cancelled workers
remain unaccepted. This control used 300 seconds and 600 CPU seconds; it is not
a replacement for the unchanged scientific resource contract.

The separate implementation review states the exact resource guarantees and
environment assumptions. The Python input policy applies to the pinned trusted
engine; it is not an operating-system sandbox against arbitrary hostile native
code. The hard address-space and capped temporary-filesystem reservations bound
process memory and task file data, excluding kernel/slab metadata. They do not
guarantee that the host can supply the entire allowed memory at once.

After complete compressed-byte authentication, only the two redundant physical
zero-file copies from versions 7 and 8 were deleted. Their complete archived
streams remain recoverable, and the cleanup receipt records the exact
2,149,580,800 bytes released. All original control receipts remain unchanged.

The mathematical streamed discovery pipeline is developed separately. A future
claim still requires its complete native controls, current family inventory,
prospective immutable source/dependency publication, fresh-input audit, one
permanent budget from disclosure through verification, and an accepted complete
primitive-class and quantum-fate certificate. Runtime preparation alone does
not satisfy any of these scientific conclusions.
