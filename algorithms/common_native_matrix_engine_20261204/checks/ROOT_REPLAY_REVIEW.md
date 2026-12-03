# Independent replay and scope review

Date: 2026-12-04 (Asia/Shanghai). Reviewer: primary agent, separate from the
engine implementation agent.

The primary agent reviewed the gauge realization interface, the invariant
character saturation argument, the native differential identities and the
complete small charge blocks, then ran the published entry point independently
from the full repository checkout. The resulting
[second-run.json](second-run.json) agrees exactly with
[the original mathematical output](../results.json) for all three groups.
Execution times and process-specific metadata are not used as equality tests.

The comparison included both complete charge blocks, every basis and relation,
every native Q0 matrix, all kernels/images/cohomology representatives, all
gauge/root completeness controls and the independent native trace comparisons.
There are no group-specific mathematical branches in the common engine.

The exact dimensions and ranks are:

| Group | Theta `(1,1,1)`, lengths 1,2,3 | Q0 rank | Cohomology |
|---|---|---:|---|
| SU3 | 0,3,2 | 1 | 0,2,1 |
| SO7 | 0,3,1 | 1 | 0,2,0 |
| G2 | 0,3,1 | 1 | 0,2,0 |

The second block, theta `(0,0,0)` and dotted `(1,1)`, has complete dimensions
`0,1`, zero Q0 and cohomology `0,1` in each group. No omitted letter or derivative
is compatible with these charges. An arbitrary larger block remains unsupported
unless its generated invariant basis saturates the independent character count.

This review supports L-C09 only after its L-C03 prerequisite is satisfied. It
does not certify a quantum kernel, a physical loop order or a new family.
