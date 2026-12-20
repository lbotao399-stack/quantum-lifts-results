# Feasible ordered control before the first run

[The initial registration](https://github.com/lbotao399-stack/quantum-lifts-results/blob/48cd4227fa5e1bfe0801a149c23f67fd74ed86c9/algorithms/orthogonal_probes_20261220/REGISTRATION.md) fails its feasibility check. At $k=1$ the second preparation in that reference was to have normalized energy response at least $5/8$. But the two-slot letter can carry at most one dot there, so the response is at most $1/2$. The third normalized mark must then be three fifths of the first. The proposed reference class is empty in that case. Do not count a power result for it.

No new target or reference calculation has been run. Register this replacement for the ordered control in all 54 decisions, keeping the original probes, complete windows, selection, orientation null, predictions, error limits and cutoff unchanged.

| Normalized control | First subspace | Second subspace | Rest |
|---|---|---|---|
| Original two, identical | $[1/64,1/32]$ | $[15/32,1/2]$ | $[1/8,1/4]$ |
| Additional right rotation | $[3/320,1/32]$ | $[9/32,1/2]$ | $[3/40,1/4]$ |

Allow a full symmetric perturbation of norm at most $1/128$ in each normalized matrix. Retain the one-field inequalities throughout. All three diagonal blocks can, for instance, use the midpoints of the first row and three fifths of those values for the third probe, before perturbation. Include a mixed control as well. The lower contrast after perturbation in the widest case is $9/32-1/32-2/128=15/64>1/5$. An empty alternative or selection failure earns nothing.
