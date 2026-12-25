# Full orthogonal jet window through level 36

20 December 2026, Asia/Shanghai. At [1d3a58a](https://github.com/lbotao399-stack/quantum-lifts-results/tree/1d3a58a9829a098f8aeca3eae90cbf7bf5eb174a) register a separate full trial of the $SO(11)$ track of [F-C05](../../research-roadmap/unified/MILESTONES.md#f-c05) before its computations. The fixed reference is 24. The [three-colour track](../next_pages_20261220/REGISTRATION.md) retains its endpoint 45. A single track must be independently complete. There is no pooling across tracks, partial point or change of endpoint.

[scope.csv.gz](scope.csv.gz) freezes 15834 dotted-first charges and 219464 length blocks. The SHA256 of the decompressed CSV is `4ee30ad73b4009c1904170675c1d6a876c48d6ff6afba54fbf3c864b24a92f7e`. Reproduce with `python3 -B -S scope.py`. Include every nonnegative $(n_+,n_-;\theta_1,\theta_2,\theta_3)$ with
$$
j=3(n_++n_-)+2(\theta_1+\theta_2+\theta_3)\le36,\qquad
0\le Y\le n_++n_-+\theta_1+\theta_2+\theta_3.
$$
The invariant polynomials are reflection even since an orientation reversing orthogonal map has the same adjoint action as its negative in $SO(11)$. Retain all native divided Taylor letters and derivatives, every finite identity and every zero block, including the vacuum. Use the original relative $Q_0$ with no constant ghost, the defining trace and [transposed Taylor decomposition](../su_windows_20261220/PROOF.md). In particular the full space precedes the calculation of descendants.

Test a reduction by the entire ideal of orthogonal relations inside the stable trace complex. Keep the connecting map and all its kernels. Determine the rational classical ranks, stable image, all proper products, descendants and intersections, and the contribution of known families with every symmetry multiplicity. Test the dimensions and decisive ranks independently. The [earlier power calculations](../power_rule_20261220/README.md), named mixed targets, public claim inventory and all prior windows count as existing information. The historical sixth-power witness supplies no completion credit. This is a classical frontier test in the relative complex.
