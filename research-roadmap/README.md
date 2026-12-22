# Three questions about quantum lifts

[Current score](SCORECARD.md) · [First calculation](CURRENT_STAGE.md) · [Evidence rules](EVIDENCE.md) · [History](HISTORY.md)

**Rubric 2.0 starts at 0/100.** Add the weights of the completed tests, counting each once. Each question can earn points independently. A test earns its full weight when its evidence and prerequisites pass. Open, partial and withdrawn results earn zero. All nine results are required for 100.

| Research question | Points | Completion test |
|---|---:|---|
| [Quantum fortuity](#t1) | 40 | Explain the orders of protected product zeros by a theorem for an unbounded family. |
| [SO–Sp multiplication](#m1) | 30 | Decide whether the marked identification extends through the first mixed products at level 30. |
| [Unitary higher lift](#u1) | 30 | Exhibit a nonzero induced second differential in $SU(N)$. |
| **Total** | **100** | **40 + 30 + 30** |

The setting is the [ordered relative holomorphic complex](../algorithms/n4_d2_20261219/WARD.md) of undeformed four-dimensional $\mathcal N=4$ super Yang–Mills theory. Keep the native product, charge conventions, finite-colour identities, derivatives, adjacent spaces and homogeneous corrections. The level is $j=2(E+J_L)$ for energy $E$ and left spin component $J_L$. A formal result leaves the physical current, metric, instantons and continuation to inverse couplings as separate questions.

## Quantum fortuity · 40 points

Use the [protected product proposal](../algorithms/quantum_ring_strict_audit_20261204/QUANTUM_FORTUITY_PROPOSAL.md). Mark the polarized defining traces and their translated hooks as in the [two-cusp comparison](../algorithms/so9_sp4_marked_20261221/common/README.md). First remove states annihilated by a power of the loop parameter $\hbar$. On the remaining regular cohomology, allow division of vanishing products by powers of $\hbar$ whenever the result is regular. This gives the saturation of the product image. The quantum fortuitous dimension is the survivor dimension minus the rank of the product image over Laurent series. Count independent generators separately from their components and descendants.

### T1

**8 points. Derive a predictive criterion for division.** Starting from finite trace identities, the prescribed product and supercharge coefficients through the tested order, give a new necessary and sufficient test for a product relation to supply an independent direction at first or second order. It must handle a remainder already in the earlier image, all choices of boundary preimages and changes of regular frames. Prove the criterion gives the correct multiplicities of the first and second orders on full charge blocks in its stated domain. Justify survival of the detected directions in torsion-free cohomology, including the effect of later differentials. Reading the orders off an already computed final matrix earns zero.

### T2

**12 points after T1. Explain the two mechanisms and test a new block.** Derive the [simple symplectic zero](../algorithms/so7_sp3_window_20261221/SATURATION.md#the-four-simple-zero-rows) and a [double orthogonal zero](../algorithms/so9_sp4_marked_20261221/REMAINDERS.md) by that criterion. Then deduce the orders, multiplicities and quotient dimensions on both sides of a previously unresolved complete charge block with an allowed division. Check the deduction independently. Neither the known totals nor a replay of the two controls earns this row.

### T3

**20 points after T2. Prove the family theorem.** For $SO(2r+1)$ and $Sp(r)=USp(2r)$ at ranks $r\ge3$, specify a new family of paired charge blocks unbounded in rank and level. Give a uniform proof for every member, including exceptions, of the orders and multiplicities of the protected product zeros, the resulting Laurent ranks and the quantum fortuitous dimensions at both ends. Explain a systematic difference of regular orders and establish whether division restores equality in this family. A theorem predicting a residual defect must exhibit it exactly.

The family must extend beyond the [known single spin sector](../algorithms/so_sp_product_map_20261221/README.md) and its descendants. A table at finitely many ranks or an argument only after inverting the scalar discriminant cannot settle T3. This is a family theorem, with no claim about every sector of the theory.

## SO–Sp multiplication · 30 points

Take $SO(7)$ and $Sp(3)=USp(6)$. Through [level 29](../algorithms/so7_sp3_29_20261221/README.md) the lowest complement to the marked Laurent algebra has three components at level 26. The six quadratic scalar components start at level 4. Their first possible mixed products occur at $26+4=30$. The input has dimension $3\cdot6=18$, split into channels of dimensions eight and ten. The split specifies inputs. The ranks are to be determined.

### M1

**8 points. Compute the orthogonal multiplication map.** Give explicit compatible bases and exact coordinates for all 18 products in the complete level-30 survivor spaces of $SO(7)$. Identify their marked parts and quotient classes. Resolve the effects of changing the three lifts by marked elements, and verify the two channels independently. A complete tensor in symmetry-reduced coordinates with a proven reconstruction is sufficient.

### M2

**8 points. Compute the symplectic multiplication map.** Apply the same test to $Sp(3)$ with the same marked trace conventions. The [known containment in the saturated image](../algorithms/sp3_window_20261221/level30/RING.md#allowing-arbitrary-positive-factors) leaves the actual coordinates inside that image undetermined. Containment or equal ranks alone earns zero on either side. M1 and M2 may be completed in either order.

### M3

**14 points after M1 and M2. Decide the extension.** Verify the marked identification through level 30. Test whether a single charge-preserving graded algebra isomorphism over the Laurent field exists through that level fixing the marked expressions. Account for all choices left free by the lower levels, including complements and additions of marked terms. Each change to a lift must work for all six products at once. Check the allowed transformations simultaneously on both channels.

Either an explicit compatible map with inverse or an exact obstruction surviving every allowed change earns the decision. Give a completeness argument for the truncation. A failure for one basis or an agreement of dimensions leaves M3 open. This tests the specified marked identification at the two formal weak ends.

## Unitary higher lift · 30 points

Search first in $SU(4)$ and $SU(5)$. A new example in any $SU(N)$ with $N\ge3$ qualifies. Use the [second-page calculation](../algorithms/g2_d2_20261219/README.md) as a control. Here $Q_0$ is the classical supercharge and $Q_1,Q_2$ are the ordered corrections. The first and second induced differentials are $d_1,d_2$.

### U1

**6 points. Establish a new eligible source.** Give a nonzero classical class outside the span of protected products, represented by $O_0$, with a symmetry-allowed second-order target of nonzero classical dimension. Compute its complete incoming and outgoing first maps. Prove it survives the first page and solve for the first correction $O_1$ with the full homogeneous freedom,
$$
Q_0O_0=0,\qquad Q_0O_1=-Q_1O_0 .
$$

### U2

**8 points after U1. Resolve the induced obstruction.** Prove the target remains nonempty after quotienting first-page cycles by all incoming first images. Compute the exact induced rank on the complete declared symmetry channel of this source and target. Include both terms, verify closure and eliminate dependence on all admissible representatives and corrections. A rigorous zero on this nonempty channel qualifies here.

### U3

**16 points after U2. Certify a positive second differential.** On the same unitary example, exhibit
$$
d_1[O_0]=0,\qquad d_2[O_0]=[Q_2O_0+Q_1O_1]\ne0 .
$$
Supply an independently verified pairing or minor annihilating every allowed lower image and detecting the residual. Report the direct $Q_2$ term and the iterated contribution separately for the chosen representative. Distinguish a nonzero induced map from a claim that the direct term is indispensable. A bare kernel value, a product zero of order two and the $G_2$ example cannot earn U3.

If the first complete channel gives zero, U1 and U2 can earn 14 points once. Even with both other goals complete, this gives $40+30+14=84$ points. To claim U3 later, supply U1 and U2 for the positive example as well. Keep the earlier zero on record. Repeating a test at more levels never accumulates points.

## Starting evidence

The same [frozen evidence](https://github.com/lbotao399-stack/quantum-lifts-results/tree/2e0ac2cd5651e2ef7a943e1cf2fd8ed85d24c4ce) scores **95/100 under version 1.0** and **0/100 under version 2.0**. The question changed. No result was withdrawn. The [former 67 gates](unified/MILESTONES.md) and their original calculator remain frozen in `unified/`. References to a live score within that snapshot describe its own date.

* The [rank-four agreement at 79,579 positions](../algorithms/so9_sp4_marked_20261221/README.md) and the known all-rank example are controls for T1–T3.
* The [rank-three comparison](../algorithms/so7_sp3_29_20261221/README.md), existing level-30 counts including preliminary local results, and the $8+10$ decomposition are inputs to M1–M3.
* The [four-colour generators](../algorithms/su4_window_20261221/level31/README.md), [five-colour window](../algorithms/su5_window_20261222/README.md) and exceptional-group lift are inputs to U1–U3.

The old eleven-group census is outside this score. No points accrue for new software, runtime reductions, cluster spending, refreshing old results or changing the rubric. A cheaper algorithm is useful whenever it advances a test. See [how to register evidence](EVIDENCE.md).
