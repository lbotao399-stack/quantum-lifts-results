# A primitive SO(32) trace class at level 66

**The single registered trial found a new reflection-even primitive at
$(27,3,3;0,0)$, $Y=32$, in undeformed N=4 SYM. It survives every formal perturbative page under the hypotheses below.** Novelty is relative to the pinned public project inventory. This result concerns the trace covering and does not assert nonperturbative protection.

[Generic source and proof freeze](https://github.com/lbotao399-stack/quantum-lifts-results/commit/317bdec5e8ce1798203d49ba7a9aa8f36b13f310) · [Prospective task](https://github.com/lbotao399-stack/quantum-lifts-results/commit/ad72dee9d962a735f141b8f8237967e91f540848) · [Exact class](trial/artifacts/generation/class.json) · [Full marker coefficients](trial/artifacts/generation/operator.json) · [Independent review](trial/artifacts/review/result.json) · [Resource record](trial/TRIAL.json) · [Interaction record](INTERACTIONS.json)

## Certificate in the native trace convention

The random draw fixed all 595 ordered three-flavour charges of total degree 33 with zero dots and length 32. The [complete character calculation](trial/artifacts/generation/screen.json) contains 108 dominant weights and 27 nonzero auxiliary multiplicities. We sought a single new primitive. No complete census of all finite classes in the two parities is claimed.

Use the marker basis, trace exponential, ordered reversal operation $h$ and $G_{ij}$ of the [frozen proof](PROOF.md). Write the source by its finite coefficient formula

$$
O_0=h\left.
 G_{11}(\partial_U)^{12}\det(\partial_U)^3
 [t^{33}]\exp\left(\sum_{l=1}^{33}
 \frac{(-1)^{l-1} t^l}{2l}
 \operatorname{Tr}_{2\otimes N}
 \left(\sum_i U_i\otimes\phi^i\right)^l\right)
 \right|_{U=0}.
$$

The operation $h$ acts on the raw words before any finite-colour evaluation. This expression determines every native trace term. The 702 entries in the operator file are the derivative coefficients, not the number of expanded trace terms. The proof of the reversal identity checks all odd lengths through 33, including 3128 adjacent transpositions in the independent symbolic replay.

In dimension 32 the derivative is a degree-33 coefficient of a Pfaffian of degree 32, so $Q_0 O_0=0$. In stable traces the coefficient of

$$
\operatorname{Tr}(\phi^1\phi^2\phi^3)
\operatorname{Tr}((\phi^1)^2)^{13}
\operatorname{Tr}((\phi^2)^2)
\operatorname{Tr}((\phi^3)^2)
$$

in $Q_0 O_0$ is **8237496670576588800**. A second calculation evaluates the top Pfaffian by signed matchings in 33 colours. It gives

$$
-1680836627910202702254802206720000
=(-2)^{15}13!\,8237496670576588800.
$$

There are zero trace identities at length 32 after the ordinary trace symmetries. Thus this stable derivative cannot be changed by choosing a different lift. In particular the finite cycle cannot be exact. The multiplicity-one terminal identity space in this flavour type gives exactly one copy in the fortuitous quotient. This determines the quotient independently of the dimension of the stable image.

All 29 binary length splits have been included. Even products have zero stable derivative. The two odd factors would both have length 16, and their product has third row at most one. Our third row is three. The same full-space map kills translations and previously accepted families by [the primitive proof](PROOF.md) and [frozen inventory comparison](NOVELTY.md). The row spread is $27-3=24>6$. In particular the universal extremal ghost constructions at this length cannot supply this representation. We count one new seed only.

## Exhaustive lift test

| Order | Outgoing dotted-first weight | Length | Maximum traces after classical reduction | Induced rank on the source |
|---:|---|---:|---:|---:|
| 1 | (1,1,26,2,2) | 32 | 16 | 0 |
| 2 | (2,2,25,1,1) | 31 | 15 | 0 |
| 3 | (3,3,24,0,0) | 30 | 15 | 0 |

Every target is terminal. Reflection-even classical cohomology in all three embeds in the sixteen-plane Cartan. The middle row is already zero by odd length. Every induced image has zero Cartan restriction under the multiplicative-page and quantum master equation hypotheses spelled out in PROOF.md. This handles the entire correction freedom. Orders four and higher have negative flavour and every positive incoming order has negative dotted degrees. This proof decides formal survival without computing individual bare higher kernels or choosing a preferred quantum completion.

## Reproduction and accounting

From the repository root run

~~~sh
python3 -B algorithms/orthogonal_first_relation_20261212/verify_archive.py
~~~

The post-trial replay exited zero, authenticated all stages and regenerated the four deterministic scientific files byte for byte. An initial packaging script looked for the workspace field in the final receipt instead of deriving it from the artifact paths. Only that offline script was repaired. The registered runtime completed on its first draw without code changes, retries or blocked inputs. The original commands and process exits are in INTERACTIONS.json. Reproduction of a now disclosed task earns no further discovery credit.

The clock ran from 00:55:56.095996 to 00:55:59.784077 UTC on 12 December 2026. The monotonic interval was 3690642272 ns including publication. The charged processor upper bound was 18 seconds. The largest conservative aggregate RSS upper bound across stages was 31064064 bytes. The wrapper recorded 109405 workspace bytes before its final receipt rewrite. Four affinity cores, separate hard address-space limits, process isolation and controller accounting covered all three stages. The worker never downloaded answers and did not use a precomputed target matrix. Git does not retain empty directories. All regular files, including empty logs, are included.

The [previous interrupted SU(7) run](../pro_discovery_20261211/trials/2026-12-11-01/FAILURE.md) stays failed. This experiment uses a different algebra and a different native method. It earns no transfer-batch, multi-family, performance-panel or census claim.
