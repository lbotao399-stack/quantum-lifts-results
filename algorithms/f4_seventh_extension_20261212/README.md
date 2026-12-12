# The incoming second differential on the seventh F₄ glueball

At $j=42$ the seventh glueball survives $d_2$ in the relative holomorphic jet complex. The proof extends **every** scalar Ward functional consistent with the necessary spectator equations. It uses a rank comparison on 239 variables. No choice of the 20,936 homogeneous first corrections affects the result.

The [complete source inventory](SOURCE.md) lists all ten source types and all four first-correction types. The calculation concerns undeformed four-dimensional $\mathcal N=4$ SYM with the native $F_4$ metric and divided jets. All statements are over characteristic zero. Orders three and four remain open. No physical energy or instanton decision follows.

## The dual question

Use the dotted-first charge order of the [source inventory](../f4_complete_source_20261124/README.md#exact-native-inventories-and-correction-freedom). The [target and first Ward solution](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/f4/j36_source/eight_albert_review/README.md) supply the identities
$$
 \lambda Q_0=0,\qquad \lambda(S^7)=-194893931232000,
 \qquad\lambda Q_1=\eta Q_0.
$$
The classical target is one dimensional. Its pure ghost class has zero outgoing maps by flavour support. The first identity system was replayed on 2704 ordered scalar pairs, 1378 symmetric pairs, 1117 differentiated-scalar tests and 18948 mixed-ghost components in the [earlier packet](../f4_complete_source_20261124/D04_STATUS.md). The [complete first-correction map](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/f4/j36_source/focused_powers/README.md#the-first-correction-for-the-seventh-power) surjects onto all 2959 terminal dimensions. Its determining 68-column minor has residues 909 and 962 at 1009 and 1013.

An incoming second source has charges $(5,5;2,2,2)$ and length 15. The complete spin and flavour singlet has dimensions $2558557,663400,79101$ at lengths 14,15,16. The selected Taylor type $(5,5,3,3)$ alone has dimensions $217297,62866,8553$. We solve the Ward identity simultaneously on **all** these singlet inputs. Invariant projection onto those singlets is exact. We may average the first Ward identity over gauge, dotted spin and flavour. Equivariance preserves the identity and the pairing with $S^7$. The resulting functionals vanish on all nonsinglet components. At the intermediate charges $(6,6;1,1,1)$, length 14, the solution for a classical cycle $X$ is
$$
 Q_0 X_1=-Q_1X,\qquad \dim\ker Q_0=23895-2959=20936.
$$
The bare $Q_2$ vanishes on the source. Its three inputs would require six flavour slots. The one second jet and two first jets have at most $2+1+1=4$. Thus for *any* correction,
$$
 \lambda(Q_2X+Q_1X_1)
 =\eta Q_0X_1=-\eta Q_1 X .
$$
Changing $X_1$ by a classical cycle changes the pairing by zero. Below we prove that $\eta Q_1$ factors through $Q_0$ on all sources. This establishes the required zero without needing a basis of individual correction chains.

## What needs to be extended

The unique second jet in a source is a matter fermion, a dotted derivative of a scalar, or a second ghost jet. Only a matter fermion and its complementary scalar have the three flavour slots required by $Q_1$. Call the dotted first ghosts $U,V$ and the three first scalars $\gamma^I$. The terminal colour tensors involve five $U$, five $V$ and six scalar slots. We identify colours and dual colours using the native metric.

Let $H$ denote the space of gauge-, spin- and flavour-invariant linear functionals on these terminal tensors that kill the three pure-ghost brackets $[U,U],[U,V],[V,V]$ with all spectators. Let $k$ be the restriction of a functional to all scalar-bracket images of matter inputs, and let $D$ be its restriction to all $[U,\gamma^I]$ and $[V,\gamma^I]$ images of differentiated-scalar inputs. These are linear maps on $H$. The [scalar Ward theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/f4/j36_source/focused_powers/seventh_ward.md) gives at least one $h\in H$ with
$$
 k(h)=(\eta Q_1)|_{\mathrm{matter}} .
$$
That result uses the full six-scalar kernel, including the zero-weight completion by the invariant minor. Its other input is the [closed bilinear and product argument](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/f4/j36_source/focused_powers/seventh_products.md). The first Ward equation kills ghost-bracket spectators, since their primitives can be chosen with zero $Q_1$. The remaining scalar kernel consists of boundaries and products with a closed bilinear. Their pairing vanishes. This establishes the factorization on the full scalar image before any additional test here.

Use $W$ for the part of $D$ in which an unmarked triple of spectator scalars contains a bracket. The precise triple test is specified below. We have
$$
 \ker D\subseteq\ker W,\qquad \ker k\subseteq\ker W,\qquad h\in\ker W .
$$
The first inclusion follows by restriction. The second follows because every tested split retains the spectator scalar bracket. For the third, replace that bracket by its matter-fermion primitive, retaining the marked dotted derivative. Call the two-mark input $A$. Its $Q_0$ is the sum of a differentiated-scalar term $T$ with the spectator bracket and a matter-fermion term $M$, including their relative Koszul sign. Hence $Q_0 T=-Q_0 M$. Moreover
$$
 \eta Q_1 M=\eta Q_1 Q_0 A
 =-\eta Q_0Q_1 A=-\lambda Q_1^2 A
 =\lambda(Q_0Q_2+Q_2Q_0)A=0.
$$
Here $Q_1T=0$ by flavour support. The last equality uses $\lambda Q_0=0$ and $Q_2 Q_0A=0$ by the one-second-jet count. Therefore $h(Q_0 T)=-\eta Q_1 M=0$. This argument applies before imposing any relations among the other spectator colours.

## The ranks that decide the question

The [tensor calculation](TENSORS.md) gives the following certificate, with the maps understood in the preceding dual convention.

| Test | Dimensions and ranks |
|---|---:|
| Spin singlets satisfying the pure-ghost conditions, all scalar colours | $\dim H=239$ |
| Scalar-bracket restriction | $\dim\ker k=87$ |
| Restricted differentiated-scalar matrix | $\operatorname{rank}W\ge149$ |
| All differentiated-scalar rows | $\operatorname{rank}D=234$ |
| Restriction of the five exact null vectors to the scalar-bracket image | $\operatorname{rank}(k|_{\ker D})\ge3$ |

The [earlier work](../f4_complete_source_20261124/D04_STATUS.md) had an upper bound of 3397 homogeneous directions and one marked constraint. Here the first two rows reduce the full homogeneous dimension to 87 before marking. The crucial comparison is
$$
 3\ \le\ \dim k(\ker D)\ \le\ \dim k(\ker W)
 =\dim\ker W-\dim\ker k
 \ \le\ (239-149)-87=3 .
$$
Every inequality is an equality. Thus $k(\ker D)=k(\ker W)$, $\dim\ker W=90$ and $\dim(\ker D\cap\ker k)=5-3=2$. In particular $k(h)$ is attained by some $\widehat h\in\ker D$. On matter inputs it has the prescribed value. On differentiated-scalar and second-ghost inputs both sides vanish. Consequently
$$
 \eta Q_1=\widehat h Q_0,\qquad
 \lambda(d_2[X])=-\widehat h Q_0 X=0 .
$$
No claim about a generic rank of $d_2$ outside this target is used.

## Exact computation and review

[Tensor conventions and proof](TENSORS.md) · [Reproduction and independent checks](REPLAY.md) · [Exact ranks and input digests](receipt.json)
