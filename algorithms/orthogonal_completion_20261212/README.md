# Independent review of the pending orthogonal certificates

This packet reviews the existing SO(32) discovery and the thirty registered
orthogonal primitive members at repository revision
`ee4585bc41bc4fd8e2e06567b2e6139b019ab47a`. It supplies no new discovery,
family count or additional score. The first discovery passes its archived
resource and exact-science checks. The ten-family construction also has a
certificate using the entire native torus-weight representatives, as
specified below, without the intervening flavour operation in the original
representative recipe.

## SO(32): exact operation, native equations and timing

Run from the repository root:

```sh
python -B algorithms/orthogonal_completion_20261212/check_first_relation.py
```

[The exact receipt](first-relation-review.json) records:

| Check | Result |
|---|---:|
| Literal native second-jet equations matched | 12 |
| Ordinary-partial operator coefficients independently reconstructed | 702 |
| Exact highest equations | 2 zero polynomials |
| Complete ordered flavour charges | 595 |
| Dominant flavour charges | 108 |
| Nonzero highest types of the first identity space | 27 |
| Proper binary length splits | 29 |
| Stable derivative coefficient | 8237496670576588800 |
| Native next-colour matching value | -1680836627910202702254802206720000 |
| Archive replay exit status | 0 |
| Recorded trial elapsed time | 3690642272 nanoseconds |
| Recorded charged processor upper bound | 18 seconds |
| Recorded maximum aggregate resident-memory upper bound | 31064064 bytes |

The new checker imports neither the producer nor its reviewer. It builds
the marker determinant and trace Gram entries directly with exact symbolic
polynomials, compares every operator coefficient, and sums the full
ordinary-partial factorial pairing. It additionally compares all twelve
copied letter equations to the original native `Q_letter` implementation.
The archived signed-matching value satisfies exactly

\[
(-2)^{15}13!\,8237496670576588800
=-1680836627910202702254802206720000.
\]

The existing archive verifier was run and exited zero. It authenticates
the source and artifact hashes, the three accepted stages and all four
regenerated scientific files. The generic source manifest was additionally
read at commit `317bdec5e8ce1798203d49ba7a9aa8f36b13f310`; it is the same
manifest used by the timed record. The task read at prospective commit
`ad72dee9d962a735f141b8f8237967e91f540848` is exactly the archived SO(32)
window. GitHub dates that disclosure commit at `2026-12-12T00:55:57Z`;
the generation stage starts at `2026-12-12T00:55:58.318642+00:00`.
The recorded discovery clock began before both events. The older failed
unitary attempt remains failed.

### Whole-space mathematical review

The separation argument uses the stable derivative of the complete native
cycle, not a chosen quotient coordinate in place of the cycle. At length
32 the reflection-even trace lift is unique: the orthogonal pairings are
independent through this length before the exact skew and identical-letter
symmetries are imposed. Every boundary has a stable boundary lift. A
nonzero stable derivative therefore excludes both a finite boundary and
the specialization of a stably closed class. The degree-33 Pfaffian
coefficient vanishes at 32 colours and has the nonzero exact stable
coordinate above. The native reversal equation constructs its entire
primitive before finite-colour evaluation.

The operator polynomial itself is already highest. No average or
idempotent on the source is needed to construct it. Reflection covariance
excludes a boundary from the opposite parity. Proper products of even
invariants lift stably at each of the 29 length splits. The only possible
odd-odd split is `(16,16)`, whose complete flavour domain has third row at
most one; the tested highest type has third row three. Covariance of the
stable derivative extends this exclusion to the entire closed product
span. Translations and all recorded prior families have the exclusions
proved in the frozen `PROOF.md` and `NOVELTY.md`; a source representative
change cannot change the stable derivative detector.

The complete outgoing grades are

\[
\begin{array}{c|c|c|c}
k & \text{dotted-first weight} &Y&\text{maximum trace factors}\\ \hline
1&(1,1,26,2,2)&32&16\\
2&(2,2,25,1,1)&31&15\\
3&(3,3,24,0,0)&30&15 .
\end{array}
\]

Every target is terminal and contains at most the sixteen available
Cartan planes' worth of trace factors. The distinct-plane leading monomials
prove injectivity for the entire terminal classical target, including all
finite-colour relations. In the odd total-length row the entire target
already vanishes by reversal. The pinned pagewise Cartan-image theorem
therefore kills each complete induced map, preserving every earlier
homogeneous correction. The fourth outgoing order has negative third
flavour. Every positive incoming order has negative dotted degree. Thus
the formal all-order decision is exhaustive under the stated quantum
master equation, multiplicative-page, reflection and quantum-graviton
hypotheses. This is the formal decision required by F-B06; it does not
establish an untwisted energy or an instanton statement.

## Thirty raw native representatives for the ten-family lower bound

Use precisely the ordered determinant sums `R_i`, eleven
`source_coefficients` and native reversal operation `h` of
`orthogonal_multiplicity_20261212`. For each member take the **entire**
torus-weight polynomial

\[
 h\left(\sum_{i=0}^{10}\texttt{source_coefficients}[i]\,R_i\right).
\]

No flavour operation is placed between this finite sum and `h`.
Every term retains the fixed weight `(N-71,41,41;0,0)` and length
`N+10`; all additional flavour components at that same torus weight
remain present. This is a different explicit representative formula from
the recipe which first retains a single flavour component. Equality of
the two raw cochains is not asserted or needed.

Each `R_i` is an actual determinant identity in the original finite-colour
trace space. Its length is `N+11`, which is odd at all three registered
dimensions. Hence `Q_0 h` is the literal identity on every term, and the
full displayed native polynomial is closed at finite colour. The
detector of `CONGRUENCE.md` is defined on the entire determinant ideal and
kills every derivative of a source identity. Changing a stable lift, or
adding a finite boundary, therefore changes none of its values.

The detector's flavour covariance supplies the needed exclusion without
modifying the representative. Its chosen weight is highest and its
functional vanishes on every lowering into that weight. A finite
dimensional polynomial flavour representation is a sum of irreducibles;
inside the irreducible with highest weight `(N-71,41,41)`, that same torus
weight has a one-dimensional highest line. All other irreducibles at
the torus weight enter through lowerings and are killed. This proves that
the detector on the full raw polynomial has exactly the value already
computed in the original packet. It is a statement about the complete
linear functional, not an operation discarding cochain components.

The same reasoning applies to the entire lower span. The exclusions of
even products, odd products, descendants and old families are invariant
under the complete flavour action, so their full-weight detector values
vanish. In particular the odd-product bound is on the whole cochain
domain, before imposing closure: at excess ten its third row is at most
`2*10+1=21`, whereas the tested row is 41. Every source identity and all
its commutator derivatives remain included by the descended path
functional.

Run the separate exact pairing audit:

```sh
python -B algorithms/orthogonal_completion_20261212/check_multiplicity_pairings.py
```

[Its receipt](multiplicity-pairing-review.json) compares every one of the
121 matrix entries and all 330 pairings of the thirty full raw sources.
The eleven archived detector polynomials are evaluated from the finite
Rodrigues coefficient formula. The degree-twenty polynomial identity is
checked by fully summing both sides. The audit applies no harmonic,
spectral, flavour or cochain idempotent. The original exact tensor
identities remain mathematical inputs to the meaning of the detectors.
At each registered dimension the ten counted columns pair to the ten
distinct unit columns, while the control pairing vanishes. Hence each
counted class remains independent after adjoining the other nine and
the complete old lower span.

Within a repeated flavour irreducible, the flavour group acts identically
on every multiplicity factor. A symmetry relating two of the full
weight-level vectors would therefore also relate their detected highest
components by one common scalar. Distinct unit detector columns exclude
that possibility. The same ten tensor types coexist at each fixed rank;
varying the rank changes only the stated number of linear paths and the
prescribed quadratic power. No rank subdivision or extra basis choice is
counted. The exact pair classification is

\[
30+135+270=435=\binom{30}{2}.
\]

### Complete syzygies and scope

The review of the path detector uses the completeness result of
`SYZYGIES.md`, not just the displayed nonsingular numeric matrix.
The team's primary-source check of
[Józefiak--Pragacz--Weyman, Theorem 3.19, printed page 139](https://www.numdam.org/item/AST_1981__87-88__109_0.pdf#page=32)
matches the stated first two modules. With the paper's rank parameter
`r=D-1`, its positive homological degree is
`t(2*t-1)+|J|`. At degree one the sole term is `t=1,J=empty`, of shape
`(2^D)` and polynomial degree `D`. At degree two it is
`t=1,J=(1)`, of shape `(3,2^(D-1),1)` and polynomial degree `D+1`.
Thus the static two-column relations and the linear cofactor relations,
multiplied by arbitrary spectator edges, account for all presentation
syzygies. Taking the multilinear endpoint component and imposing the
native skew/exchange symmetries is exact in characteristic zero.

`CONGRUENCE.md` annihilates those generators by constant and positive-mode
congruence covariance. Its endpoint signs, including backward paths, are
retained. It separately kills every native commutator derivative and
every positive-length trace spectator. Those are precisely the additional
conditions needed for the detector to descend to the full primitive
quotient; the determinantal resolution by itself would not be sufficient.

This review supports the already recorded ten-family lower bound and
supplies full native weight representatives without the intervening
flavour operation. All thirty higher lift decisions remain **unknown**.
The conditional exclusions leave orders `1,3,5,7,9`; no point for a
positive higher differential or an all-order lift decision follows.

## Acceptance assessment

F-B06 has a complete, prospectively frozen, resource-compliant discovery
and formal-survival certificate with an independently nonzero native
detector. F-C06 has the required three-member common domains, complete
joint primitive exclusions and independent simultaneous pairings. Their
existing awards are supported, subject to the same formal mathematical
hypotheses already stated in the original packets. This audit is not
additional scientific progress and must not be scored a second time.
The separate transfer batch is reviewed in [TRANSFER_REVIEW.md](TRANSFER_REVIEW.md).
All other gates are outside this review.
