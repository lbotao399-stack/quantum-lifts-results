# Exact screen corollary: finite cohomology outside the stable image

**The completed screen implies that at least one negative-conjugation,
odd-native-length classical cohomology class exists at `SU(7)` pure dotted
charge `(9,9)`, outside the stable image.** This is a nonconstructive
existence statement. It supplies no explicit representative, primitive
quotient or lift decision and earns zero score credit.

## Recorded exact input

The [completed screen](workspace/artifacts/discovery/complete-screen.json)
was written before interruption. Its size is `18563` bytes and its
SHA-256, preserved in [MANIFEST.json](MANIFEST.json), is

`9ef5ec8efe2a211fe0ae05e02142146025a57396992e4fd9eccbde45fd1782bb`.

The stored negative-conjugation Euler characteristics are:

| Dominant dotted charge | Finite `SU(7)` | Stable |
|---|---:|---:|
| `(9,9)` | `-1` | `0` |
| `(10,8)` | `0` | `0` |
| `(11,7)` | `0` | `0` |
| `(12,6)` | `0` | `0` |
| `(13,5)` | `0` | `0` |
| `(14,4)` | `0` | `0` |
| `(15,3)` | `0` | `0` |
| `(16,2)` | `0` | `0` |
| `(17,1)` | `0` | `0` |
| `(18,0)` | `0` | `0` |

These entries are read from the preserved artifact; they were not
recomputed for this note. The frozen producer checks agreement of two
independent colour-character algorithms: symmetric-group character
recursion and independent alternant/cycle formulas. This agreement was
checked within the original worker. It is not a substitute for an accepted
complete discovery-stage review.

## Euler–Poincare implication

At fixed pure dotted charge the relative native complex is finite:
every letter has positive total dotted degree. The classical differential
`Q_0` preserves the charge and conjugation parity and increases native
length by one. Euler–Poincare therefore identifies the alternating sum of
cochain dimensions with that of classical cohomology dimensions.

Every cohomology dimension in the following equation refers to `SU(7)`,
charge `(9,9)`, conjugation parity `-1`, and the indicated native length:

\[
\begin{aligned}
\sum_{\text{odd native lengths}}
\dim(\text{classical cohomology})
&=1+
\sum_{\text{even native lengths}}
\dim(\text{classical cohomology})\\
&\geq 1.
\end{aligned}
\]

The [uniform stable theorem](../../STABLE_PURE_DOTTED_PROOF.md) proves
vanishing of stable negative-conjugation cohomology at every pure dotted
charge and every native length. Stable-to-finite specialization commutes
with `Q_0` and conjugation and preserves charge and length. Its negative
cohomological image is consequently zero. The nonzero finite class forced
by the displayed equality therefore lies outside that stable image.

## Precise limits

The equation does not identify a native length or an explicit cycle. It
does not establish primitivity modulo products and descendants, a nonzero
Cartan image, quantum survival or the cohomology of the whole window.
The zero Euler characteristics at the other charges do not imply
cohomology vanishing there.

The full mathematical stage remains `reserved`, with `accepted: false`,
and the original envelope remains `resource_compliant: false`. This note
does not alter those [original receipts](workspace/TRIAL.json). It records
only the stated research-screen corollary; F-B06 remains unearned.
