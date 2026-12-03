# Constructing the SO(11) third differential from the requested target

The task is the existing native target `SO(11), (6,6;0,0,0), d3`. The output is
one complete nonzero third-differential certificate. It is not a classification
of every classical source at the ancestor charge. All traces, divided jets,
graded signs and the perturbative parameter retain their public native
conventions.

## Candidate generation

The requested page and target give the ancestor weight `(3,3;3,3,3)` and the
first-jet derivative length `15`. The candidate generator orders polarized
Pfaffian path strata by the number of ordinary contracted colour edges. In
the first stratum every path is a single letter. The two dotted species each
require three odd auxiliary markers, saturating their three available slots.
The scalar-marker polynomial must have row degrees `(3,3,3)`.

`source_projector_native.py` enumerates all `10^3=1000` such monomials and
constructs both simple flavour-raising maps. The exact computation gives
rank `999` and a one-dimensional joint kernel. Splitting by auxiliary column
weight is an exact direct sum; every block, including the zero-kernel blocks,
is retained. The determinant cube and its 54 nonzero polynomial coefficients
are outputs of this calculation. The coefficient of
`(X00 X11 X22)^3` is fixed to `+1`, exactly the existing determinant convention.
No operator or quantum kernel is rescaled.

The first candidate has Pfaffian degree `15>11`, so its defining relation
vanishes after finite-colour specialization. The relation has odd total
length. The universal odd-trace reversal primitive therefore constructs
the leading source. The candidate search stops only after obtaining the
requested nonzero third-differential certificate. No leading source vector,
archived determinant coefficients, first image, rank, dual or correction is
an input.

The scalar relation is a flavour singlet, but a canonical-word homotopy
need not give a literally invariant representative. The concrete output
is the **whole-chain singlet projection** specified by
`singlet_chain_projection.py` and `SINGLET_CHAIN_PROJECTION.md`. The finite
operator factors are generated from every permitted flavour and dotted
partition; native letter actions and exact diagonal charges make this an
executable operator prescription. Its receipt includes all four chain
coefficient nodes and checks that it fixes `S^6`. The native differential
commutes with this projection, so the relation derivative and the full
chain coefficient are unchanged. This is an explicitly recorded change
of representatives; equality of the projected and unprojected leading
cohomology classes is not asserted. Covariance of the chosen word
homotopy is not assumed.

## First image and correction

The stable first target has native weight `(4,4;2,2,2)`. Quotienting every
adjacent graded classical commutator gives 257 ordered-even-trace coordinates.
The short construction generates all three simple raising matrices, finds
rank `247`, and reconstructs its candidate vector from ten independent
automatically selected coordinates. Those ten coordinates use 26 ordered
words and 5012 complete inverse-Fierz parents.

The chosen reversal homotopy is representative-dependent. Its covariance
alone is **not** used as the final completeness certificate. The separate
`full_first_native.py` check enumerates every ordered representative of all
257 coordinates and every inverse-Fierz parent, then constructs the whole
native first image directly. It reads no expected vector. The completed
`full-first-direct.json` has `complete: true`: all 1972 ordered target words,
181596 inverse parents, and 227 contiguous blocks are included. The direct
result equals the short reconstruction in all 257 coordinates at both SO11
and SO14; all SO14 coordinates are zero. `full-first-comparison-receipt.json`
also rebuilds every block sum and verifies coverage. This explicit check
removes the possible homotopy-covariance omission without asserting a new
covariance theorem.

`finite_correction_native.py` constructs all 56 eligible native path recipes,
their 257 commuting coordinates and their second pairings. An exact linear
solve selects rows `1,9,18` and coefficients `135,-90,-90` as **outputs**.
The selected rows are independently rebuilt in the ordered quotient, and
the full 257-coordinate equality is verified before finite specialization.
The 53-dimensional kernel of the 56-row presentation is retained explicitly;
every homogeneous recipe vector has zero second pairing.

The selected commuting rows begin with

\[
\begin{pmatrix}
9216&-3072&0\\
9216&-3072&384\\
0&768&-384
\end{pmatrix},
\qquad \det=-2717908992.
\]

Their second pairings are `288,192,-48`. Hence the solved finite correction
contributes exactly

\[
135(288)-90(192)-90(-48)=38880-17280+4320=25920.
\]

The corrections are the same explicit operator formulas as the native
construction, now with generated and solved coefficients:

\[
O_1=h(R-Q_1O_0),\qquad O_2=-h(Q_1O_1).
\]

The first formula has zero stable section in all 257 coordinates. Every
first-jet word entering the second formula has odd length 13, so its section
is identically zero, without a selected-support assumption.

## Every lower-page target ambiguity

The target representative is the original defining trace power `S^6`.
Its stable pure-gaugino quotient is one-dimensional: a sorted even trace
uses each odd letter at most once, leaving only the bilinear.

The first and second adjoints are regenerated from the target and the native
homotopy. Their supports contain 13 and 251 ordered words. Complete inverse
Fierz and classical predecessor enumeration verifies their identities on
39 and 1362 columns, respectively. No saved dual is loaded.

The full finite-relation multiplicities at the first two lower weights are
computed as `0,0`. At the second-adjoint weight the balanced-dotted,
flavour-singlet relation multiplicity is computed as `29`, before imposing
the dotted singlet. A commuting functional is solved and subtracted from
the second adjoint. The program generates candidate Pfaffian relations
from their complete permitted path shapes; 29 independent relations are
selected from 48 generated candidates. The resulting exact minor is

\[
5983560995463773616373296508630663618556816636006891520\ne0.
\]

All 29 corrected-adjoint residuals vanish. Character dimension plus this
nonzero minor proves that **every** finite relation in the required larger
space is killed. Thus every lower-page source and every homogeneous
correction capable of affecting the singlet target is included. The
53-dimensional convenient-recipe kernel alone would not establish this;
the separate 29-dimensional ordered-relation certificate is essential.

## Exact third coefficient and terminal identity

The raw third pairing is regenerated by all 17838 inverse parents of the
fresh second adjoint. It is `-17280`. The finite correction is the solved
`25920`, so

\[
d_3[O_0]=(-17280+25920)[S^6]=8640[S^6]\ne0.
\]

This is the native relative-holomorphic supercharge convention. The
physical-operator comparison and the native one-loop kernel remain the
explicitly attributed inputs of the existing public manuscript.

`terminal_native.py` generates all 345 cyclic pure-gaugino words, reduces
them to 127 orthogonal words, and verifies `Q0 h(w)=w-section(w)` on every
column. Its primitives use 233 words. Only the target has a nonzero section.
Every terminal primitive has zero flavour degree and is killed by `Q1`.
Consequently

\[
O_3=-h(Q_1O_2),\qquad
Q(O_0+\hbar O_1+\hbar^2O_2+\hbar^3O_3)=8640\hbar^3S^6.
\]

At every relevant order the native length and jet gradings force exactly
one second jet and otherwise first jets. A bare `Q_k`, `k>=2`, requires
`3k` flavour slots on `k+1` inputs, whereas these spaces provide at most
`k+2<3k`. This controls **all** homogeneous correction cochains of these
gradings, not just the particular displayed chain. It is the existing
all-loop fan-slot rule, not an extrapolation from tests of `Q1`.

## Inputs and receipts

The 33 vendored mathematical modules are byte-identical to public commit
`a90728a6ca04d74f5475adae4bf37c8d94f34ac0`; both Git blob identities and
SHA256 hashes appear in `NATIVE_SOURCE_MANIFEST.json`. The 39 imported
native-runtime Python files are separately authenticated in
`RUNTIME_SOURCE_MANIFEST.json`. Archived JSON/gzip answer data is not part
of either input set.

The native kernel, invariant-theory character algorithms, trace orientation,
and universal homotopy are inherited mathematical inputs. The new work
generates the source projector, selects the source, constructs the first
image and duals, solves the finite correction, generates the complete
relation certificate, and contracts the full third pairing. Comparisons
against older results occur only after generation and are not solver inputs.

The common CLI cold run, the completed supplemental direct first-image
check, and the explicit projected-chain prescription have separate receipts
and source hashes. Their distinct run versions and times must be reported;
these measurements are not a whole-run performance comparison. A candidate
reconstruction is not silently promoted to an omission theorem.
