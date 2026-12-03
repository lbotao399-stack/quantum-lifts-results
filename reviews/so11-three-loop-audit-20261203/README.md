# Audit of the N=4 orthogonal three-loop lifts

**Date:** 2026-12-03. **Repository snapshot:**
[`8f546baf1b60121e15b0806ef87f02aeee190068`](https://github.com/lbotao399-stack/quantum-lifts-results/tree/8f546baf1b60121e15b0806ef87f02aeee190068).

## Verdict

The SO(11), level-36 third differential passes a complete fresh calculation
and independent checks of the kernel, terminal complex and finite quotient:

\[
S=\operatorname{Tr}_{11}(\bar\lambda_{\dot+}\bar\lambda_{\dot-}),
\qquad d_3[O_0]=8640[S^6]\ne0.
\]

All symbols and numerical conventions are those of the archived source.
The statement is in the declared relative holomorphic jet complex. The
companion manuscript expressly assumes the comparison with the renormalized
untwisted physical operator complex; this audit does not separately prove
that comparison or compute an anomalous dimension.

| Case | Fresh result | Scope reached in this audit |
|---|---:|---|
| SO(11), level 36, Pfaffian source | 8640 | Complete forward source action, full earlier-page quotient, all correction freedom, independent terminal and colour calculations |
| SO(11), level 36, Dot Gram source | 3072000 | Original full Gram replay regenerated; original source and loop convention retained |
| SO(13), level 42, Dot promoted Gram source | -921600 | Full source replay, finite-tail source regeneration, independent Pfaffian comparison, complete earlier-page quotient and exact dual-convention bridge |
| SO(12), level 42, reflection-even Dot source | -33177600 | Complete source and tail replay passed; the historical 304-seed earlier-page bank was not freshly rebuilt |

The two SO(11) rows are different source prescriptions into the same target.
They do not count as two independent target families. Dot's seventh-power
numbers use its ordered target `Tr(lambda_minus lambda_plus)^7`; see the
ordering clarification below.

Two defects were found and localized: a manuscript space-label error and a
JSON round-trip bug in an unused auxiliary relation row. Neither changes
the verified SO(11) third differential. Tested, narrowly scoped patches are
provided in [patches](patches/README.md).

## 1. The complete SO(11) correction problem

The original cochains occupy:

| Cochain | Flavour degrees | Dotted degrees | Letter count |
|---|---|---|---:|
| O0 | (3,3,3) | (3,3) | 14 |
| O1 | (2,2,2) | (4,4) | 13 |
| O2 | (1,1,1) | (5,5) | 12 |
| O3 | (0,0,0) | (6,6) | 11 |
| S^6 | (0,0,0) | (6,6) | 12 |

Every relative letter has positive total jet degree. In each correction
sector the total degree exceeds the letter count by one, so every monomial
has exactly one second jet and otherwise first jets. An order-r bare
kernel consumes 3r flavour slots from r+1 inputs. Those inputs have at most
r+2 slots here, and

\[
r+2<3r\qquad(r\ge2).
\]

Thus every bare Qr with r at least two vanishes on the **entire correction
spaces**, including all homogeneous changes. The calculation is a third
spectral-sequence obstruction built from repeated Q1 and classical
primitives. It includes no omitted bare Q2 or Q3 contribution.

The leading stable derivative is the prescribed degree-15 polarized
Pfaffian coefficient. A 22-by-22 skew matrix Pfaffian has degree eleven,
so this coefficient is a literal finite-colour relation. The graded
odd-trace reversal primitive gives O0. The subsequent equations are

\[
Q_0O_0=0,\qquad
Q_0O_1=-Q_1O_0,\qquad
Q_0O_2=-Q_1O_1.
\]

The first correction uses exactly the original finite relation
`135*row[1] - 90*row[9] - 90*row[18]`. Each row is an actual Pfaffian relation
of degree above eleven. All 257 commuting coordinates of this combination
and Q1 O0 agree. The next output has odd trace length, so its stable
classical primitive exists by the explicit graded reversal construction.

## 2. Fresh source action and the finite correction

[replay_full_source.py](replay_full_source.py) reconstructs every ordered
leading word capable of contributing to the complete first residue or the
third pairing. It uses the unchanged production kernel and evaluates the
Pfaffian coefficient anew. Historical forward results enter only
post-computation assertions. The archived dual and witness data are
inputs whose identities and finite descent are freshly checked separately.

The full run processed 109525 leading words in 1565 disjoint ranges:
85417 rows contribute to at least one required functional, and 71843 of
those have nonzero Pfaffian coefficients. Every one of the 257 first-residue
coordinates agrees with the archived vector. The source contribution to
the third pairing is exactly -17280.

The first three commuting coordinates and the second pairings of the
selected finite relations are

\[
\begin{pmatrix}
9216&-3072&0&288\\
9216&-3072&384&192\\
0&768&-384&-48
\end{pmatrix}.
\]

The first three columns have determinant -2717908992. The correction is

\[
135(288)-90(192)-90(-48)
=38880-17280+4320
=25920,
\]

and the full result is

\[
-17280+25920=8640.
\]

The durable [forward receipt](receipts/forward/result.json) contains the
complete output vectors. The input-support list and every exact chunk
contribution are also supplied. The run took 1220.307 seconds with four
workers. No modular reconstruction or floating-point arithmetic enters
this rational result.

An additional transposed replay was started and stopped after the complete
forward proof and independent gates had finished. It is **not counted as
a fresh verification of 18035 parents**. The attempted run is recorded in
[transposed_action_attempt.json](receipts/transposed_action_attempt.json).

## 3. The full finite quotient and arbitrary correction freedom

The unmodified lower-page verifier freshly rebuilt all 29-by-100 recorded
ordered-trace probe entries and each full corrected-dual pairing on its
255-entry support. The actual Pfaffian relations have independent minor

\[
5983560995463773616373296508630663618556816636006891520\ne0.
\]

An independent character implementation uses actual Young-diagram cells
and connected rim strips, rather than the source's bead algorithm. It
obtains relation dimensions 0, 0 and 29 in the three respective dual image
spaces. The upper bound and the exact minor together prove completeness.
This is a coefficient-oracle certificate of literal finite relations;
it does not require densely expanding every raw trace monomial.

The first and corrected second adjoint identities were checked on every
column in their inverse support: 39 and 1362 columns. Outside those supports
both sides vanish identically by the allowed tree splitting and one-loop
Fierz reconnection. Using the source's names for the dual rows,

\[
\lambda Q_1=\mathrm{first}\,Q_0,
\qquad
-\mathrm{first}\,Q_1=\mathrm{second}\,Q_0.
\]

The corrected second row annihilates all 29 finite relations and therefore
descends to the actual finite-colour quotient. For any two allowed choices
of corrections,

\[
Q_0\delta O_1=0,\qquad Q_0\delta O_2=-Q_1\delta O_1,
\]

\[
\lambda Q_1\delta O_2
=\mathrm{first}\,Q_0\delta O_2
=-\mathrm{first}\,Q_1\delta O_1
=\mathrm{second}\,Q_0\delta O_1=0.
\]

This proves that the nonzero coefficient survives all lower-order
homogeneous freedoms. The same identities annihilate every earlier d1 and
d2 image into the target, and lambda(S^6)=1.

## 4. Independent kernel and terminal calculations

The independently written [terminal checker](independent/independent_terminal.py)
imports no upstream enumeration, canonicalizer, differential or homotopy.
It enumerates 345 cyclic multitraces, reduces them to 127 orthogonal words,
and exhausts all 937 one-second-jet predecessor words. The complete rational
classical matrix has 983 nonzero entries and rank 126. Its only quotient
coordinate is S^6. It also constructs an independent homotopy and checks all
127 supplied upstream homotopy columns, whose union has 233 primitive words.

The independent [matrix checker](independent/independent_q1_matrices.py)
uses all 55 explicit antisymmetric 11-by-11 generators. It checks all
14641 entries of the colour completeness tensor and all 55 adjoint Casimir
basis equations. With the source's inverse trace metric and exterior signs,

\[
Q_1\operatorname{Tr}_{11}(aA)
=-4(11-2)\operatorname{Tr}_{11}(-+)
=-36\operatorname{Tr}_{11}(-+).
\]

The remaining 159 complete trace-polynomial controls were each evaluated
in two exact exterior-matrix assignments; all 318 comparisons pass. Those
evaluation controls are not presented as exhaustive polynomial proofs.
The colour tensor and Casimir checks are exhaustive.

The terminal homotopy gives the literal final correction and identity

\[
Q_0O_3=8640S^6-Q_1O_2,\qquad Q_{r\ge1}O_3=0,
\]

\[
Q(O_0+\hbar O_1+\hbar^2O_2+\hbar^3O_3)
=8640\hbar^3S^6.
\]

Combined with target survival through the earlier pages, this also proves
that the leading source is nonzero on the third page.

## 5. The other original source prescriptions

The Dot SO(11) archive was authenticated and its complete original `full`
replay was run, including fresh C++ Gram enumeration. All three raw banks
and projected data are byte-identical to the authenticated archive, and
the coefficient is 3072000. Its source differs from the Pfaffian source.
On the relevant active pairs the existing conventions obey
`Q1_Dot = -Q1_Codex/2`, hence `hbar_Dot = -2*hbar_Codex`. Consequently the
previously stated aligned cancellation is retained:

```
(-2)^3 * 3072000 = -24576000;
9*(-24576000) + 25600*8640 = 0.
```

For SO(13), both source primitives and the full 122-coordinate first fit
were regenerated. The finite tail source was rebuilt from all nine
endpoint templates and all 21 determinant-squared singlet terms. A
separate genuine degree-14 Pfaffian in thirteen colours verifies, on all
257 commuting coordinates,

```
Gamma(Dot tail) = -64*Gamma(Pfaffian);
Gamma(Q1 source) = -153600*Gamma(Pfaffian).
```

The full earlier-page certificate was rebuilt as well: three independent
finite relations, minor 9289728, complete adjoint identities, and
independently recomputed character dimensions 0,0,3. The complete
432-word convention bridge, including 181 zero scores, transports that
finite dual to the actual Dot scoring functional. The source coefficient is

```
(5/2)*1843200 - 5529600 = -921600.
```

This number uses the ordered target `Tr(lambda_minus lambda_plus)^7`.
Keeping that same source and Q1, it equals **+921600** times
`Tr(lambda_plus lambda_minus)^7`. This ordering sign matters at odd power;
the sixth-power SO(11) target is unaffected by it. The manuscript only
asserts a nonzero coefficient for this source, so this is a convention
clarification. Detailed receipts and proofs are in [series/so13](series/so13/theoretical_audit.md).

For SO(12), all thirteen source partitions and twenty-six tail partitions
were regenerated, both classical primitives passed, and all 121 first-fit
coordinates vanish after the original combination. In particular all
lower-factor terms and all 32 factor-eight cancellations are retained:

```
Gamma(Q1 source) = 374400*Gamma(Tail14) - 187200*Gamma(Tail146);
-5072270477230080000 / 152882380800 = -33177600.
```

The original 304-seed earlier-page evidence was checked as archived data,
not freshly regenerated. This remains the explicit limitation of the
[SO(12) audit](series/so12/README.md).

## 6. Reproduction and source pins

Python 3.12, NumPy, SciPy and python-flint are used for the full calculation.
The independent character and terminal checks use only Python's standard
library. The native Gram replays additionally require Node.js and a C++17
compiler. The process-pool calculation uses POSIX `fork`; run it on Linux
or macOS. The tested dependency versions are in [requirements.txt](requirements.txt).

The packet bundles 347 unchanged public input files with exact Git-blob
and SHA256 hashes; no network access is needed after installing its
dependencies. The two source pins are:

- [`9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`](https://github.com/lbotao399-stack/quantum-lifts-results/tree/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9/algorithms/dual_singlets_20261118): Pfaffian calculation and certificates.
- [`082be7070d207e2cdecfd0a91b03d5e014fd303d`](https://github.com/lbotao399-stack/quantum-lifts-results/tree/082be7070d207e2cdecfd0a91b03d5e014fd303d/algorithms/su3_independent_prime_20261118/runtime): unchanged trace runtime.

The three native archives are pinned to
[`e1d184d388c588c0a5a825a19ecbca4e24427242`](https://github.com/lbotao399-stack/quantum-lifts-results/tree/e1d184d388c588c0a5a825a19ecbca4e24427242/reviews/dot-orthogonal-d3).

From this directory, choose a new or empty work directory:

```bash
# Check the delivered files against their recorded hashes:
sha256sum -c MANIFEST.sha256

# Fresh finite quotient and independent arithmetic checks:
python3 reproduce.py --work /tmp/so11-audit-check --workers 4

# Also regenerate the complete SO11 source and all three native sources:
python3 reproduce.py --work /tmp/so11-audit-full --workers 4 --full --series
```

`--transposed` additionally requests the slower inverse-source calculation;
that optional run is not needed for the completed forward certificate and
is not claimed as freshly completed here. Every run checks source hashes
again at the end. Existing work directories with old files are rejected.

The original frozen source archive is unchanged, including the auxiliary
JSON bug, so the published calculation is replayed faithfully. The separate
round-trip checker verifies the supplied one-line correction against the
complete affected row. The [portable run receipt](receipts/portable/REPRODUCTION_RECEIPT.json)
records all eleven checks of the fresh default replay, completed in 108.807
seconds. The separately tested SO(13) saturation helper regenerates all nine
full coefficient templates and the 21-term singlet, and checks all 32
symmetry residuals. It is included in `--series`. Gzip bytes may vary across
Python/zlib versions; the helper requires exact decompressed payloads and
records byte equality separately. All output gzip bytes matched in this audit.
[SUMMARY.json](SUMMARY.json)
records the exact scope of the finished audit.
