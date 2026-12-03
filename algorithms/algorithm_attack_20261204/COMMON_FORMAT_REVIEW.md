# Independent review of the common native certificate format

Review date: 2026-12-04. This review concerns
`algorithms/common_certificates_20261204` and the public frozen G2 inputs.
It does not award research points or replace the complete source reconstruction.

## Mathematical review

The G2 adapter's ordered basis has three blocks at each spin: the original
rationally projected source recipes, literal `Q0` images of projected recipes
at the next spin, and, only at spin 5, four rationally projected integer lifts
of known-product rows 0, 2, 3, 8. These definitions preserve the native `QLET`
and the defining seven-dimensional trace.

The source minor at a given spin evaluates the `Q0` images of the first block.
Consequently, applying `Q0` to a proposed relation kills the incoming block by
exact nilpotence and the product block by exact generator closure and flavour
equivariance. The nonzero source minor forces all outgoing-source coefficients
to vanish. The incoming minor, or the augmented incoming/product minor at
spin 5, then forces the remaining coefficients to vanish. The exact Weyl
character dimensions establish completeness of the resulting finite-colour
basis. This argument does not assume that a selected trace subspace already
spans all gauge invariants.

Direct inspection of the frozen `products_s5.pkl` confirms that its first
1066 selected rows are all source-6 rows in order and its remaining four rows
are precisely known-product rows 0, 2, 3, 8. Thus that determinant proves
independence of the particular product representatives used by the adapter.

The map rows are correctly placed: a source in the first block maps with
coefficient 1 to its identical literal image in the target's second block.
All other rows vanish. These unit entries arise from the definition of the
image basis; they do not rescale the native differential.

The four product coordinate functionals are therefore valid rational duals
on the **complete** basis. They annihilate every incoming boundary and have
the identity pairing with the four product representatives. They are not
rational reconstructions of modular dual coefficients. Their extension to
an arbitrary native polynomial is specified by solving the prescribed
rational evaluation frames, whose rational invertibility follows from their
nonzero prime-field reductions. Integer lifts of modular matrix entries are
not themselves the rational evaluation matrices.

The common verifier's checks of every map row, exact rational differential
ranks, quotient intertwining, consecutive-map nilpotence, all incoming dual
rows and exact pairings are consistent with these semantics. The SU3
surjective quotient identity frame justifies transferring checked ambient
nilpotence to the complete finite quotient. The SO11 frame transport is
correct for row-vector chains: map coordinates multiply the inverse target
frame on the right, while the ambient functional is multiplied by the full
target frame on the left. Its scope is the scalar relation-ideal complex,
not the whole post-return singlet complex.

## Concrete issues reported to the integrator

1. **Receipt field mismatch.** The G2 completion receipt uses
   `projector_elementary_denominator_bound`. The adapter initially requested
   the obsolete `projector_denominator_bound`. The word “elementary” is
   essential: 255 bounds each projector step denominator, not the denominator
   of every final rational coefficient.
2. **Native dictionary binding.** The initial `frame_id` digested basis
   records but omitted the dictionaries referenced by those records. The
   SU3 word dictionary and G2 product generators/product recipes must also
   be bound, directly or by stable digests, together with the pinned native
   source interpretation. Otherwise a dictionary edit could alter the
   physical basis while leaving its reported frame unchanged.
3. **Literal-image consistency.** The initial generic verifier checked block
   counts and recipe kinds but did not verify matching words across adjacent
   source/image blocks or the exact unit-row placement implied by those
   words. Binding these relationships and the four selected product rows
   rejects a rebound, internally inconsistent recipe presentation. The
   currently generated adapter data already obey these relationships.

The review initially inspected these files:

| File | SHA-256 |
|---|---|
| `format.py` | `6b562c398345fb9ef4ee49fd5d98931a82e96101a0fb3a656853baf0a18c9521` |
| `schema.json` | `59d551249785b51f046ddc0c2ff8056cff7a621abd317bc94559939a0f24fddd` |
| `adapters.py` | `95f7dad111db766d5f03259ba89a0992091d514af7136160541a9c36c6b21b95` |
| `verify.py` | `af8dfa9c9d9c16adecb7cd89b876a0c7ed020fc9cf4ba15fdba6e5e5dead402b` |
| `README.md` | `2a2afb3835728679645bfe58969a9a99d999ba4fd23208326a4e76e54718ab68` |

## Reinspection of corrections

The integrator corrected all three findings. The adapter now reads the
elementary denominator bound. Each frame binds the native-input fingerprint
and every optional word/product dictionary. The literal-image proof checker
now enforces the matching adjacent source recipe, its exact unit-image map
placement and the selected incoming/product rows. The added dictionary and
source-fingerprint corruption checks exercise the previously missing binding.
Independent source inspection found these corrections consistent with the
mathematical definitions above.

| Corrected file | SHA-256 reviewed |
|---|---|
| `format.py` | `9e13a522a2b4de881bbef3eb261f38c7cb7fe344d794758ee7a14d935d8014e5` |
| `adapters.py` | `23e9cf3a2c284c07bfa13cda4da3801ec5de363ab0c74fca1143a11d766e8b49` |
| `verify.py` | `60bc6add898390667a8a3caab95a64d6a6fc34586dbf3c861e5f2e7345bda0e4` |

The native G2 frame construction was also inspected directly. It solves the
three-form stabilizer equations over the rationals, clears denominators to
obtain fourteen integral skew matrices, and checks fourteen exact three-form
identities and ninety-one exact bracket-closure identities. Consequently the
saved prime-field frames have the prescribed characteristic-zero lifts inside
the same Lie algebra. All 6688 source recipes have the asserted native spin
and charges. The additional spin-10 character was freshly computed as zero;
the native letter-grade bound excludes higher spins.

## Final completion observations

The complete native reconstruction and the common verifier subsequently both
passed. The native receipt certifies all 9,653,904 primary source entries,
4,264 supplementary entries, 246,078 known-product coordinates and
4,771,521 augmented-minor entries, with thirteen nonzero determinants.
The common verifier checks all 13,380 basis vectors, 13,295 map rows,
14,425,425 minor entries, 12,879 exact nilpotence rows, 5,564 full dual
pairings and four cycles.

| Observed artifact | SHA-256 |
|---|---|
| [Native completion receipt](receipts/complete-certificate.json) | `3818be0fde8eac3727a17eff4382b598c49d8d63597dccf0713f4d8f66360404` |
| [Common verification receipt](../common_certificates_20261204/receipts/g2-verification.json) | `154a1a6bdd48c982586bdce90bd56c2c131a3107b0f179f11f2bb1df743fc6af` |
| Generated complete common certificate | `0fca5527de3856195a2fe1eab5bd701225a5b23e7ef23b498d283abc89d4c6c2` |

The native completion process exited successfully. Its source-reconstruction
receipt retains every actual generation version and every disjoint interval;
the assembler's top-level code hash does not replace those nested generator
hashes. The public and local source manifests differ only in JSON formatting,
with all sixty path/hash pairs identical; both byte hashes are published in
the input inventory. No unresolved mathematical or frame-binding issue was
found in this review. This is acceptance of the stated classical complete
complex, with no new fortuitous class or higher quantum differential claimed.
