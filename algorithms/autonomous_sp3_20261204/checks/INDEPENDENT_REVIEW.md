# Independent review of the autonomous Sp3 construction

Reviewer: the separate `algorithm_attack` agent, 2026-12-04.
The reviewer read `run.py`, `native.py`, `independent.py`, the pinned native
`mixed_incoming.singlets`, and the newly generated mathematical result.
No material correctness issue was found.

## Decisive checks

1. The formal highest-weight rows are exact integer nullspaces. The literal
   nilpotence identities and the newly computed lower ranks give
   `1672 + 1198 = 2870`, hence zero stable cohomology.
2. The integer finite frames saturate independently computed invariant
   characters. Every matrix entry has absolute value at most two; each
   selected exterior coefficient has at most `degree!` assignments. Therefore
   `degree! * (4*rank)^length` bounds a trace-product evaluation. The reported
   CRT products exceed twice the fully cleared coefficient bounds, so the
   zero residues prove exact identities in the declared finite-colour
   cochain spaces.
3. The 181 reconstructed middle-space relations have an identity block on
   their free coordinates. Their independence and
   `2870 - 2689 = 181` prove completeness.
4. Their exact differential-image rank is 116. The autonomously selected
   cycle is independently certified closed. The rational detector annihilates
   every relation image and has pairing one, proving a nonzero finite
   cohomology class.
5. `1607 + 1081 + 1 = 2689` supplies the matching rational upper bounds for
   both finite differential ranks and proves that the full finite cohomology
   dimension is one. No finite-field rank is used as an unsupported upper
   bound.
6. The separate verifier checks all 6,949 native differential and nilpotence
   rows and every one of the 1,281 target coordinates using literal integer
   exterior matrices. These are independent implementations of the decisive
   operations.

The native `Q0` normalization is preserved. Choosing the detector's pairing
one does not rescale the native differential. The scope is the single
registered classical full-jet block; this is not a quantum lift or a new
primitive family.

## Reviewed source hashes

| File | SHA256 |
|---|---|
| `run.py` | `2ccc06e349a5a9978bb90ff7e99ed0c24f138d7098c0fcef5991f2f874d74b10` |
| `native.py` | `05d69daf7d3df29dbe992699ae9ae0788e1044d1d1e68dc988bb0de66f6246fa` |
| `independent.py` | `67f284a61786a1f356912c39651699cb8584e1c92513d11a5446deb382c4fa06` |
| `bootstrap.py` | `dbbd507a9ec9938f7cad0955a52ef2b9f4af740cce678f57b96b2cd487237649` |

The initial mathematical artifacts have SHA256
`56718ac94e8abae7b50a7b1a32e63a778c66d1ea75caaa0f87376e60ff0c6476`
for `certificate.json.gz` and
`74afc09476cac41c468110a49559a0111e64fcfdf9bfc1ab5e5576a0763c1960`
for `spaces.json.gz`. The common panel entry supplies the separate complete
cold-execution receipt; this review does not assert a performance gain.
