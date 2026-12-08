# Versioned F4 publication integrity

The original `algorithms/f4_complete_source_20261124/publication.py` and
`publication_manifest.json` remain byte-for-byte unchanged. The original
allowlist describes the historical packet at
`52a3cf5abfe0decd9d88fd12784b05582e18f82a`; it is not the inventory of later
reviewed work. The new checker preserves that distinction and makes no
scientific gate award.

`check_f4_publication_versioned.py` performs these complete checks:

1. Authenticate the original manifest against its fixed 38,692-byte SHA-256
   pin, its 62 payload records against the historical Git blobs, and its
   inventory against both the historical Git tree and the unchanged
   `publication.py` allowlist. The old Python script is parsed, never executed.
2. Derive the original public input union from the authenticated
   `survival_input_manifest.json` and `proof_dependencies.json`; require
   exact agreement with all 100 original manifest pins, totaling 2,724,659
   bytes; authenticate every input blob at its original immutable commit.
   Also authenticate the separate 1,406-byte `seventh_minimal_input` pin.
3. Require exactly the 24 explicitly named additions and four explicitly
   named revisions listed in the checker. Every revision retains the original
   byte count and hash, and supplies the final reviewed byte count and hash.
   `D04_STATUS.md` must pin the final merged document, including its addendum
   linking the independently reviewed ranks; the checker does not infer the
   mathematical content of that addendum.
4. Derive and compare the complete current 87-file inventory: 62 historical
   payloads, the unchanged original manifest, and 24 additions, with exactly
   four payloads revised. Require every current file to match its explicit
   pin. Reject missing, modified, unknown, or nonregular files and symlinked
   directories. Only path components named `__pycache__` are ignored, as in
   the original publication check. A `.pyc` outside that directory is checked.

No original file other than the four stated revisions can change. In
particular, neither original input manifest nor the original publication
script can be silently refreshed. The checker has no manifest-writing mode,
wildcard acceptance, or Git-ref/index/worktree mutation.

## Reviewed supplement format

Store the final reviewed supplement beside the checker as
`f4-publication-supplement.json`. It has exactly these top-level fields:

| Field | Required content |
| --- | --- |
| `schema` | `f4-publication-supplement-v1` |
| `baseline_commit` | `52a3cf5abfe0decd9d88fd12784b05582e18f82a` |
| `packet_directory` | `algorithms/f4_complete_source_20261124` |
| `original_manifest` | `{"path":"publication_manifest.json","bytes":38692,"sha256":"befd9f71110af0fefe67dc665e6660ef7e50d85b0a82b2c401632b86ffd24d60"}` |
| `scope` | `mechanical-publication-integrity-only` |
| `additions` | All 24 records, each with exactly `path`, `bytes`, `sha256` |
| `revisions` | All four records, each with exactly `path`, `before`, `after`; `before` and `after` each contain exactly `bytes` and `sha256` |
| `current_files` | All 87 current records, each with exactly `path`, `bytes`, `sha256` |

Paths are relative to the packet directory. Sort each list by `path`.
Duplicate paths, duplicate JSON keys, noncanonical paths, omitted inherited
pins, and unauthorized revision paths fail. The explicit path sets are
constants `ADDED_PATHS` and `REVISED_PATHS` in the checker. The supplement is
a reviewed repository artifact, not an automatically refreshed cache.

Run from a checkout containing the final supplement:

```sh
python3 -B research-roadmap/verification/check_f4_publication_versioned.py
```

For an explicitly located checkout and manifest:

```sh
python3 -B research-roadmap/verification/check_f4_publication_versioned.py --repository /path/to/quantum-lifts-results --manifest /path/to/f4-publication-supplement.json
```

The bounded verification runner should replace only its
`f4-publication-manifest` command with this checker. Its public-input download
and full rational mathematical checks remain separate and unchanged.

## Fixed history in a shallow checkout

The checker reads immutable Git objects and never substitutes current input
bytes for missing historical blobs. If a shallow checkout lacks the pinned
commits, fetch precisely the following commits before running the checker:

```sh
git fetch --no-tags --no-write-fetch-head --depth=1 origin 52a3cf5abfe0decd9d88fd12784b05582e18f82a 2f268a0fb47a7b17119cda86a95f2fac574648cf 3b30b8ff242977debd90581c12f4a767d7875c6c c778cd7c3ceb72ad8082d791b2aee5f0df082164 d7f5f88bc17ba457654cc00d00fc412c778e4064
```

This is a read-only remote operation: it adds immutable objects locally but
does not update a branch, the index, the working tree, or `FETCH_HEAD`.
In a partial clone, Git may retrieve promised blobs while reading the exact
requested objects. These objects still undergo all fixed byte-count and
SHA-256 checks. The checker issues no fetch command and never changes a pin.
Git replacement objects are disabled for historical reads.

This change repairs versioned publication bookkeeping. It neither certifies
new mathematics nor changes the original proof requirements, numerical
controls, score weights, or scientific gate decisions.
