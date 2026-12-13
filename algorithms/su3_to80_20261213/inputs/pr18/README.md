# Immutable producer bytes for provenance checks

These two public files are copied without modification from `lbotao399-stack/quantum-lifts-results`, commit `1a38a0eeb38870d38415a79ce0645cbd1330f1de`.

| Local file | Original repository path | SHA-256 |
|---|---|---|
| `complete_ghost_su3.py` | `algorithms/level29_terminal_f4_dual_domain_20261212/complete_ghost_su3.py` | `4aee9c62e2ec70f740bb6ef9b634ceffd53e656b39e954dcd275c0e01bf3914e` |
| `next_su3.py` | `algorithms/level29_terminal_f4_dual_domain_20261212/next_su3.py` | `abeb3b7633c638ece2e1f6a5a4ade543ce6d6635654e7c1b023abdbe23df0697` |

The independent JavaScript replay reads these files only to verify their hashes. It imports neither file and uses none of their arithmetic, colour basis, signs, matrix constructors or elimination routines. The copies permit complete independent reproduction from reviewed main without requiring the draft PR18 tree. The earlier first-run receipt is preserved as `../../full_ghost_independent_first_run.json`.
