# Evidence for the three research goals

[Tests](README.md) · [Scorecard](SCORECARD.md) · [Weights and prerequisites](milestones.json) · [Evidence register](evidence.json) · [Frozen baseline](baseline-2026-12-22.json)

## Accepting a result

1. Identify the exact new claim, hypotheses, domain and criterion before using a calculation for credit. Preserve failed tests. When claiming a prediction, pin it before evaluating the target.
2. Publish the proof and a replayable certificate in the repository. State the input and code revisions, exact command, output digests and exit status. For an analytic proof the receipt can check the proof package and any finite identities. A file hash cannot certify the mathematical argument.
3. Require an independent check of the decisive step. Examples include an independent construction of a map, a dual witness with the full lower image removed, or a proof review verifying the exceptions and hypotheses. A modular zero alone cannot establish a rational upper bound.
4. Pin these artifacts at a commit before marking the row `met`. The proof must identify what is new beyond the [starting evidence](README.md#starting-evidence). An artifact may support several tests only if it establishes each distinct conclusion.
5. Update [evidence.json](evidence.json) and [the history](HISTORY.md). Regenerate the scorecard and run the controls from the repository root.

~~~sh
python3 -B research-roadmap/score.py --write
python3 -B research-roadmap/score.py --self-test
~~~

## Register format

Set `assessment_date` using the Asia/Shanghai calendar. Keep one record per test. The base fields for an accepted record are

| Field | Required value |
|---|---|
| `status` | `met`. The other permitted states `open`, `partial` and `revoked` earn zero. |
| `outcome` | One of the outcomes for that row in `milestones.json`. |
| `finding` | The new result in words, including its scope. |
| `commit` | Full 40-character identifier of the public evidence commit. |
| `command` and `exit_code` | Exact replay command and integer zero. |
| `artifacts` | Three distinct entries `proof`, `receipt` and `review`. Each contains a repository-relative `path` and the lowercase `sha256` of that file. Keep the files immutable. |
| `N` and `channel` | Required on U1–U3. Use the same group parameter and a common channel identifier specifying the complete source and target. |
| `d2_rank` | Required on U2 and U3. Give the exact integer rank of the induced map. U3 must repeat a strictly positive U2 rank. |

If evidence fails, reopen the result and its dependent rows together. Keep superseded results and their pins in the history. A later positive unitary example replaces the active zero example with a complete consistent U1–U3 record.

The calculator validates the pinned policy and old snapshot, checks prerequisite and outcome consistency, checks local artifact digests and rejects a stale scorecard. It never runs commands from the evidence register. Reviewers must check commit provenance and scientific sufficiency. A change of scope, weighting or acceptance requires a new version and scores on the same evidence under both versions.

## Reproducing the earlier benchmark

The original 67 gates, 90 source tests and supporting evidence are preserved in [the frozen directory](unified/). Run `python3 -B research-roadmap/unified/score.py --self-test` to reproduce its final assessment. The current score uses `research-roadmap/score.py`.
