#!/usr/bin/env python3
"""Validate the evidence register and render the three-goal score. No solver runs."""

import argparse
from datetime import date
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BASE = "2e0ac2cd5651e2ef7a943e1cf2fd8ed85d24c4ce"
VERSION = "2.0"
BASELINE = "baseline-2026-12-22.json"
BASELINE_SHA256 = "8cce6ba44b2207008e1ec476dfaab8bac3f5c16c5015e562d62e6295dfa62154"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(items):
    out = {}
    for key, value in items:
        require(key not in out, f"duplicate JSON key {key}")
        out[key] = value
    return out


def read(name):
    return json.loads(
        (HERE / name).read_text(encoding="utf-8"), object_pairs_hook=unique
    )


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def policy():
    require(digest(HERE / BASELINE) == BASELINE_SHA256, "baseline changed")
    frozen = read(BASELINE)
    for filename, expected in frozen["files"].items():
        require(digest(HERE / filename) == expected, f"frozen file changed: {filename}")
    rules = read("milestones.json")
    require(
        frozen["commit"] == BASE and rules["rubric_version"] == VERSION,
        "version mismatch",
    )
    maxima = {track["id"]: track["maximum"] for track in rules["tracks"]}
    require(maxima == {"T": 40, "M": 30, "U": 30}, "wrong track totals")
    seen = set()
    for gate in rules["gates"]:
        key = gate["id"]
        require(key not in seen and key[0] in maxima, f"bad gate {key}")
        require(set(gate["requires"]) <= seen, f"invalid dependency for {key}")
        require(type(gate["points"]) is int and gate["points"] > 0, "invalid weight")
        seen.add(key)
    for track, maximum in maxima.items():
        points = sum(g["points"] for g in rules["gates"] if g["id"][0] == track)
        require(points == maximum, f"incorrect maximum for {track}")
    return rules


def check_record(key, row, gate, root):
    require(row["outcome"] in gate["outcomes"], f"{key} outcome does not qualify")
    revision = row["commit"]
    require(
        re.fullmatch("[0-9a-f]{40}", revision)
        and revision != BASE
        and len(set(revision)) > 1,
        f"{key} needs a new pinned evidence commit",
    )
    require(
        type(row["exit_code"]) is int and row["exit_code"] == 0, f"{key} replay failed"
    )
    for name in ("command", "finding"):
        require(
            isinstance(row[name], str) and row[name].strip(), f"{key} has empty {name}"
        )
    files = row["artifacts"]
    require(
        set(files) == {"proof", "receipt", "review"},
        f"{key} needs proof, replay and review",
    )
    paths = set()
    for role, item in files.items():
        name = item["path"]
        rel = PurePosixPath(name)
        require(
            re.fullmatch(r"[A-Za-z0-9_./-]+", name)
            and not rel.is_absolute()
            and ".." not in rel.parts
            and name == str(rel),
            f"{key} invalid artifact path",
        )
        file = (root / name).resolve()
        require(
            file.is_relative_to(root)
            and file.is_file()
            and file.stat().st_size
            and file not in paths,
            f"{key} missing or repeated {role}",
        )
        require(digest(file) == item["sha256"], f"{key} {role} digest mismatch")
        paths.add(file)
    if key.startswith("U"):
        require(type(row["N"]) is int and row["N"] >= 3, "invalid SU(N)")
        require(
            isinstance(row["channel"], str) and row["channel"].strip(),
            "missing unitary channel",
        )
        if key != "U1":
            rank = row["d2_rank"]
            require(
                type(rank) is int
                and rank >= 0
                and (rank > 0) == (row["outcome"] == "positive"),
                f"{key} rank disagrees with the outcome",
            )


def evaluate(rules, evidence, root=ROOT):
    require(evidence["rubric_version"] == VERSION, "wrong evidence version")
    require(
        date.fromisoformat(evidence["assessment_date"]) >= date(2026, 12, 22),
        "pre-baseline assessment",
    )
    records = evidence["gates"]
    require(
        set(records) == {g["id"] for g in rules["gates"]}, "missing or unknown gate"
    )
    points = {t["id"]: 0 for t in rules["tracks"]}
    met = set()
    for gate in rules["gates"]:
        key = gate["id"]
        row = records[key]
        state = row["status"]
        require(state in ("open", "partial", "met", "revoked"), f"{key} invalid status")
        if state != "met":
            continue
        require(set(gate["requires"]) <= met, f"{key} has an unmet prerequisite")
        check_record(key, row, gate, root)
        if key in ("U2", "U3"):
            require(
                all(row[field] == records["U1"][field] for field in ("N", "channel")),
                f"{key} must use the same unitary example",
            )
        if key == "U3":
            require(
                row["d2_rank"] == records["U2"]["d2_rank"] > 0,
                "U3 needs the positive U2 rank",
            )
        points[key[0]] += gate["points"]
        met.add(key)
    total = sum(points.values())
    require((total == 100) == (met == set(records)), "incorrect completion score")
    return {
        "official_score": total,
        "maximum": 100,
        "tracks": points,
        "met_gates": len(met),
        "gate_count": len(records),
        "rubric_version": VERSION,
        "assessment_date": evidence["assessment_date"],
    }


def render(rules, evidence, result):
    text = [
        "<!-- Generated by score.py from milestones.json and evidence.json. -->",
        "",
        "# Quantum lifts · Three research goals",
        "",
        f"**{result['official_score']}/100** · {result['met_gates']} of {result['gate_count']} tests passed · "
        f"Version {VERSION} · {result['assessment_date']} (Asia/Shanghai)",
        "",
        "[Acceptance tests](README.md) · [First calculation](CURRENT_STAGE.md) · [Evidence](EVIDENCE.md)",
        "",
        "| Goal | Earned | Available |",
        "|---|---:|---:|",
    ]
    for track in rules["tracks"]:
        text.append(
            f"| {track['title']} | {result['tracks'][track['id']]} | {track['maximum']} |"
        )
    text.extend(
        [
            f"| **Total** | **{result['official_score']}** | **100** |",
            "",
            "| Test | Result required | Points | Requires | Status |",
            "|---|---|---:|---|---|",
        ]
    )
    for gate in rules["gates"]:
        key = gate["id"]
        entry = evidence["gates"][key]
        status = entry["status"]
        if status == "met":
            proof = entry["artifacts"]["proof"]["path"]
            status = f"[{entry['outcome']}](../{proof})"
        deps = ", ".join(gate["requires"]) or "—"
        text.append(
            f"| [{key}](README.md#{key.lower()}) | {gate['title']} | {gate['points']} | {deps} | {status} |"
        )
    text.extend(
        [
            "",
            "Each completed test earns its weight once. The three goals are independent. "
            "A verified obstruction settles M3. A zero on a nonempty unitary channel can reach U2. "
            "Only a positive second differential can pass U3.",
            "",
            "The [previous benchmark](unified/SCORECARD.md) closed at **95/100**. "
            "On that same evidence this rubric starts at **0/100**. "
            "The [comparison](README.md#starting-evidence) explains the change of scope.",
            "",
        ]
    )
    return "\n".join(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate SCORECARD.md")
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="check all 512 milestone combinations and invalid evidence",
    )
    args = parser.parse_args()
    rules, evidence = policy(), read("evidence.json")
    result = evaluate(rules, evidence)
    card = render(rules, evidence, result)
    target = HERE / "SCORECARD.md"
    if args.self_test:
        import runpy

        test = runpy.run_path(str(HERE / "score_checks.py"))["run"]
        result["self_test"] = test(rules, evaluate, unique)
    if args.write:
        target.write_text(card, encoding="utf-8")
    else:
        require(
            target.read_text(encoding="utf-8") == card,
            "stale SCORECARD.md, run score.py --write",
        )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, TypeError, OSError, IndexError) as error:
        sys.exit(f"Score validation failed: {error}")
