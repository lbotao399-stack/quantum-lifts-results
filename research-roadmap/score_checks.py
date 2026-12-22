"""Synthetic score controls. No mutation of the research evidence."""

from copy import deepcopy
from hashlib import sha256
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory


def run(rules, evaluate, unique):
    with TemporaryDirectory() as d:
        root = Path(d).resolve()
        files = {}
        for name in ("proof", "receipt", "review"):
            (root / name).write_text(name, encoding="utf-8")
            files[name] = {"path": name, "sha256": sha256(name.encode()).hexdigest()}
        ids = ["T1", "T2", "T3", "M1", "M2", "M3", "U1", "U2", "U3"]
        weights = dict(zip(ids, (8, 12, 20, 8, 8, 14, 6, 8, 16)))
        full = {"rubric_version": "2.0", "assessment_date": "2026-12-22", "gates": {}}
        for gate in rules["gates"]:
            full["gates"][gate["id"]] = dict(
                status="met",
                outcome=gate["outcomes"][-1],
                commit="1234" * 10,
                command="test",
                finding="synthetic",
                exit_code=0,
                artifacts=deepcopy(files),
                N=4,
                channel="synthetic",
                d2_rank=1,
            )

        def score(data):
            return evaluate(rules, data, root)["official_score"]

        def reject(data):
            try:
                score(data)
            except (KeyError, ValueError, TypeError):
                return
            raise AssertionError("invalid scores must be rejected")

        valid = 0
        for flags in product((False, True), repeat=len(ids)):
            passed = {k for k, flag in zip(ids, flags) if flag}
            trial = deepcopy(full)
            for k in set(ids) - passed:
                trial["gates"][k] = {"status": "open"}
            t1, t2, t3, m1, m2, m3, u1, u2, u3 = flags
            if (
                t2
                and not t1
                or t3
                and not t2
                or m3
                and not (m1 and m2)
                or u2
                and not u1
                or u3
                and not u2
            ):
                reject(trial)
                continue
            valid += 1
            if score(trial) != sum(weights[k] for k in passed):
                raise AssertionError(f"wrong subtotal for {passed}")
        if valid != 80:
            raise AssertionError("unexpected number of admissible combinations")
        for key, field, value in [
            ("M1", "exit_code", 1),
            ("M2", "exit_code", False),
            ("M3", "outcome", "inconclusive"),
            ("T1", "status", "revoked"),
            ("T2", "status", "partial"),
            ("T3", "commit", "unpublished"),
            ("T1", "command", ""),
            ("T3", "artifacts", {}),
            ("U2", "N", 2),
            ("U2", "channel", "different"),
            ("U3", "N", 5),
            ("U3", "d2_rank", 0),
            ("U3", "d2_rank", 2),
            ("U3", "outcome", "zero"),
        ]:
            trial = deepcopy(full)
            trial["gates"][key][field] = value
            reject(trial)
        for field, value in [
            ("path", "../proof"),
            ("path", "/tmp/file"),
            ("sha256", "0" * 64),
        ]:
            trial = deepcopy(full)
            trial["gates"]["M2"]["artifacts"]["receipt"][field] = value
            reject(trial)
        trial = deepcopy(full)
        trial["gates"]["U2"].update(outcome="zero", d2_rank=0)
        reject(trial)
        trial["gates"]["U3"] = {"status": "partial"}
        if score(trial) != 84:
            raise AssertionError("zero second differential should cap the score at 84")
        trial = deepcopy(full)
        trial["gates"]["M3"]["outcome"] = "isomorphism"
        trial["gates"]["T3"]["outcome"] = "agreement"
        if score(trial) != 100:
            raise AssertionError("the positive extension also qualifies")
        del trial["gates"]["M1"]
        reject(trial)
        try:
            unique([("M1", "open"), ("M1", "met")])
        except ValueError:
            pass
        else:
            raise AssertionError("duplicate entries accepted")
        (root / "proof").write_text("changed", encoding="utf-8")
        reject(full)
    return "512 combinations, 80 admissible. Both extension outcomes and evidence controls passed."
