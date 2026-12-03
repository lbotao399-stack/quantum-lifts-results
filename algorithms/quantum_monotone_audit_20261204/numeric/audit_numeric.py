#!/usr/bin/env python3
"""Audit the published SO/Sp count tables, without interpreting classical f as quantum f.

This script only parses and compares frozen output tables. It does not replay
cochain matrices, certify rational ranks, or reconstruct absent quantum products.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "inputs"
COMMIT = "c29c78dfa0dcb580f7572b0162c7ca2e2578fb83"
BASE = "https://github.com/lbotao399-stack/quantum-lifts-results/blob/" + COMMIT + "/"
EXPECTED_BLOBS = {
    "data/N4_SO_Sp_levels.csv": "1efb066ae55d9e9c3247631510e3b278b9a7f526",
    "data/sdual_SO7_Sp3.txt": "c9b32e2baab5eabb551af9a44ac4476fbf719111",
    "data/sdual_SO9_Sp4.txt": "81782eb0896438aa00f759bba543d49468e5bf82",
}


def source_receipts():
    result = []
    for path, expected in EXPECTED_BLOBS.items():
        raw = (INPUTS / path).read_bytes()
        blob = hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()
        assert blob == expected, (path, blob, expected)
        result.append({"path": path, "url": BASE + path, "bytes": len(raw),
                       "sha256": hashlib.sha256(raw).hexdigest(), "git_blob_sha": blob})
    return result


def read_census():
    with (INPUTS / "data/N4_SO_Sp_levels.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    for row in rows:
        for key in ("j", "sectors_done", "sectors_total", "stable_range_sectors", "h_computed", "f"):
            row[key] = int(row[key])
        row["complete_level"] = row["sectors_done"] == row["sectors_total"]
        row["h_computed_is_full_total"] = row["complete_level"] and row["stable_range_sectors"] == 0
        row["fortuitous_hits"] = sorted(row["hits"].split())
        assert row["sectors_done"] <= row["sectors_total"]
        assert row["stable_range_sectors"] <= row["sectors_done"]
        assert sum(int(hit.rsplit(":f", 1)[1]) for hit in row["fortuitous_hits"]) == row["f"]
    return rows


def read_sdual(path):
    lines = (INPUTS / path).read_text().splitlines()
    header = next(line[1:].split() for line in lines if line.startswith("#j "))
    rows = []
    numerical = {"j", "sumh_A", "sumh_B", "hmis", "d1nz_A", "d1nz_B", "sumE2_A",
                 "sumE2_B", "E2mis", "Elastmis", "fail_A", "fail_B"}
    for line in lines:
        if not line or line.startswith("#"):
            continue
        cells = line.split()
        assert len(cells) == len(header), (path, line)
        row = dict(zip(header, cells))
        for key in numerical:
            row[key] = int(row[key])
        assert row["sumh_A"] >= row["sumE2_A"]
        assert row["sumh_B"] >= row["sumE2_B"]
        for group in ("A", "B"):
            lost = row["sumh_" + group] - row["sumE2_" + group]
            assert lost % 2 == 0
            row["d1_total_rank_" + group] = lost // 2
        row["reported_d3_ranks"] = {}
        for group in ("A", "B"):
            val = row["dr3_" + group]
            row["reported_d3_ranks"][group] = [] if val == "-" else [int(x.rsplit(":", 1)[1]) for x in val.split(";")]
        rows.append(row)
    return rows


def audit():
    sources = source_receipts()
    rows = read_census()
    by_group = {}
    for row in rows:
        by_group.setdefault(row["group"], {})[row["j"]] = row
    groups = []
    for group, indexed in by_group.items():
        complete = sorted(j for j, row in indexed.items() if row["complete_level"])
        groups.append({"group": group, "complete_levels": complete,
                       "positive_classical_f": [{"j": j, "f": row["f"], "complete": row["complete_level"],
                                                   "done": row["sectors_done"], "total": row["sectors_total"]}
                                                  for j, row in indexed.items() if row["f"]],
                       "partial_levels": [{"j": j, "done": row["sectors_done"], "total": row["sectors_total"]}
                                          for j, row in indexed.items() if not row["complete_level"]]})
    pairs = []
    for rank in range(1, 6):
        a, b = "SO" + str(2 * rank + 1), "Sp" + str(rank)
        common = sorted(set(by_group[a]) & set(by_group[b]))
        complete = [j for j in common if by_group[a][j]["complete_level"] and by_group[b][j]["complete_level"]]
        comparable_h = [j for j in common if by_group[a][j]["h_computed_is_full_total"] and by_group[b][j]["h_computed_is_full_total"]]
        mismatches_h = [{"j": j, a: by_group[a][j]["h_computed"], b: by_group[b][j]["h_computed"]}
                        for j in comparable_h if by_group[a][j]["h_computed"] != by_group[b][j]["h_computed"]]
        mismatches_f = [{"j": j, a: by_group[a][j]["f"], b: by_group[b][j]["f"]}
                        for j in complete if by_group[a][j]["f"] != by_group[b][j]["f"]]
        pairs.append({"groups": [a, b], "common_complete_levels": complete,
                      "common_complete_max_j": max(complete),
                      "comparable_full_h_levels": comparable_h,
                      "classical_h_mismatches_when_full": mismatches_h,
                      "classical_f_mismatches_on_complete_levels": mismatches_f,
                      "classical_f_totals_on_common_complete_levels": {a: sum(by_group[a][j]["f"] for j in complete),
                                                                        b: sum(by_group[b][j]["f"] for j in complete)},
                      "fortuitous_hit_lists_equal_at_every_shared_recorded_level": all(by_group[a][j]["fortuitous_hits"] == by_group[b][j]["fortuitous_hits"] for j in common)})
    sdual = {}
    for path, pair in [("data/sdual_SO7_Sp3.txt", "SO7/Sp3"), ("data/sdual_SO9_Sp4.txt", "SO9/Sp4")]:
        data = read_sdual(path)
        sdual[pair] = {"source": path, "levels": [r["j"] for r in data], "rows": data,
                       "classical_charge_mismatches_summed": sum(r["hmis"] for r in data),
                       "E2_charge_mismatches_summed": sum(r["E2mis"] for r in data),
                       "last_page_charge_mismatches_summed": sum(r["Elastmis"] for r in data),
                       "source_failures_summed": sum(r["fail_A"] + r["fail_B"] for r in data),
                       "nonzero_d1_sector_count_A": sum(r["d1nz_A"] for r in data),
                       "d1_rank_sum_A": sum(r["d1_total_rank_A"] for r in data),
                       "reported_d3_candidates_each_group": sum(len(r["reported_d3_ranks"]["A"]) for r in data),
                       "all_reported_d3_ranks_zero": all(rank == 0 for r in data for rs in r["reported_d3_ranks"].values() for rank in rs)}
    result = {"commit": COMMIT, "kind": "published-table arithmetic audit, not cochain replay",
              "sources": sources, "groups": groups, "pairs": pairs, "sdual": sdual,
              "warnings": [
                  "h_computed excludes stable-range sectors; it is a full total only when all sectors are complete and stable_range_sectors is zero.",
                  "The f column counts classical covering-relative fortuitous classes. It does not count the quotient by the localized quantum-product image.",
                  "Counts are sums of highest-weight cohomology dimensions, not dimensions obtained by multiplying by every flavour/spin representation dimension.",
                  "The text files report per-physical-charge mismatch counts, but do not contain the underlying per-charge rows or product matrices.",
                  "Current sdual_SO9_Sp4.txt ends at j=19. The separate supplement documents j=20,21,22 and must be cited for that extension.",
                  "No current text file provides a complete SO11/Sp5 quantum comparison or a general saturated quantum-product rank.",
                  "A '-' in a higher-differential column is retained as absent report; this script does not independently infer absence of candidate pairs."
              ]}
    (ROOT / "numeric_audit.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"groups": len(groups), "rows": len(rows), "pairs": pairs,
                      "sdual_summary": {p: {k: v for k, v in s.items() if k != "rows"} for p, s in sdual.items()}}, indent=2))


if __name__ == "__main__":
    audit()
