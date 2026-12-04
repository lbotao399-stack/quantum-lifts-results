#!/usr/bin/env python3
"""Replay the frozen PUBLIC inventory comparison for both registered Sp4 sectors.

Tuple matches are retained, including matches at other groups and mechanically
listed quantum correction slots.  Semantic scope decisions below are explicit
review conclusions, not deductions from the absence of a text string.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import lzma
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def digest(data):
    return hashlib.sha256(data).hexdigest()


DECISIONS = {
    "historical-class-sp2-threshold": "The accepted class is only Sp2, length7, theta(3,2,2), dotted(1,1). No rank-parameter construction is stated. Relabelling Taylor variables cannot change the gauge algebra or length.",
    "historical-class-sp3-threshold": "The accepted class is only Sp3, length9, theta(5,2,2), dotted(1,1). Two rank2/rank3 examples do not provide a proved rank4 member; the frozen supplement supplies no uniform Sp(N) threshold construction.",
    "historical-class-sp3-omega": "The accepted omega is Sp3 at length9 and theta(5,0,0), dotted(3,3). The registered omega is Sp4, length11, theta(7,0,0). The registered primitive audit must still exclude all old-family images; a changed tuple alone is insufficient.",
    "sp-rank-window": "This theorem fixes theta(5,0,0), dotted(3,3), length9 at every rank, and proves its complete cohomology is zero for rank>=4. Its mechanically generated quantum correction slots are not new positive Sp4 class claims. It also supplies the full old degree11 block needed in the separate proper-product exclusion.",
    "public-algorithms-dual-singlets-20261118-sp3-omega-readme-md": "The parent tuple theta(7,2,2), dotted(1,1) occurs among physical grades in this packet, but the groups are Sp3 and SO7. The packet proves no Sp4 family. Its length11 classes are not silently treated as absent; their group and exact family scope are recorded.",
    "public-algorithms-dual-singlets-20261118-rank-four-readme-md": "The Sp4 results are the level30 terminal classical grades and injective Cartan restriction, including pure S^5=0. They do not exhibit a positive fortuitous Sp4 class at level28 or the registered length11 module. The SO8/SO9 sources and mixed classes belong to different gauge algebras.",
    "np-so9-sp4-frame-bound": "The historical dual-frame comparison only covers its stated levels j<=19 and gives a zero forced-lift lower bound. It does not compute either registered sector at j28 or j32.",
    "public-notes-gram-determinants-commuting-schemes-tex": "The all-group theorem is the terminal Schur component and Sp Cartan-injectivity statement. It has total Taylor degree=letter length, whereas both registered sectors have degree13 and length11. It supplies no new positive nonterminal Sp4 fortuitous seed.",
    "public-algorithms-dual-singlets-20261118-su2-one-second-jet-readme-md": "The all-rank SU/Sp statement concerns terminal Cartan injectivity. The additional one-second-jet theorem is SU2-specific. Neither states a positive two-excess-jet Sp4 class. No new SU2 calculation is performed here.",
    "public-cartan-image-all-groups": "The image theorem constrains quantum differentials under its stated hypotheses; it does not construct or classify the new classical primitive quotient.",
    "public-algorithms-dual-singlets-20261118-unitary-readme-md": "Its uniform positive family has gauge group SU(N). Mechanical kinematic overlaps in the native-input index do not turn it into a Sp4 family.",
    "public-readme-md": "The Sp4 aggregate census through level28 has no positive fortuitous count. Its level28 row is partial (12 of116 sectors,442 classes) and is not used to assert that the parent sector was uncomputed.",
    "public-supplement-supplement-tex": "The full frozen undeformed-N4 statements include the isolated Sp2/Sp3 thresholds, the old Sp3/SO7 quantum-grade orbit, and the same partial Sp4 census. No proved rank-parametrized Sp threshold covering the registered Sp4 parent is supplied. General algorithms and nonpositive scans are not positive family constructions.",
}


def review(linked_report, destination):
    ledger = ROOT / "research-roadmap/claim-ledger"
    archive = json.loads((ledger / "ARTIFACTS.json").read_text())
    chunks = []
    for record in archive["chunks"]:
        data = (ledger / record["path"]).read_bytes()
        assert len(data) == record["bytes"] and digest(data) == record["sha256"]
        chunks.append(data)
    compressed = b"".join(chunks)
    assert digest(compressed) == archive["xz_sha256"]
    raw = lzma.decompress(compressed)
    assert digest(raw) == archive["raw_sha256"]
    names = ["claims.json", "advertised-native-inputs.json", "inventory/manifest.json", "inventory/public_sources.json.gz"]
    authenticated, hashes = {}, {}
    for name in names:
        record = next(row for row in archive["files"] if row["path"] == name)
        data = raw[record["offset"]:record["offset"] + record["bytes"]]
        hashes[name] = digest(data)
        assert hashes[name] == record["sha256"]
        authenticated[name] = json.loads(gzip.decompress(data) if name.endswith(".gz") else data)
    claims = authenticated["claims.json"]["claims"]
    native = authenticated["advertised-native-inputs.json"]
    inventory = authenticated["inventory/manifest.json"]
    sources = authenticated["inventory/public_sources.json.gz"]
    assert inventory["baseline"] == "19cd8718b752b04104d6ff0becee42d580b27ca3"
    assert inventory["missing_reference_count"] == 0
    by_id = {row["id"]: row for row in claims}
    targets = {"omega": {(3, 3, 7, 0, 0), (7, 0, 0, 3, 3)},
               "parent": {(1, 1, 7, 2, 2), (7, 2, 2, 1, 1)}}
    matches = {name: [] for name in targets}
    occurrences = 0
    def walk(value, address=""):
        nonlocal occurrences
        if isinstance(value, dict):
            weight = value.get("native_weight")
            if isinstance(weight, list) and len(weight) == 5:
                occurrences += 1
                if all(isinstance(x, int) for x in weight):
                    for name, weights in targets.items():
                        if tuple(weight) in weights:
                            matches[name].append(address)
            for key, child in value.items():
                walk(child, address + "/" + key)
        elif isinstance(value, list):
            for index, child in enumerate(value):
                walk(child, address + "/" + str(index))
    walk(native)
    assert not matches["omega"] and len(matches["parent"]) == 71
    records = []
    for index in sorted({int(path.split("/")[2]) for path in matches["parent"] if path.startswith("/records/")}):
        row = native["records"][index]
        records.append({"record_index": index, "id": row["id"], "native_input": row["native_input"],
                        "claim_scopes": [{"id": identifier, "group": by_id[identifier]["group"],
                                          "scope": by_id[identifier]["scope"],
                                          "references": by_id[identifier]["certificate"]}
                                         for identifier in row["claim_ids"]]})
    distinct = {row["sha256"]: row for row in sources.values()}
    patterns = {name: [re.compile(r"(?<!\d)" + r"\s*[,;]\s*".join(map(str, weight)) + r"(?!\d)")
                       for weight in weights] for name, weights in targets.items()}
    literal = {name: [] for name in targets}
    for row in distinct.values():
        assert not any(part in row.get("path", row["id"]).lower() for part in ("highly_innovative", "/private/"))
        assert digest(row["text"].encode()) == row["sha256"]
        for name, regexes in patterns.items():
            count = sum(len(list(pattern.finditer(row["text"]))) for pattern in regexes)
            if count:
                literal[name].append({"id": row["id"], "sha256": row["sha256"], "count": count})
    assert literal["omega"] == [] and len(literal["parent"]) == 1
    report = Path(linked_report).read_bytes()
    report_blob = hashlib.sha1(b"blob " + str(len(report)).encode() + b"\0" + report).hexdigest()
    assert report_blob == "7a6f2e1d5c21831db92f089dae2870a200f1852c"
    decisions = [{"claim_id": identifier, "group": by_id[identifier]["group"],
                  "decision": decision, "references": by_id[identifier]["certificate"]}
                 for identifier, decision in DECISIONS.items()]
    result = {
        "passed_public_scope_review": True, "scientific_or_score_acceptance_by_this_receipt": False,
        "frozen_inventory_baseline": inventory["baseline"], "public_scope": inventory["scope"],
        "document_occurrences": inventory["document_count"], "git_document_occurrences": inventory["git_document_count"],
        "distinct_public_texts": len(distinct), "reachable_references": inventory["reference_count"],
        "missing_references": 0, "semantic_claims": len(claims),
        "indexed_native_inputs": len(native["records"]), "quantified_domains": len(native["quantified_charge_domains"]),
        "native_weight_occurrences": occurrences, "target_tuple_matches": matches,
        "all_parent_matching_records_with_scopes": records, "literal_target_matches": literal,
        "semantic_decisions": decisions,
        "linked_manuscript": {"repository": "davidsd/fortuity-ai", "commit": "4256f207986029540060fb44dd494746828f65ce",
                              "path": "summary/fortuity-summary.tex", "git_blob": report_blob, "sha256": digest(report),
                              "decision": "Sections6.1-6.7 and the structural brane-fusion discussion concern orthogonal positive families and their absence in the compared symplectic slots. The report contains no construction of a Sp4 length11 parent at(7,2,2;1,1), nor a proved uniform Sp(N) threshold containing it."},
        "equivalence_requirement": "Only a separate complete separating-witness proof against the JOINT span of all proper products, all descendants and all accepted families can establish F-C04. Symplectic rank changes are not Taylor symmetries; a proved old uniform rank family would disqualify this seed. The frozen old rank-window theorem vanishes at Sp4 in its fixed degree11 grading. Known terminal/Cartan classes are included through the complete stable-image and product/descendant exclusion, not omitted by name.",
        "domain": {"group": "Sp(4)=USp(8)", "rank": 4, "native_flavour_first_weight": [7, 2, 2, 1, 1],
                   "native_dotted_first_weight": [1, 1, 7, 2, 2], "letter_length": 11, "physical_level": 28, "cardinality": 1},
        "limit": "Novel relative to the frozen public project inventory only. No external-literature priority or private-work assertion; no multi-rank or quantum-lift conclusion.",
        "input_sha256": hashes, "script_sha256": digest(Path(__file__).read_bytes()),
    }
    Path(destination).write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"passed_public_scope_review": True, "omega_matches": len(matches["omega"]),
                      "parent_matches_retained": len(matches["parent"]), "independent_scientific_acceptance_required": True}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--linked-report", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=HERE / "novelty_review.json")
    args = parser.parse_args()
    review(args.linked_report, args.out)
