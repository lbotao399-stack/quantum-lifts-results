"""Recompute the two independent sets of minors and audit the paired timing records."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import subprocess
from zipfile import ZipFile

from two_impurity import LEVELS, calculate as marked_calculation
from two_impurity_reference import calculate as trace_calculation
from two_impurity_timing import StageTimes


def encoded(value):
    return (json.dumps(value, separators=(",", ":")) + "\n").encode()


def check(test, message):
    if not test:
        raise ValueError(message)


def review(repository, libraries, folder):
    receipt = json.loads((folder / "two-impurity-trials.json").read_bytes())
    registration = "7fedd82bf641a777ef03d26c585f242dc50cb5e2"
    solver = "ae346eb4a24fba9eb35ad193c67580d78b3f87b7"
    production = "c778cd7c3ceb72ad8082d791b2aee5f0df082164"
    check((receipt["registration_commit"], receipt["source_commit"], receipt["production_commit"])
          == (registration, solver, production), "The frozen inputs differ")
    head = subprocess.check_output(["git", "-C", str(repository), "rev-parse", "HEAD"], text=True).strip()
    check(head == production, "The native production checkout differs")
    here = Path(__file__).resolve().parent
    for name, wanted in receipt["scientific_sources"].items():
        check(sha256((here / name).read_bytes()).hexdigest() == wanted, name)
    schedule = []
    for pair in range(1, 6):
        order = ("direct", "native", "python-check", "native-control")
        if pair % 2 == 0:
            order = ("native", "direct", "native-control", "python-check")
        for group in ("G2", "Sp3"):
            schedule.extend((pair, group, name) for name in order)
    rows = receipt["trials"]
    check(not receipt["pilot"] and [(r["pair"], r["group"], r["implementation"]) for r in rows] == schedule,
          "Missing or reordered trials")
    check(all(v == "1" for v in receipt["single_thread_environment"].values()), "Thread limit differs")
    result = {}
    with ZipFile(folder / "two-impurity-certificates.zip") as archive:
        names = {f"{group}/{name}.json" for group in ("G2", "Sp3")
                 for name in ("answer", "reference", "native")}
        check(set(archive.namelist()) == names and len(archive.namelist()) == len(names)
              and archive.testzip() is None, "Invalid certificate archive")
        for group in ("G2", "Sp3"):
            ordinary, reference = trace_calculation(repository, libraries, group, LEVELS, "published", StageTimes())
            marked, native = marked_calculation(group, StageTimes())
            check(ordinary == marked and len(ordinary["rows"]) == 12, "The charge columns disagree")
            hashes = {}
            for name, data in (("answer", ordinary), ("reference", reference), ("native", native)):
                raw = archive.read(f"{group}/{name}.json")
                check(raw == encoded(data), f"{group} {name} failed byte-for-byte regeneration")
                hashes[name] = sha256(raw).hexdigest()
            group_rows = [r for r in rows if r["group"] == group]
            for r in group_rows:
                key = "reference" if r["implementation"] == "direct" else "native"
                check(r["exit"] == 0 and r["answer_sha256"] == hashes["answer"]
                      and r["certificate_sha256"] == hashes[key], "A trial returned different mathematics")
                stages = r["stage_cpu_ns"]
                check(all(n >= 0 for n in stages.values()) and r["peak_rss_bytes"] > 0
                      and 1000*(r["user_us"] + r["system_us"]) == sum(stages.values()) == 1000*r["cpu_us"],
                      "Invalid process accounting")
            result[group] = {"columns": len(ordinary["rows"]), "sha256": hashes, "comparisons": {}}
            for old, new in (("direct", "native"), ("python-check", "native-control")):
                before, after = ([r for r in group_rows if r["implementation"] == kind] for kind in (old, new))
                base_cpu, new_cpu = (median(r["cpu_us"] for r in side) for side in (before, after))
                base_rss = min(r["peak_rss_bytes"] for r in before)
                new_rss = max(r["peak_rss_bytes"] for r in after)
                computed = dict(reference_median_cpu_us=base_cpu, new_median_cpu_us=new_cpu,
                                reference_min_peak_bytes=base_rss, new_max_peak_bytes=new_rss,
                                passed=10*new_cpu <= base_cpu and new_rss <= base_rss)
                check(computed["passed"] and computed == receipt["comparisons"][group][old],
                      "The performance claim failed independent recomputation")
                result[group]["comparisons"][old] = computed
    return {"scientific_columns": 24, "fresh_processes": len(rows), "groups": result}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--libraries", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = review(args.repository.resolve(), args.libraries.resolve(), args.data.resolve())
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(result["scientific_columns"], "columns;", result["fresh_processes"], "timed processes verified")
