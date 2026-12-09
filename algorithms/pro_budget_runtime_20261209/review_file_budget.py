"""Synthetic checks of the stricter reviewed write schedule; no task data."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run():
    source = r'''
import json, os, signal, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import trial_runtime_bounded as runtime
root=Path(sys.argv[2])
signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
proof=runtime.install_file_budget(root, maximum_paths=3, maximum_bytes=4096)
first=root/'first'; second=root/'second'; large=root/'large'
first.write_bytes(b'a'*4096)
second.write_bytes(b'b'*2048)
limited=False
try:
    large.write_bytes(b'c'*4097)
except OSError:
    limited=True
assert limited and large.stat().st_size<=4096
path_limited=False
try:
    (root/'fourth').write_bytes(b'x')
except PermissionError:
    path_limited=True
assert path_limited and not (root/'fourth').exists()
remove_denied=False
try:
    first.unlink()
except PermissionError:
    remove_denied=True
assert remove_denied and first.exists()
alias_denied=False
try:
    os.link(first,root/'alias')
except PermissionError:
    alias_denied=True
assert alias_denied and not (root/'alias').exists()
open_replacement_denied=False
with first.open('rb') as opened:
    try:
        os.replace(second,first)
    except PermissionError:
        open_replacement_denied=True
assert open_replacement_denied and first.stat().st_size==4096 and second.stat().st_size==2048
files=list(root.iterdir())
assert len(files)==3 and sum(p.stat().st_size for p in files)<=3*4096
print(json.dumps({'passed':True,'per_file_limit_enforced':limited,'new_file_limit_enforced':path_limited,
'deletion_denied':remove_denied,'file_alias_denied':alias_denied,'open_replacement_denied':open_replacement_denied,
'actual_files':len(files),'actual_bytes':sum(p.stat().st_size for p in files),'strict_bound':proof}))
'''
    with tempfile.TemporaryDirectory(prefix="quantum-file-budget-") as directory:
        completed = subprocess.run([sys.executable, "-B", "-c", source, str(HERE), directory],
                                   text=True, capture_output=True)
        result = {"schema": "strict-reviewed-file-budget-control-v1",
                  "returncode": completed.returncode, "stderr": completed.stderr,
                  "runtime_sha256": digest(HERE / "trial_runtime_bounded.py"),
                  "reviewer_sha256": digest(__file__), "scientific_task_disclosed": False,
                  "new_scientific_points": 0}
        if completed.returncode == 0:
            result.update(passed=True, checks=json.loads(completed.stdout))
        else:
            result.update(passed=False, stdout=completed.stdout)
        return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("Preserve every previous attempt")
    result = run()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": result["passed"], "returncode": result["returncode"]}))
    raise SystemExit(0 if result["passed"] else 2)
