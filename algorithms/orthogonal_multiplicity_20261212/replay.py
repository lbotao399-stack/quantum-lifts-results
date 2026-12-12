"""Reproduce and compare the complete deterministic data, preserving published files."""
import tempfile,shutil,sys,subprocess,hashlib,json,time
from pathlib import Path
root=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
with tempfile.TemporaryDirectory() as folder:
    out=Path(folder)
    results=[]
    for engine,artifact in [('channels.py','members.json'),('check.py','audit.json')]:
        shutil.copy(root/engine,out/engine)
        begin=time.monotonic_ns()
        job=subprocess.run([sys.executable,'-B',engine],cwd=out,check=True,capture_output=True)
        assert sha(out/artifact)==sha(root/artifact)
        results.append(dict(engine=engine,exit_code=job.returncode,wall_ns=time.monotonic_ns()-begin,
                            artifact=artifact,sha256=sha(out/artifact),stdout=job.stdout.decode()))
    print(json.dumps(dict(registration='ca518b856f9595e513084544b56e8ea67b3616c6',python=sys.version,identical=True,runs=results,
        inputs={f.name:sha(f) for f in sorted(root.iterdir()) if f.suffix in ('.md','.py')}),indent=2))
