"""Replay in an empty directory and compare exact bytes. Run without -O."""
import hashlib, json, os, platform, resource, shutil, subprocess, sys, tempfile, time
from importlib.metadata import version
from pathlib import Path
assert __debug__
base=Path(__file__).resolve().parent
names=('produce.py','review.py','sectors.json','products.json','associativity.json','review.json','REGISTRATION.md','replay.py')
output=dict(registration="ca24e177ba511dc069f24ebbb59e200e9e6b4dca",
            python=platform.python_version(),numpy=version("numpy"),sympy=version("sympy"),runs=[])
with tempfile.TemporaryDirectory() as root:
    for script in names[:2]:
        shutil.copyfile(base/script,Path(root)/script)
        cmd=[sys.executable,'-B',script]
        start=time.monotonic_ns()
        run=subprocess.run(cmd,cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONOPTIMIZE=''),capture_output=True,check=True)
        output["runs"].append(dict(script=script,exit_code=run.returncode,elapsed_ns=time.monotonic_ns()-start,
                                    stdout_sha256=hashlib.sha256(run.stdout).hexdigest()))
        if script=='review.py':(Path(root)/'review.json').write_bytes(run.stdout)
    for name in names[2:6]:
        if (base/name).read_bytes()!=(Path(root)/name).read_bytes():
            raise ValueError('Replay differs in '+name)
    output['verified_files']=names[2:6]
used=resource.getrusage(resource.RUSAGE_CHILDREN)
output['children_cpu_seconds']=used.ru_utime+used.ru_stime
output['largest_child_maxrss_linux_kib']=used.ru_maxrss
output['sha256']={name:hashlib.sha256((base/name).read_bytes()).hexdigest() for name in names}
print(json.dumps(output,sort_keys=True,indent=2))
