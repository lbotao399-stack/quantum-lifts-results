"""Generate or check the pre-disclosure code and dependency lock."""
from hashlib import sha256
from pathlib import Path
import json,platform,sys,psutil,flint
root=Path(__file__).resolve().parents[2]
here=Path(__file__).resolve().parent
def h(f):return sha256(f.read_bytes()).hexdigest()
solver='paths.cpp libpaths.so characters.py sp.py orientation.py validation.py symbolic_target.py so.py so_review.py stage.py manifest.py SP.md SO.md'
if '--pilot' not in sys.argv:solver+=' REGISTRATION.md NOVELTY.md build.sh'
src=[here/n for n in solver.split()]+[root/'algorithms/pro_discovery_20261211/resource_envelope.py']
deps=Path(flint.__file__).resolve().parent.parent
assert not deps.is_relative_to(root)
files=sorted(x for x in deps.rglob('*') if x.is_file() and x.suffix!='.pyc')
pin=dict(sources={str(p.relative_to(root)):h(p) for p in src},dependency_roots=[str(deps)],python=sys.version,
         platform=platform.machine(),python_flint=flint.__version__,
         dependency_hashes={str(p):h(p) for p in [Path(sys.executable).resolve(),*sorted(Path(psutil.__file__).parent.glob('*.py')),*sorted(Path(psutil.__file__).parent.glob('*.so')),*files]},
         build='g++ -std=c++17 -O3 -fPIC -shared paths.cpp -o libpaths.so',data_inputs=False)
name='PILOT.json' if '--pilot' in sys.argv else 'SOURCE.json'
if '--check' in sys.argv:assert json.loads((here/name).read_text())==pin
else:(here/name).write_text(json.dumps(pin,indent=1,sort_keys=True)+'\n')
