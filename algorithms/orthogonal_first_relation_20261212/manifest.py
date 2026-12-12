from hashlib import sha256
from pathlib import Path
import json,sys,psutil
here=Path(__file__).resolve().parent
root=here.parents[1]
def digest(p):return sha256(p.read_bytes()).hexdigest()
names='PROOF.md NOVELTY.md REGISTRATION.md inventory.json letters.json disclose.py generate.py review.py control.py manifest.py'.split()
files=[here/n for n in names]+[root/'algorithms/pro_discovery_20261211/resource_envelope.py']
dependencies={str(p):digest(p) for p in [Path(sys.executable).resolve(),*sorted(Path(psutil.__file__).parent.glob('*.py')),*sorted(Path(psutil.__file__).parent.glob('*.so'))]}
pin=dict(sources={str(p.relative_to(root)):digest(p) for p in files},dependency_roots=[],
         python=sys.version,controller_psutil=psutil.__version__,dependencies=dependencies,
         worker='Python standard library only. No task data.')
if '--check' in sys.argv:
    assert json.loads((here/'SOURCE.json').read_text())==pin
    print('source and dependency pins match')
else:
    (here/'SOURCE.json').write_text(json.dumps(pin,indent=2)+'\n')
