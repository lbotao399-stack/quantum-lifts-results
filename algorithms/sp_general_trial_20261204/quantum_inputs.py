"""Pinned public native Sp quantum kernels; no target data is installed."""
from hashlib import sha256
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
PIN = '9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9'
SOURCES = {
    'q1_sp.py': 'algorithms/so7_cartan_target_20261118/native/q1_sp.py',
    'q1d_sp_exact.py': 'algorithms/so7_cartan_target_20261118/native/q1d_sp_exact.py',
    'q2d_sp_exact.py': 'algorithms/su3_j34_20261118/third_action_rules/q2d_sp_exact.py',
}
SHA256 = {
    'q1_sp.py': '05fe5d72df92c6441b881a0237486ade74b40f31052447e37480e143a33fee99',
    'q1d_sp_exact.py': 'cdbab37a109f30f0507bf2f5a348ca92786ebb81661e707b69eb85936a7ed3c9',
    'q2d_sp_exact.py': 'f2a4e7f8b3cdc7c3df6c95b6379007d015ae7d5c040d02d7271d1335460b4386',
}


def prepare(destination, source_root=None):
    """Extract only these immutable source definitions, checking any reuse."""
    destination = Path(destination).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    records = []
    for name, path in SOURCES.items():
        data = ((Path(source_root) / name).read_bytes() if source_root is not None else
                subprocess.check_output(['git', 'show', f'{PIN}:{path}'], cwd=ROOT))
        assert sha256(data).hexdigest() == SHA256[name]
        target = destination / name
        if target.exists():
            assert target.read_bytes() == data, 'Pinned kernel source changed'
        else:
            target.write_bytes(data)
        records.append({'name': name, 'origin_commit': PIN, 'origin_path': path,
                        'sha256': sha256(data).hexdigest(), 'bytes': len(data)})
    assert all(path.name in SOURCES or path.name == '__pycache__'
               for path in destination.iterdir())
    return records
