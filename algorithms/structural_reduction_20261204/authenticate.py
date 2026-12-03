"""Fail closed unless every permitted public mathematical source is pinned."""
from hashlib import sha256
from pathlib import Path
import json


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[1]


def inputs():
    manifest = HERE / 'mathematical-inputs.json'
    record = json.loads(manifest.read_text())
    checked = {}
    for relative, expected in sorted(record['sha256'].items()):
        path = (REPOSITORY / relative).resolve()
        if not path.is_relative_to(REPOSITORY):
            raise ValueError('An input escaped the repository.')
        actual = sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ArithmeticError(('mathematical_input_changed', relative, expected, actual))
        checked[relative] = actual
    return {'manifest_sha256': sha256(manifest.read_bytes()).hexdigest(),
            'checked_files': len(checked), 'sha256': checked,
            'answer_artifacts_read': False}


def loaded_sources():
    """Every loaded repository module must be a new source or a pinned input."""
    import sys
    record = json.loads((HERE / 'mathematical-inputs.json').read_text())
    permitted = record['sha256']
    checked = {}
    for module in list(sys.modules.values()):
        filename = getattr(module, '__file__', None)
        if not filename or filename.startswith('<'):
            continue
        path = Path(filename).resolve()
        if not path.is_relative_to(REPOSITORY):
            continue
        if path.is_relative_to(HERE):
            continue
        relative = str(path.relative_to(REPOSITORY))
        if relative not in permitted:
            raise ArithmeticError(('unregistered_repository_module', relative))
        actual = sha256(path.read_bytes()).hexdigest()
        if actual != permitted[relative]:
            raise ArithmeticError(('loaded_module_changed', relative))
        checked[relative] = actual
    return checked
