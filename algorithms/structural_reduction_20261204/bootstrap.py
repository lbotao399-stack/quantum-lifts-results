"""Load the public native definitions without opening answer artifacts."""
from pathlib import Path
import os
import sys


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[1]
ORIGINAL = HERE.parent / 'orthogonal_extremal_first_20261203'
DRIVERS = ORIGINAL / 'native_inputs'
RUNTIME = HERE.parent / 'su3_independent_prime_20261118/runtime/work/sp3-native.nosync'


def native():
    if not (RUNTIME / 'sp_environment.py').is_file():
        raise RuntimeError('The pinned public native runtime is missing.')
    os.environ['N4_TRACE_RUNTIME'] = str(RUNTIME)
    for directory in (RUNTIME, DRIVERS, ORIGINAL):
        if str(directory) not in sys.path:
            sys.path.insert(0, str(directory))
    # The original public package also has a verify.py.  Local entry names
    # must remain unambiguous after adding the inherited mathematical paths.
    if str(HERE) in sys.path:
        sys.path.remove(str(HERE))
    sys.path.insert(0, str(HERE))
    import sp_environment
    return DRIVERS
