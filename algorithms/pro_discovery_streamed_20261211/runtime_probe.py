"""Task-independent controller controls; no quantum discovery input or output."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import sqlite3
import time


def storage_control(out):
    from allocation import AllocationPolicy
    from storage import Store

    root = out.parent
    temporary = Path(os.environ['TMPDIR']).resolve()
    if any(Path(os.environ[name]).resolve() != temporary
           for name in ('SQLITE_TMPDIR', 'TMP', 'TEMP')):
        raise ArithmeticError('The temporary-directory environment differs')
    device = root.stat().st_dev
    if temporary.stat().st_dev != device:
        raise ArithmeticError('Native temporary files have another device')
    store = Store(root / 'control.sqlite', AllocationPolicy())
    expected = {1: Fraction(3, 2), 7: Fraction(-5, 3)}
    store.put('fixed', 0, expected, {'task_selected': False})
    restored, metadata = store.get('fixed', 0, rational=True)
    if restored != expected or metadata != {'task_selected': False}:
        raise ArithmeticError('The complete SQLite rational row changed')
    store.set_metadata('journal-control', 1)
    store.db.execute('BEGIN IMMEDIATE')
    store.db.execute('UPDATE metadata SET value=? WHERE key=?', ('2', 'journal-control'))
    journal = Path(str(store.path) + '-journal')
    if not journal.exists() or journal.stat().st_dev != device:
        raise ArithmeticError('The real rollback journal is not on the accounted tmpfs')
    journal_bytes = journal.stat().st_size
    store.db.rollback()
    if store.metadata('journal-control') != 1:
        raise ArithmeticError('The rollback journal did not restore its original value')

    rejected = []
    attempts = ["ATTACH DATABASE '" + str(root / 'unadmitted.sqlite').replace("'", "''") + "' AS unadmitted",
        "PRAGMA temp_store_directory='/tmp'", "PRAGMA data_store_directory='/tmp'",
        'PRAGMA temp_store=MEMORY', "SELECT load_extension('unadmitted')"]
    for statement in attempts:
        try:
            store.db.execute(statement)
        except sqlite3.DatabaseError as error:
            if 'authoriz' not in str(error).lower():
                raise ArithmeticError('The SQLite control did not fail through its authorizer') from error
            rejected.append(statement)
        else:
            raise ArithmeticError('A native SQLite redirection was admitted')
    if store.db.execute('PRAGMA temp_store').fetchone() != (1,):
        raise ArithmeticError('The declared SQLite temporary store changed')
    store.db.execute('CREATE TEMP TABLE temp_control(number INTEGER, payload BLOB)')
    store.db.executemany('INSERT INTO temp_control VALUES(?,zeroblob(4096))', ((i,) for i in range(2048)))
    store.db.commit()
    if store.db.execute('SELECT count(*),sum(length(payload)) FROM temp_control').fetchone() != (2048, 8388608):
        raise ArithmeticError('The complete temporary-table control changed')
    temporary_files = []
    for descriptor in Path('/proc/self/fd').iterdir():
        try:
            target = os.readlink(descriptor)
            if 'etilqs_' in target:
                actual = Path(target.removesuffix(' (deleted)'))
                stat = descriptor.stat()
                if actual.parent != temporary or stat.st_dev != device:
                    raise ArithmeticError('SQLite created a temporary file outside its accounted directory')
                temporary_files.append({'path': str(actual), 'st_dev': stat.st_dev, 'bytes': stat.st_size})
        except FileNotFoundError:
            continue
    if not temporary_files or not all(item['bytes'] > 0 for item in temporary_files):
        raise ArithmeticError('No real native SQLite temporary-file spill was observed')
    store.close()

    before = root / 'atomic-output.new'
    after = root / 'atomic-output.txt'
    message = b'complete deterministic atomic write\n'
    before.write_bytes(message)
    before.replace(after)
    if after.read_bytes() != message:
        raise ArithmeticError('A complete atomic replacement could not be read')

    # This is physically written, not a sparse truncate. The controller's
    # final SHA256 must stream more bytes than its entire 1 GiB AS allowance.
    large = root / 'zero-filled-stream.bin'
    block = bytes(1024 * 1024)
    checksum = sha256()
    with large.open('wb') as stream:
        for _ in range(1025):
            stream.write(block)
            checksum.update(block)
        stream.flush()
        os.fsync(stream.fileno())
    if large.stat().st_size != 1074790400:
        raise ArithmeticError('The full zero-file extent differs')
    return {'schema': 'generic-sqlite-atomic-stream-control-v1',
        'task_selected': False, 'score_claim': 0, 'st_dev': device,
        'sqlite_row': {str(key): str(value) for key, value in restored.items()},
        'rollback_journal_bytes': journal_bytes, 'temporary_files': temporary_files,
        'native_sqlite_redirections_rejected': rejected,
        'atomic_write_read_passed': True, 'large_file': str(large),
        'large_file_bytes': large.stat().st_size,
        'large_file_allocated_bytes': large.stat().st_blocks * 512,
        'large_file_sha256': checksum.hexdigest()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=['success', 'sqlite-atomic-stream', 'await-cancel', 'failure'], required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError('A runtime probe cannot replace existing data')
    if args.mode == 'sqlite-atomic-stream':
        args.out.write_text(json.dumps(storage_control(args.out), indent=2, sort_keys=True) + '\n')
    elif args.mode == 'success':
        import numpy
        import scipy.linalg
        import flint
        import psutil
        value = flint.fmpz_mat([[1, 2], [3, 5]]).det()
        if value != -1:
            raise ArithmeticError('The fixed generic integer control changed')
        args.out.write_text(json.dumps({'schema': 'generic-runtime-probe-v1',
            'mode': args.mode, 'integer_control': str(value),
            'modules_imported': ['numpy', 'scipy.linalg', 'flint', 'psutil'],
            'task_selected': False, 'score_claim': 0}, indent=2) + '\n')
    else:
        args.out.write_text(json.dumps({'schema': 'generic-runtime-probe-v1',
            'mode': args.mode, 'partial': True, 'task_selected': False,
            'score_claim': 0}, indent=2) + '\n')
        if args.mode == 'failure':
            raise RuntimeError('Deliberately retained generic worker failure')
        for _ in range(600):
            time.sleep(0.05)
        raise RuntimeError('A controlled cancellation request was not received')


if __name__ == '__main__':
    main()
