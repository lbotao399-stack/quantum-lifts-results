#!/usr/bin/env python3
"""Record an explicit streaming serializer over the checked integer projector.

Every exact polynomial is retained. Only one native row is converted to JSON
lists at a time, avoiding an aggregate duplicate of millions of word lists.
The compact metadata sibling contains all recipes and independence minors.
"""
import argparse
import gzip
import json
from pathlib import Path
import resource
import time

import relations_integer as engine


class Rows:
    def __init__(self, rows):
        self.rows = rows


def run(work, length, soft_cpu):
    original = engine.original
    previous_export = original.native.export_rows
    previous_write = original.write_json

    def stream(path, value):
        if not isinstance(value, dict) or not isinstance(value.get('relations'), Rows):
            return previous_write(path, value)
        rows = value['relations'].rows
        metadata = {key: item for key, item in value.items() if key != 'relations'}
        metadata['full_rows_file'] = path.name
        metadata['serialization'] = 'All exact polynomial rows are streamed, without mathematical compression or omission.'
        previous_write(work / f'pfaffian-identities-Y{length}-metadata.json', metadata)
        temporary = path.with_name(path.name + '.tmp')
        with temporary.open('wb') as raw:
            with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as out:
                out.write(b'{')
                for index, key in enumerate(sorted(value)):
                    if index:
                        out.write(b',')
                    out.write(json.dumps(key).encode() + b':')
                    if key == 'relations':
                        out.write(b'[')
                        for row_index, row in enumerate(rows):
                            if row_index:
                                out.write(b',')
                            out.write(json.dumps(previous_export([row])[0], separators=(',', ':')).encode())
                        out.write(b']')
                    else:
                        out.write(json.dumps(value[key], sort_keys=True, separators=(',', ':')).encode())
                out.write(b'}\n')
        temporary.replace(path)

    original.native.export_rows = lambda rows: Rows(rows)
    original.write_json = stream
    before, cpu = time.monotonic_ns(), time.process_time_ns()
    engine.run(work, length, soft_cpu)
    destination = work / f'streaming-implementation-Y{length}.json'
    records = json.loads(destination.read_text()) if destination.exists() else []
    records.append({'serializer_sha256': original.sha(__file__),
        'projector_wrapper_sha256': original.sha(engine.__file__),
        'integer_projector_sha256': original.sha(engine.integer_projector.__file__),
        'full_polynomials_retained': True,
        'cpu_ns': time.process_time_ns() - cpu,
        'wall_ns': time.monotonic_ns() - before,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    previous_write(destination, records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--length', type=int, choices=(11, 12), required=True)
    parser.add_argument('--soft-cpu', type=int, default=535)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    run(args.work, args.length, args.soft_cpu)
