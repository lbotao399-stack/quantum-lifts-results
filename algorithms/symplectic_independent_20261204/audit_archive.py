#!/usr/bin/env python3
"""Check the frozen archive, certificate index ranges, and receipt provenance."""
import json
from pathlib import Path

from verify import canonical_product
from verify_quotient import inventory, read_pickle, sha


def coefficients(rows, width):
    for row in rows:
        assert isinstance(row, dict)
        assert all(type(index) is int and 0 <= index < width for index in row)


def audit(root):
    def archived_path(value):
        path = Path(value)
        if path.is_absolute() and root.name in path.parts:
            position = path.parts.index(root.name)
            return root.joinpath(*path.parts[position + 1:])
        return path if path.is_absolute() else root.parents[1] / path

    manifest = json.loads((root / 'MANIFEST.json').read_text())
    for name, record in manifest['files'].items():
        path = root / name
        assert path.stat().st_size == record['bytes'], name
        assert sha(path) == record['sha256'], name
    actual = {str(path.relative_to(root)) for path in root.rglob('*')
              if path.is_file() and '__pycache__' not in path.parts and path.name != 'MANIFEST.json'}
    assert actual == set(manifest['files'])
    for name in ('sp3-final', 'sp4'):
        directory = root / 'inputs' / name
        centre = 9 if name == 'sp3-final' else 11
        weight = (3, 3, 5 if centre == 9 else 7, 0, 0)
        target_count = 174 if centre == 9 else 183
        middle_count = 2870 if centre == 9 else 11627
        packet_path = (root / 'inputs/sp3-compressed/compressed-certificate.pkl.gz'
                       if centre == 9 else directory / 'quotient/compressed-certificate.pkl.gz')
        packet = read_pickle(packet_path)
        projection = read_pickle(directory / 'quotient/identity-projection.pkl.gz')
        coefficients(packet['complete_kernel'], target_count)
        coefficients(packet['complete_source_image_coordinates'], target_count)
        coefficients(packet['identity_coordinate_duals'], target_count)
        coefficients(packet['source_preimage_coefficients'], middle_count)
        coefficients(projection['preimages'], middle_count)
        assert len(set(packet['selected_kernel_indices'])) == len(packet['selected_kernel_indices'])
        assert all(type(index) is int and 0 <= index < len(packet['complete_kernel'])
                   for index in packet['selected_kernel_indices'])
        for field, length in (('cycles', centre), ('defects', centre + 1), ('trace_duals', centre + 1)):
            for row in packet[field]:
                assert all(inventory(word) == (length, weight)
                           and canonical_product(word) == (1, word) for word in row)
        if centre == 9:
            full = read_pickle(directory / 'quotient/identity-intersection.pkl.gz')
            coefficients(full['coefficients'], target_count)
            assert len(full['coefficients']) == len(full['representatives']) == len(full['defects']) == 117
            for row in full['representatives']:
                assert all(inventory(word) == (centre, weight)
                           and canonical_product(word) == (1, word) for word in row)
    for path in (root / 'results').glob('*.json'):
        receipt = json.loads(path.read_text())
        assert receipt['passed'], path.name
        if 'source' in receipt:
            assert sha(archived_path(receipt['source'])) == receipt['source_sha256']
        for name, digest in receipt.get('input_sha256', {}).items():
            assert sha(archived_path(name)) == digest, (path.name, name)
        if 'all_input_sha256' in receipt:
            directory = (archived_path(receipt['directory']) if 'directory' in receipt else
                         root / 'inputs' / ('sp4' if receipt['group'] == 'Sp(4)' else 'sp3-final'))
            for name, digest in receipt['all_input_sha256'].items():
                assert sha(directory / name) == digest, (path.name, name)
        if receipt.get('verification_kind') == 'complete_formal_complex':
            assert receipt['verifier_sha256'] in {
                sha(root / 'verify_compressed.py'),
                sha(root / 'source_snapshots/verify_compressed_augmented.py')}
        if 'upstream_independent_formal_receipt' in receipt:
            assert sha(archived_path(receipt['upstream_independent_formal_receipt'])) == (
                receipt['upstream_independent_formal_receipt_sha256'])
        if 'character_verifier_sha256' in receipt:
            assert receipt['verifier_sha256'] == sha(root / 'verify.py')
            assert receipt['character_verifier_sha256'] == sha(root / 'characters.py')
        for field in ('support_sha256', 'independent_support_code_sha256'):
            for name, digest in receipt.get(field, {}).items():
                assert sha(root / name) == digest, (path.name, name)
    mapping = {
        'sp3-complete-quotient.json': 'verify_quotient.py',
        'sp3-compressed-quotient.json': 'verify_compressed.py',
        'sp4-complete-quotient.json': 'verify_compressed.py',
        'sp4-y10-injective.json': 'verify_injective.py'}
    for name, source in mapping.items():
        receipt = json.loads((root / 'results' / name).read_text())
        assert receipt['verifier_sha256'] == sha(root / source), name
    controls = json.loads((root / 'results/tensor-controls.json').read_text())
    assert controls['source_sha256'] == sha(root / 'tensor_controls.py')
    print(json.dumps({'passed': True, 'manifest_files': len(manifest['files']),
                      'all_certificate_coordinate_indices_in_range': True,
                      'all_dual_and_cycle_coordinate_inventories_valid': True,
                      'all_recorded_verifier_and_support_hashes_match': True}))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must remain enabled')
    audit(Path(__file__).resolve().parent)
