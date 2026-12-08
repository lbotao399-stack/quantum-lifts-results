"""Reconstruct Cartan exclusions, charge support and Euler bounds from native character rows."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from frontier import CUTOFFS
from review_exact_window_charges import contains, cycle_characters
from review_first_order_taylor_channels import finite_diagrams, rotation
from review_rotation_page_indices import highest_columns, native_cochains, permanent_characters


def check(repository, data, packet):
    record = read(packet)
    n = record['colours']
    cutoff = CUTOFFS[n]
    pins = record['input_sha256']
    if record['cutoff'] != cutoff or any(Path(k).name != k or digest(data/k) != v for k, v in pins.items()):
        raise ValueError('Invalid cutoff or changed certificate input')
    prefix = f'su{n}-'

    def checked(suffix):
        name = prefix + suffix
        result, proof = read(data/(name+'.json')), read(data/(name+'-review.json'))
        if proof['packet_sha256'] != pins[name+'.json'] or pins[name+'-review.json'] != digest(data/(name+'-review.json')):
            raise ValueError(f'Independent receipt missing for {name}')
        return result, proof

    exact, _ = checked('next-rotation-charges')
    dimensions = {tuple(w): d for w, d, _ in exact['exact_ordinary_charges']}
    level = {3:26, 4:24}[n]
    colour_traces(repository)
    from exact_dims import character
    closed, injective = set(), set()
    witnesses = 0
    for name in ('evaluated-products', f'level{level}-balanced-products', 'higher-graviton-faces'):
        faces, proof = checked(name)
        parent = 'next-rotation-charges' if name == 'higher-graviton-faces' else f'level{level}-formal-charges'
        if (proof['charges_sha256'] != pins[prefix+parent+'.json'] or
                proof['charge_review_sha256'] != pins[prefix+parent+'-review.json']):
            raise ValueError('The determinant review refers to a different charge certificate')
        for raw, face in zip(faces['faces'], proof['faces'], strict=True):
            w = tuple(face['weight'])
            mult = cycle_characters(sum(w), [w], character)[w]
            rank = sum(len(b['products']) for b in raw['lengths'])
            determinants = face['length_ranks_and_determinants']
            if ([list((y, r, det)) for y, r, det, _ in determinants] !=
                    [[b['length'], len(b['products']), b['determinant']] for b in raw['lengths']]
                    or any(not v or not z for _, _, v, z in determinants)
                    or face['dimension'] != dimensions[w] or raw['weight'] != list(w)):
                raise ArithmeticError('The selected product columns or finite dimension differ')
            missing = dimensions[w] - rank
            unsupported = set()
            if missing:
                # The verified derivative-free kernel is one copy of this diagram at length nine.
                shape = (3,3,3,3)
                if (n != 3 or missing != mult.get(shape, 0) or
                        face.get('independent_kernel_products') != {'length': 9, 'rank': missing}):
                    raise ArithmeticError('The face has an unclassified Cartan kernel')
                unsupported.add(shape)
            closed.update(mult)
            injective.update(mult.keys() - unsupported)
            witnesses += rank
    if (sorted(closed) != list(map(tuple, record['product_diagrams'])) or
            sorted(injective) != list(map(tuple, record['cartan_injective_product_diagrams']))):
        raise ArithmeticError('The signed permutation characters give other protected diagrams')

    previous, _ = checked('taylor-component-indices')
    pages, _ = checked('taylor-page-indices')
    cochains = data/(prefix+'cochains.csv.gz')
    if (digest(cochains) != pages['input_sha256'][cochains.name] or
            previous['input_sha256'][prefix+'taylor-page-indices.json'] != pins[prefix+'taylor-page-indices.json']):
        raise ValueError('The native cochains or base graph changed')
    ordinary = native_cochains(cochains, n, cutoff)
    highest = highest_columns(ordinary)

    def page_input(name):
        if digest(data/name) != pages['input_sha256'][name]:
            raise ValueError('A prior protected sector has different source data')
        return read(data/name)

    full, partial = permanent_characters(n, cutoff, page_input, highest, n == 4)
    permanent = {**full, **partial}
    hooks = {s for s in full if len(s) == 1 or s[1] == 1}
    excluded, remaining = [], []
    for a, b in pages['possible_arrows']:
        w, t = tuple(a), tuple(b)
        unresolved_source = sum(k for s, k in rotation(w).items() if s not in hooks and s not in closed)
        unresolved_target = sum(k for s, k in rotation(t).items() if s not in hooks and s not in injective)
        if unresolved_source and unresolved_target:
            remaining.append((w, t))
        else:
            excluded.append(dict(source=a, target=b, source_closed=not unresolved_source,
                                 target_injective=not unresolved_target))
    if excluded != record['excluded_arrows']:
        raise ArithmeticError('Weyl alternation gives different vanishing maps')
    length_zeros = {(tuple(a), tuple(b)) for a, b in exact['arrows_excluded_by_length_and_conjugation']}
    touched = {w for edge in set(remaining) - length_zeros for w in edge}
    newly_exact = [[w, h] for w, h, final in exact['exact_ordinary_charges']
                   if not final and not any(contains(hw, w) for hw in touched)]
    if newly_exact != record['newly_exact_final_charges']:
        raise ArithmeticError('The ordinary charge support differs')

    degrees = {sum(w) for block in previous['components'] for w in block['weights']}
    finite = finite_diagrams(highest, degrees, cutoff)
    sectors = 0
    gain = Counter()
    for block in previous['components']:
        # Charge shifts form a line. Merge its still coupled endpoints without assuming adjacent orders.
        parts = [{tuple(w)} for w in block['weights']]
        for w, t in remaining:
            part = next((c for c in parts if w in c), None)
            if part is not None and t not in part:
                other = next(c for c in parts if t in c)
                parts.remove(other)
                part.update(other)
        for p in (-1, 1):
            for piece in block['parities'][str(p)]:
                sums = defaultdict(Counter)
                for weight, diagram in piece['nodes']:
                    w, shape = tuple(weight), tuple(diagram)
                    group = next(i for i, c in enumerate(parts) if w in c)
                    k = rotation(w)[shape]
                    counts = sums[group]
                    signed = 0
                    for (y, c), v in finite[shape].items():
                        if c == p:
                            counts[(y - sum(w)) % 2] += k*v
                            signed += p*(-1)**y * v
                    fixed = permanent.get(shape, {}).get(p, 0)
                    if shape in injective:
                        if signed < fixed:
                            raise ArithmeticError('The native parity character loses a protected vector')
                        fixed = signed
                    counts['even' if p == (-1)**sum(w) else 'odd'] += k*fixed
                if any(v[0] < v['even'] or v[1] < v['odd'] for v in sums.values()):
                    raise ArithmeticError('The protected spaces exceed the native cochains')
                lower = sum(v[0] + v[1] - 2*min(v[0]-v['even'], v[1]-v['odd']) for v in sums.values())
                if sum(v[0] - v[1] for v in sums.values()) != piece['euler'] or lower < piece['lower']:
                    raise ArithmeticError('A previous parity index is inconsistent')
                gain[block['level']] += block['rotation_dimension'] * (lower - piece['lower'])
                sectors += len(sums)
    levels = {j: dict(previous=r['lower'], gain=gain[int(j)], lower=r['lower']+gain[int(j)])
              for j, r in previous['levels'].items()}
    lower = sum(r['lower'] for r in levels.values())
    if levels != record['levels'] or lower != record['window_lower']:
        raise ArithmeticError('The complete finite-character bounds differ')
    final = [h for _, h, complete in exact['exact_ordinary_charges'] if complete] + [h for _, h in newly_exact]
    return dict(colours=n, packet_sha256=digest(packet), native_rows=sum(map(len, ordinary.values())),
                diagonal_product_columns=witnesses, parity_components=sectors, excluded_arrows=len(excluded),
                exact_final_charges=len(final), dimension_on_exact_final_charges=sum(final), window_lower=lower)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, required=True)
    parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parent/'data')
    parser.add_argument('--packet', type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--verify', type=Path)
    args = parser.parse_args()
    receipt = check(args.repository.resolve(), args.data, args.packet)
    raw = (json.dumps(receipt, indent=2) + '\n').encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError('The graviton-page review differs')
    print(receipt)
