"""Transport saturated graviton-product evaluations to the final formal page."""
import argparse
from collections import Counter, defaultdict
from functools import cache
import json
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from exact_window_charges import known_lengths
from frontier import CUTOFFS
from polarized_cochains import polarized_column
from review_rotation_page_indices import weights
from rotation_page_indices import permanent_diagrams
from schur_characters import branching, partitions
from schur_census import characters


def calculate(repository, data, n, source):
    level, tag = {3: (26, 'nine'), 4: (24, 'ten')}[n]
    pins = {}

    def reviewed(name):
        path = data / f'su{n}-{name}.json'
        proof = path.with_stem(path.stem + '-review')
        record, receipt = read(path), read(proof)
        pins.update({p.name: digest(p) for p in (path, proof)})
        if record['colours'] != n or receipt['packet_sha256'] != pins[path.name]:
            raise ValueError(f'Mismatched rank or independent review for {name}')
        return record, receipt

    census = data / f'su{n}-level{level}-{tag}-edges.json'
    extension = data / f'su{n}-next-rotation-lengths.json'
    lengths, length_pins = known_lengths(data, n, source, census, extension)
    pins.update(length_pins)
    exact, _ = reviewed('next-rotation-charges')
    classic = {tuple(w): h for w, h, _ in exact['exact_ordinary_charges']}
    earlier, _ = reviewed(f'level{level}-formal-charges')
    if any(classic[tuple(w)] != h for w, h, _ in earlier['exact_ordinary_charges']):
        raise ArithmeticError('A previously measured classical dimension changed')
    hooks = {s for s in lengths if len(s) == 1 or s[1] == 1}
    detected, closed = set(), set()
    for name in ('evaluated-products', f'level{level}-balanced-products', 'higher-graviton-faces'):
        faces, review = reviewed(name)
        parent = 'next-rotation-charges' if name == 'higher-graviton-faces' else f'level{level}-formal-charges'
        if (review['charges_sha256'] != pins[f'su{n}-{parent}.json'] or
                review['charge_review_sha256'] != pins[f'su{n}-{parent}-review.json']):
            raise ValueError('A product determinant uses another classical upper bound')
        for face, check in zip(faces['faces'], review['faces'], strict=True):
            w = tuple(face['weight'])
            char = branching(w)
            h = [sum(m * lengths[s][y] for s, m in char.items()) for y in range(sum(w) + 1)]
            if list(w) != check['weight'] or h != face['cohomology_by_length'] or sum(h) != classic[w]:
                raise ArithmeticError('The face fails to reconstruct the length-resolved classical character')
            ranks = [0] * len(h)
            for y, rank, first, second in check['length_ranks_and_determinants']:
                if ranks[y] or not 0 < first < 1000003 or not 0 < second < 1000033:
                    raise ArithmeticError('Missing an independent nonzero determinant')
                ranks[y] = rank
            invisible = set()
            if 'proper_products_in_cartan_kernel' in face:
                kernel = face['proper_products_in_cartan_kernel']
                shape = tuple(kernel['diagram'])
                if (char[shape] != kernel['multiplicity'] or check['independent_kernel_products'] !=
                        {'length': kernel['length'], 'rank': kernel['multiplicity']}):
                    raise ArithmeticError('The transported kernel fails the independent product check')
                ranks[kernel['length']] += kernel['multiplicity']
                invisible.add(shape)
            if ranks != h:
                raise ArithmeticError('The determinants and transported kernel do not exhaust the face')
            closed.update(char)
            detected.update(char.keys() - invisible)

    base, _ = reviewed('taylor-component-indices')
    pages, _ = reviewed('taylor-page-indices')
    native = data / f'su{n}-cochains.csv.gz'
    full, partial, _, parents = permanent_diagrams(repository, data, n, characters(native, CUTOFFS[n] // 2), n == 4)
    if base['input_sha256'].get(f'su{n}-taylor-page-indices.json') != pins[f'su{n}-taylor-page-indices.json'] or any(
            pages['input_sha256'].get(name) != value for name, value in parents.items()):
        raise ValueError('The known permanent characters have different inputs')
    protected = {**full, **partial}
    for shape in detected:
        h = lengths[shape]
        counts = (sum(h[1::2]), sum(h[::2]))
        if shape in protected and any(k > v for k, v in zip(protected[shape], counts, strict=True)):
            raise ArithmeticError('The diagonal rank is smaller than a previously protected sector')
        protected[shape] = counts
    colour = colour_traces(repository)
    from exact_dims import character

    @cache
    def rotation(w):
        shapes = [s for s in partitions(sum(w)) if len(s) < 3 or s[2] <= 3]
        return rotation_character(w, shapes)

    @cache
    def euler(shape, parity):
        q = sum(shape)
        return sum((-1) ** ((y - q) % 2) * polarized_column(n, shape, y, colour, character)[parity]
                   for y in range(q + 1))

    excluded, remaining = [], []
    for a, b in pages['possible_arrows']:
        w, t = tuple(a), tuple(b)
        source_closed = rotation(w).keys() <= (closed | hooks)
        target_injective = rotation(t).keys() <= (detected | hooks)
        if source_closed or target_injective:
            excluded.append(dict(source=w, target=t, source_closed=source_closed, target_injective=target_injective))
        else:
            remaining.append((w, t))

    # Only arrows still admitted by the length-resolved census can affect a whole ordinary charge.
    length_zeros = {(tuple(w), tuple(t)) for w, t in exact['arrows_excluded_by_length_and_conjugation']}
    incident = {v for edge in remaining if edge not in length_zeros for w in edge for v in weights(w)}
    newly_exact = [[w, h] for w, h, final in exact['exact_ordinary_charges'] if not final and tuple(w) not in incident]
    if any(final and tuple(w) in incident for w, _, final in exact['exact_ordinary_charges']):
        raise ArithmeticError('A previously permanent ordinary charge is still coupled')

    graphs = defaultdict(set)
    for w, t in remaining:
        graphs[w].add(t)
        graphs[t].add(w)

    @cache
    def connected_weight(w):
        group = {w}
        pending = [w]
        while pending:
            new = graphs[pending.pop()] - group
            group.update(new)
            pending.extend(new)
        return min(group)

    levels = Counter()
    for block in base['components']:
        for p in (-1, 1):
            for piece in block['parities'][str(p)]:
                groups = defaultdict(Counter)
                for weight, diagram in piece['nodes']:
                    w, shape = tuple(weight), tuple(diagram)
                    group = groups[connected_weight(w)]
                    copies = rotation(w)[shape]
                    group['chi'] += copies * euler(shape, p)
                    sign = p * (-1) ** sum(w)
                    group[sign] += copies * protected.get(shape, (0, 0))[int(p == 1)]
                if sum(g['chi'] for g in groups.values()) != piece['euler']:
                    raise ArithmeticError('The smaller charge components changed the Euler character')
                bound = sum(g[1] + g[-1] + abs(g['chi'] - g[1] + g[-1]) for g in groups.values())
                if bound < piece['lower']:
                    raise ArithmeticError('The refined bound lost previously certified classes')
                levels[block['level']] += block['rotation_dimension'] * (bound - piece['lower'])
    bounds = {j: dict(previous=row['lower'], gain=levels[int(j)], lower=row['lower'] + levels[int(j)])
              for j, row in base['levels'].items()}
    return dict(colours=n, cutoff=CUTOFFS[n], input_sha256=pins, product_diagrams=sorted(closed),
                cartan_injective_product_diagrams=sorted(detected), excluded_arrows=excluded,
                newly_exact_final_charges=newly_exact, levels=bounds, window_lower=sum(r['lower'] for r in bounds.values()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, required=True)
    parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parent / 'data')
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--colours', type=int, choices=(3, 4), required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--verify', type=Path)
    args = parser.parse_args()
    record = calculate(args.repository.resolve(), args.data, args.colours, args.source)
    raw = (json.dumps(record, indent=2) + '\n').encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError('The graviton bounds differ')
    print(len(record['excluded_arrows']), len(record['newly_exact_final_charges']), record['window_lower'])
