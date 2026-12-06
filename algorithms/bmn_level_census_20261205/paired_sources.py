"""Native image minors from explicit permutations of integral flavour tensors."""
from collections import Counter
from functools import cache, lru_cache
from hashlib import sha256
from itertools import combinations, islice, permutations, product

import numpy as np

from compressed_images import probes
from panel_minor import panel_minor
from shared_trace_evaluation import evaluate
from singlet_contractions import layouts


@cache
def tensor_terms(positive, negative, pairs):
    factors = []
    for shape, dual in ((positive, False), (negative, True)):
        for column in range(shape[0]):
            height = sum(length > column for length in shape)
            indices = range(3-height, 3) if dual else range(height)
            terms = []
            for order in permutations(indices):
                sign = (-1)**sum(i > j for i, j in combinations(order, 2))
                terms.append(((), order, sign) if dual else (order, (), sign))
            factors.append(terms)
    factors.extend([((i,), (i,), 1) for i in range(3)] for _ in range(pairs))
    words, signs = [], []
    for terms in product(*factors):
        upper = tuple(i for left, _, _ in terms for i in left)
        lower = tuple(i for _, right, _ in terms for i in right)
        words.append(upper + lower)
        signs.append((-1)**sum(sign < 0 for _, _, sign in terms))
    return np.array(words, dtype=np.uint8), np.array(signs, dtype=np.int8)


def tensor(weight, scalars, fermions, strengths):
    shifted = tuple(n - strengths - fermions for n in weight)
    positive = tuple(max(n, 0) for n in shifted)
    negative = tuple(max(-n, 0) for n in reversed(shifted))
    pairs = scalars - sum(positive)
    if pairs >= 0 and pairs == fermions - sum(negative):
        return tensor_terms(positive, negative, pairs)
    return None


@lru_cache(maxsize=200000)
def canonical_word(lengths, letters):
    from invariants import canon

    start, words = 0, []
    for length in lengths:
        words.append(tuple(letters[start:start+length]))
        start += length
    sign, key = canon((), words)
    return sign, key[1] if sign else None


def expression(weight, layout, assignment):
    slots = sum(layout, ())
    scalars, fermions, strengths = (slots.count(i) for i in range(3))
    if (not layout or any(len(trace) < 2 for trace in layout)
            or set(slots) - {0, 1, 2} or len(assignment) != len(slots)):
        raise ValueError("Invalid trace layout")
    for species, expected in ((0, range(scalars)), (1, range(scalars, scalars+fermions)),
                              (2, [-1]*strengths)):
        if sorted(j for i, j in zip(slots, assignment) if i == species) != list(expected):
            raise ValueError("Slot labels are not a permutation of the flavour tensor")
    terms = tensor(weight, scalars, fermions, strengths)
    if terms is None:
        raise ValueError("The specified highest weight is absent from this tensor construction")
    basis, signs = terms
    labels = np.empty((len(signs), len(slots)), dtype=np.uint8)
    for i, (kind, index) in enumerate(zip(slots, assignment)):
        labels[:, i] = 6 if kind == 2 else basis[:, index] + (3 if kind == 1 else 0)
    lengths = tuple(map(len, layout))
    result = Counter()
    for word, coefficient in zip(map(bytes, labels), signs.tolist()):
        sign, key = canonical_word(lengths, word)
        if sign:
            result[key] += sign*coefficient
    return {key: value for key, value in result.items() if value}


def source_layouts(weight, spin):
    pool = []
    for fermions in range(spin % 2, spin+1, 2):
        strengths = (spin-fermions)//2
        scalars = 15-spin-fermions-strengths
        if scalars >= 0 and tensor(weight, scalars, fermions, strengths) is not None:
            pool.extend((fermions, layout) for layout in layouts(scalars, fermions, strengths))
    return pool


def sampled_source(weight, fermions, layout, generator):
    slots = sum(layout, ())
    scalars = slots.count(0)
    orders = (iter(generator.permutation(scalars).tolist()),
              iter((scalars+generator.permutation(fermions)).tolist()))
    assignment = tuple(next(orders[k]) if k < 2 else -1 for k in slots)
    return (layout, assignment), fermions, expression(weight, layout, assignment)


def candidates(weight, spin, seed):
    generator = np.random.Generator(np.random.PCG64(seed))
    pool = source_layouts(weight, spin)
    while pool:
        kept = 0
        for i in generator.permutation(len(pool)):
            fermions, layout = pool[i]
            item = sampled_source(weight, fermions, layout, generator)
            if item[2]:
                yield item
                kept += 1
        if not kept:
            raise ArithmeticError("Empty tensor sample")


def independent_sources(stream, prime):
    """Discard formal trace dependencies before computing any matrix evaluations."""
    from singlet_contractions import independent

    tables = {}
    entries = 0
    for recipe, fermions, expression in stream:
        layout = recipe[0]
        columns, basis = tables.setdefault(layout, ({}, {}))
        count = len(columns)
        row = {columns.setdefault(word, len(columns)): c for word, c in expression.items()}
        entries += len(columns) - count
        selected = independent(row, basis, prime)
        if selected:
            entries += len(basis[next(reversed(basis))])
        # Dropping a full cache only allows subsequent dependent rows through.
        if entries >= 2000000:
            tables.clear()
            entries = 0
        if selected:
            yield recipe, fermions, expression


def discover(group, column, spin, target, limit, batch, classes, libraries):
    weight = tuple(column["weight"])
    if target < 0 or min(limit, batch) < 1:
        raise ValueError("Expected a nonnegative rank bound and positive sample and batch sizes")
    width = target + 48
    dimensions = [{int(k): v for k, v in b["by_fermions"].items()} for b in column["blocks"]]
    frame = probes(dimensions[spin-1], dimensions[spin], width, 2180731)
    stream = islice(candidates(weight, spin, 39117), limit)
    matrix = np.empty((0, width), dtype=np.uint16)
    witnesses, columns, det, examined = [], [], 1, 0
    while len(witnesses) < target:
        items = list(islice(stream, batch))
        if not items:
            break
        rows = [(i, degree, expr) for i, (_, degree, expr) in enumerate(items)]
        values, _, _ = evaluate(group, 251, width, rows, frame, classes, libraries)
        examined += len(items)
        combined = np.vstack((matrix, values))
        recipes = witnesses + [recipe for recipe, _, _ in items]
        keep, columns, det = panel_minor(combined, 251)
        if len(keep) > target:
            raise ArithmeticError("The native rank exceeds the cohomological upper bound")
        matrix = combined[keep]
        witnesses = [recipes[i] for i in keep]
    return dict(group=group, highest_weight=list(weight), spin=spin, prime=251, width=width,
                probes=frame, witnesses=witnesses, evaluation_columns=columns, determinant=det,
                rank_lower=len(witnesses), examined=examined,
                evaluation_sha256=sha256(matrix.astype("<u2", copy=False).tobytes()).hexdigest())


def discover_bordered(group, column, spin, target, limit, batch, classes, libraries, prior=None,
                      extra_columns=48, stop_rank=None, cache_bytes=0, cache_directory=None, checkpoint=None,
                      screen_layouts=False, adapt_layouts=False):
    from bordered_minor import BorderedMinor

    weight = tuple(column["weight"])
    if target < 0 or min(limit, batch, extra_columns) < 1:
        raise ValueError("Expected a nonnegative rank bound and positive sample and batch sizes")
    if stop_rank is None:
        stop_rank = target
    if not 0 <= stop_rank <= target:
        raise ValueError("The sampling goal must lie inside the proven rank bound")
    dimensions = [{int(k): v for k, v in b["by_fermions"].items()} for b in column["blocks"]]
    width = target + extra_columns
    frame = probes(dimensions[spin-1], dimensions[spin], width, 2180731)
    minor = BorderedMinor(width, 251)
    witnesses = []
    result_hash = sha256()
    seed = 39117
    examined = 0

    if cache_bytes < 0:
        raise ValueError("The word cache size must be nonnegative")
    cache = None
    if cache_bytes:
        from cached_images import CachedImages
        cache = CachedImages(group, width, frame, classes, libraries, cache_bytes, cache_directory)

    def snapshot():
        record = dict(group=group, level=30, highest_weight=list(weight), spin=spin, prime=251, width=width,
                      probes=frame, construction="paired_flavour_slots", witnesses=list(witnesses),
                      evaluation_columns=list(minor.pivots), determinant=minor.determinant,
                      rank_lower=len(witnesses), examined=examined, evaluation_sha256=result_hash.hexdigest())
        record["bordered_search"] = dict(seed=seed, limit=limit, batch=batch,
                                         prior_sha256=prior["evaluation_sha256"] if prior else None)
        if screen_layouts:
            record["bordered_search"]["formal_trace_screen"] = True
        if adapt_layouts:
            record["bordered_search"]["adapt_layouts"] = True
        if stop_rank != target:
            record["bordered_search"]["stop_rank"] = stop_rank
        return record

    def extend(items):
        rows = [(i, q, expr) for i, (_, q, expr) in enumerate(items)]
        if cache is None:
            values, _, _ = evaluate(group, 251, width, rows, frame, classes, libraries)
        else:
            values, _, _ = cache.evaluate(rows)
        selected = minor.extend(values)
        witnesses.extend(items[i][0] for i in selected)
        result_hash.update(values[selected].astype("<u2", copy=False).tobytes())
        return values

    try:
        if prior is not None:
            if (prior["group"] != group or tuple(prior["highest_weight"]) != weight or prior["spin"] != spin
                    or prior["prime"] != 251 or prior["width"] != width or prior["probes"] != frame
                    or prior["rank_lower"] != len(prior["witnesses"]) or prior["rank_lower"] > target):
                raise ValueError("The previous native packet belongs to a different search or frame")
            old_hash = sha256()
            for start in range(0, len(prior["witnesses"]), batch):
                items = []
                for raw, assign in prior["witnesses"][start:start+batch]:
                    layout = tuple(map(tuple, raw))
                    q = sum(trace.count(1) for trace in layout)
                    items.append(((layout, assign), q, expression(weight, layout, assign)))
                values = extend(items)
                old_hash.update(values.astype("<u2", copy=False).tobytes())
            if old_hash.hexdigest() != prior["evaluation_sha256"] or len(witnesses) != prior["rank_lower"]:
                raise ArithmeticError("The earlier literal source rows do not reconstruct the saved independent frame")
            seed += int(old_hash.hexdigest()[:8], 16)
            examined = prior["examined"]
        sampler = None
        if adapt_layouts:
            from adaptive_layouts import AdaptiveLayouts
            sampler = AdaptiveLayouts(weight, source_layouts(weight, spin), seed, sampled_source)
        stream = islice(sampler if sampler is not None else candidates(weight, spin, seed), limit)
        if screen_layouts:
            stream = independent_sources(stream, 251)
        while len(witnesses) < stop_rank:
            items = list(islice(stream, batch))
            if not items:
                break
            before = len(witnesses)
            extend(items)
            if sampler is not None:
                sampler.observe(items, witnesses[before:])
            examined += len(items)
            if len(witnesses) > target:
                raise ArithmeticError("The native rank exceeds the cohomological upper bound")
            print(group, weight, spin, len(witnesses), target, flush=True)
            if checkpoint is not None:
                checkpoint(snapshot())
    finally:
        if cache is not None:
            cache.close()
    return snapshot()


def reviewed_frame(repository, libraries, packet):
    from compressed_images import setup
    from modular_minors import determinant
    from singlet_contractions import check_invariance

    classes = setup(repository)
    from fortuity.bmn.words import Q_expr, Q_multi, charges_of_content, content
    from protected import graph_expr

    group, weight, spin = packet["group"], tuple(packet["highest_weight"]), packet["spin"]
    if ((packet["level"], packet["prime"], packet["construction"]) != (30, 251, "paired_flavour_slots")
            or group not in ("Sp3","G2") or not 1 <= spin <= 9 or len(weight) != 3 or sum(weight) != 15
            or min(weight) < 0 or tuple(sorted(weight, reverse=True)) != weight):
        raise ValueError("Unexpected source, spin or prime")
    @lru_cache(maxsize=32768)
    def word_image(word):
        variation = Q_multi(word)
        if Q_expr(variation):
            raise ArithmeticError("The second integral variation of a trace monomial is nonzero")
        return (charges_of_content(content(word)),
                tuple((w, value) for (_, w), value in graph_expr(variation).items()))

    rows = []
    for i, (raw, assignment) in enumerate(packet["witnesses"]):
        layout = tuple(map(tuple, raw))
        source = expression(weight, layout, assignment)
        if not source:
            raise ArithmeticError("The reconstructed integral source is zero")
        check_invariance(source, singlet=weight == (5, 5, 5))
        image = Counter()
        for word, coefficient in source.items():
            charge, terms = word_image(word)
            if charge != (spin, *weight):
                raise ArithmeticError("The reconstructed integral source has the wrong charge")
            for w, v in terms:
                image[w] += coefficient*v
        rows.append((i, sum(trace.count(1) for trace in layout), {w: c for w, c in image.items() if c}))
    word_image.cache_clear()
    joint, total, controls = evaluate(group, 251, packet["width"], rows, packet["probes"],
                                      classes, libraries, symbolic=True)
    if sha256(joint.astype("<u2", copy=False).tobytes()).hexdigest() != packet["evaluation_sha256"]:
        raise ArithmeticError("Literal and native image coordinates differ")
    columns = packet["evaluation_columns"]
    if (len(rows) != len(columns) or len(set(columns)) != len(columns)
            or any(i < 0 or i >= packet["width"] for i in columns)):
        raise ArithmeticError("Invalid column labels in the native minor")
    det = determinant(joint[:, columns], 251)
    if not det or det != packet["determinant"] or len(rows) != packet["rank_lower"]:
        raise ArithmeticError("The image minor differs")
    receipt = dict(group=group, highest_weight=list(weight), spin=spin, prime=251, determinant=det,
                   outgoing_lower=len(rows), nilpotence_checks=len(rows),
                   root_equations=(4 if weight == (5, 5, 5) else 2)*len(rows),
                   joint_coordinates=joint.size, literal_trace_values=total, numpy_controls=controls)
    return receipt, joint


def review(repository, libraries, packet):
    receipt, _ = reviewed_frame(repository, libraries, packet)
    return receipt
