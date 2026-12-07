"""Independent dual-coordinate review of complete F4 symmetric-26 mixed blocks.

Reads native structure constants and the 26-dimensional representation, but
imports no producer, Colour, Harmonics, Mixed, seed solver or character kernel.
The scalar product rule, exterior signs, Weyl characters, highest/lowest seed
equations and mixed bracket are reconstructed here.
"""
import argparse
from collections import Counter, defaultdict
from functools import cache, lru_cache
import gzip
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import lcm, prod
from pathlib import Path
from time import perf_counter_ns, process_time_ns

import numpy as np
from flint import fmpq as Q, fmpq_mat, fmpz_mat, nmod_mat


def add(result, key, value):
    if value:
        value += result.get(key, 0)
        if value:
            result[key] = value
        elif key in result:
            del result[key]


def vector_apply(vector, operation):
    result = {}
    for source, value in vector.items():
        for target, coefficient in operation(source).items():
            add(result, target, value * coefficient)
    return result


def integral_rows(rows, size):
    answer = []
    for row in rows:
        denominator = lcm(*(int(Q(x).denominator) for x in row.values()))
        answer.append([int(denominator * row.get(j, 0)) for j in range(size)])
    return answer


def exterior(indices):
    if len(set(indices)) != len(indices):
        return 0, 0
    inversions = sum(a > b for i, a in enumerate(indices) for b in indices[i + 1:])
    return sum(1 << i for i in indices), (-1) ** inversions


@cache
def occupied(mask):
    return tuple(i for i in range(52) if mask & (1 << i))


def mod(value, prime):
    value = Q(value)
    return int(value.numerator) * pow(int(value.denominator), -1, prime) % prime


class Native:
    def __init__(self, repository, native, packet):
        native_path = "algorithms/dual_singlets_20261118/f4/j36_source/first_page/inputs.json.gz"
        small_path = "algorithms/f4_resume_20261204/native26.json.gz"
        cubic_path = "algorithms/f4_native_checkpoint_20261204/albert_bank/cubic.json"
        inventory_path = "algorithms/f4_complete_source_20261124/seventh_ward_complete_inventory.json"
        manifest = json.loads(Path(__file__).with_name("INPUTS.json").read_bytes())
        p, p26, pcubic = native / native_path, repository / small_path, repository / cubic_path
        native_pin = next(row for row in manifest["native"] if row["path"] == native_path)
        native_bytes = p.read_bytes()
        if len(native_bytes) != native_pin["bytes"] or sha256(native_bytes).hexdigest() != native_pin["sha256"]:
            raise ValueError("The pinned native structure tensor has changed")
        self.pins = {"native_commit": manifest["public_commit"],
                     "native_sha256": {native_path: sha256(native_bytes).hexdigest()},
                     "repository_sha256": {}}
        for relative in (small_path, cubic_path, inventory_path):
            digest = sha256((repository / relative).read_bytes()).hexdigest()
            if digest != manifest["repository_sha256"][relative]:
                raise ValueError("A pinned repository input has changed: " + relative)
            self.pins["repository_sha256"][relative] = digest
        if (packet["native_sha256"] != self.pins["repository_sha256"][small_path] or
                packet["cubic_sha256"] != self.pins["repository_sha256"][cubic_path]):
            raise ValueError("The claimed native representation or cubic has changed")
        inventory = json.loads((repository / inventory_path).read_bytes())
        self.scalar_inventory, = (row for row in inventory["scalar_colour_types"]
                                  if row["scalar_colour_dynkin_labels"] == [0, 0, 0, packet["degree"]])
        self.raw = json.loads(gzip.decompress(p.read_bytes()))
        small = json.loads(gzip.decompress(p26.read_bytes()))
        self.bracket = [[{} for _ in range(52)] for _ in range(52)]
        for i, j, entries in self.raw["brackets"]:
            self.bracket[i][j] = {k: int(v) for k, v in entries}
            self.bracket[j][i] = {k: -int(v) for k, v in entries}
        self.metric = {(i, j): Q(v) for i, j, v in self.raw["metric"]}
        self.inverse = {(i, j): Q(v) for i, j, v in self.raw["inverse"]}
        metric = fmpq_mat([[self.metric.get((i, j), 0) for j in range(52)] for i in range(52)])
        inverse = fmpq_mat([[self.inverse.get((i, j), 0) for j in range(52)] for i in range(52)])
        if metric * inverse != fmpq_mat([[int(i == j) for j in range(52)] for i in range(52)]):
            raise ArithmeticError("The native invariant form is not inverted")
        self.weights = [tuple(self.bracket[h][i].get(i, 0) for h in range(4)) for i in range(52)]
        self.positive = [i for i in range(4, 52) if self.weights[i] > (0, 0, 0, 0)]
        if len(self.positive) != 24:
            raise ArithmeticError("Incorrect positive F4 root inventory")
        by_weight = {w: i for i, w in enumerate(self.weights) if i >= 4}
        self.opposite = {i: by_weight[tuple(-v for v in self.weights[i])] for i in range(4, 52)}
        self.root_pairs = [(i, self.opposite[i], self.inverse[i, self.opposite[i]]) for i in self.positive]
        self.rho2 = tuple(sum(self.weights[i][j] for i in self.positive) for j in range(4))
        self.raising = self.raw["raising"]
        self.lowering = self.raw["lowering"]
        self.simple = [self.weights[i] for i in self.raising]
        self.simple_inverse = fmpq_mat([[self.simple[j][i] for j in range(4)] for i in range(4)]).inv()
        self.actions = [[{} for _ in range(26)] for _ in range(52)]
        for root, entries in enumerate(small["matrices"]):
            for i, j, value in entries:
                self.actions[root][j][i] = int(value)
        self.small_weights = [tuple(self.actions[h][i].get(i, 0) for h in range(4)) for i in range(26)]
        for h in range(4):
            if any(set(self.actions[h][i]) - {i} for i in range(26)):
                raise ArithmeticError("The Cartan action is not diagonal")
        self.top = max(self.small_weights)
        if self.small_weights.count(self.top) != 1 or self.dynkin(self.top) != (0, 0, 0, 1):
            raise ArithmeticError("The native 26 does not have its declared unique highest weight")
        self.mirror = [[Q(0) for _ in range(26)] for _ in range(26)]
        for i, j, value in packet["mirror"]:
            if self.mirror[i][j]:
                raise ValueError("Repeated Weyl matrix entry")
            self.mirror[i][j] = Q(value)
        self.reverse_columns = [{i: self.mirror[i][j] for i in range(26) if self.mirror[i][j]} for j in range(26)]
        self.validate_mirror_and_representation(small, json.loads(pcubic.read_bytes())["cubic"])
        self.high = {}
        self.low = {}
        self.low_sign = {}
        self.labels = {}
        self.phases = {}
        for degree in (4, 5):
            candidates = []
            for indices in combinations(self.positive, degree):
                if any(self.bracket[i][j] for i, j in combinations(indices, 2)):
                    continue
                mask, sign = exterior(indices)
                if any(self.ghost_action(root, mask) for root in self.raising):
                    continue
                label = self.dynkin(self.weight(mask))
                candidates.append((label, mask))
            candidates.sort(reverse=degree == 5)
            self.high[degree] = [mask for label, mask in candidates]
            if [label for label, _ in candidates] != ({4: [(0, 0, 2, 1)], 5: [(0, 1, 0, 3), (0, 0, 3, 0)]}[degree]):
                raise ArithmeticError("The independently enumerated exterior harmonics differ")
            for i, (label, mask) in enumerate(candidates):
                self.labels[degree, i] = label
                self.low[degree, i], self.low_sign[degree, i] = exterior([self.opposite[j] for j in occupied(mask)])
                self.phases[degree, i] = prod(Q(self.raw["longest_weyl"][j][1]) for j in occupied(mask))
                if self.inner(self.weight(mask), tuple(a + b for a, b in zip(self.weight(mask), self.rho2))) != 18 * degree:
                    raise ArithmeticError("The exterior harmonic Casimir is incorrect")

    def validate_mirror_and_representation(self, small, cubic):
        matrices = [fmpq_mat([[self.actions[r][j].get(i, 0) for j in range(26)] for i in range(26)]) for r in range(52)]
        form = fmpq_mat(26, 26)
        for i, j, value in small["form"]:
            form[i, j] = Q(value)
        if not form.det():
            raise ArithmeticError("The 26-dimensional invariant form is singular")
        reflection = fmpq_mat(self.mirror)
        identity = fmpq_mat([[int(i == j) for j in range(26)] for i in range(26)])
        if reflection * reflection != identity or reflection.transpose() * form * reflection != form:
            raise ArithmeticError("The longest Weyl matrix is not an isometric involution")
        for root in range(52):
            if matrices[root].transpose() * form + form * matrices[root] != fmpq_mat(26, 26):
                raise ArithmeticError(("Failed invariant-form equation", root))
            other, value = self.raw["longest_weyl"][root]
            if reflection * matrices[root] != Q(value) * matrices[other] * reflection:
                raise ArithmeticError(("The Weyl intertwiner equation fails", root))
        casimir = fmpq_mat(26, 26)
        for (i, j), value in self.inverse.items():
            casimir += value * (matrices[i] * matrices[j])
        if casimir != 12 * identity:
            raise ArithmeticError("The native 26 Casimir is not 12 times the identity")
        # Independently collect the symmetric cubic as a polynomial. Symmetry
        # of the full tensor is checked before collecting its ordered entries.
        tensor = {(i, j, k): Q(value) for i, j, k, value in cubic}
        for indices, value in tensor.items():
            if any(tensor.get(t, 0) != value for t in permutations(indices)):
                raise ArithmeticError("The supplied cubic tensor is not symmetric")
        expected, transformed = {}, {}
        rows = [[(j, self.mirror[i][j]) for j in range(26) if self.mirror[i][j]] for i in range(26)]
        for (i, j, k), value in tensor.items():
            add(expected, tuple(sorted((i, j, k))), value)
            for (a, x), (b, y), (c, z) in product(rows[i], rows[j], rows[k]):
                add(transformed, tuple(sorted((a, b, c))), value * x * y * z)
        if expected != transformed:
            raise ArithmeticError("The Weyl sign is not fixed by the invariant cubic")
        self.native_checks = dict(generators=52, invariant_form_equations=52 * 26 * 26,
                                  weyl_intertwiner_equations=52 * 26 * 26,
                                  casimir_coordinates=26 * 26, cubic_ordered_nonzero=len(tensor))

    @cache
    def inner(self, u, v):
        return sum(x * y * self.inverse.get((i, j), 0) for i, x in enumerate(u) for j, y in enumerate(v))

    def dynkin(self, weight):
        values = [2 * self.inner(weight, root) / self.inner(root, root) for root in self.simple]
        if any(Q(v).denominator != 1 for v in values):
            raise ArithmeticError("A nonintegral Dynkin label occurred")
        return tuple(int(v) for v in values)

    @cache
    def weight(self, mask):
        return tuple(sum(self.weights[i][j] for i in occupied(mask)) for j in range(4))

    @cache
    def ghost_action(self, root, mask):
        source = occupied(mask)
        result = {}
        for position, index in enumerate(source):
            for target, coefficient in self.bracket[root][index].items():
                destination, sign = exterior((*source[:position], target, *source[position + 1:]))
                if sign:
                    add(result, destination, coefficient * sign)
        return result

    @cache
    def scalar_action(self, root, monomial):
        # Multiplicity differentiation, not the producer's position loop.
        result = {}
        counts = Counter(monomial)
        for source, multiplicity in counts.items():
            remainder = list(monomial)
            remainder.remove(source)
            for target, coefficient in self.actions[root][source].items():
                add(result, tuple(sorted((*remainder, target))), multiplicity * coefficient)
        return result

    @cache
    def scalar_transpose(self, root, destination):
        candidates = set()
        for target in set(destination):
            remainder = list(destination)
            remainder.remove(target)
            for source in range(26):
                if target in self.actions[root][source]:
                    candidates.add(tuple(sorted((*remainder, source))))
        # Compute the coefficient directly from multiplicity differentiation;
        # do not reuse the forward scalar action to establish its transpose.
        result = []
        for source in sorted(candidates):
            amount = 0
            source_count = Counter(source)
            for index, multiplicity in source_count.items():
                rest = list(source)
                rest.remove(index)
                for target, value in self.actions[root][index].items():
                    if tuple(sorted((*rest, target))) == destination:
                        amount += multiplicity * value
            if amount:
                result.append((source, amount))
        return tuple(result)

    @cache
    def casimir(self, monomial):
        result = {}
        for (i, j), value in self.inverse.items():
            for middle, a in self.scalar_action(j, monomial).items():
                for target, b in self.scalar_action(i, middle).items():
                    add(result, target, value * a * b)
        return result

    @cache
    def reverse(self, monomial):
        result = {(): Q(1)}
        for source, multiplicity in Counter(monomial).items():
            for _ in range(multiplicity):
                after = {}
                for previous, coefficient in result.items():
                    for target, value in self.reverse_columns[source].items():
                        add(after, tuple(sorted((*previous, target))), coefficient * value)
                result = after
        return result

    def root_coordinates(self, weight):
        return tuple(sum(self.simple_inverse[i, j] * weight[j] for j in range(4)) for i in range(4))

    def reflect(self, weight, root):
        amount = 2 * self.inner(weight, root) / self.inner(root, root)
        return tuple(a - amount * b for a, b in zip(weight, root))

    @cache
    def signed_orbit(self, weight):
        found = {weight: 1}
        pending = [weight]
        while pending:
            source = pending.pop()
            for root in self.simple:
                target = self.reflect(source, root)
                if target in found:
                    if found[target] != -found[source]:
                        raise ArithmeticError("The regular Weyl orbit has conflicting parity")
                else:
                    found[target] = -found[source]
                    pending.append(target)
        if len(found) != 1152:
            raise ArithmeticError("Incomplete regular F4 Weyl orbit")
        return found


def scalar_character(native, degree, by_weight):
    highest = tuple(degree * x for x in native.top)
    cvalue = native.inner(highest, tuple(a + b for a, b in zip(highest, native.rho2)))
    if cvalue != degree * (degree + 11):
        raise ArithmeticError("The top symmetric Casimir is incorrectly normalized")
    heights = {}
    for weight in by_weight:
        room = native.root_coordinates(tuple(a - b for a, b in zip(highest, weight)))
        if min(room) < 0 or any(Q(v).denominator != 1 for v in room):
            raise ArithmeticError("Symmetric tensor contains a weight outside highest-weight dominance")
        heights[weight] = tuple(int(v) for v in room)
    roots = [(native.weights[i], tuple(int(v) for v in native.root_coordinates(native.weights[i])))
             for i in native.positive]
    character = {}
    for weight in sorted(by_weight, key=lambda w: (sum(heights[w]), w)):
        if weight == highest:
            character[weight] = 1
            continue
        numerator = Q(0)
        for root, components in roots:
            upper = min(n // k for n, k in zip(heights[weight], components) if k)
            for step in range(1, upper + 1):
                above = tuple(a + step * b for a, b in zip(weight, root))
                if multiplicity := character.get(above, 0):
                    numerator += 2 * native.inner(above, root) * multiplicity
        denominator = cvalue - native.inner(weight, tuple(a + b for a, b in zip(weight, native.rho2)))
        if denominator <= 0:
            raise ArithmeticError("Freudenthal recurrence is not triangular")
        value = numerator / denominator
        if value < 0 or Q(value).denominator != 1:
            raise ArithmeticError("Nonintegral reconstructed weight multiplicity")
        if value:
            character[weight] = int(value)
    for weight, value in character.items():
        for root in native.simple:
            if character.get(native.reflect(weight, root), 0) != value:
                raise ArithmeticError("The independently reconstructed character is not Weyl invariant")
    dimension = prod(native.inner(tuple(2 * a + b for a, b in zip(highest, native.rho2)), root) /
                     native.inner(native.rho2, root) for root, _ in roots)
    if Q(dimension).denominator != 1 or sum(character.values()) != dimension:
        raise ArithmeticError("Weyl dimension and complete character disagree")
    serial = [[*weight, amount] for weight, amount in sorted(character.items())]
    return character, dict(highest_dynkin=native.dynkin(highest), casimir=str(cvalue),
                           dimension=int(dimension), distinct_weights=len(character),
                           character_sha256=sha256(json.dumps(serial, separators=(",", ":")).encode()).hexdigest())


def review_seeds(native, packet, by_weight):
    degree = packet["degree"]
    character, character_info = scalar_character(native, degree, by_weight)
    label = [0, 0, 0, degree]
    if len(packet["types"]) != 1 or packet["types"][0]["weight"] != label:
        raise ValueError("The packet does not contain the complete selected scalar type")
    rho = tuple(Q(x, 2) for x in native.rho2)
    results = []
    for i in range(2):
        for j in range(i + 1):
            left = native.weight(native.high[5][i])
            right = native.weight(native.high[5][j])
            weight = tuple(a - b for a, b in zip(left, right))
            slots = by_weight[weight]
            equations = defaultdict(dict)
            exchange = defaultdict(dict)
            for column, monomial in enumerate(slots):
                terms = dict(native.casimir(monomial))
                add(terms, monomial, -degree * (degree + 11))
                for target, value in terms.items():
                    add(equations[("casimir", target)], column, value)
                for tag, operators, powers in (("raising", native.raising, native.labels[5, j]),
                                                ("lowering", native.lowering, native.labels[5, i])):
                    for root, exponent in zip(operators, powers):
                        terms = {monomial: 1}
                        for _ in range(exponent + 1):
                            terms = vector_apply(terms, lambda t: native.scalar_action(root, t))
                        for target, value in terms.items():
                            add(equations[(tag, root, target)], column, value)
                if i == j:
                    for target, value in native.reverse(monomial).items():
                        add(exchange[target], column, value)
                    add(exchange[monomial], column, -1)
            full_rows = integral_rows(equations.values(), len(slots))
            positive_rows = full_rows + integral_rows(exchange.values(), len(slots))
            all_hom = sum(sign * character.get(tuple(a + b - c for a, b, c in zip(right, rho, w)), 0)
                          for w, sign in native.signed_orbit(tuple(a + b for a, b in zip(left, rho))).items())
            entries = [(index, row) for index, row in enumerate(packet["columns"]) if row["ghosts"] == [i, j]]
            seed_rows = []
            slot_index = {term: index for index, term in enumerate(slots)}
            for column, entry in entries:
                if entry["weight"] != label:
                    raise ValueError("A seed has a different scalar highest weight")
                coefficients = [0] * len(slots)
                seen = set()
                for *ids, value in entry["seed"]:
                    term = tuple(ids)
                    if term not in slot_index or term in seen or not value or tuple(sorted(term)) != term:
                        raise ValueError("Invalid or repeated extremal seed coordinate")
                    seen.add(term)
                    coefficients[slot_index[term]] = int(value)
                seed_rows.append(coefficients)
            vectors = fmpz_mat(seed_rows).transpose() if seed_rows else fmpz_mat(len(slots), 0)
            equations_exact = fmpz_mat(positive_rows) if positive_rows else fmpz_mat(0, len(slots))
            if not (equations_exact * vectors).is_zero():
                raise ArithmeticError("An exported seed fails an exact extremal equation")
            dimensions = []
            for prime in (1009, 1013):
                _, full_rank = nmod_mat(full_rows, prime).rref()
                _, plus_rank = nmod_mat(positive_rows, prime).rref()
                _, seed_rank = nmod_mat(seed_rows, prime).rref()
                if len(slots) - full_rank != all_hom:
                    raise ArithmeticError("The complete unexchanged seed equations disagree with the Weyl tensor multiplicity")
                if len(slots) - plus_rank != len(entries) or seed_rank != len(entries):
                    raise ArithmeticError("The symmetric extremal seed list is incomplete or dependent")
                dimensions.append(dict(prime=prime,full_rank=full_rank,symmetric_rank=plus_rank,seed_rank=seed_rank))
            results.append(dict(ghosts=[i,j],weight_slots=len(slots),tensor_multiplicity=all_hom,
                                symmetric_multiplicity=len(entries),exact_equations=len(positive_rows)*len(entries),
                                modular_rank_checks=dimensions))
    if sum(row["symmetric_multiplicity"] for row in results) != len(packet["columns"]):
        raise ArithmeticError("The extremal sectors do not exhaust the exported columns")
    return dict(scalar_character=character_info,blocks=results)


class DualContraction:
    def __init__(self, native, packet, prime=None, kernel=None):
        self.native, self.packet, self.prime = native, packet, prime
        self.width = len(packet["columns"])
        self.zero = Q(0) if prime is None else np.zeros(self.width, dtype=np.int64)
        self.base = {}
        for column, entry in enumerate(packet["columns"]):
            i, j = entry["ghosts"]
            for *ids, coefficient in entry["seed"]:
                monomial = tuple(ids)
                self.add_base(i, j, monomial, column, native.low_sign[5,j] * coefficient, kernel)
                if i != j:
                    factor = native.low_sign[5,i] * native.phases[5,j] / native.phases[5,i]
                    for destination, value in native.reverse(monomial).items():
                        self.add_base(j, i, destination, column, factor * coefficient * value, kernel)
        if prime is None:
            self.base = {key: value for key, value in self.base.items() if value}
        self.highest = {native.weight(mask):(i,mask) for i,mask in enumerate(native.high[5])}
        self.lowest = {native.weight(native.low[5,i]):(i,native.low[5,i]) for i in range(2)}
        self.roots = [(e,f,self.field(g)) for e,f,g in native.root_pairs]
        self.delta = self.rebuild_delta()
        self.evaluate = lru_cache(1000000)(self._evaluate)

    def field(self, value):
        return Q(value) if self.prime is None else mod(value, self.prime)

    def add_base(self, i, j, monomial, column, coefficient, kernel):
        key = (i,j,monomial)
        if self.prime is None:
            if kernel is None:
                raise ValueError("Exact contraction requires a supplied kernel combination")
            add(self.base, key, Q(coefficient) * kernel[column])
        else:
            if key not in self.base:
                self.base[key] = self.zero.copy()
            self.base[key][column] = (self.base[key][column] + mod(coefficient,self.prime)) % self.prime

    @cache
    def factor(self, weight, sign):
        other = tuple(a + sign*b for a,b in zip(weight,self.native.rho2))
        denominator = 90 - self.native.inner(weight, other)
        return self.field(-Q(2)/denominator) if denominator > 0 else self.field(0)

    def reduce(self, value):
        return value if self.prime is None else value % self.prime

    def _evaluate(self, u, v, coordinate):
        native = self.native
        left, right = native.weight(u), native.weight(v)
        if left in self.highest:
            i, high = self.highest[left]
            if u != high:
                return self.zero
            if right in self.lowest:
                j, low = self.lowest[right]
                return self.base.get((i,j,coordinate),self.zero) if v == low else self.zero
            factor = self.factor(right,-1)
            if not factor:
                return self.zero
            value = Q(0) if self.prime is None else self.zero.copy()
            for e,f,g in self.roots:
                for second,x in native.ghost_action(f,v).items():
                    for previous,y in native.scalar_transpose(e,coordinate):
                        value -= self.reduce(g*x*y) * self.evaluate(u,second,previous)
        else:
            factor = self.factor(left,1)
            if not factor:
                return self.zero
            value = Q(0) if self.prime is None else self.zero.copy()
            for e,f,g in self.roots:
                for first,x in native.ghost_action(e,u).items():
                    for second,y in native.ghost_action(f,v).items():
                        value += self.reduce(g*x*y) * self.evaluate(first,second,coordinate)
                    for previous,y in native.scalar_transpose(f,coordinate):
                        value -= self.reduce(g*x*y) * self.evaluate(first,v,previous)
        return self.reduce(self.reduce(value) * factor)

    def rebuild_delta(self):
        native = self.native
        result = [defaultdict(Q) for _ in range(52)]
        raised = [[(a,value) for (i,a),value in native.inverse.items() if i == index] for index in range(52)]
        metric_rows = defaultdict(list)
        for (r,t),value in native.metric.items():
            metric_rows[t].append((r,value))
        for i,j in combinations(range(52),2):
            for output,coefficient in native.bracket[i][j].items():
                for r,g in metric_rows[output]:
                    for a,x in raised[i]:
                        for b,y in raised[j]:
                            result[r][a,b] += coefficient*g*x*y
                            result[r][b,a] -= coefficient*g*x*y
        return result

    def row(self, root, coordinate):
        high = self.native.high[4][0]
        low = self.native.low[4,0]
        result = Q(0) if self.prime is None else self.zero.copy()
        for (a,b),coefficient in self.delta[root].items():
            if not coefficient:
                continue
            u,sign_u = exterior((a,*occupied(high)))
            v,sign_v = exterior((b,*occupied(low)))
            if sign_u and sign_v:
                result += self.field(sign_u*sign_v*coefficient) * self.evaluate(u,v,coordinate)
        return self.reduce(result)


def mixed_review(native, packet, by_weight, exact=True):
    width = len(packet["columns"])
    lookup = {}
    for *coordinate, denominator, values in packet["rows"]:
        coordinate = tuple(coordinate)
        if coordinate in lookup or denominator <= 0 or len(values) != width:
            raise ValueError("Incorrect mixed-row record")
        lookup[coordinate] = (denominator,values)
    coordinates = [(root,*monomial) for root in range(52) for monomial in by_weight[native.weights[root]]]
    if not set(lookup) <= set(coordinates):
        raise ValueError("A recorded row lies outside the full allowed output weights")
    declared = packet["types"][0]
    rational_kernel = declared["rational_kernel"]
    exact_matrix = fmpz_mat([row[-1] for row in packet["rows"]])
    kernel_matrix = fmpz_mat(rational_kernel).transpose()
    if (kernel_matrix.rank() != declared["free"] or
            not (exact_matrix * kernel_matrix).is_zero()):
        raise ArithmeticError("The exported rational nullspace is not a valid full-row kernel")
    records = []
    for prime in (1009,1013):
        checker = DualContraction(native,packet,prime=prime)
        matrix = []
        for position,(root,*monomial) in enumerate(coordinates):
            independent = checker.row(root,tuple(monomial))
            denominator,values = lookup.get((root,*monomial),(1,[0]*width))
            expected = np.asarray([(value % prime)*pow(denominator,-1,prime) % prime for value in values],dtype=np.int64)
            if not np.array_equal(independent,expected):
                raise ArithmeticError(("Independently rebuilt mixed coordinate differs",prime,root,monomial,
                                       independent.tolist(),expected.tolist()))
            matrix.append(independent.tolist())
        reduced,rank = nmod_mat(matrix,prime).rref()
        columns = [next(j for j in range(width) if reduced[i,j]) for i in range(rank)]
        row_matrix = nmod_mat([[line[j] for j in columns] for line in matrix],prime)
        transposed,second_rank = row_matrix.transpose().rref()
        if rank != second_rank:
            raise ArithmeticError("Independent row/column pivot ranks differ")
        selected_rows = [next(j for j in range(len(matrix)) if transposed[i,j]) for i in range(rank)]
        determinant = int(nmod_mat([[matrix[i][j] for j in columns] for i in selected_rows],prime).det())
        if not determinant or rank + declared["free"] != width or rank != declared["rank"]:
            raise ArithmeticError("The independently rebuilt minor and rational kernel do not saturate the dimension")
        records.append(dict(prime=prime,rank=rank,rows=selected_rows,columns=columns,
                            determinant=determinant,complete_output_rows=len(coordinates),
                            rebuilt_coefficients=len(coordinates)*width))
        print("complete modular mixed review",packet["degree"],prime,rank,determinant,len(coordinates),flush=True)
        checker.evaluate.cache_clear()
    exact_checks = []
    if exact:
        for index,kernel in enumerate(rational_kernel):
            checker = DualContraction(native,packet,kernel=kernel)
            for root,*monomial in coordinates:
                value = checker.row(root,tuple(monomial))
                if value:
                    raise ArithmeticError(("Independent exact contraction does not annihilate the claimed kernel",root,monomial,str(value)))
            exact_checks.append(dict(kernel=index,complete_rational_coordinates=len(coordinates),
                                     combined_nonzero_seed_coordinates=len(checker.base)))
            print("independent rational kernel",packet["degree"],index,len(coordinates),flush=True)
            checker.evaluate.cache_clear()
    return dict(modular_reconstruction=records,independent_exact_kernel=exact_checks,
                exported_rational_kernel_checks=exact_matrix.nrows()*len(rational_kernel),
                complete_coordinate_inventory=len(coordinates))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,default=Path(__file__).resolve().parents[2])
    for option in ("native","packet"):
        parser.add_argument("--"+option,type=Path,required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    parser.add_argument("--runtime-out",type=Path)
    parser.add_argument("--skip-exact-kernel",action="store_true")
    args = parser.parse_args()
    start, cpu = perf_counter_ns(), process_time_ns()
    raw = args.packet.read_bytes()
    expanded = gzip.decompress(raw) if args.packet.suffix == ".gz" else raw
    packet = json.loads(expanded)
    if packet["schema"] != "f4-mixed-symmetric26-v1" or packet["scalar"] != "symmetric26":
        raise ValueError("Unexpected symmetric-26 packet")
    native = Native(args.repository.resolve(),args.native.resolve(),packet)
    by_weight = defaultdict(list)
    for monomial in combinations_with_replacement(range(26),packet["degree"]):
        weight = tuple(sum(native.small_weights[i][j] for i in monomial) for j in range(4))
        by_weight[weight].append(monomial)
    seeds = review_seeds(native,packet,by_weight)
    if (seeds["scalar_character"]["dimension"] != native.scalar_inventory["irreducible_colour_dimension"] or
            [row["symmetric_multiplicity"] for row in seeds["blocks"]][::-1] !=
            native.scalar_inventory["invariant_tensor_multiplicities_by_dotted_pair"]):
        raise ArithmeticError("The complete scalar character or channel multiplicities differ from the pinned inventory")
    print("independent seed completeness",packet["degree"],seeds,flush=True)
    mixed = mixed_review(native,packet,by_weight,exact=not args.skip_exact_kernel)
    result = dict(schema="independent-f4-symmetric26-dual-review-v1",degree=packet["degree"],
                  packet_sha256=sha256(raw).hexdigest(),packet_uncompressed_sha256=sha256(expanded).hexdigest(),
                  reviewer_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  native_inputs=native.pins,native_checks=native.native_checks,seeds=seeds,mixed=mixed,
                  scalar_quotient_copies=native.scalar_inventory["remaining_scalar_copies"],
                  accepted_complete_mixed_block=not args.skip_exact_kernel,
                  attribution={"kind":"internal AI review","agent_task":"score_audit"},
                  scope="Complete homogeneous mixed block for the stated scalar irreducible; no full seventh-power second-map decision.",
                  shared_mathematical_inputs=["Pinned native F4 structure constants and invariant form",
                                             "Pinned native 26 representation and invariant cubic",
                                             "Extremal tensor characterization and harmonic Casimir recurrence"],
                  independent_implementation="Direct exterior signs, multiplicity differentiation, transposed scalar coordinates, full Weyl/Freudenthal character, complete extremal matrix ranks, ordered raised bracket and exact kernel contraction; no producer imports.")
    result_bytes = (json.dumps(result,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(result_bytes)
    elif args.verify.read_bytes() != result_bytes:
        raise ArithmeticError("The complete deterministic independent review differs")
    runtime = dict(degree=packet["degree"],elapsed_nanoseconds=perf_counter_ns()-start,cpu_nanoseconds=process_time_ns()-cpu,
                   reviewer_sha256=result["reviewer_sha256"],packet_sha256=result["packet_sha256"],exit_status=0)
    if args.runtime_out:
        args.runtime_out.write_text(json.dumps(runtime,indent=2)+"\n")
    print(json.dumps(dict(degree=packet["degree"],accepted_complete_mixed_block=result["accepted_complete_mixed_block"],
                          elapsed_nanoseconds=runtime["elapsed_nanoseconds"],cpu_nanoseconds=runtime["cpu_nanoseconds"])),flush=True)


if __name__ == "__main__":
    main()
