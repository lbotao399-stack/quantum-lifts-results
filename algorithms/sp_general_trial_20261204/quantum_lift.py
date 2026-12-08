"""Complete finite-charge lift equations, retaining homogeneous freedoms.

All vector lists are columns in the existing finite native bases.  Only
complete classical cohomology replaces exact homogeneous corrections; the
omitted boundary freedom has the explicit Q(hbar^k B) reconstruction stated
in quantum_method.md.  No candidate, rank or target-specific answer occurs
in this module.  Positive higher kernels are excluded only by charge/excess
proofs, otherwise an unavailable native kernel raises NotImplementedError.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

from exact_linear import (ExactSpan, add_scaled, apply, cohomology, export_record,
                          export_vectors, kernel, pairing)
from native_space import NativeSpace, native
from quantum_native import NativeQuantum, bare_order_bound, correction_profile, shifted


def shifted_back(weight, length, order):
    """Every incoming order, in the same native charge convention."""
    return (weight[0] - order, weight[1] - order,
            *(value + order for value in weight[2:])), length - 1 + order


def profile_name(weight, length):
    return '_'.join(map(str, weight)) + '_L' + str(length)


@dataclass
class ClassicalNode:
    space: object
    before: object
    after: object
    incoming: list
    outgoing: list
    cohomology: dict
    boundary_span: object = None
    formal_cohomology: object = None
    fortuity: object = None

    def split_closed(self, vector):
        """Return complete H coordinates and an explicit Q0 primitive."""
        assert not apply(self.outgoing, vector), 'A residual is not classically closed'
        classes = {i: value for i, dual in enumerate(self.cohomology['duals'])
                   if (value := pairing(dual, vector))}
        residual = dict(vector)
        add_scaled(residual, apply(self.cohomology['representatives'], classes), -1)
        if not residual:
            return classes, {}
        if self.boundary_span is None:
            self.boundary_span = ExactSpan()
            indices = self.cohomology.get('boundary_source_indices', range(len(self.incoming)))
            for index in indices:
                self.boundary_span.append(self.incoming[index], index)
            assert len(self.boundary_span.selected) == self.cohomology['incoming_rank']
        primitive = self.boundary_span.express(residual)
        assert apply(self.incoming, primitive) == residual
        return classes, primitive


class CompleteProvider:
    """Cache each complete space and Q0 map once; no archived data is read."""
    def __init__(self, rank, workdir, checkpoint=None, space_factory=NativeSpace,
                 cohomology_method='identity', kernel_source=None):
        self.rank, self.workdir = rank, Path(workdir).resolve()
        self.workdir.mkdir(parents=True, exist_ok=True)
        assert not any(self.workdir.iterdir()), 'Fresh generic quantum construction required'
        assert cohomology_method in ('direct', 'identity')
        self.cohomology_method = cohomology_method
        self.quantum = NativeQuantum(rank, self.workdir, kernel_source)
        self.spaces, self.maps, self.nodes = {}, {}, {}
        self.formal_maps = {}
        self.checkpoint = checkpoint
        self.space_factory = space_factory
        self.queries = []

    def space(self, weight, length):
        weight = tuple(weight)
        key = weight, length
        if key not in self.spaces:
            assert len(weight) == 5 and min(weight) >= 0
            if not self.space_factory.full_weight_space:
                assert weight[0] >= weight[1] and weight[2] >= weight[3] >= weight[4]
            if length < 1:
                raise NotImplementedError('Vacuum endpoint requires an explicit constant-space adapter')
            directory = self.workdir / 'spaces' / profile_name(weight, length)
            directory.mkdir(parents=True, exist_ok=True)
            self.spaces[key] = self.space_factory(self.rank, weight, length, directory, self.checkpoint)
            native.save_json(directory / 'space.json.gz', self.spaces[key].export())
        return self.spaces[key]

    def differential(self, weight, length):
        key = tuple(weight), length
        if key not in self.maps:
            source, target = self.space(weight, length), self.space(weight, length + 1)
            images = [native.q(row) for row in source.rows]
            formal = [target.formal_coordinates(row) for row in images]
            quotient = [apply(target.projection, vector) for vector in formal]
            assert all(not apply(quotient, relation) for relation in source.relations)
            finite = [quotient[index] for index in source.basis_indices]
            assert all(apply(finite, source.projection[index]) == quotient[index]
                       for index in range(source.formal_dimension))
            assert all(not native.q(row) for row in images)
            self.maps[key] = finite
            self.formal_maps[key] = formal
            native.save_json(self.workdir / 'spaces' / profile_name(weight, length) / 'Q0.json.gz', {
                'formal': export_vectors(formal), 'finite': export_vectors(finite),
                'all_source_relations_verified': True,
                'native_images': native.export_rows(images)})
        return self.maps[key]

    def node(self, weight, length):
        key = tuple(weight), length
        if key not in self.nodes:
            if length < 2:
                raise NotImplementedError('Short endpoint must be proved empty or supplied completely')
            space = self.space(weight, length)
            before, after = self.space(weight, length - 1), self.space(weight, length + 1)
            incoming, outgoing = self.differential(weight, length - 1), self.differential(weight, length)
            formal_h = cohomology(self.formal_maps[(tuple(weight), length - 1)],
                                  self.formal_maps[key], space.formal_dimension, after.formal_dimension)
            if self.cohomology_method == 'identity':
                from identity_cohomology import cohomology_from_spaces
                result = cohomology_from_spaces(before, space, after,
                    formal_maps=[self.formal_maps[(tuple(weight), length - 1)], self.formal_maps[key]],
                    finite_maps=[incoming, outgoing], formal_h=formal_h)
                h, fortuity = result['finite_cohomology'], result['fortuity']
            else:
                from exact_linear import quotient_by_formal
                h = cohomology(incoming, outgoing, space.dimension, after.dimension)
                fortuity = quotient_by_formal(h, formal_h, space.projection)
            self.nodes[key] = ClassicalNode(space, before, after, incoming, outgoing, h,
                                            formal_cohomology=formal_h, fortuity=fortuity)
            native.save_json(self.workdir / 'spaces' / profile_name(weight, length) / 'cohomology.json.gz',
                             {'formal': export_record(formal_h), 'finite': export_record(h),
                              'fortuity': export_record(fortuity)})
        return self.nodes[key]

    def adopt_current_run(self, result):
        """Reuse a source-generated, independently verified result from this run.

        The driver supplies live objects it just constructed, never an old
        archived sector.  The full quantum checker still verifies these
        adopted spaces/maps and all native classical certificates.
        """
        assert result['verification']['passed']
        receipt = result['receipt']
        assert receipt['rank'] == self.rank and not receipt['full_weight_space']
        weight, length = tuple(receipt['weight']), receipt['length']
        assert not any(key[0] == weight for key in self.spaces)
        for degree_length, space in result['spaces'].items():
            key = weight, degree_length
            self.spaces[key] = space
            directory = self.workdir / 'spaces' / profile_name(*key)
            directory.mkdir(parents=True, exist_ok=True)
            native.save_json(directory / 'space.json.gz', space.export())
        for degree_length, formal in result['formal_maps'].items():
            key = weight, degree_length
            self.formal_maps[key] = formal
            self.maps[key] = result['finite_maps'][degree_length]
            native.save_json(self.workdir / 'spaces' / profile_name(*key) / 'Q0.json.gz',
                {'formal': export_vectors(formal), 'finite': export_vectors(self.maps[key]),
                 'adopted_verified_current_run': True})
        key = weight, length
        self.nodes[key] = ClassicalNode(self.spaces[key], self.spaces[(weight, length - 1)],
            self.spaces[(weight, length + 1)], self.maps[(weight, length - 1)], self.maps[key],
            result['finite_cohomology'], formal_cohomology=result['formal_cohomology'],
            fortuity=result['fortuity'])
        native.save_json(self.workdir / 'spaces' / profile_name(*key) / 'cohomology.json.gz',
            {'formal': export_record(result['formal_cohomology']),
             'finite': export_record(result['finite_cohomology']),
             'fortuity': export_record(result['fortuity'])})

    def action(self, source, vector, order):
        weight, length = shifted(source.weight, source.length, order)
        polynomial = native.combine(source.finite_rows, vector)
        image = self.quantum.action(polynomial, order)
        if min(weight) < 0:
            assert not image
            return {}
        target = self.space(weight, length)
        coordinates = target.project(image)
        # This complete quotient conversion verifies every output coordinate.
        # Native Qr is a polynomial differential operator on the defining
        # matrices, so finite-colour identities are an invariant kernel.
        self.queries.append({'source': profile_name(source.weight, source.length),
            'target': profile_name(weight, length), 'order': order,
            'source_coordinates': export_vectors([vector])[0],
            'target_coordinates': export_vectors([coordinates])[0],
            'literal_image_sha256': sha256(json.dumps(native.export_rows([image]),
                sort_keys=True, separators=(',', ':')).encode()).hexdigest()})
        return coordinates


class LiftFamily:
    """All corrections through an order, with the entire affine freedom."""
    def __init__(self, provider, weight, length, representatives=None):
        self.provider, self.weight, self.length = provider, tuple(weight), length
        self.initial = provider.node(weight, length)
        if representatives is None:
            representatives = self.initial.cohomology['representatives']
        self.initial_representatives = [dict(row) for row in representatives]
        assert all(not apply(self.initial.outgoing, row) for row in representatives)
        self.cochains = {0: [dict(row) for row in representatives]}
        self.leading = [{i: Fraction(1)} for i in range(len(representatives))]
        self.records = []

    @property
    def parameters(self):
        return len(self.leading)

    def residual(self, order):
        assert order >= 1 and set(self.cochains) == set(range(order))
        weight, correction_length = correction_profile(self.weight, self.length, order)
        target = self.provider.node(weight, correction_length + 1)
        values = [{} for _ in range(self.parameters)]
        for previous in range(order):
            source_weight, source_length = correction_profile(self.weight, self.length, previous)
            source = self.provider.space(source_weight, source_length)
            direct_order = order - previous
            if direct_order > bare_order_bound(source_weight, source_length):
                continue
            for index, vector in enumerate(self.cochains[previous]):
                if vector:
                    add_scaled(values[index], self.provider.action(source, vector, direct_order), 1)
        classes, primitives = [], []
        for value in values:
            h, primitive = target.split_closed(value)
            classes.append(h)
            primitives.append(primitive)
        return target, values, classes, primitives

    def extend(self, order):
        target, values, obstruction, primitives = self.residual(order)
        admissible, certificate = kernel(obstruction, target.cohomology['dimension'])
        old_leading = [dict(value) for value in self.leading]
        old_count = self.parameters
        for previous in self.cochains:
            self.cochains[previous] = [apply(self.cochains[previous], vector) for vector in admissible]
        self.leading = [apply(self.leading, vector) for vector in admissible]
        self.cochains[order] = []
        for vector in admissible:
            primitive = apply(primitives, vector)
            correction = {i: -value for i, value in primitive.items()}
            assert apply(target.incoming, correction) == {i: -value for i, value in apply(values, vector).items()}
            self.cochains[order].append(correction)
        weight, length = correction_profile(self.weight, self.length, order)
        correction_node = self.provider.node(weight, length)
        homogeneous = correction_node.cohomology['representatives']
        for previous in self.cochains:
            self.cochains[previous].extend([dict(row) for row in homogeneous]
                                          if previous == order else [{} for _ in homogeneous])
        self.leading.extend({} for _ in homogeneous)
        record = {'order': order, 'old_parameters': old_count,
            'old_leading': export_vectors(old_leading),
            'complete_obstruction': export_vectors(obstruction),
            'target_cohomology_dimension': target.cohomology['dimension'],
            'admissible_kernel': export_vectors(admissible), 'kernel_certificate': certificate,
            'boundary_primitives': export_vectors(primitives),
            'new_complete_homogeneous_cohomology_dimension': len(homogeneous),
            'parameters_after_extension': self.parameters,
            'new_leading': export_vectors(self.leading),
            'all_exact_homogeneous_freedom': 'Explicit triangular Q(hbar^order B) gauge reconstruction; no obstruction is discarded.'}
        self.records.append(record)
        return record

    def exported(self):
        return {'weight': self.weight, 'length': self.length,
                'initial_representatives': export_vectors(self.initial_representatives),
                'leading': export_vectors(self.leading),
                'cochains': {str(k): export_vectors(v) for k, v in self.cochains.items()},
                'stages': self.records}


def all_outgoing(provider, weight, length):
    """Complete allowed correction family, not a chosen chain of corrections."""
    family = LiftFamily(provider, weight, length)
    maximum = min(weight[2:])
    for order in range(1, maximum + 1):
        family.extend(order)
    # Every remaining direct fan would require a negative flavour charge.
    for previous in family.cochains:
        source_weight, _ = correction_profile(weight, length, previous)
        assert min(source_weight[2:]) == maximum - previous
    return family


def all_incoming(provider, weight, length, maximum_order=None):
    """Every source order and every lower-page correction freedom."""
    target = provider.node(weight, length)
    images, records = [], []
    maximum = min(weight[:2]) if maximum_order is None else min(min(weight[:2]), maximum_order)
    for order in range(1, maximum + 1):
        source_weight, source_length = shifted_back(weight, length, order)
        family = LiftFamily(provider, source_weight, source_length)
        for previous in range(1, order):
            family.extend(previous)
        reached, values, obstruction, primitives = family.residual(order)
        assert reached is target
        images.extend(obstruction)
        records.append({'incoming_order': order, 'complete_source_family': family.exported(),
                        'leading_target_images': export_vectors(obstruction),
                        'target_boundary_primitives': export_vectors(primitives)})
    return images, records


def decide(provider, weight, length, output_prefix='quantum'):
    """Complete associated-leading all-order quotient for this native block.

    Every direct Qr that can act is implemented or proved absent.  All lower
    incoming source cohomologies and homogeneous corrections are generated;
    an unavailable space/kernel raises rather than silently returning zero.
    """
    outgoing = all_outgoing(provider, weight, length)
    incoming, incoming_records = all_incoming(provider, weight, length)
    dimension = outgoing.initial.cohomology['dimension']
    surviving = ExactSpan()
    for index, vector in enumerate(outgoing.leading):
        surviving.append(vector, index)
    basis = [outgoing.leading[index] for index in surviving.selected]
    transpose = [{j: row[i] for j, row in enumerate(basis) if i in row}
                 for i in range(dimension)]
    annihilator, proof = kernel(transpose, len(basis))
    outgoing_equations = [{j: row[i] for j, row in enumerate(annihilator) if i in row}
                          for i in range(dimension)]
    assert all(not apply(outgoing_equations, row) for row in basis)
    assert all(not apply(outgoing_equations, row) for row in incoming), 'A full incoming boundary failed closure'
    result = cohomology(incoming, outgoing_equations, dimension, len(annihilator))
    completions = []
    for representative in result['representatives']:
        coefficients = surviving.express(representative)
        completions.append({str(order): apply(columns, coefficients)
                            for order, columns in outgoing.cochains.items()})
    record = {'group': 'Sp', 'rank': provider.rank, 'weight': tuple(weight), 'length': length,
        'classical_cohomology_dimension': dimension,
        'all_order_leading_dimension': result['dimension'],
        'outgoing_survivor_dimension': len(basis),
        'all_incoming_image_rank': result['incoming_rank'],
        'outgoing_charge_cutoff': min(weight[2:]), 'incoming_charge_cutoff': min(weight[:2]),
        'all_outgoing_corrections': outgoing.exported(), 'all_incoming_sources': incoming_records,
        'survivor_annihilator': export_vectors(annihilator), 'annihilator_kernel_certificate': proof,
        'all_order_quotient': export_record(result),
        'complete_quantum_representatives': [{order: export_vectors([value])[0]
                                             for order, value in row.items()} for row in completions],
        'all_homogeneous_nonexact_corrections_retained': True,
        'all_exact_corrections_reconstructible': True,
        'quantum_odd_Ward_transport_used': False,
        'physical_or_instanton_claim': False}
    assert Path(output_prefix).name == output_prefix
    native.save_json(provider.workdir / (output_prefix + '-result.json.gz'), record)
    native.save_json(provider.workdir / (output_prefix + '-native-queries.json.gz'), provider.queries)
    return record
