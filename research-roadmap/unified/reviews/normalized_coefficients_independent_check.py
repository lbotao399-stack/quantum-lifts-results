"""Literal product checks of the symbolic spectator extraction.

The expected raw/ordered values use the old ordered trace-log recurrence
and multiply each spectator individually. Cartan values multiply every
site individually. No expected value uses a falling-factorial formula.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
import json
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
UNIFORM = ROOT/'algorithms/structural_uniform_20261204'
sys.path.insert(0, str(UNIFORM))
from normalized_coefficients import NormalizedCoefficients
from dressed_relations import DressedRelation, ENCODED_S, ORDERED_S, VAC, core_specs
from cyclic_relations import CyclicDressedRelation
from cartan import quotient_basis, PURE
from orthogonal_glueball_first_pair import PHI, GHOSTS, PfaffianCoefficient
from orthogonal_glueball_second_pair import S
from mixed_incoming import so_canon


def literal(relation, word, mode):
    word = tuple(tuple(trace) for trace in word)
    sign = 1
    if relation.closed:
        pure = ENCODED_S if mode == 'raw' else ORDERED_S
        if pure not in word:
            return Fraction()
        changed = list(word)
        changed.remove(pure)
        word = tuple(changed)
        sign = 1 if mode == 'raw' else -1
    polynomial = VAC
    local = relation.trace if mode == 'raw' else relation.commuting_log
    for trace in word:
        polynomial = relation.mul(polynomial, local(trace))
    return Fraction(sign * relation.finish(polynomial),
                    prod(factorial(n) for n in Counter(word).values()))


def main():
    started = time.monotonic()
    specs = core_specs()
    basis = quotient_basis((4,4,2,2,2))
    selected_basis = [basis[i] for i in (0,1,2,17,111,256)]
    dual = json.loads((UNIFORM/'symbolic-dual.json').read_text())
    raw_cores = []
    seen = set()
    for row in dual['second_adjoint']:
        core = tuple(tuple((a,b,tuple(t)) for a,b,t in trace) for trace in row['core'])
        key = (sum(map(len,core)),len(core))
        if key not in seen:
            seen.add(key)
            raw_cores.append((core,-row['spectator_exponent'][1]))
    assert raw_cores
    records = []
    total = 0
    for index in (1,9,18,27,36,45,54,55):
        symbolic = NormalizedCoefficients(specs[index])
        for power in (6,7,8):
            native = DressedRelation(power,specs[index])
            sites = CyclicDressedRelation(power,specs[index])
            counts = Counter()
            for anchor_word in selected_basis:
                word = tuple(sorted(anchor_word+(PURE,)*(power-6),key=lambda v:(sum(v),v)))
                for mode, bulk in (('ordered',2),('cartan',-4)):
                    value = symbolic.coefficient(anchor_word,6,mode)
                    got = Fraction(str(value(power)))
                    expected = (literal(native,word,mode) if mode=='ordered' else sites.cartan(word))
                    expected *= (Fraction(factorial(power-6),bulk**(power-6))
                                 if mode=='ordered' else Fraction(1,bulk**(power-6)))
                    assert got==expected,(index,power,mode,word,got,expected)
                    counts[mode]+=1
            for core,offset in raw_cores:
                base_word=core+(S,)*(6-offset)
                actual_word=core+(S,)*(power-offset)
                encoded_base=tuple(tuple((PHI+GHOSTS).index(letter) for letter in trace) for trace in base_word)
                encoded_actual=tuple(tuple((PHI+GHOSTS).index(letter) for letter in trace) for trace in actual_word)
                got=Fraction(str(symbolic.coefficient(encoded_base,6,'raw')(power)))
                expected=literal(native,encoded_actual,'raw')*Fraction(factorial(power-6),(-2)**(power-6))
                assert got==expected,(index,power,'raw',got,expected)
                counts['raw']+=1
            total+=sum(counts.values())
            records.append({'core_index':index,'power':power,'literal_checks':dict(counts)})
            native.clear();sites.clear()
        symbolic.clear()
    # Three source cores, including a degree-four core absent at p6.
    # The expected coefficients use the separately implemented original
    # PfaffianCoefficient trace-log oracle and literal trace products.
    plus,minus=GHOSTS
    source_cases=[((PHI,PHI,PHI),3),((PHI*3,),3),
                  ((PHI,(PHI[0],PHI[0],plus,minus,plus,minus),
                    (PHI[1],PHI[1],plus,minus),
                    (PHI[2],PHI[2],plus,minus)),7)]
    source_records=[]
    symbolic=NormalizedCoefficients(source=True)
    for raw,offset in source_cases:
        sign,core=so_canon(raw)
        assert sign
        anchor=max(6,offset)
        anchor_word=core+(S,)*(anchor-offset)
        encoded_word=tuple(tuple((PHI+GHOSTS).index(letter) for letter in trace)
                           for trace in anchor_word)
        polynomial=symbolic.coefficient(encoded_word,anchor,'raw')
        checks=[]
        if offset==7:
            assert polynomial.degree()==4 and not polynomial(6)
            checks.append({'power':6,'value':'0','reason':'Exact absent-core falling-factorial zero'})
            total+=1
        for power in range(anchor,9):
            original=PfaffianCoefficient(3,power-6)
            expected=original.coefficient(core+(S,)*(power-offset))*Fraction(factorial(power-6),(-2)**(power-6))
            assert Fraction(str(polynomial(power)))==expected
            checks.append({'power':power,'value':str(expected)})
            total+=1
        source_records.append({'core':core,'spectator_offset':offset,
                               'polynomial_coefficients':[str(c) for c in polynomial.coeffs()],
                               'checks':checks})
    symbolic.clear()
    result={'status':'passed','total_literal_coefficient_checks':total,
            'records':records,'scope':'All eight path types, the lower endpoint and two higher published powers, all three coefficient conventions; this is not a complete task replay.',
            'source_checks':source_records,
            'expected_raw_ordered_method':'Original trace-log recurrence, literal product of every pure factor, original final multitrace factorial.',
            'expected_cartan_method':'Original separate Cartan site at every factor, literal full product and explicit closed-S sum.',
            'normalized_source_sha256':sha256((UNIFORM/'normalized_coefficients.py').read_bytes()).hexdigest(),
            'check_source_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'wall_seconds':time.monotonic()-started}
    destination=Path(__file__).with_name('2026-12-04-normalized-coefficients-check.json')
    destination.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':'passed','checks':total,'seconds':result['wall_seconds']}),flush=True)


if __name__=='__main__':
    main()
