"""Exact bounded packing reuse above the unchanged checked convolution kernel."""
from collections import OrderedDict
from fractions import Fraction
import ctypes
import time

from source_convolution_native import NativeConvolution, Row, rows


class CachedNativeConvolution(NativeConvolution):
    def __init__(self, relation, library, verify_every_convolution=False, maximum_entries=1024):
        super().__init__(relation, library, verify_every_convolution)
        assert maximum_entries > 0
        self.maximum_entries = maximum_entries
        self.packed_inputs = OrderedDict()
        self.packed_hits = self.packed_misses = self.packed_invalidations = 0
        self.integral_output_entries = 0

    def packed(self, polynomial):
        key = id(polynomial)
        cached = self.packed_inputs.get(key)
        if cached is not None:
            original, snapshot, packed_rows, denominator = cached
            valid = original is polynomial and len(polynomial) == len(snapshot)
            if valid:
                valid = all(term in polynomial and
                            polynomial[term].numerator == numerator and
                            polynomial[term].denominator == divisor
                            for term, numerator, divisor in snapshot)
            if valid:
                self.packed_inputs.move_to_end(key)
                self.packed_hits += 1
                return packed_rows, denominator
            self.packed_invalidations += 1
        self.packed_misses += 1
        packed_rows, denominator = rows(polynomial)
        snapshot = tuple((term, value.numerator, value.denominator)
                         for term, value in polynomial.items())
        # The strong reference prevents address reuse. The separate integer
        # snapshot also detects a changed key set or coefficient value.
        self.packed_inputs[key] = (polynomial, snapshot, packed_rows, denominator)
        self.packed_inputs.move_to_end(key)
        if len(self.packed_inputs) > self.maximum_entries:
            self.packed_inputs.popitem(last=False)
        return packed_rows, denominator

    def __call__(self, left, right):
        started = time.process_time_ns()
        a, a_denominator = self.packed(left)
        b, b_denominator = self.packed(right)
        output = ctypes.POINTER(Row)()
        count = ctypes.c_uint64()
        native_started = time.process_time_ns()
        status = self.library.so19_convolution_evaluate(self.pointer, len(a), a, len(b), b,
                                                        ctypes.byref(output), ctypes.byref(count))
        self.native_processor_ns += time.process_time_ns() - native_started
        if status:
            raise ArithmeticError(self.library.so19_convolution_error().decode())
        denominator = a_denominator * b_denominator
        result = {}
        for index in range(count.value):
            row = output[index]
            coefficient = (int(row.high) << 64) + int(row.low)
            if coefficient % denominator == 0:
                value = coefficient // denominator
                self.integral_output_entries += 1
            else:
                value = Fraction(coefficient, denominator)
            result[row.mask, row.weight, 0, row.bulk] = value
        self.complete_processor_ns += time.process_time_ns() - started
        self.calls += 1
        self.pairs += len(a) * len(b)
        self.output_entries += len(result)
        if self.verify_every_convolution:
            reference_started = time.process_time_ns()
            expected = self.original(left, right)
            self.reference_processor_ns += time.process_time_ns() - reference_started
            if result != expected:
                self.mismatches.append({'convolution': self.calls,
                    'differences': [[term, str(result.get(term, 0)), str(expected.get(term, 0))]
                                    for term in sorted(set(result) | set(expected))
                                    if result.get(term, 0) != expected.get(term, 0)]})
        return result

    def clear_packed_inputs(self):
        self.packed_inputs.clear()

    def statistics(self):
        result = super().statistics()
        result['packed_input_cache'] = {'hits': self.packed_hits, 'misses': self.packed_misses,
                                       'content_invalidations': self.packed_invalidations,
                                       'maximum_entries': self.maximum_entries,
                                       'current_entries': len(self.packed_inputs),
                                       'every_reuse_has_exact_content_check': True,
                                       'entries_retain_strong_references': True}
        result['integral_output_entries'] = self.integral_output_entries
        return result

    def close(self):
        self.clear_packed_inputs()
        super().close()
