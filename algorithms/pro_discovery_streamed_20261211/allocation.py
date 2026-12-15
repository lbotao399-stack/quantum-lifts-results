"""Explicit allocation admission and cooperative cancellation for preparation.

These checks bound declared work buffers.  A process controller must still
enforce aggregate memory, processor time, elapsed time and disk consumption.
"""
from dataclasses import dataclass, field
from pathlib import Path
import signal
import sys
import time


class Cancelled(RuntimeError):
    pass


class AllocationRefused(MemoryError):
    pass


@dataclass
class AllocationPolicy:
    buffer_bytes: int = 64 * 2**20
    sparse_bytes: int = 128 * 2**20
    disk_bytes: int = 2 * 2**30
    maximum_integer_bits: int = 65536
    cancelled: bool = False
    peak_admitted_buffer_bytes: int = 0
    peak_checked_sparse_bytes: int = 0
    admissions: list = field(default_factory=list)
    checks: int = 0

    def install_signals(self):
        def request(signum, frame):
            self.cancelled = True
        signal.signal(signal.SIGTERM, request)
        signal.signal(signal.SIGINT, request)

    def check(self):
        self.checks += 1
        if self.cancelled:
            raise Cancelled("Cooperative cancellation requested; partial artifacts are retained")

    def dense(self, rows, columns, item_bytes, purpose):
        self.check()
        if min(rows, columns, item_bytes) < 0:
            raise ValueError("Negative allocation extent")
        required = rows * columns * item_bytes
        if required > self.buffer_bytes:
            raise AllocationRefused(
                f"{purpose}: {rows}*{columns}*{item_bytes}={required} bytes "
                f"exceeds the declared {self.buffer_bytes}-byte buffer limit")
        self.peak_admitted_buffer_bytes = max(self.peak_admitted_buffer_bytes, required)
        if len(self.admissions) < 128:
            self.admissions.append(dict(purpose=purpose, rows=rows, columns=columns,
                                        item_bytes=item_bytes, bytes=required))
        return required

    def sparse(self, row, purpose):
        self.check()
        # Count the current dictionary and its actual integer/Fraction objects.
        # Counting shared objects repeatedly is conservative for this row.
        size = sys.getsizeof(row)
        for key, value in row.items():
            size += sys.getsizeof(key) + sys.getsizeof(value)
            if hasattr(value, "numerator"):
                size += sys.getsizeof(value.numerator) + sys.getsizeof(value.denominator)
                bits = max(abs(int(value.numerator)).bit_length(), int(value.denominator).bit_length())
            else:
                bits = abs(int(value)).bit_length()
            if bits > self.maximum_integer_bits:
                raise AllocationRefused(f"{purpose}: an exact coefficient exceeds the declared bit limit")
        self.peak_checked_sparse_bytes = max(self.peak_checked_sparse_bytes, size)
        if size > self.sparse_bytes:
            raise AllocationRefused(f"{purpose}: actual row storage {size} exceeds {self.sparse_bytes} bytes")
        return size

    def disk(self, directory, additional=0):
        self.check()
        used = sum(path.stat().st_size for path in Path(directory).rglob("*") if path.is_file())
        if used + additional > self.disk_bytes:
            raise AllocationRefused(f"Artifact disk admission {used}+{additional} exceeds {self.disk_bytes} bytes")
        return used

    def report(self):
        return dict(buffer_limit_bytes=self.buffer_bytes, sparse_row_limit_bytes=self.sparse_bytes,
                    disk_limit_bytes=self.disk_bytes, maximum_integer_bits=self.maximum_integer_bits,
                    peak_admitted_buffer_bytes=self.peak_admitted_buffer_bytes,
                    peak_checked_sparse_bytes=self.peak_checked_sparse_bytes,
                    checks=self.checks, admissions=self.admissions,
                    scope="Actual declared buffer extents and checked sparse rows; not an aggregate process-memory bound")


def raw_word_admission(policy, maximum_terms, length):
    # An intentionally conservative admission for the single raw contraction
    # returned by the inherited generator.  No full basis is held in memory.
    tuple_unit = sys.getsizeof(()) + (length + 1) * sys.getsizeof((None,))
    per_term = 512 + 8 * tuple_unit
    policy.dense(maximum_terms, per_term, 1, "one raw invariant contraction upper storage admission")


def stamp():
    return dict(monotonic_ns=time.monotonic_ns(), processor_ns=time.process_time_ns())
