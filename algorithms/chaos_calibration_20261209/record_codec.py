"""Lossless bounded records; no spectrum or reference input is generated here."""
import base64
import copy
import gzip
import hashlib
import json
import os
from pathlib import Path
import struct

MAXIMUM_RECORD_BYTES = 7680
MAXIMUM_GZIP_OVERHEAD_PER_RECORD = 64
CHUNK_RECORDS = 256


def binary64(values):
    if len(values) != 128:
        raise ValueError("Every spectrum and interval array must contain all 128 levels")
    return base64.b64encode(struct.pack("<128d", *values)).decode("ascii")


def pack_record(record):
    packed = copy.deepcopy(record)
    packed["record_encoding"] = "complete-reference-record-binary64-v1"
    packed["eigenvalues_binary64_le"] = binary64(
        [float.fromhex(value) for value in packed.pop("eigenvalues_hex")])
    certificate = packed["certificate"]
    for field in ("lower", "upper"):
        certificate[field + "_binary64_le"] = binary64(certificate.pop(field))
    metadata = packed["input_metadata"]
    if record["reference"] == "poisson":
        levels = metadata.pop("original_level_integers")
        signs = metadata.pop("householder_signs")
        if len(levels) != 128 or not all(type(value) is int and 0 <= value < 2 ** 40 for value in levels):
            raise ValueError("Invalid complete structured level list")
        if len(signs) != 4 or any(len(row) != 128 for row in signs):
            raise ValueError("Missing Householder signs")
        flat = [value for row in signs for value in row]
        if any(type(value) is not int or value not in (-1, 1) for value in flat):
            raise ValueError("Invalid Householder sign")
        bitset = sum((value == 1) << index for index, value in enumerate(flat))
        metadata["original_level_integers_u40_le"] = base64.b64encode(
            b"".join(value.to_bytes(5, "little") for value in levels)).decode("ascii")
        metadata["householder_sign_bits_le"] = base64.b64encode(bitset.to_bytes(64, "little")).decode("ascii")
    raw = json.dumps(packed, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii") + b"\n"
    if len(raw) > MAXIMUM_RECORD_BYTES:
        raise ValueError("A complete record exceeds the registered storage bound; no field may be discarded")
    return raw


class ChunkWriter:
    def __init__(self, output, kind, first, last):
        self.output = Path(output)
        self.relative = "records/" + kind + "-" + str(first).zfill(5) + "-" + str(last).zfill(5) + ".jsonl.gz"
        self.final_path = self.output / self.relative
        self.partial_path = self.final_path.with_name(self.final_path.name + ".partial")
        self.partial_path.parent.mkdir(parents=True, exist_ok=True)
        self.file = self.partial_path.open("xb")
        self.compressor = gzip.GzipFile(filename="", mode="wb", fileobj=self.file, mtime=0, compresslevel=6)
        self.kind, self.first, self.last = kind, first, last
        self.count = 0
        self.uncompressed_bytes = 0
        self.uncompressed_hash = hashlib.sha256()
        self.closed = False

    def append(self, record):
        if record["reference"] != self.kind or record["index"] != self.first + self.count:
            raise ValueError("A record is missing, duplicated or out of order")
        raw = pack_record(record)
        self.compressor.write(raw)
        self.compressor.flush()
        self.file.flush()
        os.fsync(self.file.fileno())
        self.count += 1
        self.uncompressed_bytes += len(raw)
        self.uncompressed_hash.update(raw)
        if self.file.tell() > self.count * (MAXIMUM_RECORD_BYTES + MAXIMUM_GZIP_OVERHEAD_PER_RECORD) + 64:
            raise ValueError("Compressed record storage exceeds its registered bound")

    def close_partial(self):
        if not self.closed:
            self.compressor.close()
            self.file.flush()
            os.fsync(self.file.fileno())
            self.file.close()
            self.closed = True

    def finish(self):
        self.close_partial()
        if self.count != self.last - self.first + 1:
            raise ValueError("Cannot mark an incomplete chunk complete")
        raw = self.partial_path.read_bytes()
        if len(raw) > self.count * (MAXIMUM_RECORD_BYTES + MAXIMUM_GZIP_OVERHEAD_PER_RECORD) + 64:
            raise ValueError("Closed gzip chunk exceeds its registered bound")
        self.partial_path.rename(self.final_path)
        return {
            "path": self.relative, "reference": self.kind, "first_index": self.first,
            "last_index": self.last, "records": self.count, "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "uncompressed_bytes": self.uncompressed_bytes,
            "uncompressed_sha256": self.uncompressed_hash.hexdigest(),
        }
