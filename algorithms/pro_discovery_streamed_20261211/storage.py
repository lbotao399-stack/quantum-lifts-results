"""Disk-backed exact sparse vectors and native trace-word identifiers."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import zlib

from allocation import raw_word_admission


def compact(value):
    return json.dumps(value, separators=(",", ":"), ensure_ascii=True).encode()


def decode_word(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in word)


def row_bytes(row):
    return compact([[int(key), str(value)] for key, value in sorted(row.items()) if value])


def row_hash(row):
    return sha256(row_bytes(row)).hexdigest()


class Store:
    def __init__(self, path, policy, readonly=False):
        self.path = Path(path)
        self.policy = policy
        self.readonly = readonly
        if readonly:
            self.db = sqlite3.connect(f"file:{self.path.resolve()}?mode=ro", uri=True)
        else:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self.db = sqlite3.connect(self.path)
        self.db.execute("PRAGMA cache_size=-8192")
        self.db.execute("PRAGMA mmap_size=0")
        # The enclosing controller places SQLITE_TMPDIR/TMPDIR/TMP/TEMP in
        # its accounted per-stage directory. SQLite must not redirect it.
        self.db.execute("PRAGMA temp_store=FILE")
        self.db.enable_load_extension(False)
        self.db.set_authorizer(self._authorize)
        if not readonly:
            self.db.execute("PRAGMA journal_mode=DELETE")
            self.db.execute("CREATE TABLE IF NOT EXISTS vectors(kind TEXT, number INTEGER, payload BLOB, raw_bytes INTEGER, digest TEXT, metadata TEXT, PRIMARY KEY(kind,number))")
            self.db.execute("CREATE TABLE IF NOT EXISTS words(number INTEGER PRIMARY KEY, encoded TEXT UNIQUE NOT NULL)")
            self.db.execute("CREATE TABLE IF NOT EXISTS metadata(key TEXT PRIMARY KEY, value TEXT)")
            self.db.commit()

    @staticmethod
    def _authorize(operation, first, second, database, origin):
        if operation in (sqlite3.SQLITE_ATTACH, sqlite3.SQLITE_DETACH):
            return sqlite3.SQLITE_DENY
        if operation == sqlite3.SQLITE_PRAGMA:
            name = (first or "").lower()
            if name in ("temp_store_directory", "data_store_directory") or (name == "temp_store" and second is not None):
                return sqlite3.SQLITE_DENY
        if operation == sqlite3.SQLITE_FUNCTION and "load_extension" in ((first or "").lower(), (second or "").lower()):
            return sqlite3.SQLITE_DENY
        return sqlite3.SQLITE_OK

    def close(self):
        self.db.close()

    def put(self, kind, number, row, metadata=None):
        if self.readonly:
            raise ValueError("Read-only vector store")
        self.policy.sparse(row, f"{kind} vector")
        # Decimal digit counts are bounded above by binary bit counts. Admit
        # the serialization before constructing its full intermediate string.
        upper = 2 + sum(abs(int(key)).bit_length() + abs(int(value.numerator)).bit_length()
                        + int(value.denominator).bit_length() + 32
                        for key, value in row.items())
        self.policy.dense(1, upper, 1, f"{kind} serialization upper bound")
        raw = row_bytes(row)
        self.policy.dense(1, len(raw), 1, f"{kind} serialization")
        packed = zlib.compress(raw, 1)
        self.policy.disk(self.path.parent, len(packed) + 8192)
        self.db.execute("INSERT INTO vectors VALUES(?,?,?,?,?,?)", (
            kind, number, packed, len(raw), sha256(raw).hexdigest(), compact(metadata or {}).decode()))
        self.db.commit()

    def get(self, kind, number, rational=False):
        found = self.db.execute("SELECT length(payload),raw_bytes,digest,length(metadata) FROM vectors WHERE kind=? AND number=?", (kind, number)).fetchone()
        if found is None:
            raise KeyError((kind, number))
        self.policy.dense(1, found[0], 1, f"{kind} compressed payload fetch")
        self.policy.dense(1, found[1], 1, f"{kind} deserialization")
        self.policy.dense(1, found[3], 1, f"{kind} metadata fetch")
        packed, metadata = self.db.execute("SELECT payload,metadata FROM vectors WHERE kind=? AND number=?", (kind, number)).fetchone()
        decompressor = zlib.decompressobj()
        raw = decompressor.decompress(packed, found[1]+1)
        if len(raw) != found[1] or not decompressor.eof or decompressor.unused_data or decompressor.unconsumed_tail or sha256(raw).hexdigest() != found[2]:
            raise ArithmeticError("An exact vector payload changed")
        pairs = json.loads(raw)
        if len({int(key) for key, _ in pairs}) != len(pairs):
            raise ArithmeticError("Duplicate sparse coordinates")
        cast = Fraction if rational else int
        row = {int(key): cast(value) for key, value in pairs}
        if not all(row.values()):
            raise ArithmeticError("Stored sparse vectors must omit exact zeros")
        self.policy.sparse(row, f"{kind} reconstructed vector")
        return row, json.loads(metadata)

    def numbers(self, kind):
        return [row[0] for row in self.db.execute("SELECT number FROM vectors WHERE kind=? ORDER BY number", (kind,))]

    def count(self, kind):
        return self.db.execute("SELECT count(*) FROM vectors WHERE kind=?", (kind,)).fetchone()[0]

    def word_id(self, word):
        encoded = compact(word).decode()
        row = self.db.execute("SELECT number FROM words WHERE encoded=?", (encoded,)).fetchone()
        if row is not None:
            return row[0]
        if self.readonly:
            raise KeyError("Native word absent from read-only store")
        row = self.db.execute("INSERT INTO words(encoded) VALUES(?)", (encoded,))
        return row.lastrowid

    def word(self, number):
        row = self.db.execute("SELECT encoded FROM words WHERE number=?", (number,)).fetchone()
        if row is None:
            raise KeyError(number)
        return decode_word(json.loads(row[0]))

    def expression(self, kind, number):
        row, metadata = self.get(kind, number)
        if row:
            first = self.word(next(iter(row)))
            raw_word_admission(self.policy, len(row), sum(map(len, first)))
        return {self.word(key): value for key, value in row.items()}, metadata

    def expression_ids(self, expression):
        return {self.word_id(word): value for word, value in sorted(expression.items()) if value}

    def set_metadata(self, key, value):
        self.db.execute("INSERT OR REPLACE INTO metadata VALUES(?,?)", (key, compact(value).decode()))
        self.db.commit()

    def metadata(self, key):
        row = self.db.execute("SELECT value FROM metadata WHERE key=?", (key,)).fetchone()
        if row is None:
            raise KeyError(key)
        return json.loads(row[0])
