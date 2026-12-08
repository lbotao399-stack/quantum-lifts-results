"""Process CPU nanoseconds for nonoverlapping stages of the two-impurity calculation."""
from collections import Counter
from contextlib import contextmanager
import json
from time import process_time_ns


class StageTimes:
    def __init__(self):
        self.nanoseconds = Counter()

    @contextmanager
    def measure(self, name):
        start = process_time_ns()
        try:
            yield
        finally:
            self.nanoseconds[name] += process_time_ns() - start

    def save(self, folder):
        (folder / "stages.json").write_text(json.dumps(self.nanoseconds, sort_keys=True) + "\n")
