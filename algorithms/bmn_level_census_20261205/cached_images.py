"""Reuse native word images across successive source batches on one fixed prime-251 frame."""
from tempfile import TemporaryFile

import numpy as np

from compressed_images import compiled, frame_slice, make_frame
from shared_trace_evaluation import coefficient_blocks


class CachedDegree:
    def __init__(self, group, width, offset, spec, classes, libraries, byte_limit, directory):
        self.degree = spec["degree"]
        self.keep = spec["keep"]
        frame = make_frame(classes, group, self.degree, spec["points"], spec["k"], spec["seed"], 251)
        if not 0 < self.keep <= min(width, frame.ncols):
            raise ValueError("Invalid joint evaluation width")
        rng = np.random.Generator(np.random.PCG64(spec["seed"]+117))
        self.destination = (offset + rng.permutation(self.keep)) % width
        self.evaluators = []
        for start in range(0, frame.P, 24):
            left = start * frame.cpp
            if left >= self.keep:
                break
            stop = min(start+24, frame.P)
            right = min(stop * frame.cpp, self.keep)
            part = frame_slice(frame, start, stop)
            self.evaluators.append((left, right, compiled(libraries, group, 251, part, self.degree)))
        self.capacity = byte_limit // self.keep
        if self.capacity == 0:
            raise ValueError("The cache must fit one word per sampled fermion degree")
        self.storage = TemporaryFile(dir=directory)
        self.values = np.memmap(self.storage, dtype=np.uint8, mode="w+", shape=(self.capacity,self.keep))
        self.index = {}
        self.slots = []
        self.next_slot = 0

    def images(self, words):
        result = np.empty((len(words), self.keep), dtype=np.uint8)
        missing, hits, slots = [], [], []
        for i, word in enumerate(words):
            slot = self.index.get(word)
            if slot is None:
                missing.append(i)
            else:
                hits.append(i)
                slots.append(slot)
        if hits:
            result[hits] = self.values[slots]
        if missing:
            new_words = [words[i] for i in missing]
            for left, right, evaluate in self.evaluators:
                result[missing, left:right] = evaluate(new_words)[:, :right-left]
            for i in missing:
                slot = self.next_slot
                self.next_slot = (slot + 1) % self.capacity
                if len(self.slots) == self.capacity:
                    del self.index[self.slots[slot]]
                    self.slots[slot] = words[i]
                else:
                    self.slots.append(words[i])
                self.index[words[i]] = slot
                self.values[slot] = result[i]
        return result, len(missing)

    def close(self):
        del self.values
        self.storage.close()


class CachedImages:
    def __init__(self, group, width, table, classes, libraries, byte_limit, directory=None):
        if not table or byte_limit <= 0:
            raise ValueError("A positive cache size and a nonempty probe table are required")
        self.width = width
        self.degrees = []
        offset = 0
        try:
            for spec in table:
                self.degrees.append(CachedDegree(group, width, offset, spec, classes, libraries,
                                                 byte_limit // len(table), directory))
                offset += spec["keep"]
        except BaseException:
            self.close()
            raise

    def evaluate(self, rows):
        joint = np.zeros((len(rows), self.width), dtype=np.uint16)
        fetched = evaluated = 0
        for frame in self.degrees:
            selected = [(i,terms) for i,src,terms in rows if abs(src-frame.degree)==1]
            words = sorted({w for _,terms in selected for w in terms})
            for first,last,active,block in coefficient_blocks(selected, words, len(rows), 251):
                values, new = frame.images(words[first:last])
                where = np.ix_(active,frame.destination)
                joint[where] = (joint[where] + block @ values) % 251
                evaluated += new
            fetched += len(words)
        return joint, fetched, evaluated

    def close(self):
        for frame in self.degrees:
            frame.close()
        self.degrees.clear()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()
