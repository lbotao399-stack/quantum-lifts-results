"""Choose source trace layouts using their recent native boundary pivots."""
from collections import defaultdict

import numpy as np


class AdaptiveLayouts:
    def __init__(self, weight, pool, seed, sampled_source):
        self.weight = weight
        self.generator = np.random.Generator(np.random.PCG64(seed))
        self.sampled_source = sampled_source
        groups = defaultdict(list)
        for fermions, layout in pool:
            groups[fermions, len(layout)].append(layout)
        self.keys = sorted(groups)
        self.groups = [groups[key] for key in self.keys]
        self.index = {key:i for i,key in enumerate(self.keys)}
        self.population = np.array([len(g) for g in self.groups])
        self.tried = np.zeros(len(groups))
        self.kept = np.zeros(len(groups))
        self.orders = [[] for _ in self.groups]

    def __iter__(self):
        while self.groups:
            # Every nonempty trace group retains a positive sampling probability.
            yield_rate = (self.kept+1)/(self.tried+2)
            weight = self.population*(yield_rate+0.01)
            for i in self.generator.choice(len(weight), size=64, p=weight/weight.sum()):
                if not self.orders[i]:
                    self.orders[i] = self.generator.permutation(self.population[i]).tolist()
                layout = self.groups[i][self.orders[i].pop()]
                fermions = self.keys[i][0]
                sample = self.sampled_source(self.weight, fermions, layout, self.generator)
                if sample[2]:
                    yield sample

    def observe(self, items, accepted):
        self.tried *= 0.75
        self.kept *= 0.75
        for (layout, _), fermions, _ in items:
            self.tried[self.index[fermions, len(layout)]] += 1
        for layout, _ in accepted:
            fermions = sum(trace.count(1) for trace in layout)
            self.kept[self.index[fermions, len(layout)]] += 1
