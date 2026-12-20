"""Independent rational interval sums, SHA256-stream input audit and rank tests."""

from flint import fmpq as Q
from hashlib import sha256
import json
import gzip
import numpy as np
import struct
import sys
from pathlib import Path

n = 143
scale = 10**16
threshold = Q(12, 25)


def draws(seed, m):
    data = b"".join(
        sha256(seed + struct.pack(">Q", i)).digest() for i in range((m + 3) // 4)
    )
    return np.frombuffer(data, dtype=">u8")[:m].astype(np.uint64)


def inputs(row, seed, group):
    if group == "random":
        w = draws(seed, 10296)
        x = np.zeros((143, 143), dtype="<i8")
        offset = 0
        for j in range(143):
            x[j, j:] = (w[offset : offset + 143 - j] % (1 << 21)).astype(np.int64) - (
                1 << 20
            )
            x[j:, j] = x[j, j:]
            offset += 143 - j
        payload = x.tobytes()
    else:
        w = draws(seed, 8192)
        entries = set()
        i = 0
        while len(entries) < 143:
            entries.add(int(w[i]) % (1 << 40))
            i += 1
        assert sorted(entries) == row["exact_40"]
        t = np.eye(143, dtype=np.int64)
        # Left-multiply the transposed product directly.
        for j in [0, 15, 0, 15]:
            v = (w[i : i + 128] % 2).astype(np.int64) * 2 - 1
            b = t[j : j + 128]
            h = v @ b
            t *= 64
            b -= v[:, None] * h[None, :]
            i += 128
        payload = (
            t.astype("<i8").tobytes() + np.array(sorted(entries), dtype="<i8").tobytes()
        )
    assert sha256(payload).hexdigest() == row["matrix"]
    radius = row["radius"]
    h, s = (143, 96) if group == "random" else (1, 120)
    e = n * (Q(row["residual"], 2**s) + 2 * h * Q(row["orth"], 2**102))
    assert e * 2**60 <= radius < e * 2**60 + 1
    if group == "structured":
        for centre, t in zip(row["centre"], row["exact_40"], strict=True):
            assert abs(centre - 2**60 - t * 2**20) <= radius


def test(row, x, d):
    assert len(x) == 143
    gaps = [v - u for u, v in zip(x, x[1:])]
    assert min(gaps) > 2 * d
    low = high = Q(0)
    for u, v in zip(gaps, gaps[1:]):
        a, b = sorted((u, v))
        low += Q(a - 2 * d, b + 2 * d)
        high += min(Q(1), Q(a + 2 * d, b - 2 * d))
    left = right = Q(0)
    for j in range(123):
        a = sum(gaps[j : j + 10])
        b = sum(gaps[j + 10 : j + 20])
        left += Q(max(0, abs(a - b) - 4 * d), a + b + 2 * d) ** 2
        right += min(Q(1), Q(abs(a - b) + 4 * d, a + b - 2 * d) ** 2)
    exact = [(low / 141, high / 141), (left / 123, right / 123)]
    for (u, v), (l, r) in zip(row["statistics"], exact, strict=True):
        assert u <= l * scale <= r * scale <= v
        assert Q(v - u, scale) < Q(1, 1000000)
    return exact


def main(path):
    target = json.loads((path / "spectrum.json").read_bytes())
    answers = json.loads((path / "references.json").read_bytes())
    seeds = list(
        map(
            bytes.fromhex,
            (Path(__file__).resolve().parent / "seeds.txt").read_text().splitlines(),
        )
    )
    assert len(seeds) == len(set(seeds)) == 4096
    outcomes = {}
    for k in ["energy", "internal"]:
        obs = target[k]
        outcomes[k] = test(obs, obs["centres"], obs["radius"])
        assert outcomes[k][0][0] > threshold
    for group in ["structured", "random"]:
        payload = gzip.decompress((path / (group + ".jsonl.gz")).read_bytes())
        assert sha256(payload).hexdigest() == answers[group + "_sha256"]
        error = []
        counts = {k: [[0, 0], [0, 0]] for k in outcomes}
        assert len(payload.splitlines()) == 2048
        for j, line in enumerate(payload.splitlines()):
            item = json.loads(line)
            inputs(item, seeds[j + 2048 * (group == "random")], group)
            if group == "structured":
                q = test(item, item["exact_40"], 0)
            else:
                q = test(item, item["centre"], item["radius"])
            if (group == "structured" and q[0][1] >= threshold) or (
                group == "random" and q[0][0] <= threshold
            ):
                error.append(j)
            for k, h in outcomes.items():
                for i, ((a, b), (c, d)) in enumerate(zip(q, h)):
                    assert a > d or b < c
                    counts[k][i][int(a > d)] += 1
        assert answers["calibration"]["failures"][group] == error
        print(group, len(error), counts, flush=True)
        for k, results in counts.items():
            for i, pair in enumerate(results):
                claim = target["comparisons"][k][group][i]
                u = min(2049, 2 * (1 + min(pair)))
                assert claim["tails"] == [[z + 1, z + 1] for z in pair]
                assert claim["two_sided"] == [u, u]
                assert claim["reject"] == claim["possible"] == (160 * u <= 2049)
                assert claim["reject"] == (i == int(group == "random"))
    for d, k in [(100, 11), (10, 178), (20, 83)]:
        v = (d - 1) ** 2048
        s = v
        for j in range(k + 1):
            v = v * (2048 - j) // ((j + 1) * (d - 1))
            s += v
        assert (s - v) * 40 <= d**2048 < 40 * s
    assert target["decision"] == "mixed or inconclusive"
    print(
        "4096 inputs,",
        4098 * 141,
        "ratios,",
        4098 * 123,
        "long intervals, eight decisions verified",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    main(Path(sys.argv[1]))
