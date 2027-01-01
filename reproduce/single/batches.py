"""The two 60-process grids in Figure 4."""
import gzip
import json
from pathlib import Path
import random

BASE = {32: 4294967437, 48: 411704162267227, 64: 18446744073709551643}
ARCHIVE = Path(__file__).with_name("batches.jsonl.gz")


def order():
    for mode, shift in (("sample", 0), ("scalar", 10000)):
        for rep in range(4):
            cells = [(N, ell) for N in BASE for ell in range(5, 10)]
            random.Random(0xC3261029 + shift + rep).shuffle(cells)
            for N, ell in cells:
                yield mode, N, ell, rep


def parameters(N, seed):
    rng = random.Random(seed)
    selected = []
    while len(selected) < 16:
        c = rng.randrange(1, 1 << N)
        if c not in selected:
            selected.append(c)
    return selected


def read_batches(path=ARCHIVE):
    with gzip.open(path, "rt") as stream:
        return [json.loads(line) for line in stream]
