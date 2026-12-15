"""Prespecified benchmark cases, seeds and balanced method order."""

from itertools import permutations

import numpy as np

MASTER = 20261215
TARGETS = (100, 250, 500, 1000, 2000)
PROBABILITIES = (0.02, 0.04, 0.08, 0.16, 0.32, 0.64)
FAMILIES = ("path", "cycle", "grid", "er", "complete")
PRIMARY = 1e-8
EXTRA = (1e-4, 1e-6, 1e-10)
METHODS = ("direct", "cg", "jacobi")
REPEATS = 6
DRAWS = 5


def seed(*key):
    """Derive a reproducible integer without depending on Python's hash seed."""
    return int(np.random.SeedSequence([MASTER, *key]).generate_state(1)[0])


def cases():
    """List every graph once. Extra tolerances reuse the same matrix and RHS."""
    rows = []
    for family in FAMILIES:
        for n in TARGETS:
            if family == "complete" and n > 1000:
                continue
            for i in range(DRAWS if family == "er" else 1):
                rows.append(dict(arm="size", family=family, target=n, draw=i,
                                 cell=f"size_{family}_{n}",
                                 p=12 / (n-1) if family == "er" else None))
    for j, p in enumerate(PROBABILITIES):
        for i in range(DRAWS):
            rows.append(dict(arm="density", family="er", target=500,
                             draw=i, cell=f"density_{j}", p=p))
    for index, row in enumerate(rows):
        row["case"] = f"{row['cell']}_{row['draw']}"
        row["graph_seed"] = seed(1, index) if row["family"] == "er" else None
        row["order_seed"] = seed(2, index)
        row["spectrum_seed"] = seed(3, index)
    np.random.default_rng(MASTER).shuffle(rows)
    return rows


def tolerances(case):
    """Specify which target-1,000 cases also enter the accuracy study."""
    if case["target"] == 1000 and case["family"] in ("path", "grid", "er"):
        return (PRIMARY, *EXTRA)
    return (PRIMARY,)


def orders(methods, rng):
    """Counterbalance solver position across timed repeats."""
    sequence = list(permutations(methods))
    assert REPEATS % len(sequence) == 0
    sequence *= REPEATS // len(sequence)
    rng.shuffle(sequence)
    return sequence
