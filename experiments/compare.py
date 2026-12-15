"""Compare two runs on the same software and hardware, excluding all clocks."""

import argparse
from pathlib import Path

import pandas as pd

from experiments.verify import read, verify


def compare(original, replay):
    """Require equality of graph metadata, raw numerical results and traces."""
    for folder in (original, replay):
        verify(folder)
    for name in ("graphs", "draws", "runs", "traces"):
        a, b = read(original, name), read(replay, name)
        columns = [column for column in a if not column.endswith("_s")]
        pd.testing.assert_frame_equal(a[columns], b[columns], check_exact=True)
    print("All non-timing measurements match exactly.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path, nargs="?", default=Path("results"))
    parser.add_argument("replay", type=Path, nargs="?", default=Path("results/replay"))
    args = parser.parse_args()
    compare(args.original, args.replay)
