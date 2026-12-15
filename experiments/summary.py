"""Summarize repeated measurements without pooling graphs as timing replicates."""

import pandas as pd

METRICS = ["setup_s", "solve_s", "total_s", "iterations", "relative_residual",
           "relative_error"]
IDENTIFIERS = ["case", "rtol", "method"]
CELL_KEYS = ["cell", "rtol", "method"]


def summarize(runs, graphs):
    """Retain failures in denominators and exclude them from success statistics."""
    counts = runs.groupby(IDENTIFIERS).converged.agg(attempts="size", successes="sum")
    good = runs.loc[runs.converged].groupby(IDENTIFIERS)[METRICS]
    stats = good.agg(["median", "mean", "std"])
    stats.columns = ["_".join(col) for col in stats.columns]
    for q, suffix in [(0.25, "_q25"), (0.75, "_q75")]:
        stats = stats.join(good.quantile(q).add_suffix(suffix))
    summary = counts.join(stats).reset_index().merge(graphs, on="case", validate="m:1")
    summary["complete"] = summary.successes == summary.attempts

    groups = summary.groupby(CELL_KEYS)
    cells = groups[["arm", "target", "family", "p", "n"]].first()
    cells["instances"] = groups.size()
    cells["complete"] = groups.complete.all()
    for name in ["attempts", "successes"]:
        cells[name] = groups[name].sum()
    for name in ["density", "nnz", "kappa", "scaled_kappa", "degree_cv", *METRICS]:
        col = name + "_median" if name in METRICS else name
        cells[name] = groups[col].median()
    # Show timing jitter for a single graph, between-graph spread otherwise.
    for q, suffix in [(0.25, "_q25"), (0.75, "_q75")]:
        cells["total_s" + suffix] = groups.total_s_median.quantile(q).where(
            cells.instances > 1, groups["total_s" + suffix].first())
    return summary, cells.reset_index()
