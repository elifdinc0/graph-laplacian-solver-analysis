"""Draw publication figures from complete, measured CSV files only."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
from scipy.stats import spearmanr

from experiments.design import FAMILIES, METHODS, PRIMARY

NAMES = dict(path="Path", cycle="Cycle", grid="Grid", er="Erdős–Rényi", complete="Complete")
LABELS = dict(direct="Sparse LU", cg="CG", jacobi="Jacobi PCG")
COLORS = dict(direct="#264D86", cg="#C45520", jacobi="#007B70")
MARKERS = dict(direct="^", cg="o", jacobi="s")
INK = "#192E43"
MUTED = "#506479"
STYLES = dict(direct="-", cg="-", jacobi="--")

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.labelcolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#B1BECA",
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "axes.titleweight": "bold", "axes.titlecolor": INK, "axes.titlepad": 9,
    "axes.grid": True, "grid.color": "#E2E8EF", "grid.linewidth": .75,
    "axes.axisbelow": True, "pdf.fonttype": 42, "axes.labelpad": 7,
    "legend.frameon": False, "lines.linewidth": 1.75,
})


def style(method):
    """Keep the open square visible when two iterative methods coincide."""
    return dict(label=LABELS[method], color=COLORS[method], marker=MARKERS[method],
                markersize=6.8 if method == "jacobi" else 4.6,
                markerfacecolor="none" if method == "jacobi" else COLORS[method],
                markeredgewidth=1.15, linestyle=STYLES[method])


def legend(fig, methods=METHODS):
    handles = [Line2D([], [], **style(m)) for m in methods]
    fig.legend(handles=handles, loc="upper center", ncol=len(methods),
               bbox_to_anchor=(.52, 1.01), columnspacing=2.2, handlelength=2.7)


def save(fig, folder, name):
    for ext in ("pdf", "png"):
        fig.savefig(folder / f"{name}.{ext}", dpi=360, bbox_inches="tight",
                    pad_inches=.12, facecolor="white", metadata={"Creator": "Matplotlib"})
    plt.close(fig)


def fixed(ax, ticks, labels, axis="x"):
    target = ax.xaxis if axis == "x" else ax.yaxis
    target.set_major_locator(FixedLocator(ticks))
    target.set_major_formatter(FuncFormatter(lambda x, pos: dict(zip(ticks, labels)).get(x, "")))
    target.set_minor_locator(NullLocator())


def times(ax, frame, x, method):
    t = frame.total_s.to_numpy()
    errors = np.array([t - frame.total_s_q25, frame.total_s_q75 - t])
    ax.errorbar(x, t*1000, yerr=1000*errors, capsize=2.6, elinewidth=1.1, **style(method))


def size_panels(size, folder, residual=False):
    fig, axes = plt.subplots(1, 5, figsize=(11.6, 3.65), sharey=True)
    fig.subplots_adjust(left=.08, right=.985, top=.76, bottom=.19, wspace=.16)
    for ax, family in zip(axes, FAMILIES):
        ax.set(xscale="log", yscale="log", xlim=(80, 2700), title=NAMES[family])
        fixed(ax, [100, 500, 2000], ["100", "500", "2k"])
        if residual:
            ax.set_ylim(2e-17, 5e-8)
            ax.axhline(PRIMARY, lw=1, ls=":", color=MUTED)
            ax.set_yticks([1e-16, 1e-14, 1e-12, 1e-10, 1e-8])
        else:
            ax.set_ylim(.034, 950)
            fixed(ax, [.1, 1, 10, 100], ["0.1", "1", "10", "100"], axis="y")
        for method in METHODS:
            f = size.loc[(size.family == family) & (size.method == method)].sort_values("n")
            if residual:
                ax.plot(f.n, f.relative_residual, **style(method))
            else:
                times(ax, f, f.n, method)
    axes[0].set_ylabel("Relative residual (2-norm)" if residual else "Median total time (ms)")
    fig.supxlabel("Number of vertices, n", fontsize=11, y=.025)
    legend(fig)
    save(fig, folder, "nodes_residual" if residual else "nodes_time")


def density_panels(data, folder):
    fig, axes = plt.subplots(1, 2, figsize=(8.9, 3.7))
    fig.subplots_adjust(wspace=.27, top=.77, bottom=.2, right=.975)
    for ax, title in zip(axes, ["Single right-hand side", "Iterative methods"]):
        ax.set_xscale("log", base=2)
        ax.set(title=title, xlabel="Observed edge density (%)", xlim=(1.7, 74))
        fixed(ax, [2, 4, 8, 16, 32, 64], ["2", "4", "8", "16", "32", "64"])
    axes[0].set(yscale="log", ylabel="Median total time (ms)", ylim=(.38, 16))
    fixed(axes[0], [.5, 1, 2, 5, 10], ["0.5", "1", "2", "5", "10"], axis="y")
    axes[1].set(ylabel="Median iterations", ylim=(5, 41))
    for m in METHODS:
        f = data.loc[data.method == m].sort_values("density")
        times(axes[0], f, f.density*100, m)
        if m != "direct":
            axes[1].plot(f.density*100, f.iterations, **style(m))
    legend(fig)
    save(fig, folder, "density_time")


def conditioning(size, folder):
    fig, ax = plt.subplots(figsize=(7.7, 4.2))
    f = size.loc[size.method == "cg"]
    for family, marker, color in zip(FAMILIES, "os^DP",
                                     ["#214E83", "#955F9C", "#B66A16", "#047B66", "#AC4346"]):
        group = f.loc[f.family == family]
        ax.scatter(group.kappa, group.iterations, marker=marker, color=color,
                   label=NAMES[family], s=63, edgecolors="white", linewidths=.7, zorder=3)
    rho = spearmanr(f.kappa, f.iterations).statistic
    ax.text(.04, .93, f"Spearman ρ = {rho:.3f}  ·  {len(f)} cells", transform=ax.transAxes,
            ha="left", va="top", fontweight="bold")
    ax.set(xscale="log", yscale="log", xlabel=r"Grounded condition number, $\kappa_2(B)$",
           ylabel="CG iterations", ylim=(1.4, 4000), xlim=(60, 1.5e7))
    fixed(ax, [2, 10, 100, 1000], ["2", "10", "100", "1,000"], axis="y")
    ax.legend(loc="center left", bbox_to_anchor=(1, .5), handletextpad=.45)
    save(fig, folder, "condition_iterations")


def paired(size, folder):
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
    fig.subplots_adjust(top=.76, left=.16, right=.97, wspace=.15)
    subset = size.loc[size.target == 1000]
    for ax, key, xlabel in zip(axes, ["iterations", "total_s"],
                               ["Median iterations", "Median total time (ms)"]):
        ax.set_xscale("log")
        ax.set_title(xlabel)
        ax.set_ylim(-.55, 4.55)
        ax.grid(False, axis="y")
        for i, family in enumerate(reversed(FAMILIES)):
            f = subset.loc[subset.family == family].set_index("method")
            for method, offset in [("cg", .125), ("jacobi", -.125)]:
                v = f.loc[method, key] * (1000 if key == "total_s" else 1)
                ax.hlines(i+offset, .01, v, color=COLORS[method], lw=1.25)
                ax.plot(v, i+offset, **style(method))
                ax.annotate(f"{v:.2f}" if key == "total_s" else f"{v:g}",
                            (v, i+offset), xytext=(6, 0), textcoords="offset points",
                            ha="left", va="center", color=COLORS[method], fontsize=8.5)
    axes[0].set_yticks(range(5), [NAMES[f] for f in reversed(FAMILIES)])
    axes[0].set_xlim(1.15, 3500)
    axes[1].set_xlim(.55, 60)
    fixed(axes[0], [2, 10, 100, 1000], ["2", "10", "100", "1,000"])
    fixed(axes[1], [1, 2, 5, 10, 20, 50], ["1", "2", "5", "10", "20", "50"])
    legend(fig, METHODS[1:])
    save(fig, folder, "cg_jacobi")


def convergence(traces, folder):
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.85), sharey=True)
    fig.subplots_adjust(top=.76, bottom=.18, wspace=.13, right=.985)
    for ax, family, caption in zip(axes, ["path", "grid", "er"],
                                   ["Path  ·  1,000", "Grid  ·  1,024", "Erdős–Rényi  ·  1,000"]):
        f = traces.loc[traces.case == f"size_{family}_1000_0"]
        for m in METHODS[1:]:
            curve = f.loc[f.method == m]
            ax.semilogy(curve.iteration, curve.relative_residual, color=COLORS[m],
                        linestyle=STYLES[m], lw=1.3)
            ax.plot(curve.iteration.iloc[-1], curve.relative_residual.iloc[-1], **style(m))
        ax.axhline(PRIMARY, color=MUTED, ls=":", lw=1.2)
        ax.set(title=caption, ylim=(2e-13, 3))
        ax.set_yticks([1, 1e-4, 1e-8, 1e-12])
    axes[0].set_ylabel("Relative residual (2-norm)")
    fig.supxlabel("Iteration", fontsize=11, y=.02)
    legend(fig, METHODS[1:])
    save(fig, folder, "convergence")


def accuracy(cells, folder):
    fig, axes = plt.subplots(2, 3, figsize=(9.7, 5.25), sharex=True, sharey="row")
    fig.subplots_adjust(top=.82, bottom=.15, hspace=.18, wspace=.13, right=.985)
    for col, family in enumerate(["path", "grid", "er"]):
        top, bottom = axes[:, col]
        top.set_title(NAMES[family])
        for m in METHODS[1:]:
            f = cells.loc[(cells.family == family) & (cells.target == 1000)
                          & (cells.method == m)].sort_values("rtol")
            times(top, f, f.rtol, m)
            bottom.plot(f.rtol, f.relative_error, **style(m))
        top.set(yscale="log", xscale="log", xlim=(3e-4, 3.3e-11), ylim=(.22, 47))
        bottom.set(yscale="log", ylim=(2e-13, .35))
        bottom.set_xticks([1e-4, 1e-6, 1e-8, 1e-10])
        bottom.set_yticks([1e-2, 1e-5, 1e-8, 1e-11])
    axes[0, 0].set_ylabel("Total time (ms)")
    axes[1, 0].set_ylabel("Relative error")
    fig.supxlabel("Requested relative tolerance", fontsize=11, y=.025)
    legend(fig, METHODS[1:])
    save(fig, folder, "tolerance")


def main(data, folder):
    """Refuse to silently plot failed or missing experimental cells."""
    cells = pd.read_csv(data / "cells.csv")
    traces = pd.read_csv(data / "traces.csv")
    if not cells.complete.all() or len(cells) != 108 or not traces.final_status.eq("ok").all():
        raise ValueError("Inspect incomplete data before drawing comparisons.")
    folder.mkdir(parents=True, exist_ok=True)
    size = cells.loc[(cells.arm == "size") & (cells.rtol == PRIMARY)]
    size_panels(size, folder)
    size_panels(size, folder, residual=True)
    density_panels(cells.loc[cells.arm == "density"], folder)
    conditioning(size, folder)
    paired(size, folder)
    convergence(traces, folder)
    accuracy(cells, folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("rerun/results"))
    parser.add_argument("--out", type=Path, default=Path("rerun/figures"))
    args = parser.parse_args()
    main(args.data, args.out)
