"""Produce the figures used in the report (requires matplotlib).

    python experiments/make_figures.py
"""

import csv
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from voronoi_dc import build_voronoi, emst_from_dcel
from voronoi_dc import generators as gen

OUT = os.path.join(ROOT, "results")
BLUE, ORANGE, GREEN, GREY, RED = "#2b6cb0", "#dd6b20", "#2f855a", "#a0aec0", "#c53030"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})


def frame(ax, pts, pad=0.08):
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    w, h = max(xs) - min(xs), max(ys) - min(ys)
    ax.set_xlim(min(xs) - pad * w, max(xs) + pad * w)
    ax.set_ylim(min(ys) - pad * h, max(ys) + pad * h)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True)
        s.set_color("#cbd5e0")


def figure_diagram():
    """Voronoi diagram + separating chain, Delaunay dual, and EMST."""
    d = build_voronoi(gen.uniform(60, seed=12))
    sites = d.sites
    far = 10.0
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6))

    ax = axes[0]
    ax.add_collection(LineCollection(d.segments(far), colors=BLUE, linewidths=0.8))
    chain = [d.edge_segment(h, far) for h in d.chain]
    ax.add_collection(LineCollection(chain, colors=RED, linewidths=2.0))
    mid = (d.num_sites) // 2
    ax.scatter([p[0] for p in sites[:mid]], [p[1] for p in sites[:mid]], s=9, c="black", zorder=3)
    ax.scatter([p[0] for p in sites[mid:]], [p[1] for p in sites[mid:]], s=11, c="white",
               edgecolors="black", linewidths=0.8, zorder=3)
    ax.set_title("(a) Voronoi diagram; red = separating\nchain of the last merge")
    frame(ax, sites)

    ax = axes[1]
    ax.add_collection(LineCollection(d.segments(far), colors=GREY, linewidths=0.6))
    dl = [(sites[a], sites[b]) for a, b in d.delaunay_edges()]
    ax.add_collection(LineCollection(dl, colors=ORANGE, linewidths=0.9))
    ax.scatter([p[0] for p in sites], [p[1] for p in sites], s=9, c="black", zorder=3)
    ax.set_title("(b) Delaunay triangulation\n(dual): %d edges, n = %d" % (len(dl), d.num_sites))
    frame(ax, sites)

    ax = axes[2]
    tree, total = emst_from_dcel(d)
    ax.add_collection(LineCollection(dl, colors="#e2e8f0", linewidths=0.7))
    ax.add_collection(LineCollection([(sites[a], sites[b]) for a, b in tree], colors=GREEN, linewidths=1.8))
    ax.scatter([p[0] for p in sites], [p[1] for p in sites], s=9, c="black", zorder=3)
    ax.set_title("(c) Euclidean MST (Kruskal on\nDelaunay edges), length %.3f" % total)
    frame(ax, sites)
    fig.savefig(os.path.join(OUT, "fig_diagram.png"))
    plt.close(fig)


def figure_degenerate():
    cases = [("(a) 6 x 6 grid", gen.grid(6)),
             ("(b) cocircular sites + collinear row",
              gen.exact_cocircular()[::4] + [(float(x), -420.0) for x in range(-300, 301, 100)]),
             ("(c) collinear sites", gen.collinear(7, "oblique"))]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6))
    for ax, (title, pts) in zip(axes, cases):
        d = build_voronoi(pts)
        xs = [p[0] for p in d.sites]
        span = max(max(xs) - min(xs), 1.0) * 20
        ax.add_collection(LineCollection([(d.sites[a], d.sites[b]) for a, b in d.delaunay_edges()],
                                         colors=ORANGE, linewidths=0.7, alpha=0.7))
        ax.add_collection(LineCollection(d.segments(span), colors=BLUE, linewidths=1.0))
        ax.scatter(xs, [p[1] for p in d.sites], s=10, c="black", zorder=3)
        ax.set_title(title)
        frame(ax, d.sites, pad=0.25)
    fig.savefig(os.path.join(OUT, "fig_degenerate.png"))
    plt.close(fig)


def figure_timing():
    with open(os.path.join(OUT, "timing.csv")) as fh:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    with open(os.path.join(OUT, "timing_summary.json")) as fh:
        summary = json.load(fh)
    c = summary["fits"]["n log2 n"]["c"]
    r2 = summary["fits"]["n log2 n"]["r2"]
    sizes = sorted({int(r["n"]) for r in rows})
    mean = {n: sum(r["total"] for r in rows if r["n"] == n) / sum(1 for r in rows if r["n"] == n)
            for n in sizes}
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3))

    ax = axes[0]
    ax.scatter([r["n"] for r in rows], [r["total"] for r in rows], s=14, c=BLUE, alpha=0.6,
               label="measured (5 trials per n)", zorder=3)
    grid = [10 ** (2 + 3 * i / 100) for i in range(101)]
    ax.plot(grid, [c * n * math.log2(n) for n in grid], c=RED, lw=1.2,
            label=r"fit $c\,n\log_2 n$, $c$ = %.2f $\mu$s, $R^2$ = %.4f" % (c * 1e6, r2))
    ax.plot(grid, [mean[sizes[0]] * (n / sizes[0]) ** 2 for n in grid], c=GREY, lw=1, ls="--",
            label=r"$n^2$ reference")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1e3)
    ax.set_xlabel("number of sites n")
    ax.set_ylabel("construction time (s)")
    ax.set_title("(a) Running time (log-log)")
    ax.legend(frameon=False, fontsize=7, loc="upper left")

    ax = axes[1]
    ax.plot(sizes, [1e6 * mean[n] / (n * math.log2(n)) for n in sizes], "o-", c=BLUE,
            label=r"$t / (n \log_2 n)$")
    ax.plot(sizes, [1e6 * mean[n] / n / 10 for n in sizes], "s--", c=ORANGE,
            label=r"$t / n$  (scaled by 1/10)")
    ax.set_xscale("log")
    ax.set_ylim(0, None)
    ax.set_xlabel("number of sites n")
    ax.set_ylabel(r"normalised time ($\mu$s)")
    ax.set_title("(b) Normalised time")
    ax.legend(frameon=False, fontsize=7)

    ax = axes[2]
    ops = {n: sum(r["cross"] + r["deleted"] for r in rows if r["n"] == n)
           / sum(1 for r in rows if r["n"] == n) for n in sizes}
    ax.plot(sizes, [ops[n] / (n * math.log2(n)) for n in sizes], "o-", c=GREEN)
    ax.set_xscale("log")
    ax.set_ylim(0, 1.5)
    ax.set_xlabel("number of sites n")
    ax.set_ylabel(r"edges created + deleted, per $n \log_2 n$")
    ax.set_title("(c) Merge work per site per level")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig_timing.png"))
    plt.close(fig)


if __name__ == "__main__":
    figure_diagram()
    figure_degenerate()
    if os.path.exists(os.path.join(OUT, "timing.csv")):
        figure_timing()
    print("figures written to", OUT)
