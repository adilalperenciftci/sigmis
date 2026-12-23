"""Figures for the report: python plot.py results/benchmark.json report"""
import json
import math
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import networkx as nx  # noqa: E402

from sigmis.embed import RADII, SPACING, mismatches  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "svg.fonttype": "none"})
INK, RED = "#1a1a1a", "#b3261e"


def placements(data, out):
    keys = [("component 2", "second shell"), ("component 3", "second shell"),
            ("component 4", "second shell"), ("component 5", "second shell")]
    fig, axes = plt.subplots(1, 4, figsize=(6.7, 1.9), sharey=True)
    for ax, key in zip(axes, keys):
        pts = [(p["stretched"], p["optimal"]) for p in data["placements"] if (p["graph"], p["radius"]) == key]
        ax.scatter(*zip(*pts), s=22, color=INK, alpha=.55, linewidths=0)
        row = next(r for r in data["rows"] if (r["graph"], r["radius"]) == key)
        ax.axhline(row["random"]["optimal"], color=RED, lw=1, ls="--")
        ax.set(title=f"{key[0].replace('component', 'group')}, {row['nodes']} rules", xticks=sorted({p[0] for p in pts}), ylim=(0, .8))
        ax.title.set_size(8.5)
        ax.margins(x=.35)
    axes[0].set_ylabel("optimal shots, share")
    fig.supxlabel("stretched conflicts in the placement", size=9)
    fig.tight_layout(pad=.4)
    fig.savefig(f"{out}/placements.svg")


def largest(data, graph_path, out):
    with open(graph_path, encoding="utf-8") as fh:
        g = nx.node_link_graph(json.load(fh), edges="edges")
    row = next(r for r in data["rows"] if r["graph"] == "component 1" and r["radius"] == "second shell")
    pos = row["positions"]
    c = g.subgraph(pos)
    assert mismatches(c, pos, RADII["second shell"]) == (row["missing"], row["extra"])
    xy = {n: (x * SPACING, y * SPACING) for n, (x, y) in pos.items()}
    fig, ax = plt.subplots(figsize=(3.2, 3.0))
    for a, b in c.edges:
        lost = math.dist(pos[a], pos[b]) >= RADII["second shell"]
        ax.plot(*zip(xy[a], xy[b]), color=RED if lost else INK, lw=.5 if lost else .9, alpha=.7, zorder=1)
    ax.scatter(*zip(*xy.values()), s=16, color="white", edgecolors=INK, linewidths=.9, zorder=2)
    ax.set(aspect="equal", xlabel="x (µm)", ylabel="y (µm)")
    fig.tight_layout(pad=.4)
    fig.savefig(f"{out}/largest.svg")


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf-8") as fh:
        results = json.load(fh)
    placements(results, sys.argv[2])
    largest(results, "data/conflict_graph.json", sys.argv[2])
