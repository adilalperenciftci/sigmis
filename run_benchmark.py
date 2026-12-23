"""Emulator benchmark: python run_benchmark.py data/conflict_graph.json results/benchmark.json"""
import json
import os
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(var, "1")  # one thread per worker process

import networkx as nx  # noqa: E402

from sigmis.embed import RADII, embed, placed_graph, quality, shape, stretched  # noqa: E402
from sigmis.graph import exact_mis, greedy_mis  # noqa: E402
from sigmis.pulse import (NOISE, random_baseline, register_for, sample, score,  # noqa: E402
                          sweep, uncorrelated_net)

IDEAL_MAX, NOISY_MAX = 14, 10  # atoms; the noisy run repeats the emulation 200 times
SHOTS, NOISY_PARTS = 1000, 10  # noisy shots are split over processes
SEEDS, SMALL_SEEDS = 16, 48  # small groups are cheap and need many seeds to find distinct shapes


def grow(g, size):
    """Connected subgraph of the given size, breadth first from the busiest node."""
    start = max(g, key=lambda n: (g.degree(n), n))
    return g.subgraph([start, *(v for _, v in nx.bfs_edges(g, start, sort_neighbors=sorted))][:size]).copy()


def build(nodes, edges):
    g = nx.Graph()
    g.add_nodes_from(nodes)
    g.add_edges_from(edges)
    return g


def place(task):
    nodes, edges, radius, seed, steps = task
    g = build(nodes, edges)
    found = embed(g, RADII[radius], seed=seed, steps=steps, restarts=1)
    return quality(g, found, RADII[radius]), found


def emulate(task):
    radius, pos, noise, shots, seed = task
    reg, _ = register_for(pos)
    return sample(sweep(reg, RADII[radius]), shots, noise, seed)


def rate(g, names, best, futures):
    counts = sum((Counter(f.result()) for f in futures), Counter())
    return {**score(g, names, counts, best), "net_uncorrelated": uncorrelated_net(g, names, counts, best)}


def main(src, out):
    t0 = time.time()
    with open(src, encoding="utf-8") as fh:
        g = nx.node_link_graph(json.load(fh), edges="edges")
    parts = sorted((g.subgraph(c).copy() for c in nx.connected_components(g) if len(c) > 1),
                   key=lambda c: (-len(c), min(c)))
    graphs = [(f"component {i + 1}", c) for i, c in enumerate(parts)]
    graphs += [(f"largest, first {k}", grow(parts[0], k)) for k in (8, 10, 12, 14)]
    rows = []
    with ProcessPoolExecutor(min(28, os.cpu_count() or 1)) as pool:
        for label, c in graphs:
            nodes, edges = sorted(c), sorted(map(sorted, c.edges))
            for radius in RADII:
                rows.append(({"graph": label, "nodes": len(c), "edges": len(edges),
                              "mis": len(exact_mis(c)), "greedy": len(greedy_mis(c)), "radius": radius},
                             nodes, edges, c,
                             [pool.submit(place, (nodes, edges, radius, s, 40000 if len(c) > 20 else 15000))
                              for s in range(SEEDS if len(c) > 7 else SMALL_SEEDS)]))
        jobs, study = [], []
        for row, nodes, edges, c, futures in rows:
            found = [f.result() for f in futures]
            pos, row["missing"], row["extra"] = min(found, key=lambda f: f[0])[1]
            row["stretched"] = stretched(c, pos)
            row["placed_mis"] = len(exact_mis(placed_graph(pos, RADII[row["radius"]])))
            row["positions"] = {n: [round(v, 6) for v in pos[n]] for n in nodes}
            if row["graph"].startswith("component") and 5 <= len(c) <= IDEAL_MAX:
                # How much does the choice of placement matter? Each distinct shape once.
                for p, miss, extra in {shape(c, f[0]): f for _, f in found}.values():
                    if (miss, extra) == (row["missing"], row["extra"]):
                        study.append(({"graph": row["graph"], "radius": row["radius"],
                                       "stretched": stretched(c, p),
                                       "placed_mis": len(exact_mis(placed_graph(p, RADII[row["radius"]])))},
                                      (c, list(p), row["mis"],
                                       [pool.submit(emulate, (row["radius"], p, None, SHOTS, 0))])))
            for key, limit, noise, runs in (("ideal", IDEAL_MAX, None, 1),
                                            ("noisy", NOISY_MAX, NOISE, NOISY_PARTS)):
                if len(c) <= limit:
                    jobs.append((row, key, (c, list(pos), row["mis"],
                                            [pool.submit(emulate, (row["radius"], pos, noise, SHOTS // runs, s))
                                             for s in range(runs)])))
            if len(c) <= IDEAL_MAX or row["graph"] == "component 1":
                row["random"] = random_baseline(c, nodes, row["mis"])
        print(f"placement done after {time.time() - t0:.0f} s", flush=True)
        for row, key, job in jobs:
            row[key] = rate(*job)
        study = [{**s, "optimal": rate(*job)["optimal"]} for s, job in study]
    rows = [r[0] for r in rows]
    with open(out, "w", encoding="utf-8") as fh:
        json.dump({"rules": len(g), "conflicts": g.number_of_edges(), "mis": len(exact_mis(g)),
                   "greedy": len(greedy_mis(g)), "rows": rows, "placements": study}, fh, indent=1)
    for r in rows:
        if r["nodes"] > 3:
            print(f"{r['graph']:18} n={r['nodes']:2} m={r['edges']:3} mis={r['mis']:2} {r['radius']:12} "
                  f"miss={r['missing']:2} extra={r['extra']}",
                  *(f"{k}={r[k]['optimal']:.2f}/{r[k]['optimal_after_repair']:.2f}"
                    for k in ("ideal", "noisy", "random") if k in r))
    for name in RADII:
        sel = [r for r in rows if r["radius"] == name and r["graph"].startswith("component")]
        print(name, "exact placements", sum(r["missing"] + r["extra"] == 0 for r in sel), "of", len(sel))
    for label in sorted({(s["graph"], s["radius"]) for s in study}):
        v = sorted((s["stretched"], round(s["optimal"], 2)) for s in study if (s["graph"], s["radius"]) == label)
        print(*label, "stretched/optimal:", *(f"{a}/{b}" for a, b in v))
    print(f"total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(*sys.argv[1:])
