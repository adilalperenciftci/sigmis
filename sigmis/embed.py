"""Place a graph on a triangular lattice so that blockade reproduces its edges."""
import itertools
import math
import random

import networkx as nx

SPACING = 5.0  # um, the minimum atom distance of Pulser's AnalogDevice
# Distance shells of the triangular lattice in units of the spacing: 1, sqrt(3), 2, ...
# A blockade radius inside the first or second gap gives up to 6 or 12 neighbours.
RADII = {"first shell": (1 + math.sqrt(3)) / 2, "second shell": (math.sqrt(3) + 2) / 2}


def lattice(n_sites):
    r = math.ceil(math.sqrt(n_sites)) + 1
    pts = [(i + j / 2, j * math.sqrt(3) / 2) for i in range(-r, r + 1) for j in range(-r, r + 1)]
    return sorted(pts, key=lambda p: (round(math.hypot(*p), 6), p))[:n_sites]


def mismatches(g, pos, radius):
    """(missing edges, extra edges) between g and the unit-disk graph of pos."""
    nodes = list(g)
    missing = extra = 0
    for i, a in enumerate(nodes):
        for b in nodes[i + 1:]:
            near, edge = math.dist(pos[a], pos[b]) < radius, g.has_edge(a, b)
            missing += edge and not near
            extra += near and not edge
    return missing, extra


def embed(g, radius, seed=0, steps=20000, restarts=4):
    """Simulated annealing over lattice sites. Returns (positions, missing, extra)."""
    rng, nodes = random.Random(seed), sorted(g)  # sorted: string hashes differ per process
    n = len(nodes)
    sites = lattice(max(19, 2 * n, min(4 * n, 169)))  # 169 sites fill the 38 um radius
    near = [[math.dist(p, q) < radius for q in sites] for p in sites]
    adj = [[g.has_edge(a, b) for b in nodes] for a in nodes]
    best_cost, best = math.inf, None

    def node_cost(k, s, at):
        return sum(near[s][at[m]] != adj[k][m] for m in range(n) if m != k)

    for _ in range(restarts):
        at = rng.sample(range(len(sites)), n)
        used = {s: k for k, s in enumerate(at)}
        cost = sum(node_cost(k, at[k], at) for k in range(n)) // 2
        for step in range(steps):
            if cost < best_cost:
                best_cost, best = cost, list(at)
            if best_cost == 0:
                break
            temp = 2.0 * (0.02 / 2.0) ** (step / steps)
            k, s = rng.randrange(n), rng.randrange(len(sites))
            if s == at[k]:
                continue
            other, old = used.get(s), at[k]
            before = node_cost(k, old, at) + (node_cost(other, s, at) if other is not None else 0)
            at[k] = s
            if other is not None:
                at[other] = old
            after = node_cost(k, s, at) + (node_cost(other, old, at) if other is not None else 0)
            # In a swap the pair (k, other) is counted twice before and after, and its
            # distance does not change, so the difference is still exact.
            if after <= before or rng.random() < math.exp((before - after) / temp):
                cost += after - before
                used[s] = k
                if other is not None:
                    used[old] = other
                else:
                    del used[old]
            else:
                at[k] = old
                if other is not None:
                    at[other] = s
        if best_cost == 0:
            break
    pos = {nodes[k]: sites[s] for k, s in enumerate(best)}
    return pos, *mismatches(g, pos, radius)


def stretched(g, pos):
    """Edges realised at the second lattice distance, where the blockade is weaker."""
    return sum(math.dist(pos[a], pos[b]) > 1.5 for a, b in g.edges)


def placed_graph(pos, radius):
    """The graph the atoms really encode."""
    g = nx.Graph()
    g.add_nodes_from(pos)
    g.add_edges_from((a, b) for a, b in itertools.combinations(sorted(pos), 2)
                     if math.dist(pos[a], pos[b]) < radius)
    return g


def quality(g, placement, radius):
    """Sort key: wrong pairs, change of the optimum they cause, stretched edges. Lower is better."""
    from .graph import exact_mis
    pos, missing, extra = placement
    return (missing + extra, abs(len(exact_mis(placed_graph(pos, radius))) - len(exact_mis(g))),
            stretched(g, pos))


def shape(g, pos):
    """Same value for placements that look the same to a global laser: shifted, turned or relabelled."""
    return tuple(sorted(tuple(sorted((round(math.dist(pos[a], pos[b]), 3), g.has_edge(a, b))
                                     for b in pos if b != a)) for a in pos))


def provably_not_unit_disk(g):
    """True when a node has 6 or more mutually non-adjacent neighbours (K1,6)."""
    from .graph import exact_mis
    return any(len(exact_mis(nx.Graph(g.subgraph(g[v])))) >= 6 for v in g if g.degree(v) >= 6)
