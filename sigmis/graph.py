"""Build a rule conflict graph from detection alerts and solve it classically."""
import itertools
import json
from collections import defaultdict

import networkx as nx


def load_alerts(path):
    """Return {rule_id: (title, {event keys})}. Only ids are read, no event content."""
    events, titles = defaultdict(set), {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                a = json.loads(line)
                events[a["rule_id"]].add((a["source_file"], a["event_uid"]))
                titles[a["rule_id"]] = a["rule_title"]
    return {r: (titles[r], ev) for r, ev in events.items()}


def conflict_graph(alerts, threshold):
    """Edge when two rules share events and the Jaccard overlap is above threshold."""
    g = nx.Graph(threshold=threshold)
    for r, (title, ev) in sorted(alerts.items()):
        g.add_node(r, title=title, events=len(ev))
    for a, b in itertools.combinations(g.nodes, 2):
        ea, eb = alerts[a][1], alerts[b][1]
        shared = len(ea & eb)
        if shared and shared / len(ea | eb) > threshold:
            g.add_edge(a, b, jaccard=round(shared / len(ea | eb), 4))
    return g


def exact_mis(g):
    """Exact maximum independent set by branch and bound, one component at a time."""
    best_all = []
    for comp in nx.connected_components(g):
        best = []

        def rec(rest, chosen):
            nonlocal best
            if len(chosen) + len(rest) <= len(best):
                return
            free = {n: len(rest & set(g[n])) for n in rest}
            v = min(free, key=free.get, default=None)
            if v is None:
                best = chosen
                return
            if free[v] <= 1:  # a node with at most one open neighbour is always safe to take
                rec(rest - {v} - set(g[v]), chosen + [v])
                return
            v = max(free, key=free.get)
            rec(rest - {v} - set(g[v]), chosen + [v])
            rec(rest - {v}, chosen)

        rec(frozenset(comp), [])
        best_all += best
    return best_all


def greedy_mis(g):
    rest, chosen = set(g), []
    while rest:
        v = min(rest, key=lambda n: (len(rest & set(g[n])), n))
        chosen.append(v)
        rest -= {v} | set(g[v])
    return chosen


def is_independent(g, nodes):
    return not any(g.has_edge(a, b) for a, b in itertools.combinations(nodes, 2))


if __name__ == "__main__":  # python -m sigmis.graph alerts.jsonl data/conflict_graph.json
    import sys
    with open(sys.argv[2], "w", encoding="utf-8") as fh:
        json.dump(nx.node_link_data(conflict_graph(load_alerts(sys.argv[1]), 0.0), edges="edges"), fh, indent=1)
