import itertools
import math

import networkx as nx
import pytest

from sigmis.embed import RADII, embed, mismatches, provably_not_unit_disk
from sigmis.graph import conflict_graph, exact_mis, greedy_mis, is_independent


def brute(g):
    return next(k for k in range(len(g), -1, -1)
                if any(is_independent(g, s) for s in itertools.combinations(g, k)))


@pytest.mark.parametrize("seed", range(12))
def test_exact_matches_brute_force(seed):
    g = nx.gnp_random_graph(10, 0.1 + 0.06 * seed, seed=seed)
    s = exact_mis(g)
    assert is_independent(g, s) and len(s) == brute(g) >= len(greedy_mis(g))


def test_conflict_graph_threshold_is_strict():
    alerts = {"a": ("A", {1, 2}), "b": ("B", {2, 3, 4}), "c": ("C", {9})}
    assert conflict_graph(alerts, 0.2).number_of_edges() == 1  # overlap is 1/4
    assert conflict_graph(alerts, 0.25).number_of_edges() == 0


def test_embed_small_graphs_exactly():
    r = RADII["first shell"]
    for g in (nx.path_graph(6), nx.cycle_graph(6), nx.complete_graph(3)):
        pos, missing, extra = embed(g, r, seed=1)
        assert (missing, extra) == (0, 0) == mismatches(g, pos, r)
        assert min(math.dist(p, q) for p, q in itertools.combinations(pos.values(), 2)) > 0.999


def test_star_with_six_leaves_is_not_unit_disk():
    assert provably_not_unit_disk(nx.star_graph(6))
    assert not provably_not_unit_disk(nx.star_graph(5))


def test_every_lattice_site_up_to_12_atoms_fits_the_trap_layout():
    from sigmis.embed import lattice
    from sigmis.pulse import register_for
    sites = lattice(48)
    for i in range(0, 48, 12):
        reg, names = register_for(dict(enumerate(sites[i:i + 12])))
        assert len(reg.qubits) == len(names) == 12


def test_two_blockaded_atoms_give_one_excitation():
    from sigmis.pulse import register_for, sample, sweep
    pos = {"a": (0.0, 0.0), "b": (1.0, 0.0)}
    reg, _ = register_for(pos)
    seq = sweep(reg, RADII["first shell"])
    counts = sample(seq, shots=500)
    assert (counts["01"] + counts["10"]) / 500 > 0.95


def test_noisy_shots_are_measured_and_not_redrawn():
    from sigmis.pulse import NOISE, register_for, sample, sweep
    seq = sweep(register_for({"a": (0.0, 0.0), "b": (1.0, 0.0)})[0], RADII["first shell"])
    parts = [sample(seq, 100, NOISE, seed) for seed in (0, 1)]
    assert [sum(p.values()) for p in parts] == [100, 100]
    assert parts[0] != parts[1]


def test_coin_flip_baseline_is_exact_for_small_graphs():
    from sigmis.pulse import random_baseline
    # A path of 3 nodes: 5 of 8 bitstrings are independent, one of them is optimal.
    s = random_baseline(nx.path_graph(3), [0, 1, 2], 2)
    assert (s["valid"], s["optimal"]) == (5 / 8, 1 / 8)


def test_shape_separates_placements_with_the_same_distances():
    from sigmis.embed import shape
    # Two different point sets on a line with the same list of pair distances.
    a, b = ({i: (x, 0.0) for i, x in enumerate(xs)} for xs in ((0, 1, 4, 10, 12, 17), (0, 1, 8, 11, 13, 17)))
    g = nx.empty_graph(6)
    assert shape(g, a) != shape(g, b)
    assert shape(g, a) == shape(g, {i: (17 - x, 5.0) for i, (x, _) in a.items()})


def test_embedding_does_not_depend_on_node_order():
    edges = [("a", "b"), ("b", "c"), ("c", "d"), ("d", "a"), ("d", "e")]
    first = nx.Graph(edges)
    second = nx.Graph([(v, u) for u, v in reversed(edges)])
    r = RADII["second shell"]
    assert embed(first, r, seed=3)[0] == embed(second, r, seed=3)[0]


@pytest.mark.parametrize("start", (0, 52, 104))
def test_every_site_embed_can_use_exists_in_the_trap_layout(start):
    from sigmis.embed import lattice
    from sigmis.pulse import register_for, sweep
    reg, _ = register_for(dict(enumerate(lattice(169)[start:start + 65])))
    assert sweep(reg, RADII["second shell"]).get_duration() == 4000


@pytest.mark.parametrize("name, far", (("first shell", 1), ("second shell", math.sqrt(3))))
def test_final_detuning_keeps_the_weakest_conflict_blocked(name, far):
    from pulser.devices import AnalogDevice
    from sigmis.embed import SPACING
    from sigmis.pulse import register_for, sweep
    seq = sweep(register_for({"a": (0.0, 0.0), "b": (1.0, 0.0)})[0], RADII[name])
    final = seq._schedule["ryd"][-1].type.detuning.samples.as_array()[-1]
    wanted = AnalogDevice.interaction_coeff / (far * SPACING) ** 6
    unwanted = AnalogDevice.interaction_coeff / ({1: math.sqrt(3)}.get(far, 2) * SPACING) ** 6
    assert unwanted < final < wanted


def test_bit_order_and_score():
    from sigmis.pulse import register_for, sample, score, sweep, uncorrelated_net
    reg, names = register_for({"b": (1.0, 0.0), "a": (0.0, 0.0), "c": (2.0, 0.0)})
    counts = sample(sweep(reg, RADII["first shell"]))
    assert counts.most_common(1)[0][0] == "011"
    g = nx.Graph([("a", "b"), ("b", "c")])
    s = score(g, names, {"011": 3, "110": 1}, 2)
    assert (s["valid"], s["optimal"], s["net"]) == (0.75, 0.75, 0.875)
    # Every atom is excited in half of the shots: (1.5 - 2 * 0.25) / 2.
    assert uncorrelated_net(g, names, {"011": 500, "100": 500}, 2) == 0.5
