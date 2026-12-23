"""Adiabatic sweep on a Pulser device: positions in, sampled independent sets out."""
import itertools
import math
import warnings
from collections import Counter

import numpy as np
from pulser import InterpolatedWaveform, NoiseModel, Pulse, Sequence
from pulser.devices import AnalogDevice
from pulser.register.register_layout import RegisterLayout
from pulser_simulation import QutipEmulator

from .embed import SPACING, lattice


def register_for(pos, spacing=SPACING, traps=169):
    """Map lattice positions (unit spacing) to trap ids of the disc that embed() uses."""
    layout = RegisterLayout(np.array(lattice(traps)) * spacing)
    coords = np.array(layout.sorted_coords)
    ids, names = [], list(pos)
    want = np.array([pos[n] for n in names]) * spacing
    for p in want:
        d = np.linalg.norm(coords - p, axis=1)
        if d.min() > 1e-3:
            raise ValueError("position is outside the trap layout")
        ids.append(int(d.argmin()))
    return layout.define_register(*ids, qubit_ids=[f"q{i}" for i in range(len(ids))]), names


def sweep(reg, radius, duration=4000, device=AnalogDevice, spacing=SPACING):
    """Rise, detuning sweep, fall. The Rabi frequency sets the blockade radius."""
    omega = min(device.rabi_from_blockade(radius * spacing),
                0.95 * device.channels["rydberg_global"].max_amp)
    # The amplitude is zero at the end, so the final detuning decides which pairs may both be
    # excited. It has to stay below the interaction of the most distant pair we want to block.
    far = max(d for d in (1, math.sqrt(3)) if d < radius) * spacing
    final = min(2 * omega, 0.8 * device.interaction_coeff / far ** 6)
    seq = Sequence(reg, device)
    seq.declare_channel("ryd", "rydberg_global")
    seq.add(Pulse(InterpolatedWaveform(duration, [1e-9, omega, omega, 1e-9], times=[0, .2, .8, 1]),
                  InterpolatedWaveform(duration, [-1.5 * omega, -1.5 * omega, final, final],
                                       times=[0, .2, .8, 1]), 0), "ryd")
    seq.measure("ground-rydberg")
    return seq


# Values measured on another Pasqal device (FC1, arXiv 2607.28364). They are not SOL data.
NOISE = NoiseModel(state_prep_error=0.018, p_false_pos=0.01, p_false_neg=0.07, temperature=20.0,
                   trap_waist=0.84, trap_depth=70.0, laser_waist=141.0, amp_sigma=0.01,
                   detuning_sigma=0.63, samples_per_run=5)


def sample(seq, shots=1000, noise=None, seed=0):
    """Counts of measured bitstrings. With noise, every samples_per_run shots get a new noise draw."""
    np.random.seed(seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        emu = QutipEmulator.from_sequence(
            seq, sampling_rate=0.2, noise_model=noise, evaluation_times="Minimal",
            n_trajectories=noise and shots // noise.samples_per_run)
        result = emu.run()
        # sample_final_state() on a noisy result only redraws from the shots taken in run().
        return Counter(result[-1].bitstring_counts) if noise else result.sample_final_state(shots)


def score(g, names, counts, best):
    """Shares of raw shots that are independent / optimal, and the best repaired set.

    net is the number of chosen rules minus the conflicts among them, divided by the optimum.
    It still separates good from bad shots at sizes where optimal shots are too rare to count.
    """
    shots = sum(counts.values())
    valid = optimal = repaired_opt = 0
    ratio = net = 0.0
    for bits, c in counts.items():
        chosen = [n for n, b in zip(names, bits) if b == "1"]
        clash = {n: sum(g.has_edge(n, m) for m in chosen) for n in chosen}
        net += c * (len(chosen) - sum(clash.values()) / 2) / best
        if not any(clash.values()):
            valid += c
            optimal += c * (len(chosen) == best)
        # Classical repair: drop the most conflicting node, then add free nodes.
        while any(clash.values()):
            chosen.remove(max(clash, key=lambda n: (clash[n], n)))
            clash = {n: sum(g.has_edge(n, m) for m in chosen) for n in chosen}
        for n in sorted(g, key=lambda n: (g.degree(n), n)):
            if n not in chosen and not any(g.has_edge(n, m) for m in chosen):
                chosen.append(n)
        repaired_opt += c * (len(chosen) == best)
        ratio += c * len(chosen) / best
    return {"valid": valid / shots, "optimal": optimal / shots, "net": net / shots,
            "optimal_after_repair": repaired_opt / shots, "mean_ratio_after_repair": ratio / shots}


def random_baseline(g, names, best, shots=1000, seed=0):
    """Score of coin-flip bitstrings. Exact up to 14 atoms: every bitstring counts once."""
    if len(names) <= 14:
        rows = itertools.product((0, 1), repeat=len(names))
    else:
        rows = np.random.default_rng(seed).integers(0, 2, size=(shots, len(names)))
    return score(g, names, Counter("".join(map(str, row)) for row in rows), best)


def uncorrelated_net(g, names, counts, best):
    """Expected net score when every atom keeps its excitation rate but ignores the others."""
    shots = sum(counts.values())
    p = {n: sum(c for bits, c in counts.items() if bits[i] == "1") / shots for i, n in enumerate(names)}
    return (sum(p.values()) - sum(p[a] * p[b] for a, b in g.edges)) / best
