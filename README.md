# sigmis

Picks detection rules that do not repeat each other, and tests whether a
neutral-atom quantum processor can solve that selection on real alert data.

When several Sigma rules fire on the same event, an analyst sees the same
activity more than once. `sigmis` turns that overlap into a graph: every rule is
a node, and two rules are connected when they fired on the same event. A largest
set of rules with no overlap is a maximum independent set (MIS), a problem that
arrays of Rydberg atoms encode natively through the blockade effect.

## What is in here

| Part | Does |
|---|---|
| `sigmis/graph.py` | conflict graph from an alert file, exact MIS, greedy MIS |
| `sigmis/embed.py` | places a graph on a triangular atom lattice and counts wrong pairs |
| `sigmis/pulse.py` | adiabatic pulse in Pulser, emulation with QuTiP, scoring |
| `data/conflict_graph.json` | 274 rules, 222 conflicts, from 1,010 alerts on public captures |
| `data/rule_authors.tsv` | author and source file of every SigmaHQ rule |
| `results/benchmark.json` | output of `run_benchmark.py` |

## Run it

Needs Python 3.12 or newer. Tested on Windows with Python 3.13.

    git clone https://github.com/adilalperenciftci/sigmis
    cd sigmis
    python -m venv .venv
    source .venv/bin/activate        # Windows PowerShell: .venv\Scripts\Activate.ps1
    python -m pip install -r requirements.txt
    python -m pytest -q
    python run_benchmark.py data/conflict_graph.json results/benchmark.json

The benchmark takes about 90 seconds on 28 processes. To build a graph from your
own alerts, use a JSON Lines file with `rule_id`, `rule_title`, `source_file` and
`event_uid` in every line:

    python -m sigmis.graph alerts.jsonl my_graph.json

## Limits

- Exact classical solvers handle every graph here in seconds, and the greedy
  heuristic already finds the optimum. There is no speed claim.
- The emulator uses Pulser's `AnalogDevice` model. No run on hardware yet.
- 32 of the 34 connected groups fit the atom lattice without a wrong pair. The
  largest group (65 rules) does not: 36 of its 150 conflicts are lost and 9 pairs
  are blocked without a conflict.

## Data

The graph was built by replaying the public
[EVTX-ATTACK-SAMPLES](https://github.com/sbousseaden/EVTX-ATTACK-SAMPLES)
captures through [SigmaHQ](https://github.com/SigmaHQ/sigma) rules and four own rules with
[RangeForge](https://github.com/adilalperenciftci/rangeforge). It holds rule ids,
rule titles and event counts, no event content.

Rule ids and titles come from SigmaHQ and are licensed under the
[Detection Rule License 1.1](https://github.com/SigmaHQ/Detection-Rule-License/blob/main/LICENSE.Detection.Rules.md),
except four from RangeForge (Apache-2.0). The author and source file of every
SigmaHQ rule are in `data/rule_authors.tsv`.

Noise values in `sigmis/pulse.py`: [arXiv 2607.28364](https://arxiv.org/abs/2607.28364), Table 2.

Code: Apache-2.0. SigmaHQ rule ids, titles and author names in `data/` stay under
DRL 1.1. Author: Adil Alperen Çiftci, Yalın Office.
