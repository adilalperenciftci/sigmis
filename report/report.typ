#let d = json("../results/benchmark.json")
#let pct(x) = str(calc.round(x * 100)) + "%"
#set page(paper: "a4", margin: (x: 22mm, y: 20mm), numbering: "1")
#set text(font: "Arial", size: 9.5pt, lang: "en")
#set par(justify: false, leading: 0.62em)
#show heading.where(level: 1): set text(size: 11pt)
#show heading: set block(above: 1.1em, below: 0.6em)
#set table(stroke: none, inset: (x: 4pt, y: 3pt))

#text(size: 15pt, weight: "bold")[sigmis: emulator feasibility report]

Selecting non-overlapping detection rules as a maximum independent set on neutral atoms \
Adil Alperen Çiftci, Yalın Office. 23 December 2026. EuroHPC Quantum Access Pilot Call, target system SOL.

= 1. Problem and data
Detection rules overlap: several rules fire on the same event and the analyst handles one activity many times. We connect two rules when they fired on the same event. A largest set of rules with no connection is a maximum independent set (MIS).

The graph comes from real output, not from a random generator. We replayed 270 public attack captures (EVTX-ATTACK-SAMPLES) through the SigmaHQ rules and four rules of our own. The result is 1,010 alerts from #d.rules distinct rules, with #d.conflicts conflicts. #{d.rules - 155} rules have no conflict. The other 155 form 34 connected groups: one of 65 rules, the rest of 2 to 7 rules (90 in total). The exact MIS of the full graph has #d.mis rules. A greedy heuristic also reaches #d.greedy, so these instances are easy for a classical computer. The question here is how faithfully the hardware represents and solves them.

= 2. Method
- *Placement.* Atoms sit on a triangular lattice with 5 µm spacing, inside a 38 µm radius. Simulated annealing (48 seeds for small groups, 16 for larger graphs) minimises wrong pairs: conflicts outside the blockade radius (missing) and non-conflicts inside it (extra). Ties go to the placement whose blockade graph keeps the size of the optimum.
- *Two blockade settings.* 6.83 µm covers nearest neighbours (Rabi frequency 8.53 rad/µs). 9.33 µm also covers second neighbours (1.31 rad/µs) and allows denser graphs.
- *Pulse.* One global 4 µs sequence: amplitude rise, detuning sweep, amplitude fall. The sweep starts at -1.5 times the Rabi frequency. It ends at 17.1 rad/µs for the narrow setting and 1.64 rad/µs for the wide one. The second value is 80% of the interaction at 8.66 µm (2.05 rad/µs). A higher value would let both atoms of such a conflict be excited.
- *Emulation.* Pulser 1.10.3 with the QuTiP backend and the limits of Pulser's `AnalogDevice` model, 1,000 shots, up to 14 atoms without noise and 10 with noise. The noisy shots come from 200 random noise draws with 5 shots each. They add preparation, detection, amplitude, detuning, temperature and atom position errors, with values published for another Pasqal device (FC1, arXiv 2607.28364). They are not SOL calibration data, and dephasing is not included.
- *Scoring.* "Optimal shots" is the share of raw shots that are a maximum independent set of the original graph, before any classical repair. Coin-flip bitstrings give the baseline.

= 3. Results
#let first = d.rows.filter(r => r.radius == "first shell" and r.graph.starts-with("component"))
#let second = d.rows.filter(r => r.radius == "second shell" and r.graph.starts-with("component"))
#let exact(rs) = rs.filter(r => r.missing + r.extra == 0).len()
*Placement.* The wider blockade places #exact(second) of 34 groups with no wrong pair, the narrow one #exact(first) of 34.

#let show-row(r) = (r.graph.replace("component", "group"), str(r.nodes), str(r.edges), str(r.mis), if r.radius == "first shell" {"6.83"} else {"9.33"}, str(r.missing) + " / " + str(r.extra), if "ideal" in r {pct(r.ideal.optimal)} else {"too large"}, if "noisy" in r {pct(r.noisy.optimal)} else {"not run"}, if "random" in r {pct(r.random.optimal)} else {"-"})
#figure(
  table(columns: 9, align: (left, right, right, right, right, right, right, right, right),
    table.hline(stroke: 0.7pt),
    [*Group*], [*Rules*], [*Conflicts*], [*MIS*], [*Radius µm*], [*Missing / extra*], [*Ideal*], [*Noisy*], [*Coin flip*],
    table.hline(stroke: 0.4pt),
    ..d.rows.filter(r => r.nodes > 3).map(show-row).flatten(),
    table.hline(stroke: 0.7pt)),
  caption: [Share of optimal raw shots. "largest, first k" is a connected k-rule part of the 65-rule group.], kind: table)

In two rows at 6.83 µm the noisy share is higher than the ideal one. There the ideal state often holds one atom too many, because a conflict was lost, and a missed detection removes it. This is a readout effect, not better performance.

*Placement choice matters even when no pair is wrong.* At 9.33 µm every placement of groups 2, 3 and 5 in Figure 1 reproduces the conflict graph exactly. The share of optimal shots still ranges from 24% to 42%, 27% to 68% and 44% to 69%. In group 4 every placement misses one conflict and the range is 21% to 65%. Fewer stretched conflicts (atoms at 8.66 µm instead of 5 µm) go with better results in groups 3 and 5. The link is weaker in group 4 and absent in group 2.

*Which conflict is lost matters more than how many.* At 6.83 µm group 5 has two distinct placements with one lost conflict each. One returns the optimum in 93% of shots, the other in 5%, below the coin-flip level, because its lost conflict raises the optimum of the placed graph from 2 to 3.

#figure(image("placements.svg", width: 100%), caption: [Every distinct placement found at 9.33 µm with the lowest number of wrong pairs. Dashed: coin-flip baseline.])

#grid(columns: (1fr, 1.25fr), gutter: 6mm,
  figure(image("largest.svg", width: 100%), caption: [The 65-rule group at 9.33 µm. Red: conflicts lost by the placement. The #second.at(0).extra extra blocked pairs are not drawn.]),
  [
    *The 65-rule group is the hard case.* In its parts at 9.33 µm the share of optimal shots falls from 27% at 8 rules to 11% at 14 rules, against 4% and 0.3% for coin flips. At 6.83 µm it is close to the coin-flip level from 10 rules on. The full group loses #second.at(0).missing of 150 conflicts and blocks #second.at(0).extra pairs that do not conflict. A shot that respects both graphs can hold at most 25 of the 27 rules of the optimum.

    Optimal shots are too rare to count at this size. For more than 16 rules we will use the number of chosen rules minus the conflicts among them, divided by the optimum. The baseline is the score expected when every atom keeps its excitation rate but ignores the others. At 14 rules the emulator gives 0.83 against 0.66.
  ])

= 4. Why emulation is not enough
We ran exact emulation up to 14 atoms. Pasqal's own state-vector emulator reaches about 25 atoms, and we will use it before the matching hardware runs. At 65 atoms only approximate methods remain. They need a reference, and every noise model is an assumption about the machine. Only hardware runs show whether the placement effect survives real noise.

= 5. Limits of this report
No hardware run has been made. SOL's trap layout, repetition rate and noise figures were not available to us, so the sequence will be adapted to the device model CINECA provides. At 9.33 µm the sweep is not fully adiabatic: an isolated atom reaches the excited state in 97% of shots at 4 µs but only 66% at 6 µs. Pulse shape and duration still need tuning in emulation.
