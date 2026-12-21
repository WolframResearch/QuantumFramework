# Step 2: where matching loses on Stim's surface-code memory, and why

The circuit is Stim's distance-three rotated surface-code Z memory, with every noise channel at the common rate p. Two versions of matching are compared with the optimal decoder:

- **Ordinary PyMatching** is matching on the graph Stim builds with `decompose_errors=True`.
- **Package matching** is matching on the package's own graph, which keeps each X part and each Z part of a fault on one edge.

Both are frozen at p = 0.003, so each one's failure is a polynomial in p. The optimum is the best decision for every detector pattern, made at each p separately.

The two-round experiment has 16 detectors. Four of them, numbers 4, 6, 9 and 11, compare X-check measurements; a Z memory's logical flip is not caused by the errors those checks see. The excess failure of a decoder over the optimum splits exactly into two parts:

- **Lost information.** This is the optimum that sees only the 12 Z-check detectors minus the full optimum. No decoder that ignores the X-check detectors can recover it.
- **Lost decoding.** This is the decoder minus the Z-only optimum.

Ordinary PyMatching's decisions never depend on the X-check detectors. Package matching's depend on them on 191 of the 65,536 patterns, and only where two pairings tie, so it does not use their information in any real way.

## The numbers

Each entry is exact. The p² coefficient is the leading term of the failure as p goes to 0.

| Two rounds | p² coefficient | at p = 0.001 | at p = 0.003 |
|---|---:|---:|---:|
| Optimum | 104652/225 | 0.000458245 | 0.003989776 |
| Optimum, Z-check detectors only | 118996/225 | 0.000515118 | 0.004396861 |
| Package matching | 120798/225 | 0.000523027 | 0.004465670 |
| Ordinary PyMatching | 123476/225 | 0.000534378 | 0.004558580 |

Lost information is 14344/225 in the p² coefficient. Lost decoding is 4480/225 for PyMatching and 1802/225 for package matching.

As a share of PyMatching's excess over the optimum, lost information is 76 % as p goes to 0 and 72 % at p = 0.003. The second figure confirms the plan's 72 %.

As a share of package matching's excess, lost information is 89 % as p goes to 0 and 86 % at p = 0.003. Most of what matching gives up on this circuit is therefore information. Matching's own errors are the smaller part, and the package's graph removes 60 % of them at second order.

On one round every detector is a Z-check detector, so nothing is lost to information. Lost decoding is 2164/225 for PyMatching and 1062/225 for package matching, against an optimum of 65836/225.

## Which fault pairs

At order p², a decoder fails on a pattern when two faults together produce it with the wrong logical flip. Each part of the excess was split by the kind of the two faults, net of the pairs the better decoder gives up in exchange. The parts add up exactly to the totals above. The full lists are in [step2_split.log](step2_split.log) and [step2_split.json](step2_split.json).

**Lost information is mainly Y errors on data qubits.** The largest single item, 32/3 out of 14344/225 ≈ 63.8, is a Y on a data qubit in the step before a round, paired with a flipped readout of a data qubit. The next items are:

- a CX fault that leaves a Y on a data qubit, with a data readout flip, 59/15;
- two data-qubit errors, at least one of them a Y, 23/9 and 7/3;
- CX faults that leave a Z on an X-check ancilla together with an X or Y on a data qubit, 34/15 and 32/15.

In all of them one fault has a Z part. The X-check detectors see that Z part, and seeing it tells the full optimum which of two explanations of the Z-check pattern is the likelier. This is the X-Z correlation the plan expected.

**Lost decoding is mainly a measurement error combined with an error in space.** For PyMatching the largest item, 8 out of 4480/225 ≈ 19.9, is a flipped Z-check ancilla measurement paired with a flipped data readout. Next come an X or Y on a data qubit with a flipped ancilla measurement, 4/3 each and 8/5 each from CX faults.

CX faults that put X on a Z-check ancilla, which spreads to two data qubits, contribute 4/5 each. They are present but are not the main cause. Here the plan's expectation is only partly right: the spreading ancilla faults matter less than the space-time pairs whose two explanations matching weighs as equal or wrongly. Package matching has the same list with every item smaller, mostly halved.

## 2D: the repair in experiment.md, reproduced

The two frozen tables from Reaudit/fixtures.zip were scored with the package's exact routine on the two-round model read from Stim. One is correlation-enabled PyMatching; the other is the same with 16 decisions changed.

Their p² terms are 12647/25 and 107599/225. The difference has degree 130 and begins (6224/225) p² − (3127793/1125) p³. Divided by p², the difference has no root in [0, 1/100] and is positive at 0, so the repair lowers failure for every p in (0, 0.01].

At p = 0.003 the two tables fail 0.004312508452 and 0.004128030424 of the time. Every figure equals the one in experiment.md.

This used the package's internal scoring routine. The public functions cannot yet score a fixed decision table, so "through public functions" is not met.

## Checks

The p² coefficients of both matchings were computed twice, independently:

- in the package, from each decoder's failure polynomial ([step2b_matching.log](step2b_matching.log));
- in Python, by counting fault pairs on Stim's own fault responses ([step2_split.py](step2_split.py)).

The two agree. The rates at 0.001 and 0.003 come from Stim's responses through the exact law checked in step 1. The 2D figures are in [step2d_repair.log](step2d_repair.log).

## Open

- The public functions cannot score a fixed decision table, which 2D needs.
- `QECDecoder[dem]` does not accept a model read from Stim.
- The matching graph is remembered under the model alone. Changing the decoder reference rate after a first call silently reuses the old weights.
