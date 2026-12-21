# Step 1: the physics question, written before any code

## The circuit

Stim's generated `surface_code:rotated_memory_z` at distance 3 (Gidney, "Stim: a fast stabilizer circuit simulator", arXiv:2103.02202, which ships the generator). Nine data qubits on a 3 by 3 grid and eight measurement qubits: four measure weight-4 or weight-2 Z checks, four measure X checks. The logical qubit is prepared in |0⟩ by resetting every data qubit, then r rounds of syndrome extraction run, then every data qubit is measured in Z. The observable is the product of Z over one column of three data qubits, read from the final data measurements.

One round is the standard schedule used in experiments: reset the measurement qubits, Hadamard the X-check ones, four layers of CNOTs in which every check touches each of its data qubits once (X-check qubit as control, Z-check qubit as target), Hadamard the X-check ones again, measure and reset all eight. The order of the four CNOT layers is the one that points the two-data-qubit errors from a measurement-qubit fault (hook errors) across the logical operator they could otherwise shorten (Tomita and Svore, arXiv:1404.3747).

Detectors, as Stim declares them. Round 1: the four Z checks alone, since they read +1 on the prepared state; the X checks read random values in round 1 and give no detector. Rounds 2 to r: all eight checks, each compared with the same check one round earlier. At the end: each Z check compared with the product of its data qubits as read in the final measurement. So r = 1, 2, 3 have 8, 16, 24 detectors, and the X-check detectors are 4, 6, 9, 11 for r = 2 (rounds 2 and later only).

## The faults

Every noise channel has the same probability p.

- After every reset (data at the start, measurement qubits after every measure-and-reset): X with probability p.
- Before each round, on each data qubit: one-qubit depolarizing, X, Y or Z each with probability p/3.
- After each Hadamard: one-qubit depolarizing on that qubit.
- After each CNOT: two-qubit depolarizing, each of the 15 non-identity two-qubit Paulis with probability p/15.
- Before each measurement: X with probability p, which flips the outcome.

Each channel is one location, and its outcomes are mutually exclusive: at most one of X, Y, Z (or of the 15) happens there. Locations are independent of each other.

## What correlations to expect

- A measurement flip fires the same check's detector in two consecutive rounds (or the last round's and the final readout's).
- An X on a data qubit fires the neighbouring Z checks, from the next round onwards; a Z on a data qubit fires the neighbouring X checks, but only where X-check detectors exist. A Y does both at once. So a Y data error can light Z-check and X-check detectors together only when it happens in time to be seen by an X check of round 2 or later. In the one-round circuit there are no X-check detectors at all and a Y looks exactly like an X.
- A fault on a measurement qubit midway through its four CNOTs is copied onto the data qubits that check has still to touch, so one fault becomes two data errors (a hook). On a Z-check qubit (the CNOT target) a Z or Y is what spreads, as Z on the remaining data, which no Z check sees. On an X-check qubit (the control) an X or Y spreads, as X on the remaining data, which the Z checks do see and which can flip the observable.
- A two-qubit depolarizing outcome on a CNOT between a data qubit and a measurement qubit can act on both at once, so it combines a data error with a flipped or spread measurement.

None of these is visible in the firing rate of one detector alone. A decoder reads the joint pattern, so the joint law is what has to agree.

## The expected leading order of the logical failure

The circuit-level distance of this memory is 3: no single fault flips the observable without firing a detector, and no pair of faults does either (with this CNOT order the hooks do not shorten the distance; Tomita and Svore, arXiv:1404.3747). An optimal decoder therefore corrects every single fault, and a logical failure needs at least two faults at distinct locations whose combined pattern is more likely explained by faults of the opposite logical effect. The failure probability should start at order p², as c p² with c a sum over pairs of faults of their probability coefficients (which carry factors 1/3, 1/15 and 1), so c is a rational number. Because it is a sum over many pairs, c should be in the hundreds: the outside review reports 11628/25 = 465.12 for the optimal decoder on two rounds, which would put the failure at about 4.7 × 10⁻⁴ at p = 0.001, close to the stated optimum of 4.58 × 10⁻⁴.

Two predictions follow and will be checked. Discarding the X-check detectors should cost failure probability already at order p², because a Y error is then indistinguishable from an X error together with an extra unseen Z, and some pairs that the full decoder resolves become ambiguous. And a decoder whose choices were made at p = 0.003 need not be optimal as p goes to 0, since a choice that balances a p² against a p³ term at one rate can be the wrong one at a smaller rate; its p² coefficient can only be larger than or equal to the optimum's.
