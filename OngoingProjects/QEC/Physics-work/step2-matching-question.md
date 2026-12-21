# Matching on a circuit read from Stim: the question before the code

Matching pairs up fired detectors along a graph whose edges are faults that fire at most two detectors. On the surface-code memory many single faults fire more: a Y error on a data qubit fires the Z checks its X part anticommutes with and the X checks its Z part anticommutes with, and an error on an ancilla between its CNOTs spreads to two data qubits. Ordinary matching treats each such fault as the independent sum of its X part and its Z part, each of which fires only checks of one type, so it becomes edges in two separate graphs rather than one edge that joins an X-check detector to a Z-check detector.

A circuit read from Stim has no code from which to say which detectors are X checks. It does not need one: every fault in the model is a Pauli at a point in the circuit, and the circuit's response is linear in the Pauli, so the X part and the Z part of each fault have responses of their own that add to the fault's response. The split is therefore read off the fault itself.

What has to hold, and how it is checked:

1. For every outcome, the responses of its X part and Z part add, modulo two, to its own response.
2. The matching graph built from the split has the same edges, each with the same observable flip, as the graph Stim builds with `decompose_errors=True`. Edge probabilities agree to first order in p; they differ at second order because Stim turns each depolarizing channel into independent mechanisms while the package keeps its outcomes exclusive.
3. The decisions of the package's matching on all 2^16 detector patterns of two rounds agree with an independent minimum-weight pairing computed in Python on Stim's graph, except where two pairings tie, and the logical failure rate at p = 0.003 is compared with the ordinary-PyMatching figure in Reaudit/experiment.md, 0.004558579545.
4. On one and two rounds, matching's failure rate is at least the optimum's, polynomial by polynomial at low order, and its p^2 coefficient is compared with the optimum's to give the first number of step 2B.
