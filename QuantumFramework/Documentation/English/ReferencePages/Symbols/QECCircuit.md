---
Template: Symbol
Name: QECCircuit
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QECCircuit
Keywords: [syndrome extraction, quantum error correction, circuit noise, fault tolerance, transversal gate, cat state, extended rectangle, memory experiment, Stim]
SeeAlso: [QECCode, QECDetectorModel, QECDecoder, QECLogicalErrorRate, QECThreshold, QuantumCircuitOperator]
RelatedTutorials: [LawsOfErrorCorrection]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

## Usage

<code>[QECCircuit]()[*code*, *noise*, *r*]</code> represents the circuit that measures all checks of a code *r* times, with its noise.

<code>[QECCircuit]()[*code*, *noise*]</code> takes the distance of the code as the number of rounds, or one round if the checks are perfect.

<code>[QECCircuit]()[*code*, *part*]</code> gives a circuit for one step of a fault-tolerant calculation, such as a gate on encoded qubits.

<code>[QECCircuit]()[*text*, *value* -> *p*]</code> reads a circuit in the format of the simulator Stim and replaces each error rate *value* by *p*.

<code>[QECCircuit]()[…][*prop*]</code> gives the property *prop* of the circuit.

## Details & Options

- Load the function with ``Needs["Wolfram`QuantumFramework`QEC`"]``.

- The encoded state is prepared without error. In each round the data qubits interact with extra qubits, and these are measured. After the last round all checks are measured once more without error. This last measurement belongs to the experiment but not to the drawing.

- By the [laws of quantum error correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection) the measured $Z$ of an extra qubit is carried backwards through the gates. It becomes the check on the data qubits. If a check uses several extra qubits, the parity of their results counts. For a check with a minus sign, such as `"-ZZI"`, the circuit measures the operator without the sign.

- The *noise* is one of the following, with numbers or symbols as rates:

|   |   |
|---|---|
| `"BitFlip"[p]`, `"Depolarizing"[p]` or other errors on the data qubits | these errors before each round, and perfect checks |
| `{noise, "MeasurementError" -> q}` | errors on the data qubits before each round, such as `"BitFlip"[p]` or `"Depolarizing"[p]`, and each check result is wrong with probability *q* |
| `"Circuit"[p]` | every gate, reset and measurement fails with probability *p* |
| `"Circuit"[<\|place -> rate, …\|>]` | one rate for each kind of place: `"OneQubit"`, `"TwoQubit"`, `"Measurement"`, `"Reset"` and `"Idle"`; a place that is not named has no errors |

- A gate that fails is followed by one of the 3 Pauli errors on its qubit, or of the 15 on its two qubits, all equally probable. A reset that fails gives $\lvert 1\rangle$, and a measurement that fails gives the wrong result. A waiting qubit has errors only if `"Idle"` has a rate.

- The following options can be given for a code with noise:

| Option | Default | Meaning |
|---|---|---|
| `"Extraction"` | `"BareAncilla"` | how checks are measured: with one extra qubit for each check, or `"Transversal"`, with one for each qubit of the check and, for checks on four or more qubits, one more that tests them |
| `"Basis"` | [All]() | which logical errors count in the failure rate: all, or only those that change the logical `"Z"` or `"X"` |

- The following parts can be given in place of the noise:

|   |   |
|---|---|
| `"TransversalGate"[g]` | the gate *g* on every qubit, or between the qubits of two blocks for `"CNOT"`, `"CZ"` and `"SWAP"` |
| `"PauliMeasurement"[P]` | a measurement of the Pauli operator *P* that uses the extra qubits in a cat state |
| `"SteaneCorrection"` | error correction with encoded extra qubits, for a code with separate $X$ and $Z$ checks |
| `"ExtendedRectangle"[g]` | the gate *g* with an error correction of each block before and after it |
| `"FaultTolerant"[gates]` | a circuit in which every gate acts on encoded qubits and is followed by error correction |

- `"SteaneCorrection"`, `"ExtendedRectangle"` and `"FaultTolerant"` need a code with separate $X$ and $Z$ checks, the last two also one logical qubit.

- <code>[QECCircuit]()["CatState"[*m*]]</code> prepares and tests a cat state $(\lvert 0\ldots0\rangle+\lvert 1\ldots1\rangle)/\sqrt2$ of *m* qubits.

- Properties of every circuit:

|   |   |
|---|---|
| `"Diagram"`, `"QuantumCircuitOperator"` | the circuit without noise, as a drawing and as a [QuantumCircuitOperator](); not for an extended rectangle of the gate $T$ |
| `"Instructions"` | the list of its steps |
| `"Qubits"`, `"Depth"`, `"GateCounts"` | its size |

- Properties of a circuit with noise:

|   |   |
|---|---|
| `"Code"`, `"Noise"`, `"Rounds"` | what it was made from |
| `"DetectorModel"` | the table of its faults, a [QECDetectorModel]() |
| `"LogicalErrorRate"` | the probability that a logical error remains after the best correction |
| `"Stim"` | the experiment in the format of Stim, with the first logical $Z$ as its result; for numbers as rates and the default options |

- If a text for Stim is read, all its error rates must be the same number.

- The other parts have properties of their own. `circuit["Properties"]` lists them.

## Basic Examples

The circuit that measures the two checks of the bit-flip code once. The qubits flip with probability $p$ before the round, and each result is wrong with probability $q$:

```wl
circuit = QECCircuit[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, 1]
```

Qubits 1 to 3 hold the state. Qubits 4 and 5 each collect one check:

```wl
circuit["Diagram"]
```

The probability that a logical error remains, for $p$ and $q$ below $1/2$:

```wl
Simplify[circuit["LogicalErrorRate"], 0 < p < 1/2 && 0 < q < 1/2]
```
<!-- => (3 - 2 p) p^2 -->

---

Every gate, reset and measurement fails with probability $p$. The failure rate is still an exact formula:

```wl
QECCircuit[QECCode["BitFlipCode"], "Circuit"[p], 1]["LogicalErrorRate"]
```

It starts linear in $p$, since a failing gate can cause a phase flip, which this code does not see.

## Scope

### Noise

Only the gates on two qubits fail:

```wl
Series[Refine[QECCircuit[QECCode["BitFlipCode"], "Circuit"[<|"TwoQubit" -> p|>], 1]["LogicalErrorRate"], 0 < p < 1/1000], {p, 0, 1}]
```
<!-- => 32 p/15 -->

This is the linear term for noise at every place. The four CNOT gates alone cause it: 8 of the 15 errors after each of them leave an odd number of phase flips on the data qubits at the end. These reverse the logical $X$. No check reports a phase flip, so the decision cannot take it into account.

### Rounds

Without a number of rounds, the distance of the code is taken:

```wl
QECCircuit[QECCode["5QubitCode"], "Circuit"[p]]["Rounds"]
```
<!-- => 3 -->

---

With perfect checks the circuit has no wrong readings, and one round is enough:

```wl
QECCircuit[QECCode["BitFlipCode"], "BitFlip"[p], 1]
```

### Extraction

Two ways to measure the checks of the five-qubit code. The failure rate divided by $p$, for $p=1/1000$ and $p=1/10000$:

```wl
Table[N[QECCircuit[QECCode["5QubitCode"], "Circuit"[p], 1, "Extraction" -> e]["LogicalErrorRate"]/p],
 {e, {"BareAncilla", "Transversal"}}, {p, {1/1000, 1/10000}}]
```

With one extra qubit for each check the ratio hardly changes. One failing gate is enough, because it can spread errors to several data qubits. The second circuit tests its extra qubits, and a run that fails the test is thrown away. In a run that is kept one fault leaves at most one error on the data, up to a product of checks. So a failure needs two faults, and the rate falls as $p^2$.

### Encoded gates

A CNOT gate between each pair of qubits of two Steane blocks is a logical CNOT gate:

```wl
QECCircuit[QECCode["SteaneCode"], "TransversalGate"["CNOT"]]["LogicalAction"]
```
<!-- => X1 -> XX, X2 -> IX, Z1 -> ZI, Z2 -> ZZ -->

---

A Hadamard gate on every qubit of the five-qubit code does not keep the code space:

```wl
QECCircuit[QECCode["5QubitCode"], "TransversalGate"["H"]]["TransversalQ"]
```
<!-- => False -->

The gates $S$ and then $H$ on every qubit do. They take the logical $X$ to $-Y$ and $Z$ to $-X$:

```wl
QECCircuit[QECCode["5QubitCode"], "TransversalGate"[{"S", "H"}]]["LogicalAction"]
```
<!-- => X -> -Y, Z -> -X -->

### Cat states

Prepare four qubits in a cat state and test them with a fifth:

```wl
QECCircuit["CatState"[4]]["Diagram"]
```

### Stim

The bit-flip experiment written for Stim. Each `DETECTOR` names results whose parity is certain without errors:

```wl
text = "R 0 1 2 3 4
X_ERROR(0.1) 0 1 2
CX 0 3 1 3 1 4 2 4
X_ERROR(0.1) 3 4
M 3 4 0 1 2
DETECTOR rec[-5]
DETECTOR rec[-4]
DETECTOR rec[-5] rec[-3] rec[-2]
DETECTOR rec[-4] rec[-2] rec[-1]
OBSERVABLE_INCLUDE(0) rec[-1]";
```

Stim needs a number for the error rate. Here it becomes the symbol $p$, and the failure rate a formula:

```wl
QECCircuit[text, 0.1 -> p]["LogicalErrorRate"]
```
<!-- => 3 p^2 - 2 p^3 for p <= 1/2, else 1 - 3 p^2 + 2 p^3 -->

## Applications

Can one failing gate make a logical CNOT gate fail? The Steane code, with an error correction of both blocks before and after the gate:

```wl
rectangle = QECCircuit[QECCode["SteaneCode"], "ExtendedRectangle"["CNOT"]];
{rectangle["Qubits"], rectangle["Locations"], rectangle["MalignantSingles"]}
```
<!-- => {126, 779, 0} -->

No single Pauli error at any of these places can do this in a run that is kept. A failure needs faults at two places or more.

## Properties and Relations

Read the measurement of the first check backwards. The $Z$ of qubit 4 becomes the check on qubits 1 and 2, times $Z$ of qubit 4:

```wl
gates = QECCircuit[QECCode["BitFlipCode"], "Circuit"[p], 1]["Instructions"][[{2, 3}]];
u = QuantumCircuitOperator[gates]["QuantumOperator"];
u["Dagger"] @ QuantumOperator["Z" -> 4] @ u == QuantumOperator["Z" -> 1] @ QuantumOperator["Z" -> 2] @ QuantumOperator["Z" -> 4]
```
<!-- => True -->

Qubit 4 starts in $\lvert 0\rangle$, where its $Z$ is $+1$. So the result is that of the check.

---

Without noise the circuit gives the syndrome. Flip qubit 1 of an encoded state and run it:

```wl
code = QECCode["BitFlipCode"];
damaged = QuantumOperator["XII"] @ code["Encoder"] @ QuantumState["+"];
result = QECCircuit[code, "Circuit"[p], 1]["QuantumCircuitOperator"][damaged];
Keys[Select[result["Probabilities"], # != 0 &]]
```

In both outcomes the last two qubits read 10:

```wl
code["Syndrome", "XII"]
```
<!-- => {1, 0} -->

---

[QECLogicalErrorRate]() of the code and the noise is that of the circuit:

```wl
QECLogicalErrorRate[QECCode["BitFlipCode"], "Circuit"[p], "Rounds" -> 1] === QECCircuit[QECCode["BitFlipCode"], "Circuit"[p], 1]["LogicalErrorRate"]
```
<!-- => True -->

## Possible Issues

The bit-flip code has distance 1, because it misses a single phase flip. So one round is taken if you give no number:

```wl
QECCircuit[QECCode["BitFlipCode"], "Circuit"[p]]["Rounds"]
```
<!-- => 1 -->

---

Circuits for single steps carry no noise of their own and have no table of faults:

```wl
QECCircuit[QECCode["SteaneCode"], "TransversalGate"["H"]]["DetectorModel"]
```
<!-- => Missing["NotAvailable"] -->

---

The text for Stim uses instructions that [QECCircuit]() cannot read back, such as `CZ`:

```wl
text = QECCircuit[QECCode["BitFlipCode"], "Circuit"[1/100], 1]["Stim"];
QECCircuit[text, 1/100 -> p]
```
