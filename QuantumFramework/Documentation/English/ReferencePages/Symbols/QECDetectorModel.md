---
Template: Symbol
Name: QECDetectorModel
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QECDetectorModel
Keywords: [detector error model, quantum error correction, fault, syndrome, measurement error, circuit noise, parity, logical observable]
SeeAlso: [QECCode, QECCircuit, QECDecoder, QECLogicalErrorRate, QuantumChannel]
RelatedTutorials: [LawsOfErrorCorrection]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

## Usage

<code>[QECDetectorModel]()[*code*, *noise*, *r*]</code> gives the table of all faults in *r* noisy rounds of checks: what each fault changes, and how probable it is.

<code>[QECDetectorModel]()[*code*, *noise*]</code> takes the distance of the code as the number of rounds, or one round if the checks are perfect.

<code>[QECDetectorModel]()[<|"DetectorMatrix" -> *d*, "ObservableMatrix" -> *l*, "Probabilities" -> *p*|>]</code> represents a table of faults that was measured.

<code>[QECDetectorModel]()[…][*prop*]</code> gives the property *prop* of the table.

## Details & Options

- Load the function with ``Needs["Wolfram`QuantumFramework`QEC`"]``.

- A detector compares a check with its value one round earlier, and in the first round with its value in the encoded state. It is 0 if the two agree and 1 if they differ. After the noisy rounds the checks are measured once more without error, so $m$ checks and $r$ rounds give $m(r+1)$ detectors. Perfect checks need no further measurement, and there are $mr$ detectors.

- Without faults every detector is 0. Each Pauli fault changes certain detectors and reverses the sign of certain logical operators, whatever the encoded state is. If there are several faults, an effect remains if an odd number of them has it.

- By the [laws of quantum error correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection) the average sign of a detector is a product with one factor for each place where a fault can happen. The averages of all products of these signs and of the sign changes of the logical operators give the probability of every outcome. If the extra qubits are tested, the signs of the tests belong to the products too.

- For each list of detectors a [QECDecoder]() then chooses a change of the logical operators. The failure rate is the probability that this choice is wrong.

- The *noise* is written as for [QECCircuit]().

- The table has a row for each fault:

|   |   |
|---|---|
| `"DetectorMatrix"` | the detectors that it changes |
| `"ObservableMatrix"` | the logical operators whose sign it reverses: first $X$ of every logical qubit, then $Z$ |
| `"HeraldMatrix"` | the tests of the extra qubits that it changes, if there are any |
| `"Probabilities"` | its probability |
| `"Locations"` | its place |

- Different faults at one place exclude each other, such as the 15 errors after a gate on two qubits. Faults at different places are independent. Faults that change nothing have no row.

- In a measured table, row *i* of *d* says which detectors fault *i* changes, row *i* of *l* which logical operators it changes, and entry *i* of *p* is its probability. The faults are independent. With `"Locations" -> {label1, label2, ...}`, faults with the same label exclude each other. The [QECDecoder]() made from the table decides for a circuit with as many detectors and logical operators, in the same order.

- A place is given as <code>{"Data", *round*, *qubit*}</code> for an error between the rounds. For a fault in the circuit it is <code>{*kind*, *i*}</code>, with the number *i* of the step in the circuit. For a waiting qubit it is <code>{"Idle", *layer*, *qubit*}</code>.

- Other properties:

|   |   |
|---|---|
| `"Faults"`, `"Detectors"`, `"Observables"` | the numbers of rows, detectors and logical operators |
| `"LocationCounts"` | the number of places of each kind |
| `"DetectorRates"`, `"ObservableRates"` | the probability that each detector is 1, and that each logical operator is changed |
| `"UndetectableFaults"` | the places of faults that change a logical operator, but no detector and no test |
| `"LogicalErrorRate"` | the probability that a logical error remains after the best correction, among the runs that are kept |
| <code>"LogicalErrorRate", *decoder*</code> | the same for another decision, such as a [QECDecoder]() |
| <code>"LogicalErrorRate", *n*</code> | an estimate from *n* random runs |
| `"Acceptance"` | the probability that a run is kept, if the circuit tests its extra qubits |
| `"Stim"` | the experiment in the format of the simulator Stim, as for [QECCircuit]() |

- The following options can be given:

| Option | Default | Meaning |
|---|---|---|
| `"Extraction"` | `"BareAncilla"` | how checks are measured, as for [QECCircuit]() |
| `"Basis"` | [All]() | keep both logical operators, or only `"Z"` or `"X"` |
| `"Results"` | `"AllChecks"` | keep all detectors, or with `"ReadoutChecks"` only those of the $Z$ checks for `"Basis" -> "Z"` and of the $X$ checks for `"X"`; for codes with separate $X$ and $Z$ checks |

- A symbol can be replaced by a number afterwards, as in `model /. p -> 1/100`.

## Basic Examples

The bit-flip code, with one noisy round of checks. Each qubit flips with probability $p$, and each result is wrong with probability $q$:

```wl
model = QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, 1]
```

Five things can go wrong. For each the table shows the four detectors, the logical $X$ and $Z$, and the probability:

```wl
TableForm[Transpose[{model["DetectorMatrix"], model["ObservableMatrix"], model["Probabilities"]}],
 TableDepth -> 2, TableHeadings -> {{"flip of qubit 1", "flip of qubit 2", "flip of qubit 3", "wrong result, check 1", "wrong result, check 2"},
   {"detectors", "logical X, Z", "probability"}}]
```

The first two detectors belong to the noisy round, the last two to the perfect one. A flip changes a check for good, so each check that sees it differs once. A wrong result differs from the value before it and from the value after it.

---

The probability that each detector is 1:

```wl
model = QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, 1];
model["DetectorRates"]
```

The first detector has three factors, two for the flips that change it and one for the wrong result.

---

The probability that a logical error remains after the best correction:

```wl
model = QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, 1];
Simplify[model["LogicalErrorRate"], 0 < p < 1/2 && 0 < q < 1/2]
```
<!-- => (3 - 2 p) p^2 -->

## Scope

### Rounds

Three noisy rounds and the perfect one, with $q=p$:

```wl
QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> p}, 3]["DetectorRates"]
```

In the first round one wrong result can change a detector, in the next two there are two. In the perfect round only a wrong result of the round before it is left.

---

With perfect checks the table has one row for each error of each qubit:

```wl
QECDetectorModel[QECCode["BitFlipCode"], "BitFlip"[p], 1]
```

### Faults in the circuit

Every gate, reset and measurement can fail:

```wl
model = QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[p], 1];
model["LocationCounts"]
```
<!-- => Reset 2, TwoQubit 4, Measurement 2 -->

```wl
model["DetectorRates"]
```

The factor $1-16p/15$ belongs to a CNOT gate: 8 of its 15 errors, each with probability $p/15$, change the detector.

### One logical operator

Keep only the logical $Z$:

```wl
QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, 1, "Basis" -> "Z"]["ObservableMatrix"]
```
<!-- => {{0}, {0}, {1}, {0}, {0}} -->

### Runs that are thrown away

If the circuit tests its extra qubits, a run that fails the test is thrown away. The part that is kept for the five-qubit code:

```wl
QECDetectorModel[QECCode["5QubitCode"], "Circuit"[1/1000], 1, "Extraction" -> "Transversal"]["Acceptance"] // N
```
<!-- => 0.9797 -->

### Other decisions

Never correct anything. The rate is then the probability that the logical $Z$ is changed or a detector is 1, because an answer is given only if all detectors are 0:

```wl
model = QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, 1];
Factor[1 - model["LogicalErrorRate", <|{0, 0, 0, 0} -> {0, 0}|>]]
```

Success means that nothing happened: no flip and no wrong result.

## Applications

Which single faults does the bit-flip code miss when gates can fail?

```wl
circuit = QECCircuit[QECCode["BitFlipCode"], "Circuit"[p], 1];
model = circuit["DetectorModel"];
Tally[model["UndetectableFaults"]]
```

These are steps 2, 3, 6 and 7 of the circuit:

```wl
circuit["Instructions"][[{2, 3, 6, 7}]]
```
<!-- => the four CNOT gates -->

After each CNOT gate two of the 15 errors go unnoticed and change the logical $X$. At the end of the circuit they leave one phase flip on the data qubits, and all results are right.

## Properties and Relations

The table gives the same probabilities as density matrices. Add up all sets of the five faults:

```wl
model = QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, 1];
table = Join[model["DetectorMatrix"], model["ObservableMatrix"], 2];
rates = model["Probabilities"];
fromFaults = Merge[Table[Mod[set . table, 2] -> Times @@ (rates^set (1 - rates)^(1 - set)), {set, Tuples[{0, 1}, 5]}], Total];
```

Then run the circuit on the encoded $\lvert 0\rangle$, with a [QuantumChannel]() for each fault, and read the probabilities of the 32 results from the density matrix:

```wl
flip[r_, qubits_] := Table[QuantumChannel["BitFlip"[r]] -> i, {i, qubits}];
gates = {"CNOT" -> {1, 4}, "CNOT" -> {2, 4}, "CNOT" -> {2, 5}, "CNOT" -> {3, 5}};
final = QuantumCircuitOperator[Join[flip[p, {1, 2, 3}], gates, flip[q, {4, 5}]]][QuantumState["00000"]];
probabilities = Simplify[Diagonal[Normal[final["DensityMatrix"]]], 0 < p < 1 && 0 < q < 1];
```

Qubits 4 and 5 hold the noisy results. Qubits 1 to 3 give the perfect ones and the logical $Z$, which is $Z$ of qubit 3:

```wl
outcome[{x1_, x2_, x3_, r1_, r2_}] := Mod[{r1, r2, r1 + x1 + x2, r2 + x2 + x3, 0, x3}, 2];
fromMatrices = Merge[Thread[outcome /@ Tuples[{0, 1}, 5] -> probabilities], Total];
Union[Table[Simplify[fromFaults[k] - fromMatrices[k]], {k, Keys[fromFaults]}]]
```
<!-- => {0} -->

---

The probability of a detector is that of an odd number of the faults that change it. The first detector is changed by the flips of qubits 1 and 2 and by a wrong result:

```wl
model = QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, 1];
odd = 2 p (1 - p) (1 - q) + ((1 - p)^2 + p^2) q;
Simplify[odd == First[model["DetectorRates"]]]
```
<!-- => True -->

---

The table belongs to a circuit:

```wl
circuit = QECCircuit[QECCode["BitFlipCode"], "Circuit"[p], 1];
circuit["DetectorModel"]["Probabilities"] === QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[p], 1]["Probabilities"]
```
<!-- => True -->

## Possible Issues

The exact failure rate is a sum over all outcomes. For many detectors it is refused:

```wl
model = QECDetectorModel[QECCode["Surface"[3]], "Circuit"[1/200], 3, "Basis" -> "Z"];
model["LogicalErrorRate"]
```

An estimate from random runs is still possible:

```wl
SeedRandom[1];
model["LogicalErrorRate", 2000]
```
