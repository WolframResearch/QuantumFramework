---
Template: Symbol
Name: QECPseudothreshold
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
Flag: Future
URI: Wolfram/QuantumFramework/ref/QECPseudothreshold
Keywords: [pseudothreshold, break-even point, logical error rate, threshold, quantum error correction, stabilizer code, five-qubit code, noise, exact, symbolic]
SeeAlso: [QECLogicalErrorRate, QECThreshold, QECCode, QECDecoder, QECCircuit]
RelatedTutorials: [LawsOfErrorCorrection]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

## Usage

<code>[QECPseudothreshold]()[*code*, *noise*]</code> gives the error rate below which the code fails less often than qubits without a code.

<code>[QECPseudothreshold]()[*code*, *noise*, [All]()]</code> gives a report, with this error rate, the two failure rates that are compared and all points where they meet or change order.

## Details & Options

- Load the function with ``Needs["Wolfram`QuantumFramework`QEC`"]``.

- The [laws of quantum error correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection) give the failure rate of a code as an exact formula in the error rate $p$. A run fails if the decision made from the check results leaves a logical error. The pseudothreshold is where this formula reaches the failure rate without the code. If the probabilities in the noise are polynomials in $p$, each point where the two rates are equal is a root of a polynomial equation. The result is exact if the noise contains no decimal numbers.

- The value is the end of the range that starts at $p=0$ and in which the code fails less often. There the two rates meet, or one jumps past the other. Only values of $p$ up to which the noise keeps growing are searched.

- The *code* is a [QECCode](), and the *noise* one of those listed for [QECLogicalErrorRate](). It must contain exactly one symbol. Several rates can depend on it, as in `<|"X" -> p/10, "Z" -> p|>`.

- The code is compared with the following failure rate, in which $r$ is the probability of an error on one qubit and $k$ the number of logical qubits:

|   |   |
|---|---|
| perfect checks | $1-(1-r)^k$, the probability of an error on at least one of *k* qubits |
| check results can be wrong | $r$, the probability of an error on one qubit before one round |
| `"Circuit"[p]` | *p*, the rate of the faults; if the rates of the faults differ, the symbol itself |

- With `"Basis" -> "Z"` only errors that change a measurement of $Z$ count, in the code and in $r$. With `"X"` it is the same for $X$.

- In the last two rows a whole experiment with several rounds is compared with one error probability. This is a convention, and the value depends on the number of rounds.

- A pseudothreshold is not a threshold. It compares one code with no code. A threshold says when larger and larger codes fail less and less often, see [QECThreshold]().

- If the code decides by the most probable logical effect, which is the default, the decision is the best one at every value of $p$.

- The options are those of [QECLogicalErrorRate]():

| Option | Default | Meaning |
|---|---|---|
| `"Decoder"` | [Automatic]() | the decision |
| `"Rounds"` | [Automatic]() | the number of rounds: 1 for perfect checks, otherwise the distance of the code |
| `"Basis"` | [All]() | count every logical error, or only those that change the logical `"Z"` or `"X"` |
| `"Results"` | `"AllChecks"` | the results that the decision uses |
| `"Extraction"` | `"BareAncilla"` | how checks are measured |
| `"DecoderReach"` | [Automatic]() | the number of errors up to which `"MinimumWeight"` looks |

- If the circuit tests its extra qubits, runs that fail the test are thrown away, and the failure rate of the code is that of the kept runs.

- If there is no such error rate, the result is [Missing]() with a reason. The most common ones are:

|   |   |
|---|---|
| `"EncodingDoesNotHelp"` | the code does not fail less often at small *p* |
| `"NoCrossing"` | the code fails less often at every *p* that the noise allows |
| `"NoPhysicalRange"` | the noise has a negative probability, or one above 1, for every positive *p* |

- The report has the following entries, among others:

|   |   |
|---|---|
| `"Value"` | the pseudothreshold |
| `"LogicalErrorRate"`, `"Reference"` | the failure rates with and without the code |
| `"LowNoiseRatio"` | their ratio for *p* → 0 |
| `"Crossings"`, `"CrossingDirections"` | all points inside the searched range where they meet or change order, and whether the code is then worse, better, or neither |
| `"PhysicalErrorRate"` | the failure rate without the code at the pseudothreshold |
| `"Caveats"` | what the value depends on |
| `"Plot"` | both rates on logarithmic axes |

## Basic Examples

The five-qubit code, when $X$, $Y$ and $Z$ errors are equally probable:

```wl
QECPseudothreshold[QECCode["5QubitCode"], "Depolarizing"[p]]
```
<!-- => (3 - Sqrt[6])/4 -->

If a qubit suffers an error with a probability below this value, about 0.138, five qubits with this code and perfect checks protect the state of one qubit better than a single qubit does.

---

The same for four codes that each protect one qubit against any error on one of their qubits:

```wl
AssociationMap[N[QECPseudothreshold[QECCode[#], "Depolarizing"[p]]] &, {"5QubitCode", "SteaneCode", "ShorCode", "Surface"[3]}]
```
<!-- => <|"5QubitCode" -> 0.1376, "SteaneCode" -> 0.0811, "ShorCode" -> 0.1049, "Surface"[3] -> 0.0975|> -->

They differ, although all have distance 3.

---

A plot of both failure rates. The point marks the pseudothreshold:

```wl
QECPseudothreshold[QECCode["5QubitCode"], "Depolarizing"[p], All]["Plot"]
```

Below it the failure rate of the code falls like $p^2$, that of one qubit like $p$.

## Scope

### Noise

Noise with $Z$ errors ten times as probable as $X$ errors. The value is a root of a polynomial equation:

```wl
value = QECPseudothreshold[QECCode["5QubitCode"], <|"X" -> p/10, "Z" -> p|>]
```

As a number:

```wl
N[value]
```
<!-- => 0.3705 -->

Here $p$ is the probability of a $Z$ error alone. One qubit without the code fails with probability $11p/10$.

---

Noise given as a [QuantumChannel](). There `"Depolarizing"[p]` replaces the state by the fully mixed one with probability $p$, so each of $X$, $Y$ and $Z$ has probability $p/4$, not $p/3$:

```wl
QECPseudothreshold[QECCode["5QubitCode"], QuantumChannel["Depolarizing"[p]]]/QECPseudothreshold[QECCode["5QubitCode"], "Depolarizing"[p]] // Simplify
```
<!-- => 4/3 -->

The noise at the pseudothreshold is the same, only the symbol has another meaning.

### Checks with Errors

Bits flip, and each check result is wrong, both with probability $p$. The code runs for one, two and three rounds:

```wl
Table[N[QECPseudothreshold[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> p}, "Rounds" -> r]], {r, 3}]
```
<!-- => {0.5, 0.129, 0.0626} -->

The code has to survive all rounds, but the comparison is always with the noise of one round. This is why the value falls. With one round a wrong result does no harm, because the last round is always perfect.

### Circuits

Every gate, reset and measurement of the circuit can fail. The five-qubit code with tested extra qubits, for one round and the decision made at $p=1/1000$:

```wl
QECPseudothreshold[QECCode["5QubitCode"], "Circuit"[p], "Rounds" -> 1,
  "Extraction" -> "Transversal", "Decoder" -> {"MaximumLikelihood", 1/1000}] // N
```
<!-- => 0.0014 -->

This is about a hundred times smaller than with perfect checks.

### Report

All points where the two rates meet, and what happens there:

```wl
report = QECPseudothreshold[QECCode["5QubitCode"], "Depolarizing"[p], All];
Transpose[{report["Crossings"], report["CrossingDirections"]}]
```
<!-- => {{(3 - Sqrt[6])/4, "LossOfAdvantage"}, {3/4, "GainOfAdvantage"}} -->

At $p=3/4$ the noise erases the state of every qubit, with or without the code. Only the first point is the pseudothreshold.

## Options

### Basis

The bit-flip code does not help against all errors, but it helps if only a measurement of $Z$ matters:

```wl
Table[QECPseudothreshold[QECCode["BitFlipCode"], "Depolarizing"[p], "Basis" -> b], {b, {All, "Z"}}]
```
<!-- => {Missing["EncodingDoesNotHelp"], 3/4} -->

### Decoder

The five-qubit code when only $Z$ errors happen. The best decision knows this. The decision for the fewest errors does not:

```wl
Table[N[QECPseudothreshold[QECCode["5QubitCode"], "PhaseFlip"[p], "Decoder" -> d]], {d, {Automatic, "MinimumWeight"}}]
```
<!-- => {0.5, 0.1311} -->

### Extraction

With one extra qubit for each check, a single fault in the circuit can cause a logical error of the five-qubit code. At small $p$ the code then fails more often than $p$, and there is no pseudothreshold:

```wl
report = QECPseudothreshold[QECCode["5QubitCode"], "Circuit"[p], All, "Rounds" -> 1, "Decoder" -> {"MaximumLikelihood", 1/1000}];
{report["Value"], report["LowNoiseRatio"]}
```
<!-- => {Missing["EncodingDoesNotHelp"], 8/3} -->

## Applications

A phase-flip code uses three qubits to correct one $Z$ error, but an $X$ error on any of them does harm. Let a fraction $c$ of the errors be $Z$ errors and the rest $X$ errors:

```wl
Table[c -> N[QECPseudothreshold[QECCode["PhaseFlipCode"], <|"Z" -> c p, "X" -> (1 - c) p|>]], {c, {1/2, 2/3, 3/4, 9/10, 1}}]
```

The ratio of the two failure rates at small $p$ explains it:

```wl
Table[QECPseudothreshold[QECCode["PhaseFlipCode"], <|"Z" -> c p, "X" -> (1 - c) p|>, All]["LowNoiseRatio"], {c, {1/2, 2/3, 3/4, 9/10, 1}}]
```

It is $3(1-c)$. The code helps at small $p$ if more than two thirds of the errors are $Z$ errors.

---

Encode each qubit of the five-qubit code again with the same code, and repeat this. Each block of five is corrected on its own, the smallest first. This needs the errors that remain after one correction. The logical $X$, $Y$ and $Z$ errors are again equally probable, because those that change a measurement of $Z$, and those that change one of $X$, both make up two thirds:

```wl
f = Simplify[QECLogicalErrorRate[QECCode["5QubitCode"], "Depolarizing"[p]], 0 < p < 3/4];
Table[Simplify[QECLogicalErrorRate[QECCode["5QubitCode"], "Depolarizing"[p], "Decoder" -> "MinimumWeight", "Basis" -> b] == 2 f/3], {b, {"Z", "X"}}]
```
<!-- => {True, True} -->

So each step replaces the error rate $p$ by the failure rate $f(p)$. Start just below and just above the pseudothreshold:

```wl
ListPlot[Table[NestList[Function[x, f /. p -> x], start, 9], {start, {0.13, 0.145}}], Joined -> True, PlotMarkers -> Automatic,
 DataRange -> {0, 9}, PlotLegends -> {"p = 0.13", "p = 0.145"}, AxesLabel -> {"steps", "failure rate"}]
```

Below it the failure rate goes to zero, above it to $3/4$. For this way of correcting, the pseudothreshold of the five-qubit code is also a threshold. For most codes it is not, because the noise changes its form from step to step.

## Properties and Relations

The value solves the equation between the failure rate and $p$:

```wl
Solve[QECLogicalErrorRate[QECCode["5QubitCode"], "Depolarizing"[p]] == p && 0 < p < 1, p]
```
<!-- => {{p -> 3/4}, {p -> (3 - Sqrt[6])/4}} -->

---

Find the same value by counting errors. Write each Pauli operator on five qubits as pairs of bits, and take all 16 products of the checks:

```wl
checks = Characters[NestList[StringRotateRight, "XZZXI", 3]] /. {"I" -> {0, 0}, "X" -> {1, 0}, "Y" -> {1, 1}, "Z" -> {0, 1}};
products = Mod[Tuples[{0, 1}, 4] . checks, 2];
```

The code corrects no error and the 15 errors on one qubit. It also corrects each of them times a product of checks:

```wl
none = ConstantArray[{0, 0}, 5];
single = Flatten[Table[ReplacePart[none, j -> e], {j, 5}, {e, {{1, 0}, {1, 1}, {0, 1}}}], 1];
corrected = Mod[Flatten[Outer[Plus, products, Prepend[single, none], 1], 1], 2];
```

Add the probabilities of these 256 errors. The rest is the failure rate:

```wl
success = Total[(p/3)^# (1 - p)^(5 - #) &[5 - Count[#, {0, 0}]] & /@ corrected];
Solve[1 - success == p && 0 < p < 3/4, p]
```
<!-- => {{p -> (3 - Sqrt[6])/4}} -->

---

A code with two logical qubits is compared with two qubits without a code:

```wl
Factor[QECPseudothreshold[QECCode["DistanceTwo"[4]], "Depolarizing"[p], All]["Reference"]]
```
<!-- => -((-2 + p) p) -->

This is $1-(1-p)^2$. The code has distance 2. It detects every error on one qubit but cannot tell which one happened, so here it has no pseudothreshold.

## Possible Issues

A code that misses one kind of error can do harm even at small $p$. The bit-flip code sees no phase flips:

```wl
QECPseudothreshold[QECCode["BitFlipCode"], "Depolarizing"[p]]
```
<!-- => Missing["EncodingDoesNotHelp"] -->

At small $p$ it fails twice as often as one qubit:

```wl
QECPseudothreshold[QECCode["BitFlipCode"], "Depolarizing"[p], All]["LowNoiseRatio"]
```
<!-- => 2 -->

---

The noise must contain exactly one symbol:

```wl
Head[QECPseudothreshold[QECCode["5QubitCode"], <|"X" -> px, "Z" -> pz|>]]
```
<!-- => QECPseudothreshold::params, Failure -->

---

With several rounds the best decision can change with $p$ in many places, and there is then no single formula to solve:

```wl
Head[QECPseudothreshold[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> p}, "Rounds" -> 4]]
```
<!-- => QECPseudothreshold::ranges, Failure -->

Name the error rate at which the decision is made:

```wl
N[QECPseudothreshold[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> p}, "Rounds" -> 4, "Decoder" -> {"MaximumLikelihood", 1/1000}]]
```
<!-- => 0.0403 -->

The value belongs to this decision. The best decision at each $p$ can do better.
