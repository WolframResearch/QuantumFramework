---
Template: Symbol
Name: QECLogicalErrorRate
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QECLogicalErrorRate
Keywords: [logical error rate, quantum error correction, failure probability, decoder, maximum likelihood, majority vote, stabilizer code, noise, exact, symbolic]
SeeAlso: [QECCode, QECCircuit, QECDetectorModel, QECDecoder, QECThreshold]
RelatedTutorials: [LawsOfErrorCorrection]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

## Usage

<code>[QECLogicalErrorRate]()[*code*, *noise*]</code> gives the probability that a logical error remains after the correction. The result is exact, and a formula if the error rates are symbols.

<code>[QECLogicalErrorRate]()[*code*, *noise*, *n*]</code> estimates this probability from *n* random runs.

<code>[QECLogicalErrorRate]()[*code*, *noise*, [All]()]</code> gives a report, with the exact rate, the decision it belongs to and the part of the runs that is kept.

<code>[QECLogicalErrorRate]()[*code*, *noise*, *n*, [All]()]</code> gives the report of an estimate from *n* random runs.

## Details & Options

- Load the function with ``Needs["Wolfram`QuantumFramework`QEC`"]``.

- The rate rests on the [laws of quantum error correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection). Each observable is followed backwards through noise and checks. The average signs found in this way give the probability of every set of results together with every logical effect. Errors with the same results can still differ by a logical operator, and this is their logical effect. For each set of results a decision undoes one effect. The rate is the probability of all other effects.

- A correction succeeds if it restores every encoded state. Every other outcome is a failure, also one that leaves some states unchanged, such as a logical $Z$ on the logical $|0\rangle$. The option `"Basis"` counts only the errors that change one readout.

- If no decision is named, the most probable logical effect is undone, given the results of all checks. No other decision that uses the same results fails less often. With `"Basis"` it is the most probable effect on that readout. If the error rate is a symbol, this is the best decision at every value of it, and the formula can have several ranges.

- The *code* is a [QECCode](). The *noise* is one of the following, with numbers or symbols as rates:

|   |   |
|---|---|
| `"BitFlip"[p]`, `"PhaseFlip"[p]`, `"BitPhaseFlip"[p]` | each qubit suffers $X$, or $Z$, or $Y$, with probability *p* |
| `"Depolarizing"[p]` | each qubit suffers $X$, $Y$ or $Z$, each with probability *p*/3 |
| `<\|"X" -> px, "Y" -> py, "Z" -> pz\|>` | the three probabilities one by one |
| a one-qubit [QuantumChannel]() | the same, read from the channel, which must consist of Pauli errors |
| `{noise, "MeasurementError" -> q}` | any of these, and each check result is wrong with probability *q*; with *q* = 0 the checks count as perfect |
| `"Circuit"[p]` | every gate, reset and measurement of the noisy rounds fails with probability *p*; waiting qubits suffer no noise |

- With the first four kinds of noise the checks are perfect. With the last two, several rounds of noise and checks are followed by a last round without noise. The rate is that of the whole experiment, not of one round.

- Decimal rates are read as the fractions they stand for, and the answer is given as a decimal.

- The following options can be given:

| Option | Default | Meaning |
|---|---|---|
| `"Decoder"` | [Automatic]() | the decision |
| `"Rounds"` | [Automatic]() | the number of rounds: 1 for perfect checks, otherwise the distance of the code, which is the smallest number of qubits on which an error can change the logical state unseen |
| `"Basis"` | [All]() | count every logical error, or only those that change the logical `"Z"` or `"X"` |
| `"Results"` | `"AllChecks"` | the results that the decision uses, or `"ReadoutChecks"`: only the $Z$ checks for `"Basis" -> "Z"`, only the $X$ checks for `"X"`, if check results can be wrong |
| `"Extraction"` | `"BareAncilla"` | how checks are measured: with one extra qubit for each check, or `"Transversal"`, with one for each qubit of the check and, for checks on four or more qubits, one more that tests them |
| `"DecoderReach"` | [Automatic]() | the number of errors up to which `"MinimumWeight"` looks |

- The option `"Decoder"` takes the following values:

|   |   |
|---|---|
| [Automatic]() or `"MaximumLikelihood"` | the most probable logical effect, at every value of the rates |
| `{"MaximumLikelihood", p0}` | for a symbol as rate: the most probable logical effect at the error rate *p0*, kept for all other rates |
| `"MinimumWeight"` | the error on the fewest qubits, up to `"DecoderReach"`, for perfect checks |
| `"Matching"` | a most likely set of faults, found by joining the changed results in pairs, or one of them to the edge of the code; only for noise made of independent faults that each change at most two results |
| a [QECDecoder]() | the decision of this decoder |

- All runs are kept unless the circuit tests its extra qubits, as with `"Extraction" -> "Transversal"`. Runs that fail the test are then thrown away, and the rate is that of the kept runs.

- The report has the following entries:

|   |   |
|---|---|
| `"Rate"` | the probability of a logical error in a kept run |
| `"Acceptance"` | the probability that a run is kept |
| `"Failure"` | the probability that a run is kept and has a logical error, for an exact rate |
| `"NearTies"` | the number of cases in which the arithmetic could not separate two probabilities |
| `"Accepted"`, `"Shots"` | the numbers of kept and of all runs, for an estimate |
| `"Decision"` | the results used, the rule, the choice in a tie, the rates at which the rule is made, and the runs kept. The rates are `"Decoder"` if the decision was made from a table with other faults or probabilities than those of the experiment |

- An exact rate is a sum over all sets of results and logical effects. If it needs more than `$QECLimits["Results"]` numbers, or with symbols more than `$QECLimits["SymbolicTerms"]`, it is refused.

## Basic Examples

The bit-flip code protects one qubit with three. Each qubit flips with probability $p$, and the checks are perfect:

```wl
QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[p]]
```
<!-- => 3 p^2 - 2 p^3 for p <= 1/2, else 1 - 3 p^2 + 2 p^3 -->

Up to $p=1/2$ the best decision is the majority vote, which fails if two or three qubits flip. At $p=1/2$ three flips are as probable as none. Beyond it the opposite decision is better.

---

Compare with one unprotected qubit, which fails with probability $p$:

```wl
Plot[Evaluate[{QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[p]], p}], {p, 0, 1/2},
 PlotLegends -> {"three qubits", "one qubit"}, AxesLabel -> {"p", "failure rate"}]
```

The code fails less often at every $p$ between 0 and $1/2$.

---

An estimate from 20,000 random runs, for a code on 25 qubits:

```wl
SeedRandom[1];
QECLogicalErrorRate[QECCode["Surface"[5]], "Depolarizing"[1/20], 20000]
```
<!-- => 0.0105 -->

## Scope

### Noise

The five-qubit code when $X$, $Y$ and $Z$ errors are equally probable:

```wl
QECLogicalErrorRate[QECCode["5QubitCode"], "Depolarizing"[p]]
```
<!-- => 10 p^2 - ... for p <= 3/4 -->

At small $p$ every error on one qubit is corrected, and every error on two qubits causes a logical error. There are 90 of these, each with probability close to $p^2/9$, which gives the first term $10p^2$.

---

A [QuantumChannel]() as noise:

```wl
QECLogicalErrorRate[QECCode["BitFlipCode"], QuantumChannel["BitFlip"[p]]]
```
<!-- => as "BitFlip"[p] -->

---

Errors that are not equally probable, here $Z$ ten times as probable as $X$ in the Steane code. The first term at small $p$:

```wl
Series[Refine[QECLogicalErrorRate[QECCode["SteaneCode"], <|"X" -> p/10, "Z" -> p|>], 0 < p < 1/1000], {p, 0, 2}]
```

Almost all of it comes from two $Z$ errors, which cause a logical error on each of the 21 pairs of qubits.

### Wrong check results

Each check result is wrong with probability $q$. The checks are measured once, then once more without errors:

```wl
Simplify[QECLogicalErrorRate[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, "Rounds" -> 1], 0 < p < 1/2 && 0 < q < 1/2]
```
<!-- => (3 - 2 p) p^2 -->

The rate does not depend on $q$. All flips come before the first measurement, so the perfect last round shows all there is to know about them.

---

With two rounds the qubits can flip before each. The first results then help to tell when a flip happened, as long as they can be trusted:

```wl
Plot[Evaluate[QECLogicalErrorRate[QECCode["BitFlipCode"], {"BitFlip"[1/100], "MeasurementError" -> q}, "Rounds" -> 2]], {q, 0, 1/50},
 AxesLabel -> {"q", "failure rate"}, PlotRange -> {0, Automatic}]
```

The rate rises until $q=p(1-p)$, just below $1/100$. From there to $q=1/2$ the first round no longer helps.

### Gates that fail

Every gate, reset and measurement fails with probability $p$. The first term of the rate at small $p$, for one round:

```wl
rate = QECLogicalErrorRate[QECCode["BitFlipCode"], "Circuit"[p], "Rounds" -> 1];
Series[Refine[rate, 0 < p < 1/1000], {p, 0, 1}]
```
<!-- => 32 p/15 + O[p]^2 -->

It is linear in $p$. A faulty gate can cause a phase flip, which this code does not see.

### Report

The report states the decision to which the rate belongs:

```wl
Dataset[QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[1/10], All]]
```

## Options

### Decoder

A table of corrections made at $p=1/1000$ and kept for all $p$ is the majority vote:

```wl
QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[p], "Decoder" -> {"MaximumLikelihood", 1/1000}]
```
<!-- => 3 p^2 - 2 p^3 -->

This holds at every $p$. The default is better above $p=1/2$, because it changes its corrections there.

---

The rule `"MinimumWeight"` undoes the error on the fewest qubits. The default and this rule for the Steane code, at small $p$:

```wl
Table[Series[Refine[QECLogicalErrorRate[QECCode["SteaneCode"], "Depolarizing"[p], "Decoder" -> d], 0 < p < 1/1000], {p, 0, 2}],
 {d, {"MaximumLikelihood", "MinimumWeight"}}]
```
<!-- => 49 p^2/3, 21 p^2 -->

The second rate is higher because the rule looks only for errors on one qubit here. It gives up on the other results, and this counts as a failure.

### DecoderReach

If `"MinimumWeight"` looks for errors on up to two qubits, it has an answer for every result of the Steane code:

```wl
Series[QECLogicalErrorRate[QECCode["SteaneCode"], "Depolarizing"[p], "Decoder" -> "MinimumWeight", "DecoderReach" -> 2], {p, 0, 2}]
```

### Rounds

More rounds give the noise more time to act:

```wl
Table[QECLogicalErrorRate[QECCode["BitFlipCode"], {"BitFlip"[1/100], "MeasurementError" -> 1/100}, "Rounds" -> r], {r, 3}] // N
```

### Basis

Count only the errors that change the logical $Z$ of the Steane code, then all errors, at small $p$:

```wl
Table[Series[Refine[QECLogicalErrorRate[QECCode["SteaneCode"], "Depolarizing"[p], "Basis" -> b], 0 < p < 1/1000], {p, 0, 2}], {b, {"Z", All}}]
```
<!-- => 28 p^2/3, 49 p^2/3 -->

A phase flip does not change the logical $Z$. Of the three kinds of error only two count, so the first rate is lower.

### Results

With `"ReadoutChecks"` the decision uses only the checks made of the counted operator, here the $Z$ checks. This needs a code in which every check consists only of $X$ or only of $Z$. The sum is then much smaller, here for the surface code with 9 qubits and two rounds:

```wl
QECLogicalErrorRate[QECCode["Surface"[3]], {"Depolarizing"[1/100], "MeasurementError" -> 1/100},
  "Rounds" -> 2, "Basis" -> "Z", "Results" -> "ReadoutChecks"] // N
```
<!-- => 0.00284 -->

The other checks can hold some information about these errors, because a $Y$ error is seen by both kinds. The rate is therefore never below that of the default.

### Extraction

Measure each check of the five-qubit code with one extra qubit, or with one for each qubit of the check and one more that tests them. The test compares two of the extra qubits, and a run that fails it is thrown away. At this small $p$ no single fault then causes a logical error in a kept run:

```wl
Table[N[QECLogicalErrorRate[QECCode["5QubitCode"], "Circuit"[1/1000], "Rounds" -> 1, "Extraction" -> e]],
 {e, {"BareAncilla", "Transversal"}}]
```
<!-- => {0.002925, 0.000721} -->

## Applications

Repetition codes of 3, 5 and 7 qubits. Longer codes fail less often for $0<p<1/2$:

```wl
Plot[Evaluate[Table[QECLogicalErrorRate[QECCode["Repetition"[n]], "BitFlip"[p]], {n, {3, 5, 7}}]], {p, 0, 1/2},
 PlotLegends -> {"n = 3", "n = 5", "n = 7"}, AxesLabel -> {"p", "failure rate"}]
```

---

A term linear in $p$ says that a single fault can cause a logical error. The two circuits of the example for `"Extraction"`, on logarithmic axes:

```wl
ListLogLogPlot[Table[{p, N[QECLogicalErrorRate[QECCode["5QubitCode"], "Circuit"[p], "Rounds" -> 1, "Extraction" -> e]]},
  {e, {"BareAncilla", "Transversal"}}, {p, {1/10000, 1/3000, 1/1000, 1/300, 1/100}}],
 Joined -> True, PlotMarkers -> Automatic, PlotLegends -> {"one extra qubit", "one for each qubit"}, AxesLabel -> {"p", "failure rate"}]
```

The first rate falls in proportion to $p$ and the second in proportion to $p^2$. The second circuit is larger, so it is the better choice only if $p$ is small enough.

## Properties and Relations

Up to $p=1/2$ the rate of a repetition code with an odd number of qubits is the probability that more than half of them flip:

```wl
Simplify[QECLogicalErrorRate[QECCode["Repetition"[5]], "BitFlip"[p]] ==
  Sum[Binomial[5, j] p^j (1 - p)^(5 - j), {j, 3, 5}], 0 < p < 1/2]
```
<!-- => True -->

---

Calculate the rate of the bit-flip code with density matrices. The circuit on the page of [QuantumCircuitOperator]() encodes qubit 1 in qubits 1 to 3, lets each flip, decodes, and corrects qubit 1 by a majority vote. Here qubit 1 starts maximally entangled with qubit 4, which suffers no noise:

```wl
encode = QuantumCircuitOperator[{"CNOT" -> {1, 2}, "CNOT" -> {1, 3}}];
noise = QuantumCircuitOperator[QuantumChannel["BitFlip"[p]] -> # & /@ {1, 2, 3}];
decode = QuantumCircuitOperator[{"CNOT" -> {1, 2}, "CNOT" -> {1, 3}, "Toffoli" -> {2, 3, 1}}];
pair = QuantumState["PhiPlus"];
corrected = QuantumPartialTrace[QuantumCircuitOperator[{pair -> {1, 4}, encode, noise, decode}][], {2, 3}];
```

The probability that the pair is no longer in its first state:

```wl
failure = Expand[Simplify[1 - Tr[Normal[corrected["DensityMatrix"]] . Normal[pair["DensityMatrix"]]], 0 < p < 1]]
```
<!-- => 3 p^2 - 2 p^3 -->

Both calculations give the same rate up to $p=1/2$:

```wl
Simplify[failure == QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[p]], 0 < p <= 1/2]
```
<!-- => True -->

The circuit takes the majority at every $p$. Above $p=1/2$ its rate is that of the fixed decision in the example for `"Decoder"`.

---

Find the rate for two rounds with wrong results by adding up all sets of faults. Each of the three qubits can flip before each round, and each of the two results of a round can be wrong. The last measurement is perfect, so the results of the second round add nothing to it and can be left out. Eight possible faults remain:

```wl
checks = {{1, 1, 0}, {0, 1, 1}};
run[faults_] := With[{first = faults[[1 ;; 3]], second = faults[[4 ;; 6]], wrong = faults[[7 ;; 8]]},
  {Mod[{checks . first + wrong, checks . (first + second)}, 2], Mod[Last[first + second], 2]} ->
   Times @@ (p^Take[faults, 6] (1 - p)^(1 - Take[faults, 6])) Times @@ (q^wrong (1 - q)^(1 - wrong))]
```

Each run gives the results of both rounds, whether the logical $Z$ has changed, and the probability. Add the probabilities of equal runs, and for each set of results keep the larger one:

```wl
joint = Merge[run /@ Tuples[{0, 1}, 8], Total];
best = Total[Max /@ GroupBy[Normal[joint], #[[1, 1]] &, Map[Last]]];
```

One minus this sum is the rate, here at $p=1/100$ and three values of $q$:

```wl
Table[1 - best == QECLogicalErrorRate[QECCode["BitFlipCode"], {"BitFlip"[p], "MeasurementError" -> q}, "Rounds" -> 2],
 {p, {1/100}}, {q, {1/1000, 1/100, 1/10}}]
```
<!-- => {{True, True, True}} -->

---

An estimate scatters around the exact rate. The difference in units of the standard error, for 100,000 runs:

```wl
SeedRandom[2];
exact = QECLogicalErrorRate[QECCode["Surface"[3]], "Depolarizing"[1/20]];
N[(QECLogicalErrorRate[QECCode["Surface"[3]], "Depolarizing"[1/20], 100000] - exact)/Sqrt[exact (1 - exact)/100000]]
```

---

The pseudothreshold, a property of [QECCode](), is the error rate at which this rate reaches that of one unprotected qubit:

```wl
QECCode["5QubitCode"]["Pseudothreshold", "Depolarizing"[p]]
```
<!-- => (3 - Sqrt[6])/4 -->

## Possible Issues

The bit-flip code sees no phase flips. It has three qubits on which one can happen, so for $0<p<1/2$ it does worse than one unprotected qubit:

```wl
QECLogicalErrorRate[QECCode["BitFlipCode"], "PhaseFlip"[p]]
```
<!-- => 3 p - 6 p^2 + 4 p^3 for p <= 1/2 -->

---

With wrong check results the number of rounds is the distance of the code, unless you give it. The bit-flip code has distance 1, because it misses a single phase flip, so there is one round:

```wl
QECLogicalErrorRate[QECCode["BitFlipCode"], {"BitFlip"[1/100], "MeasurementError" -> 1/100}] ==
 QECLogicalErrorRate[QECCode["BitFlipCode"], {"BitFlip"[1/100], "MeasurementError" -> 1/100}, "Rounds" -> 1]
```
<!-- => True -->

---

With two symbols the best decision depends on both, and the rate is a sum of smallest values:

```wl
QECLogicalErrorRate[QECCode["BitFlipCode"], <|"X" -> px, "Z" -> pz|>]
```

If you know the range, [Simplify]() can choose:

```wl
Simplify[QECLogicalErrorRate[QECCode["BitFlipCode"], <|"X" -> px, "Z" -> pz|>], 0 < px < 1/100 && 0 < pz < 1/100]
```

---

An exact sum that is too large is refused:

```wl
QECLogicalErrorRate[QECCode["Surface"[5]], "Depolarizing"[p]]
```
<!-- => QECLogicalErrorRate::toobig, Failure["toobig", ...] -->

Put in a number for the rate and give a number of runs, as in the third basic example.

---

Noise that does not consist of Pauli errors is refused, such as the loss of energy:

```wl
Head[QECLogicalErrorRate[QECCode["BitFlipCode"], QuantumChannel["AmplitudeDamping"[1/10]]]]
```
<!-- => QECCode::notpauli, Failure -->
