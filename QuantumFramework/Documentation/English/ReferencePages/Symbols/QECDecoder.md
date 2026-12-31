---
Template: Symbol
Name: QECDecoder
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QECDecoder
Keywords: [decoder, quantum error correction, syndrome, maximum likelihood, minimum weight, matching, majority vote, recovery]
SeeAlso: [QECCode, QECCircuit, QECDetectorModel, QECLogicalErrorRate]
RelatedTutorials: [LawsOfErrorCorrection]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

## Usage

<code>[QECDecoder]()[*code*, *noise*]</code> represents the best decision for a code with this noise: for each set of check results, undo the most probable logical effect.

<code>[QECDecoder]()[*code*]</code> undoes the error on the fewest qubits.

<code>[QECDecoder]()[*circuit*]</code> gives the best decision for a [QECCircuit]() with its noise, from the results of all rounds.

<code>[QECDecoder]()[*model*]</code> gives the best decision for a [QECDetectorModel]().

<code>[QECDecoder]()[*code*, *f*]</code> uses your own function *f* from check results to corrections.

<code>[QECDecoder]()[*circuit*, *f*]</code> uses your own function *f* for a circuit. It takes the results of all rounds, a list of 0 and 1, and gives a list of 0 and 1 that says which logical operators have been changed.

<code>[QECDecoder]()[…][*results*]</code> gives the correction for a list of results.

## Details & Options

- Load the function with ``Needs["Wolfram`QuantumFramework`QEC`"]``.

- Check results do not fix the error. Errors with the same results can differ by a product of checks, which changes no encoded state, or by a logical operator, which does. By the [laws of quantum error correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection) the noise gives the probability of each logical effect together with the results. The decoder then chooses one effect, and the failure rate is the probability that this choice is wrong.

- Undoing the most probable logical effect fails least often. No other decision that uses the same results is better for this noise.

- For a code with perfect checks the results are the syndrome, a list of 0 and 1 in the order of `code["Generators"]`. The correction is a Pauli string.

- With noisy checks, and for every circuit or [QECDetectorModel](), the results are the detectors of all rounds. The answer is a list of 0 and 1 that says which logical operators have been changed: first $X$ of every logical qubit, then $Z$.

- If the error rates are symbols, the correction can depend on them. It is then given in ranges.

- The *noise* is written as for [QECLogicalErrorRate]().

- The following options can be given:

| Option | Default | Meaning |
|---|---|---|
| `"Method"` | [Automatic]() | how the decision is made |
| `"DecoderReach"` | [Automatic]() | the number of errors up to which `"MinimumWeight"` looks: $(d-1)/2$ rounded down, but at least 1, and 1 for large codes |
| `"Rounds"` | [Automatic]() | the number of rounds for noisy checks: the distance of the code |
| `"Extraction"` | `"BareAncilla"` | how checks are measured, as for [QECCircuit]() |

- The option `"Method"` takes the following values:

|   |   |
|---|---|
| [Automatic]() | `"MaximumLikelihood"` if the noise is given, `"MinimumWeight"` if not |
| `"MaximumLikelihood"` | the most probable logical effect |
| `"MinimumWeight"` | the error on the fewest qubits, for perfect checks; results without an answer count as failures |
| `"Matching"` | a most likely set of faults, found by joining the changed results in pairs, or one of them to the edge of the code; only for noise made of independent faults that each change at most two results |
| `{"Matching", "Approximate" -> True}` | an approximation for other noise: faults are split into independent parts, and a part that does not fit can be left out |

- Properties:

|   |   |
|---|---|
| `"Table"` | the correction for every set of results that has one |
| `"Method"`, `"Code"`, `"Noise"` | what the decoder was made from |
| `"DetectorModel"` | the table of faults, for noisy checks |
| `"Graph"` | the graph that `"Matching"` uses |
| `"ReferenceRates"` | the numbers that `"Matching"` puts in for symbols |

- A decoder can be given to [QECLogicalErrorRate]() as the option `"Decoder"`.

- A decoder made with numbers as rates keeps its corrections when it is used at other rates.

## Basic Examples

The best corrections for the bit-flip code when each qubit flips with probability $p$:

```wl
decoder = QECDecoder[QECCode["BitFlipCode"], "BitFlip"[p]];
decoder["Table"]
```

Below $p=1/2$ the correction is the majority vote. Above it three flips are more probable than none, and the opposite correction is better.

---

The correction for one set of results:

```wl
QECDecoder[QECCode["BitFlipCode"], "BitFlip"[1/10]][{1, 0}]
```
<!-- => "XII" -->

---

The checks are noisy too, here with one noisy round and one perfect round. Two sets of the four detectors:

```wl
decoder = QECDecoder[QECCode["BitFlipCode"], {"BitFlip"[1/100], "MeasurementError" -> 1/50}, "Rounds" -> 1];
{decoder[{1, 0, 1, 0}], decoder[{0, 1, 0, 0}]}
```
<!-- => {{0, 0}, {0, 1}} -->

In the first the result of check 1 differs from the value before and from the value after. Most likely it was read wrongly, and nothing is to be corrected. In the second check 2 changed for good. Most likely qubit 3 has flipped, and with it the logical $Z$.

## Scope

### The error on the fewest qubits

Without noise the decoder looks for the error on the fewest qubits. The five-qubit code has 16 sets of results, one for no error and one for each of the 15 errors on one qubit:

```wl
QECDecoder[QECCode["5QubitCode"]]["Table"]
```

### Your own decision

Correct only the first qubit and give no answer otherwise:

```wl
code = QECCode["BitFlipCode"];
mine = QECDecoder[code, Function[results, Switch[results, {0, 0}, "III", {1, 0}, "XII", _, Missing[]]]];
QECLogicalErrorRate[code, "BitFlip"[p], "Decoder" -> mine]
```

No answer counts as a failure. The rate therefore begins with a term linear in $p$.

### Matching

Two noisy rounds of the bit-flip code. Each detector is a point, each fault a line between the two detectors that it changes. Point 7 stands for the edge of the code, for faults that change only one detector:

```wl
decoder = QECDecoder[QECCode["BitFlipCode"], {"BitFlip"[1/100], "MeasurementError" -> 1/50}, "Rounds" -> 2, "Method" -> "Matching"];
Graph[decoder["Graph"], VertexLabels -> "Name", GraphLayout -> "SpringElectricalEmbedding", ImageSize -> 250]
```

The decoder joins the detectors that are 1 by the most probable lines.

## Applications

The best decision depends on the noise. The five-qubit code suffers only $Z$ errors, and the decoder knows it:

```wl
five = QECCode["5QubitCode"];
known = QECDecoder[five, "PhaseFlip"[1/100]];
QECLogicalErrorRate[five, "PhaseFlip"[p], "Decoder" -> known]
```
<!-- => 10 p^3 - 15 p^4 + 6 p^5 -->

It corrects any two $Z$ errors. The failure rate is that of a majority vote among five. The decoder that looks for the error on the fewest qubits mistakes two $Z$ errors for one $X$ or $Y$ error:

```wl
QECLogicalErrorRate[five, "PhaseFlip"[p], "Decoder" -> QECDecoder[five]]
```
<!-- => 10 p^2 - 20 p^3 + 15 p^4 - 4 p^5 -->

---

When can a check result be trusted? In two noisy rounds of the bit-flip code the first round gives 10. The second round and the perfect last one give 01. As detectors:

```wl
code = QECCode["BitFlipCode"];
model = QECDetectorModel[code, {"BitFlip"[p], "MeasurementError" -> q}, 2, "Basis" -> "Z"];
Simplify[QECDecoder[model][{1, 0, 1, 1, 0, 0}], 0 < p < 1/10 && 0 < q < 1/2]
```

The simplest explanation with the logical $Z$ unchanged is that qubit 1 flipped before the first round and qubit 2 before the second. The simplest one with the logical $Z$ changed is that qubit 3 flipped before the second round and check 1 was read wrongly in the first. These two are equally probable at $q=p$. The decoder adds the probabilities of all explanations with the same logical effect, and this moves the change to $q=p(1-p)$.

## Properties and Relations

Flips can only change the logical $Z$ of the bit-flip code. There are 16 ways to decide this for the four sets of results. A decision is wrong if it differs from the flip of qubit 3. The best of the 16 has the rate of the default:

```wl
flips = Tuples[{0, 1}, 3];
weight[x_] := p^Total[x] (1 - p)^(3 - Total[x]);
result[x_] := 1 + FromDigits[Mod[{{1, 1, 0}, {0, 1, 1}} . x, 2], 2];
rates = Table[Total[weight /@ Select[flips, choice[[result[#]]] != Last[#] &]], {choice, Tuples[{0, 1}, 4]}];
```

```wl
Table[Min[rates] == QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[p]], {p, {1/100, 1/3, 2/3, 99/100}}]
```
<!-- => {True, True, True, True} -->

---

The best decision compares probabilities. After the result 10 either qubit 1 flipped, or qubits 2 and 3 did:

```wl
code = QECCode["BitFlipCode"];
{one, two} = Table[code["ErrorProbability", "BitFlip"[p], error], {error, {"XII", "IXX"}}]
```

```wl
Reduce[one > two && 0 < p < 1, p]
```
<!-- => 0 < p < 1/2 -->

In this range the decoder answers `"XII"`. At $p=1/2$ both are equally probable, and either answer is as good.

## Possible Issues

A correction can differ from the error by a product of checks. It is still right:

```wl
five = QECCode["5QubitCode"];
correction = QECDecoder[five, "PhaseFlip"[1/100]][five["Syndrome", "IZIIZ"]]
```
<!-- => "IIYYI" -->

Up to a factor, the error times the correction is `"IZYYZ"`. This is a product of checks:

```wl
five["StabilizerMemberQ", "IZYYZ"]
```
<!-- => True -->

---

The repetition code has distance 1, because it misses phase flips. So the decoder looks for one error only, and gives no answer to the results of two flips:

```wl
code = QECCode["Repetition"[5]];
QECDecoder[code][code["Syndrome", "XXIII"]]
```

Let it look for two errors, or give it the noise:

```wl
{QECDecoder[code, "DecoderReach" -> 2][code["Syndrome", "XXIII"]], QECDecoder[code, "BitFlip"[1/100]][code["Syndrome", "XXIII"]]}
```
<!-- => {"XXIII", "XXIII"} -->

---

A correction must have the results it is asked about. Otherwise it does not lead back to the encoded states:

```wl
QECDecoder[QECCode["BitFlipCode"], Function[results, "XII"]][{0, 1}]
```

---

A decoder whose corrections depend on a symbol belongs to the noise with this symbol:

```wl
code = QECCode["BitFlipCode"];
decoder = QECDecoder[code, "BitFlip"[p]];
QECLogicalErrorRate[code, "BitFlip"[1/10], "Decoder" -> decoder]
```

Put in a number first:

```wl
QECLogicalErrorRate[code, "BitFlip"[1/10], "Decoder" -> (decoder /. p -> 1/10)]
```
<!-- => 7/250 -->

---

A decoder for perfect checks cannot be used if the results can be wrong, because it does not say how to combine several rounds:

```wl
code = QECCode["BitFlipCode"];
QECLogicalErrorRate[code, {"BitFlip"[p], "MeasurementError" -> 1/100}, "Decoder" -> QECDecoder[code, "BitFlip"[1/10]]]
```
