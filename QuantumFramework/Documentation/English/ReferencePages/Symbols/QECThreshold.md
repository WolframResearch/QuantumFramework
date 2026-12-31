---
Template: Symbol
Name: QECThreshold
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QECThreshold
Keywords: [threshold, threshold theorem, code family, surface code, toric code, repetition code, concatenated code, fault tolerance, logical error rate, quantum error correction]
SeeAlso: [QECLogicalErrorRate, QECCode, QECDecoder, QECCircuit]
RelatedTutorials: [LawsOfErrorCorrection]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

## Usage

<code>[QECThreshold]()[{*code1*, *code2*, ...}, *noise*]</code> estimates the threshold of a family of codes by the error rate up to which the largest code fails less often than the next smaller one.

<code>[QECThreshold]()["*family*"[{*d1*, *d2*, ...}], *noise*]</code> takes the codes of a named family with the sizes *d1*, *d2*, ....

<code>[QECThreshold]()[*code*]</code> gives a lower bound on the threshold for encoding the qubits of *code* again and again with the same code.

<code>[QECThreshold]()[..., [All]()]</code> gives a report.

## Details & Options

- Load the function with ``Needs["Wolfram`QuantumFramework`QEC`"]``.

- A family of larger and larger codes has a threshold $p_c$ if, for every error rate $p<p_c$, the failure rate goes to zero as the codes grow. This is a statement about a limit. A calculation with a few codes can estimate $p_c$. A proof needs an argument for all sizes, or a bound.

- Each failure rate follows from the [laws of quantum error correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection), as in [QECLogicalErrorRate](). It is the probability that the decision made from the check results leaves a logical error, among the runs that are kept.

**From codes of different size.**

- The value is the end of the range, starting at low $p$, in which the larger of the two largest codes fails less often. There the two failure rates cross or, for exact formulas, perhaps only touch. Random runs can only show a crossing.

- The families known by name are `"Repetition"`, `"Surface"` and `"Toric"`. The *noise* is one of those listed for [QECLogicalErrorRate](), with exactly one symbol.

- If the checks are perfect and all codes are small enough, the failure rates are exact formulas, and the value is exact if the noise contains no decimal numbers. Otherwise they are estimated from random runs. The value then has no error bar, since the shape of the curves between the calculated rates is not known. The report gives two rates between which the order of the two codes changes. Each of these two limits is supported by at least three standard errors. This range does not include the difference to the limit of large codes.

- If no decision is named, the most probable logical effect is undone. Codes too large for this need a named decision, such as `"Decoder" -> "Matching"`.

- If the check results can be wrong, each code runs for several rounds, followed by one with perfect results. The failure rate is that of the whole experiment.

- If there is no such value, the result is [Missing]() with a reason. The most common ones are:

|   |   |
|---|---|
| `"NoLowNoiseAdvantage"` | the larger code fails more often at small *p* |
| `"NoCrossing"`, `"IdenticalCurves"` | the larger code is never worse, or both codes fail equally often at every *p* |
| `"AboveRange"`, `"BelowRange"` | in the whole range of random runs the larger code is better, or worse |
| `"Unresolved"` | the random runs are too few to decide, or contradict each other |

**From one code, encoded again and again.**

- The code must have separate $X$ and $Z$ checks and one logical qubit, and correct one error but not two. The package must also be able to build a circuit for every gate that is asked for. The faults happen in the circuit that corrects the errors: every gate, preparation, measurement and waiting step fails with probability at most $p$, independently of the others.

- For each gate the function takes the circuit with error correction before and after it. It counts the pairs of places at which two faults can make this circuit fail, and takes every set of three places as harmful. This bounds the failure probability by a function $\varepsilon(p)$.

- If $\varepsilon(p)<p$ for every gate, each further level of encoding lowers the failure probability, and it goes to zero. The value is the solution of $\varepsilon(p)=p$ for the worst gate.

- The bound holds for the circuits built here. It assumes that an encoded gate that fails can be treated as one fault at the next level. With the T gate it also assumes that one fault alone cannot make this gate fail. The entry `"OpenAssumptions"` of the report lists what is assumed.

**Options and report.**

- The following options are for codes of different size:

| Option | Default | Meaning |
|---|---|---|
| `"Decoder"` | [Automatic]() | the decision, as in [QECLogicalErrorRate]() |
| `"Shots"` | [Automatic]() | the number of random runs for each code and error rate; a number here also replaces exact formulas by runs |
| `"Range"` | [Automatic]() | the smallest and the largest error rate for the random runs |
| `"Points"` | 7 | the number of error rates in this range |
| `"Rounds"` | [Automatic]() | the number of rounds: 1 for perfect checks, otherwise the size *d* of each code, or the distance of a code given directly, the larger one if it differs for $X$ and $Z$ errors |
| `"Extraction"` | `"BareAncilla"` | how checks are measured, as in [QECLogicalErrorRate]() |
| `"DecoderReach"` | [Automatic]() | the number of errors up to which `"MinimumWeight"` looks |

- The following options are for the lower bound:

| Option | Default | Meaning |
|---|---|---|
| `"GateSet"` | `"Clifford"` | the gates: preparation, measurement, waiting, H, S and CNOT, or `"Universal"`, which adds the T gate or its inverse, depending on the code |
| `"Counting"` | `"Malignant"` | count only the pairs of faults that can do harm, or `"BadSets"`: all pairs |
| `"Ancilla"` | `"Verified"` | the extra encoded qubits are tested before use, or `"Encoder"`: not tested |
| `"Method"` | `"Concatenation"` | the only method |

- The report has the following entries, among others:

|   |   |
|---|---|
| `"Value"` | the threshold, or the bound |
| `"Crossings"` | the crossing of every pair of neighbouring sizes; `"NoCrossing"` if the rates only touch |
| `"Rates"` | the failure rate of each code |
| `"Evidence"` | for random runs: how clearly the larger code is better below the value and worse above it, in standard errors, and `"Between"`, the two rates between which the order changes |
| `"Worst"`, `"ExtendedRectangles"` | for the bound: the worst gate, and the count for each gate |
| `"Resources"` | for the bound: the size of the circuits, see the applications |
| `"OpenAssumptions"`, `"Caveats"` | what the value rests on |
| `"Plot"` | the failure rates on logarithmic axes |

## Basic Examples

Repetition codes on 3, 5 and 7 qubits, when each qubit flips with probability $p$:

```wl
QECThreshold["Repetition"[{3, 5, 7}], "BitFlip"[p]]
```
<!-- => 1/2 -->

Below $p=1/2$ two more qubits make the code fail less often. The value is exact, and it holds for all odd lengths, as shown in the properties.

---

Surface codes on 9 and 25 qubits. The larger one is too large for an exact formula here, so its failure rate is estimated from random runs:

```wl
SeedRandom[1];
QECThreshold["Surface"[{3, 5}], "BitFlip"[p]]
```
<!-- => 0.098 -->

---

A lower bound for the seven-qubit code, encoded into itself again and again. Now every step of the circuits can fail:

```wl
N[QECThreshold[QECCode["SteaneCode"]]]
```
<!-- => 0.0000124 -->

This number cannot be compared directly with the first two. They assume perfect checks, and they are not lower bounds.

## Scope

### Families

The failure rates of three repetition codes and the point where they meet:

```wl
QECThreshold["Repetition"[{3, 5, 7}], "BitFlip"[p], All]["Plot"]
```

---

Codes given one by one. The second one encodes each qubit of the first again with the same code:

```wl
code = QECCode["Repetition"[3]];
QECThreshold[{code, QECCode["Concatenated"[code, code]]}, "BitFlip"[p]]
```
<!-- => 1/2 -->

---

Surface codes on 4 and 9 qubits. The value is a root of a polynomial equation:

```wl
N[QECThreshold["Surface"[{2, 3}], "BitFlip"[p]]]
```
<!-- => 0.2257 -->

It is far from the value for large codes, which is about 0.109. The code on 4 qubits detects one flipped bit, but cannot always tell which one it was.

### Checks with Errors

Repetition codes when each check result is also wrong with probability $p$. Each code runs for as many rounds as it has qubits:

```wl
SeedRandom[1];
QECThreshold["Repetition"[{3, 5}], {"BitFlip"[p], "MeasurementError" -> p}, "Decoder" -> "Matching", "Shots" -> 5000]
```
<!-- => 0.101 -->

This is far below the value 1/2 for perfect checks.

### Report

How clearly the random runs support the value, in standard errors:

```wl
SeedRandom[1];
report = QECThreshold["Surface"[{3, 5}], "BitFlip"[p], All];
report["Evidence"]
```

`"Advantage"` is for the larger code being better below the value, and `"Reversal"` for it being worse above. Both must be at least 3. `"Against"` is for runs that contradict this, and must be below 3.

---

What the lower bound assumes, and what is checked:

```wl
QECThreshold[QECCode["SteaneCode"], All]["OpenAssumptions"]
```

## Options

### Decoder

The code on 49 qubits is too large for the best decision. Matching works for it:

```wl
SeedRandom[1];
QECThreshold["Surface"[{5, 7}], "BitFlip"[p], "Decoder" -> "Matching", "Shots" -> 5000]
```
<!-- => 0.098 -->

### Range

If the range does not contain the crossing, the result says on which side it was not found:

```wl
SeedRandom[1];
QECThreshold["Surface"[{3, 5}], "BitFlip"[p], "Range" -> {1/100, 4/100}]
```
<!-- => Missing["AboveRange"] -->

### Shots

With more runs the value varies less with the random numbers:

```wl
SeedRandom[1];
QECThreshold["Surface"[{3, 5}], "BitFlip"[p], "Shots" -> 100000]
```
<!-- => 0.093 -->

### Counting

Taking every pair of faults as harmful gives a weaker bound, and it needs no search:

```wl
Table[N[QECThreshold[QECCode["SteaneCode"], "Counting" -> c]], {c, {"Malignant", "BadSets"}}]
```
<!-- => {0.0000124, 3.29*^-6} -->

### GateSet

With the T gate, for this code its inverse, the bound is lower, because its circuit is larger and all pairs of faults in it are taken as harmful:

```wl
Table[N[QECThreshold[QECCode["SteaneCode"], "GateSet" -> g]], {g, {"Clifford", "Universal"}}]
```
<!-- => {0.0000124, 1.91*^-6} -->

## Applications

If a circuit has $N$ gates and may fail with probability at most $\epsilon$, each gate may fail with probability $\epsilon/N$. The report says which $N$ is reached with each number of levels, here for faults with probability $10^{-6}$ and $\epsilon=1/100$:

```wl
QECThreshold[QECCode["SteaneCode"], All]["Resources", 10^-6, 1/100]
```

`"MaxLocations"` is $N$ and `"Overhead"` is the factor by which the circuit grows. The first grows much faster than the second. This is what the threshold makes possible.

## Properties and Relations

The threshold of the repetition codes is 1/2 for all odd lengths, not only for those calculated. Below $p=1/2$ a code on $2m+1$ qubits fails if more than $m$ of them flip:

```wl
rate[m_] := Sum[Binomial[2 m + 1, j] p^j (1 - p)^(2 m + 1 - j), {j, m + 1, 2 m + 1}];
```

Two more qubits change this probability by $-(1-2p)\binom{2m-1}{m}\,(p(1-p))^m$, here checked for $m$ up to 6:

```wl
And @@ Table[Simplify[rate[m] - rate[m - 1] == -(1 - 2 p) Binomial[2 m - 1, m] (p (1 - p))^m], {m, 6}]
```
<!-- => True -->

For $0<p<1/2$ every step lowers the rate. All steps together take away the whole rate $p$ of one qubit, so the failure rate goes to zero:

```wl
Simplify[p - (1 - 2 p) Sum[Binomial[2 m - 1, m] (p (1 - p))^m, {m, 1, Infinity}], 0 < p < 1/2]
```
<!-- => 0 -->

---

Calculate the crossing of the two surface codes without random runs. Bit flips change only the $Z$ checks and the logical $Z$. For each product of these operators, count the qubits on which it acts:

```wl
weights[d_] := weights[d] = With[{code = QECCode["Surface"[d]]},
  With[{z = Characters[Join[Select[code["Generators"], StringFreeQ["X"]], code["LogicalZ"]]] /. {"I" -> 0, "Z" -> 1, "+" -> Nothing}},
   Total[Mod[Tuples[{0, 1}, Length[z]] . z, 2], {2}]]];
```

A product on $w$ qubits has the average sign $(1-2p)^w$. A Fourier transform turns these averages into the probabilities of all sets of results together with the logical effect, which is the last index. The best decision keeps the larger of the two:

```wl
failure[d_, x_?NumericQ] := With[{n = Log2[Length[weights[d]]]},
  With[{joint = Re[Fourier[ArrayReshape[N[(1 - 2 x)^weights[d]], ConstantArray[2, n]]]]/Sqrt[2.^n]},
   1 - Total[Max /@ Partition[Flatten[joint], 2]]]];
```

The crossing lies in the range that the report of the random runs gives:

```wl
FindRoot[failure[5, x] == failure[3, x], {x, 0.08, 0.12}]
```
<!-- => {x -> 0.0930} -->

The average signs are the first step of every calculation on the page of laws.

---

The bound for the seven-qubit code from its numbers. The worst gate is the CNOT:

```wl
report = QECThreshold[QECCode["SteaneCode"], All];
cnot = report["ExtendedRectangles"][report["Worst"]];
cnot[[{"LogicalGate", "Locations", "MalignantPairs", "PreparationLocations", "PostSelections"}]]
```

There are 779 places for faults, and 79043 pairs of places can do harm. Every set of three counts as harmful. The division accounts for the eight tests of extra qubits, each with 58 places, because only runs that pass them are kept:

```wl
bound[x_] = (79043 x^2 + Binomial[779, 3] x^3)/(1 - 58 x)^8;
FindRoot[bound[x] == x, {x, 10^-5}]
```
<!-- => {x -> 0.0000124} -->

Start below and above this value and apply the bound again and again, once for each level:

```wl
Table[NestList[bound, start, 4], {start, {1.1*^-5, 1.4*^-5}}]
```

Below it the bound goes to zero.

---

The pseudothreshold, a property of [QECCode](), compares one code with no code. For the repetition codes both values are equal:

```wl
{QECCode["Repetition"[3]]["Pseudothreshold", "BitFlip"[p]], QECThreshold["Repetition"[{3, 5}], "BitFlip"[p]]}
```
<!-- => {1/2, 1/2} -->

For the surface codes they are not:

```wl
SeedRandom[1];
{N[QECCode["Surface"[3]]["Pseudothreshold", "BitFlip"[p]]], QECThreshold["Surface"[{3, 5}], "BitFlip"[p]]}
```

## Possible Issues

Small codes only estimate the threshold of a family. The value depends on the sizes, the noise and the decision. For surface codes with bit flips and perfect checks, calculations with much larger codes give about 0.109 for the best decision and about 0.103 for matching.

---

An estimate varies with the random numbers. The exact value here is about 0.093:

```wl
Table[SeedRandom[s]; QECThreshold["Surface"[{3, 5}], "BitFlip"[p]], {s, 101, 106}]
```

---

A family that does not correct an error which happens has no threshold. Repetition codes do not see phase flips, and more qubits only add more of them:

```wl
QECThreshold["Repetition"[{3, 5, 7}], "Depolarizing"[p]]
```
<!-- => Missing["NoLowNoiseAdvantage"] -->

---

At least two codes are needed:

```wl
Head[QECThreshold["Repetition"[{3}], "BitFlip"[p]]]
```
<!-- => QECThreshold::codes, Failure -->

---

The lower bound needs a code that corrects every error on one qubit:

```wl
Head[QECThreshold[QECCode["BitFlipCode"]]]
```
<!-- => QECThreshold::nocorrect, Failure -->

It also needs separate $X$ and $Z$ checks, which the five-qubit code does not have:

```wl
Head[QECThreshold[QECCode["5QubitCode"]]]
```
<!-- => QECCircuit::rectanglecss, Failure -->

---

If the extra encoded qubits are not tested, a single fault can make the circuit fail, and there is no bound:

```wl
Head[QECThreshold[QECCode["SteaneCode"], "Ancilla" -> "Encoder"]]
```
<!-- => QECThreshold::notft, Failure -->

---

For surface codes with wrong check results or faults in the circuit, the estimate takes much longer, because every code runs for as many rounds as its size. Fewer `"Shots"` and a narrow `"Range"` make it faster and less certain.
