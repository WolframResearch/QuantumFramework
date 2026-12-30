---
Template: TechNote
Name: StabilizerCodes
Title: Quantum Error Correction
Context: Wolfram`QuantumFramework`
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/tutorial/StabilizerCodes
Keywords: [quantum error correction, stabilizer code, syndrome, decoder, logical operator, code distance, CSS code, surface code, noise, logical error rate, detector error model, pseudothreshold, threshold, matching, Stim]
RelatedGuides: [WolframQuantumComputationFramework]
RelatedTutorials: [FaultTolerantGadgets]
---

This tech note shows how to study quantum error correction with the QuantumFramework. You choose a code, the noise, and how errors are looked for. You get the probability that the correction fails. Error rates can be symbols, and then the answer is an exact formula in them.

You need to know qubits, Pauli operators and quantum circuits. The ideas of error correction are explained where they first appear.

Four objects describe an experiment:

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| `QECCode` | the code: how the state of a few qubits is spread over many |
| `QECCircuit` | the experiment: the circuit that looks for errors, together with its noise |
| `QECDetectorModel` | a table of everything that can go wrong, with the effect and the probability of each fault |
| `QECDecoder` | the decision: which correction to make for each set of measurement results |

Three functions give numbers from them:

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| `QECLogicalErrorRate` | the probability that the correction fails |
| `QECPseudothreshold` | the error rate below which one code is better than an unprotected qubit |
| `QECThreshold` | the error rate below which a larger code of the same kind is better than a smaller one |

Every calculation takes the same three steps:

1. **Carry back.** Follow each measurement result backwards through the circuit. This shows which faults change it.
2. **Combine.** Put the probabilities of all faults together. This gives the probability of every set of results.
3. **Decide.** For each set of results, choose the correction that is most likely to restore the state.

## Load the package

The error correction functions are not yet part of the installed QuantumFramework. Download the [repository](https://github.com/WolframResearch/QuantumFramework), put its location in the first line, and load both parts:

```wl
repo = "/path/to/QuantumFramework";
PacletDirectoryLoad[FileNameJoin[{repo, "QuantumFramework"}]];
Needs["Wolfram`QuantumFramework`"];
Get[FileNameJoin[{repo, "OngoingProjects", "QEC", "QECCore", "QECCore.wl"}]];
```

## A first example

Store one bit in three qubits, 0 as $|000\rangle$ and 1 as $|111\rangle$. A superposition $a|0\rangle+b|1\rangle$ becomes $a|000\rangle+b|111\rangle$. This is the bit-flip code:

```wl
bitFlip = QECCode["BitFlipCode"];
bitFlip["Generators"]
```

```text
{"ZZI", "IZZ"}
```

These two operators are the checks of the code. $ZZI$ asks whether qubits 1 and 2 agree, and $IZZ$ asks the same for qubits 2 and 3. Neither question reveals $a$ or $b$, so the checks can be measured without destroying the superposition.

Let every qubit flip with probability $p$, and measure the checks without error. The probability that the correction fails:

```wl
QECLogicalErrorRate[bitFlip, "BitFlip"[p]]
```

```text
Piecewise[{{3*p^2 - 2*p^3, p <= 1/2}}, 1 - 3*p^2 + 2*p^3]
```

You can check the first line by hand. The correction fails when two or three qubits flip, and this has probability $3p^2(1-p)+p^3=3p^2-2p^3$.

The second line holds for $p>1/2$. A qubit is then more likely to flip than not, so the best correction is another one. The decoder shows it. When the first check reports an error and the second does not, there are two explanations, a flip of qubit 1 or a flip of qubits 2 and 3:

```wl
QECDecoder[bitFlip, "BitFlip"[p]][{1, 0}]
```

```text
Piecewise[{{"XII", p <= 1/2}}, "IXX"]
```

The code helps when it fails less often than one unprotected qubit, which fails with probability $p$ if nothing is done to it. In the plot this is so for every $p$ between 0 and 1 except $p=1/2$, where both fail half of the time. In practice the range $p<1/2$ matters:

```wl
Plot[Evaluate[{QECLogicalErrorRate[bitFlip, "BitFlip"[p]], p}], {p, 0, 1},
 PlotLegends -> {"three qubits", "one qubit"}, AxesLabel -> {"p", "failure rate"}, ImageSize -> 360]
```

![Failure rate of the bit-flip code against that of one qubit. The curves touch at p = 1/2, where the best correction changes.](img/StabilizerCodes-first.png)

## Codes

### Checks

A stabilizer code is given by Pauli operators that commute with each other, called its generators. The code consists of the states for which every generator has the value $+1$. With $n$ qubits and $m$ independent generators there is room for $k=n-m$ protected qubits, called logical qubits.

The five-qubit code from its four generators:

```wl
five = QECCode[{"XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"}];
five["Parameters"]
```

```text
{5, 1, 3}
```

The three numbers are the number of qubits $n$, the number of logical qubits $k$ and the distance $d$, which is explained below. In the literature this is an $[[5,1,3]]$ code.

Operators that do not commute have no common values, so they are refused:

```wl
QECCode[{"XX", "ZI"}]
```

```text
QECCode::noncomm: Generators XX and ZI do not commute.
Failure["noncomm", ...]
```

Known codes have names, and families of codes take their size in brackets:

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| `QECCode["BitFlipCode"]`, `QECCode["PhaseFlipCode"]` | three qubits against $X$ errors, or against $Z$ errors |
| `QECCode["5QubitCode"]` | the smallest code that corrects every error on one qubit |
| `QECCode["SteaneCode"]`, `QECCode["ShorCode"]` | the codes of Steane on 7 qubits and of Shor on 9 qubits, also `"7QubitCode"` and `"9QubitCode"` |
| `QECCode["Repetition"[n]]`, `QECCode["PhaseRepetition"[n]]` | the first two codes with *n* qubits |
| `QECCode["Surface"[d]]`, `QECCode["Toric"[d]]` | the surface code on $d^2$ qubits and the toric code on $2d^2$ qubits, both with distance *d* |
| `QECCode["DistanceTwo"[n]]` | two generators, $X\cdots X$ and $Z\cdots Z$, on an even number *n* of qubits |
| `QECCode["Hamming"[r]]` | the code made from the classical Hamming code on $2^r-1$ bits |
| `QECCode["CSS"[hx, hz]]` | $X$ checks from the rows of the matrix *hx* and $Z$ checks from those of *hz* |
| `QECCode["Concatenated"[outer, inner]]` | every qubit of the code *outer* encoded again with *inner* |
| `QECCode["QubitRemoved"[code, q]]` | *code* without qubit *q*, with two generators fewer |
| `QECCode["Pasted"[c1, c2, s1, s2]]` | two codes side by side; the first *s1* and *s2* generators stay alone, the others are multiplied in pairs |
| `QECCode[ps]` | the code whose generators are those of a [PauliStabilizer]() |

### Building a code from others

A code whose generators contain only $X$ or only $Z$ is called a CSS code. It is enough that the generators can be chosen in this way. It is given by two matrices of 0s and 1s, one for the $X$ checks and one for the $Z$ checks. Each row is one check, and the 1s mark its qubits. The row $\{0,0,0,1,1,1,1\}$ of the first matrix stands for $IIIXXXX$. Every row of one matrix must share an even number of 1s with every row of the other, so that the checks commute. Such matrices come from classical codes, where each row says which bits have an even sum. The matrix of the classical Hamming code, used for both kinds of check, gives the Steane code:

```wl
hamming = {{0, 0, 0, 1, 1, 1, 1}, {0, 1, 1, 0, 0, 1, 1}, {1, 0, 1, 0, 1, 0, 1}};
QECCode["CSS"[hamming, hamming]] == QECCode["SteaneCode"]
```

```text
True
```

Two codes are equal when their generators produce the same group of operators, with the same signs.

Encode each qubit of the phase-flip code with the bit-flip code. The result has the parameters of Shor's code:

```wl
QECCode["Concatenated"[QECCode["PhaseFlipCode"], bitFlip]]["Parameters"]
```

```text
{9, 1, 3}
```

Remove one qubit from the five-qubit code. This gives a code with two logical qubits:

```wl
smaller = QECCode["QubitRemoved"[five]];
{smaller["Parameters"], smaller["Generators"]}
```

```text
{{4, 2, 2}, {"XZZX", "YXXY"}}
```

Two codes side by side, each on its own qubits:

```wl
QuantumTensorProduct[QECCode["SteaneCode"], five]["Parameters"]
```

```text
{12, 2, 3}
```

### Syndromes

A Pauli error that anticommutes with a generator changes the value of that check from $+1$ to $-1$. The list of changed checks, written with 1 for a change, is the syndrome. It is all that the checks tell about an error.

The syndromes of the three errors on the first qubit of the five-qubit code:

```wl
five["Syndrome", #] & /@ {"XIIII", "YIIII", "ZIIII"}
```

```text
{{0, 0, 0, 1}, {1, 0, 1, 1}, {1, 0, 1, 0}}
```

There are 15 errors on a single qubit and $2^4-1=15$ syndromes that report an error. In this code each error has its own syndrome, so every error on one qubit can be found and undone. The property `"SyndromeTable"` lists the syndromes of these errors, and all 15 are different:

```wl
CountDistinct[Values[five["SyndromeTable"]]]
```

```text
15
```

### Logical operators and distance

An operator that commutes with all generators is not seen by any check. If it is a product of generators, it does nothing to the code. If not, it acts on the logical qubit. The logical $X$ and $Z$ of the five-qubit code:

```wl
{five["LogicalX"], five["LogicalZ"]}
```

```text
{{"ZIIZX"}, {"ZZZZZ"}}
```

The distance $d$ is the smallest number of qubits on which a logical operator acts. A code of distance $d$ corrects every error on up to $(d-1)/2$ qubits.

The distance can be found by counting. In the first polynomial below, the coefficient of $x^w$ is the number of products of generators that act on $w$ qubits. In the second it is the number of all operators on $w$ qubits that commute with the generators, up to a phase. The difference counts the logical operators:

```wl
{five["WeightEnumerator", x], five["DualWeightEnumerator", x]}
```

```text
{1 + 15*x^4, 1 + 30*x^3 + 15*x^4 + 18*x^5}
```

There is no difference for one or two qubits. On three qubits there are 30 operators in the second and none in the first. These are logical operators, so the distance is 3.

An error and its correction together can form a logical operator. Then every check is satisfied, and yet a logical error remains. The bit-flip code does this for a single $Z$, because no check of this code sees it:

```wl
bitFlip["CorrectionCycle", "ZII"]
```

```text
<|"Error" -> "ZII", "Syndrome" -> {0, 0}, "Correction" -> "III", "Residual" -> "ZII",
 "Outcome" -> "LogicalError", "Success" -> False|>
```

`"Residual"` is the product of the error and its correction, which is left on the qubits. Here it is a logical operator, so the correction has failed. A logical error need not change every state: this one leaves $|000\rangle$ as it is, but not a superposition. The probability of a logical error is what `QECLogicalErrorRate` calculates.

### Encoding

A circuit that prepares the logical state $|0\rangle$ from qubits in $|0\rangle$, here for the phase-flip code:

```wl
QECCode["PhaseFlipCode"]["EncodingCircuit"]["Diagram"]
```

![Encoding circuit of the phase-flip code](img/StabilizerCodes-encoding.png)

### The surface code

The checks of the surface code act on neighbours of a square grid. This makes it practical on a chip. In the picture for $d=5$, each dot is a qubit. Red areas are $X$ checks, and blue areas are $Z$ checks, on the qubits at their corners. The code only draws the picture and can be skipped:

```wl
position[check_] := {Mod[# - 1, 5], -Quotient[# - 1, 5]} & /@ Flatten[Position[Characters[check], "X" | "Z"]]
shape[{a_, b_, c_, d_}] := Polygon[{a, b, d, c}]
shape[{a_, b_}] := With[{n = Cross[b - a]/2}, Polygon[{a, b, (a + b)/2 + n Sign[n . (a - {2, -2})]}]]
color[check_] := If[StringContainsQ[check, "X"], Lighter[Red, 0.5], Lighter[Blue, 0.6]]
Graphics[{{color[#], shape[position[#]]} & /@ QECCode["Surface"[5]]["Generators"],
  Black, PointSize[0.03], Point[Tuples[{Range[0, 4], -Range[0, 4]}]]}, ImageSize -> 240]
```

![The surface code of distance 5. Checks of four qubits fill the grid like a checkerboard, and checks of two qubits lie on its border.](img/StabilizerCodes-surface.png)

A logical operator of one kind runs from top to bottom, one of the other kind from left to right. A larger grid therefore has a larger distance:

```wl
Table[QECCode["Surface"[d]]["Parameters"], {d, 2, 4}]
```

```text
{{4, 1, 2}, {9, 1, 3}, {16, 1, 4}}
```

## Noise

Noise is written as a short description. The rates may be numbers or symbols.

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| `"BitFlip"[p]`, `"PhaseFlip"[p]`, `"BitPhaseFlip"[p]` | each qubit suffers $X$, or $Z$, or $Y$, with probability *p* |
| `"Depolarizing"[p]` | each qubit suffers $X$, $Y$ or $Z$, each with probability *p*/3 |
| `<\|"X" -> px, "Y" -> py, "Z" -> pz\|>` | the three probabilities one by one |
| a one-qubit [QuantumChannel]() | the same, read from the channel; it must consist of Pauli errors. `QuantumChannel["Depolarizing"[q]]` gives each error probability *q*/4, so it equals `"Depolarizing"[p]` for *q* = 4*p*/3 |
| `{noise, "MeasurementError" -> q}` | any of these, and each check result is wrong with probability *q* |
| `"Circuit"[p]` | every gate, reset and measurement of the circuit fails with probability *p* |
| `"Circuit"[<\|"TwoQubit" -> p, ...\|>]` | separate rates for `"OneQubit"`, `"TwoQubit"`, `"Measurement"`, `"Reset"` and `"Idle"`; a missing one is 0 |

A faulty one-qubit gate is followed by $X$, $Y$ or $Z$, each with a third of its rate. A faulty two-qubit gate is followed by one of the 15 Pauli errors on its two qubits, each with a fifteenth of its rate. A faulty measurement gives the wrong result, and a faulty reset gives $|1\rangle$. `"Idle"` is the rate for a qubit that waits while others are used. It is zero in `"Circuit"[p]`, so set it yourself when waiting matters.

The single errors, the list of three probabilities and the channel describe errors of the qubits only. The checks are then perfect, and one round of them tells everything. With `"MeasurementError"` and `"Circuit"` the results of the checks can be wrong too. The next section treats this case.

## Checks that can be wrong

### The experiment

Checks are measured with extra qubits, and their results can be wrong. So they are measured again and again. `QECCircuit` describes such an experiment. The state is prepared without error. Then come rounds of noise and checks. A last round of checks without error ends the experiment.

One round for the bit-flip code. The qubits flip with probability $p$, and each check result is wrong with probability $q$:

```wl
circuit = QECCircuit[bitFlip, {"BitFlip"[p], "MeasurementError" -> q}, 1];
circuit["Diagram"]
```

![One round of checks. Qubit 4 measures whether qubits 1 and 2 agree, qubit 5 whether qubits 2 and 3 agree.](img/StabilizerCodes-circuit.png)

Qubits 1 to 3 hold the state. Qubits 4 and 5 each collect the answer to one check and are measured.

### Step 1: what each fault changes

A check result alone does not show when an error happened. An error that happened once changes the result in every later round. So each result is compared with the one of the round before. The answer to this comparison is called a detector: 0 if the two agree and 1 if they differ. The first round is compared with the values of the prepared state. Without faults, all detectors are 0.

The table of all faults of this experiment:

```wl
model = circuit["DetectorModel"];
TableForm[
 Transpose[{model["Locations"], model["DetectorMatrix"], model["ObservableMatrix"], model["Probabilities"]}],
 TableHeadings -> {None, {"fault", "detectors", "logical X, Z", "probability"}}, TableDepth -> 2]
```

```text
   fault              detectors      logical X, Z   probability
   {Data, 1, 1}       {1, 0, 0, 0}   {0, 0}         p
   {Data, 1, 2}       {1, 1, 0, 0}   {0, 0}         p
   {Data, 1, 3}       {0, 1, 0, 0}   {0, 1}         p
   {Measurement, 4}   {1, 0, 1, 0}   {0, 0}         q
   {Measurement, 8}   {0, 1, 0, 1}   {0, 0}         q
```

There are four detectors: checks 1 and 2 in the noisy round, then checks 1 and 2 in the last round. `{Data, 1, 3}` is a flip in round 1 on qubit 3. `{Measurement, 4}` is a wrong result of the measurement that is number 4 in the list of instructions.

A flip of qubit 1 changes check 1 for good, so only the first comparison differs. A wrong result of check 1 differs from the round before and again from the round after, so two detectors are 1. The two kinds of fault can be told apart.

The next column says whether the fault changes the value of the logical $X$ or the logical $Z$. The package calls these two operators the observables. For this code the logical $Z$ is $Z$ on qubit 3, so only a flip of that qubit changes it.

The package finds the table by going backwards. The result on qubit 4 is the value of $Z$ on that qubit at the end. Before the two CNOT gates, this is the value of $Z$ on qubits 1, 2 and 4 together. So a flip of qubit 1, 2 or 4 at that moment changes the result. One pass through the circuit in this way covers all possible faults.

### Step 2: the probability of every set of results

The table is all that is needed. Write one set of results as a list $r$ of six bits: the four detectors and the changes of the logical $X$ and $Z$. Choose some of these bits, written as another list $g$ of six bits with a 1 for each chosen one. Let $M(g)$ be the mean value of the sign $(-1)^{g\cdot r}$, which is $+1$ if an even number of the chosen bits are 1 and $-1$ if an odd number are.

A fault reverses this sign if it changes an odd number of the chosen bits. The faults are independent, so $M(g)$ is a product with one factor $1-2p_f$ for every such fault $f$, where $p_f$ is its probability. If several errors are possible at one place, they exclude each other, and there is one factor for the place, with the total probability of the errors that reverse the sign. The probability of each set of results is then

$$P(r)=\frac{1}{2^6}\sum_g(-1)^{g\cdot r}\,M(g).$$

In the code, `outcomes` lists all 64 lists of six bits and serves for both $g$ and $r$. `means` holds the $M(g)$, and `law` gives $P(r)$ for each $r$:

```wl
faults = Join[model["DetectorMatrix"], model["ObservableMatrix"], 2];
outcomes = Tuples[{0, 1}, 6];
means = Times @@ (1 - 2 model["Probabilities"] Mod[faults . Transpose[outcomes], 2]);
law = AssociationThread[outcomes, (-1)^(outcomes . Transpose[outcomes]) . means/2^6];
Simplify[law[{1, 0, 0, 0, 0, 0}]]
```

```text
(-1 + p)^2*p*(-1 + q)^2
```

This is the probability that only the first detector is 1 and no logical operator is changed. One way is a flip of qubit 1 and nothing else, which gives $p(1-p)^2(1-q)^2$. No other set of faults has this result.

### Step 3: the correction

The last two bits of a set of results say whether the logical $X$ and $Z$ have changed. Call them the logical effect. Faults with the same detectors can have different logical effects, and the detectors do not show which one is there. So the decision has to choose. The best choice is the effect with the largest probability. The correction sets the checks right and undoes this effect.

The runs in which another effect was present fail. So the failure rate is one minus the sum of the largest probabilities, one for each set of detectors. The code groups the results by their first four bits, the detectors, and takes the largest probability in each group:

```wl
largest = Total[Max /@ GroupBy[Normal[law], Take[First[#], 4] &, Map[Last]]];
Table[1 - largest, {p, {1/100, 1/10}}, {q, {1/100, 1/10}}]
```

```text
{{149/500000, 149/500000}, {7/250, 7/250}}
```

`QECLogicalErrorRate` does the three steps in one call:

```wl
Table[QECLogicalErrorRate[bitFlip, {"BitFlip"[p], "MeasurementError" -> q}, "Rounds" -> 1], {p, {1/100, 1/10}}, {q, {1/100, 1/10}}]
```

```text
{{149/500000, 149/500000}, {7/250, 7/250}}
```

The rate does not depend on $q$. All flips happen before the noisy round, so the perfect last round already shows everything about them.

With more rounds, the noise acts again in every round. The rate is then the probability of a logical error at the end of the whole experiment, not the probability for each round. Compare rates only for the same number of rounds. The option `"Rounds"` sets this number. Without it, there is one round if the checks have no error, and otherwise as many as the distance of the code. The bit-flip code has distance 1, because it does not see a single $Z$, so give the number yourself for this code.

With two rounds the rate does depend on $q$. The first round then shows which flips came early, if its results can be trusted. The failure rates at $p=1/100$, for results that are wrong with probability 0, 1/1000, 1/100 and 1/2:

```wl
Table[N[QECLogicalErrorRate[bitFlip, {"BitFlip"[1/100], "MeasurementError" -> q}, "Rounds" -> 2]], {q, {0, 1/1000, 1/100, 1/2}}]
```

```text
{0.000595822392, 0.00067184804016, 0.001160595216, 0.001160595216}
```

A result that is wrong half of the time says nothing. Already at $q=p$ the first round no longer helps. Suppose qubit 1 flips in the first round and qubit 2 in the second. The same results appear if only qubit 3 flips, in the second round, and one result of the first round is wrong. The first explanation needs two flips, the second one flip and one wrong result. At $q=p$ both are equally probable. In all such cases the decision that the last round alone suggests is then as good as any other.

## The decision

### The default

If you name no decision, the package takes the best one: for every set of results, it undoes the logical effect that is most probable at the error rates of the experiment. It uses the results of all checks in all rounds together. If two effects are equally probable, it takes the first in a fixed order, which does not change the failure rate. No other decision that uses the same results fails less often.

A rate belongs to its decision. With `All` as the last argument, the answer states it:

```wl
QECLogicalErrorRate[bitFlip, "BitFlip"[1/10], All]
```

```text
<|"Rate" -> 7/250, "Acceptance" -> 1, "Failure" -> 7/250, "NearTies" -> 0,
 "Decision" -> <|"Results" -> "AllChecks", "Rule" -> "MostProbableClass", "Tie" -> "LowestClass",
   "Rates" -> "Physical", "Kept" -> All|>|>
```

`"Decision"` describes the rule. A class is all errors with the same results and the same logical effect. `"Physical"` says that the probabilities are those of the experiment itself.

`"Acceptance"` is the part of the runs that is kept. It is 1 here. It is smaller for circuits that test themselves and throw away a run when the test fails, which are treated in the next tech note. `"Failure"` is the probability that a run is kept and fails, and `"Rate"` is `"Failure"` divided by `"Acceptance"`. `"NearTies"` counts cases in which the arithmetic could not separate two probabilities.

If the rate is a symbol, the best decision is taken at every value of it. This is why a formula can have several lines.

### Other decisions

Another decision is used only if you name it with the option `"Decoder"`:

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| [Automatic]() or `"MaximumLikelihood"` | the default |
| `{"MaximumLikelihood", p0}` | the most probable effect at the rate *p0*, kept for all other rates, as in a laboratory that fixes its corrections in advance |
| `"MinimumWeight"` | the error on the fewest qubits, whatever its probability. It looks for errors on up to $(d-1)/2$ qubits, rounded down but at least one, and for a large code only on one. `"DecoderReach"` sets another number. A syndrome that needs more errors has no answer and counts as a failure. Only for checks without error |
| `"Matching"` | a most likely way to explain the detectors by joining them in pairs. Faults with the same effect are first counted as one |
| a `QECDecoder` | your own rule |

To compare two decisions, the first term of the rate at small $p$ is often enough. A rate can have several lines, each for its own range of $p$. This function keeps the line that holds near zero and expands it up to the power $n$:

```wl
leading[rate_, n_] := Normal[Series[Refine[rate, 0 < p < 10^-6], {p, 0, n}]]
```

The decision matters. Shor's code with equally likely $X$, $Y$ and $Z$ errors, first with the default, then with `"MinimumWeight"`:

```wl
Table[leading[QECLogicalErrorRate[QECCode["ShorCode"], "Depolarizing"[p], "Decoder" -> d], 2],
 {d, {"MaximumLikelihood", "MinimumWeight"}}]
```

```text
{13*p^2, 31*p^2}
```

The second rate is higher because this rule often gives up. `QECDecoder` with a code and no noise gives the same rule. It looks only for errors on up to one qubit, because that is what a code of distance 3 surely corrects. There are 27 such errors, but not all have different syndromes. In Shor's code a $Z$ on any of the three qubits of one block has the same syndrome and the same effect, so one correction serves for all three. That leaves 9 syndromes for $X$, 9 for $Y$, 3 for $Z$ and one for no error, 22 of 256. The other syndromes have no answer and count as failures:

```wl
{QECDecoder[QECCode["ShorCode"]]["Reach"], Length[QECDecoder[QECCode["ShorCode"]]["Table"]]}
```

```text
{1, 22}
```

With the option `"DecoderReach" -> 3` it looks for errors on up to three qubits and has an answer for every syndrome. For this noise it then fails as rarely as the default, up to $p=3/4$:

```wl
leading[QECLogicalErrorRate[QECCode["ShorCode"], "Depolarizing"[p], "Decoder" -> "MinimumWeight", "DecoderReach" -> 3], 2]
```

```text
13*p^2
```

A rule of your own is a function from the syndrome to a correction. It may give `Missing[]` when it has no answer, and such a run counts as a failure. This rule gives up whenever a check reports an error. It answers only if no qubit flips or if all three do. Three flips are a logical error, so only the runs without any flip succeed. Their probability is $(1-p)^3$:

```wl
never = QECDecoder[bitFlip, If[# === {0, 0}, "III", Missing[]] &];
Factor[1 - QECLogicalErrorRate[bitFlip, "BitFlip"[p], "Decoder" -> never]]
```

```text
-(-1 + p)^3
```

### One readout

Often only one result has to be protected, for example that of measuring the logical $Z$. The option `"Basis" -> "Z"` counts only errors that change this result. The default decision still uses all checks. For the Steane code with equally likely errors, the first terms for the whole qubit and for this readout:

```wl
steane = QECCode["SteaneCode"];
Table[leading[QECLogicalErrorRate[steane, "Depolarizing"[p], "Basis" -> b], 2], {b, {All, "Z"}}]
```

```text
{(49*p^2)/3, (28*p^2)/3}
```

The readout fails less often, because $Z$ errors do not change it. Only $X$ and $Y$ count, with probability $2p/3$ together. Each of the 21 pairs of qubits with two such errors fails, which gives $21\,(2p/3)^2=\frac{28}{3}p^2$.

If checks can be wrong, the number of possible sets of results grows quickly. For a CSS code the calculation can be made smaller. Only errors with an $X$ part change the logical $Z$, and only the $Z$ checks see them. With `"Results" -> "ReadoutChecks"` the decision uses these checks alone. It leaves out some information, so the rate is the same or higher. Every generator that is measured then has to contain only $X$ or only $Z$.

## How good is a code?

### Exact rates

The five-qubit code with equally likely $X$, $Y$ and $Z$ errors:

```wl
QECLogicalErrorRate[five, "Depolarizing"[p]]
```

```text
Piecewise[{{10*p^2 - (200*p^3)/9 + (160*p^4)/9 - (128*p^5)/27, p <= 3/4}},
 1 - (10*p^2)/3 + (200*p^3)/27 - (160*p^4)/27 + (128*p^5)/81]
```

The first term can be counted by hand. Every error on one qubit is corrected, and every error on two qubits fails. There are $\binom52\cdot 3^2=90$ of these, each with probability $(p/3)^2(1-p)^3$, which gives $10p^2$ at small $p$.

For the repetition code, the exact rate is known. It fails when more than half of the qubits flip:

```wl
Simplify[QECLogicalErrorRate[QECCode["Repetition"[5]], "BitFlip"[p]] == Sum[Binomial[5, j] p^j (1 - p)^(5 - j), {j, 3, 5}], 0 < p < 1/2]
```

```text
True
```

Errors are often not equally likely. The Steane code when $Z$ is ten times as likely as $X$ or $Y$:

```wl
biased = <|"X" -> p/10, "Y" -> p/10, "Z" -> p|>;
leading[QECLogicalErrorRate[steane, biased], 2]
```

```text
(651*p^2)/25
```

Most of this comes from two $Z$ errors, which fail on each of the 21 pairs of qubits and give $21p^2$. The Steane code treats $X$ and $Z$ alike, so it gains little from $X$ being rare.

### Against one unprotected qubit

A code helps when it fails less often than an unprotected qubit. The error rate at which this ends is called the pseudothreshold:

```wl
limits = QECPseudothreshold[#, "Depolarizing"[p]] & /@ {five, steane}
```

```text
{(3 - Sqrt[6])/4, Root[81 - 1161*#1 + 2142*#1^2 - 1824*#1^3 + 608*#1^4 & , 1, 0]}
```

```wl
N[limits]
```

```text
{0.13762756430420553, 0.08108189622828849}
```

Both limits are exact. For the Steane code the answer is a `Root` object, a solution of the polynomial equation inside it. The decimal values say that the five-qubit code helps up to an error rate of about 14%, and the Steane code up to about 8%. With `All` you get a report, which includes a plot:

```wl
QECPseudothreshold[steane, "Depolarizing"[p], All]["Plot"]
```

![Failure rate of the Steane code and of an unprotected qubit. They meet at the pseudothreshold.](img/StabilizerCodes-pseudothreshold.png)

### Against a larger code

A family of codes is useful when larger members fail less often. The repetition code with 3, 5 and 7 qubits:

```wl
Plot[Evaluate[Table[QECLogicalErrorRate[QECCode["Repetition"[n]], "BitFlip"[p]], {n, {3, 5, 7}}]], {p, 0, 1},
 PlotLegends -> {"n = 3", "n = 5", "n = 7"}, AxesLabel -> {"p", "failure rate"}, ImageSize -> 360]
```

![Failure rates of three repetition codes. Longer codes fail less often, and all curves touch at p = 1/2.](img/StabilizerCodes-repetition.png)

`QECThreshold` takes a family with a list of sizes. It gives the end of the range, starting at zero, in which the larger of the two largest codes fails less often:

```wl
QECThreshold["Repetition"[{3, 5, 7}], "BitFlip"[p]]
```

```text
1/2
```

For the surface codes of distance 3 and 5, an exact calculation would be too large. Both rates are then estimated from random runs at several values of $p$, with 20,000 runs for each. The answer is the point where the curves cross, with its standard error:

```wl
SeedRandom[1];
QECThreshold["Surface"[{3, 5}], "BitFlip"[p]]
```

```text
Around[0.09796250231574578, 0.0034406454628746106]
```

The threshold of a family is a statement about codes that grow without limit. A few sizes can suggest its value but cannot prove it, and the crossing of small codes lies somewhat off. For the surface code and bit flips, the best decision reaches a threshold of about 10.9% ([Dennis et al. 2002](https://arxiv.org/abs/quant-ph/0110143)).

## Gates that can fail

### Two similar codes, two different rates

The bit-flip and the phase-flip code differ only in the exchange of $X$ and $Z$. With perfect checks and equally likely errors they fail equally often. Now let every gate, reset and measurement fail with probability $p$, and take one round. The first terms at small $p$:

```wl
leading[QECLogicalErrorRate[QECCode[#], "Circuit"[p], "Rounds" -> 1], 1] & /@ {"BitFlipCode", "PhaseFlipCode"}
```

```text
{(32*p)/15, (112*p)/15}
```

Both can be counted by hand. The bit-flip code cannot correct $Z$ errors, so a fault that leaves a $Z$ on one of the first three qubits is a failure. Each check uses two CNOT gates with the extra qubit as target. After the second gate, the harmful errors have $Z$ or $Y$ on the qubit of the code and anything on the extra qubit. These are 8 of the 15. After the first gate, a $Z$ part on the extra qubit matters too, because the second gate passes it on to the next qubit of the code. If both qubits have a $Z$ part, the code ends with $Z$ on two qubits. This is the check itself and does no harm. So the harmful errors have a $Z$ part on exactly one of the two qubits, and these are again 8. With four gates the rate is $4\cdot\frac{8}{15}p=\frac{32}{15}p$.

The phase-flip code measures $X$ checks. The package does this with the same CNOT gates and a Hadamard gate on the qubit of the code before and after each of them. These are eight more gates. Two of the three errors of each do harm, which adds $8\cdot\frac23p=\frac{16}{3}p$. The sum is $\frac{112}{15}p$.

Without faults of one-qubit gates, the two codes agree again:

```wl
twoQubitNoise = "Circuit"[<|"TwoQubit" -> p, "Measurement" -> p, "Reset" -> p|>];
leading[QECLogicalErrorRate[QECCode[#], twoQubitNoise, "Rounds" -> 1], 1] & /@ {"BitFlipCode", "PhaseFlipCode"}
```

```text
{(32*p)/15, (32*p)/15}
```

A circuit has no single error rate for an unprotected qubit. `QECPseudothreshold` then compares with $p$ itself. At small $p$ the bit-flip code fails with probability $\frac{32}{15}p$, which is larger. So there is no pseudothreshold, and the answer says why:

```wl
QECPseudothreshold[bitFlip, "Circuit"[p], "Rounds" -> 1]
```

```text
Missing["EncodingDoesNotHelp"]
```

### One fault can become several errors

The five-qubit code corrects every error on one qubit. With noisy gates its failure rate still begins with $p$ and not with $p^2$:

```wl
leading[QECLogicalErrorRate[five, "Circuit"[p], "Rounds" -> 1], 1]
```

```text
(8*p)/3
```

The reason lies in the circuit. One extra qubit collects the answer from four qubits, one after the other. A $Z$ or $Y$ error on the extra qubit halfway through spreads to all qubits that come after it. One fault then causes errors on several qubits. Count how many faults of the circuit have the same detectors, and how often such faults differ in their logical effect:

```wl
faultGroups[model_] := With[{groups = GroupBy[Transpose[{model["DetectorMatrix"], model["ObservableMatrix"]}], First -> Last, CountDistinct]},
  <|"faults" -> Length[model["DetectorMatrix"]], "different results" -> Length[groups], "with several effects" -> Count[groups, n_ /; n > 1]|>]
faultGroups /@ {QECDetectorModel[five, {"Depolarizing"[p], "MeasurementError" -> p}, 1], QECDetectorModel[five, "Circuit"[p], 1]}
```

```text
{<|"faults" -> 19, "different results" -> 19, "with several effects" -> 0|>,
 <|"faults" -> 288, "different results" -> 71, "with several effects" -> 29|>}
```

In the first experiment only qubits and results are faulty, and each fault can be recognized. In the second, 29 sets of results belong to faults with different logical effects. No decision can correct them all.

The harm depends on the order in which the extra qubit visits the others. In the surface code, an error that spreads to two qubits is dangerous if both belong to the same shortest logical operator. The package chooses an order that avoids this, and `code["CheckOrder"]` shows it. For distance 3, every single fault can then be corrected, and the failure rate begins with second powers.

The next example shows this with two symbols, `pC` for the rate of the CNOT gates and `pM` for that of the measurements. The best decision for all values of both would be too large to calculate. So the decision is made once, with both rates equal to $1/1000$, and kept. To collect all terms of second order, both rates are multiplied by $t$, the result is expanded in $t$, and $t$ is set to 1:

```wl
surface = QECCode["Surface"[3]];
rate = QECLogicalErrorRate[surface, "Circuit"[<|"TwoQubit" -> pC, "Measurement" -> pM|>], "Rounds" -> 1, "Decoder" -> {"MaximumLikelihood", 1/1000}];
Expand[Normal[Series[rate /. {pC -> t pC, pM -> t pM}, {t, 0, 2}]] /. t -> 1]
```

```text
(2438*pC^2)/45 + (pC*pM)/5
```

There is no term $p_M^2$: with one noisy round, two wrong results alone cannot cause a failure. For other codes, better circuits for measuring checks remove the problem. They are the subject of the tech note [Fault-Tolerant Circuits](FaultTolerantGadgets.md).

## The code as a quantum channel

### The noise that remains

Encoding, noise, checks and correction together act on the logical qubit as a quantum channel. For Pauli noise it is a Pauli channel. Its four probabilities for the five-qubit code at $p=1/10$:

```wl
five["LogicalPauliProbabilities", "Depolarizing"[1/10]]
```

```text
<|"I" -> 155333/168750, "X" -> 13417/506250, "Y" -> 13417/506250, "Z" -> 13417/506250|>
```

The last three numbers add up to about 0.08, so an error is now less likely than the $1/10$ of an unprotected qubit. The three kinds of error are still equally likely.

The remaining noise is also available as a [QuantumChannel](), which can be applied to a state. A smaller example is the phase-flip code, when each qubit suffers $Z$ with probability $1/10$. Its channel is applied to $|+\rangle$, and the output is the Bloch vector of the state after correction:

```wl
Simplify[QECCode["PhaseFlipCode"]["LogicalChannel", "PhaseFlip"[1/10]][QuantumState["+"]]["BlochCartesianCoordinates"]]
```

```text
{118/125, 0, 0}
```

Without noise the vector would be $\{1,0,0\}$. A logical $Z$ reverses it and happens with probability $\frac{7}{250}$, the rate found above for the bit-flip code at $p=1/10$. So its length is $1-2\cdot\frac{7}{250}=\frac{118}{125}$.

### Codewords and recovery

For small codes the states and operations are available as objects of the framework. An $X$ error on the second qubit of the bit-flip code gives a definite result of the check measurement, and the recovery for this result restores the state:

```wl
zero = First[bitFlip["Codewords"]];
wrong = QuantumOperator["IXI"][zero];
{bitFlip["Syndrome", "IXI"], Values[Normal[bitFlip["SyndromeMeasurement"][wrong]["Probabilities"]]],
 QuantumDistance[bitFlip["Recovery", {1, 1}][QuantumState[wrong["DensityMatrix"]]], zero, "Trace"]}
```

```text
{{1, 1}, {0, 0, 0, 1}, 0}
```

The four probabilities belong to the syndromes $\{0,0\},\{0,1\},\{1,0\},\{1,1\}$. The last number is the distance between the restored state and the original.

### Which errors can be corrected

A set of errors $E_a$ can be corrected exactly when $\langle i|E_a^\dagger E_b|j\rangle=\lambda_{ab}\,\delta_{ij}$ for the logical states $|i\rangle$, with numbers $\lambda_{ab}$ that do not depend on the state (the Knill-Laflamme condition). The matrix $\lambda$ for no error and one flip:

```wl
bitFlip["KnillLaflammeMatrix", {"III", "XII", "IXI", "IIX"}]
```

```text
{{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}
```

The identity matrix says that the four errors lead to orthogonal states, so a measurement can tell them apart.

A flip of qubit 1 and a flip of qubits 2 and 3 cannot both be corrected. The answer names their product, which is a logical operator:

```wl
bitFlip["KnillLaflammeMatrix", {"XII", "IXX"}]
```

```text
Missing["NotCorrectable", <|"Errors" -> {"XII", "IXX"}, "Product" -> "XXX"|>]
```

Can the Steane code correct all errors on up to one qubit, and on up to two?

```wl
steane["CorrectableQ", "Weight"[#]] & /@ {1, 2}
```

```text
{True, False}
```

## Larger experiments

### Matching

On the surface code, a bit flip inside the grid changes two checks, and a flip at the border can change only one. Draw every check as a point and every possible flip as a line between the two checks that it changes. A flip that changes one check is a line to the border. The checks that report an error are then the ends of chains of flips. To explain them, join them in pairs or connect them to the border. The most likely way to do this can be found quickly, even for large codes. This decision is called matching. If the rate is a symbol, the pairing is chosen once, for the rates in `decoder["ReferenceRates"]`, and kept for all others.

For the surface code of distance 3 and bit flips, the pairing chosen for $p=1/1000$ is as good as the best decision for all $p<1/2$:

```wl
Simplify[QECLogicalErrorRate[surface, "BitFlip"[p], "Decoder" -> "Matching"] - QECLogicalErrorRate[surface, "BitFlip"[p]], 0 < p < 1/2]
```

```text
0
```

Matching needs faults that change at most two detectors. An error on one qubit of the Steane code can change more, so matching is refused. In the message, a detector "fires" when it is 1:

```wl
QECDecoder[steane, "Depolarizing"[1/100], "Method" -> "Matching"]
```

```text
QECDecoder::notgraphlike: Matching finds the most likely set of faults only if the faults are independent and each fires at most two detectors. Here one fault fires 4 of them. Use the default, the most probable class, or accept an approximation with {"Matching", "Approximate" -> True}.
Failure["notgraphlike", ...]
```

### Sampling

An exact rate needs the probability of every set of results. If there are too many, give a number of runs as the third argument. The rate is then an estimate from random runs. The surface codes of distance 3, 5 and 7 with bit flips at two rates, below and above the point where their order changes:

```wl
SeedRandom[1];
TableForm[Table[QECLogicalErrorRate[QECCode["Surface"[d]], "BitFlip"[p], 20000, "Decoder" -> "Matching"], {p, {0.05, 0.16}}, {d, {3, 5, 7}}],
 TableHeadings -> {{"p = 0.05", "p = 0.16"}, {"d = 3", "d = 5", "d = 7"}}]
```

```text
           d = 3    d = 5     d = 7
p = 0.05   0.0354   0.02325   0.0143
p = 0.16   0.2365   0.2837    0.3122
```

At 5% the larger codes are better, and at 16% they are worse. For matching the change is known to be near 10.3% ([Wang, Harrington and Preskill 2003](https://arxiv.org/abs/quant-ph/0207088)). An estimate from $N$ runs has an uncertainty of about $\sqrt{r/N}$, where $r$ is the rate.

Sampling also works with the best decision, which is then calculated for each run that was drawn. The surface code of distance 3 with noisy gates, three rounds, best decision and one readout with matching:

```wl
SeedRandom[1];
{QECLogicalErrorRate[surface, "Circuit"[1/500], 20000, "Rounds" -> 3],
 QECLogicalErrorRate[surface, "Circuit"[1/500], 20000, "Rounds" -> 3, "Basis" -> "Z", "Decoder" -> "Matching"]}
```

```text
{0.00515, 0.0041}
```

The two numbers answer different questions. The first counts every logical error, the second only those that change the logical $Z$. With noisy gates, a fault can change more than two detectors, so matching is refused for the whole qubit. For one readout it uses only the checks that see the errors changing this readout, and of these each fault changes at most two. For the whole qubit, `"Decoder" -> {"Matching", "Approximate" -> True}` accepts an approximation instead.

### When a calculation is too large

`QECLogicalErrorRate` never replaces an exact calculation by an estimate. It stops and says what can be done:

```wl
QECLogicalErrorRate[QECCode["Surface"[5]], "Circuit"[p], "Rounds" -> 5]
```

```text
QECLogicalErrorRate::detbig: The detector model has 144 detectors and 2 observables, so an exact rate, or a table of all decisions, needs 89202980794122492566142873090593446023921664 numbers, above $QECExactDetectorLimit = 16777216. Give a number of samples as a third argument, use fewer rounds, or for one readout of a CSS code let the decision use fewer checks, "Results" -> "ReadoutChecks".
Failure["detbig", ...]
```

Only `QECThreshold` changes to random runs by itself, and its answer then comes with an uncertainty. The limits are ordinary variables, listed at the end, and can be raised if there is enough memory.

### Exchange with Stim

[Stim](https://github.com/quantumlib/Stim) is a widely used simulator for such circuits. An experiment can be written in its format if its rates are numbers and the options `"Extraction"` and `"Basis"` have their default values. The text contains one readout, the logical $Z$, or the logical $X$ with `circuit["Stim", "Observable" -> "X"]`. The first lines for the bit-flip code:

```wl
Column[Take[StringSplit[QECCircuit[bitFlip, "Circuit"[1/200], 2]["Stim"], "\n"], 16]]
```

```text
# 3 data qubits, 2 check ancillas, 2 noisy rounds, Z-basis memory
# emitted by QECCircuit
# --- encode ---
H 1
H 0
CZ 1 2
H 1
CZ 0 1
H 0
# --- round 1 ---
R 3
X_ERROR(0.005) 3
CX 0 3
DEPOLARIZE2(0.005) 0 3
CX 1 3
DEPOLARIZE2(0.005) 1 3
```

Stim counts qubits from 0, so its qubits 0 to 2 hold the state and qubit 3 is the first extra qubit. The first gates prepare the logical state without noise. In round 1, `R` resets the extra qubit, and `X_ERROR` is the fault of this reset. `CX` is a CNOT gate, and `DEPOLARIZE2` is its fault, one of the 15 Pauli errors on two qubits.

A circuit in this format can also be read. Only the instructions that Stim uses for its own surface code circuits are known, so a text written by the package, which can contain `CZ`, may be refused. All errors in the text must have the same rate. In the text below, three qubits are reset, flip with probability 0.01, and are measured. `rec[-3]`, `rec[-2]` and `rec[-1]` are the results of the first, second and third qubit, counted back from the latest. The two detectors compare neighbours, and the protected result is that of the third qubit. The rule `0.01 -> p` replaces the number by a symbol, so the answer is a formula, that of the first example:

```wl
text = "R 0 1 2\nX_ERROR(0.01) 0 1 2\nM 0 1 2\nDETECTOR rec[-3] rec[-2]\nDETECTOR rec[-2] rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]";
QECCircuit[text, 0.01 -> p]["LogicalErrorRate"]
```

```text
Piecewise[{{3*p^2 - 2*p^3, p <= 1/2}}, 1 - 3*p^2 + 2*p^3]
```

## Details and options

### Properties

Each object lists its properties with `"Properties"`. The most useful ones:

<!-- #| style: DefinitionBox -->
| `QECCode` |   |
|---|---|
| `"Generators"`, `"CheckMatrix"`, `"Signs"` | the checks as Pauli strings, as a matrix of bits ($X$ part, then $Z$ part), and their signs |
| `"Parameters"`, `"Qubits"`, `"LogicalQubits"`, `"Distance"` | $\{n,k,d\}$ and the single numbers |
| `"LogicalX"`, `"LogicalZ"`, `"MinimumWeightLogical"` | the logical operators, and one on the fewest qubits |
| `"CSSQ"`, `"PerfectQ"` | whether it is a CSS code, and whether errors on up to $(d-1)/2$ qubits use up all syndromes |
| `"Syndrome"`, *pauli* | the checks that *pauli* changes |
| `"CorrectionCycle"`, *pauli* | syndrome, correction and outcome for one error |
| `"ErrorProbability"`, *noise*, *pauli* | the probability of this error on all qubits |
| `"LogicalPauliProbabilities"`, *noise*; `"LogicalChannel"`, *noise* | the noise that remains after correction |
| `"KnillLaflammeMatrix"`, *errors*; `"CorrectableQ"`, *errors* | whether these errors can be corrected |
| `"EncodingCircuit"`, `"Encoder"`, `"Codewords"`, `"SyndromeMeasurement"`, `"Recovery"` | circuits, states and operations as objects of the framework |
| `"CodespaceProbability"`, *vector* | the probability that *n* copies of a qubit with this Bloch vector are found in the code |
| `"CheckOrder"` | the order in which each check visits its qubits |
| `"LogicalAction"`, *gate* | what a gate applied to every qubit does to the logical qubits |

<!-- #| style: DefinitionBox -->
| `QECCircuit` |   |
|---|---|
| `"Diagram"`, `"Instructions"`, `"GateCounts"`, `"Depth"` | the circuit of all noisy rounds |
| `"DetectorModel"` | the table of faults, a `QECDetectorModel` |
| `"Stim"` | the experiment in Stim's format; the rates must be numbers |

<!-- #| style: DefinitionBox -->
| `QECDetectorModel` |   |
|---|---|
| `"Locations"`, `"Probabilities"` | where each fault happens, and its probability |
| `"DetectorMatrix"`, `"ObservableMatrix"` | the detectors and the logical operators that each fault changes |
| `"DetectorRates"` | how often each detector is 1 |
| `"UndetectableFaults"` | faults that change a logical operator and no detector |
| `"LogicalErrorRate"`, `"Acceptance"`, `"Failure"` | as in the report of `QECLogicalErrorRate` |

<!-- #| style: DefinitionBox -->
| `QECDecoder` |   |
|---|---|
| `QECDecoder[code]` | the error on the fewest qubits, for checks without error |
| `QECDecoder[code, noise]` | the most probable logical effect for this noise |
| `QECDecoder[model]` | the same for a `QECDetectorModel` |
| `QECDecoder[code, f]` | the correction *f*[*syndrome*] |
| *decoder*[*syndrome*] | the correction, as a Pauli operator |
| *decoder*[*detectors*] | for a decoder made for checks that can be wrong: one bit for each logical operator of the experiment, with 1 if its value has to be reversed |
| `"Method"`, `"Reach"`, `"Table"` | the rule, the number of errors it looks for, and all its answers |

### Options

`QECLogicalErrorRate`, `QECPseudothreshold` and `QECThreshold` share these options, except that `QECThreshold` has neither `"Basis"` nor `"Results"`:

| Option | Default | Meaning |
|---|---|---|
| `"Decoder"` | [Automatic]() | the decision |
| `"Rounds"` | [Automatic]() | number of rounds: one if the checks have no error, otherwise the distance of the code. For a named family, `QECThreshold` takes the size of each code |
| `"Basis"` | [All]() | count every logical error, or only those that change the logical `"Z"` or `"X"` |
| `"Results"` | `"AllChecks"` | the results that the decision uses; or `"ReadoutChecks"` |
| `"Extraction"` | `"BareAncilla"` | how checks are measured: with one extra qubit for each, or `"Transversal"`, with one for each qubit of the check |
| `"DecoderReach"` | [Automatic]() | the number of errors up to which `"MinimumWeight"` looks |

`QECThreshold` has three more: `"Shots"`, the number of runs for each point if the curves are sampled, `"Range"`, the interval of rates, and `"Points"`, the number of points in it.

### Limits

| Variable | Default | Limits |
|---|---|---|
| `$QECExactDetectorLimit` | $2^{24}$ | the numbers in one table, for exact rates |
| `$QECExactEnumerationLimit` | $2^{20}$ | the errors that are listed one by one |
| `$QECSymbolicLimit` | $2^{24}$ | the numbers in one calculation with symbols |
| `$QECRunLimit` | $2^{16}$ | the numbers carried for one sampled run |
| `$QECStabilizerGroupLimit` | $2^{20}$ | the products of generators that are listed |
| `$QECDenseQubitLimit` | 10 | the qubits for codewords and operations as full matrices |

`QECClearCache[]` frees the memory of stored results.

### What the model leaves out

- The noise consists of Pauli errors, and errors at different places are independent. Rotations by a small angle and loss of energy are not Pauli errors, and a channel that describes them is refused.
- The state is prepared without error, and the last round of checks is perfect.
- The rate $p$ means something else in each kind of noise: an error on a qubit, or a fault of a gate. Do not compare a threshold for one kind with a threshold for another.
- The circuit is written check by check. Operations on separate qubits can overlap, but the order is not chosen to save time. Another order can take fewer time steps. This matters when waiting qubits have errors.

## Sources

- D. Gottesman, *Stabilizer Codes and Quantum Error Correction*, [arXiv:quant-ph/9705052](https://arxiv.org/abs/quant-ph/9705052): codes, logical operators, syndromes, and the codes made from others.
- E. Dennis, A. Kitaev, A. Landahl and J. Preskill, *Topological quantum memory*, [arXiv:quant-ph/0110143](https://arxiv.org/abs/quant-ph/0110143): surface code, repeated checks, matching and thresholds.
- C. Wang, J. Harrington and J. Preskill, [arXiv:quant-ph/0207088](https://arxiv.org/abs/quant-ph/0207088): the threshold of matching.
- C. Gidney, *Stim: a fast stabilizer circuit simulator*, [arXiv:2103.02202](https://arxiv.org/abs/2103.02202): detectors and the table of faults.