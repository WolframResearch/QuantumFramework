---
Template: Symbol
Name: QECCode
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QECCode
Keywords: [stabilizer code, quantum error correction, syndrome, logical operator, code distance, CSS code, surface code, Steane code, Knill-Laflamme condition, pseudothreshold]
SeeAlso: [QECCircuit, QECDetectorModel, QECDecoder, QECLogicalErrorRate, QECBosonicCode, PauliStabilizer]
RelatedTutorials: [LawsOfErrorCorrection]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

## Usage

<code>[QECCode]()[{*g1*, *g2*, …}]</code> represents the stabilizer code whose checks are the Pauli strings *g1*, *g2*, ….

<code>[QECCode]()[*name*]</code> gives a named code, such as `"SteaneCode"`, or a member of a family, such as `"Surface"[3]`.

<code>[QECCode]()[…][*prop*]</code> gives the property *prop* of the code.

## Details & Options

- Load the function with ``Needs["Wolfram`QuantumFramework`QEC`"]``.

- The checks are Pauli operators that commute with each other. The encoded states are those on which every check has the value $+1$. With $n$ qubits and $m$ independent checks they carry $k=n-m$ logical qubits.

- In the [laws of quantum error correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection) a code is the encoding $V$, which takes each logical state to its encoded state. For a Pauli operator $Q$, $V^\dagger QV$ is 1 if $Q$ is a product of checks, and $-1$ if $-Q$ is. It is a logical Pauli operator if $Q$ is a logical operator, and 0 if $Q$ anticommutes with a check.

- A check can have a sign, as in `"-ZZI"`.

- The following codes and families have names:

|   |   |
|---|---|
| `"BitFlipCode"`, `"PhaseFlipCode"` | three qubits, against $X$ errors or against $Z$ errors |
| `"5QubitCode"`, `"SteaneCode"`, `"ShorCode"` | 5, 7 and 9 qubits, against any error on one qubit |
| `"Repetition"[n]`, `"PhaseRepetition"[n]` | the first two for *n* qubits, at least 2 |
| `"Surface"[d]`, `"Toric"[d]` | the rotated surface code and the toric code of distance *d*, at least 2 |
| `"DistanceTwo"[n]`, `"Hamming"[r]` | *n* qubits with distance 2, for even *n* from 4 on; $2^r-1$ qubits with distance 3, for *r* from 3 on |
| `"CSS"[hx, hz]` | $X$ checks and $Z$ checks from the rows of two binary matrices |
| `"Concatenated"[outer, inner]` | each qubit of the code *outer* is encoded again with the code *inner*, which has one logical qubit |
| `"Pasted"[code1, code2, s1, s2]` | two codes side by side: the first *s1* and *s2* checks stay as they are, the others are multiplied in pairs |
| `"QubitRemoved"[code, q]` | the code without qubit *q*, which uses up two checks |

- Properties of the code:

|   |   |
|---|---|
| `"Generators"` | the checks |
| `"Qubits"`, `"LogicalQubits"`, `"Distance"` | $n$, $k$ and the distance $d$ |
| `"Parameters"` | the list of these three |
| `"LogicalX"`, `"LogicalZ"`, `"LogicalOperators"` | Pauli operators that act as $X$ and $Z$ on the logical qubits |
| `"CSSQ"` | whether the checks can be chosen to consist only of $X$ or only of $Z$ |
| `"Encoder"`, `"Codewords"`, `"Codespace"` | $V$ as an operator, the encoded basis states, and the projector $VV^\dagger$ |
| `"EncodingCircuit"` | gates that prepare the encoded $\lvert 0\rangle$ |
| `"SyndromeMeasurement"` | the measurement of all checks |
| `"WeightEnumerator"`, `"DualWeightEnumerator"` | how many Pauli operators of each weight are products of checks, and how many commute with all checks |

- The distance is the smallest number of qubits on which a Pauli operator can change the logical state.

- Properties that depend on an error, a gate or the noise:

|   |   |
|---|---|
| <code>"Syndrome", *error*</code> | 1 for each check that anticommutes with the error, 0 for the others |
| <code>"CorrectionCycle", *error*</code> | the syndrome, the correction of the error on the fewest qubits, and what is left |
| <code>"Recovery", *syndrome*</code> | this correction as a channel |
| <code>"LogicalPauliQ", *pauli*</code> | whether a Pauli operator acts as a logical operator |
| <code>"StabilizerMemberQ", *pauli*</code> | whether it is a product of checks, with its sign |
| <code>"KnillLaflammeMatrix", *errors*</code> | the numbers $\lambda_{ab}$ in $V^\dagger E_a^\dagger E_bV=\lambda_{ab}I$ |
| <code>"CorrectableQ", *errors*</code> | whether these numbers exist, so that the set of errors can be corrected |
| <code>"LogicalAction", *gate*</code> | what a gate on every qubit does to the logical operators |
| <code>"LogicalPauliProbabilities", *noise*</code> | the probabilities of the logical errors that are left after the correction |
| <code>"Pseudothreshold", *noise*</code> | the error rate below which the code fails less often than qubits without a code; the noise must contain exactly one symbol |

- `"CorrectionCycle"` and `"Recovery"` look for errors on up to $(d-1)/2$ qubits, but on at least one. `"LogicalPauliProbabilities"` uses the best correction for the noise, and needs checks that are read without error.

- A set of errors is a list of Pauli strings, or `"Weight"[t]` for all errors on up to *t* qubits.

- Two codes are equal if they have the same products of checks, signs included.

- `"Encoder"`, `"Codewords"`, `"Codespace"`, `"SyndromeMeasurement"` and `"Recovery"` are given for up to `$QECLimits["DenseQubits"]` qubits. `code["Properties"]` lists all properties.

## Basic Examples

The code that compares neighboring qubits of three:

```wl
code = QECCode[{"ZZI", "IZZ"}]
```

It has one logical qubit, and one error on one qubit can act as a logical operator:

```wl
code["Parameters"]
```
<!-- => {3, 1, 1} -->

The logical operators:

```wl
code["LogicalOperators"]
```
<!-- => X: XXX, Z: IIZ -->

---

The results of the two checks after a flip of one qubit:

```wl
code = QECCode["BitFlipCode"];
Table[error -> code["Syndrome", error], {error, {"XII", "IXI", "IIX"}}]
```
<!-- => {1,0}, {1,1}, {0,1} -->

They are different, so the flipped qubit can be found.

---

The smallest code that corrects any error on one qubit:

```wl
five = QECCode["5QubitCode"];
five["Generators"]
```
<!-- => {"XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"} -->

```wl
{five["Parameters"], five["CorrectableQ", "Weight"[1]]}
```
<!-- => {{5, 1, 3}, True} -->

## Scope

### Codes

The checks can have signs. The first two qubits are now opposite in the encoded states:

```wl
Table[state["Formula"], {state, QECCode[{"-ZZI", "IZZ"}]["Codewords"]}]
```

---

A code from a binary matrix. Its rows give the $X$ checks and the $Z$ checks:

```wl
QECCode["CSS"[{{1, 0, 1, 0, 1, 0, 1}, {0, 1, 1, 0, 0, 1, 1}, {0, 0, 0, 1, 1, 1, 1}}]] == QECCode["SteaneCode"]
```
<!-- => True -->

---

Encode against $Z$ errors, and each of the three qubits again against $X$ errors. The result is the Shor code:

```wl
QECCode["Concatenated"[QECCode["PhaseFlipCode"], QECCode["BitFlipCode"]]] == QECCode["ShorCode"]
```
<!-- => True -->

---

The parameters $n$, $k$ and $d$ of some codes:

```wl
QECCode["Catalog"]
```

### States

Encode a qubit in any state:

```wl
code = QECCode["BitFlipCode"];
encoded = code["Encoder"] @ QuantumState[{a, b}];
Normal[encoded["StateVector"]]
```
<!-- => {a, 0, 0, 0, 0, 0, 0, b} -->

Flip the first qubit and measure the checks. The four probabilities belong to the results 00, 01, 10 and 11:

```wl
damaged = QuantumOperator["XII"] @ encoded;
Values[code["SyndromeMeasurement"][damaged]["Probabilities"]]
```
<!-- => {0, 0, 1, 0} -->

The result is 10 whatever $a$ and $b$ are, so the measurement does not disturb the state. Correct it:

```wl
Simplify[code["Recovery", {1, 0}][damaged]["DensityMatrix"] == encoded["DensityMatrix"], a > 0 && b > 0]
```

### Errors

An error on two qubits has the syndrome of another error on one qubit. The correction then leaves a logical error:

```wl
QECCode["5QubitCode"]["CorrectionCycle", "XXIII"]
```

### Gates

A Hadamard gate on each of the seven qubits of the Steane code exchanges the logical $X$ and $Z$. It is a logical Hadamard gate:

```wl
QECCode["SteaneCode"]["LogicalAction", "H"]
```
<!-- => X -> Z, Z -> X -->

### Noise

The logical errors left in the bit-flip code when each qubit flips with probability $p$:

```wl
QECCode["BitFlipCode"]["LogicalPauliProbabilities", "BitFlip"[p]]
```

The encoded qubit suffers only flips. For $p<1/2$ they have the probability $3p^2-2p^3$.

---

The pseudothreshold is the error rate below which a code fails less often than a qubit without a code. For the five-qubit code, when $X$, $Y$ and $Z$ errors are equally probable:

```wl
QECCode["5QubitCode"]["Pseudothreshold", "Depolarizing"[p]]
```
<!-- => (3 - Sqrt[6])/4 -->

If a qubit suffers an error with a probability below this value, five qubits with this code and perfect checks protect the state of one qubit better than a single qubit does.

## Applications

Which errors can a code correct? The Shor code cannot tell a $Z$ error on qubit 1 from one on qubit 2:

```wl
shor = QECCode["ShorCode"];
shor["KnillLaflammeMatrix", {"ZIIIIIIII", "IZIIIIIII"}] // MatrixForm
```
<!-- => {{1, 1}, {1, 1}} -->

It need not. All numbers are 1, so the two errors do the same to every encoded state, and one correction serves both.

---

Compare three codes that correct one error, when $X$, $Y$ and $Z$ are equally probable. The first term of the failure rate at small $p$:

```wl
Table[name -> Series[Refine[QECLogicalErrorRate[QECCode[name], "Depolarizing"[p]], 0 < p < 1/1000], {p, 0, 2}],
 {name, {"5QubitCode", "SteaneCode", "ShorCode"}}]
```
<!-- => 10 p^2, 49 p^2/3, 13 p^2 -->

All fail only if at least two qubits have an error. In the five-qubit code each of the 10 pairs of qubits then leads to a failure. The Shor code has 36 pairs, but it corrects most errors on two qubits. So it fails less often than the Steane code, although it has more qubits.

## Properties and Relations

The projector on the encoded states is the product of $(1+g)/2$ over all checks $g$:

```wl
five = QECCode["5QubitCode"];
matrix[pauli_] := Normal[QuantumOperator[pauli]["Matrix"]];
Dot @@ Table[(IdentityMatrix[2^5] + matrix[g])/2, {g, five["Generators"]}] == Normal[five["Codespace"]["Matrix"]]
```
<!-- => True -->

A result 1 in the syndrome means that the error and the check anticommute:

```wl
Table[Boole[matrix["XIIII"] . matrix[g] == -matrix[g] . matrix["XIIII"]], {g, five["Generators"]}] == five["Syndrome", "XIIII"]
```
<!-- => True -->

---

The number of products of checks that act on 0 to 5 qubits, and the number of Pauli operators that commute with all checks:

```wl
five = QECCode["5QubitCode"];
{products, commuting} = {five["WeightEnumerator"], five["DualWeightEnumerator"]}
```
<!-- => {{1, 0, 0, 0, 15, 0}, {1, 0, 0, 30, 15, 18}} -->

Up to two qubits the numbers agree. On three qubits there are operators that commute with all checks and are no product of them. These are logical operators, so the distance is 3. Each list follows from the other by the MacWilliams identity:

```wl
Simplify[(1 + 3 z)^5/2^4 products . ((1 - z)/(1 + 3 z))^Range[0, 5] == commuting . z^Range[0, 5]]
```
<!-- => True -->

---

A code does not depend on which products of its checks are named:

```wl
QECCode[{"ZZI", "IZZ"}] == QECCode[{"ZZI", "ZIZ"}]
```
<!-- => True -->

---

[QECLogicalErrorRate]() is the probability that the logical error left is not the identity:

```wl
Simplify[1 - QECCode["5QubitCode"]["LogicalPauliProbabilities", "Depolarizing"[p]]["I"] ==
  QECLogicalErrorRate[QECCode["5QubitCode"], "Depolarizing"[p]], 0 < p < 1]
```
<!-- => True -->

## Possible Issues

Checks that do not commute have no common state with the value $+1$. They are refused, also as the checks of a code with gauge qubits:

```wl
QECCode[{"XXI", "IZZ"}]
```

---

A check that is a product of the others is refused:

```wl
QECCode[{"ZZI", "IZZ", "ZIZ"}]
```

---

The bit-flip code has distance 1, not 3, because it does not see a single $Z$ error:

```wl
{QECCode["BitFlipCode"]["Distance"], QECCode["BitFlipCode"]["Syndrome", "ZII"]}
```
<!-- => {1, {0, 0}} -->

---

[PauliStabilizer]() names encoded states, not codes. Its checks include a logical operator, so no logical qubit is left:

```wl
{QECCode[PauliStabilizer["SteaneCode"]]["LogicalQubits"], QECCode["SteaneCode"]["LogicalQubits"]}
```
<!-- => {0, 1} -->

---

Matrices grow as $2^n$ and are refused for large codes:

```wl
QECCode["Surface"[5]]["Encoder"]
```

The syndrome, the logical operators and the failure rate do not need them. The distance is found by a search, which can take long for a large code.
