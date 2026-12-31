---
Template: Symbol
Name: QECCliffordHierarchyLevel
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
Flag: Future
URI: Wolfram/QuantumFramework/ref/QECCliffordHierarchyLevel
Keywords: [Clifford hierarchy, Clifford gate, T gate, Toffoli, magic state, gate teleportation, Pauli operator, fault tolerance, quantum error correction]
SeeAlso: [QECCode, QECCircuit, QECThreshold, QuantumOperator, PauliStabilizer]
RelatedTutorials: [LawsOfErrorCorrection]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

## Usage

<code>[QECCliffordHierarchyLevel]()[*u*]</code> gives the level of the gate *u* in the Clifford hierarchy: 1 for a Pauli operator, 2 for any other Clifford gate, 3 for the T gate.

## Details & Options

- Load the function with ``Needs["Wolfram`QuantumFramework`QEC`"]``.

- The [laws of quantum error correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection) follow each Pauli operator through a circuit. In a circuit of Clifford gates it stays a single one. A gate of a higher level can turn it into a sum of several, and the central formula becomes a sum over paths. The level says how far a gate is from the Clifford gates.

- Level 1 holds the Pauli operators. A gate $U$ is in level $k$ if $UPU^\dagger$ is in level $k-1$ for every Pauli operator $P$. Each level contains the one before, and the function gives the smallest $k$.

- Level 2 is the Clifford group: these gates turn every Pauli operator into a Pauli operator. A gate whose lowest level is 3 or higher turns at least one Pauli operator into something else.

- Levels 1 and 2 are groups. From level 3 on, the product of two gates of a level can lie outside it.

- A phase factor of the whole gate is ignored.

- The gate *u* can be given in the following forms:

|   |   |
|---|---|
| `"T"`, `"Toffoli"`, `"C"["T"]` | the name of a gate that [QuantumOperator]() knows |
| a [QuantumOperator]() | an operator on qubits |
| a matrix | a unitary matrix with $2^n$ rows, for *n* qubits |

- The following option can be given:

| Option | Default | Meaning |
|---|---|---|
| `"MaxLevel"` | 4 | the highest level that is tried |

- If the gate is in none of these levels, the result is `Missing["AboveLevel", max]`.

- The definition is checked on the matrix. Exact entries are compared exactly, and decimal ones up to rounding.

## Basic Examples

The gates X, H, CNOT, T and Toffoli:

```wl
AssociationMap[QECCliffordHierarchyLevel, {"X", "H", "CNOT", "T", "Toffoli"}]
```
<!-- => <|"X" -> 1, "H" -> 2, "CNOT" -> 2, "T" -> 3, "Toffoli" -> 3|> -->

X is a Pauli operator. H and CNOT turn Pauli operators into Pauli operators. T and Toffoli do not.

---

The T gate turns $X$ into a sum of two Pauli operators:

```wl
t = QuantumOperator["T"];
turned = t @ QuantumOperator["X"] @ t["Dagger"];
Simplify[Normal[turned["Matrix"]] == (PauliMatrix[1] + PauliMatrix[2])/Sqrt[2]]
```
<!-- => True -->

This sum is a Clifford gate, one level below T:

```wl
QECCliffordHierarchyLevel[turned]
```
<!-- => 2 -->

## Scope

An operator put together from gates, here T followed by H:

```wl
QECCliffordHierarchyLevel[QuantumOperator["H"] @ QuantumOperator["T"]]
```
<!-- => 3 -->

---

A circuit, turned into one operator:

```wl
QECCliffordHierarchyLevel[QuantumCircuitOperator[{"H" -> 1, "CNOT" -> {1, 2}, "S" -> 2}]["QuantumOperator"]]
```
<!-- => 2 -->

---

A matrix. This one changes the sign of $\lvert111\rangle$ only:

```wl
QECCliffordHierarchyLevel[DiagonalMatrix[{1, 1, 1, 1, 1, 1, 1, -1}]]
```
<!-- => 3 -->

## Options

### MaxLevel

The gate that multiplies $\lvert1\rangle$ by $e^{2\pi i/2^k}$ is in level $k$. For $k=1,2,3$ it is $Z$, $S$ and $T$:

```wl
Table[QECCliffordHierarchyLevel[DiagonalMatrix[{1, Exp[2 Pi I/2^k]}], "MaxLevel" -> 6], {k, 1, 6}]
```
<!-- => {1, 2, 3, 4, 5, 6} -->

## Applications

Many codes allow Clifford gates to be done directly on the encoded qubits, but not T. The T gate can then be done with a qubit prepared in the state $(\lvert0\rangle+e^{i\pi/4}\lvert1\rangle)/\sqrt2$, called a magic state. A CNOT couples it to the data qubit, here in the state $a\lvert0\rangle+b\lvert1\rangle$, and the second qubit is measured:

```wl
data = {a, b};
magic = {1, Exp[I Pi/4]}/Sqrt[2];
state = Normal[QuantumCircuitOperator[{"CNOT" -> {1, 2}}][QuantumTensorProduct[QuantumState[data], QuantumState[magic]]]["StateVector"]];
{zero, one} = Transpose[Partition[state, 2]];
```

If the result is 0, the first qubit already carries T times the data:

```wl
tMatrix = DiagonalMatrix[{1, Exp[I Pi/4]}];
Simplify[Sqrt[2] zero == tMatrix . data]
```
<!-- => True -->

If the result is 1, the first qubit carries the inverse of T times the data, up to a phase. The gate $T^2=S$ corrects this:

```wl
sMatrix = DiagonalMatrix[{1, I}];
Simplify[{Sqrt[2] one == Exp[I Pi/4] ConjugateTranspose[tMatrix] . data, Sqrt[2] sMatrix . one == Exp[I Pi/4] tMatrix . data}]
```
<!-- => {True, True} -->

For a gate that changes only the phase of $\lvert1\rangle$, the correction is the same gate with twice the angle. For the angles $2\pi/2^k$ with $k\geq2$ this lowers the level by one. T is in level 3, so its correction is a Clifford gate:

```wl
QECCliffordHierarchyLevel /@ {tMatrix, tMatrix . tMatrix}
```
<!-- => {3, 2} -->

## Properties and Relations

The gate that multiplies $\lvert1\rangle$ by $e^{i\theta}$ turns $X$ into $X$ times the gate with the angle $-2\theta$, up to a phase:

```wl
phase[x_] := DiagonalMatrix[{1, Exp[I x]}];
Simplify[phase[theta] . PauliMatrix[1] . ConjugateTranspose[phase[theta]] == Exp[I theta] PauliMatrix[1] . phase[-2 theta], Element[theta, Reals]]
```
<!-- => True -->

Each level down doubles the angle. With $\theta=2\pi/2^k$, $k-1$ steps lead to the angle $\pi$ up to a full turn, which is $Z$. This is why the gate is in level $k$.

---

Check the definition for the Toffoli gate. The Pauli operators $X$ and $Z$ on each of the three qubits become:

```wl
toffoli = QuantumOperator["Toffoli"];
Table[QECCliffordHierarchyLevel[toffoli @ QuantumOperator[s, {j}] @ toffoli["Dagger"]], {s, {"X", "Z"}}, {j, 3}]
```
<!-- => {{2, 2, 1}, {1, 1, 2}} -->

All are in level 1 or 2, and not all in level 1, so the gate is in level 3. For example, $X$ on the first qubit becomes a sum of four Pauli operators:

```wl
Normal[(toffoli @ QuantumOperator["X", {1}] @ toffoli["Dagger"])["PauliDecompose"]]
```
<!-- => {"XZX" -> -1/2, "XZI" -> 1/2, "XIX" -> 1/2, "XII" -> 1/2} -->

---

A control raises the level of these gates by one:

```wl
Table[QECCliffordHierarchyLevel /@ {g, "C"[g]}, {g, {"Z", "S", "T"}}]
```
<!-- => {{1, 2}, {2, 3}, {3, 4}} -->

---

A phase factor of the whole gate does not change its level:

```wl
QECCliffordHierarchyLevel[Exp[I Pi/7] DiagonalMatrix[{1, Exp[I Pi/4]}]]
```
<!-- => 3 -->

## Possible Issues

A product of gates of level 3 can lie outside level 3. T, then H, then T is in none of the first four levels:

```wl
t = QuantumOperator["T"];
QECCliffordHierarchyLevel[t @ QuantumOperator["H"] @ t]
```
<!-- => Missing["AboveLevel", 4] -->

---

Some gates are in no level at all, such as a rotation about the $Z$ axis by an angle that is not a multiple of $\pi/2^m$ for any $m$. The function only says that the gate is above the highest level tried:

```wl
QECCliffordHierarchyLevel[DiagonalMatrix[{1, Exp[I]}], "MaxLevel" -> 10]
```
<!-- => Missing["AboveLevel", 10] -->

---

The angle must be a number, because the level depends on it:

```wl
Head[QECCliffordHierarchyLevel[DiagonalMatrix[{1, Exp[I theta]}]]]
```
<!-- => QECCliffordHierarchyLevel::gate, Failure -->

---

A decimal phase below about $10^{-10}$ counts as rounding, and the gate as the identity. An exact one is not ignored:

```wl
{QECCliffordHierarchyLevel[DiagonalMatrix[{1, Exp[I 10.^-11]}]], QECCliffordHierarchyLevel[DiagonalMatrix[{1, Exp[I 10^-11]}]]}
```
<!-- => {1, Missing["AboveLevel", 4]} -->

---

Up to level 3 it is enough to try $X$ and $Z$ on each qubit. Every level above needs all $4^n-1$ Pauli operators on $n$ qubits other than the identity. For four qubits this already takes several seconds.
