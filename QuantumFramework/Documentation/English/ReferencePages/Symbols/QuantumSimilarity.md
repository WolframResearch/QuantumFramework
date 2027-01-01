---
Template: Symbol
Name: QuantumSimilarity
Context: Wolfram`QuantumFramework`
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QuantumSimilarity
Keywords: [quantum similarity, fidelity, state comparison, similarity measure, complement of distance]
SeeAlso: [QuantumDistance, QuantumState]
RelatedTutorials: [[Wolfram Quantum Framework Tutorial](Tutorial)]
RelatedGuides: [WolframQuantumComputationFramework]
---

<!--
Source of QuantumSimilarity.nb, built with MarkdownToNotebook. Every example state outside
Possible Issues and Options is a density matrix (positive semidefinite, unit trace) or a
normalized state vector, and none issues a message; the example under Options compares a
numerical solution with the exact state; the two examples under Possible Issues show the
QuantumDistance::notphysical and QuantumDistance::notnormalized messages.
Tests/CleanupRegression.wlt replays these examples ("B1-Examples-Match",
"B1-Examples-Match-NonPSD" and "B1-Examples-Match-Unnormalized"), so a change to one needs
the same change to the other.
-->

## Usage

<code>[QuantumSimilarity]()[$qs_{1}$,$qs_{2}$,*t*]</code> returns the similarity between two quantum discrete states using measure *t*, a number in [0,1] for numeric state vectors and positive semidefinite matrices (single-qubit states for `"Bloch"`).

## Details & Options

- <code>[QuantumSimilarity]()[…]</code> returns the similarity between two input states, a number in [0,1] when both are numeric and each is a state vector or a positive semidefinite matrix; `"Bloch"` is defined for single qubits only. In <code>[QuantumSimilarity]()[$qs_{1}$,$qs_{2}$,*t*]</code> the following similarity measures *t* are supported:

|   |   |
|---|---|
| `"Fidelity"` | Similarity based on the fidelity between two states |
| `"Trace"` | Similarity based on the trace distance between two states |
| `"Bures"` | Similarity based on the Bures distance between two states |
| `"BuresAngle"` | Similarity based on the Bures angle between two states |
| `"HilbertSchmidt"` | Similarity based on the Hilbert-Schmidt distance |
| `"Bloch"` | Similarity based on the Euclidean distance between two Bloch vectors (single qubit only) |
| `"RelativeEntropy"` | Similarity based on the relative von Neumann entropy between two states |
| `"RelativePurity"` | $Tr[\rho_{1}.\rho_{2}]$ |

- If no measure *t* is given, `"Fidelity"` is used.

- Each similarity is constructed from the corresponding [QuantumDistance]() measure *d* by the rules below, so that identical states give similarity `1` and states with orthogonal supports give similarity `0`, with two exceptions: the `"RelativePurity"` similarity of a mixed state with itself is its purity $Tr[\rho^{2}]$, less than `1`, and the `"HilbertSchmidt"` similarity of two states with orthogonal supports is $1-\sqrt{(Tr[\rho_{1}^{2}]+Tr[\rho_{2}^{2}])/2}$, above `0` unless both states are pure. For `"Fidelity"`, `"Trace"`, `"Bloch"`, and `"RelativePurity"`, the similarity is $1-d$. For `"Bures"` and `"HilbertSchmidt"` (whose distance ranges in $[0,\sqrt{2}]$), the similarity is $1-\frac{d}{\sqrt{2}}$. For `"BuresAngle"` (whose distance ranges in $[0,\frac{\pi }{2}]$), the similarity is $1-\frac{d}{\frac{\pi }{2}}$. The `"RelativeEntropy"` case is unbounded and uses an exponential decay: similarity is $2^{-d}$. See [QuantumDistance]() for the underlying distance formulas.

- The similarities are defined for density matrices, which are Hermitian and positive semidefinite with unit trace. An input whose trace is a positive number other than 1, such as a state vector whose squared norm is not 1, is divided by its trace first, so the range [0,1] holds for any numeric state vector and positive semidefinite matrix. An exact positive trace other than 1 issues a `QuantumDistance::notnormalized` message; a machine-precision trace is divided in any case, and issues the message when it is more than $10^{-8}$ from 1. A symbolic input is rescaled only when its trace evaluates to a number, and is otherwise used as given; <code>*qs*["Normalized"]</code> gives the state it stands for. An input whose trace is 0, negative, or not real, or a numeric input that, once divided by its trace, is not Hermitian (tested exactly when its entries, once divided, are exact rational or complex rational numbers, and otherwise by [HermitianMatrixQ]() with a tolerance of $10^{-8}$) or has a machine-precision eigenvalue below $-10^{-8}$, issues a `QuantumDistance::notphysical` message, and the similarity is computed from it as it is. The entries of an exact input multiplied by an irrational number, as $\rho/\sqrt{2}$ for a matrix $\rho$ of rational entries, need not be rational once divided by the trace, and such an input is then tested with the tolerance. A machine-precision trace counts as 0 when its absolute value is at most $10^{-8}$ times the Frobenius norm of the numeric entries of the matrix, as positive when its real part exceeds, and its imaginary part is at most, $10^{-8}$ times the larger of that norm and the absolute value of the trace, and otherwise as negative or not real. A machine-precision state vector whose squared norm underflows to 0 counts as the zero vector. An exact trace whose sign cannot be decided, numerically or, for an algebraic trace, with [RootReduce](), is used as given, and a matrix with a symbolic entry is checked only through its trace.

- The option [Tolerance]() states how accurately the inputs are known:

|   |   |   |
|:---|:---|:---|
| [Tolerance]() | [Automatic]() | the accuracy of an approximate density matrix |

- With <code>[Tolerance]() -> *e*</code>, each approximate density matrix is taken to be within *e* of the true state in operator norm, as a numerical solution or a reconstruction from measured data is. A matrix that is not positive semidefinite is replaced by the nearest density matrix, the one its `"Physical"` property gives, when that changes it by less than *e* in operator norm; otherwise a <code>[Failure]()</code> object is returned. A density matrix that is physical to round-off is used as it is, and the option does not apply to state vectors or to exact and symbolic matrices. [QuantumEntanglementMonotone]() and [QuantumEntangledQ]() accept a state by the same rule.

- With [Tolerance]() given, `"RelativeEntropy"` returns [Indeterminate]() when the first state has a population where the density matrix nearest to the second has none: within the accuracy *e*, the similarity can be 0 or not.

- The `"Bloch"` similarity is defined for a single qubit; for any other dimension it returns a <code>[Failure]()</code> object.

## Basic Examples

Find the similarity between two pure states in terms of fidelity:

```wl
QuantumSimilarity[QuantumState["0"], QuantumState["1"]]
```
<!-- => 0 -->

---

Find the similarity between two mixed states in terms of fidelity:

```wl
QuantumSimilarity[QuantumState[{{1/4, 0}, {0, 3/4}}], 
 QuantumState[{{1/2, 0}, {0, 1/2}}]]
```
<!-- => Sqrt[3/2]/2 + 1/(2 Sqrt[2]) -->

---

Find the similarity between a pure state and a mixed state:

```wl
QuantumSimilarity[QuantumState[{{1/4, 0}, {0, 3/4}}], 
 QuantumState[{1, 0}]]
```
<!-- => 1/2 -->

---

Find the similarity between two quantum states using the trace measure:

```wl
QuantumSimilarity[QuantumState[{{1/4, 1/4}, {1/4, 3/4}}], 
 QuantumState["+"], "Trace"]
```
<!-- => 1 - 1/(2 Sqrt[2]) -->

## Scope

Find the similarity between multiqubit states:

```wl
QuantumSimilarity[QuantumState["GHZ"], 
 QuantumState["W"], "HilbertSchmidt"]
```
<!-- => 0 -->

---

Find the similarity between qudit states:

```wl
QuantumSimilarity[QuantumState[{1, 0, 0}, 3], 
 QuantumState[{1/Sqrt[3], 0, Sqrt[2/3]}, 3]]
```
<!-- => 1/Sqrt[3] -->

## Options

### Tolerance

A coherent state of a damped oscillator stays coherent. Solve its Lindblad equation numerically, and define the exact state:

```wl
Needs["Wolfram`QuantumFramework`SecondQuantization`"];
a = AnnihilationOperator[];
\[Rho]t = QuantumEvolve[a["Dagger"] @ a, {a} -> {1/5}, 
   CoherentState[][1], {t, 0, 5}];
\[Psi][t_] := CoherentState[][Exp[-I t - 0.1 t]]
```

The solver leaves the density matrix with an eigenvalue a little below 0. With the accuracy of the solution given, the similarity is computed from the nearest density matrix, without a message:

```wl
QuantumSimilarity[\[Psi][#], \[Rho]t[#], Tolerance -> 10^-5] & /@ Range[5]
```
<!-- => five numbers between 1 - 10^-6 and 1 -->

## Properties and Relations

The maximally mixed state and $|+\rangle$ have the same populations in the computational basis, $\{1/2, 1/2\}$, but different fidelity similarities to $\mathrm{diag}(1/4, 3/4)$. The maximally mixed state commutes with it, so its similarity is the overlap $\sum_i \sqrt{p_i q_i}$ of the populations $p_i$ and $q_i$ of the two states; $|+\rangle$ does not commute with it, and its similarity is smaller:

```wl
QuantumSimilarity[QuantumState[{{1/4, 0}, {0, 3/4}}], #] & /@ 
 {QuantumState[{{1/2, 0}, {0, 1/2}}], QuantumState["+"]}
```
<!-- => {Sqrt[3/2]/2 + 1/(2 Sqrt[2]), 1/Sqrt[2]} -->

## Possible Issues

These two Hermitian matrices have unit trace but each has a negative eigenvalue, so neither is a density matrix; the similarity falls outside [0,1], and a message is issued:

```wl
QuantumSimilarity[QuantumState[{{1/4, 1}, {1, 3/4}}], 
 QuantumState[{{1/2, 2}, {2, 1/2}}], "Trace"]
```
<!-- => QuantumDistance::notphysical message, then 1 - Sqrt[17]/4 -->

---

The identity matrix has trace 2, so it is divided by its trace and read as the maximally mixed state, and a message is issued:

```wl
QuantumSimilarity[QuantumState[{{1/4, 0}, {0, 3/4}}], 
 QuantumState[{{1, 0}, {0, 1}}]]
```
<!-- => QuantumDistance::notnormalized message, then Sqrt[3/2]/2 + 1/(2 Sqrt[2]) -->
