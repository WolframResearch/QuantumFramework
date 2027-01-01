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
numerical solution with a coherent state; the two examples under Possible Issues show the
QuantumDistance::notphysical and QuantumDistance::notnormalized messages.
Tests/CleanupRegression.wlt replays these examples ("B1-Examples-Match",
"B1-Examples-Match-NonPSD" and "B1-Examples-Match-Unnormalized"), so a change to one needs
the same change to the other.
-->

## Usage

<code>[QuantumSimilarity]()[$qs_{1}$,$qs_{2}$,*t*]</code> returns the similarity between two quantum discrete states using measure *t*.

## Details & Options

- <code>[QuantumSimilarity]()[…]</code> returns the similarity between two input states of the same dimension, a number in [0,1] when both are numeric and physical, and a <code>[Failure]()</code> object for `"Bloch"` beyond a single qubit or for an input that fails the check set by [Tolerance](). In <code>[QuantumSimilarity]()[$qs_{1}$,$qs_{2}$,*t*]</code> the following similarity measures *t* are supported:

|   |   |
|---|---|
| `"Fidelity"` | Similarity based on the fidelity between two states |
| `"Trace"` | Similarity based on the trace distance between two states |
| `"Bures"` | Similarity based on the Bures distance between two states |
| `"BuresAngle"` | Similarity based on the Bures angle between two states |
| `"HilbertSchmidt"` | Similarity based on the Hilbert-Schmidt distance |
| `"Bloch"` | Similarity based on the Euclidean distance between two Bloch vectors (single qubit only) |
| `"RelativeEntropy"` | Similarity based on the relative von Neumann entropy between two states |
| `"RelativePurity"` | $\operatorname{Tr}[\rho_{1}.\rho_{2}]$ |

- If no measure *t* is given, `"Fidelity"` is used.

- Each similarity is constructed from the corresponding [QuantumDistance]() measure *d* by the rules below, so that identical states give similarity `1` and states with orthogonal supports give similarity `0`, with two exceptions: the `"RelativePurity"` similarity of a mixed state with itself is its purity $\operatorname{Tr}[\rho^{2}]$, less than `1`, and the `"HilbertSchmidt"` similarity of two states with orthogonal supports is $1-\sqrt{(\operatorname{Tr}[\rho_{1}^{2}]+\operatorname{Tr}[\rho_{2}^{2}])/2}$, above `0` unless both states are pure. For `"Fidelity"`, `"Trace"`, `"Bloch"`, and `"RelativePurity"`, the similarity is $1-d$. For `"Bures"` and `"HilbertSchmidt"` (whose distance ranges in $[0,\sqrt{2}]$), the similarity is $1-\frac{d}{\sqrt{2}}$. For `"BuresAngle"` (whose distance ranges in $[0,\frac{\pi }{2}]$), the similarity is $1-\frac{d}{\frac{\pi }{2}}$. For `"RelativeEntropy"`, which has no upper bound, the similarity is $2^{-d}$ with *d* in bits, and 0 when the relative entropy is infinite. See [QuantumDistance]() for the underlying distance formulas.

- The similarities are defined for density matrices, which are Hermitian and positive semidefinite with unit trace. A matrix with a positive trace other than 1 is divided by its trace, a state vector with a positive norm other than 1 is divided by its norm, and a `QuantumDistance::notnormalized` message is issued. For an approximate trace, the message is issued only when the trace (for a vector, the squared norm) differs from 1 by more than $10^{-8}$.

- By default, a `QuantumDistance::notphysical` message is issued for an input whose trace is 0, negative or not real, and for a numeric matrix that, once divided by its trace, is not Hermitian or has an eigenvalue below $-10^{-8}$. The similarity is then computed without correcting the matrix, and may be meaningless. Matrices of rational numbers, real or complex, are tested exactly for being Hermitian, and other numeric matrices to within $10^{-8}$.

- An approximate trace *z* counts as 0 if $|z|\leq\delta$, where $\delta$ is $10^{-8}$ times the larger of $|z|$ and the Frobenius norm of the matrix, with symbolic entries replaced by 0. It counts as positive if its real part is above $\delta$ and its imaginary part is at most $\delta$ in size, and the matrix is then divided by the real part. The same holds when [Tolerance]() is given as a number.

- For a matrix with symbolic entries, only the test of the trace is applied. A symbolic trace is left as it is; <code>*qs*["Normalized"]</code> gives the normalized state.

- The option [Tolerance]() gives an error bound for the approximate matrices among the inputs:

|   |   |   |
|:---|:---|:---|
| [Tolerance]() | [Automatic]() | the largest error of an approximate density matrix, in operator norm |

- With the default setting [Automatic](), no matrix is corrected. With <code>[Tolerance]() -> *e*</code>, where *e* is a nonnegative number, each approximate matrix is divided by its trace and replaced by the nearest density matrix (in Hilbert-Schmidt norm) if the two differ by less than *e* in operator norm. Otherwise, or if the trace is 0, negative or not real, a `QuantumDistance::tolstate` message is issued and a <code>[Failure]()</code> object is returned. A matrix that is physical to within round-off is used as it is.

- For approximate inputs, a `"RelativePurity"` overlap below $10^{-10}$ counts as 0, and a weight of the order of round-off does not make the relative entropy infinite. [Tolerance]() does not change this.

- State vectors, exact matrices and symbolic matrices are never corrected. With <code>[Tolerance]() -> *e*</code>, a <code>[Failure]()</code> object is returned if one of them is found not to be physical.

- A suitable *e* for a numerical solution can be estimated by comparing it with a more accurate one. The [AccuracyGoal]() and [PrecisionGoal]() of [QuantumEvolve]() control the error of each step, and do not bound the error of the state.

- [QuantumEntanglementMonotone]() and [QuantumEntangledQ]() apply the same rule to an approximate Hermitian matrix with unit trace when their option [Tolerance]() is a number.

- With a numerical [Tolerance](), `"RelativeEntropy"` gives [Indeterminate]() and a `QuantumDistance::support` message when the second matrix was corrected and the relative entropy computed from the corrected matrix is infinite, because a change of the second matrix by less than *e* can make the similarity nonzero.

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

Load the functions for harmonic oscillators:

```wl
Needs["Wolfram`QuantumFramework`SecondQuantization`"]
```

A coherent state of a damped oscillator stays coherent, here with the amplitude $e^{-it-t/10}$. Solve the Lindblad equation numerically in a finite number of levels, and define the coherent state with that amplitude:

```wl
a = AnnihilationOperator[];
\[Rho]t = QuantumEvolve[a["Dagger"] @ a, {a} -> {1/5}, 
   CoherentState[][1], {t, 0, 5}];
\[Psi][t_] := CoherentState[][Exp[-I t - 0.1 t]]
```

The solver leaves the density matrix with an eigenvalue a little below 0. The error of this solution is about $10^{-6}$, so $10^{-5}$ is a safe bound. With that bound given, the similarity is computed from the nearest density matrix, without a message:

```wl
QuantumSimilarity[\[Psi][#], \[Rho]t[#], Tolerance -> 10^-5] & /@ Range[5]
```
<!-- => five numbers between 1 - 10^-6 and 1 -->

## Properties and Relations

The maximally mixed state and $|+\rangle$ have the same populations in the computational basis, $\{1/2, 1/2\}$, but different fidelity similarities to $\mathrm{diag}(1/4, 3/4)$. The maximally mixed state commutes with it, so its similarity is the overlap $\sum_i \sqrt{p_i q_i}$ of the populations $p_i$ and $q_i$ of the two states; the density matrix of $|+\rangle$ does not, and its similarity is smaller:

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
