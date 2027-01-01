---
Template: Symbol
Name: QuantumDistance
Context: Wolfram`QuantumFramework`
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QuantumDistance
Keywords: [quantum distance, fidelity, trace distance, Bures distance, Bures angle, Hilbert-Schmidt distance, Bloch distance, relative entropy, distance measure]
SeeAlso: [QuantumState, QuantumSimilarity]
RelatedTutorials: [[Wolfram Quantum Framework Tutorial](Tutorial)]
RelatedGuides: [WolframQuantumComputationFramework]
---

<!--
Source of QuantumDistance.nb, built with MarkdownToNotebook. Every example state outside
Possible Issues and Options is a density matrix (positive semidefinite, unit trace) or a
normalized state vector, and none issues a message; the examples under Options compare a
numerical solution with a coherent state, and those under Possible Issues show the
QuantumDistance::notphysical and QuantumDistance::notnormalized messages and the Failure
that "Bloch" returns for a qutrit. The first four Basic Examples, the first two Scope
examples, and the first two Possible Issues examples use the same inputs as the
QuantumSimilarity page, so a change to them belongs on both pages.
-->

## Usage

<code>[QuantumDistance]()[$qs_{1}$,$qs_{2}$,*t*]</code> returns the distance between two quantum discrete states using measure *t*.

## Details & Options

- <code>[QuantumDistance]()[…]</code> returns the distance between two input states of the same dimension, a number for numeric input, a quantity in bits for `"RelativeEntropy"`, and a <code>[Failure]()</code> object for `"Bloch"` beyond a single qubit or for an input that fails the check set by [Tolerance](). In <code>[QuantumDistance]()[$qs_{1}$,$qs_{2}$,*t*]</code> the following distance measures *t* are supported:

|   |   |
|---|---|
| `"Fidelity"` | Distance between two states in terms of fidelity |
| `"Trace"` | Trace distance between two states |
| `"Bures"` | Bures distance between two states |
| `"BuresAngle"` | Bures angle between two states |
| `"HilbertSchmidt"` | Hilbert-Schmidt distance |
| `"Bloch"` | Half the Euclidean distance between two Bloch vectors (single qubit only) |
| `"RelativeEntropy"` | Relative von Neumann entropy between two states |
| `"RelativePurity"` | $1-\operatorname{Tr}[\rho_{1}.\rho_{2}]$ |

- If no measure *t* is given, `"Fidelity"` is used.

- The distance based on fidelity is calculated as $1-\operatorname{Tr}[\sqrt{\rho_{1}^{1/2}.\rho_{2}.\rho_{1}^{1/2}}]$ with $\rho_{1,2}$ the corresponding density matrices and $\operatorname{Tr}[\sqrt{\rho_{1}^{1/2}.\rho_{2}.\rho_{1}^{1/2}}]$ the fidelity. The trace distance is $\frac{1}{2}\operatorname{Tr}[\sqrt{(\rho_{1}-\rho_{2})^{2}}]$. The Bures distance is $\sqrt{2\, (1\, -\, \mathit{fidelity})}$, and Bures angle is <code>[ArcCos]()[*fidelity*]</code>. The Hilbert-Schmidt distance is the [Hilbert-Schmidt norm](https://mathworld.wolfram.com/Hilbert-SchmidtNorm.html) of the difference between density matrices $\sqrt{\operatorname{Tr}[(\rho_{1}-\rho_{2})^{2}]}$. The Bloch distance is half the [EuclideanDistance]() between two Bloch vectors.

- The relative entropy is $\operatorname{Tr}[\rho_{1}.(\log_{2}\rho_{1}-\log_{2}\rho_{2})]$, returned as a quantity in bits. An eigenvalue 0 of $\rho_{1}$ contributes nothing. The relative entropy is infinite when $\rho_{1}$ has weight outside the span of the eigenvectors of $\rho_{2}$ with nonzero eigenvalues.

- The distances are defined for density matrices, which are Hermitian and positive semidefinite with unit trace. A matrix with a positive trace other than 1 is divided by its trace, a state vector with a positive norm other than 1 is divided by its norm, and a `QuantumDistance::notnormalized` message is issued. For an approximate trace, the message is issued only when the trace (for a vector, the squared norm) differs from 1 by more than $10^{-8}$.

- By default, a `QuantumDistance::notphysical` message is issued for an input whose trace is 0, negative or not real, and for a numeric matrix that, once divided by its trace, is not Hermitian or has an eigenvalue below $-10^{-8}$. The distance is then computed without correcting the matrix, and may be meaningless. Matrices of rational numbers, real or complex, are tested exactly for being Hermitian, and other numeric matrices to within $10^{-8}$.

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

- With a numerical [Tolerance](), `"RelativeEntropy"` gives [Indeterminate]() and a `QuantumDistance::support` message when the second matrix was corrected and the relative entropy computed from the corrected matrix is infinite, because a change of the second matrix by less than *e* can make it finite.

- The `"Bloch"` distance is defined for a single qubit, whose Bloch vectors give the trace distance; for any other dimension it returns a <code>[Failure]()</code> object.

## Basic Examples

Find the distance between two pure states in terms of fidelity:

```wl
QuantumDistance[QuantumState["0"], QuantumState["1"]]
```
<!-- => 1 -->

---

Find the distance between two mixed states in terms of fidelity:

```wl
QuantumDistance[QuantumState[{{1/4, 0}, {0, 3/4}}], 
 QuantumState[{{1/2, 0}, {0, 1/2}}]]
```
<!-- => 1 - Sqrt[3/2]/2 - 1/(2 Sqrt[2]) -->

---

Find the distance between a pure state and a mixed state:

```wl
QuantumDistance[QuantumState[{{1/4, 0}, {0, 3/4}}], 
 QuantumState[{1, 0}]]
```
<!-- => 1/2 -->

---

Find the distance between two quantum states using the trace metric:

```wl
QuantumDistance[QuantumState[{{1/4, 1/4}, {1/4, 3/4}}], 
 QuantumState["+"], "Trace"]
```
<!-- => 1/(2 Sqrt[2]) -->

---

Find the distance between a pure state and a mixed state in terms of the Bures angle:

```wl
QuantumDistance[QuantumState[{{1/3, 0}, {0, 2/3}}], 
 QuantumState[{1, 0}], "BuresAngle"]
```
<!-- => ArcCos[1/Sqrt[3]] -->

## Scope

Find the distance between multiqubit states:

```wl
QuantumDistance[QuantumState["GHZ"], 
 QuantumState["W"], "HilbertSchmidt"]
```
<!-- => Sqrt[2] -->

---

Find the distance between qudit states:

```wl
QuantumDistance[QuantumState[{1, 0, 0}, 3], 
 QuantumState[{1/Sqrt[3], 0, Sqrt[2/3]}, 3]]
```
<!-- => 1 - 1/Sqrt[3] -->

---

Find the distance between a symbolic qubit state and the `"+"` state in terms of fidelity:

```wl
FullSimplify[#, {\[Theta], \[Phi]} \[Element] Reals] &[
 QuantumDistance[
  QuantumState[{Cos[\[Theta]/2], E^(I \[Phi]) Sin[\[Theta]/2]}], 
  QuantumState["+"]]]
```
<!-- => 1 - Sqrt[2 + 2 Cos[\[Phi]] Sin[\[Theta]]]/2 -->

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

The solver leaves the density matrix with an eigenvalue a little below 0, so comparing it with the coherent state issues a message:

```wl
QuantumDistance[\[Psi][2], \[Rho]t[2], "Bures"]
```
<!-- => QuantumDistance::notphysical message, then about 0.0004 -->

The error of this solution is about $10^{-6}$, so $10^{-5}$ is a safe bound. With that bound given, the distance is computed from the nearest density matrix, without a message:

```wl
QuantumDistance[\[Psi][2], \[Rho]t[2], "Bures", Tolerance -> 10^-5]
```
<!-- => about 0.0006 -->

With a bound smaller than the correction, a message is issued and the result is a failure, which gives the size of the correction:

```wl
QuantumDistance[\[Psi][2], \[Rho]t[2], "Bures", Tolerance -> 10^-9]
```
<!-- => QuantumDistance::tolstate message, then Failure["NotPhysical", <|..., "Input" -> 2, "Tolerance" -> 1/1000000000, "Correction" -> 2.7*^-7|>] -->

## Applications

Two orthogonal states have trace distance 1, the largest possible:

```wl
QuantumDistance[QuantumState["+"], QuantumState["-"], "Trace"]
```
<!-- => 1 -->

Apply the "AmplitudeDamping" channel to both states:

```wl
{qs1, qs2} = 
  QuantumChannel["AmplitudeDamping"[\[Gamma]]] /@ {QuantumState["+"], 
    QuantumState["-"]};
```

Compute the trace distance as a function of the channel parameter:

```wl
Simplify[QuantumDistance[qs1, qs2, "Trace"], 0 < \[Gamma] < 1]
```
<!-- => Sqrt[1 - \[Gamma]] -->

## Properties and Relations

The relative entropy of a mixed state with respect to a pure state is not finite:

```wl
QuantumDistance[QuantumState["RandomMixed"], 
 QuantumState["0"], "RelativeEntropy"]
```
<!-- => Quantity[\[Infinity], "Bits"] -->

---

Relative entropy is not symmetric: in general, reversing the order of the states changes the value:

```wl
QuantumDistance[##, "RelativeEntropy"] & @@@ 
 Permutations@Table[QuantumState["RandomMixed"], 2]
```
<!-- => a pair of different Quantity[_, "Bits"] values (random mixed states) -->

## Possible Issues

These two Hermitian matrices have unit trace but each has a negative eigenvalue, so neither is a density matrix; a message is issued, and their trace distance exceeds 1, the largest trace distance two density matrices can have:

```wl
QuantumDistance[QuantumState[{{1/4, 1}, {1, 3/4}}], 
 QuantumState[{{1/2, 2}, {2, 1/2}}], "Trace"]
```
<!-- => QuantumDistance::notphysical message, then Sqrt[17]/4 -->

---

The identity matrix has trace 2, so it is divided by its trace and read as the maximally mixed state, and a message is issued:

```wl
QuantumDistance[QuantumState[{{1/4, 0}, {0, 3/4}}], 
 QuantumState[{{1, 0}, {0, 1}}]]
```
<!-- => QuantumDistance::notnormalized message, then 1 - Sqrt[3/2]/2 - 1/(2 Sqrt[2]) -->

---

The `"Bloch"` distance is defined only for a single qubit, so for a qutrit it returns a failure:

```wl
QuantumDistance[QuantumState[{1, 0, 0}, 3], 
 QuantumState[{0, 1, 0}, 3], "Bloch"]
```
<!-- => Failure["NonQubitBloch", <|"MessageTemplate" :> QuantumDistance::bloch, "MessageParameters" -> {3}, "Dimension" -> 3|>] -->
