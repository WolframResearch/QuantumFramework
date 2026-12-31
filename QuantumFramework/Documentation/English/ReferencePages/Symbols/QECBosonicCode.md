---
Template: Symbol
Name: QECBosonicCode
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QECBosonicCode
Keywords: [bosonic code, binomial code, cat code, oscillator, cavity, photon loss, dephasing, Knill-Laflamme condition, coherent state, Fock state, quantum error correction]
SeeAlso: [QECCode]
RelatedTutorials: [LawsOfErrorCorrection]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

## Usage

<code>[QECBosonicCode]()[{*w0*, *w1*}]</code> represents the code that stores one qubit in the states *w0* and *w1* of an oscillator.

<code>[QECBosonicCode]()["Binomial"[*n*, *s*]]</code> gives the binomial code with parameters *n* and *s*, made of states with 0, *s*+1, 2(*s*+1), ... photons.

<code>[QECBosonicCode]()["Cat"[*l*, *α*]]</code> gives the cat code made of *l* coherent states whose amplitudes have the size *α* and equally spaced phases.

<code>[QECBosonicCode]()[*spec*, *a*]</code> writes the results with the symbol *a* for the operator that removes a photon.

## Details & Options

- Load the function with ``Needs["Wolfram`QuantumFramework`QEC`"]``. It needs Wolfram Language 15.

- An oscillator, such as one mode of light in a cavity, has the states $\lvert0\rangle$, $\lvert1\rangle$, $\lvert2\rangle$, ... with a given number of photons. The operator $a$ removes a photon, $a^\dagger$ adds one, and $a^\dagger a$ gives their number.

- The [laws of quantum error correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection) do not depend on qubits. Let $V$ map a qubit to the code and keep all inner products. The errors $E_1$, $E_2$, ... can be corrected exactly if and only if $V^\dagger E_i^\dagger E_jV=\lambda_{ij}I$ for all $i$ and $j$. The function checks this condition with symbols.

- Only codes of one oscillator that store one qubit are possible. Circuits, decoders and failure rates work with a [QECCode](), not with these codes.

- The states *w0* and *w1* can be given in the following forms. They need not be normalized, but must be linearly independent:

|   |   |
|---|---|
| `<\|n1 -> c1, n2 -> c2, ...\|>` | the sum of $c_j\lvert n_j\rangle$, states with $n_j$ photons |
| `{{c1, α1}, {c2, α2}, ...}` | the sum of $c_j\lvert\alpha_j\rangle$, coherent states with the amplitudes $\alpha_j$ |
| [QuantumState]() | a pure state of one mode |

- The errors can be given in the following forms:

|   |   |
|---|---|
| `"Loss"[k]` | $1, a, \ldots, a^k$: up to *k* photons are removed |
| `"Gain"[k]` | $1, a^\dagger, \ldots, (a^\dagger)^k$: up to *k* photons are added |
| `"Dephasing"[k]` | $1, a^\dagger a, \ldots, (a^\dagger a)^k$ |
| `"Displacement"[k]` | all products $(a^\dagger)^i a^j$ with $i+j$ up to *k* |
| `{"Loss"[1], "Gain"[1], ...}` | every error that is in one of these sets, but not their products |
| `{"Loss", "Dephasing", ...}[k]` | all products of up to *k* errors $a$, $a^\dagger a$, ..., in any order |
| `{e1, e2, ...}` | operators written with *a* and its [SuperDagger]() |

- The following properties need no errors:

|   |   |
|---|---|
| `"Codewords"`, `"Basis"`, `"Parameters"` | the two states, whether they are given by photon numbers or coherent states, and the parameters |
| `"MeanPhotonNumber"` | the mean number of photons in each state |
| `"CodewordStates"` | the two states as [QuantumState]() objects; coherent states are cut off at a number of photons, which must be given if the amplitude is a symbol |

- The following properties need errors, as in `code["CorrectableQ", "Loss"[1]]`:

|   |   |
|---|---|
| `"CorrectableQ"` | whether the condition holds exactly |
| `"KnillLaflammeMatrix"` | the matrix of the numbers $\lambda_{ij}$ |
| `"KnillLaflammeBlocks"` | the matrices of $E_i^\dagger E_j$ between the two states |
| `"KnillLaflammeResidual"` | what is left of each block after subtracting $\lambda_{ij}$ times the identity, or times the matrix of overlaps if the two states are not orthogonal |
| `"ErrorSet"` | the errors as operators |

- The following properties take the name of a kind of error, such as `"Loss"`:

|   |   |
|---|---|
| `"CorrectionOrder"` | the largest *k* for which the condition holds exactly for `"Loss"[k]` |
| `"ApproximateCorrectionOrder"` | the largest *k* for which it holds in the limit of large amplitude; the amplitude must be a symbol |

- The option [Assumptions]() says what is known about the symbols in the states, such as `Assumptions -> α > 0`.

## Basic Examples

The smallest binomial code stores a qubit in states with 0, 2 and 4 photons:

```wl
code = QECBosonicCode["Binomial"[1, 1]];
code["Codewords"]
```
<!-- => {<|0 -> 1/Sqrt[2], 4 -> 1/Sqrt[2]|>, <|2 -> 1|>} -->

The two states are $(\lvert0\rangle+\lvert4\rangle)/\sqrt2$ and $\lvert2\rangle$. The errors "no photon removed" and "one photon removed" can be corrected:

```wl
code["CorrectableQ", "Loss"[1]]
```
<!-- => True -->

---

Find such a code. Take $\cos t\,\lvert0\rangle+\sin t\,\lvert4\rangle$ and $\lvert2\rangle$ with an unknown angle $t$, and see what is left of the condition when one photon is removed:

```wl
trial = QECBosonicCode[{<|0 -> Cos[t], 4 -> Sin[t]|>, <|2 -> 1|>}, a, Assumptions -> 0 < t < Pi/2];
rest = trial["KnillLaflammeResidual", "Loss"[1]][{a, a}];
MatrixForm[rest]
```
<!-- => {{-1 + 2 Sin[t]^2, 0}, {0, 1 - 2 Sin[t]^2}} -->

It vanishes for one angle only, which gives the binomial code:

```wl
Solve[rest == ConstantArray[0, {2, 2}] && 0 < t < Pi/2, t]
```
<!-- => {{t -> Pi/4}} -->

At this angle both states have the same mean number of photons, so losing one photon does not tell which state was stored.

---

A cat code made of four coherent states. One photon loss can be corrected in the limit of large amplitude $\alpha$, but in general not exactly:

```wl
cat = QECBosonicCode["Cat"[4, \[Alpha]], Assumptions -> \[Alpha] > 0];
{cat["ApproximateCorrectionOrder", "Loss"], cat["CorrectionOrder", "Loss"]}
```
<!-- => {1, 0} -->

## Scope

### States

States given by numbers of photons, with the factors as symbols:

```wl
QECBosonicCode[{<|0 -> x, 4 -> y|>, <|2 -> 1|>}]["MeanPhotonNumber"]
```

---

States made of coherent states, as lists of factors and amplitudes. This is the cat code with two coherent states:

```wl
two = QECBosonicCode[{{{1, \[Alpha]}, {1, -\[Alpha]}}, {{1, \[Alpha]}, {-1, -\[Alpha]}}}, Assumptions -> \[Alpha] > 0];
two["MeanPhotonNumber"]
```
<!-- => {\[Alpha]^2 Tanh[\[Alpha]^2], \[Alpha]^2 Coth[\[Alpha]^2]} -->

---

The two states as [QuantumState]() objects, and the code made from them:

```wl
states = QECBosonicCode["Binomial"[1, 1]]["CodewordStates"];
QECBosonicCode[states]["Codewords"]
```
<!-- => {<|0 -> 1/Sqrt[2], 4 -> 1/Sqrt[2]|>, <|2 -> 1|>} -->

### Errors

A larger binomial code corrects any one of three errors with the same recovery: a photon is lost, a photon is gained, or dephasing $a^\dagger a$ happens. The matrix $\lambda_{ij}$ for the errors $1$, $a$, $a^\dagger$ and $a^\dagger a$:

```wl
large = QECBosonicCode["Binomial"[2, 2], a];
errors = {"Loss"[1], "Gain"[1], "Dephasing"[1]};
large["KnillLaflammeMatrix", errors] // MatrixForm
```
<!-- => {{1, 0, 0, 9/2}, {0, 9/2, 0, 0}, {0, 0, 11/2, 0}, {9/2, 0, 0, 27}} -->

The errors $1$ and $a^\dagger a$ lead to states that are not orthogonal, because $\lambda_{14}$ is not zero. The condition still holds:

```wl
large["CorrectableQ", errors]
```
<!-- => True -->

---

All products of up to two errors, removing a photon and dephasing, in any order. Products that are sums of the others are left out:

```wl
QECBosonicCode["Binomial"[1, 1], a]["ErrorSet", {"Loss", "Dephasing"}[2]]
```

---

Errors written with the operator $a$ and its adjoint. The small binomial code does not correct $a^\dagger a$:

```wl
QECBosonicCode["Binomial"[1, 1], a]["CorrectableQ", {1, SuperDagger[a] ** a}]
```
<!-- => False -->

## Options

### Assumptions

Without assumptions $\alpha$ can be any complex number. If it is positive, the results become simpler:

```wl
{QECBosonicCode["Cat"[2, \[Alpha]]]["MeanPhotonNumber"], QECBosonicCode["Cat"[2, \[Alpha]], Assumptions -> \[Alpha] > 0]["MeanPhotonNumber"]}
```

## Applications

The two states of the cat code with four coherent states have different mean numbers of photons, so a lost photon says something about the stored qubit. The two numbers change with the amplitude $\alpha$:

```wl
cat = QECBosonicCode["Cat"[4, \[Alpha]], Assumptions -> \[Alpha] > 0];
photons = cat["MeanPhotonNumber"];
Plot[Evaluate[photons], {\[Alpha], 0.1, 3}, PlotLegends -> {"first state", "second state"}, AxesLabel -> {"\[Alpha]", "mean photon number"}]
```

At some amplitudes they are equal. The first one:

```wl
FindRoot[photons[[1]] == photons[[2]], {\[Alpha], 1.5}]
```
<!-- => {\[Alpha] -> 1.5379} -->

Here one photon loss can be corrected exactly, although $\alpha$ is not large. The difference of the two numbers is

```wl
FullSimplify[photons[[1]] - photons[[2]] == -2 \[Alpha]^2 (Cosh[\[Alpha]^2] Sin[\[Alpha]^2] + Cos[\[Alpha]^2] Sinh[\[Alpha]^2])/(Cosh[\[Alpha]^2]^2 - Cos[\[Alpha]^2]^2), \[Alpha] > 0]
```
<!-- => True -->

so these amplitudes are the solutions of $\tan\alpha^2=-\tanh\alpha^2$.

---

How many photon losses do cat codes correct at large amplitude? The numbers for 2, 4, 6 and 8 coherent states:

```wl
Table[QECBosonicCode["Cat"[l, \[Alpha]], Assumptions -> \[Alpha] > 0]["ApproximateCorrectionOrder", "Loss"], {l, {2, 4, 6, 8}}]
```
<!-- => {0, 1, 2, 3} -->

With $l$ coherent states it is $l/2-1$. The first state holds only numbers of photons that are multiples of $l$, and the second state numbers that differ from these by $l/2$. Up to $l/2-1$ lost photons can therefore not turn one kind of number into the other.

## Properties and Relations

Check the condition with matrices on the states with 0 to 4 photons. The columns of $V$ are the two states:

```wl
v = Transpose[Normal[#["StateVector"]] & /@ QECBosonicCode["Binomial"[1, 1]]["CodewordStates"]];
remove = DiagonalMatrix[Sqrt[Range[4]], 1];
Table[MatrixForm[Transpose[e . v] . (f . v)], {e, {IdentityMatrix[5], remove}}, {f, {IdentityMatrix[5], remove}}]
```

Every block is a multiple of the identity, with the numbers of the matrix $\lambda_{ij}$:

```wl
QECBosonicCode["Binomial"[1, 1]]["KnillLaflammeMatrix", "Loss"[1]]
```
<!-- => {{1, 0}, {0, 2}} -->

---

The code `"Binomial"[n, s]` corrects up to $L$ losses, or up to $G$ gains, or up to $D$ dephasing errors, all with the same recovery, if $s=L+G$ and $n$ is the largest of $L$, $G$ and $2D$:

```wl
Table[QECBosonicCode["Binomial"[Max[l, g, 2 d], l + g]]["CorrectableQ", {"Loss"[l], "Gain"[g], "Dephasing"[d]}],
  {l, 0, 2}, {g, 0, 2}, {d, 0, 1}] // Flatten // Union
```
<!-- => {True} -->

---

Real photon loss is not only the operator $a$. If each photon is lost with probability $\gamma$, the operator for $k$ lost photons is

$$A_k=\sqrt{\frac{\gamma^k}{k!}}\,(1-\gamma)^{a^\dagger a/2}\,a^k .$$

The factor $(1-\gamma)^{a^\dagger a/2}$ lowers the weight of states with many photons, even if no photon is lost. For the small binomial code and $k=0$ and $1$:

```wl
v = Transpose[{{1, 0, 0, 0, 1}/Sqrt[2], {0, 0, 1, 0, 0}}];
remove = DiagonalMatrix[Sqrt[Range[4]], 1];
loss[k_, g_] := Sqrt[g^k/k!] DiagonalMatrix[(1 - g)^(Range[0, 4]/2)] . Nest[remove . # &, IdentityMatrix[5], k];
Table[MatrixForm[Expand[Simplify[Transpose[loss[k, g] . v] . (loss[k, g] . v), 0 < g < 1]]], {k, 0, 1}]
```

In each matrix the two diagonal entries agree in the constant and the linear term and differ in the quadratic one. The code therefore corrects photon loss up to an error of order $\gamma^2$, not exactly.

The fidelity $F$ from the [page of laws](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection) says how well a known recovery works. Here it is for all five operators $A_k$:

```wl
fidelity[w_, g_] := With[{svd = SingularValueDecomposition[N[Join[Sequence @@ Table[loss[k, g] . w, {k, 0, 4}], 2]]]},
  With[{root = svd[[3]] . Sqrt[Transpose[svd[[2]]] . svd[[2]]] . ConjugateTranspose[svd[[3]]]},
   Total[Abs[Map[Tr, Partition[root, {2, 2}], {2}]]^2, 2]/4]];
```

Compare $1-F$ for the code with a qubit stored in the states with 0 and 1 photon:

```wl
plain = IdentityMatrix[5][[All, {1, 2}]];
ListLogLogPlot[Table[{g, 1 - fidelity[w, g]}, {w, {v, plain}}, {g, 10.^Range[-3, -0.5, 0.25]}], Joined -> True, PlotMarkers -> Automatic,
 PlotLegends -> {"binomial code", "0 and 1 photon"}, AxesLabel -> {"\[Gamma]", "1 - F"}]
```

Without the code it falls in proportion to $\gamma$, with the code in proportion to $\gamma^2$. The code uses more photons and loses them more often, so it is better only if $\gamma$ is small enough.

## Possible Issues

The two states of a code need not be orthogonal. Two coherent states with opposite amplitudes overlap:

```wl
QECBosonicCode[{{{1, \[Alpha]}}, {{1, -\[Alpha]}}}, Assumptions -> \[Alpha] > 0]["KnillLaflammeBlocks", "Loss"[0]]
```
<!-- => {{{{1, E^(-2 \[Alpha]^2)}, {E^(-2 \[Alpha]^2), 1}}}} -->

The blocks are written in the given states, so for the error $1$ the block is the matrix of overlaps and not the identity. The numbers $\lambda_{ij}$ and the rest are calculated with this matrix in place of the identity.

---

With decimal numbers it can be impossible to tell a small rest from rounding. At the amplitude found in the applications the answer is therefore open:

```wl
Head[QECBosonicCode["Cat"[4, 1.5378622735574703]]["CorrectableQ", "Loss"[1]]]
```
<!-- => QECBosonicCode::inexact, Missing -->

---

The search for the largest order stops at a limit. The message says that the condition holds up to there, and perhaps further:

```wl
QECBosonicCode["Cat"[4, \[Alpha]], Assumptions -> \[Alpha] > 0]["ApproximateCorrectionOrder", "Dephasing"]
```
<!-- => QECBosonicCode::ordcap, 2 -->

---

A cat code needs an even number of coherent states:

```wl
QECBosonicCode["Cat"[3, 1]]
```
<!-- => QECBosonicCode::legs, $Failed -->
