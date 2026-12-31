---
Template: TechNote
Name: LawsOfErrorCorrection
Title: 20. The Laws of Quantum Error Correction
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
CellContext: Notebook
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection
Keywords: [quantum error correction, stabilizer code, Pauli basis, Heisenberg picture, detector, decoder, logical error rate, fault tolerance, Knill-Laflamme condition]
RelatedGuides: [QuantumErrorCorrection, WolframQuantumComputationFramework]
---

Quantum error correction is a sequence of maps: a state is encoded, noise acts on it, checks are measured, and the state is recovered. This tech note gives the laws of these maps. The error correction functions of the QuantumFramework rest on them. Each law is followed by a short example, or by a note that the functions do not calculate it.

One experiment runs through the note. One qubit is encoded in three. Each of the three flips with probability $p$, and each check result is wrong with probability $q$. Both rates stay symbols.

Load the QuantumFramework and its error correction functions:

```wl
Needs["Wolfram`QuantumFramework`"]
Needs["Wolfram`QuantumFramework`QEC`"]
```

## One object

Encoding, gates, noise, measurement and recovery are all physical maps between quantum systems and classical records. We write each one in the Pauli basis, by what it does to observables:

$$\Phi^\dagger(P_b)=\sum_a M_{ba}\,P_a .$$

The $P_a$ are the Hermitian Paulis. A classical bit is a wire on which only $I$ and $Z$ occur, so the parity of a set $a$ of record bits $r$ is the observable $(-1)^{a\cdot r}$. The entries of $M$ may contain symbolic error rates. This is a QuantumFramework channel in the Pauli basis.

[QuantumPhaseSpaceTransform]() gives the matrix $M$ of a channel or a gate that has as many qubits at its output as at its input:

```wl
pauliMatrix[map_] := Simplify[Normal[QuantumPhaseSpaceTransform[map, "Pauli"]["Matrix"]], 0 < p < 1]
```

For a qubit that flips with probability $p$, with rows and columns in the order $I, X, Y, Z$:

```wl
pauliMatrix[QuantumChannel["BitFlip"[p]]] // MatrixForm
```
<!-- => diagonal 1, 1, 1 - 2 p, 1 - 2 p -->

A flip reverses the signs of $Y$ and $Z$. On average it multiplies them by $1-2p$, and it leaves $X$ as it is.

## One rule

Maps in sequence multiply as matrices. Maps side by side multiply as Kronecker products. The elementary maps, read backwards on a Pauli $Q$, are:

| Map | What happens to $Q$ |
|---|---|
| Clifford gate | becomes another Pauli, with a sign |
| Reset to $\lvert 0\rangle$ | $I$ and $Z$ become $I$; $X$ and $Y$ become 0 |
| Measurement of $Z$ with result $r$ | $(-1)^{ar}Q$ becomes $Z^aQ$ if $Q$ commutes with $Z$, otherwise 0 |
| Pauli noise, exclusive errors $v$ with probabilities $p_v$ | multiplied by $1-2\sum p_v$, summed over the $v$ that anticommute with $Q$ |
| Stabilizer encoding $V$ with a Clifford logical frame | $V^\dagger QV$: a logical Pauli with a sign, or 0 |

In the last row, $V$ takes each logical state to its encoded state. A Clifford logical frame means that every logical Pauli is again a Pauli on the physical qubits.

A bit flip followed by a phase flip is a sequence. Its matrix is the product of the two, with the later map on the left:

```wl
Simplify[pauliMatrix[QuantumCircuitOperator[{QuantumChannel["BitFlip"[p]], QuantumChannel["PhaseFlip"[p]]}]] ==
  pauliMatrix[QuantumChannel["PhaseFlip"[p]]] . pauliMatrix[QuantumChannel["BitFlip"[p]]]]
```
<!-- => True -->

Two gates side by side give a Kronecker product:

```wl
pauliMatrix[QuantumTensorProduct[QuantumOperator["H"], QuantumOperator["S"]]] ==
 KroneckerProduct[pauliMatrix[QuantumOperator["H"]], pauliMatrix[QuantumOperator["S"]]]
```
<!-- => True -->

The first row of the table is how a check is measured. Read backwards through a CNOT gate, $Z$ on the target becomes $ZZ$ on both qubits:

```wl
cnot = QuantumOperator["CNOT"];
cnot["Dagger"] @ QuantumOperator["IZ"] @ cnot == QuantumOperator["ZZ"]
```
<!-- => True -->

Start an extra qubit in $\lvert 0\rangle$ and apply two CNOT gates onto it, one from each of two data qubits. One measurement of $Z$ on the extra qubit then finds $ZZ$ of the data qubits.

## The central formula

Take a fixed circuit of Clifford gates, resets and Pauli measurements, with Pauli faults sampled without feedback from measurement results: a fault may change a result, but no result changes the probability of a fault. The faults may be correlated with each other. No step above turns one Pauli into a sum, so each Pauli follows a single path backwards. For record parity $a$ and output Pauli $Q$, let $K(a,Q)$ be the observable on the input that they come from. Then, when faults at different locations are independent,

$$K(a,Q)=\hat\nu(a,Q)\;K_0(a,Q),\qquad \hat\nu(a,Q)=\prod_{\text{locations}}\Big(1-2\sum_{v\ \text{flips the path}}p_v\Big).$$

- $K_0$ is the noiseless result: 0, or a Pauli with a sign. It says whether the circuit does what it should, signs included.
- $\hat\nu$ is the effect of independent faults. It is the Fourier transform, over bits, of their probability law. For correlated Pauli faults the transform remains and the product is lost.

Both factors are needed. The noise factor alone cannot certify that the gates and signs are right.

A fault flips the path if it anticommutes with the Pauli that stands on the path at its place. It then reverses the sign.

To see the formula at work, describe the experiment. First the code, given by its checks. A check that is reversed by an error is said to fire, and the list of all check results is the syndrome:

```wl
code = QECCode["BitFlipCode"];
code["Generators"]
```
<!-- => {"ZZI", "IZZ"} -->

Then the circuit that measures the checks once, with its noise:

```wl
circuit = QECCircuit[code, {"BitFlip"[p], "MeasurementError" -> q}, 1];
circuit["Diagram"]
```

Qubits 1 to 3 hold the state. Qubits 4 and 5 each collect the result of one check. A second measurement of the checks, without errors, ends the experiment. It is not drawn.

Then the table of the faults, made by reading the circuit backwards:

```wl
model = QECDetectorModel[code, {"BitFlip"[p], "MeasurementError" -> q}, 1];
```

It gives the probability that the first check fires in the noisy round. One minus twice this probability is the average sign of the result:

```wl
1 - 2 First[model["DetectorRates"]]
```
<!-- => (1 - 2 p)^2 (1 - 2 q) -->

This is $\hat\nu$ for the first check. Three faults flip it: a flip of qubit 1, a flip of qubit 2, and a wrong result. Each gives one factor.

## Four objects for one experiment

Every calculation uses at most four objects. Each describes another part of the same experiment:

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| [QECCode]() | the encoding, with its checks and logical operators |
| [QECCircuit]() | the gates, measurements and noise |
| [QECDetectorModel]() | what each fault flips, and how probable it is |
| [QECDecoder]() | the decision: which correction follows which results |

The first three say what happens. The fourth is a choice, and which one is best depends on the aim. Errors with the same results can still differ by a logical operator. This is their logical effect, and the correction has to undo it. If you name no decision, the most probable logical effect is undone, given all results.

If only the data qubits suffer noise and the checks are perfect, one round is enough, and its circuit has noise on the data qubits only. It goes through the same four objects. [QECLogicalErrorRate]() of the code and the noise is a short form that makes the circuit for you.

## Example: the three-qubit bit-flip code

Each qubit independently flips with probability $p$, and we write $u=1-2p$. The stabilizer $ZZI$ acquires the factor $u^2$, and so do $IZZ$ and $ZIZ$. The probability that no syndrome fires is therefore $(1+3u^2)/4=1-3p+3p^2$.

Majority vote is the combination $\tfrac12(z_1+z_2+z_3-z_1z_2z_3)$ of the signs $z_i=\pm1$ found by measuring $Z$ on the three qubits. On an encoded state each $Z_i$, and also $Z_1Z_2Z_3$, acts as the logical $Z_L$. The noise multiplies $Z_i$ by $u$ and $Z_1Z_2Z_3$ by $u^3$, so for any encoded input
$$\langle Z_L\rangle_{\rm out}=\tfrac12(3u-u^3)\,\langle Z_L\rangle_{\rm in}.$$
Under ideal recovery, zero or one physical flip leaves no residual error, while two or three flips produce the logical operator $X_L=X_1X_2X_3$. A logical flip with probability $p_L$ multiplies $\langle Z_L\rangle$ by $1-2p_L$. The logical error probability is therefore the same for every input:
$$p_L=\tfrac12\Big(1-\tfrac12(3u-u^3)\Big)=3p^2-2p^3 .$$

[QECLogicalErrorRate]() gives the same probability:

```wl
QECLogicalErrorRate[code, "BitFlip"[p]]
```
<!-- => 3 p^2 - 2 p^3 for p <= 1/2, else 1 - 3 p^2 + 2 p^3 -->

The correction itself uses only the two checks, so it also keeps superpositions. The majority vote is the best decision up to $p=1/2$. There, three flips are as probable as none. For larger $p$ the opposite decision is better, and the second line holds. The reference page of [QECLogicalErrorRate]() finds the first line again with density matrices.

## What stands on it

**Code.** For a stabilizer code, the elements of the physical Pauli group that $V$ compresses to $+I$ form the signed stabilizer group $S$. Those with nonzero compression form the normalizer $N(S)$, and $N(S)/S$ acts as the logical Pauli group. The syndrome of a Pauli error lists the generators it anticommutes with. For any code, stabilizer or bosonic, errors $E_a$ are correctable exactly when $V^\dagger E_a^\dagger E_bV=\lambda_{ab}I$.

The encoding $V$ of the bit-flip code, applied to four Paulis as $V^\dagger QV$:

```wl
v = code["Encoder"];
Table[q -> MatrixForm[Normal[(v["Dagger"] @ QuantumOperator[q] @ v)["Matrix"]]], {q, {"ZZI", "ZII", "XXX", "XII"}}]
```
<!-- => the identity, logical Z, logical X, and 0 -->

$ZZI$ becomes the identity, so it is in $S$. $ZII$ and $XXX$ become the logical $Z$ and $X$. $XII$ becomes 0, because it leads out of the code space. A check then reports it.

The numbers $\lambda_{ab}$ for no error and the three single flips:

```wl
code["KnillLaflammeMatrix", {"III", "XII", "IXI", "IIX"}] // MatrixForm
```
<!-- => identity matrix -->

The matrix is diagonal, so these four errors can be told apart and corrected. A phase flip cannot, because $ZII$ is a logical operator:

```wl
code["CorrectableQ", {"III", "ZII"}]
```
<!-- => False -->

The same condition for a code in an oscillator. The errors are the identity and the operator $a$, which removes one photon:

```wl
QECBosonicCode["Binomial"[1, 1]]["KnillLaflammeMatrix", "Loss"[1]] // MatrixForm
```
<!-- => {{1, 0}, {0, 2}} -->

It holds. The last entry is the mean number of photons, which is the same in both codewords.

**Gauge qubits.** A code space may hold extra qubits that carry no information. The Paulis that act only on them, together with $S$, generate the gauge group $\mathcal G$, and $S$ is, up to phases, the part of $\mathcal G$ that commutes with all of $\mathcal G$. An error in $\mathcal G$ is harmless, because it changes only those qubits. Errors are then correctable exactly when each $V^\dagger E_a^\dagger E_bV$ acts on the gauge qubits alone, and the distance is the smallest weight of a Pauli that is in $N(S)$ but not in $\mathcal G$. Without gauge qubits $\mathcal G=S$, up to phases, and the usual conditions return. Measuring operators of $\mathcal G$ that do not commute changes the state of the gauge qubits, but not $S$. In some circuits the measurements also change $S$, and the code is then the one at that moment.

*The functions do not calculate this law.* A [QECCode]() is given by checks that commute, and every qubit left over counts as a logical qubit.

**Approximate correction.** The condition $V^\dagger E_a^\dagger E_bV=\lambda_{ab}I$ says only whether correction can be perfect. To say how good it can be, take all the Kraus operators $E_a$ of the noise and put the same products in the blocks of one matrix $M$. For a code space of dimension $d$, a known recovery reaches the entanglement fidelity
$$F=\frac1{d^2}\sum_{ab}\big\lvert\mathrm{Tr}\,(\sqrt M)_{ab}\big\rvert^2 .$$
No recovery can bring the infidelity below $\tfrac12(1-F)$. Correction is perfect exactly when $F=1$. Photon loss often needs this measure, because useful codes, such as those built from coherent states, meet the exact condition only approximately.

*The functions do not calculate $F$.* For a code in an oscillator, `"KnillLaflammeResidual"` shows by how much the exact condition is missed.

**Detectors.** The record parities with $K_0=\pm1$ are certain when there is no noise. The process and its allowed inputs fix them. The experiment must state the rest: what the decoder sees, which runs are kept, and which logical quantity is scored.

In the running experiment each check is compared with its value one round earlier, and the first result with the value in the encoded state. Such a comparison is a detector: 0 if the two agree, 1 if they differ. There are four: checks 1 and 2 in the noisy round, then checks 1 and 2 in the perfect one. The table shows which detectors and which logical operators each fault flips:

```wl
TableForm[Transpose[{model["DetectorMatrix"], model["ObservableMatrix"], model["Probabilities"]}],
 TableDepth -> 2, TableHeadings -> {{"flip of qubit 1", "flip of qubit 2", "flip of qubit 3", "wrong result, check 1", "wrong result, check 2"},
   {"detectors", "logical X, Z", "probability"}}]
```

A flip changes a check for good, so each check that sees it differs only once. A wrong result differs twice, from the value before and from the value after. The logical $Z$ is $Z$ on qubit 3 here, so only a flip of that qubit changes it. The scored quantity is the logical $X$ and $Z$ together, and all runs are kept.

**Law of the detectors.** If faults $f$ flip $m$ chosen parities by $v=Tf$ over bits, then
$$\mu(v)=2^{-m}\sum_k(-1)^{k\cdot v}\,\hat\nu(T^{\mathsf T}k).$$
With perfect syndrome measurement this is the same formula with faults on the data only.

In the code, `sets` lists all strings of $m$ bits and serves for both $k$ and $v$. Each row of `flips` belongs to one independent fault, so this matrix is $T^{\mathsf T}$:

```wl
law[flips_] := With[{sets = Tuples[{0, 1}, Last[Dimensions[flips]]]},
  With[{signs = Times @@ (1 - 2 model["Probabilities"] Mod[flips . Transpose[sets], 2])},
   AssociationThread[sets, Factor[(-1)^(sets . Transpose[sets]) . signs/Length[sets]]]]]
```

The probability that no detector fires:

```wl
law[model["DetectorMatrix"]][{0, 0, 0, 0}]
```
<!-- => (1 - 3 p + 3 p^2) (-1 + q)^2 -->

Both results must be right, and either no qubit flips or all three do. For perfect checks, $q=0$, this is the $1-3p+3p^2$ found above.

**Decoding.** Any function of finitely many record bits is a finite sum of parities, as the majority vote shows. So lookup tables, votes and syndrome-dependent corrections give sums of terms of the central formula.

The correction for each result of the two checks, for perfect checks:

```wl
decoder = QECDecoder[code, "BitFlip"[p]];
TableForm[{#, decoder[#]} & /@ Tuples[{0, 1}, 2], TableDepth -> 2, TableHeadings -> {None, {"checks", "correction"}}]
```

For $p<1/2$ this is the majority vote. For larger $p$ the correction is its opposite.

The failure rate now follows from the law of the detectors. Take the logical operators as further parities. The same formula then gives the probability $w(v,\ell)$ of the results $v$ together with the logical effect $\ell$. A decision undoes one effect $d(v)$ for each $v$ and fails for all others. The failure rate is smallest if $d(v)$ is the most probable effect:

$$p_L=\sum_v\sum_{\ell\ne d(v)}w(v,\ell)\;\ge\;1-\sum_v\max_\ell w(v,\ell).$$

For the running experiment, with wrong check results:

```wl
joint = law[Join[model["DetectorMatrix"], model["ObservableMatrix"], 2]];
largest = GroupBy[Normal[joint], Take[First[#], 4] &, Max[Last /@ #] &];
rate = Simplify[1 - Total[largest], 0 < p < 1/2 && 0 < q < 1/2]
```
<!-- => (3 - 2 p) p^2 -->

This is the $3p^2-2p^3$ of the majority vote. Wrong results do no harm here, because the last round is perfect and all flips come before it. [QECLogicalErrorRate]() does the same calculation:

```wl
Simplify[rate == QECLogicalErrorRate[code, {"BitFlip"[p], "MeasurementError" -> q}, "Rounds" -> 1], 0 < p < 1/2 && 0 < q < 1/2]
```
<!-- => True -->

**Correctness for given faults.** Fix the faults $f$. Let $H_f$ be the leading error correction, $R_f$ the gate and the trailing error correction, $D$ ideal decoding and $G$ the intended logical operation. The operation is correct for $f$ when
$$D_{\rm out}\,R_f\,H_f=G\,D_{\rm in}\,H_f$$
as maps on all allowed inputs, including inputs entangled with another system. When runs are discarded, the two sides may differ by an acceptance factor, which must be the same for every logical input and outcome. For a Clifford gate with known ideal action and definite Pauli errors at both boundaries, decode the error on each input block just after the leading correction, propagate those errors through the logical gate, and compare with the decoded output error. Each gadget must also be right, signs included, when there are no faults. A set of locations is malignant if some faults on it, in a run that can be kept, break the equality. A malignant set can cause a logical failure. It contradicts fault tolerance only if it has at most $t$ locations, where $t$ is the number of errors the code corrects.

A CNOT gate on two blocks of the seven-qubit Steane code, applied qubit by qubit. The circuit with an error correction of each block before and after the gate is called an extended rectangle:

```wl
gate = QECCircuit[QECCode["SteaneCode"], "ExtendedRectangle"["CNOT"]];
gate["MalignantPairs"]
```
<!-- => 79043 -->

This is the number of malignant sets with two locations. Each of them has some faults that cause a failure. The Steane code corrects one error, so they do not contradict fault tolerance.

What the gate does without faults is asked separately. The images of the logical operators, with their signs, are those of a CNOT:

```wl
Normal[QECCode["SteaneCode"]["LogicalAction", "CNOT"]]
```
<!-- => {{"X", 1} -> "XX", {"X", 2} -> "IX", {"Z", 1} -> "ZI", {"Z", 2} -> "ZZ"} -->

**Fault tolerance.** The operation with its leading and trailing error correction is fault tolerant when it is correct for every set of at most $t$ faults, so that no set of $t$ or fewer locations is malignant. This follows from conditions on the separate gadgets. For a gate with $r$ incoming errors in total over its blocks and $s$ faults, whenever $r+s\le t$, decoding the output must give the ideal gate on the decoded input, and each output block must have at most $r+s$ errors. Error correction with $s\le t$ faults must leave at most $s$ errors, whatever came in, and must preserve the logical state when $r+s\le t$. For example, the transversal CNOT meets both gate conditions, although one error on each of its two input blocks can cause a logical failure when $t=1$.

The same circuit has no malignant location:

```wl
gate["MalignantSingles"]
```
<!-- => 0 -->

No single fault makes it fail. If faults at different places are independent, each with probability $p$, its failure probability has no term linear in $p$.

## What kind of answer each quantity is

For a finite circuit with independent faults and fixed rules for deciding and discarding:

| Quantity | In the fault probabilities |
|---|---|
| Joint law, acceptance, probability that a run is kept and fails | polynomial |
| Failure rate among kept runs | ratio of polynomials |
| Failure of the best decoder at each rate among a finite family of fixed decoders | piecewise ratio of polynomials |
| Crossing of two different failure curves | root of a polynomial equation |

Below this error rate the five-qubit code fails less often than one unprotected qubit, when $X$, $Y$ and $Z$ errors are equally probable:

```wl
QECCode["5QubitCode"]["Pseudothreshold", "Depolarizing"[p]]
```
<!-- => (3 - Sqrt[6])/4 -->

It is exact, a root of the polynomial equation between the two failure rates.

## What needs more than this

- **Distance:** which physical qubit each Pauli factor acts on.
- **Malignant sets and resource counts:** the circuit step by step, not only its product.
- **Matching:** a graph and weights.
- **Thresholds:** a pseudothreshold needs a reference curve. An asymptotic threshold needs a family of codes and a limit, or a theorem.
- **T gates:** the object and the rule hold, but one Pauli can become a sum of several, so the central formula becomes a sum over paths.
- **Bosonic codes:** the same composition of maps, on a different space.

Read backwards through a $T$ gate, $X$ becomes a sum of two Paulis:

```wl
tGate = QuantumOperator["T"];
Normal[Simplify[ComplexExpand[#]] & /@ (tGate["Dagger"] @ QuantumOperator["X"] @ tGate)["PauliDecompose"]]
```
<!-- => {"X" -> 1/Sqrt[2], "Y" -> -(1/Sqrt[2])} -->

## Limits of the functions

- The noise consists of Pauli errors. Errors at different places are independent, and no measurement result changes their probability. Other noise is refused.
- In an experiment with noisy checks the encoded state is prepared without error, and the last round of checks is perfect.
- An exact rate is a sum over all sets of results. If the sum is too large, it is refused. With numbers for the error rates you can then ask for an estimate from random runs.

The guide [Quantum Error Correction](paclet:Wolfram/QuantumFramework/guide/QuantumErrorCorrection) lists all functions in the order of these laws.
