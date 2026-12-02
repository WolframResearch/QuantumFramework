---
Template: TechNote
Name: QuantumInterferometer
Title: 18. Optical Networks with QuantumInterferometer
Context: Wolfram`QuantumFramework`
CellContext: Global`
ContextPath: [Wolfram`QuantumFramework`SecondQuantization`]
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/tutorial/QuantumInterferometer
Keywords: [linear optics, interferometer, beam splitter, phase shifter, squeezer, photon loss, permanent, hafnian, boson sampling, Gaussian boson sampling, threshold detector, Hong-Ou-Mandel, Clements decomposition, Reck decomposition, coherent state]
RelatedGuides: [WolframQuantumComputationFramework]
RelatedTutorials: [SecondQuantization, BosonicAlgebra]
---

This tech note introduces [QuantumInterferometer](), a description of an optical network of beam splitters, phase shifters, squeezers and losses acting on a fixed number of modes. A network is built once, from a unitary or from a list of elements, and then answers queries: transition amplitudes and probabilities between photon-number patterns, coherent-state outputs, complete output distributions, simulated detector samples and the equivalent Fock-space circuit. Passive networks go through permanents, networks with squeezers through hafnians and their recurrences, and losses through the purified network, so no Fock-space truncation is needed. Exact and symbolic parameters stay exact wherever the method allows.

[QuantumInterferometer]() is part of the second-quantization subpackage. Install the QuantumFramework paclet if it is not already available:

```wl
#| eval: false
PacletInstall["https://www.wolfr.am/DevWQCF", ForceVersionInstall -> True]
```

<!-- #| tags: core -->
## QuantumInterferometer functions

### Building a network

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| [QuantumInterferometer]()[*u*] | Mesh of beam splitters and phase shifters realizing the *m*×*m* unitary *u* |
| [QuantumInterferometer]()[*u*, [Method]() -> *method*] | Mesh of type "Clements" (default), "Reck" or "CosineSine" |
| [QuantumInterferometer]()[{*element*₁, *element*₂, …}, *m*] | *m*-mode network from a list of elements, applied in order |
| [QuantumInterferometer]()["Random"[*m*]] | Haar-random *m*-mode passive network |
| [QuantumInterferometer]()["Fourier"[*m*]] | *m*-mode discrete Fourier network |
| *qi*₂[*qi*₁] | Network *qi*₁ followed by *qi*₂ |
| *qi*[*v*₁, *v*₂, …] | Network with its declared parameters set to the values *v*ᵢ |

### Querying photons

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| *qi*[*s*] | Output amplitudes for the input photon numbers *s* |
| *qi*["Coherent"[{α₁, α₂, …}]] | Output coherent amplitudes for coherent input light |
| *qi*[*state*] | [QuantumState]() *state* propagated through the network |
| *qi*["Amplitude", *s* -> *t*] | Transition amplitude ⟨*t*\|*U*\|*s*⟩ |
| *qi*["Probability", *s* -> *t*] | Probability of the output pattern *t* for the input *s* |
| *qi*["Probabilities", *s*] | All output probabilities for the input *s* |
| *qi*["Samples", *s*, *k*] | *k* simulated detection patterns |
| *qi*["SampleCounts", *s*, *k*] | Counts of each pattern among *k* simulated detections |

### Structure and conversion

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| "Unitary", "TransferMatrix" | Single-photon transfer matrix *W*, with *W*ⱼₖ = ⟨1ⱼ\|*U*\|1ₖ⟩ |
| "Elements", "Modes", "Parameters" | The element list, the number of modes and the declared parameters |
| "Diagram", "ElementTable", "MatrixPlot" | Drawing, table of elements and plot of the transfer matrix |
| "Depth", "BeamSplitterCount", "PhaseShifterCount", "SqueezerCount", "LossCount" | Layer count and element counts |
| "Dagger" | Inverse network, the elements reversed and inverted |
| "BlochMessiah", "GBSForm" | Equivalent networks with the squeezers between passive meshes, or all squeezers first |
| {"CircuitOperator", *d*}, {"Channel", *d*} | [QuantumCircuitOperator]() or [QuantumChannel]() on *d* Fock levels per mode |

<!-- #| tags: details -->
## Details and options

### Elements

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| "BS"[θ, φ] -> {*p*, *q*} | Beam splitter on modes *p* and *q* with transmission amplitude cos θ and reflection phase φ; "BS"[θ] has φ = 0 |
| "PS"[α] -> *p* | Phase shifter, a factor $e^{i\alpha}$ per photon in mode *p* |
| "S"[ξ] -> *p* | Single-mode squeezer $S(\xi) = e^{(\xi^* a^2 - \xi a^{\dagger 2})/2}$ on mode *p* |
| "Loss"[η] -> *p* | Pure loss with transmissivity 0 ≤ η ≤ 1 on mode *p* |

An element without a target acts on modes 1 and 2 (a beam splitter) or on mode 1 (the others), and the number of modes is inferred from the elements when it is not given. A network with a squeezer is active: it has no single-photon unitary, and its amplitudes come from its Bogoliubov transformation.

### Inputs and outputs

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| {*n*₁, *n*₂, …} | Photon numbers, integers or symbols |
| [Ket]()[{*n*₁, …}], [QuditName]()[{*n*₁, …}] | Photon numbers in either wrapper |
| "Coherent"[{α₁, α₂, …}] | Coherent light with amplitude αᵢ in mode *i* |
| {*n*₁, "Coherent"[α₂], …} | Fock and coherent inputs mixed mode by mode |

Output patterns are labeled by [QuditName]() objects, so tables of amplitudes and probabilities are associations keyed by the output photon numbers.

### Options

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| [Method]() -> *method* | Mesh used to decompose a unitary: "Clements", "Reck" or "CosineSine" |
| "Parameters" -> {*x*₁, …} | Symbols that *qi*[*v*₁, …] or *qi*[<\|*x*₁ -> *v*₁, …\|>] replaces by values |
| "DropIdentities" -> *bool* | Whether elements that act as the identity, such as "BS"[0], are removed (default True) |
| [Tolerance]() -> *tol* | Tolerance of the unitarity check and of identity detection for inexact numbers (default 10⁻¹⁰) |
| "Cutoff" -> *n* | Largest total output photon number kept in "Probabilities" and *qi*[*s*]; Automatic adds photons until 1 - 10⁻⁴ of the probability is kept, up to 16 photons |
| "Detector" -> *type* | "PhotonNumber" (default) counts photons, "Threshold" only registers a click |
| [Assumptions]() -> *assum* | Assumptions used to simplify symbolic results |

### Diagram options

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| "ShowParameters" -> True | Print each element's parameters on the diagram |
| "ModeLabels" -> False | Hide the mode numbers |
| [Graphics]() options | [ImageSize](), [Background]() and the other [Graphics]() options |

### How each case is computed

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| Passive network, Fock input | Permanents of submatrices of *W*, with repeated-row formulas for bunched photons |
| Coherent input | Closed form: the output is coherent with amplitudes *W* α |
| Squeezers | Hafnians of the Gaussian kernel for single amplitudes, a recurrence for complete tables |
| Loss | Binomial laws for independent losses; otherwise the network purified with one vacuum mode per loss and traced |
| Threshold detection | Vacuum probabilities of every set of detectors, combined by inclusion-exclusion |
| Sampling | Clifford-Clifford for Fock inputs, Poisson counts for coherent light, a heterodyne chain rule for squeezed vacuum |

<!-- #| tags: basic1 -->
## Building networks

### From a unitary

A Haar-random four-mode unitary, kept for the examples below:

```wl
SeedRandom[6];
u = RandomVariate[CircularUnitaryMatrixDistribution[4]];
```

Its Clements mesh:

```wl
mesh = QuantumInterferometer[u]
```

The mesh drawn with its layers:

```wl
mesh["Diagram"]
```

Moduli and phases of its transfer matrix:

```wl
mesh["MatrixPlot"]
```

The mesh reproduces the target unitary:

```wl
Max[Abs[mesh["Unitary"] - u]]
```

Beam-splitter count and depth of the three mesh types:

```wl
AssociationMap[{#["BeamSplitterCount"], #["Depth"]} &[QuantumInterferometer[u, Method -> #]] &, {"Clements", "Reck", "CosineSine"}] // Normal
```

An exact unitary decomposes into exact angles; the three-mode Fourier network, or tritter:

```wl
tritter = QuantumInterferometer[FourierMatrix[3]];
tritter["Diagram", "ShowParameters" -> True]
```

### From elements

A Mach-Zehnder interferometer with a symbolic internal phase:

```wl
mz = QuantumInterferometer[{"BS"[\[Pi]/4], "PS"[\[Phi]], "BS"[\[Pi]/4]}];
mz["Diagram", "ShowParameters" -> True]
```

Its transfer matrix:

```wl
FullSimplify[mz["Unitary"], \[Phi] \[Element] Reals]
```

The probability that a photon entering mode 1 leaves in mode 1 oscillates with the phase:

```wl
Plot[Evaluate[FullSimplify[mz["Probability", {1, 0} -> {1, 0}], \[Phi] \[Element] Reals]], {\[Phi], 0, 2 \[Pi]}, AxesLabel -> {"\[Phi]", "P"}]
```

Mode numbers can be hidden, and [Graphics]() options pass through:

```wl
mesh["Diagram", "ModeLabels" -> False, ImageSize -> 160]
```

### Parameters

Symbols declared with "Parameters" can be set later, in the declared order:

```wl
mzp = QuantumInterferometer[{"BS"[\[Theta]], "PS"[\[Phi]], "BS"[\[Theta]]}, "Parameters" -> {\[Theta], \[Phi]}];
mzp["Parameters"]
```

Both parameters set by position:

```wl
mzp[\[Pi]/4, \[Pi]/2]["Unitary"]
```

An association sets some of them and keeps the rest symbolic:

```wl
mzp[<|\[Theta] -> \[Pi]/4|>]["Parameters"]
```

Elements that become the identity are dropped; at θ = 0 only the phase shifter remains:

```wl
mzp[<|\[Theta] -> 0|>]["Diagram", "ShowParameters" -> True]
```

### Composing and inverting

The inverse network reverses the elements and inverts each one:

```wl
mz["Dagger"]["Diagram", "ShowParameters" -> True]
```

A network followed by its inverse is the identity:

```wl
FullSimplify[mz["Dagger"][mz]["Unitary"], \[Phi] \[Element] Reals]
```

## Fock-state interference

### Hong-Ou-Mandel interference

A balanced beam splitter:

```wl
bs = QuantumInterferometer[{"BS"[\[Pi]/4]}];
```

Output amplitudes for one photon in each input; the coincidence {1, 1} is missing:

```wl
bs[{1, 1}]
```

The same as probabilities:

```wl
bs["Probabilities", {1, 1}]
```

For a beam splitter of angle θ, the coincidence probability is cos²(2θ), whatever the reflection phase:

```wl
coincidence = FullSimplify[QuantumInterferometer[{"BS"[\[Theta], \[Phi]]}]["Probability", {1, 1} -> {1, 1}], {\[Theta], \[Phi]} \[Element] Reals]
```

The Hong-Ou-Mandel dip at the balanced setting θ = π/4:

```wl
Plot[coincidence, {\[Theta], 0, \[Pi]/2}, AxesLabel -> {"\[Theta]", "P(1,1)"}]
```

### Symbolic photon numbers

For a passive network the photon numbers can stay symbolic. The probability that *n* photons in one input of the balanced beam splitter leave *k* in the first output is a Wigner rotation matrix element:

```wl
binomialLaw = bs["Probability", {n, 0} -> {k, n - k}, Assumptions -> 0 <= k <= n]
```

For four photons it is the binomial distribution $\binom{4}{k}/2^4$:

```wl
Table[binomialLaw /. {n -> 4, k -> j}, {j, 0, 4}] == Binomial[4, Range[0, 4]]/2^4
```

### Multiport suppression laws

With one photon per input of the tritter, every output with two photons in one mode and one in another is suppressed:

```wl
tritterProbabilities = tritter["Probabilities", {1, 1, 1}]
```

The same distribution as a bar chart:

```wl
BarChart[Values[tritterProbabilities], ChartLabels -> (StringJoin[ToString /@ #["Name"]] &) /@ Keys[tritterProbabilities]]
```

### Larger networks

Photons in the random mesh; the most likely output patterns for four photons in its four modes:

```wl
Normal @ TakeLargest[mesh["Probabilities", {1, 1, 1, 1}], 4]
```

## Coherent light

A coherent input stays coherent; the output amplitudes are *W* α:

```wl
bs["Coherent"[{1, 0}]]
```

Equal amplitudes in both inputs leave the second output dark:

```wl
bs["Coherent"[{1, 1}]]
```

Photon-number probabilities of coherent light are Poissonian; the listing stops at the cutoff:

```wl
bs["Probabilities", "Coherent"[{1, 0}], "Cutoff" -> 3]
```

A photon in one input and coherent light in the other; the amplitude of one photon in each output:

```wl
FullSimplify[QuantumInterferometer[{"BS"[\[Theta]]}]["Amplitude", {1, "Coherent"[\[Beta]]} -> {1, 1}], \[Theta] \[Element] Reals]
```

## Squeezed light

### Two-mode squeezed vacuum

Opposite squeezers followed by a balanced beam splitter prepare a two-mode squeezed vacuum, here with the squeezing *r* declared as a parameter:

```wl
tmsv = QuantumInterferometer[{"S"[r] -> 1, "S"[-r] -> 2, "BS"[\[Pi]/4] -> {1, 2}}, "Parameters" -> {r}];
tmsv["Diagram", "ShowParameters" -> True]
```

The pair-number distribution is geometric, tanh²ⁿ(*r*)/cosh²(*r*):

```wl
FullSimplify[Table[tmsv["Probability", {0, 0} -> {j, j}], {j, 0, 2}], r > 0]
```

The pair distribution at *r* = 0.5:

```wl
BarChart[Table[tmsv[0.5]["Probability", {0, 0} -> {j, j}], {j, 0, 6}], ChartLabels -> Range[0, 6], AxesLabel -> {"pairs", "P"}]
```

Unequal photon numbers never occur:

```wl
FullSimplify[tmsv["Probability", {0, 0} -> {2, 0}], r > 0]
```

### Gaussian boson sampling

Four squeezed vacua into the random mesh:

```wl
gbs = mesh[QuantumInterferometer[Thread["S"[0.6] -> Range[4]], 4]];
gbs["Diagram"]
```

A single amplitude is a hafnian of the Gaussian kernel:

```wl
gbs["Amplitude", {0, 0, 0, 0} -> {1, 1, 1, 1}]
```

The complete distribution up to six photons comes from one recurrence:

```wl
Length[gbsProbabilities = gbs["Probabilities", {0, 0, 0, 0}, "Cutoff" -> 6]]
```

The probability it holds:

```wl
Total[gbsProbabilities]
```

### Gaussian decompositions

A network with mode mixing before and after the squeezers:

```wl
gaussian = QuantumInterferometer[{"BS"[0.3], "S"[0.5], "S"[0.2 I] -> 2, "BS"[0.7, 0.4]}];
```

Its elements as a table:

```wl
gaussian["ElementTable"]
```

Its Bloch-Messiah form, passive optics around single-mode squeezers:

```wl
gaussian["BlochMessiah"]["Diagram", "ShowParameters" -> True]
```

Both give the same probabilities:

```wl
Max[Abs[Table[gaussian["Probability", {1, 0} -> t] - gaussian["BlochMessiah"]["Probability", {1, 0} -> t], {t, Tuples[Range[0, 3], 2]}]]]
```

For vacuum input, the squeezers can all be moved to the front:

```wl
gaussian["GBSForm"]["Diagram", "ShowParameters" -> True]
```

## Loss

### Independent losses

A pure-loss channel with symbolic transmissivity:

```wl
attenuator = QuantumInterferometer[{"Loss"[\[Eta]]}];
```

Three photons survive binomially:

```wl
survivors = Refine[attenuator["Probabilities", {3}], 0 <= \[Eta] <= 1]
```

The four outcomes as the transmissivity grows:

```wl
Plot[Evaluate[Values[survivors]], {\[Eta], 0, 1}, PlotLegends -> {"0 photons", "1 photon", "2 photons", "3 photons"}, AxesLabel -> {"\[Eta]", "P"}]
```

Losses after mode mixing keep the Hong-Ou-Mandel zero; only the total photon number decays:

```wl
Refine[QuantumInterferometer[{"BS"[\[Pi]/4], "Loss"[\[Eta]] -> 1, "Loss"[\[Eta]] -> 2}]["Probabilities", {1, 1}], 0 <= \[Eta] <= 1]
```

### Loss with squeezers

Loss on squeezed light mixes the Gaussian state. A single squeezer followed by 50% loss, exactly:

```wl
FullSimplify[QuantumInterferometer[{"S"[1/2], "Loss"[1/2]}]["Probability", {0} -> {0}]]
```

The lossy Gaussian boson sampler, with 80% transmission in every mode:

```wl
lossyGBS = QuantumInterferometer[Join[gbs["Elements"], Thread["Loss"[0.8] -> Range[4]]], 4];
```

Its photon-number distribution up to six photons:

```wl
Normal @ TakeLargest[lossyGBS["Probabilities", {0, 0, 0, 0}, "Cutoff" -> 6], 4]
```

## Threshold detectors

Many experiments use detectors that only distinguish no photon from at least one. With "Detector" -> "Threshold", outcomes are click patterns of 0s and 1s.

Threshold detection needs numeric squeezing. The two-mode squeezed vacuum at *r* = 0.5 clicks in both detectors or in neither, with no click at probability 1/cosh²(0.5):

```wl
tmsv[0.5]["Probabilities", {0, 0}, "Detector" -> "Threshold"]
```

Hong-Ou-Mandel interference seen by threshold detectors:

```wl
bs["Probabilities", {1, 1}, "Detector" -> "Threshold"]
```

Click probabilities of the lossy Gaussian boson sampler, no cutoff needed:

```wl
clicks = lossyGBS["Probabilities", {0, 0, 0, 0}, "Detector" -> "Threshold"];
BarChart[Values[clicks], ChartLabels -> Placed[(StringJoin[ToString /@ #["Name"]] &) /@ Keys[clicks], Below, Rotate[#, Pi/2] &]]
```

A single click pattern:

```wl
lossyGBS["Probability", {0, 0, 0, 0} -> {1, 1, 0, 0}, "Detector" -> "Threshold"]
```

## Sampling

### Fock inputs

Five detection patterns for three photons in a random six-mode network:

```wl
SeedRandom[1];
sixModes = QuantumInterferometer["Random"[6]];
sixModes["Samples", {1, 1, 1, 0, 0, 0}, 5]
```

The frequencies of 10⁴ samples approach the exact distribution; total-variation distance:

```wl
With[{p = sixModes["Probabilities", {1, 1, 1, 0, 0, 0}], c = sixModes["SampleCounts", {1, 1, 1, 0, 0, 0}, 10^4]},
 Total[Abs[Lookup[c, Keys[p], 0]/10^4 - Values[p]]]/2]
```

### Coherent light and squeezed vacuum

Coherent light gives independent Poisson counts:

```wl
bs["Samples", "Coherent"[{1., 0}], 5]
```

Gaussian boson sampling, including loss:

```wl
lossyGBS["Samples", {0, 0, 0, 0}, 5]
```

Threshold samples of the same device:

```wl
lossyGBS["Samples", {0, 0, 0, 0}, 5, "Detector" -> "Threshold"]
```

Frequencies of 5000 threshold samples against the exact click probabilities:

```wl
With[{counts = lossyGBS["SampleCounts", {0, 0, 0, 0}, 5000, "Detector" -> "Threshold"]},
 BarChart[Transpose[{Values[clicks], Lookup[counts, Keys[clicks], 0]/5000.}], ChartLegends -> {"exact", "sampled"}, ChartLabels -> {Placed[(StringJoin[ToString /@ #["Name"]] &) /@ Keys[clicks], Below, Rotate[#, Pi/2] &], None}]]
```

## Fock-space circuits

Every network has an equivalent [QuantumCircuitOperator]() on a truncated Fock space, an independent check of the results above. The balanced Mach-Zehnder interferometer at phase 1 on three Fock levels per mode:

```wl
circuit = mzp[\[Pi]/4, 1.]["CircuitOperator", 3]
```

Two photons through the circuit:

```wl
out = circuit[FockState[{1, 1}, 3]];
```

The circuit and the permanents agree:

```wl
Max[Abs[Values[Merge[{mzp[\[Pi]/4, 1.]["Probabilities", {1, 1}], -out["Probability"]}, Total]]]]
```

A [QuantumState]() can also be passed to the network directly; a lossy network returns the mixed state:

```wl
attenuator[FockState[2, 3]]["DensityMatrix"] // Normal // Refine[#, 0 <= \[Eta] <= 1] &
```

## References

- M. Reck, A. Zeilinger, H. J. Bernstein, P. Bertani, "Experimental Realization of Any Discrete Unitary Operator," Phys. Rev. Lett. **73**, 58 (1994).
- W. R. Clements, P. C. Humphreys, B. J. Metcalf, W. S. Kolthammer, I. A. Walmsley, "Optimal Design for Universal Multiport Interferometers," Optica **3**, 1460 (2016).
- C. K. Hong, Z. Y. Ou, L. Mandel, "Measurement of Subpicosecond Time Intervals between Two Photons by Interference," Phys. Rev. Lett. **59**, 2044 (1987).
- S. Aaronson, A. Arkhipov, "The Computational Complexity of Linear Optics," Theory Comput. **9**, 143 (2013).
- C. S. Hamilton, R. Kruse, L. Sansoni, S. Barkhofen, C. Silberhorn, I. Jex, "Gaussian Boson Sampling," Phys. Rev. Lett. **119**, 170501 (2017).
- N. Quesada, J. M. Arrazola, N. Killoran, "Gaussian Boson Sampling Using Threshold Detectors," Phys. Rev. A **98**, 062322 (2018).
- F. M. Miatto, N. Quesada, "Fast Optimization of Parametrized Quantum Optical Circuits," Quantum **4**, 366 (2020).
- P. Clifford, R. Clifford, "The Classical Complexity of Boson Sampling," Proc. SODA 2018, 146 (2018).
- N. Quesada, R. S. Chadwick, B. A. Bell, et al., "Quadratic Speed-Up for Simulating Gaussian Boson Sampling," PRX Quantum **3**, 010306 (2022).
