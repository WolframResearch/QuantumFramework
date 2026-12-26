---
Template: TechNote
Name: ExactSICs
Title: 19. Exact SIC Measurements
Context: Wolfram`QuantumFramework`
ContextPath: [WolframInstitute`TypeTheory`]
CellContext: Global`
EvaluateSeparator: None
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/tutorial/ExactSICs
Keywords: [SIC, SIC-POVM, quantum tomography, Hesse, fiducial, Weyl-Heisenberg, magic, negativity, TypeTheory]
RelatedGuides: [WolframQuantumComputationFramework]
RelatedTutorials: [GettingStarted, QuantumMachineLearning]
---

Can a single measurement determine an unknown qubit state? Four outcomes suffice if the measurement directions point toward the vertices of a regular tetrahedron. In dimension $d$, the analogous measurement has $d^2$ outcomes. Each pair of distinct directions has the same squared overlap. This is a symmetric informationally complete measurement, or SIC.

Start with a qubit, reconstruct a state from its outcome probabilities and build nine qutrit directions from one vector. Then explore [ten exact witnesses](https://github.com/WolframResearch/QuantumFramework/tree/main/OngoingProjects/SIC#larger-dimensions) and replay three proofs. The final section uses WolframInstitute/TypeTheory. The measurement examples need only QuantumFramework.

## Four outcomes determine a qubit

A measurement effect $E_j$ gives the probability $p_j=\mathrm{Tr}(\rho E_j)$. For a SIC, each effect is a rank-one projector $P_j$ divided by $d$. Keeping this factor straight is the key to recovering a state.

Get the four exact effects from [QuantumMeasurementOperator]().

```wl
effects = Normal[QuantumMeasurementOperator["SICPOVM"[2]]["POVMElements"]];
Dimensions[effects]
```
<!-- => {4, 2, 2} -->

The effects sum to the identity, so their probabilities sum to one for every state.

```wl
RootReduce[Total[effects]]
```
<!-- => {{1, 0}, {0, 1}} -->

Scale back to projectors and compute all sixteen pairwise overlaps. The diagonal is one. Every other entry is $1/3$.

```wl
projectors = 2 effects;
rows = Flatten /@ projectors;
RootReduce[rows . ConjugateTranspose[rows]] // MatrixForm
```

Prepare the state pointing along the first measurement direction. Its own outcome has probability one half. Each of the other directions receives one sixth.

```wl
rho = First[projectors];
probabilities = RootReduce[Tr[rho . #] & /@ effects]
```
<!-- => {1/2, 1/6, 1/6, 1/6} -->

The overlap matrix has full rank, so the projectors span the space of operators. Taking the trace against each effect gives the inverse formula $\rho=(d+1)\sum_j p_j P_j-I$. Check it entry by entry.

```wl
recovered = 3 probabilities . projectors - IdentityMatrix[2];
RootReduce[recovered - rho]
```
<!-- => {{0, 0}, {0, 0}} -->

## Nine qutrit rays from one vector

A fiducial is a starting vector whose translates give the SIC. For the Hesse example, start with a zero and two opposite amplitudes. Multiplying the third amplitude by each cube root of unity and rotating the coordinates gives all nine rays. Overall phases do not change the ray.

```wl
omega = (-1 + I Sqrt[3])/2;
hesse = Flatten[Table[RotateRight[{0, 1, -omega^k}, a], {a, 0, 2}, {k, 0, 2}], 1];
Dimensions[hesse]
```
<!-- => {9, 3} -->

Each row has squared norm two. Count all 81 squared inner products before normalization, using the same convention as the formal proof.

```wl
gram = hesse . ConjugateTranspose[hesse];
squares = RootReduce[gram Conjugate[gram]];
Tally[Flatten[squares]]
```
<!-- => {{4, 9}, {1, 72}} -->

Dividing by four gives the squared overlaps of unit vectors. Because a common displacement preserves the overlap, shifting the first member of a pair back to the origin reduces the test to one row.

```wl
First[squares]/4
```
<!-- => {1, 1/4, 1/4, 1/4, 1/4, 1/4, 1/4, 1/4, 1/4} -->

Check the full normalized Gram matrix against the built-in qutrit measurement. Scaling the effects by three restores the projectors.

```wl
qutrit = QuantumMeasurementOperator["SICPOVM"[3]];
vectors = Flatten /@ (3 Normal[qutrit["POVMElements"]]);
RootReduce[vectors . ConjugateTranspose[vectors]] === squares/4
```
<!-- => True -->

## From a small measurement to a large witness

The automatic exact constructor supports dimensions 2 through 15 and 19. For example, a four-dimensional SIC has sixteen outcomes.

```wl
QuantumMeasurementOperator["SICPOVM"[4]]["Dimensions"]
```
<!-- => {16, 4, 4} -->

An experimental construction starts from a dimension and proposes algebraic data. Working precision controls the search. The constructor checks the resulting identities exactly before returning the measurement.

```wl
QuantumMeasurementOperator["SICPOVM"[5, Method -> "Stark", WorkingPrecision -> 180]]["Dimensions"]
```
<!-- => {25, 5, 5} -->

Expanding every effect costs $d^4$ matrix entries. For the large examples we store integer data from which a verifier reconstructs one projector. Each link below opens the compressed witness for one dimension. The second column counts outcomes. The third counts representatives of nonzero labels under negation and the order-three symmetry.

| Witness | Outcomes | Representatives | Prime power |
|---|---|---|---|
| [54](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames54.json.gz) | 2916 | 487 | $5191129^{64}$ |
| [58](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames58.json.gz) | 3364 | 561 | $119178401^{134}$ |
| [60](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames60.json.gz) | 3600 | 601 | $133831921^{119}$ |
| [64](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames64.json.gz) | 4096 | 683 | $122645249^{119}$ |
| [66](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames66.json.gz) | 4356 | 727 | $173225977^{127}$ |
| [68](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames68.json.gz) | 4624 | 771 | $120992401^{123}$ |
| [69](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames69.json.gz) | 4761 | 794 | $106078669^{120}$ |
| [70](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames70.json.gz) | 4900 | 817 | $102790801^{128}$ |
| [72](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames72.json.gz) | 5184 | 865 | $102941569^{134}$ |
| [75](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/frames75.json.gz) | 5625 | 938 | $116866801^{143}$ |

Count the representatives independently using the fixed points of the six symmetries.

```wl
dimensions = {54, 58, 60, 64, 66, 68, 69, 70, 72, 75};
representatives[d_] := (d^2 + 2 GCD[3, d] + GCD[2, d]^2 - 4)/6;
Total[representatives /@ dimensions]
```
<!-- => 7244 -->

For a first replay, download [the checker](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/verify58.wls) and the dimension-60 witness into one directory. In that directory run `wolframscript -f verify58.wls 60`. Look for `PASS verify60` and exit code zero. Substitute any other dimension in the table except 54. The dimension-54 product grid has its own [checker and helper](https://github.com/WolframResearch/QuantumFramework/tree/main/OngoingProjects/SIC#dimension-54).

Why can a finite calculation prove an exact identity? Clear denominators to get an algebraic integer. If it is nonzero, its absolute norm is a positive integer. Divisibility at every place above the prime makes that norm at least $M^m$, where $M$ is the prime power and $m$ the field degree. A uniform bound $B<M$ at every complex embedding makes the norm at most $B^m$. The contradiction forces the residual to vanish.

For dimension 60 the verifier computes an 876-digit bound. Check the number of digits in the competing modulus.

```wl
IntegerLength[133831921^119]
```
<!-- => 968 -->

The checker also proves the existence of a physical branch with conjugate pairs of overlaps. Together these steps certify each supplied example. Existence in arbitrary dimension remains open.

## Magic and negativity

For cyclic Weyl displacements, every squared overlap except the identity equals $1/(d+1)$. Write these overlaps as $s_v$, with $s_0=1$. The order-two stabilizer entropy is $M_2=-\log_2(\sum_v s_v^2/d)$. The uniform overlaps maximize this entropy.

Compute the exponential of the entropy directly from the first row of the Hesse example.

```wl
overlaps = First[squares]/4;
3/Total[overlaps^2]
```
<!-- => 2 -->

The same calculation gives $2^{M_2}=(d+1)/2$ for all ten examples. The group matters. In dimension 64 this uses the cyclic shift of order 64.

```wl
(# + 1)/2 & /@ dimensions
```
<!-- => {55/2, 59/2, 61/2, 65/2, 67/2, 69/2, 35, 71/2, 73/2, 38} -->

For the Hesse state, parity changes the sign of the fiducial. Its Wigner value at the origin is $-1/3$. The other eight values equal $1/6$. Compute the total negative weight from the sum of absolute values.

```wl
wigner = Prepend[ConstantArray[1/6, 8], -1/3];
(Total[Abs[wigner]] - 1)/2
```
<!-- => 1/3 -->

For odd dimensions the [working paper](https://github.com/WolframResearch/QuantumFramework/blob/main/OngoingProjects/SIC/paper/ghost-to-sic.pdf) gives a strict lower bound on the negative weight. Evaluate the two thresholds for the odd dimensions in the table.

```wl
(Sqrt[(# + 1)/2] - 1)/2 & /@ {69, 75}
```

Entanglement negativity concerns a different operation, the partial transpose. For a cyclic SIC with $d=2b$ and odd $b$, the reduced qubit purity is $(2+b)/(d+1)$. The two Schmidt probabilities then determine the squared entanglement negativity.

```wl
qubitPurity[d_] := (2 + d/2)/(d + 1);
(1 - qubitPurity[#])/2 & /@ {54, 58, 66, 70}
```
<!-- => {13/55, 14/59, 16/67, 17/71} -->

## Replay the TypeTheory proofs

QuantumFramework 2.1.9 includes a saved environment for [TypeTheory](https://github.com/WolframInstitute/TypeTheory). We used version 0.99.0. The [proof source and import script](https://github.com/WolframResearch/QuantumFramework/tree/main/OngoingProjects/SIC/formal) let you rebuild the environment from Lean. Replaying the saved declarations requires only TypeTheory and the installed QuantumFramework paclet.

Ask the type checker to check each declaration again and count the remaining proof holes.

```wl
proofFile = PacletObject["Wolfram/QuantumFramework"]["AssetLocation", "SICProofs"];
environment = TypeTheoryEnvironment[File[proofFile], "Check" -> True];
Length[Information[environment, "Holes"]]
```
<!-- => 0 -->

The first theorem evaluates all Hesse Gram entries using pairs of integers for Eisenstein numbers. The second reduces the orbit test to one row assuming covariance and separation of the labels. The third proves the norm contradiction assuming faithfulness, divisibility and the height estimates.

```wl
names = "PureMathProofs.SIC." <> # & /@ {"hesse_gram", "orbit_criterion", "norm_vanishes"};
MemberQ[Keys[environment], #] & /@ names
```
<!-- => {True, True, True} -->

Inspect the axioms used by each proof in that order. Only the third uses propositional extensionality.

```wl
Keys[TypeTheoryAxiomClosure[TypeTheoryTerm[#, environment]]] & /@ names
```
<!-- => {{}, {}, {"propext"}} -->

The Hesse identity is unconditional. Applying the other two theorems requires proving their hypotheses for the chosen data. For the ten large witnesses the Wolfram Language checkers perform the arithmetic. The step from each archive to all formal hypotheses remains outside the proof assistant.
