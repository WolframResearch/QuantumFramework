---
Template: Default
Name: Quantum in Wolfram Mathematica
---

<!-- Build: MarkdownToNotebook["EU-Tour-2026-Core-Selection-V2.md", "EU-Tour-2026-Core-Selection-V2.nb", "EvaluateSeparator" -> None]. All cells share one evaluation context; each package and helper is loaded in the first cell that uses it. Example bodies are taken verbatim from Modeling-Slides.md, Catalogue sources and the TensorNetworks documentation. -->

# Quantum in Wolfram Mathematica

#| style: Subtitle

Model, compute, verify: quantum physics, exact wherever it can be

#| style: Subsubtitle

Mads Bahrami, Wolfram Research, November 2026

**A computation must be checked twice: is the answer right, and is it the answer to the question we meant?**

## Fourteen examples: model, compute, verify

A physics question needs an answer you can check. In the Wolfram Language the question is written in the objects of quantum mechanics (states, operators, channels, circuits), so a physicist can read the model and see that it asks what was meant. The same model computes the answer, often in exact form. Each example poses a question, models it, computes the answer, and checks it against something independent: a known limit, a second method, or a measurement on hardware.

1. **The Zeno exceptional point.** Watching a driven qubit damps its oscillation, and watching harder freezes it. Relaxation is fastest at the point in between, where two decay modes merge.
2. **Randomized benchmarking.** Averaging over random Clifford gates reduces any noise to its average fidelity. So two very different noise processes with the same fidelity decay the same way, and only the spread between sequences tells them apart.
3. **Dephasing and metrology.** An entangled state picks up phase faster, but under independent dephasing it also loses coherence faster. The gain from entanglement is then a bounded constant and does not grow with the number of qubits.
4. **QAOA on MaxCut.** Each edge term of the expected cut depends only on the edge's light cone, so the expected cut is an exact formula in all the circuit's parameters: on graphs with a thousand vertices at up to two layers, and on small graphs at up to three.
5. **A thousand-qubit GHZ state.** For stabilizer states, the entanglement across a cut reduces to counting over bits, so it is exact at any size. A GHZ state carries the same small entanglement across every cut, while a cluster state's depends on the shape of the cut.
6. **A surface code measured by noisy gates.** The probability that one noisy round fails is an exact formula in the gate, readout and waiting errors. Every single fault is corrected, so a failure needs at least two faults.
7. **The toric code in a field.** A uniform field splits the code's four ground states only at order h^L, the code distance, because an anyon pair has to go once around the torus. The splitting has an exact closed form and falls exponentially with the lattice size.
8. **The AKLT ring.** A spin-one chain built from singlet bonds is the exact ground state of a sum of projectors. Its spin correlations die off exponentially with alternating sign, found without writing out the full state.
9. **A parametric amplifier across threshold.** A quadratic Hamiltonian turns the vacuum into photon pairs. Solved exactly with no photon cutoff, the pair creation oscillates below threshold, grows steadily at threshold and blows up above it, which is where any truncated photon basis fails.
10. **A heralded two-photon phase gate.** Photons do not interact, but an extra photon and a detector that must count it again can fake an interaction. The best such gate with one extra photon is found exactly for every phase, and only the sign flip reaches the known limit.
11. **Continuous syndrome tracking.** A code's checks can be measured weakly and continuously instead of in rounds. The probabilities of the four syndromes then follow the noisy records by an exact equation of their own, so four numbers carry everything the full quantum state knows about which error occurred.
12. **Ramsey and Hahn echo on a superconducting qubit.** A refocusing pulse halfway through cancels any frequency error that stays fixed during a shot. On a real transmon this lengthens coherence several-fold but stops short of the limit set by energy decay.
13. **An entanglement pump on an IBM processor.** Dissipation can create entanglement. A model built from the device's calibration predicts the steady state before the run, and the measured counts then test that prediction.
14. **Stabilizer pumping of a ten-qubit cluster state.** Repeated cycles of gates and qubit resets drive a ten-qubit chain into the cluster state. A noise model built from the calibration predicts, before the run, whether genuine ten-qubit entanglement survives, and the measured counts test it.

## Initialization

Every example below needs one or more of these packages, and a few draw on the same empty Bloch sphere and the same plot helpers. This cell installs and loads them all once:

```wl
(* TensorNetworks, installed first: QuantumFramework loads it when it starts *)
PacletInstall["https://wolfr.am/DevTN", ForceVersionInstall -> True];
(* QuantumFramework, and its second-quantization layer *)
PacletInstall["https://www.wolfr.am/DevWQCF", ForceVersionInstall -> True];
Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`SecondQuantization`"];
(* QECCore, the error-correction layer: downloaded from the QuantumFramework repository and loaded *)
With[{d = CreateDirectory[]}, URLDownload[#["download_url"], FileNameJoin[{d, #["name"]}]] & /@ Import["https://api.github.com/repos/WolframResearch/QuantumFramework/contents/OngoingProjects/QEC/QECCore", "RawJSON"]; Get[FileNameJoin[{d, "QECCore.wl"}]]];
Needs["Wolfram`QuantumFramework`QEC`"];
(* TensorNetworks, for the AKLT ring *)
Needs["Wolfram`TensorNetworks`"];
(* TransmonLab and QUALink, for the Ramsey and Hahn echo runs on Arbel *)
PacletInstall["https://wolfr.am/TransmonLab", ForceVersionInstall -> True];
Needs["WolframQuantumComputation`TransmonLab`"];
PacletInstall["https://wolfr.am/QUALink", ForceVersionInstall -> True];
Needs["WolframQuantumComputation`QUALink`"];
(* the empty Bloch sphere, from the Wolfram Function Repository *)
blochSphere = ResourceFunction["BlochSpherePlot"][];
(* move a plot's legend below it, laid out in a row *)
legendBelow = Function[\[FormalL], Placed[\[FormalL] /. Placed[\[FormalX]_, ___] :> \[FormalX] /. Column[\[FormalY]_List, ___] :> Row[\[FormalY], Spacer[20]] /.
    (\[FormalH] : LineLegend | PointLegend | SwatchLegend)[\[FormalA]__] :> \[FormalH][Sequence @@ DeleteCases[{\[FormalA]}, LegendLayout -> _], LegendLayout -> {"Row", 1}], Below]];
```

## Fastest relaxation at the Zeno exceptional point

A qubit is driven with Rabi frequency $\Omega$, detuned by $\Delta$ from the drive, while a detector measures $\hat\sigma_z$ at strength $k$. Weak watching damps the Rabi oscillation and strong watching freezes it; what happens to the dynamics at the crossover?

With $\hbar=1$, a qubit at frequency $\omega$ and a drive at $\omega-\Delta$, the Hamiltonian in the frame of the drive is $\hat H=\frac{\Delta}{2}\hat\sigma_z+\frac{\Omega}{2}\hat\sigma_x$, and $\delta=\Delta/\Omega$ is the detuning in units of the Rabi frequency. Averaged over the detector record, the state evolves as

$$
\dot\rho=\mathcal L\rho=-i[\hat H,\rho]+k\,\mathcal D[\hat\sigma_z]\rho .
$$

Away from exceptional points every solution is a sum of $e^{\lambda t}$ over the eigenvalues $\lambda$ of $\mathcal L$. At an exceptional point two eigenvalues and their eigenvectors coincide, and $\mathcal L$ cannot be diagonalized. There the discriminant of its characteristic polynomial, with the steady state's root $\lambda=0$ divided out, vanishes.

On resonance the Rabi pair solves $\lambda^2+2k\lambda+\Omega^2=0$, so $\lambda=-k\pm\sqrt{k^2-\Omega^2}$. For $k<\Omega$ this is a damped oscillation. For $k>\Omega$ it is two real rates, and one of them, about $\Omega^2/2k$, slows as the watching grows stronger: the Zeno effect. The two regimes meet at $k=\Omega$. The discriminant has a zero at some $k>0$, an exceptional point, only for:

```wl
(* the 4×4 Liouvillian matrix of H = Δ/2 Z + Ω/2 X with jump operator Z at rate k, symbolic in Δ, Ω, k *)
liouA5 = Normal[QuantumOperator["Liouvillian"[Δ/2 QuantumOperator["Z"] + Ω/2 QuantumOperator["X"], {QuantumOperator["Z"]}, {k}]]["Matrix"]];
(* the characteristic polynomial with the steady state's root λ = 0 divided out, at Ω = 1 *)
polyA5 = Collect[Cancel[CharacteristicPolynomial[liouA5 /. Ω -> 1, λ]/λ], λ];
(* its discriminant: zero exactly where two eigenvalues coincide *)
discA5 = Discriminant[polyA5, λ];
(* the detunings for which the discriminant vanishes at some real k > 0, an exceptional point *)
zenoEP = Reduce[Exists[k, k > 0 && discA5 == 0], Δ, Reals];
(* the condition, written with δ = Δ/Ω *)
TraditionalForm[zenoEP /. Δ -> δ]
```

Every decay rate is at least $\Gamma$ exactly when the three nonzero eigenvalues, shifted by $\Gamma$, lie in the closed left half-plane; the Routh-Hurwitz conditions say this through the coefficients of their cubic. Maximizing $\Gamma$ over $k$ under those conditions gives the fastest relaxation at every detuning, with $\Omega=1$ and $\delta=\Delta/\Omega$:

```wl
(* every decay rate is at least Γ exactly when the cubic shifted by Γ has all three roots in the closed left half-plane: the Routh-Hurwitz conditions *)
hurwitzA5 = With[{c = CoefficientList[polyA5 /. λ -> μ - Γ, μ]}, And @@ Thread[c[[;; 3]] >= 0] && c[[2]] c[[3]] >= c[[1]]];
(* the largest Γ some measurement strength k reaches, for each detuning, in radicals; Simplify merges pieces with one formula,
   and the remaining piece, left as the default, gets its own range of Δ before the pieces are put in order of Δ *)
zenoMax = With[{pw = Simplify[ToRadicals[MaxValue[{Γ, k > 0 && Δ >= 0 && hurwitzA5}, {Γ, k}]], Δ >= 0]},
   Piecewise[SortBy[Append[First[pw], {Last[pw], Reduce[! (Or @@ First[pw][[All, 2]]) && Δ >= 0, Δ]}], Δ /. First[FindInstance[Last[#], Δ]] &]]];
(* Γmax as a function of the signed detuning δ *)
gMaxA5[δv_] := zenoMax /. Δ -> Abs[δv];
(* the fastest relaxation over all k and Δ together, with where it occurs *)
fastestA5 = Maximize[{Γ, k > 0 && Δ >= 0 && hurwitzA5}, {Γ, k, Δ}];
(* show Γmax(δ) and the overall maximum, written with δ = Δ/Ω *)
Column[{TraditionalForm[Subscript[Style["Γ", Italic], "max"] == gMaxA5[δ]],
   Row[{"fastest of all:  ", TraditionalForm[Normal[Last[fastestA5]] /. Δ -> δ]}]}, Spacings -> 1.5]
```

Top row: $k$ is allowed to be complex, so each exceptional point is an isolated zero of the discriminant $D(k)$, the dot at the center of rings of constant $\log|D|$. Bottom row, on the same axis for real $k$: the relaxation rate, the smallest nonzero $-\mathrm{Re}\,\lambda$ of $\mathcal L$, and the oscillation frequency, the largest $|\mathrm{Im}\,\lambda|$. Dashed lines mark the real parts of the exceptional points; $k$ and rates are in units of $\Omega$:

```wl
(* the largest detuning with an exceptional point, read from the Reduce result above *)
δcA5 = MaxValue[{Δ, zenoEP}, Δ];
(* the four detunings shown: on resonance, inside the exceptional-point range, at its edge, beyond it *)
δsA5 = {0, 1/4, δcA5, 1};
(* the exceptional points at detuning δv: the zeros of the discriminant with Re k > 0, as {Re k, Im k} *)
epA5[δv_] := Select[ReIm[k /. NSolve[(discA5 /. Δ -> δv) == 0, k]], First[#] > 0 &];
(* dashed vertical lines at the real parts of those exceptional points, from y0 to y1 *)
markA5[δv_, {y0_, y1_}] := {GrayLevel[0.4], AbsoluteThickness[1], Dashed, Line[{{#, y0}, {#, y1}}] & /@ Union[Round[epA5[δv][[All, 1]], 10^-6]]};
(* the δ label in the top-right corner of a panel; the edge value is written as 1/(2√2) *)
labelA5[δv_] := Inset[Framed[Style[Row[{"δ = ", If[δv === δcA5, Row[{"1/(", TraditionalForm[1/δv], ")"}], Style[TraditionalForm[δv], FractionBoxOptions -> {Beveled -> True}]]}], Black],
    Background -> White, FrameStyle -> None], Scaled[{0.97, 0.97}], {Right, Top}];
(* top panel: contours of log|D(k)| over complex k, with the exceptional points as dots *)
discPanelA5[δv_] := ComplexContourPlot[Evaluate[Log[Abs[discA5 /. {Δ -> δv, k -> z}]]], {z, 0.1 - 0.7 I, 1.7 + 0.7 I}, Contours -> 20, PlotPoints -> 60,
   Epilog -> {{GrayLevel[0.3], AbsoluteThickness[1], Line[{{0.1, 0}, {1.7, 0}}]}, markA5[δv, {-0.7, 0.7}], {White, PointSize[0.045], Point[epA5[δv]], Black, PointSize[0.028], Point[epA5[δv]]}, labelA5[δv]},
   FrameLabel -> {"Re k/Ω", "Im k/Ω"}, ImageSize -> 230];
(* the spectrum of the Liouvillian at one point, computed once for both curves *)
specA5[δv_?NumericQ, kv_?NumericQ] := specA5[δv, kv] = Eigenvalues[N[liouA5 /. {Ω -> 1, Δ -> δv, k -> kv}]];
(* a dashed horizontal line in color c at height y, labeled at x *)
levelA5[c_, y_, label_, x_, align_] := {ColorData[97][c], AbsoluteThickness[1], AbsoluteDashing[{4, 3}], Line[{{0.1, y}, {1.7, y}}], Text[Style[label, 11, ColorData[97][c]], {x, y}, align]};
(* bottom panel: relaxation rate (smallest nonzero -Re λ) and oscillation frequency (largest |Im λ|) against real k, with Γmax and Δ marked *)
ratePanelA5[δv_] := Plot[{Min[Select[-Re[specA5[δv, kk]], # > 10^-9 &]], Max[Abs[Im[specA5[δv, kk]]]]}, {kk, 0.1, 1.7}, PlotPoints -> 200, PlotRange -> {-0.06, 1.5},
   Epilog -> {markA5[δv, {-0.06, 1.5}], levelA5[1, gMaxA5[δv], Subscript["Γ", "max"], 1.66, {1, -1.2}], If[δv == 0, {}, levelA5[2, δv, "Δ", 0.14, {-1, -1.2}]]},
   GridLines -> {None, Prepend[Table[{y, Directive[GrayLevel[0.8], Dashed]}, {y, 0.2, 1.4, 0.2}], {0, Directive[GrayLevel[0.4]]}]}, AspectRatio -> 1/2, Frame -> True, FrameLabel -> {"k/Ω", "rate / Ω"}, ImageSize -> 230];
(* the four top panels above the four bottom panels, with titles and a legend *)
Column[{Labeled[PlotGrid[{discPanelA5 /@ δsA5}, ImageSize -> 800], Style["log|D(k)| against complex measurement strength k, with D(k) the discriminant of the Liouvillian's characteristic polynomial", 13, FontFamily -> "Helvetica"], Top],
  Labeled[Legended[PlotGrid[{ratePanelA5 /@ δsA5}, ImageSize -> 800], Placed[LineLegend[ColorData[97] /@ {1, 2}, {"relaxation rate (slowest decay)", "oscillation frequency"}, LegendLayout -> {"Row", 1}], Below]],
   Style["the qubit's relaxation rate and oscillation frequency for real k", 13, FontFamily -> "Helvetica"], Top]}, Spacings -> 2]
```

On resonance the relaxation rate peaks sharply at $k=\Omega$, directly below the exceptional point: there the qubit is critically damped, between Rabi oscillation and the Zeno slowdown. A small detuning splits the exceptional point into two zeros on the real axis: at one the Rabi pair turns real, at the other two real rates meet and turn complex again. At $|\delta|=1/(2\sqrt2)$ the two zeros merge. Beyond it they leave the axis as a complex-conjugate pair, no measurement strength reaches them, and the Rabi pair never turns real.

The peak has three regimes, all in the closed form above: at the exceptional point while one exists, then at the corner where the real decay rate catches the complex pair's, and beyond that at a smooth maximum. The dashed blue line in each lower panel marks it. The fastest relaxation of all is where the two exceptional points merge.

## Randomized benchmarking: same decay, different floors

A qubit starts in $|0\rangle$, undergoes $m$ random Clifford gates and then the Clifford that undoes their product, and is measured. Every gate is followed by the same noise: amplitude damping, which drops $|1\rangle$ to $|0\rangle$ with probability $\gamma$, or a coherent over-rotation $e^{-i\varepsilon X/2}$ with $\varepsilon$ chosen to give the same average gate fidelity $F$. How does the survival probability, the chance of ending in $|0\rangle$, decay with $m$?

Any qubit channel moves the Bloch vector as $\vec r\mapsto M\vec r+\vec c$. The 24 Cliffords act on $\vec r$ as the rotations of a cube, and averaging the noise over them, which the random sequence does, leaves a depolarizing map that shrinks $\vec r$ by $p=\operatorname{Tr}M/3=2F-1$. With the final noise left over, the mean survival is exactly

$$
P(m)=\frac12\left(1+c_z+M_{zz}\,p^m\right)=A\,p^m+B .
$$

For damping $M=\mathrm{diag}(\sqrt{1-\gamma},\sqrt{1-\gamma},1-\gamma)$ and $\vec c=(0,0,\gamma)$; for the rotation $\operatorname{Tr}M=1+2\cos\varepsilon$, so equal $F$ means $\cos\varepsilon=\sqrt{1-\gamma}-\gamma/2$.

WL derives $P(m)$ with $m$ left symbolic. Each noise becomes a $4\times4$ matrix $\Lambda$ acting on $(\vec r,1)$, and its average over the 24 Cliffords a matrix $T$. Relabeling a sequence by its running products makes the gates' averages independent, so the mean over all sequences is $\Lambda T^m$ applied to $|0\rangle$, and `MatrixPower` gives it in closed form:

```wl
(* the 24 single-qubit Cliffords as rotations of the Bloch vector: signed permutation matrices with determinant 1 *)
rbCliffords = Select[Flatten[Outer[DiagonalMatrix[#1] . #2 &, Tuples[{1, -1}, 3], Permutations[IdentityMatrix[3]], 1], 1], Det[#] == 1 &];
(* a channel's action on the Bloch vector, r -> M r + c: M from the images of the three axes, c from the image of the center *)
rbBlochMap[f_] := With[{c = f[QuantumState["BlochVector"[{0, 0, 0}]]]["BlochVector"]}, {Transpose[f[QuantumState["BlochVector"[#]]]["BlochVector"] - c & /@ IdentityMatrix[3]], c}];
(* the damping probability γ and over-rotation angle ε lie in their physical ranges *)
rbAs = 0 < γ < 1 && 0 < ε < Pi;
(* each noise as a 4x4 matrix on (r, 1), each Clifford as blockdiag(R, 1) *)
rbAffine[f_] := With[{mc = FullSimplify[rbBlochMap[f], rbAs]}, ArrayFlatten[{{First[mc], Transpose[{Last[mc]}]}, {0, 1}}]];
rbLift[r_] := ArrayFlatten[{{r, 0}, {0, 1}}];
(* mean over all sequences: the noise, then m steps of the noise averaged over the Cliffords, applied to |0> *)
rbPm[f_] := With[{λ = rbAffine[f]}, With[{t = Simplify[Mean[Transpose[rbLift[#]] . λ . rbLift[#] & /@ rbCliffords], rbAs]},
    (1 + (λ . MatrixPower[t, m] . {0, 0, 1, 1})[[3]])/2]];
(* the exact survival probability P(m) for each noise *)
Grid[KeyValueMap[{#1, TraditionalForm[P[m] == rbPm[#2]]} &, <|"damping" -> QuantumChannel["AmplitudeDamping"[γ]], "over-rotation" -> QuantumOperator["RX"[ε]]|>],
  Alignment -> Left, Spacings -> {2, 1.5}]
```

$M$ and $\vec c$ of each noise come from its action on Bloch states. For each $\gamma$, both noises run 200 random sequences at each length $m$. The plot shows the mean survival as markers, the spread of single sequences as a band, $P(m)$ as a solid line and each noise's floor dashed. For the chosen noise, the large sphere replays one sequence of ten gates, Clifford rotations in gray and the noise after each gate in red. The small spheres show where the runs of four lengths end, each end point colored by the length of its Bloch vector, dark on the surface and lighter inside; all 2000 end points are faint and their mean is one solid point:

```wl
(* each noise's Bloch map; the over-rotation angle gets the damping's average fidelity, equal Tr M *)
rbMapsSym = FullSimplify[rbBlochMap[#], rbAs] & /@ <|"damping" -> QuantumChannel["AmplitudeDamping"[γ]], "over-rotation" -> QuantumOperator["RX"[ε]]|>;
rbEps = Simplify[ArcCos[(Tr[First[rbMapsSym["damping"]]] - 1)/2], rbAs];
(* both noise maps with numbers: damping at γ = g, and the over-rotation of the same average fidelity *)
rbNoises[g_] := N[rbMapsSym /. {ε -> (rbEps /. γ -> g), γ -> g}];
(* the Clifford that undoes a sequence: the transpose of the product of its rotations *)
rbUndo[seq_] := Transpose[Dot @@ Reverse[seq]];
(* all sequences of one length at once: idx holds one row of Clifford indices per sequence, and the running product is kept as an index *)
rbRotN = Developer`ToPackedArray[N[rbCliffords]];
(* the Clifford multiplication table, as indices *)
rbMult = Flatten[Outer[First[FirstPosition[rbCliffords, #1 . #2]] &, rbCliffords, rbCliffords, 1]];
(* the index of each Clifford's inverse *)
rbInv = First[FirstPosition[rbCliffords, Transpose[#]]] & /@ rbCliffords;
(* rotate many Bloch vectors at once, each by its own rotation *)
rbRot[rs_, vs_] := Total[rs Transpose[ConstantArray[vs, 3], {2, 1, 3}], {3}];
(* the final Bloch vectors of many random sequences: each gate followed by the noise, then the undoing Clifford and the noise once more *)
rbEnds[{mm_, c_}, idx_] := With[{mt = Developer`ToPackedArray[N[Transpose[mm]]], cv = Developer`ToPackedArray[N[c]]},
   With[{fin = Fold[{rbRot[rbRotN[[#2]], First[#1]] . mt + Threaded[cv], rbMult[[24 (#2 - 1) + Last[#1]]]} &,
      {ConstantArray[{0., 0., 1.}, Length[idx]], ConstantArray[First[FirstPosition[rbCliffords, IdentityMatrix[3]]], Length[idx]]}, Transpose[idx]]},
    rbRot[rbRotN[[rbInv[[Last[fin]]]]], First[fin]] . mt + Threaded[cv]]];
(* the exact mean survival after m gates for a noise r -> M r + c *)
rbExact[{mm_, c_}][m_] := (1 + c[[3]] + mm[[3, 3]] (Tr[mm]/3)^m)/2;
(* each noise's floor, P(m) as m grows *)
rbFloors = Simplify[Normal[Limit[rbExact[#][m], m -> Infinity, Assumptions -> rbAs]], rbAs] & /@ rbMapsSym;
(* the sequence lengths sampled, and the four lengths whose end points are drawn *)
rbMs = Range[1, 61, 4]; rbCutMs = {1, 5, 15, 60};
(* one color per noise *)
rbNoiseColor = <|"damping" -> RGBColor[0, 0.75, 0.85], "over-rotation" -> RGBColor[0.9, 0.45, 0.8]|>;
(* one gate drawn as the arc it rotates through *)
rbAxisAngle[r_] := With[{θ = ArcCos[Clip[(Tr[r] - 1)/2, {-1, 1}]]}, Which[θ < 10^-9, {{0, 0, 1}, 0.},
    Abs[θ - Pi] < 10^-9, {Normalize[First[NullSpace[N[r] - IdentityMatrix[3]]]], N[Pi]},
    True, {Normalize[{r[[3, 2]] - r[[2, 3]], r[[1, 3]] - r[[3, 1]], r[[2, 1]] - r[[1, 2]]}], N[θ]}]];
(* the points a Bloch vector v passes through as gate r rotates it *)
rbArc[r_, v_] := With[{aa = rbAxisAngle[r]}, Table[RotationMatrix[s Last[aa], First[aa]] . v, {s, 0, 1, 1/24}]];
(* the noise after a gate: an arc when it is a pure rotation, a straight step otherwise *)
rbNoiseStep[{mm_, c_}, v_] := If[Norm[c] < 10^-12 && Max[Abs[mm . Transpose[mm] - IdentityMatrix[3]]] < 10^-9, rbArc[mm, v], {v, mm . v + c}];
(* one run of a sequence and its undo: for each gate, its arc and the noise step after it *)
rbRun[noise_, seq_] := Rest[FoldList[With[{g = rbArc[#2, Last[#1[[2]]]]}, {g, rbNoiseStep[noise, Last[g]]}] &, {{}, {{0., 0., 1.}}}, Append[seq, rbUndo[seq]]]];
(* a fixed random sequence of ten Cliffords for the animation *)
rbSeq = BlockRandom[SeedRandom[4]; RandomChoice[rbCliffords, 10]];
(* for noise strength γ: the maps, the end points of 200 sequences at each length, and of 2000 at the four drawn lengths *)
rbData[γ_] := BlockRandom[SeedRandom[1]; With[{maps = rbNoises[γ]}, <|"maps" -> maps,
     "ends" -> Map[Function[map, AssociationMap[rbEnds[map, RandomChoice[Range[24], {200, #}]] &, rbMs]], maps],
     "cuts" -> Map[Function[map, AssociationMap[rbEnds[map, RandomChoice[Range[24], {2000, #}]] &, rbCutMs]], maps]|>]];
(* k evenly spaced points along a path, by linear interpolation *)
rbResample[pts_, k_] := If[Length[pts] < 2, ConstantArray[First[pts], k], With[{f = Interpolation[Transpose[{Rescale[Range[Length[pts]]], #}], InterpolationOrder -> 1] & /@ Transpose[pts]}, Table[Through[f[s]], {s, 0, 1, 1/(k - 1)}]]];
(* one sequence of ten gates and its undo as one ordered path of {kind, points}: each gate's arc, then the noise after it, each gate given points in proportion to the angle it turns through *)
rbFilmPath[noise_] := Catenate[MapThread[Function[{r, g}, {{"gate", rbResample[First[g], Max[2, Round[24 Last[rbAxisAngle[r]]/Pi]]]}, {"noise", rbResample[Last[g], 8]}}],
    {Append[rbSeq, rbUndo[rbSeq]], rbRun[noise, rbSeq]}]];
(* left sphere at play position t: the path covered so far, Clifford rotations in gray and the noise after each gate in red, and the qubit as a black point *)
rbFilmFrame[base_, path_, t_] := With[{n = Round[t Total[Length[Last[#]] & /@ path]], ends = Accumulate[Length[Last[#]] & /@ path]},
   With[{shown = MapThread[Function[{seg, end}, {First[seg], Take[Last[seg], Clip[n - (end - Length[Last[seg]]), {0, Length[Last[seg]]}]]}], {path, ends}]},
    Show[base, Graphics3D[{
       {If[First[#] === "gate", Directive[RGBColor[0.45, 0.52, 0.65], AbsoluteThickness[2]], Directive[RGBColor[0.8, 0.32, 0.32], AbsoluteThickness[3]]], Line[Last[#]]} & /@ Select[shown, Length[Last[#]] >= 2 &],
       {Black, AbsolutePointSize[11], Point[If[n == 0, {0., 0., 1.}, Last[Last[Last[Select[shown, Length[Last[#]] >= 1 &]]]]]]}}],
     ViewPoint -> {2.2, -2.4, 1.2}, SphericalRegion -> True, ImageSize -> 180]]];
(* the two noises, in plot order *)
rbKeys = {"damping", "over-rotation"};
(* markers: mean of the sequences; bands: their spread, from Around; lines: exact P(m) *)
rbSurvival[d_] := Show[
   ListLinePlot[KeyValueMap[{#1, Around[(1 + #2[[All, 3]])/2]} &, d["ends", #]] & /@ rbKeys, IntervalMarkers -> "Bands",
    PlotStyle -> None, IntervalMarkersStyle -> (Directive[rbNoiseColor[#], Opacity[0.22]] & /@ rbKeys)],
   Plot[Evaluate[rbExact[d["maps", #]][m] & /@ rbKeys], {m, 0, 62}, PlotRange -> All, PlotStyle -> (Directive[rbNoiseColor[#], AbsoluteThickness[2.5]] & /@ rbKeys)],
   ListPlot[KeyValueMap[{#1, Mean[(1 + #2[[All, 3]])/2]} &, d["ends", #]] & /@ rbKeys,
    PlotStyle -> (rbNoiseColor /@ rbKeys), PlotMarkers -> {{"\[FilledCircle]", 9}, {"\[FilledSquare]", 9}}],
   PlotRange -> {{0, 63}, {0, 1.02}}, Frame -> True, Axes -> False, FrameLabel -> {"sequence length m", "survival P(0)"}, ImageSize -> 320, AspectRatio -> 1/2,
   GridLines -> {None, {rbExact[d["maps", #]][Infinity], Directive[Opacity[1], rbNoiseColor[#], Dashed, AbsoluteThickness[1.5]]} & /@ rbKeys}];
(* where the runs end after m gates: all 2000 end points, faint, dark on the surface (length 1) and lighter the more they have shrunk, with their mean as a solid point *)
rbLenColor[r_] := Blend[{RGBColor[0.98, 0.85, 0.35], RGBColor[0.85, 0.3, 0.25], RGBColor[0.25, 0.05, 0.3]}, Clip[r, {0, 1}]];
(* the camera sits at ViewPoint times the box's longest side (2.2); the mean is slid toward it, onto the line of sight, until just outside the sphere, so the cloud cannot hide it and it lands at the same place on screen *)
rbCamera = 2.2 {2.2, -2.4, 1.2};
rbFront[v_] := With[{u = rbCamera - v}, v + Max[0, (-v . u + Sqrt[(v . u)^2 - u . u (v . v - 1.03^2)])/(u . u)] u];
(* one small Bloch sphere: the end points after m gates and their mean *)
rbEndSphere[d_, k_, m_] := With[{pts = d["cuts", k][m]}, Show[rbBaseSmall, Graphics3D[{
     {AbsolutePointSize[3.5], Opacity[0.2], {rbLenColor[Norm[#]], Point[#]} & /@ pts},
     {rbNoiseColor[k], AbsolutePointSize[6], Point[rbFront[Mean[pts]]]}}],
   ViewPoint -> {2.2, -2.4, 1.2}, SphericalRegion -> True, ImageSize -> 84, PlotLabel -> Style[Row[{"m = ", m}], 10, FontFamily -> "Helvetica"]]];
(* the sequence sphere at left; beside it the end points of four lengths over the survival plot *)
rbView[d_, k_] := Grid[{{rbSlot, Column[{
      Style[Row[{k, ": where the runs end"}], 11, FontFamily -> "Helvetica"],
      Row[{Grid[{rbEndSphere[d, k, #] & /@ rbCutMs}, Spacings -> 0.2], Spacer[4],
        BarLegend[{rbLenColor, {0, 1}}, LegendLabel -> Style["length of the\nBloch vector", 9, FontFamily -> "Helvetica"], LegendMarkerSize -> 72, LabelStyle -> {8, FontFamily -> "Helvetica"}]}],
      Labeled[Legended[Show[rbSurvival[d], ImageSize -> 270, AspectRatio -> 0.41],
        Placed[LineLegend[Join[rbNoiseColor /@ rbKeys, Directive[#, Dashed] & /@ (rbNoiseColor /@ rbKeys)],
          Join[rbKeys, Row[{#, " floor ", TraditionalForm[rbFloors[#]]}] & /@ rbKeys], LegendMarkers -> {{"\[FilledCircle]", 8}, {"\[FilledSquare]", 8}, None, None},
          LegendLayout -> "Column", LabelStyle -> {9, FontFamily -> "Helvetica"}], Right]], Style["mean of 200 sequences", 11, FontFamily -> "Helvetica", LineBreakWithin -> False], Top]},
     Alignment -> Center, Spacings -> 0.5]}}, Spacings -> {1, 0}, Alignment -> Center];
(* the empty Bloch sphere for the small end-point spheres *)
rbBaseSmall = blochSphere;
(* every panel, computed once for the three noise strengths and both noises *)
rbViews = Association[Flatten[Table[With[{d = rbData[γ]}, ({γ, #} -> rbView[d, #]) & /@ {"damping", "over-rotation"}], {γ, {1/10, 1/5, 1/2}}]]];
(* every animation path, for the same choices *)
rbFilms = Association[Flatten[Table[{γ, #} -> rbFilmPath[rbNoises[γ][#]] & /@ {"damping", "over-rotation"}, {γ, {1/10, 1/5, 1/2}}]]];
(* the empty Bloch sphere for the animation *)
rbBase = blochSphere;
(* play runs the sequence on the left sphere and redraws only that sphere; a new noise strength or noise starts it again from |0> *)
With[{rbViews = rbViews, rbFilms = rbFilms, rbBase = rbBase},
 Manipulate[rbViews[{rbγ, rbK}] /. rbSlot -> Dynamic[rbFilmFrame[rbBase, rbFilms[{rbγ, rbK}], rbT]],
  Grid[{{Control[{{rbγ, 1/5, "noise strength γ"}, {1/10, 1/5, 1/2}, SetterBar, TrackingFunction -> ((rbγ = #; rbT = 0) &)}],
     Control[{{rbK, "damping", "noise"}, {"damping", "over-rotation"}, SetterBar, TrackingFunction -> ((rbK = #; rbT = 0) &)}],
     Control[{{rbT, 1, "play"}, 0, 1, Animator, AnimationRunning -> False, AnimationRate -> 0.12, AnimationRepetitions -> 1}]}}, Spacings -> 4],
  SaveDefinitions -> True]]
```

Averaging over random Clifford gates keeps only $\operatorname{Tr}M$ of the noise, so damping and an over-rotation of equal fidelity give the same decay $p^m$. The runs behind that mean differ. Damping pulls every run toward $|0\rangle$ and they stay together; the over-rotation keeps each run pure, the random gates turn it about random axes, and the runs spread far apart while only their average decays. The floors differ too, but in an experiment the floor also absorbs preparation and readout errors, so it is not used to diagnose the noise. The decay rate cannot tell a coherent error from a random one; the spread between sequences can.

## Dephasing: GHZ gains nothing, squeezing a bounded factor

A frequency $\omega$ is written on $n$ qubits, each dephasing independently at rate $\gamma$, by Ramsey runs of length $t$ repeated over a total time $T$. Without noise a GHZ probe has quantum Fisher information $F_Q=n^2t^2$, against $F_Q=nt^2$ for the product probe $|+\rangle^{\otimes n}$; $F_Q$ sets the best precision any measurement can reach, $\mathit{\delta\omega}\ge1/\sqrt{\nu F_Q}$ for $\nu$ runs. Does the GHZ advantage survive once $t$ is chosen optimally?

The three probes compared below are the product state $|+\rangle^{\otimes n}$, the GHZ state $(|0\cdots0\rangle+|1\cdots1\rangle)/\sqrt2$, and a spin-squeezed state, $|+\rangle^{\otimes n}$ twisted by $e^{-i\mu J_z^2/2}$ with $J_z=\frac12\sum_kZ_k$ and $\mu$ chosen for the least spin noise, then turned about $J_x$ so that this least noise lies along $J_y$, the direction in which the phase moves its mean spin. Each is drawn for $n=10$ as the Wigner function $W(\theta,\phi)$ of the collective spin over the directions it can point, with $|0\cdots0\rangle$ at the north pole and $|1\cdots1\rangle$ at the south pole; the phase $\omega t$ turns every map sideways:

```wl
(* n = 10 qubits as one spin j = n/2, with its m values from j down to -j *)
dgzWn = 10; dgzJ = dgzWn/2; dgzM = Range[dgzJ, -dgzJ, -1];
(* the spin matrices J_x, J_y, J_z for spin j *)
dgzJs = N[QuantumOperator[#[dgzJ]]["MatrixRepresentation"]] & /@ {"JX", "JY", "JZ"};
(* every qubit along +x, the coherent spin state, as amplitudes over m *)
dgzCoherent = N[Sqrt[Binomial[dgzWn, Range[0, dgzWn]]]/2^(dgzWn/2)];
(* the same state after the one-axis twist e^(-i μ J_z^2/2) *)
dgzTwisted[μ_] := Exp[-I μ/2 dgzM^2] dgzCoherent;
(* Wineland parameter: n times the least spin variance across the mean spin, over the mean spin squared *)
dgzXi2[μ_?NumericQ] := With[{ev = Function[op, Re[Conjugate[#] . op . #]] &[dgzTwisted[μ]]},
   dgzWn Min[Eigenvalues[Outer[ev[(#1 . #2 + #2 . #1)/2] - ev[#1] ev[#2] &, dgzJs[[2 ;;]], dgzJs[[2 ;;]], 1]]]/ev[dgzJs[[1]]]^2];
(* the twisted state turned about J_x until its spin noise along J_y, the direction a phase moves the mean spin, is least *)
dgzVarY[v_, a_?NumericQ] := Re[Conjugate[#] . dgzJs[[2]] . dgzJs[[2]] . #] &[MatrixExp[-I a Normal[dgzJs[[1]]], v]];
(* the spin-squeezed probe for n = 10: the twist with the least Wineland parameter, then turned to the least J_y noise *)
(* the twist e^(-i μ m^2/2) and μ -> 2π - μ give conjugate states with the same spin noise, so 0 < μ <= π covers every twist *)
dgzSqueezed10 = With[{v = dgzTwisted[\[FormalMu] /. Last[NMinimize[{dgzXi2[\[FormalMu]], 0 < \[FormalMu] <= Pi}, \[FormalMu]]]]},
   MatrixExp[-I (\[FormalA] /. Last[NMinimize[{dgzVarY[v, \[FormalA]], -Pi/2 <= \[FormalA] <= Pi/2}, \[FormalA]]]) Normal[dgzJs[[1]]], v]];
(* the three probes: product, spin-squeezed, and GHZ = (|j, j> + |j, -j>)/√2 *)
dgzProbes = {dgzCoherent, dgzSqueezed10, N[(UnitVector[dgzWn + 1, 1] + UnitVector[dgzWn + 1, dgzWn + 1])/Sqrt[2]]};
(* their names *)
dgzProbeNames = {"product", "spin\[Hyphen]squeezed", "GHZ"};
(* the spherical-tensor operators T_kq in QF's J_z basis (index 1 is m = -j), and the state's coefficients in that operator basis from QuantumPhaseSpaceTransform *)
dgzT[k_, q_] := SparseArray[{mi_, mj_} /; mj == mi - q :> With[{m1 = mi - dgzJ - 1}, (-1)^(dgzJ - m1) Sqrt[2 k + 1] ThreeJSymbol[{dgzJ, -m1}, {k, q}, {dgzJ, m1 - q}]], {dgzWn + 1, dgzWn + 1}];
(* all (k, q) with 0 <= k <= n and -k <= q <= k *)
dgzKQ = Catenate[Table[{k, q}, {k, 0, dgzWn}, {q, -k, k}]];
(* the operators T_kq as a QF basis *)
dgzTBasis = QuantumBasis[N[dgzT @@@ dgzKQ]];
(* the probes are listed from m = j down; QF's J_z basis runs from m = -j up *)
dgzQF[v_?VectorQ] := QuantumState[Reverse[v], QuantumBasis["JZ"[dgzJ]]];
dgzQF[ρ_?MatrixQ] := QuantumState[Reverse[Reverse /@ ρ], QuantumBasis["JZ"[dgzJ]]];
(* the θ and φ grid on the sphere *)
dgzTh = Range[0, Pi, Pi/60]; dgzPh = Range[-Pi, Pi, Pi/60];
(* W(θ, φ) = sqrt(2/π) Re Σ c_kq Y_kq(θ, φ), with Y_kq(θ, φ) = Y_kq(θ, 0) e^(i q φ): one θ table and one φ table serve every map *)
dgzYθ = Developer`ToPackedArray[N[Outer[SphericalHarmonicY[#2[[1]], #2[[2]], #1, 0] &, dgzTh, dgzKQ, 1]]];
dgzEφ = Developer`ToPackedArray[N[Exp[I Outer[Times, dgzKQ[[All, 2]], dgzPh]]]];
(* W(θ, φ) on that grid for a QF state *)
dgzGrid[qs_] := Sqrt[2/Pi] Re[dgzYθ . (Normal[QuantumPhaseSpaceTransform[qs, dgzTBasis]["StateVector"]] dgzEφ)];
(* W of each probe *)
dgzGrids = dgzGrid[dgzQF[#]] & /@ dgzProbes;
(* where W turns negative: the line W = -1% of its largest size, so rounding ripples near zero draw nothing *)
dgzZero[g_] := Cases[Normal[ListContourPlot[Transpose[g], DataRange -> {{0, Pi}, {-Pi, Pi}}, Contours -> {-0.01 Max[Abs[g]]}, ContourShading -> None, ContourStyle -> Black]],
   Line[p_] :> Line[GeoPosition[{90 - #[[1]] 180/Pi, #[[2]] 180/Pi} & /@ p]], Infinity];
(* color: W divided by s, the largest |W| of the undephased state, on one scale from -1 to 1 shared by every map *)
(* the Rainbow index runs as the signed square root of W/s, so the weak negative lobes, a few percent of the peak, still show blue *)
dgzColor[x_] := ColorData["Rainbow"][(Sign[x] Sqrt[Abs[Clip[x, {-1, 1}]]] + 1)/2];
(* a map scaled by its own largest |W| *)
dgzMap[g_] := dgzMap[g, Max[Abs[g]]];
(* the grid's points as latitude and longitude in degrees, in the order of Flatten[g] *)
dgzPos = GeoPosition[Catenate[Outer[{90 - #1 180/Pi, #2 180/Pi} &, dgzTh, dgzPh]]];
(* the Hammer map of W on the sphere, colored on scale s, with the line where W turns negative *)
dgzMap[g_, s_, size_ : 205] := GeoDensityPlot[dgzPos -> Flatten[g],
    GeoProjection -> "Hammer", GeoBackground -> None, OpacityFunction -> None, GeoGridLines -> Automatic, GeoGridLinesStyle -> Directive[GrayLevel[0.85], AbsoluteThickness[0.4]],
    ColorFunction -> (dgzColor[#/s] &), ColorFunctionScaling -> False, PlotRange -> All,
    Epilog -> {{GrayLevel[0.85], AbsoluteThickness[0.4], Line[GeoPosition[Table[{lat, #}, {lat, -90, 90, 1}]]] & /@ {-179.999, 179.999}}, {GrayLevel[0.25], AbsoluteThickness[0.6], dgzZero[g]}}, ImageSize -> size];
(* each probe's largest |W|, the scale for its dephased maps *)
dgzScale = Max[Abs[#]] & /@ dgzGrids;
(* the color bar and the note on the dark line *)
dgzLegend = Row[{BarLegend[{dgzColor, {-1, 1}}, LegendLabel -> Style["W, in units of the undephased state's largest |W|", 11, FontFamily -> "Helvetica"], LegendLayout -> "Row", LegendMarkerSize -> 260, LabelStyle -> {10, FontFamily -> "Helvetica"}],
    Spacer[20], Style["dark line: where W turns negative", 11, FontFamily -> "Helvetica"]}, Alignment -> Center];
(* the three probes' Wigner maps side by side *)
Legended[Grid[{Style[#, 13, Bold, FontFamily -> "Helvetica"] & /@ dgzProbeNames, dgzMap /@ dgzGrids}, Spacings -> {1, 0.5}],
 Placed[dgzLegend, Below]]
```

With $\hbar=1$ and $\mathcal D[\hat c]\rho=\hat c\rho\hat c^\dagger-\frac12\{\hat c^\dagger\hat c,\rho\}$, each run evolves under

$$
\dot\rho=-i\left[\frac\omega2\sum_{k=1}^nZ_k,\rho\right]+\gamma\sum_{k=1}^n\mathcal D[Z_k]\rho ,
$$

which damps each qubit's coherence as $e^{-2\gamma t}$. The $T/t$ runs carry information $(T/t)\,F_Q(t)$, with $F_Q=2\sum_{\lambda_i+\lambda_j>0}|\langle i|\partial_\omega\rho|j\rangle|^2/(\lambda_i+\lambda_j)$ over the eigenpairs $(\lambda_i,|i\rangle)$ of $\rho(t)$; the noise commutes with the phase, so $F_Q$ does not depend on $\omega$ and is taken at $\omega=0$.

The GHZ coherence decays as $e^{-2n\gamma t}$, so $F_Q^\mathrm{GHZ}=n^2t^2e^{-4n\gamma t}$ and $F_Q^\mathrm{product}=nt^2e^{-4\gamma t}$, and the best run lengths $t=1/(4n\gamma)$ and $t=1/(4\gamma)$ give

$$
\max_t\frac{F_Q^\mathrm{GHZ}}{t}=\max_t\frac{F_Q^\mathrm{product}}{t}=\frac{n}{4e\gamma}.
$$

Under the phase and the dephasing a GHZ state stays within $|0\cdots0\rangle$ and $|1\cdots1\rangle$, where it acts as one qubit with $\omega$ and $\gamma$ both multiplied by $n$, while the product probe is $n$ independent qubits. So $F_Q$ comes for symbolic $n$ from one evolved qubit, and is checked at $n=3$ against the full three-qubit evolution:

```wl
(* one qubit from |+>, phase ωt from H = ω/2 Z, dephased through Z at rate g: its exact density matrix at time t *)
dgzRho1[w_, g_] := Simplify[Normal[QuantumEvolve[w/2 QuantumOperator["Z"], {QuantumOperator["Z"]} -> {g}, QuantumState["+"], t]["DensityMatrix"]], g > 0 && n > 0];
(* the quantum Fisher information for ω at ω = 0, from the eigenvalues and eigenvectors of ρ *)
dgzQFI[ρ_] := With[{es = Eigensystem[ρ /. ω -> 0]}, {λ = First[es], V = Orthogonalize[Last[es]]}, {M = Conjugate[V] . (D[ρ, ω] /. ω -> 0) . Transpose[V]},
   Simplify[2 Total[MapThread[If[PossibleZeroQ[#2], 0, Abs[#1]^2/#2] &, {M, Outer[Plus, λ, λ]}, 2], 2], γ > 0 && t > 0 && n > 0]];
(* F_Q for GHZ of n qubits (one qubit with nω and nγ) and for n product qubits *)
dgzAny = {dgzQFI[dgzRho1[n ω, n γ]], n dgzQFI[dgzRho1[ω, γ]]};
(* for each, the run length t that maximizes F_Q/t, and that maximum *)
dgzBest = Function[f, With[{t0 = t /. First[Solve[D[f/t, t] == 0 && t > 0, t, Reals] /. C[_] -> 0]}, {Simplify[f/t /. t -> t0, γ > 0 && n > 0], Refine[t0, γ > 0 && n > 0]}]] /@ dgzAny;
(* check: GHZ and product reach the same largest F_Q/t *)
Enclose[ConfirmAssert[Simplify[dgzBest[[1, 1]]/dgzBest[[2, 1]], γ > 0 && n > 0] === 1], Abort[] &];
(* the one-qubit reduction of GHZ against the full evolution of three qubits *)
dgzRho3 = Normal[QuantumEvolve[ω/2 Total[QuantumOperator["Z", {#}] & /@ Range[3]], (QuantumOperator["Z", {#}] & /@ Range[3]) -> {γ, γ, γ}, QuantumState["GHZ"[3]], t]["DensityMatrix"]];
(* check: three qubits evolved in full give the GHZ formula at n = 3 *)
Enclose[ConfirmAssert[Simplify[dgzQFI[dgzRho3] - (First[dgzAny] /. n -> 3), γ > 0 && t > 0] === 0], Abort[] &];
(* the table: F_Q, best run length and largest F_Q/t for each probe *)
Grid[Prepend[MapThread[{#1, TraditionalForm[Simplify[#2, γ > 0 && n > 0 && t > 0]], TraditionalForm[#3[[2]]], TraditionalForm[#3[[1]]]} &,
    {{"GHZ", "product"}, dgzAny, dgzBest}], Style[#, Bold] & /@ {"probe", Row[{"quantum Fisher information ", Subscript["F", "Q"]}], "best run length t", Row[{"largest ", Subscript["F", "Q"], "/t"}]}],
  Alignment -> Left, Spacings -> {2.5, 1}, Dividers -> {None, {2 -> True}}, BaseStyle -> 14]
```

The same rates against the run length: $F_Q/(nt)$, the information per qubit per unit time, for $n=2,10,100$, with markers at the best run lengths of GHZ and the product probe. The spin‑squeezed probe has no closed form, so its $F_Q$ is computed exactly at $n=10$ from the full dephased state of all ten qubits. The dotted curve is the large‑$n$ bound for any state, $F_Q\le n\,t^2e^{-4\gamma t}/(1-e^{-4\gamma t})$ (Escher et al. 2011; Demkowicz‑Dobrzański et al. 2012); rates are in units of $\gamma$:

```wl
(* the GHZ sizes plotted *)
dgzNs = {2, 10, 100};
(* the large-n limit on F_Q/(n t) for any state *)
dgzLimit = t Exp[-4 γ t]/(1 - Exp[-4 γ t]);
(* the run lengths plotted, with γ = 1 *)
dgzTRange = {10^-4, 3};
(* the n = 10 squeezed probe exactly: each pair of bit strings dephased by e^(-2 γ t) per differing bit, F_Q for the generator J_z *)
dgzBits = DigitCount[Range[0, 2^dgzWn - 1], 2, 1];
(* the Dicke states |j, m> as vectors over the 2^n bit strings *)
dgzDicke = Table[N[Boole[# == i] & /@ dgzBits]/Sqrt[Binomial[dgzWn, i]], {i, 0, dgzWn}];
(* dephasing acts on every qubit alike, so it keeps total spin: the state splits into one block per spin j = n/2 - k, the same block in each of its
   C(n, k) - C(n, k - 1) copies. One copy of each: its top state (no lowering leaves k ones), lowered by J_- one m at a time *)
(* the lowering operator J_- on the 2^n amplitudes *)
dgzLower = SparseArray[Catenate[Table[If[BitGet[a, i] == 0, {a + 2^i + 1, a + 1} -> 1., Nothing], {a, 0, 2^dgzWn - 1}, {i, 0, dgzWn - 1}]], {2^dgzWn, 2^dgzWn}];
(* one copy of each spin block: its states from the top m down *)
dgzMultiplets = Table[With[{at = Flatten[Position[dgzBits, k]]}, NestList[Normalize[dgzLower . #] &,
     Normal[SparseArray[Thread[at -> If[k == 0, {1.}, First[Orthogonalize[NullSpace[Normal[Transpose[dgzLower][[Flatten[Position[dgzBits, k - 1]], at]]]]]]]], 2^dgzWn]], dgzWn - 2 k]], {k, 0, dgzWn/2}];
(* the block of each spin for amplitudes ψ after dephasing for γt: one 2x2 factor per qubit multiplies each coherence *)
dgzBlocks[ψ_, gt_] := With[{K = KroneckerProduct @@ ConstantArray[{{1., N[Exp[-2 gt]]}, {N[Exp[-2 gt]], 1.}}, dgzWn]},
   (#/2 + ConjugateTranspose[#]/2) &[# . K . ConjugateTranspose[#]] & /@ (Transpose[Transpose[#] ψ] & /@ dgzMultiplets)];
(* F_Q of one block with J_z = diag(j, ..., -j), weighted by its copies *)
dgzBlockQFI[ρ_] := With[{es = Eigensystem[ρ], m = Range[(Length[ρ] - 1)/2, -(Length[ρ] - 1)/2, -1]}, With[{λ = Re[First[es]], v = Last[es]},
    With[{s = Outer[Plus, λ, λ], keep = UnitStep[Outer[Plus, λ, λ] - 10^-12]}, 2 Total[keep Outer[Subtract, λ, λ]^2/(s + 1 - keep) Abs[Conjugate[v] . (m Transpose[v])]^2, 2]]]];
(* F_Q of the whole state: each block's F_Q times its number of copies *)
dgzExactQFI[ψ_, gt_] := (Binomial[dgzWn, #] - Binomial[dgzWn, # - 1] & /@ Range[0, dgzWn/2]) . (dgzBlockQFI /@ dgzBlocks[ψ, gt]);
(* F_Q/(n t) on a grid of log t, eight points a decade across the plotted run lengths, joined by interpolation; γ = 1 *)
dgzSq10 = Interpolation[With[{ψ = Transpose[dgzDicke] . dgzSqueezed10}, {Log[#], dgzExactQFI[ψ, #] #/dgzWn} & /@ N[10^Range[Log10[First[dgzTRange]], Log10[Last[dgzTRange]] + 1/8, 1/8]]]];
(* the best run lengths and the peak, from the closed forms above, with γ = 1 *)
dgzPeak = Simplify[dgzBest[[1, 1]]/n /. γ -> 1];
dgzTBest = {dgzBest[[1, 2]], dgzBest[[2, 2]]} /. γ -> 1;
(* F_Q/(n t) against run length: GHZ at three sizes, product, the squeezed probe and the large-n limit, with each best run length marked *)
LogLinearPlot[Evaluate[Join[(First[dgzAny]/(n t) /. {γ -> 1, n -> #}) & /@ dgzNs, {Last[dgzAny]/(n t) /. γ -> 1},
    {dgzSq10[Log[t]]}, {dgzLimit /. γ -> 1}]], Evaluate[Prepend[dgzTRange, t]],
  PlotRange -> {0, 1.08 Limit[dgzLimit /. γ -> 1, t -> 0]}, PlotStyle -> Join[Directive[ColorData[97][1], AbsoluteThickness[2], #] & /@ {DotDashed, Dashed, {}}, {Directive[GrayLevel[0.45], AbsoluteThickness[2.5]]},
    {Directive[ColorData[97][2], AbsoluteThickness[2]]}, {Directive[Black, AbsoluteThickness[1], Dotted]}], Frame -> True,
  FrameLabel -> {"γ t", Row[{"γ ", Subscript["F", "Q"], "/(n t)"}]}, GridLines -> {None, {{dgzPeak, Directive[GrayLevel[0.3], Dashed]}}},
  Epilog -> {PointSize[0.014], ColorData[97][1], Point[{Log[First[dgzTBest] /. n -> #], dgzPeak}] & /@ dgzNs, GrayLevel[0.45], Point[{Log[Last[dgzTBest]], dgzPeak}],
    Black, Text[Style[TraditionalForm[dgzPeak], 12], {Log[2.5], dgzPeak}, {0, -1.2}]},
  PlotLegends -> Placed[Join[Row[{"GHZ, n = ", #}] & /@ dgzNs, {"product, any n", "spin\[Hyphen]squeezed, n = 10", "limit for any state, large n"}], {{0.02, 0.89}, {0, 1}}], ImageSize -> 620]
```

Divided by $n$, the product curve is the same for every $n$, and every GHZ curve reaches the same peak, at a run $n$ times shorter: GHZ picks up the phase $n$ times faster and loses its coherence $n$ times faster, and at the best run length the two cancel. The squeezed probe beats the product probe but stays under the dotted bound, which lies a factor $e$ above the product peak. Under independent dephasing, entanglement buys at most a fixed factor, never the $n$ of the noiseless case.

The Wigner maps show the same thing. GHZ owes its $n$-fold sensitivity to its $n$ stripes along the equator, which a small turn already moves, and dephasing erases those stripes $n$ times faster than it fades the product spot: at its best run length GHZ keeps the fraction $e^{-1/2}$ of its stripe contrast, the same fraction of its coherence each product qubit keeps at its own best run length. The maps show the part of each state that stays symmetric under exchanging qubits, all of GHZ but only part of the dephased product and squeezed states:

```wl
(* the dephased state of the probe with Dicke amplitudes v, projected back onto the Dicke states: its spin-n/2 block *)
dgzDephased[v_, gt_] := First[dgzBlocks[Transpose[dgzDicke] . v, gt]];
(* four dephasing times: none, best for GHZ, 1/10, best for product *)
dgzTimes = {0, First[dgzTBest] /. n -> dgzWn, 1/10, Last[dgzTBest]};
(* the Wigner map of each probe at each time, on its undephased scale *)
Legended[Grid[Join[{Prepend[Style[#, 10, FontFamily -> "Helvetica"] & /@ MapThread[Row[{Style["γt", Italic], " = ", #1, #2}] &, {dgzTimes, {"", ", best for GHZ", "", ", best for product"}}], ""]},
    MapThread[Function[{name, v, s}, Prepend[dgzMap[dgzGrid[dgzQF[dgzDephased[v, #]]], s, 138] & /@ dgzTimes, Style[name, 10, Bold, FontFamily -> "Helvetica"]]],
     {dgzProbeNames, dgzProbes, dgzScale}]], Spacings -> {0.4, 0.4}, Alignment -> Center], Placed[dgzLegend, Below]]
```

## QAOA on MaxCut: the exact landscape on graphs with a thousand vertices

Color the $n$ vertices of a graph with two colors so that as many edges as possible join different colors. QAOA with $p$ layers prepares a state that depends on $2p$ parameters, $\gamma_k$ for the cost unitary and $\theta_k$ for the mixer in each layer $k$, and is judged by $\langle \hat H_C\rangle$, the mean value of the cost Hamiltonian $\hat H_C$, which counts the cut edges. For how large a graph, and how many layers, can $\langle \hat H_C\rangle$ be written exactly as a formula in all $2p$ parameters?

On the Petersen graph, ten vertices each joined to three others, `FindMaximumCut` gives the best coloring (right); switching one of its vertices to the other color gives a cut that falls one edge short (left). Edges that join different colors, the cut edges, are drawn solid; edges that join equal colors are dashed:

```wl
(* the Petersen graph *)
qaoaPetersen = PetersenGraph[];
(* its maximum cut *)
qaoaPetersenCut = FindMaximumCut[qaoaPetersen];
(* the edges cut when the vertices in blue are on one side *)
qaoaJoins[blue_] := Select[EdgeList[qaoaPetersen], Xor @@ (MemberQ[blue, #] & /@ List @@ #) &];
(* the switch of one vertex that loses the fewest cut edges *)
qaoaNearMiss = With[{best = First[Last[qaoaPetersenCut]]},
   First[MaximalBy[If[MemberQ[best, #], DeleteCases[best, #], Append[best, #]] & /@ VertexList[qaoaPetersen], Length[qaoaJoins[#]] &]]];
(* the graph colored by side, cut edges solid and the others dashed, with the count of cut edges *)
qaoaPanel[blue_, title_] := With[{cut = qaoaJoins[blue]}, Labeled[Graph[qaoaPetersen, VertexSize -> 0.32,
     VertexStyle -> (# -> If[MemberQ[blue, #], ColorData[97][1], ColorData[97][2]] & /@ VertexList[qaoaPetersen]),
     EdgeStyle -> (# -> If[MemberQ[cut, #], Directive[GrayLevel[0.15], AbsoluteThickness[3.5]], Directive[GrayLevel[0.75], Dashed, AbsoluteThickness[1.5]]] & /@ EdgeList[qaoaPetersen]),
     ImageSize -> 300],
    Style[Row[{title, ": ", Length[cut], " of ", EdgeCount[qaoaPetersen], " edges cut"}], 14, FontFamily -> "Helvetica", LineBreakWithin -> False], Top]];
(* a cut one vertex away from the maximum, beside the maximum cut *)
Grid[{{qaoaPanel[qaoaNearMiss, "a cut"], qaoaPanel[First[Last[qaoaPetersenCut]], "maximum cut"]}}, Spacings -> 5]
```

With $Z_i$ and $X_i$ the Pauli operators on vertex $i$, the cost Hamiltonian, the $p$-layer state and its mean value are

$$
\hat H_C=\sum_{(i,j)\in\mathcal E}\frac{1-Z_iZ_j}{2},\qquad |\psi_p\rangle=U_X(\theta_p)U_C(\gamma_p)\cdots U_X(\theta_1)U_C(\gamma_1)\,|+\rangle^{\otimes n},\qquad \langle \hat H_C\rangle=\sum_{(i,j)\in\mathcal E}\frac{1-\langle\psi_p|Z_iZ_j|\psi_p\rangle}{2},
$$

with $\mathcal E$ the edge set, $U_C(\gamma)=\prod_{(i,j)\in\mathcal E}e^{-i\gamma Z_iZ_j/2}$ and $U_X(\theta)=\prod_i e^{-i\theta X_i/2}$. Each term, $(1-\langle Z_iZ_j\rangle)/2$, is the probability that the edge $(i,j)$ is cut.

Each mean value $\langle\psi_p|Z_1Z_2|\psi_p\rangle$ is itself a circuit: prepare $|\psi_p\rangle$ from $|0\rangle^{\otimes n}$, the Hadamards turning it into $|+\rangle^{\otimes n}$, apply $Z_1Z_2$, run the preparation backward with every gate inverted, and close on $\langle 0|^{\otimes n}$. The drawing takes one edge of the Petersen graph (red, above), numbers its ends 1 and 2 and the other vertices by distance from it, and draws that circuit with one wire per vertex; $Z_1Z_2$ is the red block inside $\hat H_C$, the one term of the sum this circuit computes. Under "full circuit" every gate is drawn alike. Under "light cone" a gate is grey when it cancels against its own inverse on the other side of $Z_1Z_2$, and purple when it does not:

```wl
(* the light cone is shown on the Petersen graph *)
qaoaMvGraph = qaoaPetersen;
(* the edge whose term Z1Z2 is followed *)
qaoaMvEdge = List @@ First[EdgeList[qaoaMvGraph]];
(* each vertex's distance from the nearer end of edge e *)
qaoaEdgeDist[g_, e_] := AssociationThread[VertexList[g], MapThread[Min, GraphDistance[g, #] & /@ e]];
(* the light cone of edge e at p layers: vertices within p steps, and the edges with an end less than p steps away *)
qaoaCone[g_, e_, p_] := With[{b = NeighborhoodGraph[g, e, p]}, With[{d = qaoaEdgeDist[b, e]}, Graph[VertexList[b], Select[EdgeList[b], Min[d /@ List @@ #] < p &]]]];
(* each vertex's distance from that edge *)
qaoaMvDist = qaoaEdgeDist[qaoaMvGraph, qaoaMvEdge];
(* wires numbered by distance from the edge; its ends are 1 and 2 *)
qaoaMvWire = AssociationThread[SortBy[VertexList[qaoaMvGraph], {qaoaMvDist, Identity}], Range[VertexCount[qaoaMvGraph]]];
(* a gate in layer k (the Hadamards are layer 0) reaches Z1Z2 when its vertex, or the nearer end of its edge, is at most p - k steps away *)
qaoaReachQ[d_, k_, p_] := d <= p - k;
(* tag a gate as reaching Z1Z2 or not *)
qaoaMvTag[d_, k_, p_, l_] := If[qaoaReachQ[d, k, p], qaoaMvIn[l], qaoaMvOut[l]];
(* the circuit as layers: Hadamards, then for each k the ZZ rotations γ_k on the edges and the X rotations θ_k on the vertices, each gate tagged *)
qaoaMvBlocks[p_] := Prepend[Catenate[Table[{
      QuantumOperator["R"[Subscript[γ, k], "ZZ"], qaoaMvWire /@ List @@ #, "Label" -> qaoaMvTag[Min[qaoaMvDist /@ List @@ #], k, p, Subscript["γ", k]]] & /@ SortBy[EdgeList[qaoaMvGraph], Min[qaoaMvDist /@ List @@ #] &],
      QuantumOperator["RX"[Subscript[θ, k]], {qaoaMvWire[#]}, "Label" -> qaoaMvTag[qaoaMvDist[#], k, p, Subscript["θ", k]]] & /@ Keys[qaoaMvWire]}, {k, p}]],
   QuantumOperator["H", {qaoaMvWire[#]}, "Label" -> qaoaMvTag[qaoaMvDist[#], 0, p, "H"]] & /@ Keys[qaoaMvWire]];
(* the all-zero state *)
qaoaMvKet = QuantumState[StringJoin[ConstantArray["0", VertexCount[qaoaMvGraph]]]];
(* <psi| H_C |psi>: the ket circuit, H_C, then the dagger of the ket circuit *)
qaoaMvOps[p_] := With[{ket = Flatten[Riffle[qaoaMvBlocks[p], "Barrier"]]}, Flatten[{qaoaMvKet, ket,
     {"Barrier", QuantumOperator["I", Range[VertexCount[qaoaMvGraph]], "Label" -> "HC"], "Barrier"},
     QuantumCircuitOperator[ket]["Dagger"]["Elements"], qaoaMvKet["Dagger"]}]];
(* drawing colors *)
qaoaMvPurple = RGBColor[0.55, 0.45, 0.85]; qaoaMvPurpleEdge = RGBColor[0.4, 0.3, 0.7]; qaoaMvRed = RGBColor[0.9, 0.35, 0.2];
(* H_C spans every wire; its term Z1Z2 is drawn inside it on wires 1 and 2 *)
(* the label Z1Z2 is written only where the block is tall enough to hold it *)
qaoaMvHC[text_][center_, label_, xs_, ys_, gateFunction_, ___] := {gateFunction[label],
   {qaoaMvRed, EdgeForm[RGBColor[0.7, 0.2, 0.1]], Rectangle[{Min[xs] - 0.3, ys[[2]] - 0.3}, {Max[xs] + 0.3, ys[[1]] + 0.3}, RoundingRadius -> 0.1]},
   If[text, Rotate[Text[Style[Row[{Subscript["Z", 1], Subscript["Z", 2]}], White, 11], {Mean[xs], Mean[ys[[;; 2]]]}], -Pi/2], {}]};
(* "full circuit" draws every gate alike; "light cone" colours the gates that reach Z1Z2 and greys the ones that cancel *)
qaoaMvGateStyle[True] = {qaoaMvPurple, qaoaMvPurpleEdge, GrayLevel[0.95], GrayLevel[0.75], GrayLevel[0.5]};
qaoaMvGateStyle[False] = {RGBColor[0.9, 0.92, 0.97], GrayLevel[0.45], RGBColor[0.9, 0.92, 0.97], GrayLevel[0.45], Black};
(* the circuit diagram for p layers, plain or with the light cone colored *)
qaoaMvDiagram[p_, cone_] := With[{s = qaoaMvGateStyle[cone], fin = If[cone, Identity, Style[#, Black] &]},
   QuantumCircuitOperator[qaoaMvOps[p]]["Diagram", "WireLabels" -> None, "ShowGateLabels" -> p == 1, "GateShapeFunction" -> {"HC" -> qaoaMvHC[p == 1]},
    "GateLabels" -> {qaoaMvIn[x_] :> fin[x], qaoaMvOut[x_] :> Style[x, s[[5]]], SuperDagger[qaoaMvIn[x_]] :> fin[SuperDagger[x]],
      SuperDagger[qaoaMvOut[x_]] :> Style[SuperDagger[x], s[[5]]], "HC" -> Style[Subscript["H", "C"], RGBColor[0.7, 0.3, 0.2]]},
    "GateBackgroundStyle" -> {qaoaMvIn[_] | SuperDagger[qaoaMvIn[_]] -> s[[1]], qaoaMvOut[_] | SuperDagger[qaoaMvOut[_]] -> s[[3]], "HC" -> RGBColor[1, 0.93, 0.9]},
    "GateBoundaryStyle" -> {qaoaMvIn[_] | SuperDagger[qaoaMvIn[_]] -> s[[2]], qaoaMvOut[_] | SuperDagger[qaoaMvOut[_]] -> s[[4]], "HC" -> RGBColor[0.9, 0.6, 0.5]},
    ImageSize -> 580] //. EventHandler[\[FormalG]_, ___] :> \[FormalG]];
(* the graph beside it: the edge in red and, in the light-cone view, its cone in purple *)
qaoaMvGraphPic[p_, cone_] := With[{c = If[cone, qaoaCone[qaoaMvGraph, qaoaMvEdge, p], Graph[{}]]}, Graph[qaoaMvGraph, VertexSize -> 0.3,
    VertexLabels -> (# -> Placed[Style[qaoaMvWire[#], 9, White, Bold], Center] & /@ VertexList[qaoaMvGraph]),
    VertexStyle -> (# -> Which[VertexQ[c, #], Directive[qaoaMvPurple, EdgeForm[qaoaMvPurpleEdge]], cone, GrayLevel[0.75], True, GrayLevel[0.45]] & /@ VertexList[qaoaMvGraph]),
    EdgeStyle -> (# -> Which[Sort[List @@ #] === Sort[qaoaMvEdge], Directive[qaoaMvRed, AbsoluteThickness[4]], EdgeQ[c, #], Directive[qaoaMvPurpleEdge, AbsoluteThickness[2.2]],
        cone, Directive[GrayLevel[0.8], AbsoluteThickness[1]], True, Directive[GrayLevel[0.45], AbsoluteThickness[1.5]]] & /@ EdgeList[qaoaMvGraph]), ImageSize -> 115]];
(* all four pictures, computed once *)
qaoaMvPanels = AssociationMap[Column[{qaoaMvGraphPic @@ #, qaoaMvDiagram @@ #}, Alignment -> Center, Spacings -> 0.5] &, Tuples[{{1, 2}, {False, True}}]];
(* choose the number of layers and the view *)
With[{qaoaMvPanels = qaoaMvPanels}, Manipulate[qaoaMvPanels[{qaoaMvP, qaoaMvView}],
  Row[{Control[{{qaoaMvP, 1, "layers p"}, {1, 2}, SetterBar}], Spacer[30], Control[{{qaoaMvView, False, "show"}, {False -> "full circuit", True -> "light cone"}, SetterBar}]}]]]
```

In the Heisenberg picture $Z_iZ_j$ is carried backward through the circuit, and each layer widens it by one step along the graph. After $p$ layers only the gates of its light cone touch it: the vertices within $p$ steps of the edge, and the edges with an end less than $p$ steps away. So each term of $\langle \hat H_C\rangle$ depends only on its edge's light cone, not on the rest of the graph. The drawing takes an edge of the Tutte 12-cage (126 vertices, three neighbors each, no cycle shorter than 12), numbers its ends 1 and 2, and numbers the other vertices $3, 4, \ldots$ by distance from it. Right: the graph drawn outward from that edge, the light cone in purple, one ring wider per layer. Left: the full QAOA circuit on the cage, one wire per vertex in that order and a barrier after each layer; a gate is purple when it reaches $Z_1Z_2$ and grey when it cancels, and the purple gates come first in each layer:

```wl
(* the Tutte 12-cage: 126 vertices, each with three neighbors, no cycle shorter than 12 *)
qaoaCage = With[{g = GraphData["Tutte12Cage"]}, Graph[VertexList[g], EdgeList[g]]];
(* one edge of the cage, whose term Z_1 Z_2 is followed *)
qaoaCageEdge = List @@ First[EdgeList[qaoaCage]];
(* each vertex's distance from that edge *)
qaoaCageDist = qaoaEdgeDist[qaoaCage, qaoaCageEdge];
(* wires of the circuit: every vertex of the cage, numbered by distance from the edge; 1 and 2 are the edge's ends *)
qaoaWires = SortBy[VertexList[qaoaCage], {qaoaCageDist, Identity}];
qaoaWireName = AssociationThread[qaoaWires, Range[Length[qaoaWires]]];
(* a gate in layer k (the H column is layer 0) reaches Z_1 Z_2 when its vertex, or the nearer end of its edge, is at most p - k steps away *)
qaoaReach[d_, k_, p_] := If[qaoaReachQ[d, k, p], "in", "out"];
(* each layer of the full circuit, with the gates that reach Z_1 Z_2 first, nearest the edge first, and a barrier after it *)
qaoaLayer[p_, k_] := With[{zz = {Min[qaoaCageDist /@ List @@ #], QuantumOperator["R"[Subscript[γ, k], "ZZ"], qaoaWireName /@ List @@ #, "Label" -> qaoaReach[Min[qaoaCageDist /@ List @@ #], k, p]]} & /@ EdgeList[qaoaCage],
    rx = {qaoaCageDist[#], QuantumOperator["RX"[Subscript[θ, k]], {qaoaWireName[#]}, "Label" -> qaoaReach[qaoaCageDist[#], k, p]]} & /@ qaoaWires},
   Append[Join[Last /@ SortBy[zz, First], Last /@ SortBy[rx, First]], "Barrier"]];
(* the full p-layer circuit: H on every wire, then the p layers *)
qaoaFullOps[p_] := qaoaFullOps[p] = Join[QuantumOperator["H", {qaoaWireName[#]}, "Label" -> qaoaReach[qaoaCageDist[#], 0, p]] & /@ qaoaWires, {"Barrier"}, Catenate[qaoaLayer[p, #] & /@ Range[p]]];
(* its diagram, with the gates that reach Z_1 Z_2 in purple *)
qaoaFullCircuit[p_] := QuantumCircuitOperator[qaoaFullOps[p]][
     "Diagram", "ShowGateLabels" -> False,
     "GateBackgroundStyle" -> {"in" -> RGBColor[0.55, 0.45, 0.85], "out" -> GrayLevel[0.93]},
     "GateBoundaryStyle" -> {"in" -> RGBColor[0.4, 0.3, 0.7], "out" -> GrayLevel[0.8]},
     "WireLabels" -> None,
     ImageSize -> {UpTo[385], UpTo[330]}] //. EventHandler[\[FormalG]_, ___] :> \[FormalG];
(* how many qubits and gates reach Z_1 Z_2 *)
qaoaFullCount[p_] := With[{ops = Select[qaoaFullOps[p], Head[#] === QuantumOperator &]}, Row[{"p = ", p, ": ",
     Count[Values[qaoaCageDist], d_ /; d <= p], " of ", Length[qaoaWires], " qubits, ", Count[ops, o_ /; o["Label"] === "in"], " of ", Length[ops], " gates reach ", Subscript["Z", 1], Subscript["Z", 2]}]];
(* drawn outward from the edge (1, 2), each vertex at its distance from it, cone vertices numbered as the circuit's wires *)
(* each vertex's neighbor one step nearer the edge *)
qaoaCageParent = AssociationMap[Function[v, First[Select[AdjacencyList[qaoaCage, v], qaoaCageDist[#] == qaoaCageDist[v] - 1 &]]], Select[VertexList[qaoaCage], qaoaCageDist[#] > 0 &]];
(* an angular range for each vertex, split evenly among the vertices beyond it *)
qaoaCageRange = With[{kids = GroupBy[Normal[qaoaCageParent], Last -> First]}, Fold[Function[{acc, v}, With[{c = Lookup[kids, v, {}], r = acc[v]},
      Join[acc, AssociationThread[c, Table[r[[1]] + (r[[2]] - r[[1]]) {k - 1, k}/Length[c], {k, Length[c]}]]]]],
    <|First[qaoaCageEdge] -> {Pi/2, 3 Pi/2}, Last[qaoaCageEdge] -> {-Pi/2, Pi/2}|>, SortBy[Select[VertexList[qaoaCage], qaoaCageDist[#] < Max[qaoaCageDist] &], qaoaCageDist]]];
(* the cage drawn outward from the edge, with the light cone at p layers in purple *)
qaoaConeGraph[p_] := With[{c = qaoaCone[qaoaCage, qaoaCageEdge, p], n = qaoaWireName}, Labeled[Graph[qaoaCage,
    VertexCoordinates -> (# -> (qaoaCageDist[#] + 0.6) {Cos[Mean[qaoaCageRange[#]]], Sin[Mean[qaoaCageRange[#]]]} & /@ VertexList[qaoaCage]),
    VertexStyle -> (# -> If[VertexQ[c, #], Directive[RGBColor[0.55, 0.45, 0.85], EdgeForm[RGBColor[0.4, 0.3, 0.7]]], Directive[RGBColor[0.2, 0.35, 0.6], EdgeForm[None]]] & /@ VertexList[qaoaCage]),
    VertexSize -> (# -> If[VertexQ[c, #], {"Scaled", 0.045}, {"Scaled", 0.014}] & /@ VertexList[qaoaCage]),
    VertexLabels -> (# -> Placed[Style[n[#], 7, White, Bold], Center] & /@ VertexList[c]),
    EdgeStyle -> (# -> Which[Sort[List @@ #] === Sort[qaoaCageEdge], Directive[Black, AbsoluteThickness[4]],
        EdgeQ[c, #], Directive[RGBColor[0.4, 0.3, 0.7], AbsoluteThickness[2.2]], True, Directive[GrayLevel[0.8], AbsoluteThickness[0.5]]] & /@ EdgeList[qaoaCage]),
    ImageSize -> 250],
   Style[Row[{"p = ", p, ": ", VertexCount[c], " vertices, ", EdgeCount[c], " edges"}], 11, FontFamily -> "Helvetica"], Top]];
(* circuit and cage side by side for p = 1, 2, 3 *)
qaoaConePanels = AssociationMap[Grid[{{Labeled[qaoaFullCircuit[#], Style[Column[{"the full QAOA circuit on the cage; purple gates reach " <> "Z\:2081Z\:2082", qaoaFullCount[#]}, Alignment -> Center], 11, FontFamily -> "Helvetica", LineBreakWithin -> False], Top],
      qaoaConeGraph[#]}}, Spacings -> 2, Alignment -> Center] &, Range[3]];
(* choose p *)
With[{qaoaConePanels = qaoaConePanels}, Manipulate[qaoaConePanels[qaP], {{qaP, 2, "layers p"}, Range[3], SetterBar}]]
```

Adding the edge terms gives $\langle \hat H_C\rangle$ exactly. Edges whose light cones are the same graph, with the edge in the same place, have the same term, so $\langle \hat H_C\rangle$ is a sum over the different light cones, each term multiplied by the number of edges that have it. The cell writes the result out in full for four graphs, each drawn beside its formula: at one layer the terms can be read off the graph, and at two layers they run to many terms, every one exact:

```wl
(* two light cones give the same edge term when an isomorphism maps edge to edge: tag the edge with a new vertex and a long tail *)
qaoaKey[c_, {u_, v_}] := CanonicalGraph[Graph[Join[VertexList[c], {"w"}, Array["t", VertexCount[c] + 2]],
    Join[EdgeList[c], {"w" <-> u, "w" <-> v, "w" <-> "t"[1]}, Array["t"[#] <-> "t"[# + 1] &, VertexCount[c] + 1]]]];
(* the edges of g grouped by the shape of their light cone at p layers *)
qaoaKinds[g_, p_] := qaoaKinds[g, p] = GatherBy[{qaoaCone[g, #, p], #} & /@ List @@@ EdgeList[g], qaoaKey @@ # &];
(* Heisenberg picture: a Pauli string is vertex -> 1, 2, 3 for X, Y, Z *)
(* Z times X, Y, Z as {phase, product} *)
qaoaMul = <|{3, 1} -> {I, 2}, {3, 2} -> {-I, 1}, {3, 3} -> {1, 0}|>;
(* multiply a Pauli string by Z_a Z_b: the phase and the new string *)
qaoaZZ[{a_, b_}, P_] := Fold[With[{q = Lookup[#1[[2]], #2, 0]}, If[q == 0, {#1[[1]], Append[#1[[2]], #2 -> 3]},
      With[{m = qaoaMul[{3, q}]}, {#1[[1]] m[[1]], If[m[[2]] == 0, KeyDrop[#1[[2]], #2], Append[#1[[2]], #2 -> m[[2]]]]}]]] &, {1, P}, {a, b}];
(* add the coefficients of equal strings and drop the zeros *)
qaoaMerge[l_] := DeleteCases[Merge[Flatten[l], Expand@*Total], 0];
(* conjugate a sum of Pauli strings by the ZZ rotation γ_j on edge e: a string that anticommutes with Z_a Z_b splits in two *)
qaoaCost[op_, e_, j_] := qaoaMerge[KeyValueMap[If[OddQ[Count[Lookup[#1, e, 0], 1 | 2]],
      With[{z = qaoaZZ[e, #1]}, {#1 -> Cos[Subscript[γ, j]] #2, z[[2]] -> I Sin[Subscript[γ, j]] z[[1]] #2}], {#1 -> #2}] &, op]];
(* conjugate by the X rotation θ_j on vertex k: Z and Y mix *)
qaoaMix[op_, k_, j_] := qaoaMerge[KeyValueMap[Switch[Lookup[#1, k, 0],
      3, {#1 -> Cos[Subscript[θ, j]] #2, Append[#1, k -> 2] -> Sin[Subscript[θ, j]] #2},
      2, {#1 -> Cos[Subscript[θ, j]] #2, Append[#1, k -> 3] -> -Sin[Subscript[θ, j]] #2}, _, {#1 -> #2}] &, op]];
(* <+|P|+> is 1 for a string of X only, 0 otherwise *)
qaoaEdge[c_, e_, p_] := qaoaEdge[c, e, p] = (1 - Total[KeyValueMap[If[AllTrue[Values[#1], # == 1 &], #2, 0] &,
       Fold[Function[{o, j}, Fold[qaoaCost[#1, #2, j] &, Fold[qaoaMix[#1, #2, j] &, o, VertexList[c]], List @@@ EdgeList[c]]], <|AssociationThread[e -> {3, 3}] -> 1|>, Range[p, 1, -1]]]])/2;
(* <H_C> on g: each kind of edge term times the number of edges of that kind *)
qaoaLandscape[g_, p_] := Expand[Total[Length[#] qaoaEdge[Sequence @@ First[#], p] & /@ qaoaKinds[g, p]]];
(* a random 3-regular graph with 1000 vertices *)
qaoaCubic = BlockRandom[SeedRandom[1]; RandomGraph[DegreeGraphDistribution[ConstantArray[3, 1000]]]];
(* the graphs in the formula view, with the most layers for each *)
qaoaFormulaGraphs = <|"ring of 6" -> {CycleGraph[6], 2}, "Petersen" -> {qaoaPetersen, 2},
   "random 3-regular, 1000 vertices" -> {qaoaCubic, 2},
   "random, degrees 3 and 4, 1000 vertices" -> {BlockRandom[SeedRandom[2]; RandomGraph[DegreeGraphDistribution[Join[ConstantArray[3, 500], ConstantArray[4, 500]]]]], 1}|>;
(* at one layer each edge term in its shortest form: Simplify, FullSimplify, or FullSimplify after TrigReduce, whichever has the fewest leaves;
   at more layers the term as computed *)
qaoaShort[t_, 1] := First[MinimalBy[{t, Simplify[t], FullSimplify[t], FullSimplify[TrigReduce[t]]}, LeafCount]];
qaoaShort[t_, _] := t;
(* the angles drawn as symbols, whatever value γ or θ may hold elsewhere in the session *)
qaoaAngles[x_] := x /. {Subscript[γ, j_] :> Subscript[Style["γ", Italic], j], Subscript[θ, j_] :> Subscript[Style["θ", Italic], j]};
(* <H_C> as a sum over the kinds of light cone: the number of edges of each kind times that kind's edge term *)
qaoaFormula[g_, p_] := With[{kinds = qaoaKinds[g, p]},
   {Length[kinds], If[Length[#] == 1, First[#], HoldForm[Plus[##]] & @@ #] &[(Length[#] qaoaAngles[qaoaShort[qaoaEdge[Sequence @@ First[#], p], p]] &) /@ SortBy[kinds, -Length[#] &]]}];
(* the formula written out in full; the box scrolls when it is longer than the box *)
qaoaFormulaView[g_, p_] := With[{f = qaoaFormula[g, p]},
   Column[{Style[Row[{VertexCount[g], " vertices, ", EdgeCount[g], " edges, ", First[f], If[First[f] == 1, " kind", " kinds"], " of light cone"}], 12, FontFamily -> "Helvetica"],
     Grid[{{qaoaFormulaGraphPic[g],
       Pane[Style[TraditionalForm[Row[{"\[LeftAngleBracket]", Subscript["H", "C"], "\[RightAngleBracket] = ", Last[f]}]], 13, FontFamily -> "Times"], {455, 225}, Scrollbars -> {False, Automatic}, AppearanceElements -> None]}},
      Spacings -> 1.5, Alignment -> {Left, Top}]}, Spacings -> 1]];
(* the graph itself: small vertices and thin edges once it is large *)
qaoaFormulaGraphPic[g_] := With[{big = VertexCount[g] > 12}, Graph[g, VertexStyle -> ColorData[97][1], EdgeStyle -> Directive[GrayLevel[0.35], AbsoluteThickness[If[big, 0.3, 1.5]]],
    VertexSize -> If[big, {"Scaled", 0.008}, {"Scaled", 0.1}], ImageSize -> {130, 130}]];
(* every formula view, computed once *)
qaoaFormulaViews = Association[KeyValueMap[Function[{name, gp}, Table[{name, p} -> qaoaFormulaView[First[gp], p], {p, Last[gp]}]], qaoaFormulaGraphs]];
(* choose the graph and the number of layers *)
With[{qaoaFormulaViews = qaoaFormulaViews, qaoaFormulaGraphs = qaoaFormulaGraphs},
 Manipulate[Framed[qaoaFormulaViews[{qaF, Min[qaFP, Last[qaoaFormulaGraphs[qaF]]]}], Background -> White, FrameStyle -> None],
  Row[{Control[{{qaF, "ring of 6", "graph"}, Keys[qaoaFormulaGraphs], SetterBar}], Spacer[30], "layers p  ", Dynamic[SetterBar[Dynamic[qaFP], Range[Last[qaoaFormulaGraphs[qaF]]]]]}],
  {{qaFP, 1}, ControlType -> None}]]
```

In practice the parameters are tuned by trial: at each setting $\langle \hat H_C\rangle$ is estimated from many runs of the circuit, and an optimizer picks the next setting. With the exact expression, $\langle \hat H_C\rangle$ is evaluated directly, and the best parameters come from maximizing a known function. Each panel shows $\langle \hat H_C\rangle$ per edge over the last layer's angles $(\gamma_p,\theta_p)$. At one layer that is the whole landscape, and the dot is its global maximum, an exact algebraic number from `Maximize`; with more layers it is a slice, the earlier angles held at the best values found by local search on the exact expression. Above the panel the best value is set against the cut `FindMaximumCut` finds, shown on the graph with its cut edges solid. The 1000-vertex graph's circuit is too large to draw, so its panel shows the circuit of one edge's light cone:

```wl
(* the color scale of the landscape *)
qaoaColor = ColorData["SunsetColors"];
(* the QAOA circuit with p layers: H on every vertex, then ZZ rotations on the edges and X rotations on the vertices *)
qaoaCircuit[graph_, p_] := QuantumCircuitOperator[Join[Thread["H" -> List /@ VertexList[graph]],
    Catenate[Table[Join[Thread["R"[Subscript[γ, j], "ZZ"] -> List @@@ EdgeList[graph]], Thread["RX"[Subscript[θ, j]] -> List /@ VertexList[graph]]], {j, p}]]]];
(* its angles γ_1, θ_1, ..., γ_p, θ_p *)
qaoaParams[p_] := Flatten[Table[{Subscript[γ, j], Subscript[θ, j]}, {j, p}]];
(* the best angles: exact at one layer *)
qaoaBest[l_, 1] := Maximize[FullSimplify[l, Subscript[γ, 1] ∈ Reals && Subscript[θ, 1] ∈ Reals], qaoaParams[1]];
(* at more layers, the best of six numerical searches from random starts *)
qaoaBest[l_, p_] := BlockRandom[SeedRandom[1]; MaximalBy[Table[FindMaximum[l, Transpose[{qaoaParams[p], RandomReal[{0, 2 π}, 2 p]}], AccuracyGoal -> 6, PrecisionGoal -> 6], 6], First][[1]]];
(* the classical answer: the cut FindMaximumCut returns, computed once per graph *)
qaoaCutOf[g_] := qaoaCutOf[g] = FindMaximumCut[g];
(* the plot title: the best <H_C> per edge, exact at one layer, with its minimal polynomial when it is not rational *)
qaoaTitle[best_, m_, 1] := If[First[best]/m ∈ Rationals, {Row[{"QAOA \[LeftAngleBracket]", Subscript["H", "C"], "\[RightAngleBracket] / edges = ", First[best]/m}]},
    {Row[{"QAOA \[LeftAngleBracket]", Subscript["H", "C"], "\[RightAngleBracket] / edges = ", N[First[best]/m, 4]}], Row[{"root of ", TraditionalForm[MinimalPolynomial[First[best]/m, \[FormalX]] == 0]}]}];
(* at more layers, to four digits *)
qaoaTitle[best_, m_, p_] := {Row[{"QAOA \[LeftAngleBracket]", Subscript["H", "C"], "\[RightAngleBracket] / edges ≈ ", NumberForm[First[best]/m, {6, 4}]}]};
(* the QAOA value against the classical cut, both per edge *)
qaoaCompare[best_, g_] := With[{c = First[qaoaCutOf[g]], m = EdgeCount[g]},
   {Row[{"FindMaximumCut: ", c, "/", m, " = ", NumberForm[N[c/m], {5, 4}]}], Row[{"QAOA reaches ", NumberForm[100 N[First[best]/c], {4, 1}], "% of it"}]}];
(* the graph with the cut FindMaximumCut finds: vertices colored by side, cut edges solid, the others dashed *)
qaoaGraphPic[g_] := With[{side = First[Last[qaoaCutOf[g]]], big = VertexCount[g] > 12},
   Graph[g, VertexStyle -> (# -> If[MemberQ[side, #], ColorData[97][1], ColorData[97][2]] & /@ VertexList[g]), VertexSize -> If[big, {"Scaled", 0.012}, {"Scaled", 0.12}],
    EdgeStyle -> (# -> If[Xor @@ (MemberQ[side, #] & /@ List @@ #), Directive[GrayLevel[0.2], AbsoluteThickness[If[big, 0.4, 2]]], Directive[GrayLevel[0.6], Dashed, AbsoluteThickness[If[big, 0.4, 1.2]]]] & /@ EdgeList[g]),
    ImageSize -> {UpTo[150], UpTo[68]}]];
(* a graph too large to draw its circuit: the circuit for one edge's term, the gates on that edge's light cone, wires numbered by distance from the edge *)
qaoaConeCircuit[g_, p_] := With[{e = List @@ First[EdgeList[g]]}, With[{c = qaoaCone[g, e, p]}, With[{w = SortBy[VertexList[c], {qaoaEdgeDist[c, e], Identity}]},
     {VertexCount[c], qaoaCircuit[VertexReplace[c, Thread[w -> Range[Length[w]]]], p]}]]];
(* small graphs show the graph above its circuit, gate names at one layer only; the large graph shows the circuit of one edge's light cone *)
qaoaLeft[graph_, p_] := Column[{qaoaGraphPic[graph], If[VertexCount[graph] <= 12,
     qaoaCircuit[graph, p]["Diagram", "ShowGateLabels" -> p == 1, ImageSize -> {UpTo[285], UpTo[205]}],
     With[{cc = qaoaConeCircuit[graph, p]}, Labeled[Last[cc]["Diagram", "ShowGateLabels" -> False, "WireLabels" -> None, ImageSize -> {UpTo[285], UpTo[185]}],
       Style[Row[{"one edge's term: its light cone, ", First[cc], " of ", VertexCount[graph], " qubits"}], 10, FontFamily -> "Helvetica"], Top]]] //. EventHandler[\[FormalG]_, ___] :> \[FormalG]},
   Alignment -> Center, Spacings -> 1];
(* the graph and circuit beside the landscape of <H_C> per edge over the last layer's angles, the others held at their best, with the best point marked *)
qaoaView[graph_, p_] := With[{l = qaoaLandscape[graph, p], m = EdgeCount[graph]}, With[{best = qaoaBest[l, p]},
    Grid[{{qaoaLeft[graph, p],
       DensityPlot[Evaluate[(l /. Drop[Last[best], -2] /. {Subscript[γ, p] -> u, Subscript[θ, p] -> v})/m], {u, 0, 2 π}, {v, 0, π}, PlotPoints -> 40,
        ColorFunction -> qaoaColor, ColorFunctionScaling -> False, PlotRange -> {0, 1}, FrameLabel -> {Subscript["γ", p], Subscript["θ", p]},
        Epilog -> {ColorData[97][1], PointSize[Large], Point[Mod[N[{Subscript[γ, p], Subscript[θ, p]} /. Last[best]], {2 π, π}]]},
        PlotLabel -> Style[Column[Join[qaoaTitle[best, m, p], qaoaCompare[best, graph]], Alignment -> Center], LineBreakWithin -> False],
        ImageSize -> 220]}}, Spacings -> 1, Alignment -> Center]]];
(* the graphs offered, with the most layers for each *)
qaoaGraphs = <|"triangle" -> {CycleGraph[3], 3}, Subscript["K", 4] -> {CompleteGraph[4], 3}, "ring of 5" -> {CycleGraph[5], 3}, "ring of 6" -> {CycleGraph[6], 3}, "Petersen" -> {qaoaPetersen, 2}, "random 3-regular, 1000 vertices" -> {qaoaCubic, 2}|>;
(* every view, computed once *)
qaoaViews = Association[KeyValueMap[Function[{name, gp}, Table[{name, p} -> qaoaView[First[gp], p], {p, Last[gp]}]], qaoaGraphs]];
(* choose the graph and the number of layers *)
With[{qaoaViews = qaoaViews, qaoaGraphs = qaoaGraphs, qaoaColor = qaoaColor},
 Manipulate[Legended[qaoaViews[{qaG, Min[qaP, Last[qaoaGraphs[qaG]]]}], Placed[BarLegend[{qaoaColor, {0, 1}}, LegendLabel -> Row[{"\[LeftAngleBracket]", Subscript["H", "C"], "\[RightAngleBracket] / edges"}]], Right]],
 Row[{Control[{{qaG, "triangle", "graph"}, Keys[qaoaGraphs], SetterBar}], Spacer[30], "layers p  ", Dynamic[SetterBar[Dynamic[qaP], Range[Last[qaoaGraphs[qaG]]]]]}],
 {{qaP, 1}, ControlType -> None}]]
```

On each small graph QAOA reaches the cut `FindMaximumCut` finds at the first $p$ where the light cone of every edge holds the whole graph: one layer for the triangle, two for $K_4$ and the ring of 5, three for the ring of 6. With fewer layers each edge sees only part of the graph, and on the Petersen graph and the 1000-vertex graph two layers stay short of the cut. Each term of $\langle \hat H_C\rangle$ depends only on the graph within $p$ steps of its edge, so the exact expression is set by $p$ and that local connectivity, not by the number of qubits, and tuning the parameters becomes maximizing a known function.

## A thousand-qubit GHZ state: entanglement entropy as a rank over F₂

A thousand qubits are in a GHZ state or a one-dimensional cluster state. How much entanglement separates $k$ qubits from the rest, as a block or scattered? For stabilizer states the entropy is a rank over $\mathbb F_2$: write the generators as binary rows $(x|z)$ of a matrix $G$, keep the columns of the qubits in $A$ to get $G_A$, and then $S(A)=\operatorname{rank}_{\mathbb F_2}G_A-|A|$ bits. It is one bit across any cut of GHZ, and it depends on the shape of the cut for the cluster state. For $n=20$, with $A$ shaded and the graph-state edges that cross the cut in red:

```wl
(* GHZ on n qubits as a stabilizer state: H, then a chain of CNOTs *)
ghzState[n_] := PauliStabilizer[n][Prepend[Table["CNOT" -> {q, q + 1}, {q, n - 1}], "H"]];
(* the cluster chain: H on every qubit, then CZ on neighbors *)
clusterState[n_] := PauliStabilizer[n][Join[Thread["H" -> Range[n]], Table["CZ" -> {q, q + 1}, {q, n - 1}]]];
(* 20 qubits in the pictures *)
ghzGN = 20;
(* GHZ drawn as a star around qubit 1 *)
ghzGStar = UndirectedEdge[1, #] & /@ Range[2, ghzGN];
(* the cluster drawn as a chain *)
ghzGChain = UndirectedEdge @@@ Partition[Range[ghzGN], 2, 1];
(* the two states *)
ghzGStates = {ghzState[ghzGN], clusterState[ghzGN]};
(* their layouts: positions, disk size, image size *)
ghzGLayouts = {{Prepend[CirclePoints[{1, Pi/2}, ghzGN - 1], {0, 0}], 0.065, 175}, {Table[{q, 0}, {q, ghzGN}], 0.28, 390}};
(* one picture: the qubits of A shaded, the cut edges colored, and S(A) from the stabilizer state *)
ghzGPanel[name_, edges_, {pos_, r_, size_}, ps_, a_] := With[{cut = Select[edges, Xor @@ (MemberQ[a, #] & /@ List @@ #) &]},
   Graphics[{{Opacity[0.25], ColorData[97][2], Disk[pos[[#]], 1.7 r] & /@ a},
     {AbsoluteThickness[1.2], GrayLevel[0.8], Line[pos[[List @@ #]]] & /@ Complement[edges, cut]},
     {AbsoluteThickness[2.2], ColorData[97][4], Line[pos[[List @@ #]]] & /@ cut},
     {EdgeForm[GrayLevel[0.3]], If[MemberQ[a, #], ColorData[97][2], White], Disk[pos[[#]], r]} & /@ Range[ghzGN]},
    ImageSize -> size, PlotLabel -> Column[{name, Row[{Length[cut], If[Length[cut] == 1, " edge", " edges"], " cut,   S(A) = ", ps["Entropy", a]}]}, Alignment -> Center]]];
(* A as the block 1 to k, or as k qubits at random *)
ghzGSet[k_, "block"] := Range[k];
ghzGSet[k_, "random"] := BlockRandom[SeedRandom[k]; Sort[RandomSample[Range[ghzGN], k]]];
(* every picture, computed once *)
ghzGViews = Association @ Flatten @ Table[{k, cut} -> Grid[{MapThread[ghzGPanel[#1, #2, #3, #4, ghzGSet[k, cut]] &,
       {{"GHZ (star)", "cluster (chain)"}, {ghzGStar, ghzGChain}, ghzGLayouts, ghzGStates}]}, Spacings -> 2, Alignment -> Center], {k, ghzGN - 1}, {cut, {"block", "random"}}];
(* choose k and how A is picked *)
With[{ghzGViews = ghzGViews, ghzGN = ghzGN}, Manipulate[
  Column[{ghzGViews[{ghzK, ghzCut}],
    Style[Row[{"A = ", If[ghzCut == "block", Row[{"qubits 1 to ", ghzK}], Row[{ghzK, " qubits chosen at random"}]], " (shaded);  S(A) = entanglement between A and the other ", ghzGN - ghzK, " qubits"}], 10, FontFamily -> "Helvetica"]}, Center, Spacings -> 1],
  {{ghzK, 6, "k = number of qubits in A"}, 1, ghzGN - 1, 1, Appearance -> "Labeled"},
  {{ghzCut, "random", "A is"}, {"block" -> "a block 1 to k", "random" -> "k qubits at random"}}]]
```

In the star every crossing edge ends on qubit 1, so the crossing edges have rank 1 however many there are. In the chain a block is crossed by one edge, while a scattered $A$ is crossed by many separate edges, and most of them add to $S(A)$.

Both states at $n=1000$ are held as tableaux, and the rank is evaluated for $k=50,100,\dots,950$, with one random set $A$ per $k$; no $2^{1000}$-entry vector is ever formed:

```wl
(* 1000 qubits *)
ghzN = 1000;
(* GHZ and the cluster chain on 1000 qubits *)
ghzChain = ghzState[ghzN];
clusterChain = clusterState[ghzN];
(* at most n/2 bits can separate A from the rest *)
entropyPanel[label_, ps_] := ListLogPlot[Table[{k, ps["Entropy", sel[k]]}, {sel, {Range, RandomSample[Range[ghzN], #] &}}, {k, ghzN/20, ghzN - ghzN/20, ghzN/20}],
   Joined -> True, PlotMarkers -> {{"\[EmptyCircle]", 16}, {"\[EmptyUpTriangle]", 8}}, PlotStyle -> {Automatic, Dashed}, PlotRange -> {0.7, ghzN/2}, GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.8], Dashed],
   PlotLegends -> {"block {1, \[Ellipsis], k}", "k qubits at random"}, Frame -> True, FrameLabel -> {"k", "S(A)  (bits)"}, PlotLabel -> label, AspectRatio -> 1/2, ImageSize -> 340];
(* both panels, with fixed random choices of A *)
entropyPanels = BlockRandom[SeedRandom[1]; {entropyPanel["GHZ", ghzChain], entropyPanel["cluster", clusterChain]}];
(* the two panels with one legend below *)
Legended[PlotGrid[{First /@ entropyPanels}, ImageSize -> 680], legendBelow[Last[First[entropyPanels]]]]
```

The GHZ state carries exactly one bit across every cut, a block or a scattered set of any size: its entanglement is a single shared parity. The cluster state also carries one bit across a block boundary, but far more when the same number of qubits is scattered, so its entanglement depends on the shape of the cut, not only on its size.

## A surface code measured by noisy gates: the exact chance that a round fails

A distance-3 rotated surface code, nine data qubits with eight checks, starts in its code space and is measured by one round of a circuit in which every CNOT fails with probability $p_C$, every readout with probability $p_M$, and every qubit that waits through a time step with probability $p_I$. A round fails when the decoder leaves the logical qubit flipped or refuses the detector pattern. What is the exact probability $\varepsilon_L$ that a round fails, and is every single fault still corrected?

WL gives $\varepsilon_L$ as an exact polynomial in $p_C$, $p_M$ and $p_I$ with no linear term, so every single fault is corrected. A decoder that also knows pairs of faults raises the pseudothreshold, where $\varepsilon_L=p$ at $p_C=p_M=p_I=p$, several-fold.

Each check has its own ancilla, qubits 10 to 17, which CNOTs fill with the parity of its data qubits; an $X$ check first applies $H$ to those data qubits. This is the circuit `QECSyndromeCircuit` builds, and it measures the checks largely one after another, where hardware runs all of them in four layers of CNOTs. Its qubits therefore wait far longer, and charging every wait keeps that from flattering the result. A time step is one layer of the package's schedule, in which each instruction runs at the earliest step where all its qubits are free; the ancilla resets, left out of the drawing, share the first step with the $H$ gates:

```wl
(* the distance-3 rotated surface code *)
surfCode = QECCode["Surface"[3]];
(* its checks as Pauli strings *)
surfChecks = surfCode["Generators"];
(* the qubits of each check, in the order the circuit visits them *)
surfOrder = surfCode["CheckOrder"];
(* whether a check is an X check *)
surfXCheckQ = StringContainsQ["X"];
(* the code's own syndrome circuit: each ancilla is reset, filled by CNOTs from its check's qubits in the code's order, and read *)
surfSyndromeCircuit = QECSyndromeCircuit[surfCode];
(* its instructions without the resets, readouts written as M *)
surfCircuit = DeleteCases[surfSyndromeCircuit["Instructions"], "Reset" -> _] /. ("Measurement" -> a_) :> ("M" -> a);
(* the numbers of data qubits and ancillas *)
surfNData = surfSyndromeCircuit["DataQubits"]; surfNAnc = surfSyndromeCircuit["Ancillas"];
(* the qubits that the logical X or Z acts on *)
surfLogicalQubits[p_] := Flatten[StringPosition[First[surfCode["LogicalOperators"][p]], p][[All, 1]]];
(* the code distance *)
surfD = surfCode["Distance"];
(* where data qubit q sits in the d × d grid *)
surfPos[q_] := {Mod[q - 1, surfD], -Quotient[q - 1, surfD]};
(* for a two-qubit check on the boundary, the direction out of the lattice *)
surfOut[qs_] := With[{v = Cross[Subtract @@ (surfPos /@ qs)]}, If[v . (Mean[surfPos /@ qs] - {1, -1} (surfD - 1)/2) > 0, v, -v]];
(* a check's face: a square for four qubits, a half disk on the boundary for two *)
surfFace[qs_] := With[{c = Mean[surfPos /@ qs]}, If[Length[qs] == 4, Polygon[SortBy[surfPos /@ qs, ArcTan @@ (# - c) &]],
    Polygon[Table[c + 0.5 RotationMatrix[a] . surfOut[qs], {a, -Pi/2, Pi/2, Pi/24}]]]];
(* the lattice: X and Z checks shaded, the two logicals as thick lines, the qubits numbered *)
surfLattice = Graphics[{
    MapThread[Function[{qs, check}, {EdgeForm[GrayLevel[0.4]], FaceForm[Opacity[0.35, If[surfXCheckQ[check], ColorData[97][1], ColorData[97][2]]]], surfFace[qs]}], {surfOrder, surfChecks}],
    {Opacity[0.75], AbsoluteThickness[7], CapForm["Round"], ColorData[97][1], Line[surfPos /@ surfLogicalQubits["X"]], ColorData[97][2], Line[surfPos /@ surfLogicalQubits["Z"]]},
    MapThread[Function[{qs, check}, Text[Style[Row[Subscript[If[surfXCheckQ[check], "X", "Z"], #] & /@ Sort[qs]], 8, Bold, Black], Mean[surfPos /@ qs] + If[Length[qs] == 2, 0.27 surfOut[qs], {0, 0}]]], {surfOrder, surfChecks}],
    Text[Style[Row[{Overscript["X", "_"], " = ", Row[Subscript["X", #] & /@ surfLogicalQubits["X"]]}], 9, Bold, ColorData[97][1]], {2.1, -2.85}],
    Text[Style[Row[{Overscript["Z", "_"], " = ", Row[Subscript["Z", #] & /@ surfLogicalQubits["Z"]]}], 9, Bold, ColorData[97][2]], {-0.1, -2.85}],
    {EdgeForm[Black], White, Disk[surfPos[#], 0.13], Text[Style[#, 8, Black], surfPos[#]]} & /@ Range[surfNData]},
   PlotLabel -> Style[Row[{"distance\[Hyphen]", surfD, " surface code, [[", Row[surfCode["Parameters"], ", "], "]]"}], 10, FontFamily -> "Helvetica"], ImageSize -> 190, PlotRange -> {{-0.85, 2.85}, {-3.05, 0.85}}];
(* each row of the check matrix is (x | z); drawn as Z part, then X part *)
surfCheckPlot = With[{n = surfCode["Qubits"]},
   Labeled[ArrayPlot[Join[2 #[[n + 1 ;;]], #[[;; n]]] & /@ surfCode["CheckMatrix"], ColorRules -> {0 -> White, 1 -> ColorData[97][1], 2 -> ColorData[97][2]}, Mesh -> All, MeshStyle -> GrayLevel[0.85],
     Frame -> True, FrameTicks -> None, Epilog -> {{GrayLevel[0.3], AbsoluteThickness[2], Line[{{n, 0}, {n, Length[surfChecks]}}]},
       Text[Framed[Style[Column[{Style["check matrix", 9, Black], Row[{Style["Z part", ColorData[97][2]], Style[" | ", Black], Style["X part", ColorData[97][1]]}]}, Alignment -> Right, Spacings -> 0.2], 8, FontFamily -> "Helvetica"], Background -> White, FrameStyle -> None, FrameMargins -> 3], {2 n - 0.2, 0.25}, {Right, Bottom}]}, ImageSize -> 190],
    Style["one row per check,\none column per qubit in each part", 9, FontFamily -> "Helvetica"], Bottom]];
(* check matrix and lattice beside the syndrome circuit *)
Grid[{{Column[{surfCheckPlot, surfLattice}, Alignment -> Center, Spacings -> 1.2], Labeled[QuantumCircuitOperator[surfCircuit /. ("M" -> a_) :> {a}]["Diagram", FontSize -> 8, ImageSize -> 440], Style[Column[{Row[{"qubits 1\[Dash]", surfNData, ": data;  ", surfNData + 1, "\[Dash]", surfNData + surfNAnc, ": one ancilla per check"}], Row[{"faults strike after every CNOT (", Subscript["p", "C"], "), on every readout (", Subscript["p", "M"], ")"}], Row[{"and on every qubit that waits through a time step (", Subscript["p", "I"], ")"}]}, Alignment -> Center], 9, FontFamily -> "Helvetica"], Bottom]}}, Alignment -> Center, Spacings -> 1.5]
```

After each CNOT one of the 15 two-qubit Paulis other than the identity strikes with probability $p_C/15$, each readout flips with probability $p_M$, and a qubit that no gate touches in a time step suffers $X$, $Y$ or $Z$, each with probability $p_I/3$. A perfect final measurement of the checks closes the round. The logical operators $\bar X$ and $\bar Z$ anticommute, so they are not measured: each fault's effect on them is computed from the circuit instead.

A detector is a check's reading in the round, or its change at that final measurement, so it reads $0$ when nothing goes wrong. Because the circuit is Clifford, `QECDetectorModel` carries every fault through it and gives the detectors it fires and the logical operators it flips. The fault table counts the single faults that change something by the detectors they fire, and how many of them flip the logical qubit. If no fault that fires nothing flips it, and no two faults with the same detectors flip different logical operators, then no logical error from fewer than three faults goes unseen, and the circuit keeps distance 3:

```wl
(* the noise: each CNOT is followed by one of the 15 two-qubit Paulis other than the identity, each with probability pC/15; each readout flips with probability pM;
   and a qubit that no instruction touches in a time step suffers X, Y or Z, each with probability pI/3 *)
surfNoise = QECNoiseModel["Circuit"[<|"OneQubit" -> 0, "TwoQubit" -> pC, "Measurement" -> pM, "Reset" -> 0, "Idle" -> pI|>]];
(* every fault carried through the Clifford circuit: the detectors it fires and the logical operators it flips; faults that change nothing are left out *)
surfModel = QECDetectorModel[surfCode, surfNoise, 1];
(* one row per fault: {location, effect s in {0,1}^18 (16 detectors, then X and Z logicals), probability}; a location is {kind, ...} with kind "TwoQubit", "Measurement" or "Idle" *)
surfFaults = MapThread[{#1, Join[#2, #3], #4} &, {surfModel["Locations"], surfModel["DetectorMatrix"], surfModel["ObservableMatrix"], surfModel["Probabilities"]}];
(* the number of detectors *)
surfNDet = Last[Dimensions[surfModel["DetectorMatrix"]]];
(* check: every effect is a vector of 0s and 1s *)
surfFaults = Enclose[ConfirmBy[surfFaults, MatrixQ[#[[All, 2]], MatchQ[0 | 1]] &], Abort[] &];
(* detector patterns that faults with different logical flips share: a decoder could not tell them apart; distance 3 needs none *)
surfShared = Count[GroupBy[surfFaults[[All, 2]], Take[#, surfNDet] &, Union[Drop[#, surfNDet] & /@ #] &], _?(Length[#] > 1 &)];
(* check: no detector pattern is shared *)
Enclose[ConfirmAssert[surfShared == 0], Abort[] &];
(* the table: faults of each kind by how many detectors they fire, and the logical faults no detector sees *)
With[{fired = Total[#[[2, ;; surfNDet]]] &, flips = MemberQ[#[[2, surfNDet + 1 ;;]], 1] &, kind = #[[1, 1]] &},
 With[{row = Function[{label, sel}, Join[{label}, #, {Total[#]}] &[Lookup[Counts[fired /@ Select[surfFaults, sel]], Range[0, 4], 0]]]},
  Column[{Grid[{Style[#, Bold] & /@ Join[{"detectors that fire"}, Range[0, 4], {"total"}],
      row["Pauli error after a CNOT", kind[#] === "TwoQubit" &], row["faulty ancilla measurement", kind[#] === "Measurement" &],
      row["Pauli error on a waiting qubit", kind[#] === "Idle" &], row["faults that flip the logical qubit", flips]},
     Alignment -> {{Left, {Center}}, Center}, Dividers -> {{2 -> True, 7 -> True}, {2 -> True}}, Spacings -> {1.6, 0.8}],
    Row[{"Unseen faults that flip the logical qubit: ", Count[surfFaults, f_ /; fired[f] == 0 && flips[f]]}],
    Row[{"Detector patterns shared by faults with different logical effect: ", surfShared}]},
   Spacings -> 1.2, BaseStyle -> {12, FontFamily -> "Helvetica"}]]]
```

Two decoders read the detectors. The first knows the pattern of every single fault and undoes that fault, and counts any other pattern as a failure. The second also knows every pair of faults at different locations: for a pattern no single fault makes, it applies the logical correction whose pairs that make it are together most probable when $p_C=p_M=p_I$ (a tie goes to the smaller logical flip), and counts only the remaining patterns as failures. `QECDecoder` builds both tables from the detector model. Either way of failing counts in $\varepsilon_L$: a correction that leaves the logical qubit flipped, and a refused detector pattern. Faults at different locations are independent, and their effects $s\in\{0,1\}^{18}$ (16 detectors, $\bar X$, $\bar Z$) add bit by bit, so in the Walsh-Hadamard transform each location $\ell$ contributes one factor:

$$
\varepsilon_L=2^{-18}\sum_{k\in\{0,1\}^{18}}\hat W(k)\prod_{\ell}\Bigl(1-2\sum_{j\in\ell,\ k\cdot s_j\ \mathrm{odd}}p_j\Bigr),
$$

with $\hat W(k)=\sum_s(-1)^{k\cdot s}W(s)$ the unnormalized transform of the decoder's failure indicator $W$, which is $1$ on the effects $s$ where the round fails, and $p_j$ the probability of outcome $j$ at location $\ell$. At a CNOT either none or exactly eight of the fifteen Paulis are odd under $k$, so its factor is $1$ or $1-16p_C/15$; a waiting step contributes $1$ or $1-4p_I/3$, and a readout $1$ or $1-2p_M$. `QECLogicalErrorRate[surfCode, surfNoise, "Rounds" -> 1]` returns the same polynomial for the first decoder, and with `"DecoderReach" -> 2` for the second; the cell writes the transform out so that each factor is visible, and it runs much faster. For general $p_C$, $p_M$ and $p_I$, plotted at $p_C=p_M=p_I=p$:

```wl
(* the bits of an effect: 16 detectors and 2 logicals *)
surfNBits = Length[surfFaults[[1, 2]]];
(* every effect, as an integer *)
surfIdx = Range[0, 2^surfNBits - 1];
(* each fault's effect, as an integer *)
surfSig = surfFaults[[All, 2]] . 2^Range[surfNBits - 1, 0, -1];
(* the last two bits of an effect are the logical flips, the rest its detector pattern *)
surfSyndrome = BitShiftRight[#, 2] &;
surfLogical = BitAnd[#, 3] &;
(* the two decoders: for each detector pattern, the logical flip that its lightest fault sets make most probable, from single faults alone (reach 1) or also pairs (reach 2); patterns and flips written as integers *)
{surfOne, surfTwo} = KeyMap[FromDigits[#, 2] &, FromDigits[#, 2] & /@ QECDecoder[surfModel, "DecoderReach" -> #]["Table"]] & /@ {1, 2};
(* each fault's location, as an index *)
surfLocId = Lookup[PositionIndex[DeleteDuplicates[surfFaults[[All, 1]]]], surfFaults[[All, 1]]][[All, 1]];
(* the Walsh-Hadamard transform over all 2^18 effects *)
surfWalsh = Sqrt[2^surfNBits] DiscreteHadamardTransform[#, Method -> "BitComplement"] &;
(* a location's factor is 1 or 1 - 16 pC/15, 1 - 2 pM, 1 - 4 pI/3 at k; how many locations of each kind are not 1, for every k, from one Walsh-Hadamard transform of their groups of effects *)
surfGroup[sigs_] := Fold[Union[#1, BitXor[#1, #2]] &, {0}, sigs];
(* the three kinds of location *)
surfKinds = {"TwoQubit", "Measurement", "Idle"};
(* the effects each location can cause, grouped by kind *)
surfLocations = GroupBy[Transpose[{surfFaults[[All, 1]], surfSig}], #[[1, 1]] &, Values[GroupBy[#, First -> Last]] &];
(* for every k, how many locations of each kind have a factor other than 1 *)
surfCounts = Transpose[Round[Length[surfLocations[#]] - surfWalsh[Normal[Total[With[{g = surfGroup[#]}, SparseArray[Thread[(g + 1) -> 1./Length[g]], 2^surfNBits]] & /@ surfLocations[#]]]]] & /@ surfKinds];
(* check on 2000 random k: those counts match a direct count over the locations *)
Enclose[ConfirmAssert[With[{ks = RandomInteger[2^surfNBits - 1, 2000], kindOf = surfFaults[[First /@ Values[PositionIndex[surfLocId]], 1, 1]]},
    With[{n = Mod[IntegerDigits[ks, 2, surfNBits] . Transpose[surfFaults[[All, 2]]], 2] . SparseArray[Thread[Transpose[{Range[Length[surfLocId]], surfLocId}] -> 1]]},
     And @@ MapThread[Function[{kind, allowed}, With[{cols = n[[All, Flatten[Position[kindOf, kind]]]]},
         SubsetQ[{0, allowed}, Union[Flatten[cols]]] && Total[Unitize[cols], {2}] === surfCounts[[ks + 1, First[FirstPosition[surfKinds, kind]]]]]], {surfKinds, {8, 1, 2}}]]]], Abort[] &];
(* the exact failure probability: 2^-18 times whole numbers times u^a v^b w^c, u = 1 - 16 pC/15, v = 1 - 2 pM, w = 1 - 4 pI/3, as {a, b, c} -> coefficient *)
surfTermsOf[indicator_] := DeleteCases[GroupBy[Transpose[{surfCounts, Round[surfWalsh[N[indicator]]]}], First -> Last, Total], 0];
(* 1 for each effect a decoder gets wrong; a pattern missing from its table counts as wrong *)
surfFailure[table_] := Unitize[Lookup[table, surfSyndrome[surfIdx], -1] - surfLogical[surfIdx]];
(* the exact failure probability for both decoders *)
surfTerms = surfTermsOf[surfFailure[#]] & /@ {surfOne, surfTwo};
(* the same as packed arrays of coefficients and exponents *)
surfArrays = {Developer`ToPackedArray[Values[#]], Developer`ToPackedArray[Transpose[Keys[#]]]} & /@ surfTerms;
(* the failure probability at numerical pC, pM, pI *)
surfRateAt[{c_, e_}, {pc_, pm_, pi_}] := c . (Times @@ MapThread[If[PossibleZeroQ[#1], UnitStep[-#2], #1^#2] &, {{1 - 16 pc/15, 1 - 2 pm, 1 - 4 pi/3}, e}])/2^surfNBits;
(* the pseudothreshold: the p where the failure probability equals p, with pI = k p, found between two grid points that bracket it *)
surfCrossing[terms_, k_] := With[{g = 10.^Range[-7, Log10[0.5], 0.02]}, {ab = Rationalize[g[[# - 1 ;; #]], 0] &[First[FirstPosition[Sign[(surfRateAt[terms, {#, #, k #}] & /@ g) - g], 1]]]},
   Enclose[ConfirmAssert[(Sign[surfRateAt[terms, {#, #, k #}] - #] & /@ ab) === {-1, 1}], Abort[] &];
   p /. FindRoot[surfRateAt[terms, {p, p, k p}] == p, {p, ab[[1]], ab[[2]]}, Method -> "Brent", WorkingPrecision -> 30]];
(* both decoders' pseudothresholds with waiting errors at the gate rate, and with none *)
surfCross = surfCrossing[#, 1] & /@ surfArrays;
surfCrossNoWait = surfCrossing[#, 0] & /@ surfArrays;
(* failure probability against p for both decoders, with and without waiting errors, and p itself as the line to beat *)
surfPlot = LogLogPlot[Evaluate[Join[surfRateAt[#, {x, x, x}] & /@ surfArrays, surfRateAt[#, {x, x, 0}] & /@ surfArrays, {x}]], {x, 10^-5, 1/2},
   PlotStyle -> {ColorData[97][1], ColorData[97][2], Directive[ColorData[97][1], Dashed], Directive[ColorData[97][2], Dashed], Directive[GrayLevel[0.3], Dotted]},
   Prolog -> With[{a = Log[10.^-5], b = Log[0.5], lo = Log[10.^-9], hi = Log[3.]},
     {{Opacity[0.12], ColorData[97][3], Polygon[{{a, a}, {b, b}, {b, lo}, {a, lo}}]}, {Opacity[0.12], ColorData[97][4], Polygon[{{a, a}, {b, b}, {b, hi}, {a, hi}}]},
      Text[Style["error correction helps", 11, ColorData[97][3], FontFamily -> "Helvetica"], {Log[0.02], Log[3. 10^-6]}],
      Text[Style["error correction hurts", 11, ColorData[97][4], FontFamily -> "Helvetica"], {Log[10.^-4], Log[0.1]}]}], Frame -> True, GridLines -> Automatic,
   GridLinesStyle -> Directive[GrayLevel[0.8], Dashed], FrameLabel -> {Row[{"error probability p  (", Subscript["p", "C"], " = ", Subscript["p", "M"], " = p,  ", Subscript["p", "I"], " = p or 0)"}], Row[{Subscript["\[CurlyEpsilon]", "L"], ", probability that a round fails"}]}, ImageSize -> 370,
   PlotLegends -> {"decoder knows single faults", "decoder knows single faults and pairs", "single faults, no waiting errors", "single faults and pairs, no waiting errors", Row[{Subscript["\[CurlyEpsilon]", "L"], " = p"}]},
   PlotLabel -> Column[{Row[{Subscript["\[CurlyEpsilon]", "L"], " < p  for p below"}], Grid[Prepend[MapThread[{#1, NumberForm[N[#2], 3], NumberForm[N[#3], 3]} &,
      {{"single faults", "single faults and pairs"}, surfCross, surfCrossNoWait}], {"", "waiting errors", "none"}], Alignment -> {{Left, Center, Center}}, Spacings -> {1.5, 0.3}]}, Alignment -> Center]];
(* the plot with its legend at the right *)
Legended[First[surfPlot], Placed[Last[surfPlot] /. Placed[\[FormalX]_, ___] :> \[FormalX], Right]]
```

Its leading terms come from `Series`. With $p_C/15$ and $p_I/3$ the chances of one particular Pauli after a CNOT or on a waiting qubit, the two-fault coefficients are whole numbers: each counts the pairs of faults that make the round fail. Here $\lambda$ counts the faults and is set to $1$ to read off $\varepsilon_L$:

```wl
(* Taylor coefficients of every term u^a v^b w^c from its power sums; \[Lambda] counts the faults *)
surfTaylor[terms_, x_, n_] := With[{e = Keys[terms], c = Values[terms]},
   Expand[c . (Normal[Series[Exp[-Sum[t^j P[j]/j, {j, n}]], {t, 0, n}]] /. P[j_] :> e . (x^j))/2^surfNBits]];
(* the leading term, at order λ^2: orders 0 and 1 vanish, so every single fault is corrected *)
surfPairsSeries[terms_] := With[{r = surfTaylor[terms, {16 q, 2 pM, 4 s}, 2]},
   Enclose[ConfirmAssert[(r /. t -> 0) === 0 && Coefficient[r, t, 1] === 0], Abort[] &];
   (\[Lambda]^2 Coefficient[r, t, 2] /. {q -> HoldForm[Subscript["p", "C"]/15], s -> HoldForm[Subscript["p", "I"]/3]} /. pM -> Subscript["p", "M"]) + O[\[Lambda]]^3];
(* the series to order p^3 with pC = pM = pI = p *)
surfEqualSeries[terms_] := (surfTaylor[terms, p {16/15, 2, 4/3}, 3] /. t -> 1) + O[p]^4;
(* with readout errors alone (u = w = 1): the first decoder fails exactly when two or more of the eight readings are wrong, the second first at three wrong readings; stop the cell if not *)
Enclose[ConfirmAssert[With[{readout = Expand[Values[#] . (1 - 2 pM)^Keys[#][[All, 2]]/2^surfNBits] &},
    Expand[readout[surfTerms[[1]]] - (1 - (1 - pM)^8 - 8 pM (1 - pM)^7)] === 0 && Exponent[readout[surfTerms[[2]]], pM, Min] === 3]], Abort[] &];
(* 1 for each effect whose pattern a decoder does not know *)
surfRefusal[table_] := 1 - Unitize[Lookup[table, surfSyndrome[surfIdx], -1] + 1];
(* the probability of such a pattern, for both decoders *)
surfRefusedTerms = surfTermsOf[surfRefusal[#]] & /@ {surfOne, surfTwo};
(* the series for both decoders *)
Grid[Prepend[MapThread[{Style[#1, Bold], Column[{Row[{"faults counted by \[Lambda]:  ", TraditionalForm[Subscript["\[CurlyEpsilon]", "L"] == surfPairsSeries[#2]]}],
       Row[{"of which refused:  ", TraditionalForm[Subscript["\[CurlyEpsilon]", "refused"] == surfPairsSeries[#3]]}],
       Row[{Subscript["p", "C"], " = ", Subscript["p", "M"], " = ", Subscript["p", "I"], " = p:  ", TraditionalForm[Subscript["\[CurlyEpsilon]", "L"] == surfEqualSeries[#2]]}]}, Spacings -> 1]} &,
    {{"single faults", "single faults and pairs"}, surfTerms, surfRefusedTerms}], {"decoder knows", Subscript["\[CurlyEpsilon]", "L"]}],
  Alignment -> {Left, Top}, Spacings -> {3, 1.5}, ItemSize -> {{10, 32}}, Dividers -> {None, {2 -> True}}]
```

Neither decoder's $\varepsilon_L$ has a linear term: every single fault, in a CNOT, a readout or a wait, is corrected. The largest two-fault coefficients involve $p_I$, since this circuit leaves most qubits waiting for most of the round. The first decoder refuses every pattern it does not know, many of which never touched the logical qubit, and with readout errors alone it fails exactly when two or more of the eight readings are wrong, $1-(1-p_M)^8-8p_M(1-p_M)^7$. The second decoder has no $p_M^2$ term: every pattern that two wrong readings make is recognized and given no logical correction, so with readout errors alone it first fails at three. Most of the first decoder's two-fault failures are refusals, and the second refuses no pair of faults at all, so the whole gap between the two decoders is refusals turned into corrections.

Behind these leading terms sits the whole of $\varepsilon_L$, exact. As a polynomial in $p$ it hides its structure: the coefficients alternate in sign almost throughout and grow by many orders of magnitude before cancelling to a probability. The natural variables are the location factors of the transform, $u=1-16p_C/15$ for a CNOT, $v=1-2p_M$ for a readout and $w=1-4p_I/3$ for a wait. Each is $1$ for a perfect location and $0$ for a fully random one, so all three lie between 0 and 1 unless a location is worse than random. In them $2^{18}\varepsilon_L$ is a polynomial with whole-number coefficients: the term $u^av^bw^c$ collects the patterns $k$ that involve $a$ CNOTs, $b$ readouts and $c$ waits, and the three kinds of error stay apart. With every location fully random, $u=v=w=0$, only the constant term is left, and it is close to 1 rather than 3/4: almost every random detector pattern is one the decoders refuse, and a refusal counts as a failure:

```wl
(* the exact formula: first three terms, the number left out, the last term *)
(* each formula's terms, lowest total power first *)
surfShown = KeySortBy[#, {Total[#], #} &] & /@ surfTerms;
(* one term k u^a v^b w^c *)
surfMonomial[{a_, b_, c_}, k_] := TraditionalForm[k u^a v^b w^c];
(* a term with its sign *)
surfSigned[e_ -> k_] := Row[{If[k < 0, " \[Minus] ", " + "], surfMonomial[e, Abs[k]]}];
(* both formulas, what u, v, w stand for, and the value with every location fully random *)
Column[Append[Prepend[MapThread[Column[{Style[#1, 13, Bold], Row[{Subscript["\[CurlyEpsilon]", "L"], " = ", Superscript[2, -surfNBits], "(",
        surfMonomial @@ First[Normal[#2]], Sequence @@ surfSigned /@ Normal[#2][[2 ;; 3]], " + ", Skeleton[Length[#2] - 4], surfSigned[Last[Normal[#2]]], ")"}]}] &,
    {{"decoder knows single faults", "decoder knows single faults and pairs"}, surfShown}],
   Row[{"with  ", TraditionalForm[u == 1 - 16 Subscript[p, "C"]/15], ",   ", TraditionalForm[v == 1 - 2 Subscript[p, "M"]], ",   ", TraditionalForm[w == 1 - 4 Subscript[p, "I"]/3], ",  each 1 when perfect, 0 when fully random"}]],
   (* every location fully random, u = v = w = 0: only the constant terms are left *)
   Row[{"every location fully random, u = v = w = 0:  ", Subscript["\[CurlyEpsilon]", "L"], " = ", Row[NumberForm[N[surfRateAt[#, {15/16, 1/2, 3/4}]], 4] & /@ surfArrays, " and "], " for the two decoders"}]],
  Spacings -> 1.5, BaseStyle -> {14, FontFamily -> "Times"}]
```

The second decoder keeps every decision of the first and only replaces some refusals, so it can never fail more often; here it fails several times less often, and its crossing with $\varepsilon_L=p$ moves to the larger value printed above the plot. Below a crossing a round fails less often than a single location does, which is what the shading marks; it is not a comparison with an unencoded qubit stored for as long. Both crossings are roots of the exact formula, found to 30 digits, not fits. Both are low because this circuit keeps its qubits waiting: with no waiting errors, the dashed curves, both crossings rise more than tenfold; measuring the checks in four parallel layers, as hardware does, shortens the waits and is the next step for the package.

## The toric code in a field: four ground states that split only at order $h^L$

On an $L\times L$ torus the toric code puts a qubit on every edge, $n=2L^2$. Its stars $A_v$, $X$ on the four qubits at a vertex, and its plaquettes $B_p$, $Z$ on the four qubits around a face, all commute, and $H=-J\sum_v A_v-J\sum_p B_p$ has four ground states: the code space of two logical qubits. A uniform field $-h\sum_i Z_i$ does not commute with the stars. How strongly does it split the four ground states?

WL answers exactly: the four energies agree order by order below $h^L$, and at order $h^L$ they split as $-a_L J(h/J)^L(\bar Z_1+\bar Z_2)$, where $\bar Z_1,\bar Z_2=\pm1$ are the eigenvalues of the two logical $Z$ operators, and $a_L$ has a closed form in $L$.

`QECCode["Toric"[L]]` gives the code, its checks and its logical operators; the star, the plaquette, the ring and the two logical loops drawn here are checked against it. On the left the stars are points and the qubits are numbered edges between them, an edge that wraps around the torus drawn as two halves with the same number. A $Z$ error on qubit 6 flips the two stars at its ends; the green ring of $L$ stars through it is the path whose $Z$ string is a logical $Z$ operator. On the right the same code sits on the torus, with the $\bar Z$ and $\bar X$ of one logical qubit: they close into loops around the torus's two circles and cross at one qubit, so they anticommute:

```wl
(* the toric code on a 4 × 4 torus *)
toricL = 4; toricCode = QECCode["Toric"[toricL]];
(* QECCode numbers the qubits row by row, horizontal edges first: h(r, c) joins vertices (r, c) and (r, c + 1), v(r, c) joins (r, c) and (r + 1, c) *)
toricH[r_, c_] := toricL Mod[r, toricL] + Mod[c, toricL] + 1;
toricV[r_, c_] := toricL^2 + toricL Mod[r, toricL] + Mod[c, toricL] + 1;
(* each qubit's two end vertices, for drawing *)
toricEnds = Association[Join[Flatten[Table[toricH[r, c] -> {{c, -r}, {c + 1, -r}}, {r, 0, toricL - 1}, {c, 0, toricL - 1}], 1],
    Flatten[Table[toricV[r, c] -> {{c, -r}, {c, -r - 1}}, {r, 0, toricL - 1}, {c, 0, toricL - 1}], 1]]];
(* a Pauli string with p on the qubits qs *)
toricString[p_, qs_] := StringJoin[ReplacePart[ConstantArray["I", toricCode["Qubits"]], (# -> p) & /@ qs]];
(* the four qubits of the star at vertex (r, c) *)
toricStar[{r_, c_}] := {toricH[r, c], toricH[r, c - 1], toricV[r, c], toricV[r - 1, c]};
(* the four qubits of the plaquette at (r, c) *)
toricPlaquette[{r_, c_}] := {toricH[r, c], toricH[r + 1, c], toricV[r, c], toricV[r, c + 1]};
(* the drawn star and plaquette are the code's own checks, and the two loops are logical operators that anticommute *)
toricZbar = toricV[#, 0] & /@ Range[0, toricL - 1]; toricXbar = toricV[0, #] & /@ Range[0, toricL - 1];
(* a single Z error *)
toricZerr = {toricH[1, 1]};
(* the ring the error lies on: the L horizontal qubits of row 1; a Z on all of them is a logical Z *)
toricRingQubits = toricH[1, #] & /@ Range[0, toricL - 1];
(* check: the ring is a logical Z, the drawn star is a check, and the two loops are logicals that anticommute *)
Enclose[ConfirmAssert[And[SubsetQ[toricRingQubits, toricZerr], toricCode["LogicalPauliQ", toricString["Z", toricRingQubits]], toricCode["StabilizerMemberQ", toricString["X", toricStar[{3, 1}]]], toricCode["StabilizerMemberQ", toricString["Z", toricPlaquette[{2, 2}]]],
    toricCode["LogicalPauliQ", toricString["Z", toricZbar]], toricCode["LogicalPauliQ", toricString["X", toricXbar]], OddQ[Length[Intersection[toricZbar, toricXbar]]]]], Abort[] &];
(* the stars a Z error flips: an odd number of its qubits in the star; they sit at the ends of the error string *)
toricAnyons = Select[Tuples[Range[0, toricL - 1], 2], OddQ[Length[Intersection[toricStar[#], toricZerr]]] &];
(* colors *)
toricBlue = ColorData[97][1]; toricOrange = ColorData[97][2]; toricGreen = ColorData[97][3]; toricRed = RGBColor[0.85, 0.2, 0.15];
(* where vertex (r, c) is drawn *)
toricPos[{r_, c_}] := {c, -r};
(* a product of Paulis, written out *)
toricProduct[p_, qs_] := Row[Subscript[p, #] & /@ Sort[qs]];
(* the stars as points, the qubits as numbered edges; an edge that wraps around the torus is drawn as two half edges with the same number *)
toricSegments[q_] := With[{e = toricEnds[q]}, Which[
    e[[2, 1]] == toricL, {{e[[1]], e[[1]] + {0.45, 0}}, {{-0.45, e[[1, 2]]}, {0, e[[1, 2]]}}},
    e[[2, 2]] == -toricL, {{e[[1]], e[[1]] + {0, -0.45}}, {{e[[1, 1]], 0.45}, {e[[1, 1]], 0}}},
    True, {e}]];
(* an edge's color: the error red, the ring green, the star orange, the rest gray *)
toricColor[q_] := Which[MemberQ[toricZerr, q], toricRed, MemberQ[toricRingQubits, q], toricGreen, MemberQ[toricStar[{3, 1}], q], toricOrange, True, GrayLevel[0.6]];
(* colored edges drawn thick *)
toricWidth[q_] := If[toricColor[q] === GrayLevel[0.6], 1.2, 4];
(* the flat picture: edges, stars, the anyons and the labels *)
toricGraph = Graphics[{
    Function[q, {toricColor[q], AbsoluteThickness[toricWidth[q]], Line /@ toricSegments[q],
       Text[Style[q, 8, If[toricColor[q] === GrayLevel[0.6], GrayLevel[0.4], toricColor[q]]], Mean[#], Background -> White] & /@ toricSegments[q]}] /@ Keys[toricEnds],
    {Black, PointSize[0.02], Point[toricPos /@ Tuples[Range[0, toricL - 1], 2]]},
    {EdgeForm[Directive[toricRed, AbsoluteThickness[2]]], White, Disk[toricPos[#], 0.17], Text[Style["e", 11, Bold, toricRed], toricPos[#]]} & /@ toricAnyons,
    Text[Style[Row[{Subscript["A", "v"], " = ", toricProduct["X", toricStar[{3, 1}]]}], 9, Bold, toricOrange], toricPos[{3, 1}] + {-0.6, -0.78}, {-1, 0}],
    Text[Style["anyon pair", 10, toricRed], toricPos[{1, 1}] + {0.5, 0.28}],
    Text[Style[Column[{"ring of " <> ToString[toricL] <> " stars:", "a pair carried around it", "splits the ground states"}, Alignment -> Left, Spacings -> 0.1], 9, toricGreen], {toricL - 0.4, -1.55}, {-1, 0}]},
   PlotLabel -> Style[Row[{"stars and the qubits between them, ", "[[", Row[toricCode["Parameters"], ", "], "]]"}], 11, Black, FontFamily -> "Helvetica"],
   ImageSize -> 330, PlotRange -> {{-0.6, toricL + 1.3}, {-toricL - 0.05, 0.6}}];
(* the same code on the torus: opposite sides of the square are one, so the Z and X of one logical qubit are loops around the torus's two circles, while the anyon pair stays local *)
(* the torus's parametric equations, looked up once for each tube radius *)
toricSurface[rad_] := toricSurface[rad] = SurfaceData["Torus", "ParametricEquations"][rad, 3];
(* a point of the square mapped onto the torus *)
toricT[rad_][{x_, y_}] := toricSurface[rad][Pi x/2 - 3 Pi/2, -Pi y/2 - Pi/8];
(* a straight edge drawn on the torus as a tube *)
toricCurve[pts_, rad_, w_] := Tube[toricT[rad] /@ Table[pts[[1]] + t (pts[[2]] - pts[[1]]), {t, 0, 1, 1/(24 Ceiling[Norm[pts[[2]] - pts[[1]]]])}], w];
(* a patch of the square drawn on the torus *)
toricPatch[{x0_, x1_}, {y0_, y1_}, rad_, nx_, ny_] := With[{g = Table[toricT[rad][{x, y}], {x, x0, x1, (x1 - x0)/nx}, {y, y0, y1, (y1 - y0)/ny}]},
   Polygon[Flatten[Map[{#[[1, 1]], #[[2, 1]], #[[2, 2]], #[[1, 2]]} &, Partition[g, {2, 2}, 1], {2}], 1]]];
(* the torus: the surface, one plaquette in blue, every qubit, both logical loops, the error and its anyons *)
toricTorus = Graphics3D[{
    {EdgeForm[], Opacity[0.3], GrayLevel[0.85], toricPatch[{0, toricL}, {-toricL, 0}, 1, 48, 24]},
    {EdgeForm[], Opacity[0.75], toricBlue, toricPatch[{2, 3}, {-3, -2}, 1.01, 12, 12]},
    {GrayLevel[0.5], toricCurve[#, 1.02, 0.025] & /@ Values[toricEnds]},
    {toricBlue, toricCurve[toricEnds[#], 1.03, 0.08] & /@ toricZbar},
    {toricOrange, toricCurve[{{0, -0.5}, {toricL, -0.5}}, 1.03, 0.07]},
    {toricRed, toricCurve[toricEnds[#], 1.03, 0.08] & /@ toricZerr, Sphere[toricT[1.03][toricPos[#]], 0.16] & /@ toricAnyons},
    Text[Style[OverBar["Z"], 15, Bold, toricBlue], toricT[1.55][{0, -2}]], Text[Style[OverBar["X"], 15, Bold, toricOrange], toricT[1.5][{2.6, -0.5}]],
    Text[Style[Row[{Subscript["B", "p"], " = ", toricProduct["Z", toricPlaquette[{2, 2}]]}], 10, Bold, Darker[toricBlue]], toricT[1.75][{3.35, -2.75}]],
    Text[Style["e", 12, Bold, toricRed], toricT[1.45][toricPos[#]]] & /@ toricAnyons},
   Boxed -> False, Lighting -> "Neutral", ViewPoint -> {0.6, -2.6, 1.9}, ImageSize -> 320];
(* the square beside the torus *)
Grid[{{toricGraph, toricTorus}}, Spacings -> 1, Alignment -> Center]
```

A $Z$ on one qubit flips the two stars at its ends, and each flipped star, an anyon, costs $2J$. The field commutes with every plaquette and with both $\bar Z$, so these are conserved exactly: each ground state keeps every plaquette at $+1$ and sits in its own sector, labelled by $\bar Z_1,\bar Z_2=\pm1$.

Inside a sector a state is then fixed by which stars are flipped. Since the product of all stars is $1$, an even number of them is flipped, so the common eigenstates of the stars give a basis of $2^{L^2-1}$ states. In that basis the star terms are diagonal and the field creates, moves and annihilates pairs of anyons; an anyon crossing a qubit picks up a sign that the sector sets, and around a loop of the torus those signs multiply to that loop's $\bar Z$.

The weak field mixes virtual anyon pairs into each ground state, and Rayleigh-Schrödinger perturbation theory in exact rationals gives each sector's ground energy; for $L=2$ the four sectors are checked against the full $2^8$-state Hamiltonian built from `QECPauli`:

```wl
(* every star of the code, the one QECCode leaves out restored as the product of the others; same for the plaquettes *)
toricChecks[code_, part_] := With[{n = code["Qubits"]}, {cols = <|"X" -> {n + 1 ;; 2 n, ;; n}, "Z" -> {;; n, n + 1 ;; 2 n}|>[part]},
   {rows = Select[code["CheckMatrix"], Total[#[[cols[[1]]]]] == 0 &][[All, cols[[2]]]]}, Append[rows, Mod[Total[rows], 2]]];
(* the field conserves every plaquette and both Z logicals, so in a sector with all plaquettes +1 a state is a set S of flipped stars, a common eigenstate of the stars: the anyons, each costing 2J. A field Z_i on qubit i flips the two stars at its ends,
   with sign (-1)^(r_i), r the X logical that labels the sector; around a loop of the torus those signs multiply to the loop's Z logical *)
toricHopping[ends_, r_, nv_] := With[{sets = Pick[Range[0, 2^nv - 1], EvenQ[DigitCount[Range[0, 2^nv - 1], 2, 1]]]},
   With[{m = Length[sets], index = Normal[SparseArray[sets + 1 -> Range[Length[sets]], 2^nv]]},
    {2 DigitCount[sets, 2, 1], Total[MapThread[SparseArray[Transpose[{index[[BitXor[sets, #1] + 1]], Range[m]}] -> ConstantArray[-(-1)^#2, m], {m, m}] &, {ends, r}]]}]];
(* one sector of a code: the energies of the flipped-star sets and the field's hopping between them *)
toricSector[code_, r_] := toricHopping[Transpose[toricChecks[code, "X"]] . 2^Range[0, code["Qubits"]/2 - 1], r, code["Qubits"]/2];
(* Rayleigh-Schroedinger series of the lowest level, in exact rationals: the anyon energies are diagonal, and S = {} is the unique zero *)
toricStep[res_, v_][{psis_, es_}, n_] := With[{w = v . Last[psis]}, {Append[psis, res (w - Total[es[[2 ;; n]] psis[[n ;; 2 ;; -1]]])], Append[es, First[w]]}];
(* the series coefficients of the lowest level, up to the given order *)
toricSeries[{d_, v_}, order_] := Last[Fold[toricStep[Prepend[-1/Rest[d], 0], v], {{UnitVector[Length[d], 1]}, {0}}, Range[order]]];
(* the four sectors, labelled by the two Z logicals: X logical j flips Z logical j *)
toricSectors[code_] := With[{lx = Characters[code["LogicalX"]] /. {"X" -> 1, "I" -> 0}}, AssociationThread[{{1, 1}, {-1, 1}, {1, -1}, {-1, -1}}, Mod[{0 lx[[1]], lx[[1]], lx[[2]], lx[[1]] + lx[[2]]}, 2]]];
(* H = -J Σ A_v - J Σ B_p - h Σ Z_i with J = 1: the stars and plaquettes give -2L^2 at S = {} *)
toricEnergy[L_, order_] := With[{code = QECCode["Toric"[L]]}, Map[With[{sector = toricSector[code, #]},
     -2 L^2 + toricSeries[sector, order] . h^Range[0, order]] &, toricSectors[code]]];
(* check: for L = 2 the four sector ground states are the four lowest levels of the full Hamiltonian on all 2^8 states *)
With[{L = 2, hv = 3/10}, {code = QECCode["Toric"[L]]}, {n = code["Qubits"]}, {zOn = QECPauli[Join[ConstantArray[0, n], #, {0}]]["Matrix"] &},
 {fullH = -Total[QECPauli[Join[#, 0 #, {0}]]["Matrix"] & /@ toricChecks[code, "X"]] - Total[zOn /@ toricChecks[code, "Z"]] - hv Total[zOn /@ IdentityMatrix[n]],
  zBar = zOn /@ (Characters[code["LogicalZ"]] /. {"Z" -> 1, "I" -> 0})},
 Enclose[ConfirmAssert[Max[Abs[KeyValueMap[Function[{s, r},
       Min[Eigenvalues[N[Normal[fullH + 10 (2 IdentityMatrix[2^n] - s . zBar)]]]] - (-2 L^2 + Min[Eigenvalues[N[DiagonalMatrix[#[[1]]] + hv Normal[#[[2]]]]]] &[toricSector[code, r]])], toricSectors[code]]]] < 10^-10], Abort[] &]];
(* the four ground energies for L = 2, 3, 4, to order h^(L+1) *)
toricE = AssociationMap[toricEnergy[#, # + 1] &, {2, 3, 4}];
(* the four energies agree below order h^L; at h^L they split as -a_L h^L (Z1 + Z2) *)
toricA = AssociationMap[Coefficient[toricE[#][{-1, -1}] - toricE[#][{1, 1}], h, #]/4 &, Keys[toricE]];
(* check: the two mixed sectors stay equal, the other two agree with each other below h^L, and the mixed sectors sit at their mean through h^L *)
Enclose[ConfirmAssert[AllTrue[Keys[toricE], Function[L, Expand[toricE[L][{1, -1}] - toricE[L][{-1, 1}]] === 0 &&
      Expand[Normal[Series[toricE[L][{1, 1}] - toricE[L][{-1, -1}], {h, 0, L - 1}]]] === 0 && Expand[Normal[Series[2 toricE[L][{1, -1}] - toricE[L][{1, 1}] - toricE[L][{-1, -1}], {h, 0, L}]]] === 0]]], Abort[] &];
(* the ground energies written lowest power first, the splitting at its own order in the colour of the ring *)
toricTerms[L_] := SortBy[Append[{#, Coefficient[Mean[Values[toricE[L]]], h, #], ""} & /@ Range[0, L + 1], {L, -toricA[L], Row[{" (", Subscript[OverBar["Z"], 1], " + ", Subscript[OverBar["Z"], 2], ")"}]}], First];
(* one row of energies, written out *)
toricShow[L_] := Row[Join[MapIndexed[Function[{t, k}, Row[{If[t[[2]] < 0, If[k === {1}, "\[Minus]", " \[Minus] "], If[k === {1}, "", " + "]], If[t[[3]] === "", Identity, Style[#, toricGreen, Bold] &][Row[{TraditionalForm[Abs[t[[2]]] h^t[[1]]], t[[3]]}]]}]], Select[toricTerms[L], #[[2]] =!= 0 &]], {" + ", TraditionalForm[O[h]^(L + 2)]}]];
(* the table of ground energies for L = 2, 3, 4 *)
Grid[Prepend[{#, QECCode["Toric"[#]]["Distance"], toricShow[#]} & /@ Keys[toricE], {"L", "distance", "the four ground energies / J,  field h in units of J"}],
  Alignment -> Left, Spacings -> {2.5, 1.2}, Dividers -> {None, {2 -> True}}, BaseStyle -> {13, FontFamily -> "Times"}]
```

The split appears exactly at order $h^L$, the green term in the table: a pair must be created, carried once around the torus and annihilated, which takes $L$ powers of $h$, the same $L$ as the code distance. Only straight loops wind at that order, $L$ of them in each direction, so $a_L$ is $L$ times the contribution of a single ring of $L$ stars, the green ring above; this is checked against the full sectors for $L=2,3,4$.

`FindSequenceFunction` finds a closed form that matches every exact value for $L\le14$, and free fermions prove it for every $L$. The ring is a transverse-field Ising chain: each star is a site with field $J$, and the field $h$ couples neighbouring stars. A Jordan-Wigner fermion of momentum $k$ costs $2J\lvert1+(h/J)e^{ik}\rvert$, and in the sector with $\bar Z=s$, where the bond that closes the ring carries the sign $s$ and an even number of stars is flipped, the momenta obey $e^{ikL}=(-1)^{L+1}s$: the two sectors differ only in whether $kL/2\pi$ is an integer or a half-integer. Summed over either set of momenta, only the Fourier components of $\lvert1+(h/J)e^{ik}\rvert$ at multiples of $L$ survive, with opposite signs at odd multiples, so the two ground energies first differ through the components at $e^{\pm iLk}$; their coefficient at order $h^L$ is $\binom{1/2}{L}$, and this is the closed form.

The toric code in a field along $Z$ maps to a transverse-field Ising model (Zarei 2017).

The points are the splitting from numerical diagonalization of the two sector Hamiltonians, the dashed lines its exact leading term $4a_Lh^L$:

```wl
(* one loop around the torus, alone: a ring of L stars joined by L qubits, with the sector's sign on one qubit. At order h^L only straight loops wind, L of them in each direction *)
toricRing[L_, s_] := toricSeries[toricHopping[BitOr[2^(# - 1), 2^Mod[#, L]] & /@ Range[L], If[s == 1, ConstantArray[0, L], UnitVector[L, L]], L], L];
(* a_L of the ring alone *)
toricRingA[L_] := Last[toricRing[L, -1] - toricRing[L, 1]]/2;
(* check: the full code's a_L is L times the ring's *)
Enclose[ConfirmAssert[AllTrue[Keys[toricA], toricA[#] == # toricRingA[#] &]], Abort[] &];
(* the coefficient for every L up to 14, and the closed form that fits all of them *)
toricAList = Table[L toricRingA[L], {L, 2, 14}];
toricAFit = FullSimplify[FunctionExpand[FindSequenceFunction[toricAList, L - 1]], Element[L, Integers] && L >= 2];
(* check: the closed form fits every L *)
Enclose[ConfirmAssert[Table[toricAFit, {L, 2, 14}] === toricAList], Abort[] &];
(* the ring is a transverse-field Ising chain, solved by free fermions: with z = e^(i k), a fermion of momentum k costs 2 J |1 + (h/J) z| = 2 J Sqrt[(1 + x z)(1 + x/z)],
   and the ground energy is -J times the sum of Sqrt[(1 + x z)(1 + x/z)] over the momenta. In the sector with ring sign s, with an even number of stars flipped, e^(i k L) = (-1)^(L + 1) s, so the two sectors differ only in whether k L/(2 Pi) is an integer or a half-integer;
   summed over either set, z^m gives L or L (-1)^(m/L) when L divides m and 0 otherwise, so the two energies differ only through the z^L and z^-L terms, at order h^L *)
toricFermionGap[L_] := With[{c = CoefficientList[Expand[z^L Normal[Series[Sqrt[(1 + x z) (1 + x/z)], {x, 0, L}]]], z]},
   -Total[MapIndexed[With[{m = First[#2] - 1 - L}, If[Divisible[m, L], L (1 - (-1)^(m/L)) #1, 0]] &, c]]];
(* check: the fermion gap starts at x^L and matches a_L for every L up to 14 *)
Enclose[ConfirmAssert[AllTrue[Range[2, 14], With[{g = Expand[toricFermionGap[#]]}, Exponent[g, x, Min] == # && Coefficient[g, x, #] == (-1)^# 2 toricRingA[#]] &]], Abort[] &];
(* for every L: the momentum sums of the z^L and z^-L terms, done for symbolic L, give the order-x^L gap; a_L = L (-1)^L gap/2 *)
toricMomentumSum[m_, phi_] := Sum[Exp[I (2 Pi j + phi) m/L], {j, 0, L - 1}];
(* the order-x^L gap for symbolic L *)
toricGapForm = FullSimplify[-SeriesCoefficient[Sqrt[1 + y], {y, 0, L}] Total[(toricMomentumSum[#, 0] - toricMomentumSum[#, Pi]) & /@ {L, -L}], Element[L, Integers] && L >= 2];
(* check it against every L up to 14 *)
Enclose[ConfirmAssert[AllTrue[Range[2, 14], (toricGapForm /. L -> #) == Coefficient[Expand[toricFermionGap[#]], x, #] &]], Abort[] &];
(* a_L for every L *)
toricAForm = Simplify[L (-1)^L toricGapForm/2, Element[L, Integers] && L >= 2];
(* check: it equals the fitted closed form *)
Enclose[ConfirmAssert[FullSimplify[toricAForm == toricAFit, Element[L, Integers] && L >= 2] && Table[toricAForm, {L, 2, 14}] === toricAList], Abort[] &];
(* a_L at large L *)
toricAsym = Asymptotic[toricAFit, L -> Infinity];
(* the splitting from the lowest level of each full sector, found numerically, against its exact leading term 4 a_L h^L *)
toricLowest[m_] := -First[Eigenvalues[-N[m], 1, Method -> {"Arnoldi", "Criteria" -> "RealPart"}]];
(* the two outer sectors of a code, each as its diagonal and its hopping matrix *)
toricPair[L_] := With[{code = QECCode["Toric"[L]]}, {DiagonalMatrix[SparseArray[#[[1]]]], #[[2]]} & /@ (toricSector[code, toricSectors[code][#]] & /@ {{-1, -1}, {1, 1}})];
(* their splitting at field hv *)
toricSplit[pair_, hv_] := Subtract @@ (toricLowest[#[[1]] + hv #[[2]]] & /@ pair);
(* fields from about 0.05 to 0.32 *)
toricHs = 10.^Range[-1.3, -0.5, 0.1];
(* the splitting at each field for L = 2, 3, 4 *)
toricData = AssociationMap[Function[L, With[{pair = toricPair[L]}, Transpose[{toricHs, toricSplit[pair, #] & /@ toricHs}]]], {2, 3, 4}];
(* check that the computed splitting approaches its leading term 4 a_L h^L as h falls: the ratio's distance from 1 shrinks toward the smallest field and is under 5% there; stop the cell if not *)
Enclose[ConfirmAssert[AllTrue[Keys[toricData], Function[L, With[{r = Abs[#[[2]]/(4 toricA[L] #[[1]]^L) - 1] & /@ toricData[L]}, OrderedQ[r] && First[r] < 0.05]]]], Abort[] &];
(* for each L, the field where the leading term is 10% off the computed splitting, interpolated linearly on log-log axes between the two computed points around it *)
toricOff = AssociationMap[Function[L, With[{r = {Log[#[[1]]], Log[Abs[#[[2]]/(4 toricA[L] #[[1]]^L) - 1]]} & /@ toricData[L]},
     With[{i = First[FirstPosition[r[[All, 2]], _?(# > Log[0.1] &)]]}, Exp[Rescale[Log[0.1], r[[{i - 1, i}, 2]], r[[{i - 1, i}, 1]]]]]]], Keys[toricData]];
(* computed splittings as points, leading terms dashed, circles where the leading term is 10% off *)
toricPlot = Show[ListLogLogPlot[Values[toricData], PlotMarkers -> Automatic, PlotStyle -> ColorData[97] /@ {1, 2, 3}],
   LogLogPlot[Evaluate[4 toricA[#] x^# & /@ Keys[toricData]], {x, 0.04, 0.35}, PlotStyle -> (Directive[Dashed, ColorData[97][#]] & /@ {1, 2, 3})],
   Frame -> True, GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.85], Dashed], PlotRange -> All,
   FrameLabel -> {"field h / J", "splitting of the four ground states / J"}, ImageSize -> 400, LabelStyle -> Directive[Black, 11], ImagePadding -> {{60, 75}, {45, 10}}, PlotRangeClipping -> False,
   Epilog -> {MapThread[Text[Style[Row[{"L = ", #1}], 11, ColorData[97][#2]], {Log[0.35], Log[4 toricA[#1] 0.35^#1]}, {-1.3, 0}] &, {{2, 3, 4}, {1, 2, 3}}],
     MapThread[Text[Style["\[EmptyCircle]", 16, ColorData[97][#2]], {Log[toricOff[#1]], Log[4 toricA[#1] toricOff[#1]^#1]}] &, {{2, 3, 4}, {1, 2, 3}}]}];
(* the plot beside a_L for every L and at large L *)
Grid[{{toricPlot, Column[{Style["for every L", 12, Bold],
      TraditionalForm[Subscript["a", "L"] == toricAForm], Style["at large L", 12, Bold], TraditionalForm[Subscript["a", "L"] \[TildeTilde] toricAsym],
      Style["so the leading term is", 12, Bold], TraditionalForm[HoldForm[4 Subscript["a", "L"] h^L] \[TildeTilde] 4 toricAsym h^L], Row[{"\[EmptyCircle]  leading term 10% off"}]}, Spacings -> 0.8, BaseStyle -> {13, FontFamily -> "Times"}]}},
  Spacings -> 3, Alignment -> Center]
```

The leading term of the splitting falls exponentially with the lattice size, as $4\sqrt{L/\pi}\,J\,(h/J)^L$ at large $L$; at fixed $h$ the higher orders also grow with $L$, so this is the weak-field behaviour: the open circles mark where the leading term is 10% off the computed splitting, at a smaller field for a larger torus. A local field cannot tell the four ground states apart until it acts around the whole torus. The code distance $L$ is also the order at which a field first splits them, which is the sense in which the toric code protects its two logical qubits.

## The AKLT ring: from a matrix-product state to an exact ground state

A ring of $n$ spin-1 sites is given as a matrix-product state whose bonds carry only two states: one $2\times2\times3$ tensor, repeated on every site, fixes all $3^n$ amplitudes. Without ever writing those amplitudes out, is it an exact ground state of the Affleck-Kennedy-Lieb-Tasaki (AKLT) Hamiltonian, and how fast do the spin correlations $C(r)=\langle S^z_1S^z_{1+r}\rangle$ decay with the distance $r$?

With $\mathbf S_i$ the spin-1 operators of site $i$ and $P_2^{(i,i+1)}$ the projector of two neighbors onto total spin 2, the Hamiltonian on the ring ($n+1\equiv1$) and the state, with $m_i\in\{1,0,-1\}$ and $\sigma^\pm$, $\sigma^z$ the $2\times2$ Pauli matrices, are

$$
\hat H=\sum_{i=1}^{n}P_2^{(i,i+1)}=\sum_{i=1}^{n}\Big[\frac12\,\mathbf S_i\cdot\mathbf S_{i+1}+\frac16\,(\mathbf S_i\cdot\mathbf S_{i+1})^2+\frac13\Big],\qquad
|\psi\rangle=\sum_{m_1\dots m_n}\operatorname{Tr}\big(A^{m_1}\cdots A^{m_n}\big)\,|m_1\cdots m_n\rangle,
$$

$$
A^{1}=\sqrt{\frac23}\,\sigma^+,\qquad A^{0}=-\sqrt{\frac13}\,\sigma^z,\qquad A^{-1}=-\sqrt{\frac23}\,\sigma^- .
$$

$\hat H$ is a sum of projectors, so $\langle\hat H\rangle\ge0$ and any state with $\langle\hat H\rangle=0$ is a ground state. The transfer matrix $\sum_mA^m\otimes\overline{A^m}$, with $S^z$ weighting it on the two chosen sites, gives $C(r)$ in closed form with the ring size $n$ and the distance $r$ left as symbols, and its limit $n\to\infty$ gives the infinite chain:

```wl
(* the AKLT tensor: one 2 × 2 matrix for each spin-1 state m = 1, 0, -1 *)
akltAm = {Sqrt[2/3] {{0, 1}, {0, 0}}, -Sqrt[1/3] {{1, 0}, {0, -1}}, -Sqrt[2/3] {{0, 0}, {1, 0}}};
(* the same tensor with the two bond indices first and the spin index last *)
akltA = Transpose[akltAm, {3, 1, 2}];
(* transfer matrices of one site: plain, and weighted by the S^z values 1, 0, -1 *)
akltE[w_] := w . (KroneckerProduct[#, Conjugate[#]] & /@ akltAm);
(* the spin correlation C(r) = <S^z_1 S^z_(1+r)> on a ring of n sites, exact *)
akltC = Simplify[Tr[akltE[{1, 0, -1}] . MatrixPower[akltE[{1, 1, 1}], r - 1] . akltE[{1, 0, -1}] . MatrixPower[akltE[{1, 1, 1}], n - r - 1]]/Tr[MatrixPower[akltE[{1, 1, 1}], n]],
   Element[{r, n}, Integers] && 1 <= r < n];
(* its limit on the infinite chain *)
akltCInfinite = Limit[akltC /. n -> 2 m, m -> Infinity, Assumptions -> Element[r, Integers] && r >= 1];
(* as functions, so plotting loops over n and r leave them intact *)
akltCAt = Function[{nn, x}, Evaluate[akltC /. {n -> nn, r -> x}]];
akltCInfiniteAt = Function[x, Evaluate[akltCInfinite /. r -> x]];
(* |C(r)| on the infinite chain *)
akltCInfiniteAbs = Simplify[Abs[akltCInfinite], Element[r, Integers] && r >= 1];
(* the transfer-matrix eigenvalues and both formulas for C(r) *)
Column[{Row[{"transfer-matrix eigenvalues: ", TraditionalForm[Eigenvalues[akltE[{1, 1, 1}]]]}],
  Row[{Style["C(r) = ", Italic], TraditionalForm[akltC]}], Row[{"infinite chain:  ", Style["C(r) = ", Italic], TraditionalForm[akltCInfinite]}]}, Spacings -> 1.2]
```

Every quantity is a closed network: the ring of $A$ joined to its mirror ring of $\overline{A}$ at every spin-1 leg gives $\langle\psi|\psi\rangle$, and inserting $P_2$ on one bond, or $S^z$ on two sites, gives the energy and $C(r)$. Each network contracts exactly to one number at a cost that grows only linearly with $n$, so the control offers rings of $n=6$, $12$ and $24$ sites, and the same contraction stays exact for rings of hundreds of sites. The drawings show the energy network, with $P_2$ joining sites 1 and 2, and the correlation network for the chosen $r$, with $S^z$ on sites 1 and $1+r$; that $r$ is marked in red on the plot. In the plot the markers are $|C(r)|$ for $r\le n/2$, the dashed line is the ring formula and the dotted line the infinite-chain law $\frac43\,3^{-r}$, and the energy is in the plot label:

```wl
(* the spin-1 operators S^x, S^y, S^z of one site *)
akltS = Normal[QuantumOperator[#[1]]["MatrixRepresentation"]] & /@ {"JX", "JY", "JZ"};
(* S^z *)
akltSz = Last[akltS];
(* S_1 · S_2 on two neighboring sites *)
akltSS = Total[KroneckerProduct[#, #] & /@ akltS];
(* the projector of two sites onto total spin 2; the AKLT Hamiltonian is the sum of these over the bonds *)
akltP2 = (akltSS + IdentityMatrix[9]) . (akltSS + 2 IdentityMatrix[9])/6;
(* the closed network: n tensors and their n conjugates joined at every site, with the operators inserted between them *)
akltClosed[n_, ops_] := With[{opSites = Flatten[Last /@ ops]}, TensorNetwork[Join[ConstantArray[akltA, n], ConstantArray[Conjugate[akltA], n], First /@ ops],
    Join[Table[{i, Mod[i, n] + 1, 2 n + i}, {i, n}], Table[{n + i, n + Mod[i, n] + 1, If[MemberQ[opSites, i], 3 n + i, 2 n + i]}, {i, n}], Join[3 n + #, 2 n + #] & /@ (Last /@ ops)]]];
(* contract it: the energy n <P_2> and |C(r)| for r up to n/2 *)
akltData[n_] := With[{norm = TensorNetworkContract[akltClosed[n, {}]]},
   {Simplify[n TensorNetworkContract[akltClosed[n, {{ArrayReshape[akltP2, {3, 3, 3, 3}], {1, 2}}}]]/norm],
    Table[{r, Abs[Simplify[TensorNetworkContract[akltClosed[n, {{akltSz, {1}}, {akltSz, {1 + r}}}]]/norm]]}, {r, n/2}]}];
(* the angle of site i in the drawing *)
akltAngle[n_, i_] := 2 Pi i/n;
(* the network drawn: kets outside, conjugates inside, the operators in red *)
akltDraw[n_, ops_, size_] := With[{opSites = Flatten[Last /@ ops], net = akltClosed[n, ops]},
   With[{opEdges = Join[3 n + #, 2 n + #] & /@ (Last /@ ops)},
    RawBoxes[ToBoxes[net["Hypergraph", VertexLabels -> Join[Table[2 n + i -> i, {i, opSites}], Table[k -> None, {k, Complement[Join[Range[3 n], 3 n + opSites], 2 n + opSites]}]], EdgeLabels -> None, ImageSize -> size,
      EdgeStyle -> Join[Table[{i, Mod[i, n] + 1, 2 n + i} -> Directive[ColorData[97][1], Opacity[0.6]], {i, n}],
        Table[{n + i, n + Mod[i, n] + 1, If[MemberQ[opSites, i], 3 n + i, 2 n + i]} -> Directive[ColorData[97][3], Opacity[0.6]], {i, n}],
        Thread[opEdges -> Directive[Red, Opacity[0.9], AbsoluteThickness[5]]]],
      VertexCoordinates -> Join[Table[i -> 1.3 {Cos[2 Pi (i - 1/2)/n], Sin[2 Pi (i - 1/2)/n]}, {i, n}], Table[n + i -> 0.7 {Cos[2 Pi (i - 1/2)/n], Sin[2 Pi (i - 1/2)/n]}, {i, n}],
        Table[2 n + i -> If[MemberQ[opSites, i], 1.15, 1] {Cos[akltAngle[n, i]], Sin[akltAngle[n, i]]}, {i, n}],
        Table[3 n + i -> 0.85 {Cos[akltAngle[n, i]], Sin[akltAngle[n, i]]}, {i, opSites}]]]]]]];
(* P_2 on sites 1 and 2 *)
akltP2Op = {{ArrayReshape[akltP2, {3, 3, 3, 3}], {1, 2}}};
(* S^z on sites 1 and 1 + r *)
akltSzOps[r_] := {{akltSz, {1}}, {akltSz, {1 + r}}};
(* one view: the energy network, the correlation network, and |C(r)| contracted against both formulas *)
akltView[n_, akltR_] := With[{res = akltResults[n]}, Grid[{{
    Labeled[akltEnergyDraw[n], Style[Column[{Row[{"\[LeftAngleBracket]\[Psi]|", OverHat["H"], "|\[Psi]\[RightAngleBracket] = n \[LeftAngleBracket]\[Psi]|", Subsuperscript["P", 2, "(1,2)"], "|\[Psi]\[RightAngleBracket]"}],
        "red: the projector on one bond"}, Alignment -> Center], 12, FontFamily -> "Helvetica"], Top],
    Labeled[akltDraw[n, akltSzOps[akltR], 150], Style[Column[{Row[{"\[LeftAngleBracket]\[Psi]|", Subsuperscript["S", 1, "z"], Subsuperscript["S", 1 + akltR, "z"], "|\[Psi]\[RightAngleBracket],  r = ", akltR}],
        Row[{"red: ", Superscript["S", "z"], " on two sites"}]}, Alignment -> Center], 12, FontFamily -> "Helvetica"], Top],
    ListLogPlot[{res[[2]], Table[{x, Abs[akltCAt[n, x]]}, {x, 1, n/2, 1/20}], Table[{x, Abs[akltCInfiniteAt[x]]}, {x, 1, Max[akltRings]/2, 1/20}]}, Joined -> {False, True, True},
     PlotStyle -> {ColorData[97][1], Directive[ColorData[97][1], Dashed], Directive[Gray, Dotted]}, PlotMarkers -> {Automatic, None, None},
     PlotLegends -> Placed[{Row[{"contracted, ring of n = ", n}], "ring formula |C(r)|", Row[{"infinite chain  ", TraditionalForm[akltCInfiniteAbs]}]}, {Left, Bottom}],
     PlotRange -> {{1/2, Max[akltRings]/2 + 1/2}, {akltFloor, 1}}, Frame -> True, Epilog -> {Red, PointSize[0.025], Point[{akltR, Log[res[[2, akltR, 2]]]}]},
     FrameLabel -> {"distance r between the two sites", Row[{"spin correlation  |\[LeftAngleBracket]", Subsuperscript["S", 1, "z"], Subsuperscript["S", "1+r", "z"], "\[RightAngleBracket]|"}]},
     PlotLabel -> Row[{"\[LeftAngleBracket]", OverHat["H"], "\[RightAngleBracket] = ", res[[1]]}], ImageSize -> 300]}}, Spacings -> 2, Alignment -> Center]];
(* the ring sizes offered *)
akltRings = {6, 12, 24};
(* energy and correlations for each ring *)
akltResults = AssociationMap[akltData, akltRings];
(* the plot reaches down to the smallest contracted correlation, on the largest ring *)
akltFloor = Min[akltResults[Max[akltRings]][[2, All, 2]]]/2;
(* the energy network of each ring *)
akltEnergyDraw = AssociationMap[akltDraw[#, akltP2Op, 150] &, akltRings];
(* every view, computed once *)
akltViews = Association[Flatten[Table[{n, r} -> akltView[n, r], {n, akltRings}, {r, n/2}]]];
(* choose n and r *)
With[{akltViews = akltViews}, Manipulate[akltViews[{akltN, Min[akltRr, akltN/2]}],
  Grid[{{"ring size n", Control[{{akltN, First[akltRings], ""}, akltRings, SetterBar}]}, {"distance r", Dynamic[SetterBar[Dynamic[akltRr], Range[akltN/2]]]}}, Alignment -> {{Right, Left}, Center}],
  {{akltRr, 2}, ControlType -> None}]]
```

Contracting the ring with its mirror image gives an energy of exactly zero for each ring offered, so the two-state bonds hold an exact ground state of the AKLT chain, and the state's $3^n$ amplitudes are never written out. The correlations fall by a factor of three per site with alternating sign, a correlation length of $1/\ln3$ sites. The contracted values sit on the ring formula, which follows the infinite-chain line until near $r=n/2$. There the correlation reaching the other way round the ring, the term $(-1/3)^{n-r}$, has the same sign on an even ring, adds to it, and bends the curve up; on a larger ring the bend moves out to larger $r$.

## A parametric amplifier across threshold, with no photon cutoff

A single mode with annihilation operator $\hat a$ is pumped at twice its frequency, so in the frame of the pump it evolves under $\hat H=\Delta\,\hat a^\dagger\hat a+\frac g2\left(\hat a^{\dagger2}+\hat a^2\right)$, with detuning $\Delta$ and pump strength $g$. Below threshold, $|g|<\Delta$, the pump creates photon pairs and takes them back, and the state returns to the vacuum periodically. Above threshold, $|g|>\Delta$, the pairs accumulate and the photon number grows without bound, so a truncated Fock space must fail sooner or later. Starting from the vacuum, what is the exact amplitude $\langle 2k|\,\mathcal U\,|0\rangle$, with $\mathcal U=e^{-i\hat Ht}$, of finding $2k$ photons at time $t$, below threshold, at threshold and above it?

The Hamiltonian is a combination of $\hat K_+=\hat a^{\dagger2}/2$, $\hat K_-=\hat a^2/2$ and $\hat K_0=(\hat a^\dagger\hat a+\frac12)/2$, which close into the su(1,1) algebra, so the SU(1,1) disentangling theorem brings $\mathcal U$ exactly into normal order, $\mathcal U=e^{\alpha_+\hat K_+}e^{\alpha_0\hat K_0}e^{\alpha_-\hat K_-}$. On the vacuum only its $\hat a^{\dagger2}$ exponential acts, so each $\langle 2k|\mathcal U|0\rangle$ is a single term. The first cell orders $\mathcal U$ with `BosonicExpOrder` and takes $\langle 2k|\mathcal U|0\rangle$ for symbolic $\Delta$, $g$ and $t$ with `BosonicMatrixElement`; at threshold it sets $g=\Delta$ before ordering. It checks the ordered factors against the same factors read off the $2\times2$ matrix of $e^{-i\hat Ht}$ in the representation $\hat K_0=\sigma_z/2$, $\hat K_+=\sigma_+$, $\hat K_-=-\sigma_-$, which multiplies like the operators themselves. It then simplifies $\mathcal U$, the vacuum probability and the ratios $\langle 2k|\mathcal U|0\rangle/\langle 0|\mathcal U|0\rangle$ below, at and above threshold, with $\lambda=\sqrt{\Delta^2-g^2}$ below threshold and $\kappa=\sqrt{g^2-\Delta^2}$ above it:

```wl
(* one bosonic mode: its creation and annihilation operators *)
paVars = FieldVariables[];
(* the creation and annihilation operators by name *)
{paAd, paA} = Flatten[paVars];
(* the degenerate parametric amplifier: detuning Δ and pump g *)
paH[gg_] := Δ paAd ** paA + gg/2 (paAd ** paAd + paA ** paA);
(* <2k|e^(-i H t)|0> for k = 0, 1, 2, symbolic in Δ, g and t; at threshold g = Δ is set before ordering *)
paAmp = Table[BosonicMatrixElement[{2 k, 0}, Exp[-I t paH[g]], paVars], {k, 0, 2}];
paThreshold = FullSimplify[Table[BosonicMatrixElement[{2 k, 0}, Exp[-I t paH[Δ]], paVars], {k, 0, 2}], Δ > 0 && t > 0];
(* e^(-i H t) in normal order *)
paOrdered = BosonicExpOrder[Exp[-I t paH[g]], paVars];
(* the coefficient of op^2 in the exponent that holds it, and the base b of b^(a†a), which comes in normal order as :exp((b - 1) a†a): *)
paSquare[op_] := With[{sq = GeneralizedPower[NonCommutativeMultiply, op, 2]}, First @ Cases[paOrdered, Power[E, x_] /; ! FreeQ[x, sq] :> Coefficient[x, sq], Infinity]];
(* its three factors *)
paFactors = {paSquare[paAd], First @ Cases[paOrdered, Power[E, x_] /; ! FreeQ[x, paAd ** paA] :> 1 + Coefficient[x, paAd ** paA], Infinity], paSquare[paA]};
(* the same factors from the 2x2 representation K0 = σz/2, K+ = σ+, K- = -σ-, and <0|U|0>^2 = e^(i Δ t) / M22 *)
paFormula = With[{M = MatrixExp[-I t {{Δ, g}, {-g, -Δ}}]}, {M[[1, 2]], 2, -M[[2, 1]], 2 E^(I Δ t)}/(2 M[[2, 2]])];
(* 40 random points (g, t) *)
paPoints = RandomReal[{0, 2}, {40, 2}] . {{1, 0}, {0, 10}};
(* check: the factors agree with the 2×2 formula at those points, with Δ = 1 *)
paFormulaCheck = Max[Abs[(Append[paFactors, paAmp[[1]]^2] - paFormula) /. {Δ -> 1., g -> #1, t -> #2}] & @@@ paPoints] < 10^-10;
(* |<0|U|0>|^2 and the ratios <2|U|0>/<0|U|0>, <4|U|0>/<0|U|0> in one regime, written back in g *)
paRegime[amps_, as_, back_] := Simplify[FullSimplify[{ComplexExpand[Abs[amps[[1]]]^2] /. Sinc[x_] :> Sin[x]/x, amps[[2]]/amps[[1]], amps[[3]]/amps[[1]]}, as] //. back, as] //. back;
(* below, at and above threshold *)
paTable = {
   paRegime[paAmp /. g -> Sqrt[Δ^2 - λ^2], 0 < λ < Δ && t > 0, {Sqrt[Δ^2 - λ^2] -> g, Sqrt[(Δ - λ) (Δ + λ)] -> g, λ^2 - Δ^2 -> -g^2, Δ^2 - λ^2 -> g^2}],
   paRegime[paThreshold, Δ > 0 && t > 0, {}],
   paRegime[paAmp /. g -> Sqrt[Δ^2 + κ^2], κ > 0 && Δ > 0 && t > 0, {Sqrt[Δ^2 + κ^2] -> g, Δ^2 + κ^2 -> g^2}]};
(* e^(-i H t) in normal order in one regime *)
paUnit[gg_, as_, back_] := Simplify[Simplify[BosonicExpOrder[Exp[-I t paH[gg]], paVars, Assumptions -> as], as] /. Sinc[x_] :> Sin[x]/x, as] /. back;
(* below, at and above threshold *)
paU = {
   paUnit[Sqrt[Δ^2 - λ^2], 0 < λ < Δ && t > 0, Sqrt[Δ^2 - λ^2] -> g],
   paUnit[Δ, Δ > 0 && t > 0, {}],
   paUnit[Sqrt[Δ^2 + κ^2], κ > 0 && Δ > 0 && t > 0, Sqrt[Δ^2 + κ^2] -> g]};
(* the ordered evolution, the check, and the amplitudes in each regime *)
Column[{
  Grid[MapThread[{#1, Row[{Style["𝒰", Italic], " = "}], TraditionalForm[#2]} &, {{"below threshold", "at threshold", "above threshold"}, paU}], Alignment -> Left, Spacings -> {1, 1.6}],
  Row[{"normal order from BosonicExpOrder matches the 2×2 representation on both sides of threshold: ", paFormulaCheck}],
  Grid[Prepend[MapThread[Prepend, {Map[TraditionalForm, Transpose[paTable], {2}],
      {Row[{"|⟨0|", Style["𝒰", Italic], "|0⟩|²"}],
       Row[{"⟨2|", Style["𝒰", Italic], "|0⟩ / ⟨0|", Style["𝒰", Italic], "|0⟩"}],
       Row[{"⟨4|", Style["𝒰", Italic], "|0⟩ / ⟨0|", Style["𝒰", Italic], "|0⟩"}]}}],
     {"", Row[{"below threshold, ", TraditionalForm[HoldForm[λ == Sqrt[Δ^2 - g^2]]]}], Row[{"at threshold, ", TraditionalForm[HoldForm[g == Δ]]}], Row[{"above threshold, ", TraditionalForm[HoldForm[κ == Sqrt[g^2 - Δ^2]]]}]}],
   Dividers -> {{False, True}, {False, True}}, Spacings -> {2, 1.4}, Alignment -> Left]},
  Spacings -> 1.5, BaseStyle -> {13, FontFamily -> "Helvetica"}]
```

The second cell plots these exact probabilities against the same evolution in a Fock space truncated at 3000 photons. The vacuum reaches only even photon numbers, so the cell diagonalizes the truncated Hamiltonian once in that sector for each pump strength, and every time is then a phase on each eigenvector. Above threshold it also finds when the truncated evolution first leaves the exact lines by more than $10^{-3}$, for cutoffs of 300 and 3000 photons:

```wl
(* the exact amplitudes at g/Δ = r, with Δ = 1 *)
paExact[r_] := If[r == 1, paThreshold /. Δ -> 1, paAmp /. {Δ -> 1, g -> r}];
(* the photon cutoff of the comparison *)
paCut = 3000;
(* truncated H in the even sector |2j>, j = 0..cut/2, diagonalized once: |<0|U|0>|^2, |<2|U|0>|^2, |<4|U|0>|^2 at every time *)
paTrunc[cut_, r_, τs_] := With[{j = Range[0, cut/2]}, With[{off = r/2 Sqrt[(2 Most[j] + 1) (2 Most[j] + 2)]},
   With[{es = Eigensystem[N[Normal[SparseArray[{Band[{1, 1}] -> 2 j, Band[{1, 2}] -> off, Band[{2, 1}] -> off}]]]]},
    Abs[Transpose[es[[2, All, 1 ;; 3]]] . (Exp[-I es[[1]] #] es[[2, All, 1]])]^2 & /@ τs]]];
(* first time the truncated evolution departs from the exact lines by more than 10^-3, above threshold *)
paLeave[cut_] := With[{τs = Range[0.05, 8, 0.05]}, With[{gap = Max /@ Abs[paTrunc[cut, 3/2, τs] - Table[Abs[paExact[3/2] /. t -> τ]^2, {τ, τs}]]},
    N[Round[100 τs[[First[FirstPosition[gap, _?(# > 10^-3 &)]]]]]/100]]];
(* one panel: exact probabilities as lines, truncated ones as markers *)
paPanel[r_] := With[{ex = paExact[r], τs = Range[0.25, 8, 0.25]},
   Show[Plot[Evaluate[Abs[ex /. t -> τ]^2], {τ, 0, 8}, PlotRange -> {0, 1.02},
     PlotLegends -> (Row[{"|⟨", #, "|", Style["𝒰", Italic], "|0⟩|²"}] & /@ {0, 2, 4})],
    ListPlot[Transpose[MapThread[Function[{τ, ps}, {τ, #} & /@ ps], {τs, paTrunc[paCut, r, τs]}]], PlotMarkers -> {Automatic, 6}],
    Frame -> True, FrameLabel -> {"Δ t", "probability"}, GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin], AspectRatio -> 1/2,
    PlotLabel -> Row[{"g/Δ = ", Style[TraditionalForm[r], FractionBoxOptions -> {Beveled -> True}], Switch[Sign[r - 1], -1, ", below threshold", 0, ", at threshold", 1, ", above threshold"]}], ImageSize -> 300]];
(* below, at and above threshold *)
paPanels = paPanel /@ {1/2, 1, 3/2};
(* the three panels, one legend, and where the truncation fails *)
Labeled[Legended[PlotGrid[{First /@ paPanels}, ImageSize -> 750], legendBelow[Last[Last[paPanels]]]],
  Column[{Style["lines: exact amplitudes, no cutoff;   markers: truncated at 3000 photons", 13, FontFamily -> "Helvetica"],
    Style[Row[{"at g/Δ = 3/2 the truncated evolution leaves the exact lines at Δ t = ", paLeave[300], " with 300 photons and at Δ t = ", paLeave[paCut], " with 3000"}], 12, FontFamily -> "Helvetica"]}, Alignment -> Center], Top]
```

Below threshold $\lambda$ is real: every probability is periodic, and the state returns to the vacuum, up to a phase, whenever $\lambda t$ is a multiple of $\pi$. The photon number stays bounded there, so the truncated evolution sits on the exact lines. At threshold $\lambda=0$ and the vacuum probability falls only algebraically, as $1/\sqrt{1+\Delta^2t^2}$. The mean photon number there grows only as $\Delta^2t^2$, so even the truncated evolution holds over the times shown. Above threshold the oscillation in $\lambda t$ becomes growth in $\kappa t$, and the vacuum probability falls exponentially as pairs pile up. The mean photon number, $(g/\kappa)^2\sinh^2\kappa t$ with $\kappa=\sqrt{g^2-\Delta^2}$, grows exponentially too, so even 3000 photons leave the exact lines within the times shown. Ten times as many photons hold only a little longer, as the times above the panels show, because a cutoff that grows tenfold is passed after a fixed extra stretch of exponential growth. The exact amplitudes need no cutoff at all.

## A heralded two-photon phase gate: its best success for every phase

The goal is a nonlinear phase gate on one light mode, which multiplies only the two-photon term by a phase:

$$
c_0|0\rangle+c_1|1\rangle+c_2|2\rangle\;\longmapsto\;c_0|0\rangle+c_1|1\rangle+e^{i\phi}c_2|2\rangle .
$$

Photons do not interact, and a phase shifter multiplies $|n\rangle$ by $e^{in\alpha}$, rotating every term together. One auxiliary photon and a detector that must count it again can fake the interaction (Knill, Laflamme and Milburn). The signal enters wire 1 of the network below, the auxiliary photon wire 2, and wire 3 is empty, and we keep only the runs in which wires 2 and 3 read 1 and 0 again. We want, for every input,

$$
\left(\mathbb 1\otimes\langle1\rvert\otimes\langle0\rvert\right)\hat U\left(c_0|0\rangle+c_1|1\rangle+c_2|2\rangle\right)|1\rangle|0\rangle
= A_0\left(c_0|0\rangle+c_1|1\rangle+e^{i\phi}c_2|2\rangle\right),
$$

so that the gate succeeds with probability $p=|A_0|^2$, whatever $c_0$, $c_1$, $c_2$ are. How large can $p$ be for a given $\phi$?

With every setting symbolic, `QuantumInterferometer` gives the left side in the network's own angles and phases:

```wl
(* three beam splitters and a phase shift on three modes *)
pgGate = QuantumInterferometer[{"BS"[θ1, β1] -> {2, 3}, "BS"[θ2, β2] -> {1, 2}, "BS"[θ3, β3] -> {2, 3}, "PS"[α] -> 1}, 3];
(* every angle real *)
pgReals = Element[{θ1, θ2, θ3, β1, β2, β3, α}, Reals];
(* the network drawn with its input and heralded output *)
With[{x1 = Max[pgGate["Layers"]] + 0.75, ket = TraditionalForm[Ket[{#}]] &, cf = TraditionalForm[Subscript[c, #]] &},
   pgGate["Diagram", "ShowParameters" -> True, "ModeLabels" -> False, PlotRange -> {{-2.3, x1 + 3.3}, {-3.5, -0.4}},
    Epilog -> {MapThread[Text[Style[#2, 13], {0.1, -#1}, {1, 0}] &, {{1, 2, 3},
       {Row[{cf[0], ket[0], " + ", cf[1], ket[1], " + ", cf[2], ket[2]}], ket[1], ket[0]}}],
      MapThread[Text[Style[#2, 13], {x1 + 0.1, -#1}, {-1, 0}] &, {{1, 2, 3},
       {Row[{TraditionalForm[Subscript[A, 0]], "(", cf[0], ket[0], " + ", cf[1], ket[1], " + ", TraditionalForm[E^(I ϕ)], cf[2], ket[2], ")"}], ket[1], ket[0]}}]},
    ImageSize -> 760]]
```

The network takes the input $|m,1,0\rangle$, $m$ signal photons on wire 1 and the auxiliary photon on wire 2, to every detector reading $|n_1,n_2,n_3\rangle$ with $n_1+n_2+n_3=m+1$:

$$
|m,1,0\rangle\;\longmapsto\;\sum_{n_1+n_2+n_3=m+1}A_m(n_1,n_2,n_3)\,|n_1,n_2,n_3\rangle .
$$

Each amplitude $A_m(n_1,n_2,n_3)$ is a permanent of the network's $3\times3$ unitary $U$. With one auxiliary photon it is a sum with one term for each wire $k$ the auxiliary photon can leave by, weighted by $U_{k2}$, while the $m$ signal photons supply the powers of the first column. The cell builds that sum from the unitary `QuantumInterferometer` returns and checks it against every amplitude up to three signal photons:

```wl
(* every outcome |m,1,0⟩ → |n1,n2,n3⟩ from a unitary u: one term for each wire k the auxiliary photon leaves by *)
pgAmp[u_][m_, n_List] := Sqrt[m!/Times @@ (n!)] Sum[n[[k]] u[[k, 2]] Times @@ (u[[All, 1]]^(n - UnitVector[3, k])), {k, 3}];
(* for this network's unitary *)
pgAll = pgAmp[pgGate["Unitary"]];
(* the sum against QuantumInterferometer: every outcome, up to three signal photons *)
Enclose[ConfirmAssert[AllTrue[Flatten[Table[FullSimplify[pgGate["Amplitude", {m, 1, 0} -> n] - pgAll[m, n], pgReals],
      {m, 0, 3}, {n, Select[Tuples[Range[0, m + 1], 3], Total[#] == m + 1 &]}]], # === 0 &]], Abort[] &];
(* the splitter angles written with subscripts, as the formulas print them *)
pgSub = Thread[{θ1, θ2, θ3, β1, β2, β3} -> (Subscript @@@ {{θ, 1}, {θ, 2}, {θ, 3}, {β, 1}, {β, 2}, {β, 3}})];
(* the general amplitude, and the unitary *)
With[{sub = pgSub, ns = Subscript[n, #] & /@ Range[3]},
 Column[{TraditionalForm[(Subscript[A, m] @@ ns) == pgAmp[Array[Subscript[U, ##] &, {3, 3}]][m, ns]],
   TraditionalForm[HoldForm[U] == MatrixForm[pgGate["Unitary"] /. sub]]}, Spacings -> 1.5]]
```

The heralded reading keeps only $(n_1,n_2,n_3)=(m,1,0)$: the signal stays on wire 1 and wires 2 and 3 read 1 and 0 again. For $m=0,1,2$ its amplitudes multiply $c_0|0\rangle$, $c_1|1\rangle$ and $c_2|2\rangle$:

```wl
(* the heralded reading keeps n = (m, 1, 0): one bracket for each signal photon number m *)
pgCoef = Table[FullSimplify[pgGate["Amplitude", {m, 1, 0} -> {m, 1, 0}], pgReals], {m, 0, 2}];
(* check: the same as the sum *)
Enclose[ConfirmAssert[AllTrue[Range[0, 2], FullSimplify[pgCoef[[# + 1]] - pgAll[#, {#, 1, 0}], pgReals] === 0 &]], Abort[] &];
(* the three brackets *)
With[{sub = pgSub},
 Grid[MapThread[{TraditionalForm[Subscript[c, #1] Ket[{#1}]], ":", TraditionalForm[Subscript[A, #1][#1, 1, 0]], "=", TraditionalForm[#2 /. sub]} &, {Range[0, 2], pgCoef}],
  Alignment -> Left, Spacings -> {0.8, 1.2}, BaseStyle -> 12]]
```

For every input, $A_1(1,1,0)$ must equal $A_0(0,1,0)$, which is the success amplitude $A_0$, and $A_2(2,1,0)$ must equal $e^{i\phi}A_0$. Only $\beta_1-\beta_3$ enters and $\beta_2$ not at all; the requirements fix the signal's own path through the network and tie the two outer splitters together, which leaves the success probability:

```wl
(* only beta1 - beta3 enters, and beta2 not at all *)
Enclose[ConfirmAssert[Simplify[D[pgCoef, β2]] === {0, 0, 0} && Simplify[D[pgCoef, β1] + D[pgCoef, β3]] === {0, 0, 0}], Abort[] &];
(* bracket m = path^m A0 + m path^(m-1) swap, path = U11, swap = U12 U21, A0 = U22: the signal stays on its own path, or one signal photon swaps with the auxiliary one *)
pgU = pgGate["Unitary"];
pgPath = pgU[[1, 1]];
pgSwap = pgU[[1, 2]] pgU[[2, 1]];
(* check: the first bracket is U22 *)
Enclose[ConfirmAssert[Simplify[pgU[[2, 2]] - pgCoef[[1]], pgReals] === 0], Abort[] &];
(* check: the bracket formula for m = 0, 1, 2 *)
Enclose[ConfirmAssert[AllTrue[Range[0, 2], Simplify[pgCoef[[# + 1]] - (pgPath^# pgCoef[[1]] + # pgPath^(# - 1) pgSwap), pgReals] === 0 &]], Abort[] &];
(* second bracket = first and third = e^(i phi) times first, for every input *)
pgRoots = Solve[{\[FormalP] \[FormalA] + \[FormalS] == \[FormalA], \[FormalP]^2 \[FormalA] + 2 \[FormalP] \[FormalS] == E^(I ϕ) \[FormalA]}, {\[FormalP], \[FormalS]}];
(* check: each root has swap = (1 - path) A0 *)
Enclose[ConfirmAssert[AllTrue[pgRoots, Simplify[\[FormalS] - (1 - \[FormalP]) \[FormalA] /. #] === 0 &]], Abort[] &];
(* path is an entry of a unitary, so |path| <= 1: keep the root inside the unit disk for every phase *)
pgPathValue = SelectFirst[\[FormalP] /. pgRoots, Function[root, AllTrue[Range[0.05, 2 Pi - 0.05, 0.05], Abs[root /. ϕ -> #] <= 1 &]]];
(* swap = (1 - path) A0 fixes A0 = U22; solving for e^(i (beta1 - beta3)) and asking it to have size 1 ties the outer splitters *)
pgSuccess = FullSimplify[ComplexExpand[Abs[pgSwap/(1 - pgPath)]^2], pgReals];
(* e^(i (β1 - β3)) solved from swap = (1 - path) U22 *)
pgPhase = \[FormalX] /. First[Solve[(pgU[[2, 2]] /. E^(I β1 - I β3) -> \[FormalX]) == pgSwap/(1 - pgPath), \[FormalX]]];
(* its size being 1 fixes tan θ1 tan θ3 *)
pgTie = FullSimplify[ComplexExpand[Abs[Apart[Simplify[pgPhase Tan[θ1] Tan[θ3]], E^(I α)]]], pgReals];
(* the settings these conditions give, at three numeric phases: the brackets come out as A0 (1, 1, e^(i phi)) *)
pgSettings[phase_] := With[{t = pgPathValue /. ϕ -> phase}, With[{set = {θ2 -> ArcCos[Abs[t]], α -> Arg[t], β2 -> 0, β3 -> 0}},
    With[{set2 = Join[set, {θ1 -> ArcTan[Sqrt[pgTie /. set]], θ3 -> ArcTan[Sqrt[pgTie /. set]]}]}, Append[set2, β1 -> Arg[pgPhase /. set2]]]]];
(* check at three phases *)
Enclose[ConfirmAssert[AllTrue[N[{Pi/3, Pi, 5}], Max[Abs[(pgCoef/First[pgCoef] /. pgSettings[#]) - {1, 1, E^(I #)}]] < 10^-8 &]], Abort[] &];
(* the two conditions and the success probability *)
Grid[{{Row[{"condition: ", Ket[{2}], " gains the phase ", TraditionalForm[Exp[I ϕ]]}], TraditionalForm[pgPath == pgPathValue]},
   {Row[{"condition: ", Ket[{1}], " is left unchanged"}], TraditionalForm[Tan[θ1] Tan[θ3] == pgTie]},
   {"result: success probability", TraditionalForm[HoldForm[Abs[Subscript[A, 0]]^2] == pgSuccess]}},
  Alignment -> {{Left, Left}, Center}, Spacings -> {2, 1.5}, Dividers -> {{2 -> True}, None}, BaseStyle -> 14]
```

With the product $\tan\theta_1\tan\theta_3$ fixed, $\cos^2\theta_1\cos^2\theta_3$ is largest for equal outer splitters, $\theta_1=\theta_3$. The best success for every phase, with KLM's own network run through `QuantumInterferometer` for comparison:

```wl
(* largest cos^2 th1 cos^2 th3 when tan th1 tan th3 is fixed *)
pgSym = Maximize[{\[FormalU] \[FormalV], (1 - \[FormalU]) (1 - \[FormalV]) == \[FormalK]^2 \[FormalU] \[FormalV] && 0 < \[FormalU] <= 1 && 0 < \[FormalV] <= 1}, {\[FormalU], \[FormalV]}];
(* check: the maximum is at cos^2 θ1 = cos^2 θ3 = 1/(1 + k) *)
Enclose[ConfirmAssert[Simplify[Last[pgSym] == {\[FormalU] -> 1/(1 + \[FormalK]), \[FormalV] -> 1/(1 + \[FormalK])}, \[FormalK] > 0]], Abort[] &];
(* the best success for phase ϕ *)
pgBest[phase_?NumericQ] := With[{t = pgPathValue /. ϕ -> phase}, With[{set = {θ2 -> ArcCos[Abs[t]], α -> Arg[t]}},
    (Simplify[pgSuccess/(Cos[θ1]^2 Cos[θ3]^2)] /. set) Refine[First[pgSym], \[FormalK] > 0] /. \[FormalK] -> (pgTie /. set)]];
(* KLM's published network: its brackets are A0 (1, 1, -1) with |A0|^2 = 1/4 *)
pgKLM = QuantumInterferometer[{{1 - Sqrt[2], 2^(-1/4), Sqrt[3/Sqrt[2] - 2]}, {2^(-1/4), 1/2, (1 - Sqrt[2])/2}, {Sqrt[3/Sqrt[2] - 2], (1 - Sqrt[2])/2, Sqrt[2] - 1/2}}];
(* its three brackets *)
pgKLMCoef = RootReduce[Table[pgKLM["Amplitude", {m, 1, 0} -> {m, 1, 0}], {m, 0, 2}]];
(* check: they are A0 (1, 1, -1) *)
Enclose[ConfirmAssert[RootReduce[pgKLMCoef/First[pgKLMCoef]] === {1, 1, -1}], Abort[] &];
(* its success |A0|^2 *)
pgKLMp = RootReduce[Abs[First[pgKLMCoef]]^2];
(* the best success at the settings the conditions give, against the success those settings reach *)
Enclose[ConfirmAssert[AllTrue[N[{Pi/3, Pi, 5}], Abs[pgBest[#] - (Abs[First[pgCoef]]^2 /. pgSettings[#])] < 10^-8 &]], Abort[] &];
(* best success against the phase, with KLM marked *)
Plot[pgBest[ϕ], {ϕ, 0.02, 2 Pi - 0.02}, PlotRange -> {{0, 2 Pi}, {0, 4/3 pgKLMp}}, Frame -> True, AspectRatio -> 1/3,
  FrameTicks -> {{Automatic, None}, {{0, Pi/2, Pi, 3 Pi/2, 2 Pi}, None}}, FrameLabel -> {"phase ϕ on the two-photon term", Row[{"best success ", TraditionalForm[Abs[Subscript[A, 0]]^2]}]},
  Epilog -> {PointSize[0.02], Red, Point[{Pi, pgKLMp}], Black,
    Text[Style[Row[{"KLM (2001): sign gate, ", TraditionalForm[Abs[Subscript[A, 0]]^2], " = ", pgKLMp}], 12], {Pi, pgKLMp}, {1.05, -1.6}]},
  GridLines -> {None, {pgKLMp}}, GridLinesStyle -> Directive[GrayLevel[0.6], Dashed], ImageSize -> 480]
```

One extra photon reaches the KLM value $1/4$ only for the sign flip $\phi=\pi$, so KLM's network is optimal; for every other phase the best success is lower, and small phases are no easier: as $\phi\to0$ it stays well below 1. The bound for any number of auxiliary photons (Eisert 2005) rises to 1 as $\phi\to0$, so either more photons help a lot at small phases or that bound is loose.

## Continuous syndrome tracking: four numbers are the whole quantum answer

Three qubits carry the bit-flip code, and each qubit flips at rate $\gamma$. The stabilizers $\hat S_1=Z_1Z_2$ and $\hat S_2=Z_2Z_3$ are measured weakly and continuously at rate $\kappa$ by detectors of efficiency $\eta$. Do four numbers, the probabilities of the four syndromes, follow the two noisy records exactly, whatever coherences the three-qubit state carries?

With $\mathcal D[\hat c]\rho=\hat c\rho\hat c^\dagger-\frac12\{\hat c^\dagger\hat c,\rho\}$, the three-qubit state conditioned on the records $dJ_k=2\sqrt{\eta\kappa}\,\langle\hat S_k\rangle dt+dW_k$ obeys

$$
d\rho=\gamma\sum_{i=1}^3\mathcal D[X_i]\rho\,dt+\kappa\sum_{k=1}^2\mathcal D[\hat S_k]\rho\,dt+\sqrt{\eta\kappa}\sum_{k=1}^2\left(\hat S_k\rho+\rho\hat S_k-2\langle\hat S_k\rangle\rho\right)dW_k .
$$

The four syndrome sectors, with projectors $\hat\Pi_{s}=\frac14(1+s_1\hat S_1)(1+s_2\hat S_2)$, have probabilities $p_s=\mathrm{Tr}[\hat\Pi_s\rho]$. They obey an equation of their own for every state exactly when the adjoint of each term maps the four projectors onto combinations of themselves; the cell applies each adjoint, checks that nothing is left over, and reads off the equation:

```wl
(* the stabilizers Z1Z2 and Z2Z3 of the three-qubit bit-flip code *)
qcsStabs = Normal[QuantumOperator[#]["Matrix"]] & /@ {"ZZI", "IZZ"};
(* the three single bit flips *)
qcsFlips = Normal[QuantumOperator[#]["Matrix"]] & /@ {"XII", "IXI", "IIX"};
(* syndrome of no flip and of each single flip: the sign each stabilizer takes, Tr[x s x s]/8 *)
qcsSigns = Outer[Tr[#1 . #2 . #1 . #2]/8 &, Prepend[qcsFlips, IdentityMatrix[8]], qcsStabs, 1];
(* the projector onto each syndrome *)
qcsProj = (IdentityMatrix[8] + #[[1]] qcsStabs[[1]]) . (IdentityMatrix[8] + #[[2]] qcsStabs[[2]])/4 & /@ qcsSigns;
(* coefficients of an operator list in the projectors, and what is left over *)
qcsCoeffs[ops_] := Outer[Tr[#1 . #2]/Tr[#2] &, ops, qcsProj, 1];
qcsRest[ops_] := Simplify[ops - qcsCoeffs[ops] . qcsProj];
(* adjoint of each term of the stochastic master equation, applied to the four projectors *)
qcsFlipImg = Total[Function[x, x . # . x - # & /@ qcsProj] /@ qcsFlips];
qcsDephImg = Total[Function[s, s . # . s - # & /@ qcsProj] /@ qcsStabs];
qcsKickImg = Function[s, # . s + s . # & /@ qcsProj] /@ qcsStabs;
(* check: every image is a combination of the projectors, with nothing left over *)
Enclose[ConfirmAssert[AllTrue[Flatten[{qcsRest[qcsFlipImg], qcsRest[qcsDephImg], qcsRest /@ qcsKickImg}], # === 0 &]], Abort[] &];
(* the four syndrome probabilities *)
qcsP = Subscript[p, #] & /@ Range[4];
(* symbols for the two stabilizer means *)
qcsMeanSym = {Subscript[HoldForm[\[LeftAngleBracket]S\[RightAngleBracket]], 1], Subscript[HoldForm[\[LeftAngleBracket]S\[RightAngleBracket]], 2]};
(* the drift: flips at rate γ, measurement dephasing at rate κ *)
qcsDriftRaw = γ qcsCoeffs[qcsFlipImg] . qcsP + κ qcsCoeffs[qcsDephImg] . qcsP;
(* Σp = 1, so adding γ (1 - Σp) changes nothing *)
qcsDrift = Collect[qcsDriftRaw + γ (1 - Total[qcsP]), γ, Simplify];
(* the noise terms of each p_i for each of the two records, detector efficiency η *)
qcsNoise = Table[Factor[Sqrt[η κ] ((qcsCoeffs[qcsKickImg[[k]]] . qcsP)[[i]] - 2 qcsMeanSym[[k]] qcsP[[i]])], {i, 4}, {k, 2}];
(* the four stochastic equations and the two means *)
Column[Join[
   MapThread[TraditionalForm[HoldForm[d #1] == #2 HoldForm[dt] + Total[MapThread[#1 HoldForm[Subscript[dW, #2]] &, {#3, {1, 2}}]]] &, {qcsP, qcsDrift, qcsNoise}],
   {Row[{TraditionalForm[qcsMeanSym[[1]] == (qcsP . qcsSigns)[[1]]], ",   ", TraditionalForm[qcsMeanSym[[2]] == (qcsP . qcsSigns)[[2]]]}]}],
  Spacings -> 0.8, BaseStyle -> 15]
```

Stepped over a short time, that equation is a filter: in each step the four probabilities relax toward $1/4$ at the flip rate, each is then weighted by how likely the new pair of readings is if that syndrome is the true one, and the four are renormalized to sum to 1.

The flips are drawn at random times, so a true syndrome exists at every moment, and each record is its stabilizer value plus detector noise. The filter starts from $(|000\rangle+i|100\rangle)/\sqrt2$ and sees only the records; the same records also drive the full $8\times8$ equation. The top panel shades the true syndrome and draws the probability the filter gives it; the middle panel draws all four filter probabilities in the sector colors, each as opaque as it is large; the bottom panel draws, at each moment, the largest gap between the filter and the full state's sector populations, for a time step $dt$ and for four times that step. Time is in units of $1/\kappa$:

```wl
(* the flips and stabilizers, signs and projectors of the cell above *)
qecFlipSigns = Rest[qcsSigns];
(* the start state (|000⟩ + i|100⟩)/√2 *)
qecRho0 = Outer[Times, #, Conjugate[#]] &[(UnitVector[8, 1] + I UnitVector[8, 5])/Sqrt[2.]];
(* its syndrome probabilities *)
qecP0 = Re[Tr /@ (qcsProj . qecRho0)];
(* between readings each probability relaxes as the drift dp = γ (1 - 4 p) dt says *)
(* check: all four probabilities follow the same equation *)
Enclose[ConfirmAssert[SameQ @@ MapThread[ReplaceAll, {qcsDrift, Thread[qcsP -> \[FormalY]]}]], Abort[] &];
(* its solution: p after time tt, starting from pp *)
qecRelax = With[{x = Module[{y, s}, DSolveValue[{y'[s] == (qcsDrift[[1]] /. qcsP[[1]] -> y[s]), y[0] == \[FormalY]}, y[\[FormalT]], s]]},
   Function[{gg, tt, pp}, Evaluate[x /. {γ -> gg, \[FormalT] -> tt, \[FormalY] -> pp}]]];
(* a true syndrome history: in each step each qubit flips with probability γ dt *)
qecTruth[γ_, dt_, n_] := FoldList[#1 (Times @@ Pick[qecFlipSigns, Thread[#2 < γ dt]]) &, RandomChoice[qecP0 -> qcsSigns], RandomReal[1, {n, 3}]];
(* the two detector records: 2 √η times the true signs, plus white noise *)
qecRecord[η_, dt_, truth_] := 2 Sqrt[η] Most[truth] dt + RandomVariate[NormalDistribution[0, Sqrt[dt]], {Length[truth] - 1, 2}];
(* the four-number filter: relax, weight by the new record, normalize *)
qecFilter[γ_, η_, dt_, record_] := FoldList[#/Total[#] &[qecRelax[γ, dt, #1] Exp[2 Sqrt[η] qcsSigns . #2]] &, qecP0, record];
(* one step of the full 8 × 8 stochastic master equation *)
qecStep[γ_, η_, dt_][ρ_, dJ_] := With[{σ = Sqrt[η] dJ . qcsStabs},
   With[{M = (1 - (2 + 3 γ) dt/2 - η dt) IdentityMatrix[8] + σ + σ . σ/2},
    #/Tr[#] &[M . ρ . M + γ dt Total[# . ρ . # & /@ qcsFlips] + (1 - η) dt Total[# . ρ . # & /@ qcsStabs]]]];
(* the syndrome probabilities of the full state *)
qecPopulations[γ_, η_, dt_, record_] := Re[Tr /@ (qcsProj . #)] & /@ FoldList[qecStep[γ, η, dt], qecRho0, record];
(* one color per syndrome *)
qecColors = ColorData[97] /@ Range[4];
(* one run: the true syndrome as bands with the filter's probability for it, all four filter probabilities, and the largest gap between the filter and the full state at two step sizes *)
qecRow[η_, γ_] := With[{dt = 0.005, n = 8000}, With[{truth = qecTruth[γ, dt, n]}, With[{record = qecRecord[η, dt, truth]},
    With[{filter = qecFilter[γ, η, dt, record], idx = First[FirstPosition[qcsSigns, #]] & /@ truth,
      gap = Function[m, With[{rec = Total /@ Partition[record, m]}, Max /@ Rest[Abs[qecFilter[γ, η, m dt, rec] - qecPopulations[γ, η, m dt, rec]]]]]},
     With[{bands = {qecColors[[First[#]]], Opacity[0.5], Rectangle[{dt (First[Last[#]] - 1), 0}, {dt Last[Last[#]], 1}]} & /@
         ({#[[1, 1]], #[[All, 2]]} & /@ SplitBy[Transpose[{idx, Range[Length[idx]]}], First]),
       hit = Mean[Boole[MapThread[First[Ordering[#1, -1]] == #2 &, {filter, idx}]]]},
      Column[{Grid[{{Column[{
        ListLinePlot[MapThread[Part, {filter, idx}], DataRange -> {0, n dt}, PlotRange -> {{0, n dt}, {0, 1}}, PlotStyle -> Directive[Black, AbsoluteThickness[1]],
         Prolog -> bands, Frame -> True, FrameLabel -> {None, "P(true syndrome)"},
         PlotLabel -> Row[{"most likely syndrome correct ", Round[100 hit], "% of the time"}], AspectRatio -> 1/4, ImageSize -> 600],
        Show[MapThread[ListLinePlot[#1, DataRange -> {0, n dt}, PlotRange -> {{0, n dt}, {0, 1}}, ColorFunctionScaling -> False,
             ColorFunction -> Function[{x, y}, Directive[Darker[#2, 0.2], Opacity[y]]], PlotStyle -> AbsoluteThickness[1.4]] &, {Transpose[filter], qecColors}],
         PlotRange -> {{0, n dt}, {0, 1}}, Frame -> True, FrameLabel -> {None, "filter probabilities"}, AspectRatio -> 1/4, ImageSize -> 600]}, Spacings -> 1], qecLegend}}, Alignment -> {Left, Center}, Spacings -> 2],
        ListLogPlot[{Transpose[{Range[4 dt, n dt, 4 dt], gap[4]}], Transpose[{Range[dt, n dt, dt], gap[1]}]} /. 0. -> 10.^-12, Joined -> True, PlotStyle -> {ColorData[97][5], ColorData[97][6]},
         PlotRange -> {{0, n dt}, {10^-5, 0.3}}, Frame -> True, FrameLabel -> {"κ t", "largest gap over j"}, AspectRatio -> 1/4, ImageSize -> 600,
         PlotLegends -> Placed[LineLegend[Automatic, {Row[{"κ dt = ", 4 dt}], Row[{"κ dt = ", dt}]}, LegendLayout -> "Row"], {0.8, 0.88}]]},
       Spacings -> 3]]]]]];
(* the detector efficiencies offered *)
qecEtas = {1, 0.2};
(* the flip rates offered *)
qecRates = {0.01, 0.05, 0.2};
(* the syndrome legend *)
qecLegend = SwatchLegend[Directive[#, Opacity[0.5]] & /@ qecColors, MapThread[Row[{"(", #1[[1]], ", ", #1[[2]], ")  ", #2}] &, {qcsSigns, {"no flip", "qubit 1 flipped", "qubit 2 flipped", "qubit 3 flipped"}}], LegendLabel -> "S₁ = Z₁Z₂,   S₂ = Z₂Z₃", LegendLayout -> "Column"];
(* every run, with fixed random draws *)
qecRows = BlockRandom[SeedRandom[5]; Association[Flatten[Outer[{#1, #2} -> qecRow[#1, #2] &, qecEtas, qecRates]]]];
(* choose η and γ *)
With[{qecRows = qecRows, qecLegend = qecLegend, qecEtas = qecEtas, qecRates = qecRates},
 Manipulate[qecRows[{qecEta, qecRate}],
  Grid[{{Control[{{qecEta, 1, "detector efficiency η"}, qecEtas, SetterBar}], Control[{{qecRate, 0.05, "flip rate γ/κ"}, qecRates, SetterBar}]}}, Spacings -> 4]]]
```

With a perfect detector and rare flips the filter moves to the new syndrome soon after each flip and its best guess is almost always right; with a poor detector and frequent flips it rarely settles before the next flip arrives. Every term of the stochastic master equation maps the sector projectors onto themselves, so the four probabilities obey a closed equation for any flip rate, measurement rate and detector efficiency, coherences included: the filter is the full quantum answer to which syndrome the code is in, and its gap to the $8\times8$ state falls in proportion to the time step, which makes it integration error, not approximation.

## Predicted, then measured: three experiments on quantum hardware

These three examples end on a real device. Each model is built from the device's own calibration, and the measured data then test it.

### Ramsey and Hahn echo measured on a superconducting qubit

A coherence time alone does not say what destroys the coherence. On a superconducting qubit whose Ramsey dephasing time $T_2^*$ is far below $2T_1$, with $T_1$ the energy relaxation time, the missing coherence is frequency noise, and two measurements tell how fast that noise is. The Ramsey decay is Gaussian if the frequency is fixed within each shot and drifts between shots, and exponential if it fluctuates much faster than the wait. A Hahn echo, a π pulse halfway through the wait, reverses the phase from any frequency that stays fixed during a shot, so it removes slow noise and leaves fast noise; its coherence time obeys $T_{2E}\le 2T_1$, with equality only when energy loss alone dephases the qubit. On the qubit we measured, the Ramsey decay was close to Gaussian and one π pulse lengthened the coherence several-fold, still short of $2T_1$: most of the loss was slow drift that can be undone, and a smaller, faster noise remained. Another qubit, or the same one on another day, can show the opposite.

The two sequences, with pulse height set by the rotation angle:

```wl
(* the two sequences on one time axis: drive pulses (height ∝ rotation angle), free waits, then readout *)
(* one pulse drawn as a Gaussian bump of height h at time t0 *)
heBump[t0_, h_, c_] := {c, Polygon[Join[{{t0 - 0.35, 0}}, Table[{t0 + s, h Exp[-s^2/0.03]}, {s, -0.35, 0.35, 0.035}], {{t0 + 0.35, 0}}]]};
(* one sequence's row: the time axis, the labeled pulses, the waits as arrows, the readout box and the name *)
heRow[y0_, name_, pulses_, waits_, end_, c_] := Translate[{
    GrayLevel[0.6], Line[{{-0.8, 0}, {end + 1.9, 0}}],
    heBump[#1, #2, c] & @@@ pulses,
    Text[Style[#3, 12, Black], {#1, #2 + 0.12}, {0, -1}] & @@@ ({#[[1]], #[[2]], #[[3]]} & /@ pulses),
    Table[{GrayLevel[0.45], Arrowheads[{-0.015, 0.015}], Arrow[{{w[[1]] + 0.45, -0.22}, {w[[2]] - 0.45, -0.22}}],
      Text[Style[w[[3]], 12, Black], {Mean[w[[;; 2]]], -0.22}, {0, 1.4}]}, {w, waits}],
    {Opacity[0.85], RGBColor[0.95, 0.65, 0.2], Rectangle[{end + 0.6, 0}, {end + 1.8, 0.45}]},
    Text[Style["readout", 11, Black], {end + 1.2, 0.6}],
    Text[Style[name, 13, Bold, c], {-0.9, 0.3}, {1, 0}]}, {0, y0}];
(* Ramsey above, Hahn echo below *)
Graphics[{
    heRow[1.9, "Ramsey", {{0, 0.5, "π/2"}, {6, 0.5, "π/2"}}, {{0, 6, "t"}}, 6, ColorData[97][1]],
    heRow[0, "Hahn echo", {{0, 0.5, "π/2"}, {3, 1, "π"}, {6, 0.5, "π/2"}}, {{0, 3, "T/2"}, {3, 6, "T/2"}}, 6, ColorData[97][4]]},
   ImageSize -> 620, PlotRange -> {{-3.2, 8.2}, {-0.75, 2.75}}, BaseStyle -> {FontFamily -> "Helvetica"}]
```

We ran both experiments on Arbel, IQCC's superconducting processor, on 20 November 2026. The cell below connects to Arbel through QUALink and draws the processor's map, each qubit colored by its calibrated $T_2^*$. We use qubit qB5, vertex 10 on the map, which numbers the qubits in alphabetical order: its calibrated $T_2^*$ is far below $2T_1$, so much of its coherence is missing. The cell needs an IQCC cloud account and IQCC's Python client, which QUALink calls to reach the processor (install it once with `pip install "iqcc_cloud_client[all]"`). Copy your access token from the IQCC dashboard at https://cloud.i-qcc.com and paste it in place of "xxx"; `QUACloudToken` stores it for QUALink, and a token lasts about two weeks. Until the token is pasted, the cell does nothing:

```wl
#| eval: false
(* your IQCC access token in place of "xxx"; until then the cell connects to nothing *)
heToken = "xxx";
If[heToken =!= "xxx",
  QUACloudToken["arbel" -> heToken];
  (* connect to the Arbel processor in the cloud *)
  heQM = QUAConnect["arbel", "Mode" -> "Cloud", "Backend" -> "arbel"];
  (* the qubit we use and its calibration *)
  heQubit = "qB5"; heCal = heQM["Calibration", heQubit];
  (* its T1 and T2* of the day in ns, keyed by its alphabetical position, as the analysis below reads them *)
  heIdx = First[FirstPosition[heQM["Qubits"], heQubit]] - 1;
  heCoh = KeyTake[heQM["Coherence"], {heIdx}];
  (* the processor's map, each qubit colored by its calibrated T2* *)
  heQM["ErrorMap", "VertexColor" -> "T2star", Background -> Automatic],
  (* without a token, say how to get one *)
  "Running on Arbel needs an access token from IQCC (the Israeli Quantum Computing Center). Contact IQCC for one, then set heToken to it above."]
```

The four programs are built from qB5's calibration, and each keeps every shot: Ramsey, two calibrated π/2 pulses with the drive 1 MHz above the stored qubit frequency so the fringe oscillates; the Hahn echo preset, π/2, wait $T/2$, π, wait $T/2$, π/2, with $T$ the total free time; and two readout references, the qubit left in $|0\rangle$ and flipped to $|1\rangle$. `QUAControllerSimulate` plays a program as the controller would and returns the pulse amplitudes on the qubit and readout lines against time. The 48 ns pulses would vanish on an axis tens of microseconds long, so each burst of pulses gets a short window of its own and the long free waits between them are drawn as labeled gaps; the numbers under each window are the true times. A slider steps Ramsey and the echo through the waits of their sweeps:

```wl
#| eval: false
If[heToken =!= "xxx",
  (* settings shared by every program: readout, drive shape, wait between shots, keep every shot, the hardware and its wiring *)
  heShared = Sequence["Resonator" -> heCal["ResonatorFrequency"], "ReadoutDuration" -> heCal["ReadoutDuration"],
     "ReadoutAmplitude" -> heCal["ReadoutAmplitude"], "ReadoutAngle" -> heCal["IntegrationWeightsAngle"],
     "DriveShape" -> "Calibrated", "Thermalization" -> 220000,
     "Measurement" -> <|"Resonator" -> <|"Mode" -> "DualDemodFull", "SaveAll" -> True|>|>,   (* keep every shot, not only the average *)
     "Hardware" -> heQM, "QubitMap" -> <|"Qubit" -> heQubit <> ".xy", "Resonator" -> heQubit <> ".rr"|>];
  (* the drive pulse, a Gaussian centered at 24 ns *)
  hePulse = Exp[-(t - 24)^2/200];
  (* the waits swept in each experiment *)
  heWaits = <|"Ramsey" -> Range[16, 8000, 24], "Hahn echo" -> Range[32, 60032, 1200]|>;   (* ns *)
  (* Ramsey with the drive 1 MHz above the qubit, and the Hahn echo, for a list of waits *)
  heRamsey[w_] := QUAProgram["Qubit" -> {heCal["XYFrequency"] + 1.*^6, {hePulse, "Wait", hePulse}}, "Wait" -> w, "Averages" -> 2000,
     "DriveAmplitude" -> heCal["XYHalfPiAmplitude"], heShared];
  heEcho[w_] := QUAProgram["Preset" -> "HahnEcho", "Qubit" -> {heCal["XYFrequency"], hePulse, {t, 0, 48}}, "Wait" -> w, "Averages" -> 6000,
     "DriveAmplitude" -> heCal["XYHalfPiAmplitude"], heShared];
  (* the programs: Ramsey and Hahn echo over their waits, and the two readout references *)
  hePrograms = <|"Ramsey" -> heRamsey[heWaits["Ramsey"]], "Hahn echo" -> heEcho[heWaits["Hahn echo"]],
     (* readout references: nothing before readout for |0⟩, one calibrated π pulse for |1⟩ *)
     "Reference |0>" -> QUAProgram["Qubit" -> {heCal["XYFrequency"], hePulse, {t, 0, 48}}, "Sequence" -> {"Readout"}, "Averages" -> 2000, heShared],
     "Reference |1>" -> QUAProgram["Qubit" -> {heCal["XYFrequency"], hePulse, {t, 0, 48}}, "Sequence" -> {"Qubit", "Readout"}, "Averages" -> 2000, heShared]|>;
  (* the drive amplitude on one line, filled, for the stretch {a, b} of the simulation, drawn from x0 at height y0 and scaled by h *)
  heLane[pts_, {a_, b_}, x0_, y0_, h_, col_] := With[{s = Pick[pts, UnitStep[pts[[All, 1]] - a] UnitStep[b - pts[[All, 1]]], 1]},
     {col, EdgeForm[Darker[col]], Polygon[Join[Transpose[{x0 - a + s[[All, 1]], y0 + h s[[All, 2]]}], N[{{x0 + b - a, y0}, {x0, y0}}]]]}];
  (* a program's timeline on a split time axis, from the controller simulation: a short window around each burst of pulses,
     the free waits between bursts drawn as dashed gaps named by gapLabels, the true times in ns under each window *)
  heSplit[prog_, end_, gapLabels_] := Block[{amp, drive, read, rs, bursts, segs, widths, xs, gap = 70},
     amp = QUAControllerSimulate[prog, "DurationCycles" -> Ceiling[(end + 2500)/4]]["Amplitude"];
     (* one sample per ns, packed so the drawings stay small *)
     drive = Developer`ToPackedArray[N[amp["Qubit"]]]; read = Developer`ToPackedArray[N[amp["Resonator"]]];
     rs = First[Select[read, Last[#] > 0.01 &]][[1]];   (* readout start *)
     (* pulses closer than 60 ns share a window *)
     bursts = {Max[0, First[#] - 25], Last[#] + 25} & /@ Split[Select[drive, Last[#] > 0.01 &][[All, 1]], #2 - #1 < 60 &];
     (* the last window runs on into the readout *)
     segs = Append[Most[#], {Last[#][[1]], Max[Last[#][[2]], rs + 120]}] &[If[bursts === {}, {{Max[0, rs - 25], rs}}, bursts]];
     widths = segs[[All, 2]] - segs[[All, 1]];
     xs = Most[FoldList[#1 + #2 + gap &, 0, widths]];   (* left edge of each window on the drawing *)
     Graphics[{
       MapThread[{heLane[drive, #1, #2, 1, 0.6/Max[drive[[All, 2]], 10^-9], RGBColor[0.55, 0.67, 0.85]],
          heLane[read, #1, #2, 0, 0.35/Max[read[[All, 2]]], RGBColor[0.95, 0.72, 0.3]],
          GrayLevel[0.4], Line[{{#2, -0.25}, {#2 + #3, -0.25}}],
          Text[Style[Round[#1[[1]]], 9, GrayLevel[0.5]], {#2, -0.42}, {-1, 0}]} &, {segs, xs, widths}],
       (* the time where each window starts, and where the last one ends *)
       Text[Style[Row[{Round[Last[segs][[2]]], " ns"}], 9, GrayLevel[0.5]], {Last[xs] + Last[widths], -0.42}, {1, 0}],
       (* a short wait shares a window, so it has no gap *)
       MapThread[{GrayLevel[0.55], Dashed, Line[{{#1, 1}, {#1 + gap, 1}}], Line[{{#1, 0}, {#1 + gap, 0}}],
          Text[Style[#2, 10, GrayLevel[0.5]], {#1 + gap/2, 1.45}]} &, {Most[xs + widths], Take[gapLabels, Length[segs] - 1]}],
       Text[Style["qubit", 9, GrayLevel[0.5]], {-8, 1}, {1, 0}], Text[Style["readout", 9, GrayLevel[0.5]], {-8, 0}, {1, 0}]},
      ImageSize -> 340, AspectRatio -> 0.45, PlotRange -> {{-120, Automatic}, {-0.6, 1.7}}]];
  (* the timeline at every fourth Ramsey wait and every echo time, drawn once *)
  heFrameWaits = <|"Ramsey" -> heWaits["Ramsey"][[;; ;; 4]], "Hahn echo" -> heWaits["Hahn echo"]|>;
  heFrames = <|"Ramsey" -> (heSplit[heRamsey[{#}], #, {"t"}] & /@ heFrameWaits["Ramsey"]),
     "Hahn echo" -> (heSplit[heEcho[{#}], #, {"T/2", "T/2"}] & /@ heFrameWaits["Hahn echo"])|>;
  (* a slider over the waits of each experiment, side by side *)
  With[{frames = heFrames, waits = heFrameWaits},
   Grid[{{
      Manipulate[Labeled[frames["Ramsey"][[i]], Row[{"Ramsey, t = ", waits["Ramsey"][[i]], " ns"}], Top],
       {{i, 1, "wait t"}, 1, Length[waits["Ramsey"]], 1}],
      Manipulate[Labeled[frames["Hahn echo"][[i]], Row[{"Hahn echo, T = ", waits["Hahn echo"][[i]], " ns"}], Top],
       {{i, 1, "total free time T"}, 1, Length[waits["Hahn echo"]], 1}]}}, Spacings -> 1]],
  (* without a token, point back to cell 1 *)
  "Needs an IQCC access token: see the first Arbel cell above."]
```

The cell below sends the four programs to Arbel, waits for the results, and collects every shot into `heMine` in the same form as our saved run, so the analysis that follows runs on either:

```wl
#| eval: false
If[heToken =!= "xxx",
  (* run each program and wait for it: every shot comes back as one row of I and Q in a Tabular *)
  heRuns = QUAFetch[QUAExecute[heQM, #]] & /@ hePrograms;
  (* one column of a run's results *)
  heCol[r_, k_] := Normal[r[All, k]];
  (* the I and Q columns of a run *)
  heIQ[r_] := AssociationThread[{"I", "Q"}, heCol[r, ExtendedKey["Resonator", #]] & /@ {"I", "Q"}];
  (* the rows regrouped into one list of shots per wait *)
  heByWait[r_] := With[{g = Values[KeySort[GroupBy[Transpose[{heCol[r, "SweepIndex"], heCol[r, ExtendedKey["Resonator", "I"]], heCol[r, ExtendedKey["Resonator", "Q"]]}], First -> Rest]]]},
     <|"I" -> g[[All, All, 1]], "Q" -> g[[All, All, 2]]|>];
  (* each experiment with its waits, the two references, the coherence times and the drive detuning, in the form of the saved runs *)
  heMine = AssociationMap[<|"Qubit" -> heQubit, "Date" -> DateString["ISODateTime"], "Coherence" -> heCoh, "Settings" -> <|"Drive detuning (Hz)" -> 1.*^6|>,
       # -> Prepend[heByWait[heRuns[#]], "Wait" -> heWaits[#]], "Reference |0>" -> heIQ[heRuns["Reference |0>"]], "Reference |1>" -> heIQ[heRuns["Reference |1>"]]|> &, {"Ramsey", "Hahn echo"}],
  (* without a token, point back to cell 1 *)
  "Needs an IQCC access token: see the first Arbel cell above."]
```

Our runs of 20 November 2026 are saved, with every shot, at a public address, and the cells below read them. To analyse your own run from the cell above instead, change `heSaved` to `heMine` in the second line of the next cell. Each shot returns one point in the IQ plane, the demodulated readout signal. Our runs hold 2000 shots at each of 333 Ramsey waits $t$, 6000 at each of 51 echo times $T$, and 2000 shots of each reference. The mean of the shots at one time, measured along the line from the $|1\rangle$ reference to the $|0\rangle$ reference, is the signal. The cell fits the Ramsey signal with a fringe under a stretched envelope $e^{-(t/T_2^*)^\beta}$ and the echo signal with a stretched decay $e^{-(T/T_{2E})^\beta}$; an exponent $\beta$ near 2 means a frequency that stays fixed within each shot, and $\beta$ near 1 noise much faster than the free time. Coherence is the signal in units of the reference half-distance: 1 at the $|0\rangle$ reference, 0 for an equal mixture.

Each measured point is one run of the sequence. To show what happens inside a run, the two animations replay runs as 2000 shots on the Bloch sphere, built from the fitted values; they illustrate the dynamics and do not test the fits. On the left, 37 Ramsey runs: each shot's frequency offset is drawn from the spread that gives the fitted $T_2^*$, turning at the fitted fringe frequency and phase and relaxing with the calibrated $T_1$. On the right, 20 echo runs: the spread comes from the Ramsey fit, $T_1$ from the calibration, and the fast noise from $1/T_{2E}=1/(2T_1)+1/T_\varphi$ with the echo's fitted $T_{2E}$; that sphere turns with the qubit's mean frequency, since the echo cancels that turn as well. In the first echo wait the fan spreads around the sphere, the π pulse swings it over the top, and in the second wait it closes again. In every run a green line reads the black arrow's height after the last pulse, and the height lands as a dot at its time; after the last run the measured points appear beneath the dots:

```wl
(* our runs of 20 November 2026 with every shot kept: single readouts at each wait t (Ramsey) or total free time T (echo), plus shots of |0⟩ and of |1⟩ as references *)
heSaved = Import["https://www.wolframcloud.com/obj/mohammadb/EU-Tour-2026/arbel-qB5-ramsey-hahn-echo-2026-11-20.wxf"];
heMeasured = heSaved;   (* heMine for your own run *)
(* read a run, IQ in units of 10^-4, and turn the IQ plane about the midpoint of the two reference centers so |0⟩ sits straight above |1⟩, as on the Bloch sphere *)
heRead[d_, key_] := With[{s = Mean[10^4 Transpose[{d[#, "I"], d[#, "Q"]}]] & /@ {"Reference |0>", "Reference |1>"}},
   With[{turn = Composition[RotationTransform[-Pi/2 - ArcTan @@ (s[[2]] - s[[1]])], TranslationTransform[-Mean[s]]]},
    With[{shots = turn /@ (10^4 Transpose[{d[key, "I"], d[key, "Q"]}, {3, 1, 2}])},
     <|"Data" -> d, "Ts" -> d[key, "Wait"]/1000., "Shots" -> shots, "Means" -> Mean /@ shots, "Refs" -> turn /@ s|>]]];   (* times in μs *)
(* both experiments read *)
heRun = AssociationMap[heRead[heMeasured[#], #] &, {"Ramsey", "Hahn echo"}];
(* the saved record: qubit, date, calibration and settings *)
heData = heRun["Ramsey", "Data"];
(* the averaged signal: the height of each mean along the line through the two centers; 1 = the |0⟩ reference, 0 = an equal mixture *)
(* one color per experiment *)
heColors = <|"Ramsey" -> ColorData[97][1], "Hahn echo" -> ColorData[97][4]|>;
(* each experiment's times and averaged signal *)
heT = #["Ts"] & /@ heRun; heSig = #["Means"][[All, 2]] & /@ heRun;
heRef = #["Refs"][[1, 2]] & /@ heRun;   (* height of the |0⟩ reference center above the midpoint *)
(* the signal in units of the |0⟩ reference: the coherence *)
heCoherence[k_] := heSig[k]/heRef[k];
(* the qubit by the rule that chose it: lowest calibrated T2*/(2 T1); its calibrated T1, μs *)
heIdx = First[MinimalBy[Keys[heData["Coherence"]], heData["Coherence"][#]["T2star"]/(2 heData["Coherence"][#]["T1"]) &]];
heT1 = heData["Coherence"][heIdx]["T1"]/1000.;
(* fit a fringe under a stretched envelope; seeds from the data: the strongest Fourier component, half the swing, the calibrated T2* *)
heSeedF = With[{s = heSig["Ramsey"]}, First[Ordering[Abs[Fourier[s - Mean[s]]][[2 ;; Floor[Length[s]/2]]], -1]]/Max[heT["Ramsey"]]];
heFit["Ramsey"] = NonlinearModelFit[Transpose[{heT["Ramsey"], heSig["Ramsey"]}], heC + heA Cos[2 Pi heF heTv + heφ] Exp[-(heTv/heτ)^heN],
   {{heC, 0}, {heA, (Max[heSig["Ramsey"]] - Min[heSig["Ramsey"]])/2}, {heF, heSeedF}, {heφ, Pi}, {heτ, heData["Coherence"][heIdx]["T2star"]/1000.}, {heN, 1.5}}, heTv];
(* the echo, a stretched decay whose 1/e time is T2E; seeds: the drop from first to last point, and the first T where it has fallen by 1/e *)
heFit["Hahn echo"] = With[{s = heSig["Hahn echo"], a = First[heSig["Hahn echo"]] - Last[heSig["Hahn echo"]]},
   NonlinearModelFit[Transpose[{heT["Hahn echo"], s}], heC + heA Exp[-(heTv/heτ)^heN],
    {{heC, 0}, {heA, a}, {heτ, First[Pick[heT["Hahn echo"], UnitStep[s - Last[s] - a/E], 0]]}, {heN, 1.5}}, heTv]];
(* the fitted parameters *)
heP[k_] := heFit[k]["BestFitParameters"];
(* the replays: shots on the Bloch sphere, the first heShown drawn as colored arrows, their mean in black *)
heShown = 10; heShots = 2000;
(* the colors of the drawn shots, blue to orange *)
heCols = Blend[{RGBColor[0.18, 0.42, 0.75], RGBColor[0.85, 0.35, 0.2]}, #] & /@ Subdivide[0, 1, heShown - 1];
(* the color of the reading *)
heGreen = RGBColor[0.0, 0.6, 0.4];
(* the empty Bloch sphere *)
heSphere = blochSphere;
(* shots on the Bloch sphere: the first heShown as arrows, their mean in black, and with readQ its height marked *)
heBloch[vs_, readQ_] := With[{m = Mean[vs]}, Show[heSphere, Graphics3D[{
     MapThread[{#2, AbsoluteThickness[1.6], Arrowheads[0.025], Arrow[{{0, 0, 0}, #1}]} &, {vs[[;; heShown]], heCols}],
     {Black, AbsoluteThickness[4], Arrowheads[0.05 Min[1, 2 Norm[m]]], Arrow[{{0, 0, 0}, m}]},
     (* the reading: the black arrow's height, marked on the vertical axis *)
     If[readQ, {heGreen, AbsoluteThickness[3], Dashed, Line[{m, {0, 0, m[[3]]}}], AbsoluteThickness[5], Line[{{0, 0, 0}, {0, 0, m[[3]]}}],
       AbsolutePointSize[9], Point[{0, 0, m[[3]]}]}, {}]}],
   ViewPoint -> {2.4, -1.4, 1.1}, SphericalRegion -> True, ImageSize -> 136]];
(* replay times ts with the heights dots: the first done dots, the new one in green, and the measured points data *)
hePanel[k_, data_, ts_, dots_, range_, xlabel_][done_, newQ_, dataQ_] := Show[
   If[dataQ, Graphics[{heColors[k], AbsoluteThickness[1], Line[data], AbsolutePointSize[2.5], Point[data]}], Graphics[{}]],
   Graphics[{Black, AbsolutePointSize[5], Point[Transpose[{ts[[;; done]], dots[[;; done]]}]]}],
   If[newQ, Graphics[{heGreen, AbsolutePointSize[9], Point[{ts[[done + 1]], dots[[done + 1]]}]}], Graphics[{}]],
   PlotRange -> range, Frame -> True, Axes -> False, GridLines -> {None, {0}}, GridLinesStyle -> GrayLevel[0.8],
   FrameLabel -> {xlabel, "height after the last pulse"}, LabelStyle -> 8, AspectRatio -> 0.95, ImageSize -> 142];
(* a label over a Bloch sphere and its panel *)
hePair[label_, bloch_, panel_] := Column[{Style[label, 9], Grid[{{bloch, panel}}, Spacings -> 0.3, Alignment -> Center]}, Alignment -> Center];
(* every Ramsey point is one run: replay 37 runs as shots on the Bloch sphere, with the fringe frequency, phase and 1/e time of the fit and the calibrated T1 *)
rrF = heF /. heP["Ramsey"]; rrPhase = heφ /. heP["Ramsey"]; rrTau = heτ /. heP["Ramsey"];
rrSigma = Sqrt[2.]/rrTau;   (* spread of the per-shot frequency offsets that gives a Gaussian envelope with 1/e time rrTau *)
(* fixed random draws *)
SeedRandom[5];
(* each shot's frequency: the fitted fringe plus an offset, evenly spread for the drawn shots and random for the rest *)
rrDelta = 2 Pi rrF + Join[rrSigma Subdivide[-1.6, 1.6, heShown - 1], RandomVariate[NormalDistribution[0, rrSigma], heShots - heShown]];
rrTs = Subdivide[0., 3., 36];   (* 37 waits, about four per fringe period *)
(* each shot is a Bloch vector: π/2 about y from |0⟩, a free turn about z with T1, then the last π/2 about y, applied with the fitted phase
   (a turn about z by rrPhase - π); the readout measures the height z *)
rrTip[a_] := RotationMatrix[a, {0, 1, 0}];
(* after free time t: each shot turned by its own phase, shrunk and pulled toward |0⟩ by T1 *)
rrFree[t_] := With[{ph = rrDelta t, r = Exp[-t/(2 heT1)]}, Transpose[{r Cos[ph], r Sin[ph], ConstantArray[1 - Exp[-t/heT1], heShots]}]];
(* a run at fraction s of each stage: the first pulse, the wait, the last pulse *)
rrStage[t_, "tip", s_] := ConstantArray[rrTip[s Pi/2] . {0., 0., 1.}, heShots];
rrStage[t_, "wait", s_] := rrFree[s t];
rrStage[t_, "read", s_] := rrFree[t] . Transpose[rrTip[s Pi/2] . RotationMatrix[s (rrPhase - Pi), {0, 0, 1}]];
rrDots = Mean[rrStage[#, "read", 1][[All, 3]]] & /@ rrTs;   (* the black arrow's final height for each wait *)
(* the Ramsey panel: measured points up to 3 μs and the replayed heights *)
rrPanel = hePanel["Ramsey", Select[Transpose[{heT["Ramsey"], heCoherence["Ramsey"]}], First[#] <= 3.05 &], rrTs, rrDots, {{0, 3.1}, {-1.1, 1.1}}, "wait t (μs)"];
(* the play order: each stage of a run in steps (the first three runs in full: full; later runs faster: fast), the final reading held, then the measured data *)
heSchedule[stages_, full_, fast_, runs_] := Append[Catenate[Table[With[{n = If[i <= 3, full, fast]},
      Join[Catenate[MapThread[Function[{st, m}, {i, st, #} & /@ Subdivide[0, 1, m]], {stages, Most[n]}]], ConstantArray[{i, Last[stages], 1}, Last[n]]]], {i, runs}]], {0, "data", 1}];
(* a frame of run i at a stage, or of all runs with the measured data: the shots from state, the dots from panel *)
heReplayFrame[state_, panel_, runs_, data_][{0, "data", _}] := hePair[Row[{"all ", runs, " runs;  ", data, ": measured"}], heBloch[state[runs, "read", 1], True], panel[runs, False, True]];
heReplayFrame[state_, panel_, runs_, data_][{i_, stage_, s_}, title_] := hePair[title, heBloch[state[i, stage, s], stage === "read" && s == 1], panel[i - 1, stage === "read" && s == 1, False]];
(* the Ramsey play order over the 37 runs *)
rrSchedule = heSchedule[{"tip", "wait", "read"}, {6, 10, 6, 6}, {2, 4, 2, 3}, Length[rrTs]];
(* one Ramsey frame, with its title *)
rrFrame[f : {0, "data", _}] := heReplayFrame[rrStage[rrTs[[#1]], #2, #3] &, rrPanel, Length[rrTs], "blue"][f];
rrFrame[f : {i_, stage_, _}] := heReplayFrame[rrStage[rrTs[[#1]], #2, #3] &, rrPanel, Length[rrTs], "blue"][f,
   Row[{"run ", i, ",  t = ", NumberForm[rrTs[[i]], {3, 2}], " μs:  ", stage /. {"tip" -> "first π/2 pulse", "wait" -> "free evolution", "read" -> "last π/2 pulse, then readout"}}]];
(* every echo point is one run: replay 20 runs, up to the longest measured T, with the frequency spread from the Ramsey fit, the calibrated T1,
   and fast noise of time Tφ from 1/T2E = 1/(2 T1) + 1/Tφ with the echo's fitted T2E; drawn in the frame turning with the qubit's mean frequency *)
eeSigma = Sqrt[2.]/(heτ /. heP["Ramsey"]);
eeTphi = 1/(1/(heτ /. heP["Hahn echo"]) - 1/(2 heT1));
(* steps of the noise walk in each half *)
eeSub = 40;
(* fixed random draws *)
SeedRandom[7];
(* each shot's frequency offset, evenly spread for the drawn shots and random for the rest *)
eeDelta = Join[eeSigma Subdivide[-1.6, 1.6, heShown - 1], RandomVariate[NormalDistribution[0, eeSigma], heShots - heShown]];
(* 20 total free times, up to the longest measured *)
eeTs = Subdivide[0., Floor[Max[heT["Hahn echo"]]], 19];
(* the fast-noise phase of every shot along each half of each run: a random walk of variance 2 t/Tφ *)
eeWalk[T_] := Accumulate[Prepend[Sqrt[2 (T/2)/eeSub/eeTphi] RandomVariate[NormalDistribution[], {eeSub, heShots}], ConstantArray[0., heShots]]];
(* two walks per run, one for each half *)
eeWalks = Table[{eeWalk[T], eeWalk[T]}, {T, eeTs}];
(* a free wait of length tau from vectors v with extra phases w: turn about z, then T1 *)
eeWait[v_, tau_, w_] := With[{a = eeDelta tau + w, r = Exp[-tau/(2 heT1)], q = Exp[-tau/heT1]},
   Transpose[{r (v[[All, 1]] Cos[a] - v[[All, 2]] Sin[a]), r (v[[All, 1]] Sin[a] + v[[All, 2]] Cos[a]), 1 - (1 - v[[All, 3]]) q}]];
(* apply the rotation m to every shot *)
eeTurn[m_, v_] := v . Transpose[m];
(* every shot along x, after the first π/2 pulse *)
eeStart = ConstantArray[{1., 0., 0.}, heShots];
(* π/2 about y from |0⟩, T/2, π about x, T/2, π/2 about -y; the readout measures the height z *)
eeState[i_, stage_, s_] := With[{T = eeTs[[i]], w1 = eeWalks[[i, 1]], w2 = eeWalks[[i, 2]]},
   With[{half1 = eeWait[eeStart, T/2, Last[w1]]}, With[{flipped = eeTurn[RotationMatrix[Pi, {1, 0, 0}], half1]},
     Switch[stage,
      "tip", ConstantArray[RotationMatrix[s Pi/2, {0, 1, 0}] . {0., 0., 1.}, heShots],
      "wait1", eeWait[eeStart, s T/2, w1[[1 + Round[s eeSub]]]],
      "flip", eeTurn[RotationMatrix[s Pi, {1, 0, 0}], half1],
      "wait2", eeWait[flipped, s T/2, w2[[1 + Round[s eeSub]]]],
      "read", eeTurn[RotationMatrix[-s Pi/2, {0, 1, 0}], eeWait[flipped, T/2, Last[w2]]]]]]];
(* the black arrow's final height for each run *)
eeDots = Mean[eeState[#, "read", 1][[All, 3]]] & /@ Range[Length[eeTs]];
(* the echo panel: measured points and replayed heights *)
eePanel = hePanel["Hahn echo", Transpose[{heT["Hahn echo"], heCoherence["Hahn echo"]}], eeTs, eeDots, {{0, Ceiling[Max[heT["Hahn echo"]]]}, {-0.15, 1.1}}, "total free time T (μs)"];
(* the echo play order *)
eeSchedule = heSchedule[{"tip", "wait1", "flip", "wait2", "read"}, {6, 8, 8, 8, 6, 6}, {2, 3, 4, 3, 2, 3}, Length[eeTs]];
(* one echo frame, with its title *)
eeFrame[f : {0, "data", _}] := heReplayFrame[eeState, eePanel, Length[eeTs], "orange"][f];
eeFrame[f : {i_, stage_, _}] := heReplayFrame[eeState, eePanel, Length[eeTs], "orange"][f,
   Row[{"run ", i, ",  T = ", NumberForm[eeTs[[i]], {3, 1}], " μs:  ", stage /. {"tip" -> "first π/2 pulse", "wait1" -> "first wait", "flip" -> "π pulse",
       "wait2" -> "second wait", "read" -> "last π/2 pulse, then readout"}}]];
(* the two replays side by side, each with its own slider *)
Grid[{{Manipulate[rrFrame[rrSchedule[[step]]],
    {{step, 1, "Ramsey play"}, 1, Length[rrSchedule], 1, ControlType -> Animator, AnimationRunning -> False, AnimationRepetitions -> 1, DefaultDuration -> 60},
    SaveDefinitions -> True],
   Manipulate[eeFrame[eeSchedule[[step]]],
    {{step, 1, "echo play"}, 1, Length[eeSchedule], 1, ControlType -> Animator, AnimationRunning -> False, AnimationRepetitions -> 1, DefaultDuration -> 45},
    SaveDefinitions -> True]}}, Spacings -> 1, Alignment -> Top]
```

In the Ramsey replay every shot turns at its own frequency, so the fan of arrows spreads and their mean, the black arrow, shrinks as the fringe decays. In the echo replay each shot keeps its offset for the whole run, so the π pulse reverses the phase each shot has gathered, the same offset unwinds it in the second wait, and the fan closes; only the fast noise and energy loss shorten the black arrow.

The averages hide what each shot reports. Each plane below holds all the shots at one time, turned so the $|0\rangle$ center sits straight above the $|1\rangle$ center, as $|0\rangle$ sits at the top of the Bloch sphere; in the raw data the angle of that line is set by the readout phase, not by the qubit. The shots form two clouds, never anything between, and only their weights change with time; the green point is their mean, whose height is the signal fitted above, and the black line joins the means so far. In our Ramsey run the means swing at a fringe faster than the 1 MHz offset set in the drive, because the qubit frequency had moved since its last calibration. In the echo the shots leave the $|0\rangle$ cloud for an even split and the means drift without oscillating, because the π pulse cancels the frequency offset that drives the fringe:

```wl
(* each run's shots as images on a fixed grid, drawn in the turned IQ plane *)
{heXR, heYR} = {{-12., 12.}, {-15., 15.}}; heBin = 0.75;
(* one image per time: shot counts on the grid as color, full color at 0.9% of the shots in one cell, empty cells transparent *)
heImage[shots_] := With[{c = BinCounts[shots, {heXR[[1]], heXR[[2]], heBin}, {heYR[[1]], heYR[[2]], heBin}]/(0.009 Length[shots])},
   Image[Image[Reverse[Transpose[Map[Append[List @@ ColorConvert[ColorData["SunsetColors"][0.15 + 0.8 Min[#, 1]], "RGB"], Min[1, 3 #]] &, c, {2}]]], ColorSpace -> "RGB"], "Byte"]];
(* the images of every time of both runs *)
heImages = heImage /@ #["Shots"] & /@ heRun;
(* the time axis and its label for each run: wait t for Ramsey, total free time T for the echo *)
heAxis = <|"Ramsey" -> {"t", {3, 2}, "wait"}, "Hahn echo" -> {"T", {3, 1}, "total free time T"}|>;
(* time k: its shot image placed along the time axis, the reference centers, and the means so far with the newest in green *)
heFrame[key_, k_] := With[{r = heRun[key], t = heRun[key, "Ts"][[k]], a = heAxis[key]}, Graphics3D[{
     {GrayLevel[0.4], Dashed, Line[Prepend[#, t] & /@ r["Refs"]]},
     {Texture[heImages[key][[k]]], EdgeForm[GrayLevel[0.6]], Polygon[{{t, heXR[[1]], heYR[[1]]}, {t, heXR[[2]], heYR[[1]]}, {t, heXR[[2]], heYR[[2]]}, {t, heXR[[1]], heYR[[2]]}},
       VertexTextureCoordinates -> {{0, 0}, {1, 0}, {1, 1}, {0, 1}}]},
     {RGBColor[0.18, 0.42, 0.75], AbsolutePointSize[4], Point[Prepend[r["Refs"][[1]], t]], RGBColor[0.85, 0.35, 0.2], Point[Prepend[r["Refs"][[2]], t]]},
     {Black, AbsoluteThickness[2], Line[MapThread[Prepend, {r["Means"][[;; k]], r["Ts"][[;; k]]}]]},
     {RGBColor[0.0, 0.6, 0.4], AbsolutePointSize[7], Point[Prepend[r["Means"][[k]], t]]}},
    PlotRange -> {{0, Ceiling[Max[r["Ts"]]]}, heXR, heYR}, BoxRatios -> {2.6, 0.8, 1}, Axes -> {True, False, False}, AxesLabel -> {a[[1]] <> " (μs)", None, None},
    ViewPoint -> {1.6, -2.6, 1.4}, ViewVertical -> {0, 0, 1}, Lighting -> "Neutral", ImageSize -> 260,
    PlotLabel -> Style[Row[{a[[1]], " = ", NumberForm[t, a[[2]]], " μs"}], 11]]];
(* the caption under it *)
heFrameKey[key_] := Pane[Style["plane: the " <> ToString[Length[First[heRun[key, "Shots"]]]] <> " single shots at that " <> heAxis[key][[3]] <>
     ", in the IQ plane turned so |0⟩ sits above |1⟩;  green: their mean;  blue and orange: the |0⟩ and |1⟩ reference centers;  black: the means so far", 8], 260];
(* the two runs side by side, each with its own slider *)
Grid[{{Manipulate[Column[{heFrame["Ramsey", k], heFrameKey["Ramsey"]}, Alignment -> Center],
   {{k, 1, "Ramsey wait"}, 1, Length[heT["Ramsey"]], 1, ControlType -> Animator, AnimationRunning -> False, AnimationRepetitions -> 1, DefaultDuration -> 30},
   SaveDefinitions -> True],
  Manipulate[Column[{heFrame["Hahn echo", k], heFrameKey["Hahn echo"]}, Alignment -> Center],
   {{k, 1, "echo T"}, 1, Length[heT["Hahn echo"]], 1, ControlType -> Animator, AnimationRunning -> False, AnimationRepetitions -> 1, DefaultDuration -> 30},
   SaveDefinitions -> True]}}, Spacings -> 1, Alignment -> Top]
```

Both fits together, as coherence: the Ramsey points with the fitted fringe and its envelope, and the echo points with their fitted decay, the Ramsey envelope and the limit $e^{-T/2T_1}$ that energy relaxation alone allows, with $T_1$ from the stored calibration. In our run the echo points settle a little below zero rather than at the equal mixture:

```wl
(* both fits: the Ramsey fringe with its envelope, and the echo decay against the Ramsey envelope and the T1 limit *)
(* the fitted envelope *)
heEnv[k_][s_] := Exp[-(s/heτ)^heN] /. heP[k];
(* the fitted curve and the envelope band, in units of the reference half-distance *)
heCurve[k_][s_] := heFit[k][s]/heRef[k];
(* the envelope above and below the fitted offset *)
heBand[k_, sign_][s_] := ((heC /. heP[k]) + sign (heA /. heP[k]) heEnv[k][s])/heRef[k];
(* a fitted parameter with its error *)
heAround[k_, x_] := Around[x /. heP[k], heFit[k]["ParameterErrors"][[First[FirstPosition[Keys[heP[k]], x]]]]];
(* the style shared by both panels *)
heStyle = Sequence[Frame -> True, Axes -> False, LabelStyle -> {11, FontFamily -> "Helvetica"}, AspectRatio -> 0.7, ImageSize -> 320,
   GridLines -> {None, {0}}, GridLinesStyle -> GrayLevel[0.8]];
(* a key box *)
heKey[items_] := Framed[Style[Grid[items, Alignment -> {Left, Center}, Spacings -> {0.6, 0.3}], Black], Background -> White, FrameStyle -> None, FrameMargins -> 4];
(* a short line or a dot for the key *)
heSwatch[st_, pts_ : False] := Graphics[If[pts, {st, Disk[{0.5, 0}, 0.18]}, {st, Line[{{0, 0}, {1, 0}}]}], ImageSize -> {22, 10}, PlotRange -> {{0, 1}, {-0.3, 0.3}}];
(* the Ramsey key *)
heRamseyKey = heKey[{{heSwatch[heColors["Ramsey"], True], "data"}, {heSwatch[Directive[heColors["Ramsey"], AbsoluteThickness[1.2]]], "fit"},
    {heSwatch[Directive[GrayLevel[0.35], Dashed]], "envelope"}}];
(* a box of fitted values *)
heValueRow[items_] := Framed[Style[Column[items, Alignment -> Right, Spacings -> 0.2], Black], Background -> White, FrameStyle -> None, FrameMargins -> 4];
(* the Ramsey values: T2*, β and the fringe frequency *)
heRamseyValues = heValueRow[{Row[{Subsuperscript["T", 2, "*"], " = ", heAround["Ramsey", heτ], " μs"}], Row[{"β = ", heAround["Ramsey", heN]}], Row[{"fringe ", heAround["Ramsey", heF], " MHz"}]}];
(* the echo key *)
heEchoKey = heKey[{{heSwatch[heColors["Hahn echo"], True], "data"}, {heSwatch[Directive[heColors["Hahn echo"], AbsoluteThickness[1.5]]], "fit"},
    {heSwatch[Directive[GrayLevel[0.35], Dashed]], "Ramsey envelope"}, {heSwatch[Directive[GrayLevel[0.55], Dotted, AbsoluteThickness[1.5]]], Row[{"limit ", Superscript["e", Row[{"-T/2", Subscript["T", 1]}]]}]}}];
(* the echo values: T2E, β and 2 T1 *)
heEchoValues = heValueRow[{Row[{Subscript["T", "2E"], " = ", heAround["Hahn echo", heτ], " μs"}], Row[{"β = ", heAround["Hahn echo", heN]}], Row[{"2", Subscript["T", 1], " = ", Round[2 heT1], " μs, calibration"}]}];
(* the time axes run to the last measured time *)
heTmax = Ceiling[Max[#]] & /@ heT;
(* one panel: the curves, the measured points, and the key and fitted values inset at the top and bottom right *)
heFitPanel[k_, curves_, styles_, opts_, size_, yRange_, xLabel_, label_, key_, values_] := Show[Plot[Evaluate[curves], {s, 0, heTmax[k]}, opts, PlotRange -> All, PlotStyle -> styles],
   ListPlot[Transpose[{heT[k], heCoherence[k]}], PlotStyle -> Directive[heColors[k], AbsolutePointSize[size]]],
   heStyle, PlotRange -> {{0, heTmax[k]}, yRange}, FrameLabel -> {xLabel, "coherence"}, PlotLabel -> Style[label, 11, FontFamily -> "Helvetica"],
   Epilog -> {Inset[Style[key, 9, FontFamily -> "Helvetica"], Scaled[{0.98, 0.98}], {Right, Top}], Inset[Style[values, 9, FontFamily -> "Helvetica"], Scaled[{0.98, 0.03}], {Right, Bottom}]}];
(* the Ramsey fit beside the echo fit, the echo drawn with the Ramsey envelope and the T1 limit *)
Grid[{{
   heFitPanel["Ramsey", {heCurve["Ramsey"][s], heBand["Ramsey", 1][s], heBand["Ramsey", -1][s]},
    {Directive[heColors["Ramsey"], AbsoluteThickness[1.2]], Directive[GrayLevel[0.35], Dashed], Directive[GrayLevel[0.35], Dashed]}, {PlotPoints -> 400}, 3.5, {-1.15, 1.15}, "free time t (μs)",
    Row[{"Ramsey on ", heData["Qubit"], ", drive ", Round[heData["Settings", "Drive detuning (Hz)"]/10^6], " MHz above stored"}], heRamseyKey, heRamseyValues],
   heFitPanel["Hahn echo", {heCurve["Hahn echo"][s], heBand["Ramsey", 1][s], Exp[-s/(2 heT1)]},
    {Directive[heColors["Hahn echo"], AbsoluteThickness[1.5]], Directive[GrayLevel[0.35], Dashed], Directive[GrayLevel[0.55], Dotted, AbsoluteThickness[1.5]]}, {}, 6, {-0.45, 1.12}, "total free time T (μs)",
    Row[{"Hahn echo on ", heRun["Hahn echo", "Data", "Qubit"]}], heEchoKey, heEchoValues]}}, Spacings -> 2]
```

The two fits say how fast the noise is. In our run on qB5 the Ramsey envelope was close to Gaussian, so most of what dephased the qubit was a frequency fixed within each shot and changing between shots; the refocusing π pulse cancelled that part, and the echo time $T_{2E}$ came out several times $T_2^*$, still well short of $2T_1$, so some dephasing remained that one π pulse cannot reverse. If instead the Ramsey decay is close to exponential and the echo points fall on the Ramsey envelope, the frequency changes faster than the free time and a single π pulse undoes almost nothing; the echo then lies well below $e^{-T/2T_1}$ without breaking $T_{2E}\le 2T_1$. In either case more refocusing pulses, as in the Carr-Purcell-Meiboom-Gill (CPMG) sequence, are the next test: they help against noise slower than the spacing between pulses.

### Entanglement held by a pump on an IBM processor

Two qubits are in the cluster state when both stabilizers $K_1=X_1Z_2$ and $K_2=Z_1X_2$ equal $+1$. A third qubit, the ancilla, can drive them there without anyone reading it: it picks up the value of one stabilizer, flips the pair back into the $+1$ branch when the value is $-1$, and is reset unread. Each reset carries entropy out of the pair, which works against the noise. How much entanglement does it hold on a real processor, and can a model built from the processor's own calibration say so before the run?

$$
K_1K_2=Y_1Y_2,\qquad F=\langle\psi|\rho|\psi\rangle=\frac{1}{4}\left(1+\langle X_1Z_2\rangle+\langle Z_1X_2\rangle+\langle Y_1Y_2\rangle\right),
$$

and every separable state has $F\le\frac{1}{2}$, so a fidelity above $\frac{1}{2}$ certifies entanglement. Each expectation value is a parity read from counts after rotating the pair into the matching basis.

One pump cycle (left), and the three jobs sent to the processor (right): the same three cycles, each half drawn as one block, then local rotations $R_{n_1}(\theta_1)$ and $R_{n_2}(\theta_2)$ into a basis $B$ that turns one stabilizer into a plain two-bit readout; the key gives each job's rotations.

```wl
(* reset the ancilla, wire 2, to |0⟩ *)
pumpReset = QuantumOperator[QuantumState["0"], {{2}, {}}];
(* the two halves of one pump cycle, each ending with the ancilla reset *)
pumpHalves = {{"H" -> 2, "CNOT" -> {2, 1}, "CZ" -> {2, 3}, "H" -> 2, "CZ" -> {2, 1}, pumpReset}, {"H" -> 2, "CZ" -> {2, 1}, "CNOT" -> {2, 3}, "H" -> 2, "CZ" -> {2, 3}, pumpReset}};
(* one full cycle *)
pumpCycle = Catenate[pumpHalves];
(* the rotation before readout for each job's stabilizer *)
pumpBasis = <|"X1Z2" -> {"H" -> 1}, "Z1X2" -> {"H" -> 3}, "Y1Y2" -> {"RZ"[-Pi/2] -> 1, "H" -> 1, "RZ"[-Pi/2] -> 3, "H" -> 3}|>;
(* the label of each half *)
pumpLabels = {Style["K\:2081 = X\:2081Z\:2082", 13], Style["K\:2082 = Z\:2081X\:2082", 13]};
(* an empty labeled box, for drawing *)
pumpBox[label_, wires_] := QuantumOperator[IdentityMatrix[2^Length[wires]], wires, "Label" -> label];
(* the label of a basis rotation *)
pumpBasisBox[k_] := Row[{Subscript["R", Subscript["n", k]], "(", Subscript["\[Theta]", k], ")"}];
(* short labels for the halves *)
pumpJobLabels = {Style["K\:2081", 13], Style["K\:2082", 13]};
(* a job: three cycles with the last reset dropped, the basis rotation, and the readout *)
pumpJobsShown = QuantumCircuitOperator[Join[Flatten[Table[MapThread[QuantumCircuitOperator, {If[c == 3, {pumpHalves[[1]], Most[pumpHalves[[2]]]}, pumpHalves], pumpJobLabels}], {c, 3}]],
    {pumpBox[pumpBasisBox[1], {1}], pumpBox[pumpBasisBox[2], {3}], "M" -> 1, "M" -> 3}]];
(* the three jobs' bases *)
pumpJobKey = Style[Row[{"job 1:  B = X\:2081Z\:2082  (H on qubit 1)", "job 2:  B = Z\:2081X\:2082  (H on qubit 2)",
     Row[{"job 3:  B = Y\:2081Y\:2082  (", Subscript["R", "Z"], "(\[Minus]\[Pi]/2) then H on both)"}]}, Spacer[30]], 13, FontFamily -> "Helvetica"];
(* one cycle beside a job, with the key below *)
Column[{Grid[{{Show[QuantumCircuitOperator[MapThread[QuantumCircuitOperator, {pumpHalves, pumpLabels}]]["Diagram", "WireLabels" -> {"1", "ancilla", "2"}],
     PlotRangeClipping -> False, ImagePadding -> {{50, 10}, {10, 40}}, ImageSize -> 350],
    pumpJobsShown["Diagram", "WireLabels" -> {"1", "ancilla", "2"}, "Expand" -> 0, "RotateGateLabel" -> False, ImageSize -> 450]}}, Spacings -> 3, Alignment -> Center], pumpJobKey}, Spacings -> 2, Alignment -> Center]
```

We ran the pump on 11 November 2026 on ibm_fez qubits 123, 122 and 121, with the ancilla 122 in the middle; among the ten best-calibrated lines of three neighbors, this one had the highest predicted fidelity in that day's calibration. Three circuits are sent, one per basis: three pump cycles with the last reset dropped, the rotation into the basis, and a readout of the two outer qubits, each run for 4096 shots. The cell below builds them and draws them as they are sent, with $R_Z$ in job 3 standing for $R_Z(-\pi/2)$:

```wl
(* the physical qubits on ibm_fez: left qubit, ancilla, right qubit *)
pumpLine = {123, 122, 121};
(* the three circuits: three pump cycles with the last reset dropped, the rotation into one basis, and the readout of the two outer qubits *)
pumpCircuits = QuantumCircuitOperator[Join[Most[Catenate[ConstantArray[pumpCycle, 3]]], #, {"M" -> 1, "M" -> 3}]] & /@ pumpBasis;
(* for drawing only: RZ written short, so its box can hold the label *)
pumpDrawn[qc_] := QuantumCircuitOperator[Replace[qc["Operators"], op_QuantumOperator /; MatchQ[op["Label"], Subscript["R", "Z"][_]] :> QuantumOperator[op, "Label" -> Subscript["R", "Z"]], {1}]];
(* each circuit's diagram, labeled by the stabilizer it reads *)
Column[MapThread[Labeled[pumpDrawn[#1]["Diagram", "WireLabels" -> {"1", "ancilla", "2"}, ImageSize -> 900], Style[Row[{"job ", #2, ":  B = ", #3}], 13], Top] &,
   {Values[pumpCircuits], {1, 2, 3}, {"X\:2081Z\:2082", "Z\:2081X\:2082", "Y\:2081Y\:2082"}}], Spacings -> 1.5]
```

**The cell below sends these three jobs to IBM's ibm_fez processor and uses your account's QPU time.** It needs an IBM Quantum account: copy your API key and your instance's CRN from the IBM Quantum Platform dashboard and paste them in place of the two "xxx"; until then the cell sends nothing. It connects, reads the day's calibration of the three qubits, sends the circuits, waits for them, and collects the counts and the calibration into `pumpMine`, in the form of our saved run. `IBMJobSubmit` compiles and sends the circuits through qiskit, and QuantumFramework sets up a Python with qiskit the first time it runs. A job that is still queued when the wait ends, after about an hour, is collected by evaluating the last line again later. To analyse your run instead of ours, change `pumpSaved` to `pumpMine` where the saved run is read below:

```wl
#| eval: false
(* your IBM Quantum instance CRN and API key in place of the two "xxx"; until then the cell sends nothing *)
pumpCRN = "xxx"; pumpKey = "xxx";
(* with a CRN and key: connect, read the day's calibration, send the three jobs *)
If[pumpCRN =!= "xxx" && pumpKey =!= "xxx",
  LocalSymbol["ibm_crn"] = pumpCRN;
  (* connect *)
  pumpService = ServiceConnect["IBMQuantumPlatform", "New", Authentication -> {"apikey" -> pumpKey}];
  (* the day's calibration of the three qubits and their two pairs, keyed by wire 1, 2, 3; times in μs *)
  pumpModel = pumpService["DeviceModel", "Backend" -> "ibm_fez"];
  (* the raw calibration, for gate lengths *)
  pumpProps = pumpService["RawBackendProperties", "BackendID" -> "ibm_fez"];
  (* a gate's length in μs, or the default *)
  pumpLength[gate_, qs_, default_] := Replace[FirstCase[pumpProps["gates"], g_ /; g["gate"] === gate && g["qubits"] === qs :>
        FirstCase[g["parameters"], p_ /; p["name"] === "gate_length" :> p["value"], Missing[]], Missing[]], _Missing -> default]/1000.;
  (* each wire's physical qubit *)
  pumpWires = AssociationThread[{1, 2, 3}, pumpLine];
  (* the two qubit pairs *)
  pumpPairs = <|{1, 2} -> Sort[pumpLine[[{1, 2}]]], {2, 3} -> Sort[pumpLine[[{2, 3}]]]|>;
  (* one calibration value for each wire *)
  pumpQubit[key_] := pumpModel["Qubits"][#][key] & /@ pumpWires;
  (* the rates and durations the noise model uses *)
  pumpCalibration = <|"Line" -> pumpLine, "T1" -> pumpQubit["T1"], "T2" -> pumpQubit["T2"], "P10" -> pumpQubit["ProbMeas1Prep0"], "P01" -> pumpQubit["ProbMeas0Prep1"],
     "Readout" -> pumpQubit["ReadoutError"], "SX" -> (pumpModel["SXErrors"][#] & /@ pumpWires), "SXLength" -> (pumpLength["sx", {#}, 32] & /@ pumpWires),
     "ResetLength" -> pumpLength["reset", {pumpLine[[2]]}, 1684], "CZ" -> (pumpModel["CZ"][#]["Error"] & /@ pumpPairs), "CZLength" -> (pumpModel["CZ"][#]["Duration"]/1000. & /@ pumpPairs)|>;
  (* the three circuits, sent and waited for *)
  pumpJobs = IBMJobSubmit[#, "ibm_fez", "Shots" -> 4096, "InitialLayout" -> pumpLine, "OptimizationLevel" -> 1, "Wait" -> True] & /@ pumpCircuits];
(* once all three have finished: each job's counts of the two measured qubits, keyed by bit list *)
pumpMine = If[AssociationQ[pumpJobs], Enclose[With[{jobs = #["Refresh"] & /@ pumpJobs}, ConfirmAssert[AllTrue[jobs, #["Status"] === "Completed" &]];
      <|"Date" -> DateString[{"Year", "-", "Month", "-", "Day"}], "Backend" -> "ibm_fez", "Line" -> pumpLine, "Rates" -> pumpCalibration, "Counts" -> (KeySort[#["Counts"]] & /@ jobs)|>]],
  (* nothing sent: say what is needed *)
  Missing["NotRun", "Sending the jobs needs an IBM Quantum API key and instance CRN: paste them in place of the two \"xxx\" above."]]
```

The prediction builds the same circuits as IBM compiles them, gate by gate, with QF channels for the noise the calibration lists: each gate's error as depolarizing noise, amplitude and phase damping from $T_1$ and $T_2$ while a qubit waits (the pair waits through every reset of the ancilla), a reset that leaves the ancilla excited with probability equal to its readout error, and each qubit's readout error on the counts. It was recorded before the jobs were submitted, together with the calibration it used, so the cells below recompute it from that calibration. One cycle as the model simulates it, its two halves one above the other, each noise channel marked by a letter and its calibrated strength left out:

```wl
(* idle noise for time t on wire w: amplitude damping from T1, phase damping from T2 *)
pumpIdle[r_, t_, w_] := If[t <= 0, {}, With[{g = 1 - Exp[-t/r["T1"][w]], c = Min[1, Exp[-t/r["T2"][w] + t/(2 r["T1"][w])]]},
    {QuantumChannel["AmplitudeDamping"[g] -> {w}], QuantumChannel["PhaseDamping"[1 - c^2] -> {w}]}]];
(* two-qubit depolarizing noise on the pair jointly: each of the 15 two-qubit Paulis with probability lam/16;
   QF's "Depolarizing" on two wires is the product of two one-qubit channels, a different channel *)
pumpPaulis2 = Catenate[Outer[KroneckerProduct, #, #, 1]] &[{IdentityMatrix[2], PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]}];
pumpDep2[lam_, ws_] := QuantumChannel[Prepend[Sqrt[lam/16] Rest[pumpPaulis2], Sqrt[1 - 15 lam/16] IdentityMatrix[4]], ws];
(* each native gate with its noise: RZ exact, √X and X with depolarizing, CZ with two-qubit depolarizing, reset with a reset error *)
pumpGate[r_, {"rz", {t_}, {w_}}] := {QuantumOperator["RZ"[t], {w}]};
pumpGate[r_, {"sx", _, {w_}}] := {QuantumOperator["V", {w}], QuantumChannel["Depolarizing"[2 r["SX"][w]] -> {w}]};
pumpGate[r_, {"x", _, {w_}}] := {QuantumOperator["X", {w}], QuantumChannel["Depolarizing"[2 r["SX"][w]] -> {w}]};
pumpGate[r_, {"cz", _, ws_}] := {QuantumOperator["CZ", ws], pumpDep2[4/3 r["CZ"][Sort[ws]], ws]};
pumpGate[r_, {"reset", _, {w_}}] := {QuantumChannel["ResetError"[1 - r["Readout"][w], r["Readout"][w]] -> {w}]};
(* each native gate's duration *)
pumpDuration[r_, {"cz", _, ws_}] := r["CZLength"][Sort[ws]];
pumpDuration[r_, {"sx" | "x", _, {w_}}] := r["SXLength"][w];
pumpDuration[r_, {"reset", _, _}] := r["ResetLength"];
pumpDuration[_, _] := 0.;
(* add one instruction: idle noise on its wires until they are free, then the gate; their clocks move on *)
pumpStep[r_][{els_, clock_}, i : {name_, _, ws_}] := If[MemberQ[{"measure", "barrier"}, name], {els, clock},
   With[{start = Max[clock /@ ws]}, {Join[els, Catenate[pumpIdle[r, start - clock[#], #] & /@ ws], pumpGate[r, i]],
     Join[clock, AssociationThread[ws, start + pumpDuration[r, i]]]}]];
(* the noisy circuit of an instruction list, the outer qubits idling to the end *)
pumpElements[r_, ins_] := With[{s = Fold[pumpStep[r], {{}, <|1 -> 0., 2 -> 0., 3 -> 0.|>}, ins]},
   With[{tEnd = Max[s[[2]] /@ {1, 3}]}, Join[s[[1]], Catenate[pumpIdle[r, tEnd - s[[2]][#], #] & /@ {1, 3}]]]];
(* H in native gates *)
pumpH[w_] := {{"rz", {Pi/2}, {w}}, {"sx", {}, {w}}, {"rz", {Pi/2}, {w}}};
(* CNOT in native gates *)
pumpCNOT[c_, t_] := Join[pumpH[t], {{"cz", {}, {c, t}}}, pumpH[t]];
(* one cycle in native gates *)
pumpCycleNative = Join[pumpH[2], pumpCNOT[2, 1], {{"cz", {}, {2, 3}}}, pumpH[2], {{"cz", {}, {2, 1}}}, {{"reset", {}, {2}}},
   pumpH[2], {{"cz", {}, {2, 1}}}, pumpCNOT[2, 3], pumpH[2], {{"cz", {}, {2, 3}}}, {{"reset", {}, {2}}}];
(* three cycles, the last reset dropped, then the rotation into each job's basis *)
pumpPrefix = Most[Catenate[ConstantArray[pumpCycleNative, 3]]];
(* a whole job in native gates *)
pumpNative[b_] := Join[pumpPrefix, <|"X1Z2" -> pumpH[1], "Z1X2" -> pumpH[3], "Y1Y2" -> Join[{{"rz", {-Pi/2}, {1}}}, pumpH[1], {{"rz", {-Pi/2}, {3}}}, pumpH[3]]|>[b]];
(* our run of 11 November 2026 on qubits 123, 122, 121, with the calibration its prediction was recorded from *)
pumpSaved = Import["https://www.wolframcloud.com/obj/mohammadb/EU-Tour-2026/ibm-fez-pump-2026-11-11.wxf"];
pumpMeasured = pumpSaved;   (* pumpMine for your own run *)
(* the run's calibration *)
pumpRates = pumpMeasured["Rates"];
(* the noisy model of one cycle *)
pumpModelEls = pumpElements[pumpRates, pumpCycleNative];
(* one letter per channel, so the two halves fit one above the other; the key under the diagrams names them *)
pumpChannelName[e_] := Which[MatchQ[e["Label"], "AmplitudeDamping"[___]], "\[ScriptCapitalA]",
   MatchQ[e["Label"], "PhaseDamping"[___]], "\[ScriptCapitalP]", MatchQ[e["Label"], "ResetError"[___]], "\[ScriptCapitalR]", True, "\[ScriptCapitalD]"];
(* the model with those letters, and √X written for V *)
pumpNamed = Which[MatchQ[#, _QuantumChannel], QuantumChannel[#, "Label" -> pumpChannelName[#]],
    MatchQ[#, _QuantumOperator] && #["Label"] === "V", QuantumOperator[#, "Label" -> Sqrt["X"]], True, #] & /@ pumpModelEls;
(* where the first half ends: its reset error *)
pumpHalfEnd = First[FirstPosition[pumpModelEls, e_ /; MatchQ[e, _QuantumChannel] && MatchQ[e["Label"], "ResetError"[___]], Missing[], {1}, Heads -> False]];
(* each half of the cycle as its own diagram, one above the other *)
Column[Append[MapThread[Show[QuantumCircuitOperator[{QuantumCircuitOperator[#1, #2]}]["Diagram", "WireLabels" -> {"1", "ancilla", "2"}, "RotateGateLabel" -> False],
      PlotRangeClipping -> False, ImagePadding -> {{50, 10}, {4, 22}}, ImageSize -> 630] &, {{Take[pumpNamed, pumpHalfEnd], Drop[pumpNamed, pumpHalfEnd]}, pumpLabels}],
   Style["\[ScriptCapitalD]  depolarizing     \[ScriptCapitalA]  amplitude damping     \[ScriptCapitalP]  phase damping     \[ScriptCapitalR]  reset error", 11, FontFamily -> "Helvetica"]],
  Spacings -> 0.4, Alignment -> Center]
```

Our counts of 11 November 2026 are saved at a public address, together with the calibration they were predicted from. The cell below reads them, or your own counts after the cell above has run, and sets them against the exact cluster state and the prediction, recomputed from the same calibration; for our run it also checks the prediction against the numbers recorded before the jobs were submitted:

```wl
(* the measured counts *)
pumpCounts = pumpMeasured["Counts"];
(* the prediction: the three cycles simulated once from |000>, then each basis rotation, the ancilla traced out,
   and each qubit's readout confusion applied to the two-bit probabilities *)
(* each qubit's readout confusion matrix *)
pumpConf[w_] := {{1 - pumpRates["P10"][w], pumpRates["P01"][w]}, {pumpRates["P10"][w], 1 - pumpRates["P01"][w]}};
(* apply elements to a state, dense *)
pumpApply[s_, els_] := QuantumCircuitOperator[els][s, Method -> "Schrodinger"];
(* the parity of the two outer qubits after readout errors *)
pumpReadParity[s_] := {1, -1, -1, 1} . KroneckerProduct[pumpConf[1], pumpConf[3]] . QuantumPartialTrace[s, {2}]["ProbabilitiesList"];
(* the predicted parity of each job *)
pumpPredicted = With[{s = Fold[pumpStep[pumpRates], {{}, <|1 -> 0., 2 -> 0., 3 -> 0.|>}, pumpPrefix]},
   With[{rho = pumpApply[QuantumState["000"], s[[1]]]},
    AssociationMap[Function[b, With[{t = Fold[pumpStep[pumpRates], {{}, s[[2]]}, Drop[pumpNative[b], Length[pumpPrefix]]]},
       With[{tEnd = Max[t[[2]] /@ {1, 3}]}, pumpReadParity[pumpApply[rho, Join[t[[1]], Catenate[pumpIdle[pumpRates, tEnd - t[[2]][#], #] & /@ {1, 3}]]]]]]], Keys[pumpBasis]]]];
(* for our run, the same numbers as the prediction recorded before the jobs were submitted *)
If[KeyExistsQ[pumpMeasured, "RecordedParities"], Enclose[ConfirmAssert[Max[Abs[Values[pumpPredicted] - Values[pumpMeasured["RecordedParities"]]]] < 10^-10], Abort[] &]];
(* the exact two-qubit cluster state *)
pumpCluster = QuantumState["Graph"[Graph[{1 <-> 2}]]];
(* its three stabilizer values *)
pumpExact = AssociationThread[Keys[pumpCounts], Re[pumpCluster["Dagger"][QuantumOperator[#][pumpCluster]]["Scalar"]] & /@ {"XZ", "ZX", "YY"}];
(* the parity from counts *)
pumpParity = Function[c, N[Total[KeyValueMap[(-1)^Total[#1] #2 &, c]]/Total[c]]];
(* the measured parities *)
pumpParities = pumpParity /@ pumpCounts;
(* the fidelity with the cluster state, from the three parities *)
pumpF = Function[p, (1 + Total[p])/4];
(* its statistical error *)
pumpFError = Sqrt[Total[(1 - Values[pumpParities]^2)/(Total /@ Values[pumpCounts])]]/4;
(* colors *)
pumpColors = ColorData[97] /@ {1, 2, 3};
(* label style *)
pumpLabelStyle = Sequence[11, FontFamily -> "Helvetica"];
(* parities and fidelity: exact, predicted, measured *)
Column[{Grid[{{
    BarChart[Transpose[Values[{pumpExact, pumpPredicted, pumpParities}]], ChartStyle -> pumpColors, ChartLabels -> {{"X\:2081Z\:2082", "Z\:2081X\:2082", "Y\:2081Y\:2082"}, None}, ImagePadding -> {{55, 10}, {30, 30}},
     Frame -> True, FrameLabel -> {None, "parity"}, PlotRange -> {Floor[Min[Values[{pumpPredicted, pumpParities}]], 0.1] - 0.1, 1.02}, PlotRangeClipping -> True, AspectRatio -> 0.45, ImageSize -> 300,
     PlotLabel -> Style["the three stabilizers", pumpLabelStyle]],
    BarChart[{pumpF[pumpExact], pumpF[pumpPredicted], pumpF[pumpParities]}, ChartStyle -> pumpColors, Epilog -> {Directive[GrayLevel[0.5], Dashed, AbsoluteThickness[1.5]], Line[{{0.4, 1/2}, {3.6, 1/2}}]}, ImagePadding -> {{55, 10}, {30, 30}}, Frame -> True, FrameLabel -> {None, "fidelity F"}, FrameTicks -> {{Automatic, None}, {None, None}},
     PlotRange -> {{0.4, 3.6}, {0, 1.05}}, AspectRatio -> 0.45, ImageSize -> 300,
     PlotLabel -> Style[Row[{pumpMeasured["Backend"], ", ", pumpMeasured["Date"], ": F = ", NumberForm[pumpF[pumpParities], {3, 3}], " \[PlusMinus] ", NumberForm[pumpFError, 1]}], pumpLabelStyle]]}},
   Spacings -> 1.5, Alignment -> {Center, Top}],
  Row[{SwatchLegend[pumpColors, {"exact cluster state", "predicted from the calibration", pumpMeasured["Backend"]}, LegendLayout -> "Row", LabelStyle -> {pumpLabelStyle}],
    Spacer[15], LineLegend[{Directive[GrayLevel[0.5], Dashed, AbsoluteThickness[1.5]]}, {"separable states: F \[LessEqual] 1/2"}, LabelStyle -> {pumpLabelStyle}]}]}, Spacings -> 1, Alignment -> Center]
```

In our run of 11 November 2026, prediction and measurement both sit far above the line $F=\frac{1}{2}$, so the pair ends entangled after three pumped rounds of resets that nobody reads. The model gets the order of the three parities right: $Z_1X_2$, pumped last in each cycle, holds best, while $X_1Z_2$ and $Y_1Y_2$ lose more. It is optimistic by far more than the shot noise, so the run loses something the calibration-based model does not capture.

### Stabilizer pumping of a ten-qubit cluster state on a QPU

Dissipation usually destroys entanglement, but engineered dissipation can create it. In stabilizer pumping (Barreiro et al., 2011), a repeated cycle of gates and qubit resets drives a register from any initial state into a target stabilizer state, the fixed point of the cycle. Here the target is the ten-qubit linear cluster state, the +1 eigenstate of the stabilizers $K_v=Z_{v-1}X_vZ_{v+1}$, with $K_1=X_1Z_2$ and $K_{10}=Z_9X_{10}$ at the ends. Starting from all qubits in $|0\rangle$, does stabilizer pumping reach genuine ten-qubit entanglement on a QPU, and can a noise model built from the QPU's calibration data predict how much, before the run?

The cluster state is the graph state of the chain: one vertex per qubit and an edge between neighbors. Starting from all qubits in $|0\rangle$, $H$ on every qubit followed by CZ on every edge gives a state whose stabilizers are exactly these $K_v$, each with $\langle K_v\rangle=+1$; QuantumFramework tracks the stabilizers through the gates, without the $2^{10}$ amplitudes. Each pumping cycle resets the sites in two groups, drawn in two colors: the odd sites first, then the even sites. The grouping is a choice, not a requirement: as the cycle below shows, any split of the sites reaches the same state, and each group costs two CZ layers:

```wl
(* ten qubits *)
chainN = 10;
(* the chain, odd sites orange and even sites blue *)
chainGraph = PathGraph[Range[chainN], VertexLabels -> Placed["Name", Center], VertexSize -> 0.6,
   VertexStyle -> (# -> If[OddQ[#], RGBColor[0.85, 0.45, 0.2], RGBColor[0.25, 0.5, 0.8]] & /@ Range[chainN]),
   VertexLabelStyle -> Directive[White, 10, Bold], EdgeStyle -> Directive[GrayLevel[0.4], AbsoluteThickness[2]], ImageSize -> 420];
(* H on every qubit, then CZ on every edge of the graph, followed through the stabilizers *)
chainCluster = PauliStabilizer["Graph"[chainGraph]];
(* the chain as a graph; below it the circuit, H on every qubit then CZ on every edge, and each stabilizer K_j of the state with its expectation value *)
Column[{chainGraph,
  Grid[{{QuantumCircuitOperator["Graph"[chainGraph]]["Diagram", ImageSize -> {Automatic, 150}],
     Grid[Prepend[MapIndexed[{Subscript[Style["K", Italic], First[#2]], #1, chainCluster["Expectation", #1]} &, chainCluster["Stabilizers"]],
       {"", "stabilizer", Row[{"⟨", Style["K", Italic], "⟩"}]}], Spacings -> {2, 0.4}, Alignment -> {{Left, Left, Center}},
      BaseStyle -> {11, FontFamily -> "Courier"}, Dividers -> {None, {2 -> GrayLevel[0.7]}}]}}, Spacings -> 3, Alignment -> Center], Spacer[{1, 6}]}, Alignment -> Center, Spacings -> {1.5, 0}]
```

The CZ layer, CZ on every edge, is what just turned $|+\rangle$ on every qubit into the cluster state. CZ is its own inverse, so applying the layer again maps the cluster state back to $|+\rangle$ on every qubit, and each three-qubit $K_v$ to the single-qubit $X_v$. The value of $K_v$ is then held by qubit $v$ alone, and the pumping uses this. The first step of each cycle applies the CZ layer, resets the qubits on the odd sites to $|0\rangle$, rotates them to $|+\rangle$ with $H$, which sets their $X_v$ to $+1$ whatever it was, and applies the CZ layer again. Every $K_v$ with $v$ odd is now $+1$, while those with $v$ even, held by qubits that were not reset, keep their values; the second step does the same for the even sites. The reset is the dissipation: it discards whatever error the qubit held, and no measurement outcome is used. Entanglement is certified by the witness

$$
\mathcal{W}=\frac{3}{2}-P_{\rm odd}-P_{\rm even},
$$

where $P_{\rm odd}$ is the probability that every $K_v$ with $v$ odd reads $+1$ when the odd sites are read in $X$ and the even sites in $Z$, and $P_{\rm even}$ likewise with odd and even swapped.

$\mathcal{W}$ depends only on the $K_v$, so it is diagonal in the graph-state basis: the $2^{10}$ joint eigenstates of the ten $K_v$, which are the cluster state and the cluster state after $Z$ on any subset of qubits, $Z_v$ flipping the sign of $K_v$ alone. Any state of the chain has populations $p_j$ in this basis, and $\langle \mathcal{W}\rangle=\sum_j p_j \mathcal{W}_j$. QuantumFramework builds all $2^{10}$ as stabilizer states and evaluates $\mathcal{W}$ on each:

```wl
(* the 2^10 stabilizer states: the cluster state, and the cluster state after Z on every subset of qubits; Z on qubit v flips K_v alone *)
(* the sign of each K_v on each state, read from its stabilizer tableau: always +1 or -1, so each state is one joint eigenstate of the ten K_v *)
chainSigns = chainCluster["ApplyCircuit", ("Z" -> # &) /@ #]["StabilizerSigns"] & /@ Subsets[Range[chainN]];
(* the witness 3/2 - P_odd - P_even with P = product of (1 + K_v)/2 over the odd or the even sites *)
chainWValues = 3/2 - Times @@ ((1 + #[[1 ;; ;; 2]])/2) - Times @@ ((1 + #[[2 ;; ;; 2]])/2) & /@ chainSigns;
(* the witness on all 2^10 states *)
ListPlot[{Transpose[{Range[2, Length[chainWValues]], Rest[chainWValues]}], {{1, First[chainWValues]}}}, PlotRange -> All, PlotRangePadding -> {Automatic, Scaled[0.15]}, Frame -> True,
 FrameLabel -> {"state j", Style["\[ScriptCapitalW]", Italic]}, GridLines -> {None, {{0, Directive[Gray, Dashed]}}},
 PlotStyle -> {Directive[ColorData[97][1], PointSize[0.006]], Directive[ColorData[97][2], PointSize[0.014]]}, ImageSize -> 560, AspectRatio -> 0.4,
 PlotLegends -> Placed[PointLegend[{ColorData[97][1], ColorData[97][2]}, {"cluster state after Z errors, j > 1", "cluster state, j = 1"},
    LabelStyle -> {11, FontFamily -> "Helvetica"}, LegendMarkerSize -> 10], {{0.98, 0.05}, {1, 0}}]]
```

Only the cluster state has $\mathcal{W}<0$; every other basis state has $\mathcal{W}\ge 1/2$. So $\langle \mathcal{W}\rangle\ge 1/2-F$, where $F=p_1$ is the fidelity with the cluster state, and $\langle \mathcal{W}\rangle<0$ requires $F>1/2$, which no biseparable state reaches (Tóth and Gühne). Pumping raises $F$, noise lowers it, and $\langle \mathcal{W}\rangle<0$ certifies genuine ten-qubit entanglement in the state the chain settles into.

The stabilizers of the cluster state and of the same state after CZ on every edge (top left), one pumping cycle with its two steps drawn as blocks (top right), and the four jobs sent to the QPU (bottom): three cycles, each the odd step then the even step, then a basis-change layer $B$ before every qubit is measured. In job 1, $B$ is $H$ on the odd sites, so they are measured in $X$ and the even sites in $Z$, and each $K_v$ with $v$ odd is a parity of three bits, $K_v=(-1)^{b_{v-1}+b_v+b_{v+1}}$; job 2 does the same with odd and even swapped. Jobs 3 and 4 skip the pumping and measure every qubit after nothing or after $X$, which calibrates each qubit's readout assignment errors.

```wl
(* CZ on every bond, the bonds {1,2}, {3,4}, ... first *)
chainCZ = ("CZ" -> # &) /@ Join[Partition[Range[chainN], 2, 1][[1 ;; ;; 2]], Partition[Range[chainN], 2, 1][[2 ;; ;; 2]]];
(* reset wire w to |0⟩ *)
chainReset[w_] := QuantumOperator[QuantumState["0"], {{w}, {}}];
(* the odd and the even sites *)
chainSites = <|"odd" -> Range[1, chainN, 2], "even" -> Range[2, chainN, 2]|>;
(* half a cycle: undo the entanglement, reset and H on the sites, entangle again *)
chainHalf[sites_] := Join[chainCZ, chainReset /@ sites, ("H" -> # &) /@ sites, chainCZ, {"Barrier"}];
(* the drawn step, with barriers between undoing the entanglement, the repair (reset, then H) and re-entangling *)
chainBlocks = QuantumCircuitOperator[Join[chainCZ, {"Barrier"}, chainReset /@ chainSites[#], ("H" -> # &) /@ chainSites[#], {"Barrier"}, chainCZ, {"Barrier"}], #] & /@ {"odd", "even"};
(* a labeled box B on each qubit, for drawing *)
chainB = QuantumOperator[IdentityMatrix[2], {#}, "Label" -> "B"] & /@ Range[chainN];
(* what each job reads *)
chainKey = Style[Column[{"job 1:  B = H on odd sites, reads K₁, K₃, …, K₉", "job 2:  B = H on even sites, reads K₂, K₄, …, K₁₀",
     "jobs 3, 4:  no pumping, B = 1 or X on every qubit, calibrates readout errors"}], 11, FontFamily -> "Helvetica"];
(* top row: the stabilizers before and after the CZ layer, and one pumping cycle; bottom row: the job circuit and what each job reads *)
Grid[{{Grid[Prepend[Transpose[{chainCluster["Stabilizers"], chainCluster["ApplyCircuit", chainCZ]["Stabilizers"]}], {"cluster state", Column[{"after CZ on", "every edge"}, Alignment -> Center]}],
     Spacings -> {1, 0.4}, BaseStyle -> {10, FontFamily -> "Courier"}],
    QuantumCircuitOperator[chainBlocks]["Diagram", "WireLabels" -> Range[chainN], ImageSize -> 320]},
   {QuantumCircuitOperator[Join[Catenate[ConstantArray[chainBlocks, 3]], chainB, ("M" -> # &) /@ Range[chainN]]]["Diagram", "WireLabels" -> Range[chainN], "Expand" -> 0, ImageSize -> 270],
    chainKey}}, Spacings -> {2, 1.5}, Alignment -> {Center, Center}]
```

The prediction runs these circuits in the processor's native gates ($H$ as $R_Z\sqrt{X}R_Z$), gate by gate, with noise channels set by the calibration: depolarizing noise after each gate at its reported error, amplitude and phase damping from $T_1$ and $T_2$ on idle qubits (the even sites idle during every reset of the odd sites, and the reverse), a reset that leaves $|1\rangle$ with probability equal to the readout error, and each qubit's readout assignment error on the counts. It was recorded before the jobs were submitted. The first step of a cycle on all ten sites, as the model simulates it, with the channels named and their calibrated strengths left out, and barriers separating the CZ layer, the reset, the $H$ gates and the second CZ layer:

```wl
(* our run of 21 November 2026: its layout, the calibration its prediction was recorded from, that prediction, the closed form below and the counts *)
chainSaved = Import["https://www.wolframcloud.com/obj/mohammadb/EU-Tour-2026/ibm-fez-cluster10-2026-11-21.wxf"];
(* the rates and durations of each qubit and bond of that line *)
chainCal = chainSaved["Rates"];
(* the same idle and two-qubit channels as the two-qubit pump, labelled for the drawing *)
chainLabelled[label_][ch_] := QuantumChannel[ch, "Label" -> label];
(* idle noise for time t > 0 on wire w *)
chainIdle[t_, w_] := MapThread[chainLabelled[#1][#2] &, {{"\[ScriptCapitalA]", "\[ScriptCapitalP]"}, pumpIdle[chainCal, t, w]}] /; t > 0;
chainIdle[_, _] := {};
(* each native gate with its noise, labeled for the drawing *)
chainGate[{"rz", t_, w_}] := {QuantumOperator["RZ"[t], {w}]};
chainGate[{"sx", w_}] := {QuantumOperator["V", {w}, "Label" -> Sqrt["X"]], QuantumChannel["Depolarizing"[2 chainCal["SX"][w]] -> {w}, "Label" -> "\[ScriptCapitalD]"]};
chainGate[{"cz", a_, b_}] := {QuantumOperator["CZ", {a, b}], chainLabelled["\[ScriptCapitalD]"][pumpDep2[4/3 chainCal["CZ"][{a, b}], {a, b}]]};
(* the reset to |0⟩, then a flip to |1⟩ with probability equal to the readout error *)
chainGate[{"reset", w_}] := {chainReset[w], QuantumChannel["BitFlip"[chainCal["Readout"][w]] -> {w}, "Label" -> "\[ScriptCapitalR]"]};
(* the wires an instruction acts on *)
chainWires[{"cz", a_, b_}] := {a, b};
chainWires[i_] := {Last[i]};
(* each instruction's duration *)
chainTime[{"rz", __}] := 0.;
chainTime[{"sx", w_}] := chainCal["SXLength"][w];
chainTime[{"cz", a_, b_}] := chainCal["CZLength"][{a, b}];
chainTime[{"reset", w_}] := chainCal["ResetLength"][w];
(* a barrier: every qubit waits, with relaxation and dephasing, until the slowest has finished *)
chainStep[{els_, clock_}, {"barrier"}] := With[{t = Max[clock]},
   {Join[els, Catenate[chainIdle[t - clock[#], #] & /@ Keys[clock]], {"Barrier"}], AssociationThread[Keys[clock], t]}];
(* any other instruction: idle its wires until they are free, then the gate; their clocks move on *)
chainStep[{els_, clock_}, i_] := With[{ws = chainWires[i]}, With[{start = Max[clock /@ ws]},
    {Join[els, Catenate[chainIdle[start - clock[#], #] & /@ ws], chainGate[i]], Join[clock, AssociationThread[ws, start + chainTime[i]]]}]];
(* one step on the whole chain: CZ on the bonds {1,2}, {3,4}, ... then {2,3}, {4,5}, ...; reset and H on the odd sites; the same CZ layers again *)
chainNative = With[{cz = Prepend[#, "cz"] & /@ (Join[#[[1 ;; ;; 2]], #[[2 ;; ;; 2]]] &[Partition[Range[chainN], 2, 1]]), odd = Range[1, chainN, 2]},
   Join[cz, {{"barrier"}}, {"reset", #} & /@ odd, {{"barrier"}}, Catenate[{{"rz", Pi/2, #}, {"sx", #}, {"rz", Pi/2, #}} & /@ odd], {{"barrier"}}, cz]];
(* one step of the noisy model on the chain, with the key *)
Column[{QuantumCircuitOperator[First[Fold[chainStep, {{}, AssociationThread[Range[chainN], 0.]}, chainNative]]]["Diagram", "WireLabels" -> Range[chainN], "RotateGateLabel" -> False, ImageSize -> 560],
  Style["\[ScriptCapitalD]  depolarizing     \[ScriptCapitalA]  amplitude damping     \[ScriptCapitalP]  phase damping     \[ScriptCapitalR]  reset error", 11, FontFamily -> "Helvetica"]}, Alignment -> Center, Spacings -> 1]
```

Under the Pauli twirling approximation each of these channels becomes a Pauli channel at its place in the circuit. Propagated through the remaining Clifford gates, each Pauli error flips at most two adjacent stabilizers of the same parity, so for a chain of $n=2m$ sites $P_c(m)=2^{-m}\,(1,1)\,W_1\,T^{\,m-2}\,S$, with $c$ odd or even: a transfer-matrix product of $2\times2$ matrices whose entries are polynomials in the error rates, with boundary vectors $W_1$ and $S$. Within the twirling approximation this is exact. The decay of $P_c$ with chain length is set by the largest eigenvalue of $T/2$, here to first order in the rates: $\epsilon$ a CZ error, $\eta$ an $H$ error, $\delta$ a reset that leaves $|1\rangle$, $\rho$ a readout flip, $\kappa$ and $\phi$ the relaxation and dephasing rates of an idle qubit, $\tau_R$ and $\tau_H$ the reset and $H$ durations:

```wl
(* the recorded closed form: each job's transfer matrices *)
chainT = chainSaved["ClosedForm"];
(* the probability that all m odd (or even) stabilizers read +1 *)
chainP[c_, m_] := 2^-m {1, 1} . chainT[c]["W1"] . MatrixPower[chainT[c]["T"], m - 2] . chainT[c]["S"];
(* the decay per cycle to first order in the error rates: 1 minus the largest eigenvalue of T/2 *)
chainDecay[c_] := Collect[-Coefficient[Normal[Series[With[{t2 = chainT[c]["T"]/2 /. r : (\[Epsilon] | \[Eta] | \[Delta] | \[Rho] | \[Kappa] | \[Phi]) :> s r},
       (Tr[t2] + Sqrt[Tr[t2]^2 - 4 Det[t2]])/2], {s, 0, 1}]], s], {tauCZ, tauR, tauH}, Simplify];
(* the decay for the odd and the even sites *)
Grid[{{"", TraditionalForm[1 - HoldForm[Subscript[\[Lambda], max][T/2]]]},
   {"odd sites", TraditionalForm[chainDecay["OddX"] /. {tauR -> Subscript[\[Tau], R], tauH -> Subscript[\[Tau], H]}]},
   {"even sites", TraditionalForm[chainDecay["EvenX"] /. {tauR -> Subscript[\[Tau], R], tauH -> Subscript[\[Tau], H]}]}},
  Alignment -> Left, Spacings -> {2, 1}, BaseStyle -> {14}]
```

For the odd sites, reset first in each cycle, the rate carries three times the CZ error it carries for the even sites, plus the relaxation and dephasing of their qubits while the even sites are reset.

The cell below prepares a run on your own account and sends nothing. It builds the four circuits, connects, reads the day's calibration, scores every layout of ten qubits on a connected path by the closed form, with each transfer matrix evaluated at the error rates of its own qubits, and draws the processor's error map, then the same chip with the best layout highlighted and its predicted witness. It needs an IBM Quantum account: copy your API key and your instance's CRN from the IBM Quantum Platform dashboard and paste them in place of the two "xxx"; until then the cell only builds the circuits:

```wl
#| eval: false
(* your IBM Quantum instance CRN and API key in place of the two "xxx" *)
chainCRN = "xxx"; chainKey = "xxx";
(* the four circuits, every qubit measured: three cycles then H on the odd or the even sites, and the two readout calibrations *)
chainCircuits = Function[ops, QuantumCircuitOperator[Join[ops, ("M" -> # &) /@ Range[chainN]]]] /@ Join[
    Map[Join[Catenate[ConstantArray[Join[chainHalf[chainSites["odd"]], chainHalf[chainSites["even"]]], 3]], ("H" -> # &) /@ #] &, <|"OddX" -> chainSites["odd"], "EvenX" -> chainSites["even"]|>],
    <|"All0" -> {"Barrier"}, "All1" -> Append[("X" -> # &) /@ Range[chainN], "Barrier"]|>];
(* with a CRN and key: connect, read the calibration, choose the best line of ten qubits *)
If[chainCRN =!= "xxx" && chainKey =!= "xxx",
  LocalSymbol["ibm_crn"] = chainCRN;
  (* connect *)
  chainService = ServiceConnect["IBMQuantumPlatform", "New", Authentication -> {"apikey" -> chainKey}];
  (* the device's calibration, and the raw one for gate lengths *)
  chainModel = chainService["DeviceModel", "Backend" -> "ibm_fez"];
  chainProps = chainService["RawBackendProperties", "BackendID" -> "ibm_fez"];
  (* the median length of a gate, in μs *)
  chainLength[gate_] := Median[Cases[chainProps["gates"], g_ /; g["gate"] === gate :> FirstCase[g["parameters"], p_ /; p["name"] === "gate_length" :> p["value"]]]]/1000.;
  (* the pairs whose CZ error is under 5% *)
  chainBonds = Select[Keys[chainModel["CZ"]], NumericQ[chainModel["CZ"][#]["Error"]] && chainModel["CZ"][#]["Error"] < 0.05 &];
  (* the device as a graph of those pairs *)
  chainDevice = Graph[UndirectedEdge @@@ chainBonds];
  (* every line of ten qubits on it *)
  chainLines = DeleteDuplicatesBy[Nest[Catenate[Function[p, Append[p, #] & /@ Complement[AdjacencyList[chainDevice, Last[p]], p]] /@ #] &, List /@ VertexList[chainDevice], chainN - 1], Sort[{#, Reverse[#]}] &];
  (* the mean CZ, reset and √X durations *)
  chainTimes = {tauCZ -> Mean[chainModel["CZ"][#]["Duration"] & /@ chainBonds]/1000., tauR -> chainLength["reset"], tauH -> chainLength["sx"]};
  (* a qubit's error rates, as the closed form takes them *)
  chainSiteRates[q_] := With[{d = chainModel["Qubits"][q]}, {3/2 chainModel["SXErrors"][q], d["ReadoutError"], (d["ProbMeas0Prep1"] + d["ProbMeas1Prep0"])/2, 1/(4 d["T1"]), (1/d["T2"] - 1/(2 d["T1"]))/2}];
  (* the rates around sites a to b of a line: means over those qubits and their bonds *)
  chainLocal[line_, a_, b_] := With[{sites = Range[Max[1, a - 1], Min[chainN, b + 1]]}, Join[chainTimes, Thread[{\[Epsilon], \[Eta], \[Delta], \[Rho], \[Kappa], \[Phi]} ->
       Prepend[Mean[chainSiteRates /@ line[[sites]]], 5/4 Mean[chainModel["CZ"][Sort[line[[#]]]]["Error"] & /@ Partition[sites, 2, 1]]]]]];
  (* the predicted probability for odd or even sites on a line *)
  chainLineP[line_, c_] := With[{m = chainN/2, s = If[c === "OddX", 2 # - 1, 2 #] &}, 2^-m {1, 1} . Dot @@ Join[{chainT[c]["W1"] /. chainLocal[line, s[1], s[2]]},
       Table[chainT[c]["T"] /. chainLocal[line, s[j], s[j + 1]], {j, 2, m - 1}], {chainT[c]["S"] /. chainLocal[line, s[m], s[m]]}]];
  (* the line with the lowest predicted witness *)
  chainLine = First[MinimalBy[chainLines, 3/2 - chainLineP[#, "OddX"] - chainLineP[#, "EvenX"] &]];
  (* the processor today: CZ error on each pair, T1 and readout error on each qubit *)
  chainErrorMap = chainService["ErrorMap", "Backend" -> "ibm_fez"];
  (* the same chip with the chosen line highlighted, on its physical layout *)
  chainPick = HighlightGraph[chainService["CouplingGraph", "Backend" -> "ibm_fez"], PathGraph[chainLine], ImageSize -> 560];
  (* the error map, and the chosen line with its predicted witness below it *)
  Column[{chainErrorMap,
    Labeled[chainPick, Row[{"ibm_fez qubits ", Row[chainLine, " "], ":  predicted \[ScriptCapitalW] = ",
       NumberForm[3/2 - chainLineP[chainLine, "OddX"] - chainLineP[chainLine, "EvenX"], {3, 3}]}], Top]}, Spacings -> 2, Alignment -> Center],
  "Choosing a line needs an IBM Quantum API key and instance CRN: paste them in place of the two \"xxx\" above."]
```

**The cell below sends the four jobs to IBM's ibm_fez processor and uses your account's QPU time.** Each job runs 4096 shots on the line chosen above, and the cell waits for them; `IBMJobSubmit` compiles and sends the circuits through qiskit, and QuantumFramework sets up a Python with qiskit the first time it runs:

```wl
#| eval: false
(* the four jobs, sent to the chosen line and waited for *)
chainJobs = If[ValueQ[chainLine], IBMJobSubmit[#, "ibm_fez", "Shots" -> 4096, "InitialLayout" -> chainLine, "OptimizationLevel" -> 1, "Wait" -> True] & /@ chainCircuits,
   "Run the cell above first: it connects and chooses the line."]
```

When the four jobs have finished, the cell below collects the layout, the line's mean rates for the closed form and the counts into `chainMine`; a job still queued when the wait ends, after about an hour, is collected by evaluating this cell again later. Our run of 21 November 2026, read above as `chainSaved`, was sent and collected the same way, with its prediction recorded before the jobs were submitted, from the same calibration and on the layout kept in its record; the record and the counts are saved at a public address. The results below show our run. To show yours instead, change `chainSaved` to `Join[chainSaved, chainMine]` in the first line of the next cell; your layout, mean rates and counts then replace ours, with the closed form at your line's mean rates and no per-stabilizer prediction:

```wl
#| eval: false
(* once all four have finished: the counts of the ten bits, wire 1 first, and the line's mean rates for the closed form; your run has no recorded per-stabilizer prediction *)
chainMine = If[AssociationQ[chainJobs], Enclose[With[{jobs = #["Refresh"] & /@ chainJobs}, ConfirmAssert[AllTrue[jobs, #["Status"] === "Completed" &]];
      <|"Date" -> DateString[{"Year", "-", "Month", "-", "Day"}], "Backend" -> "ibm_fez", "Line" -> chainLine, "ClosedFormRates" -> Append[DeleteCases[chainLocal[chainLine, 1, chainN], tauCZ -> _], tauCZ -> Mean[chainModel["CZ"][Sort[#]]["Duration"] & /@ Partition[chainLine, 2, 1]]/1000.],
        "PredictedK" -> Missing["NotRecorded"], "Counts" -> (KeySort[#["Counts"]] & /@ jobs)|>]],
  (* nothing sent yet *)
  Missing["NotRun", "No jobs sent: run the two cells above first."]]
```

Below are our results against the recorded prediction for each stabilizer, and the witness against the closed form at that calibration's mean rates, with and without readout error. Jobs 3 and 4 give each qubit's probability of reading 1 when it held 0 and of reading 0 when it held 1; inverting these on the 1024 outcomes removes the readout errors (readout-error mitigation). This matters here because each $K_v$ is a parity of three bits, so one wrong bit flips it. The error bars are the spread over 300 resamplings of the counts of all four jobs. The raw point needs no assumption and is the certificate; the point with readout errors removed assumes independent readout errors, estimates the state itself, and is the one to compare with the model without readout error:

```wl
(* our saved run; Join[chainSaved, chainMine] for your own *)
chainRun = chainSaved;
(* the counts of the four jobs: the ten bits, wire 1 first *)
chainCounts = chainRun["Counts"];
(* all 1024 outcomes *)
chainBits = Tuples[{0, 1}, chainN];
(* K_v of each outcome: the parity of the bits of v and its neighbors *)
chainKBits = AssociationMap[Function[v, (-1)^Total[chainBits[[All, Intersection[{v - 1, v, v + 1}, Range[chainN]]]], {2}]], Range[chainN]];
(* for each outcome, whether every odd (or every even) K_v reads +1 *)
chainAllPlus = Boole[AllTrue[#, # == 1 &]] & /@ Transpose[Values[KeyTake[chainKBits, #]]] & /@ chainSites;
(* from outcome probabilities: the witness and each <K_v> *)
chainRead[p_] := With[{po = p["OddX"] . chainAllPlus["odd"], pe = p["EvenX"] . chainAllPlus["even"]},
   <|"W" -> 3/2 - po - pe, "K" -> AssociationMap[p[If[OddQ[#], "OddX", "EvenX"]] . chainKBits[#] &, Range[chainN]]|>];
(* each qubit's probability of reading 1 *)
chainOnes[c_] := Total[KeyValueMap[#1 #2 &, c]]/Total[c];
(* raw and readout-corrected readings: each qubit's confusion, from jobs 3 and 4, inverted on the 1024 outcome probabilities;
   each 2x2 inverse acts on the first bit, which then moves to the end, so ten steps cover every bit and restore the order *)
chainMeasure[counts_] := With[{p = N[Lookup[#, Key /@ chainBits, 0]/Total[#]] & /@ KeyTake[counts, {"OddX", "EvenX"}],
    inv = MapThread[Inverse[{{1 - #1, #2}, {#1, 1 - #2}}] &, {N[chainOnes[counts["All0"]]], N[1 - chainOnes[counts["All1"]]]}]},
   <|"Raw" -> chainRead[p], "Corrected" -> chainRead[Fold[Flatten[Transpose[#2 . ArrayReshape[#1, {2, 2^(chainN - 1)}]]] &, #, inv] & /@ p]|>];
(* the run's readings *)
chainMeas = chainMeasure[chainCounts];
(* standard errors: the spread over 300 multinomial resamples of all four jobs together *)
chainResample[counts_] := Map[AssociationThread[Keys[#], RandomVariate[MultinomialDistribution[Total[#], N[Values[#]/Total[#]]]]] &, counts];
(* the standard errors, with fixed random draws *)
chainErr = BlockRandom[SeedRandom[2026]; With[{samples = Table[chainMeasure[chainResample[chainCounts]], 300]},
    AssociationMap[Function[k, <|"W" -> StandardDeviation[samples[[All, k, "W"]]], "K" -> AssociationMap[StandardDeviation[samples[[All, k, "K", #]]] &, Range[chainN]]|>], {"Raw", "Corrected"}]]];
(* the witness for a chain of n from the closed form *)
chainW[n_, rates_] := (3/2 - chainP["OddX", n/2] - chainP["EvenX", n/2]) /. rates;
(* the rates recorded with the run *)
chainRates = chainRun["ClosedFormRates"];
(* the same with no readout error *)
chainNoReadout = chainRates /. (\[Rho] -> _) -> (\[Rho] -> 0);
(* the chain lengths plotted *)
chainSize = Range[4, 24, 2];
(* label style *)
chainLabel = Sequence[11, FontFamily -> "Helvetica"];
(* the ten stabilizers, and the witness against chain length with the measured point *)
Column[{Grid[{{
   ListPlot[{If[MissingQ[chainRun["PredictedK"]], {}, Transpose[{Range[chainN], Values[chainRun["PredictedK"]]}]],
     Transpose[{Range[chainN], MapThread[Around, {Values[chainMeas["Raw"]["K"]], Values[chainErr["Raw"]["K"]]}]}]},
    PlotMarkers -> Automatic, Frame -> True, FrameLabel -> {"site v", Row[{"\[LeftAngleBracket]", Subscript["K", "v"], "\[RightAngleBracket]"}]},
    PlotRange -> {{1/2, chainN + 1/2}, All}, PlotLegends -> Placed[PointLegend[Automatic, {"noise model from calibration", "measured on ibm_fez"}, LabelStyle -> {chainLabel}, LegendLayout -> "Row"], Below],
    PlotLabel -> Column[{Style["the ten stabilizers", chainLabel], Style[chainRun["Backend"] <> " qubits " <> StringRiffle[ToString /@ chainRun["Line"], " "], 10, FontFamily -> "Helvetica"]}, Alignment -> Center], ImageSize -> 285, AspectRatio -> 0.6],
   ListPlot[{Transpose[{chainSize, chainW[#, chainRates] & /@ chainSize}], {{chainN, Around[chainMeas["Raw"]["W"], chainErr["Raw"]["W"]]}},
     Transpose[{chainSize, chainW[#, chainNoReadout] & /@ chainSize}], {{chainN, Around[chainMeas["Corrected"]["W"], chainErr["Corrected"]["W"]]}}},
    Joined -> {True, False, True, False}, PlotMarkers -> {None, Automatic, None, Automatic}, Frame -> True, FrameLabel -> {"chain length n", "witness \[ScriptCapitalW]"},
    Epilog -> {Directive[GrayLevel[0.5], Dashed, AbsoluteThickness[1.5]], Line[{{Min[chainSize] - 1, 0}, {Max[chainSize] + 1, 0}}]}, PlotRange -> {{Min[chainSize] - 1, Max[chainSize] + 1}, All},
    PlotLegends -> Placed[LineLegend[Automatic, {"noise model from calibration, with readout error", "measured on ibm_fez", "noise model from calibration, without readout error", "measured, readout errors removed"}, LabelStyle -> {chainLabel}, LegendLayout -> "Column"], Below],
    PlotLabel -> Style[Row[{chainRun["Backend"], ", ", chainRun["Date"], ", n = 10: \[ScriptCapitalW] = ", NumberForm[chainMeas["Raw"]["W"], {3, 3}], " \[PlusMinus] ", NumberForm[chainErr["Raw"]["W"], {1, 3}]}], chainLabel],
    ImageSize -> 285, AspectRatio -> 0.6]}}, Spacings -> 2, Alignment -> Top],
 LineLegend[{Directive[GrayLevel[0.5], Dashed, AbsoluteThickness[1.5]]}, {"\[ScriptCapitalW] = 0: above it, no certificate of ten-qubit entanglement"}, LabelStyle -> {chainLabel}]}, Alignment -> Center, Spacings -> 1.5]
```

The measured witness lies below zero by many standard errors without any mitigation, so the state the pumped chain settles into is genuinely ten-qubit entangled. The witness bounds the fidelity with the cluster state, $F\ge 1/2-\langle\mathcal{W}\rangle$. For the run of 21 November 2026, the bound from the raw counts and from the counts with readout errors removed, both above the biseparable limit of $1/2$:

```wl
(* lower bounds on the fidelity with the cluster state, F >= 1/2 - <W>, from the run read above *)
Grid[{{"raw counts", Row[{Style["F", Italic], " \[GreaterEqual] ", Around[1/2 - chainMeas["Raw"]["W"], chainErr["Raw"]["W"]]}]},
   {"readout errors removed", Row[{Style["F", Italic], " \[GreaterEqual] ", Around[1/2 - chainMeas["Corrected"]["W"], chainErr["Corrected"]["W"]]}]}},
  Alignment -> Left, Spacings -> {2, 0.6}, BaseStyle -> {12, FontFamily -> "Helvetica"}]
```

In our run, the model is optimistic: most stabilizers fall short of their prediction by more than the shot noise, and with readout errors mitigated the witness still lies above the prediction without readout error. The closed form gives the limit: $\mathcal{W}$ rises with chain length, and at this calibration the witness stops certifying entanglement where the curve with readout error crosses zero, while the curve without readout error stays below zero over the whole range shown, so measurement error, not the state, sets the limit.

## Model, compute, verify

A computation must be checked twice: is the answer right, and is it the answer to the question we meant? Each of the fourteen examples kept that line visible:

- **Model:** the physics written as states, operators, channels and circuits that a person can read.
- **Compute:** exact wherever it can be: closed forms, certified optima, proofs for every input, results at a thousand qubits without a state vector.
- **Verify:** each answer checked against a closed form, a proof, a second method or a measurement on real hardware.

The physics may be known; the exact answer for your system is not until it is computed. AI can guess a formula; symbolic computation derives it.

For any questions, contact your Wolfram representative, David Phillips (davidp@wolfram.com).
