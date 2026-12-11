<!-- Build: MarkdownToNotebook["Modeling-Slides.md", "Modeling-Slides.nb", "EvaluateSeparator" -> None]. The slides share one evaluation context; every package is installed and loaded once, on the Initialization slide. -->

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

# Modeling Quantum Physics in the Wolfram Language

#| style: Subtitle

One problem per slide: the physics, the model, the result

#| style: Subsubtitle

Mads Bahrami, Wolfram Research, Nov 2026

**A computation must be checked twice: is the answer right, and is it the answer to the question we meant?**

#| style: Subsubtitle

quantum@wolfram.com

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Initialization

Every example below needs one or more of these packages, and a few draw on the same empty Bloch sphere and the same plot helpers. This cell installs and loads them all once:

```wl
(* TensorNetworks, installed first: QuantumFramework loads it when it starts *)
PacletInstall["https://wolfr.am/DevTN", ForceVersionInstall -> True];
(* QuantumFramework, and its second-quantization layer *)
PacletInstall["https://www.wolfr.am/DevWQCF", ForceVersionInstall -> True];
Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`SecondQuantization`"];
(* the optimization layer: variational solvers, QAOA *)
Needs["Wolfram`QuantumFramework`QuantumOptimization`"];
(* QECCore, the error-correction layer: downloaded from the QuantumFramework repository and loaded *)
With[{d = CreateDirectory[]}, URLDownload[#["download_url"], FileNameJoin[{d, #["name"]}]] & /@ Import["https://api.github.com/repos/WolframResearch/QuantumFramework/contents/OngoingProjects/QEC/QECCore", "RawJSON"]; Get[FileNameJoin[{d, "QECCore.wl"}]]];
Needs["Wolfram`QuantumFramework`QEC`"];
(* TensorNetworks and its symmetric tensors *)
Needs["Wolfram`TensorNetworks`"];
Needs["Wolfram`TensorNetworks`Symmetry`"];
(* TransmonLab and QUALink, for the pulse-level runs on Arbel *)
PacletInstall["https://wolfr.am/TransmonLab", ForceVersionInstall -> True];
Needs["WolframQuantumComputation`TransmonLab`"];
PacletInstall["https://wolfr.am/QUALink", ForceVersionInstall -> True];
Needs["WolframQuantumComputation`QUALink`"];
(* the Dirac-matrix helpers *)
Get["https://www.wolframcloud.com/obj/mohammadb/EU-Tour-2026/DiracMatrix.wl"];
(* the finite-element tools *)
Needs["NDSolve`FEM`"];
(* the empty Bloch sphere, from the Wolfram Function Repository *)
blochSphere = ResourceFunction["BlochSpherePlot"][];
(* move a plot's legend below it, laid out in a row *)
legendBelow = Function[\[FormalL], Placed[\[FormalL] /. Placed[\[FormalX]_, ___] :> \[FormalX] /. Column[\[FormalY]_List, ___] :> Row[\[FormalY], Spacer[20]] /.
    (\[FormalH] : LineLegend | PointLegend | SwatchLegend)[\[FormalA]__] :> \[FormalH][Sequence @@ DeleteCases[{\[FormalA]}, LegendLayout -> _], LegendLayout -> {"Row", 1}], Below]];
(* a table of notes beside a plot's controls, the first column in bold *)
controlNotes = Function[\[FormalR], Grid[MapAt[Style[#, Bold] &, \[FormalR], {All, 1}], Alignment -> {Left, Top}, ItemSize -> {{Automatic, 40}},
    Spacings -> {1, 0.6}, BaseStyle -> {12, LineIndent -> 0}]];
```

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

## Open quantum systems

The examples in this section move from one qubit to cavities and fields. A qubit relaxes and dephases ($T_1$ and $T_2$), is watched until the Zeno effect freezes it, or is held near a target population by switching its drive on and off. An atom in a cavity exchanges a photon with the field, shows collapse and revival, and emits the three-peaked Mollow spectrum. Cavity modes thermalize, settle into coherent states under a drive, or turn their light sub-Poissonian through a Kerr nonlinearity. Cat and NOON states lose their quantum features to loss and to a warm bath. Almost every case is a Lindblad equation written as a QF Hamiltonian plus jump operators. QF evolves the density matrix, WL solves the equations symbolically where it can, and the figure shows what the environment does.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### One photon between an atom and a leaky cavity

An excited two-level atom, frequency $\omega_a$, sits in an empty cavity, frequency $\omega_c$. It hands its excitation to the field at coupling $g$, decays on its own at rate $\gamma$, and the mirror leaks photons at rate $\kappa$. Is the photon ever reabsorbed?

With $\hbar=1$ and $\hat\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$, the Jaynes-Cummings Hamiltonian, and its form in the frame rotating at $\omega_c$, are

$$
\hat H=\omega_c\,\hat a^\dagger \hat a+\frac{\omega_a}{2}\,\hat\sigma_z+g\left(\hat\sigma_-\hat a^\dagger+\hat\sigma_+\hat a\right)\;\longrightarrow\;\frac{\Delta}{2}\,\hat\sigma_z+g\left(\hat\sigma_-\hat a^\dagger+\hat\sigma_+\hat a\right),\qquad \Delta=\omega_a-\omega_c,
$$

and the losses enter through the Lindblad equation $\dot\rho=-i[\hat H,\rho]+\gamma\,\mathcal D[\hat\sigma_-]\rho+\kappa\,\mathcal D[\hat a]\rho$.

Starting from $|e,0\rangle$, the figure follows the excited-state population $P_e$; with a single excitation, two field levels suffice. Rates are in units of $g$:

```wl
a = AnnihilationOperator[2, {2}]; \[Sigma]m = QuantumOperator["-"];
h[\[CapitalDelta]_] := \[CapitalDelta]/2 QuantumOperator["Z"] + \[Sigma]m @ SuperDagger[a] + SuperDagger[\[Sigma]m] @ a;
{\[Kappa]s, \[CapitalDelta]s, \[Gamma]s} = {{0, 0.1, 1, 5}, {0, 2, 6}, {0, 0.1, 0.5}};
qf = AssociationMap[QuantumPartialTrace[QuantumEvolve[h[#[[2]]], {\[Sigma]m, a} -> {#[[3]], #[[1]]},
       QuantumTensorProduct[QuantumState["0"], FockState[0, 2]], {t, 0, 10}], {2}]["ProbabilitiesList"][[1]] &, Tuples[{\[Kappa]s, \[CapitalDelta]s, \[Gamma]s}]];
panel[\[Kappa]_, \[CapitalDelta]_] := Show[
    Plot[Evaluate[qf[{\[Kappa], \[CapitalDelta], #}] & /@ \[Gamma]s], {t, 0, 10}, PlotRange -> All, PlotLegends -> (Row[{"\[Gamma]/g = ", #}] & /@ \[Gamma]s)],
    If[\[Kappa] == Last[\[Kappa]s], Plot[Evaluate[Exp[-(# + 4 \[Kappa]/(\[Kappa]^2 + 4 \[CapitalDelta]^2)) t] & /@ \[Gamma]s], {t, 0, 10}, PlotStyle -> Dashed, PlotRange -> All], Graphics[]],
    PlotRange -> {0, 1}, Frame -> True, FrameLabel -> {"g t", "P(e)"}, ImageSize -> Small];
cavityPanels = AssociationMap[Function[\[Kappa]v, Show[First[panel[\[Kappa]v, #]], Graphics[Inset[Style[Row[{"\[CapitalDelta]/g = ", #}], 12], Scaled[{0.95, 0.95}], {Right, Top}]]] & /@ \[CapitalDelta]s], \[Kappa]s];
With[{controlNotes = controlNotes, cavityPanels = cavityPanels, \[Gamma]s = \[Gamma]s, \[Kappa]s = \[Kappa]s},
 Manipulate[Legended[PlotGrid[{cavityPanels[\[Kappa]]}, ImageSize -> 660],
    Placed[LineLegend[Append[ColorData[97] /@ Range[Length[\[Gamma]s]], If[\[Kappa] == Last[\[Kappa]s], Directive[Gray, Dashed], Nothing]],
      Append[Row[{"\[Gamma]/g = ", #}] & /@ \[Gamma]s, If[\[Kappa] == Last[\[Kappa]s], "rate-equation decay", Nothing]], LegendLayout -> {"Row", 1}], Below]],
  Row[{Control[{{\[Kappa], 1, "\[Kappa]/g"}, \[Kappa]s, SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"κ/g = ", \[Kappa]}], <|0 -> "No leak: the photon swaps back and forth; only γ damps it.",
        0.1 -> "Weak leak: the photon returns many times before escaping.",
        1 -> "Damped exchange: one or two weak returns, then decay.",
        5 -> "Bad cavity: plain decay near the Purcell rate (dashed)."|>[\[Kappa]]},
      {"Δ ≠ 0", "Faster but incomplete exchange, slower leak."}}]]}]]]
```

At small $\kappa$ the photon returns and $P_e$ oscillates; by $\kappa/g=5$ the atom simply decays, near the Purcell rate $\gamma+4g^2\kappa/(\kappa^2+4\Delta^2)$ (dashed), which becomes exact only for $\kappa\gg g$. Detuning makes the exchange faster but incomplete and slows the leak through the cavity.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Why a qubit's coherence time T2 is at most 2T1

A qubit with level splitting $\omega$ loses its energy, decaying from $|e\rangle$ to $|g\rangle$ at rate $\gamma_1=1/T_1$, and loses its phase through the jump operator $\sqrt{\gamma_\phi}\,\hat\sigma_z$. How long can a superposition of $|e\rangle$ and $|g\rangle$ keep its phase?

With $\hbar=1$, $|e\rangle=|0\rangle$, $|g\rangle=|1\rangle$ and $\hat\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$, the Lindblad equation is

$$
\dot\rho=-i\left[\frac{\omega}{2}\hat\sigma_z,\rho\right]+\gamma_1\,\mathcal D[\hat\sigma_-]\rho+\gamma_\phi\,\mathcal D[\hat\sigma_z]\rho,\qquad \mathcal D[\hat L]\rho=\hat L\rho \hat L^\dagger-\frac12\{\hat L^\dagger \hat L,\rho\}.
$$

Starting from $|+\rangle=(|e\rangle+|g\rangle)/\sqrt2$, the exact solution for general $\omega$, $\gamma_1$ and $\gamma_\phi$ is

$$
\langle\hat\sigma_x\rangle(t)=e^{-t/T_2}\cos\omega t,\qquad \frac{1}{T_2}=\frac{\gamma_1}{2}+2\gamma_\phi.
$$

The figure plots it with time in units of $T_1$ and $\omega T_1=6$. The dashed curves are $\pm e^{-t/T_2}$, and the gray curves are the same envelope at $T_2=2T_1$, the value with no dephasing:

```wl
sxA1 = FullSimplify[First[QuantumEvolve[ω/2 QuantumOperator["Z"], {QuantumOperator["-"], QuantumOperator["Z"]} -> {γ1, γφ},
      QuantumState["+"], t]["BlochVector"]], γ1 > 0 && γφ >= 0 && t >= 0 && ω ∈ Reals];
panelA1[γφv_] := Plot[Evaluate[{Exp[-t/2], -Exp[-t/2], sxA1 /. {γ1 -> 1, γφ -> γφv, ω -> 6}, Exp[-(1/2 + 2 γφv) t], -Exp[-(1/2 + 2 γφv) t]}], {t, 0, 6},
    PlotRange -> {-1.05, 1.05}, PlotPoints -> 200,
    PlotStyle -> {Gray, Gray, ColorData[97][1], Directive[ColorData[97][2], Dashed], Directive[ColorData[97][2], Dashed]},
    Frame -> True, FrameLabel -> {Row[{"t/", Subscript["T", 1]}], Row[{"\[LeftAngleBracket]", Subscript["σ", "x"], "\[RightAngleBracket]"}]},
    PlotLabel -> Row[{Subscript["T", 2], "/", Subscript["T", 1], " = ", ToString[1/(1/2 + 2 Rationalize[γφv]), InputForm]}], ImageSize -> Small];
Legended[PlotGrid[{panelA1 /@ {0, 0.1, 0.25}}, ImageSize -> 660],
  Placed[LineLegend[{ColorData[97][1], Directive[ColorData[97][2], Dashed], Gray},
    {Row[{"\[LeftAngleBracket]", Subscript["σ", "x"], "\[RightAngleBracket]"}],
     Row[{"\[PlusMinus]", Superscript["e", Row[{"\[Minus]t/", Subscript["T", 2]}]]}],
     Row[{"\[PlusMinus]", Superscript["e", Row[{"\[Minus]t/", Subscript["T", 2]}]], " at ", Subscript["T", 2], " = 2", Subscript["T", 1], " (no dephasing)"}]},
    LegendLayout -> {"Row", 1}], Below]]
```

Energy loss alone already removes the phase at rate $\gamma_1/2$, and dephasing can only add to that rate, so $T_2\le 2T_1$, with equality only when $\gamma_\phi=0$. In the figure the oscillation touches the dashed envelope at every peak; at $\gamma_\phi=0$ that envelope lies on the gray limit, and as $\gamma_\phi$ grows it pulls inside it.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Entanglement sudden death

Two qubits A and B start in $\cos\theta\,|gg\rangle+\sin\theta\,|ee\rangle$, and each decays on its own, A at rate $\gamma_A$ and B at rate $\gamma_B$. Each qubit's excitation decays exponentially; does the entanglement also fade only gradually?

With $\hbar=1$, $|e\rangle=|0\rangle$, $|g\rangle=|1\rangle$ and qubit frequencies $\omega_A$, $\omega_B$, the Lindblad equation is

$$
\dot\rho=-i\left[\frac{\omega_A}{2}\hat\sigma_z^A+\frac{\omega_B}{2}\hat\sigma_z^B,\rho\right]+\gamma_A\,\mathcal D[\hat\sigma_-^A]\rho+\gamma_B\,\mathcal D[\hat\sigma_-^B]\rho,
$$

and in the frame rotating with each qubit the Hamiltonian drops out while the two dissipators stay as they are.

The concurrence of the evolving state, computed for $0\le\theta\le\pi/2$ and general rates and $t$, is

$$
C(t)=2\,e^{-(\gamma_A+\gamma_B)t/2}\sin\theta\,\max\left(0,\ \cos\theta-\sin\theta\sqrt{(1-e^{-\gamma_At})(1-e^{-\gamma_Bt})}\right),
$$

and the curves plot it, with a dot where a curve reaches zero; time is in units of $1/\gamma_A$:

```wl
concA2 = QuantumEntanglementMonotone[QuantumEvolve[QuantumOperator[0 IdentityMatrix[4]], {QuantumOperator["-", {1}], QuantumOperator["-", {2}]} -> {γA, γB},
     QuantumState[{Sin[θ], 0, 0, Cos[θ]}], t], "Concurrence"];
{θsA2, γBsA2} = {{π/8, π/4, π/3, 5 π/12}, {0, 3/10, 1}};
deathA2[γBv_, θv_] := If[θv > π/4 && γBv > 0, First[NSolveValues[(1 - Exp[-t]) (1 - Exp[-γBv t]) == Cot[θv]^2 && t > 0, t, Reals]], None];
panelA2[γBv_] := Plot[Evaluate[concA2 /. {γA -> 1, γB -> γBv, θ -> #} & /@ θsA2], {t, 0, 4}, PlotRange -> {-0.05, 1.02}, WorkingPrecision -> 20, Exclusions -> None,
    GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin], Epilog -> {PointSize[0.035], MapIndexed[If[NumericQ[#1], {ColorData[97][First[#2]], Point[{#1, 0}]}, Nothing] &, deathA2[γBv, #] & /@ θsA2]},
    PlotStyle -> {Automatic, Dashed, Automatic, Automatic}, PlotLegends -> (Row[{"θ = ", #}] & /@ θsA2),
    Frame -> True, FrameLabel -> {Row[{Subscript["γ", "A"], " t"}], "concurrence"}, PlotLabel -> Row[{Subscript["γ", "B"], "/", Subscript["γ", "A"], " = ", γBv}], ImageSize -> Small];
panelsA2 = panelA2 /@ γBsA2;
Legended[PlotGrid[{First /@ panelsA2}, ImageSize -> 660], legendBelow[Column[{Last[First[panelsA2]], PointLegend[{Gray}, {"entanglement dies"}, LegendMarkers -> {"\[FilledCircle]", 9}]}]]]
```

It vanishes once $(1-e^{-\gamma_At})(1-e^{-\gamma_Bt})$ reaches $\cot^2\theta$. That needs both qubits to decay and $\pi/4<\theta<\pi/2$, where $|ee\rangle$ outweighs $|gg\rangle$: those states lose all their entanglement at a finite time and never regain it, and the more slowly B decays, the later that time comes. At $\theta\le\pi/4$ (the boundary case $\theta=\pi/4$ is dashed), or if B does not decay, the entanglement only fades.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Correlated decay: bright, dim and dark states

Two identical atoms, frequency $\omega$, sit close enough to radiate into the same field modes, so each decays at rate $\gamma$ and the field correlates their emission with strength $0\le r\le1$. Which states radiate faster or slower than a lone atom, and can one stop radiating altogether?

With $\hbar=1$, $|e\rangle=|0\rangle$ and $|g\rangle=|1\rangle$, the Lindblad equation in Kossakowski form, with rate matrix $\gamma\begin{pmatrix}1&r\\ r&1\end{pmatrix}$, is

$$
\dot\rho=-i\left[\frac{\omega}{2}\left(\hat\sigma_z^1+\hat\sigma_z^2\right),\rho\right]+\gamma\sum_{i,j=1}^{2}\begin{pmatrix}1&r\\ r&1\end{pmatrix}_{ij}\left(\hat\sigma_-^i\rho\,\hat\sigma_+^j-\frac12\left\{\hat\sigma_+^j\hat\sigma_-^i,\rho\right\}\right),
$$

and in the frame rotating at $\omega$ the Hamiltonian drops out; the field's coherent exchange between the atoms only shifts the energies of the symmetric state $|s\rangle=(|eg\rangle+|ge\rangle)/\sqrt2$ and the antisymmetric state $|a\rangle=(|eg\rangle-|ge\rangle)/\sqrt2$, without mixing them, so it leaves $\langle\hat N\rangle$ unchanged and is left out.

The rate matrix enters as it stands, and the solution for general $r$ gives the mean number of excited atoms, $\langle\hat N\rangle=\mathrm{Tr}\left[\rho\,(\hat n_1+\hat n_2)\right]=2\rho_{ee,ee}+\rho_{eg,eg}+\rho_{ge,ge}$ with $\hat n_i=|e\rangle\langle e|_i$, from four initial states. Each curve is $\langle\hat N\rangle$ divided by its starting value $N_0$, 2 for $|ee\rangle$ and 1 for the others, and the shading marks where a state decays faster (orange) or slower (blue) than a lone atom, whose $\langle\hat N\rangle=e^{-\gamma t}$; time is in units of $1/\gamma$:

```wl
statesA3 = <|"|ee\[RightAngleBracket]" -> QuantumState["00"], "|s\[RightAngleBracket]" -> QuantumState[{0, 1, 1, 0}/Sqrt[2]],
    "|a\[RightAngleBracket]" -> QuantumState[{0, 1, -1, 0}/Sqrt[2]], "|eg\[RightAngleBracket]" -> QuantumState["01"]|>;
excitationA3 = Simplify[ComplexExpand @ Tr[Normal[QuantumEvolve[QuantumOperator[0 IdentityMatrix[4]], {QuantumOperator["-", {1}], QuantumOperator["-", {2}]} -> {{1, r}, {r, 1}},
       #, t]["DensityMatrix"]] . DiagonalMatrix[{2, 1, 1, 0}]], 0 <= r <= 1 && t >= 0] & /@ statesA3;
perExcitationA3 = Values[excitationA3]/{2, 1, 1, 1};
{superColorA3, subColorA3} = {RGBColor[1, 0.55, 0.3], RGBColor[0.55, 0.75, 1]};
panelA3[rv_] := Show[
    Plot[Exp[-t], {t, 0, 5}, PlotStyle -> None, Filling -> {1 -> {Bottom, Directive[Opacity[0.22], superColorA3]}}],
    Plot[Exp[-t], {t, 0, 5}, PlotStyle -> None, Filling -> {1 -> {1.02, Directive[Opacity[0.22], subColorA3]}}],
    Plot[Evaluate[Limit[#, r -> rv] & /@ perExcitationA3], {t, 0, 5}, PlotStyle -> ColorData[97] /@ {3, 4, 5, 1}],
    PlotRange -> {{0, 5}, {0, 1.02}}, Frame -> True, Axes -> False, GridLines -> {Automatic, {0, 0.25, 0.5, 0.75, 1}}, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin],
    FrameLabel -> {"γ t", Row[{"\[LeftAngleBracket]N\[RightAngleBracket] / ", Subscript["N", 0]}]},
    PlotLabel -> Row[{"correlation r = ", Style[TraditionalForm[rv], FractionBoxOptions -> {Beveled -> True}]}], ImageSize -> 260];
Legended[PlotGrid[{panelA3 /@ {0, 1/2, 1}}, ImageSize -> 760],
  Placed[Column[{LineLegend[ColorData[97] /@ {3, 4, 5, 1}, {"|ee\[RightAngleBracket]", Row[{"|s\[RightAngleBracket] = (|eg\[RightAngleBracket] + |ge\[RightAngleBracket])/", TraditionalForm[HoldForm[Sqrt[2]]]}], Row[{"|a\[RightAngleBracket] = (|eg\[RightAngleBracket] \[Minus] |ge\[RightAngleBracket])/", TraditionalForm[HoldForm[Sqrt[2]]]}], "|eg\[RightAngleBracket]"}, LegendLayout -> {"Row", 1}],
     SwatchLegend[{Directive[Opacity[0.22], superColorA3], Directive[Opacity[0.22], subColorA3]}, {"faster than a lone atom: superradiant", "slower than a lone atom: subradiant"}, LegendLayout -> {"Row", 1}]}, Alignment -> Center, Spacings -> 0.6], Below]]
```

Without correlation, at $r=0$, the atoms decay independently and all four curves, $|ee\rangle$ per excitation included, lie on that of a lone atom, so they show as one curve. Correlation makes the symmetric state superradiant, decaying faster than a lone atom, and the antisymmetric one subradiant, decaying slower: $\langle\hat N\rangle_s=e^{-(1+r)\gamma t}$ and $\langle\hat N\rangle_a=e^{-(1-r)\gamma t}$. At $r=1$ the antisymmetric state is dark, so $|eg\rangle$, half antisymmetric, keeps half an excitation, while $|ee\rangle$ empties completely and, per excitation, faster than a lone atom.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### When a noisy circuit matches the master equation

A Ramsey experiment applies a Hadamard to $|g\rangle$, waits a time $t$, applies a second Hadamard and reads $P(e)$. During the wait the qubit, detuned by $\delta$ from the drive, decays at rate $\gamma_1$ and dephases at rate $\gamma_\phi$, and a residual drive of Rabi frequency $\Omega$ may act. Device simulators model such a wait not with a master equation but as a circuit: a gate followed by textbook noise channels. When do the two give the same fringe?

With $\hbar=1$, $|g\rangle=|0\rangle$ (the state the amplitude-damping channel relaxes to), $|e\rangle=|1\rangle$, $\hat\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$, qubit frequency $\omega$ and drive frequency $\omega_d=\omega-\delta$, the wait obeys, in the frame rotating at $\omega_d$,

$$
\dot\rho=-i\left[\frac{\delta}{2}\hat\sigma_z+\frac{\Omega}{2}\hat\sigma_x,\rho\right]+\gamma_1\,\mathcal D[\hat\sigma_-]\rho+\frac{\gamma_\phi}{2}\,\mathcal D[\hat\sigma_z]\rho .
$$

The circuit cuts the wait into $m$ equal slices. Each slice is the unitary $\mathcal U_{t/m}\rho=e^{-i\hat Ht/m}\rho\,e^{i\hat Ht/m}$, then amplitude damping $\mathcal A_\lambda$ with decay probability $\lambda=1-e^{-\gamma_1t/m}$, then phase damping $\mathcal P_\mu$ with $\mu=1-e^{-2\gamma_\phi t/m}$, which shrinks the coherence by $e^{-\gamma_\phi t/m}$, the same factor as the dephasing term. With $\mathcal L$ the right-hand side of the master equation, the circuit reproduces the wait in the limit

$$
e^{t\mathcal L}\rho=\lim_{m\to\infty}\left(\mathcal P_\mu\circ\mathcal A_\lambda\circ\mathcal U_{t/m}\right)^m\rho ,
$$

and with $m=1$ the whole wait is one gate and two channels, the usual circuit noise model.

Lines are the master equation, dots the circuit with $m=1$ and, when the drive is on, squares the circuit with $m=8$; the dephasing rate and the drive are set separately, and time is in units of $1/\gamma_1$:

```wl
hamA4[δ_, Ω_] := -δ/2 QuantumOperator["Z"] + Ω/2 QuantumOperator["X"]; jumpsA4 = {QuantumOperator[{{0, 1}, {0, 0}}], QuantumOperator["Z"]};
sliceA4[h_, {γ1v_, γφv_}, τ_, {lu_, lad_, lpd_}] := {QuantumOperator[Exp[-I τ h], "Label" -> lu],
    QuantumChannel["AmplitudeDamping"[1 - Exp[-γ1v τ]], "Label" -> lad], QuantumChannel["PhaseDamping"[1 - Exp[-2 γφv τ]], "Label" -> lpd]};
pEA4[ρ_] := ρ["ProbabilitiesList"][[2]];
viaMEA4[h_, γs_, T_] := pEA4[QuantumOperator["H"][QuantumEvolve[h, jumpsA4 -> {1, 1/2} γs, QuantumOperator["H"][QuantumState["0"]], T]]];
circuitA4[h_, γs_, m_, s_, labels_ : {"U", "AD", "PD"}, group_ : Catenate] := QuantumCircuitOperator[Join[{"H"}, group[ConstantArray[sliceA4[h, γs, s/m, labels], m]], {"H"}]];
labelsA4[τ_] := {Subscript["\[ScriptCapitalU]", τ], Subscript["\[ScriptCapitalA]", "λ"], Subscript["\[ScriptCapitalP]", "μ"]};
diagramsA4 = {circuitA4[hamA4[δ, Ω], {γ1, γφ}, 1, t, labelsA4["t"], Map[QuantumCircuitOperator[#, "slice"] &]]["Diagram", ImageSize -> 330],
    circuitA4[hamA4[δ, Ω], {γ1, γφ}, 8, t, labelsA4["t/8"], Map[QuantumCircuitOperator[#, "slice"] &]]["Diagram", ImageSize -> 760]};
transferA4[h_, γs_] := With[{ρ = Array[\[FormalR], {2, 2}]}, Function[\[FormalS], Evaluate[D[Flatten[Normal[
      QuantumCircuitOperator[sliceA4[h, γs, \[FormalT], {"U", "AD", "PD"}]][QuantumState[ρ]]["DensityMatrix"]]], {Flatten[ρ]}] /. \[FormalT] -> \[FormalS]]]];
pointsA4[T_, m_] := With[{hm = Normal[QuantumOperator["H"]["Matrix"]]},
   Table[{x, Re[(hm . Partition[MatrixPower[T[x/m], m] . Flatten[hm . {{1, 0}, {0, 0}} . hm], 2] . hm)[[2, 2]]]}, {x, 0, 4, If[m == 1, 0.2, 0.4]}]];
panelA4[{γφv_, Ωv_}, δv_] := With[{me = viaMEA4[hamA4[δv, Ωv], {1, γφv}, {t, 0, 4}], T = transferA4[N[hamA4[δv, Ωv]], {1, γφv}]},
   ListPlot[Prepend[pointsA4[T, #] & /@ If[Ωv == 0, {1}, {1, 8}], Table[{x, me /. t -> x}, {x, 0, 4, 0.04}]],
    Joined -> {True, False, False}, PlotMarkers -> {None, {"\[FilledCircle]", 7}, {"\[EmptySquare]", 11}},
    PlotLegends -> Take[{"master equation", "circuit, m = 1", "circuit, m = 8"}, If[Ωv == 0, 2, 3]], PlotRange -> {0, 1}, Frame -> True, GridLines -> {None, {0.25, 0.5, 0.75}}, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin], FrameLabel -> {Row[{Subscript["γ", 1], " t"}], "P(e)"},
    Epilog -> Inset[Row[{"δ/", Subscript["γ", 1], " = ", δv}], Scaled[{0.96, 0.96}], {Right, Top}], ImageSize -> Small]];
panelsA4 = AssociationMap[Function[c, panelA4[c, #] & /@ {0, 3, 8}], Tuples[{{0, 1, 2}, {0, 1, 2, 4}}]];
Column[{Column[diagramsA4, Alignment -> Center, Spacings -> 1],
  With[{legendBelow = legendBelow, controlNotes = controlNotes, panelsA4 = panelsA4},
 Manipulate[Legended[PlotGrid[{First /@ panelsA4[{gφ, gΩ}]}, ImageSize -> 660], legendBelow[Last[panelsA4[{gφ, gΩ}][[1]]]]],
   Grid[{{Grid[{{Style["dephasing", 12], Control[{{gφ, 1, Row[{Subscript["γ", "φ"], "/", Subscript["γ", 1]}]}, {0, 1, 2}, SetterBar}]},
      {Style["drive", 12], Control[{{gΩ, 2, Row[{"Ω/", Subscript["γ", 1]}]}, {0 -> "0", 1 -> "1", 2 -> "2", 4 -> "4"}, SetterBar}]}}, Alignment -> {{Right, Left}, Center}, Spacings -> {1, 0.8}],
    Dynamic[Pane[Style[Column[{Row[{Subscript["γ", 1], " = 1/", Subscript["T", 1], " is the energy‐relaxation rate, δ the detuning of the qubit from the drive."}], Row[{"Ramsey decay rate 1/T₂ = γ₁/2 + ", Subscript["γ", "φ"], ", with ", Subscript["γ", "φ"], " = 1/", Subscript["T", "φ"], " the pure‐dephasing rate."}], <|{0, 0} -> "No dephasing, no drive: the routes agree; the fringe decays at γ₁/2.",
        {1, 0} -> "Dephasing, no drive: the routes still agree; the fringe decays at 1/T₂.",
        {2, 0} -> "Strong dephasing, no drive: the routes still agree; the fringe decays at 1/T₂.",
        {0, 1} -> "Drive, no dephasing: the one‐step circuit misses; with 8 short steps it stays close.",
        {0, 2} -> "Stronger drive: the one‐step circuit misses further; 8 short steps still come close.",
        {0, 4} -> "Strong drive: the one‐step circuit is far off; 8 steps come close but not all the way.",
        {1, 1} -> "Drive and dephasing: a smaller gap for one step; 8 steps close most of it.",
        {1, 2} -> "The circuit matches only when the time between gates is very short.",
        {1, 4} -> "Strong drive and dephasing: even 8 steps leave a visible gap.",
        {2, 1} -> "Strong dephasing: the fringe swings less about 1/2; the one‐step gap shrinks, the 8‐step gap grows.",
        {2, 2} -> "Strong dephasing and drive: 8 steps help less than without dephasing.",
        {2, 4} -> "Strong drive and dephasing: the largest gap at m = 8; the steps must be shorter still."|>[{gφ, gΩ}]}, Spacings -> 0.5], 12, LineIndent -> 0], ImageSize -> 520]]}}, Spacings -> 2, Alignment -> {Left, Center}]]]}, Alignment -> Center, Spacings -> 2]
```

Without a drive the two routes agree for every value of every parameter, because the rotation, the decay and the dephasing generators commute: the wait is exactly one rotation followed by two named channels. The fringe oscillates about $P(e)=1/2$ at the detuning, and $\gamma_1$ enters its decay only through $1/T_2$. A drive during the wait stops the generators commuting: off resonance the circuit then approaches the master equation only as the time between gates gets shorter, while at $\delta=0$ they still give the same fringe. In these panels dephasing narrows the swing of the fringe about $1/2$ and shrinks the gap of the one-step circuit, but turning it on widens the gap left by eight steps, so with dephasing on the steps must be shorter.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Fastest relaxation at the Zeno exceptional point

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Mollow triplet and squeezed resonance fluorescence

A two-level atom, frequency $\omega_a$, decays at rate $\gamma$ and is driven by a laser at frequency $\omega_L$ with Rabi frequency $\Omega$. Does the scattered light carry only the Mollow triplet a spectrometer sees, or is one of its quadratures squeezed below shot noise?

With $\hbar=1$, $|e\rangle=|0\rangle$, $|g\rangle=|1\rangle$, $\hat\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$ and $\Delta=\omega_a-\omega_L$, the Hamiltonian in the frame rotating at $\omega_L$ (rotating-wave approximation) is $\hat H=\frac{\Delta}{2}\hat\sigma_z+\frac{\Omega}{2}\hat\sigma_x$, and

$$
\dot\rho=\mathcal L\rho=-i[\hat H,\rho]+\gamma\,\mathcal D[\hat\sigma_-]\rho .
$$

By the quantum regression theorem, two-time correlations evolve with the same $\mathcal L$ from the steady state $\rho_{ss}$, so at frequency $\nu$ from the laser the incoherent fluorescence spectrum and the homodyne spectrum of the quadrature $\hat x=\hat c+\hat c^\dagger$ of the emitted field $\hat c=-i\sqrt\gamma\,\hat\sigma_-$ (out of phase with the drive), normalized to shot noise, are

$$
S(\nu)=2\,\mathrm{Re}\,\mathrm{Tr}\!\left[\hat\sigma_+(i\nu-\mathcal L)^{-1}\delta\hat\sigma_-\rho_{ss}\right],\qquad
S_x(\nu)=1+2\,\mathrm{Re}\,\mathrm{Tr}\!\left[\hat x\,(i\nu-\mathcal L)^{-1}\left(\hat c\rho_{ss}+\rho_{ss}\hat c^\dagger-\langle\hat x\rangle\rho_{ss}\right)\right],
$$

with $\delta\hat\sigma_-=\hat\sigma_--\langle\hat\sigma_-\rangle$.

The null vector of $\mathcal L$, for general $\Omega$ and $\Delta$, gives $\rho_{ss}$, and inverting $i\nu-\mathcal L$ in closed form gives both spectra; each fluorescence spectrum is scaled to its own maximum, and rates are in units of $\gamma$:

```wl
liouA6 = Normal[QuantumOperator["Liouvillian"[Δ/2 QuantumOperator["Z"] + Ω/2 QuantumOperator["X"], {QuantumOperator["-"]}, {1}]]["Matrix"]];
smA6 = Normal[QuantumOperator["-"]["Matrix"]]; cA6 = -I smA6; xA6 = cA6 + ConjugateTranspose[cA6];
ssA6 = #/Tr[#] &[ArrayReshape[First[NullSpace[liouA6]], {2, 2}]];
spectrumA6[seed_, readout_] := 2 Re @ Tr[readout . ArrayReshape[LinearSolve[I ν IdentityMatrix[4] - liouA6, Flatten[seed]], {2, 2}]];
fluorA6 = spectrumA6[(smA6 - Tr[smA6 . ssA6] IdentityMatrix[2]) . ssA6, ConjugateTranspose[smA6]];
quadA6 = 1 + spectrumA6[cA6 . ssA6 + ssA6 . ConjugateTranspose[cA6] - Tr[xA6 . ssA6] ssA6, xA6];
{ΩsA6, ΔsA6} = {{0.3, 1, 5}, {0, 1, 3}};
curveA6[1, Ωv_, Δv_] := With[{f = fluorA6 /. {Ω -> Ωv, Δ -> Δv}}, f/Max[Table[f, {ν, -8., 8., 0.02}]]];
curveA6[2, Ωv_, Δv_] := quadA6 /. {Ω -> Ωv, Δ -> Δv};
panelA6[row_, Ωv_] := Plot[Evaluate[curveA6[row, Ωv, #] & /@ ΔsA6], {ν, -8, 8}, PlotRange -> All, PlotLegends -> (Row[{"Δ/γ = ", #}] & /@ ΔsA6),
    Frame -> True, Axes -> False, GridLines -> {None, If[row == 2, {1}, None]}, FrameLabel -> {"ν/γ", {"S(ν)/max", Row[{Subscript["S", "x"], "(ν)"}]}[[row]]},
    ImageSize -> 300];
panelsA6 = AssociationMap[Function[Ωv, panelA6[#, Ωv] & /@ {1, 2}], ΩsA6];
With[{legendBelow = legendBelow, controlNotes = controlNotes, panelsA6 = panelsA6, ΩsA6 = ΩsA6},
 Manipulate[Legended[Grid[{First /@ panelsA6[w]}], legendBelow[Last[First[panelsA6[w]]]]], Row[{Control[{{w, 0.3, "Ω/γ"}, ΩsA6, SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"Ω/γ = ", w}], <|0.3 -> "One line at the laser; on resonance, squeezed below shot noise at ν = 0.",
        1 -> "One broadened line; the squeezing at ν = 0 is gone.",
        5 -> "Mollow triplet, sidebands at ±Ω; no squeezing."|>[w]},
      {"Δ ≠ 0", "Light moves into sidebands near ±Δ, pushed further out at strong drive."}}]]}]]]
```

At weak resonant driving the incoherent light is a single line at the laser frequency; at $\Omega/\gamma=5$ it splits into the Mollow triplet, whose sidebands detuning pushes further out, and with detuning even weak driving moves the light into sidebands near $\pm\Delta$. At weak resonant driving the out-of-phase quadrature dips below shot noise around $\nu=0$: a single atom emits squeezed light. Stronger driving or detuning lifts it back above shot noise there.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A qutrit Wigner function under dephasing: does the negativity die at an exact time?

A qutrit state can be written as a discrete Wigner function, $W(q,p)=\frac13\mathrm{Tr}\left[\rho\,\hat A_{q,p}\right]$ with $\hat A_{q,p}=\hat D_{q,p}\hat P\hat D_{q,p}^\dagger$, $\hat D_{q,p}=X^qZ^p$ and $\hat P|j\rangle=|-j\rangle$: nine real numbers on a $3\times3$ phase-space grid that sum to one, whose negative entries make it a quasi-probability rather than a probability. A qutrit with degenerate levels, so no Hamiltonian, is dephased at rate $\gamma$. Does every negative entry reach zero at a finite time?

With $X|j\rangle=|j+1\rangle$ and $Z|j\rangle=e^{-2\pi ij/3}|j\rangle$ (indices mod 3), the dephasing has jump operators $Z$ and $Z^2$,

$$
\dot\rho=\frac{\gamma}{3}\left(\mathcal D[Z]\rho+\mathcal D[Z^2]\rho\right),
$$

which keeps the populations $\rho_{jj}$ and damps every coherence $\rho_{jk}$ as $e^{-\gamma t}$, so each entry of $W$ relaxes along one exponential toward $W_\infty$, the Wigner function of the populations alone:

$$
W_t(q,p)=W_\infty(q,p)+e^{-\gamma t}\left(W_0(q,p)-W_\infty(q,p)\right).
$$

The solution for general $\gamma$ and $t$ from three initial states gives $W(t)$ on the $3\times3$ grid, shown at $\gamma t=0$, $\gamma t^*/2$, $\gamma t^*$ and $\infty$, where $t^*$ is the time at which the last negative entry reaches zero (at $\gamma t=0,1,2,\infty$ when no such time exists); every grid shares one color scale, and time is in units of $1/\gamma$:

```wl
dephA7 = {QuantumOperator["Z"[3]], QuantumOperator["Z"[3]] @ QuantumOperator["Z"[3]]};
wignerA7[ψ_] := Simplify[ComplexExpand[Normal[QuantumEvolve[QuantumOperator[0 IdentityMatrix[3]], dephA7 -> {γ/3, γ/3},
       QuantumState[ψ], t]["PhaseSpace"]]] /. γ -> 1, t >= 0];
deathA7[w_] := Max[Replace[Solve[# == 0 && t > 0, t, Reals], {{} -> ∞, sol_ :> (t /. First[sol])}] & /@ Select[Flatten[w], (# /. t -> 0) < 0 &]];
statesA7 = KeyMap[TraditionalForm, <|HoldForm[Divide[Ket[{1}] - Ket[{2}], Sqrt[2]]] -> {0, 1, -1}/Sqrt[2],
    HoldForm[Divide[Ket[{0}] + I Ket[{1}] - Ket[{2}], Sqrt[3]]] -> {1, I, -1}/Sqrt[3],
    HoldForm[Divide[Sqrt[2] Ket[{0}] + Ket[{1}] - Ket[{2}], 2]] -> {Sqrt[2], 1, -1}/2|>];
colorA7 = ColorData["ThermometerColors"][Rescale[#, {-1/3, 1/3}]] &;
gridA7[w_, tv_] := With[{m = Limit[w, t -> tv]},
   MatrixPlot[Transpose[m], ColorFunction -> colorA7, ColorFunctionScaling -> False, DataReversed -> True, Mesh -> All,
    FrameTicks -> {{{{1, 0}, {2, 1}, {3, 2}}, None}, {{{1, 0}, {2, 1}, {3, 2}}, None}}, FrameLabel -> {"p", "q"},
    Epilog -> MapIndexed[Text[Style[If[#1 == 0, "0", NumberForm[N[#1], 2]], Black], #2 - 1/2] &, m, {2}],
    PlotLabel -> Row[{"γ t = ", TraditionalForm[tv]}], ImageSize -> Small]];
rowsA7 = Function[ψ, With[{w = wignerA7[ψ]}, {ts = deathA7[w]}, gridA7[w, #] & /@ If[ts === ∞, {0, 1, 2, ∞}, {0, ts/2, ts, ∞}]]] /@ statesA7;
With[{controlNotes = controlNotes, rowsA7 = rowsA7, colorA7 = colorA7},
 Manipulate[Legended[Grid[{Values[rowsA7][[s]]}], Placed[BarLegend[{colorA7, {-1/3, 1/3}}, LegendLabel -> "W"], Right]], Row[{Control[{{s, Length[rowsA7], "state"}, MapIndexed[First[#2] -> #1 &, Keys[rowsA7]], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Keys[rowsA7][[s]], <|1 -> "Its negative entry sits where W_∞ = 0: it only decays, never dies.",
        2 -> "Negative entries cross zero at different times, the last at γt = ln 2.",
        3 -> "Negative entries cross zero at different times, the last at γt = 3 ln 2/2."|>[s]}}]]}]]]
```

An entry that starts negative and whose limit $W_\infty$ is positive crosses zero at the exact time $\gamma t^*=\ln\left(1+|W_0|/W_\infty\right)$, and different phase-space points cross at different times. With no population in $|0\rangle$, the single negative entry of $(|1\rangle-|2\rangle)/\sqrt2$ sits where $W_\infty$ is zero, so it only decays and the negativity never dies.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A driven Kerr cavity: sub- or super-Poissonian steady light

A cavity mode of frequency $\omega_c$ with a Kerr nonlinearity $K$ is driven at amplitude $F$ and frequency $\omega_d$, and leaks photons at rate $\kappa$. Drive and loss balance in a steady state. For which detuning, Kerr strength and drive is the steady light sub-Poissonian?

With $\hbar=1$, the Hamiltonian, and its form in the frame rotating at $\omega_d$, are

$$
\hat H=\omega_c\,\hat a^\dagger \hat a+\frac K2\,\hat a^{\dagger2}\hat a^2+F\left(\hat a\,e^{i\omega_d t}+\hat a^\dagger e^{-i\omega_d t}\right)\;\longrightarrow\;-\Delta\,\hat a^\dagger \hat a+\frac K2\,\hat a^{\dagger2}\hat a^2+F\left(\hat a+\hat a^\dagger\right),\qquad \Delta=\omega_d-\omega_c,
$$

and the loss enters through $\dot\rho=-i[\hat H,\rho]+\kappa\,\mathcal D[\hat a]\rho=\mathcal L\rho$. Light is sub-Poissonian, which no classical field is, when the Mandel parameter $Q=(\langle\hat n^2\rangle-\langle\hat n\rangle^2-\langle\hat n\rangle)/\langle\hat n\rangle$ is negative. The steady state is known in closed form (Drummond and Walls): with $c=(\kappa-2i\Delta)/(iK)$ and $x=2F/K$, $\langle\hat a^{\dagger j}\hat a^j\rangle=|x|^{2j}\frac{\Gamma(c)\Gamma(c^*)}{\Gamma(c+j)\Gamma(c^*+j)}\,\frac{{}_0F_2(;c+j,c^*+j;2|x|^2)}{{}_0F_2(;c,c^*;2|x|^2)}$. The smallest nonzero decay rate of $\mathcal L$, the gap $\lambda$, sets how long the slowest transient lasts.

The vacuum evolves under the exponential of $\mathcal L$, and the gap (legends) comes from its spectrum; the closed-form steady $Q$ is dashed; rates are in units of $\kappa$, with 24 Fock levels:

```wl
{kerrLevels, kerrTimes} = {24, Range[0.1, 20, 0.1]};
kerrA = AnnihilationOperator[kerrLevels];
kerrH[Δ_, K_, F_] := -Δ SuperDagger[kerrA] @ kerrA + K/2 SuperDagger[kerrA] @ SuperDagger[kerrA] @ kerrA @ kerrA + F (kerrA + SuperDagger[kerrA]);
kerrQ[ρ_] := With[{p = Re[Diagonal[ρ]/Tr[ρ]], m = Range[0, kerrLevels - 1]}, (m^2 . p - (m . p)^2)/(m . p) - 1];
kerrMoment[Δ_, K_, F_, j_] := With[{c = N[(1 - 2 I Δ)/(I K)], x2 = N[(2 F/K)^2]},
    x2^j Gamma[c] Gamma[Conjugate[c]]/(Gamma[c + j] Gamma[Conjugate[c] + j]) HypergeometricPFQ[{}, {c + j, Conjugate[c] + j}, 2 x2]/HypergeometricPFQ[{}, {c, Conjugate[c]}, 2 x2]];
kerrQss[Δ_, K_, F_] := With[{n1 = kerrMoment[Δ, K, F, 1]}, Re[(kerrMoment[Δ, K, F, 2] - n1^2)/n1]];
kerrSolve[Δ_, K_, F_] := With[{L = N @ Normal @ QuantumOperator["Liouvillian"[kerrH[Δ, K, F], {kerrA}, {1}]]["Matrix"]}, {step = MatrixExp[First[kerrTimes] L]},
    {Transpose[{kerrTimes, kerrQ[Partition[#, kerrLevels]] & /@ Rest @ NestList[step . # &, UnitVector[kerrLevels^2, 1], Length[kerrTimes]]}],
     kerrQss[Δ, K, F], Min @ Select[-Re @ Eigenvalues[L], # > 10^-8 &]}];
kerrPanel[Δ_, K_] := With[{Fs = {0.5, 1.5, 3}}, {ss = kerrSolve[Δ, K, #] & /@ Fs},
    Show[
      ListLinePlot[ss[[All, 1]], PlotRange -> All,
        PlotLegends -> MapThread[Row[{"F/\[Kappa] = ", #1, ",   \[Lambda]/\[Kappa] = ", NumberForm[#2, 2]}] &, {Fs, ss[[All, 3]]}]],
      Plot[Evaluate[ss[[All, 2]]], {t, 0, Last[kerrTimes]}, PlotStyle -> Directive[Thin, Dashed]],
      PlotRange -> All, Frame -> True, FrameLabel -> {"\[Kappa] t", "Mandel Q"},
      PlotLabel -> Row[{"\[CapitalDelta]/\[Kappa] = ", Δ, ",   K/\[Kappa] = ", K}], ImageSize -> 250]];
kerrPanels = AssociationMap[kerrPanel @@ # &, Tuples[{{0, 2.5}, {0.5, 2.5, 10}}]];
With[{controlNotes = controlNotes, kerrPanels = kerrPanels},
 Manipulate[kerrPanels[{d, k}], Row[{Column[{Control[{{d, 0, "\[CapitalDelta]/\[Kappa]"}, {0, 2.5}, SetterBar}], Control[{{k, 0.5, "K/\[Kappa]"}, {0.5, 2.5, 10}, SetterBar}]}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"Δ/κ = ", d, ",  K/κ = ", k}], <|{0, 0.5} -> "Sub-Poissonian at every drive; settled within about ten lifetimes.",
        {0, 2.5} -> "Sub-Poissonian at every drive; settled within a few lifetimes.",
        {0, 10} -> "Sub-Poissonian at every drive, deepest at F/κ = 1.5.",
        {2.5, 0.5} -> "F/κ = 1.5 turns super-Poissonian; its gap nearly closes, unsettled at κt = 20.",
        {2.5, 2.5} -> "The weakest drive turns super-Poissonian; stronger drives stay sub-Poissonian.",
        {2.5, 10} -> "The weakest drive is near Poissonian; stronger drives stay sub-Poissonian."|>[{d, k}]}}]]}]]]
```

Every transient but one settles on the closed-form steady value within twenty photon lifetimes. On resonance every steady state is sub-Poissonian, and the cavity reaches it within a few photon lifetimes, with gaps near the empty-cavity value $\kappa/2$. Detuning makes the sign of $Q$ depend on the drive and the Kerr strength: some steady states become super-Poissonian, and in one of them the gap nearly closes, so $Q$ is still far from its steady value after twenty photon lifetimes.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Photon loss and the Heisenberg advantage of a NOON state

A NOON state $(|n,0\rangle+|0,n\rangle)/\sqrt2$ enters the two arms of an interferometer; arm 2 carries an unknown phase $\theta$, and arm $j$ transmits each photon with probability $\eta_j$. Any estimate of $\theta$ has error at least $1/\sqrt{F}$, where $F$ is the quantum Fisher information, and $n$ independent photons reach $F=n$, the shot-noise limit. Does the NOON advantage keep growing with $n$ once photons are lost?

The phase acts as $e^{-i\theta\hat n_2}$, each arm loses photons through the beam-splitter loss channel of transmission $\eta_j$, and for the lossy state $\rho=\sum_i\lambda_i|i\rangle\langle i|$

$$
F=2\sum_{\lambda_i+\lambda_j>0}\frac{(\lambda_i-\lambda_j)^2}{\lambda_i+\lambda_j}\,\left|\langle i|\hat n_2|j\rangle\right|^2 .
$$

For symbolic $n$ the interferometer gives the probability that all $n$ photons survive each arm, $\eta_1^n$ and $\eta_2^n$. The phase lives only in the coherence between $|n,0\rangle$ and $|0,n\rangle$, and only the branch in which no photon is lost keeps it; a single Kraus operator acts on that branch, so it stays pure and the coherence is $\frac12\sqrt{\eta_1^n\eta_2^n}$, which gives $F=2n^2\eta_1^n\eta_2^n/(\eta_1^n+\eta_2^n)$ for every $n$. Curves are this $F/n$, markers are $F/n$ from the eigenpairs of the full lossy state, and the gridline at 1 is shot noise:

```wl
noonState[n_] := (FockState[{n, 0}, n + 1] + FockState[{0, n}, n + 1])/Sqrt[2];
noonLoss[η1_, η2_] := QuantumInterferometer[{"Loss"[η1] -> 1, "Loss"[η2] -> 2}, 2];
noonSurvival = noonLoss[η1, η2]["Probability", # -> #, Assumptions -> n ∈ PositiveIntegers] & /@ {{n, 0}, {0, n}};
noonFisher = 2 n^2 (Times @@ noonSurvival)/Total[noonSurvival];
noonQFI[ρ_, G_] := With[{λ = Re[First[#]], v = Last[#]},
    2 Total[Outer[If[#1 + #2 > 10^-10, (#1 - #2)^2/(#1 + #2), 0] &, λ, λ] Abs[Conjugate[v] . G . Transpose[v]]^2, 2]] & @ Eigensystem[ρ];
noonGain[η1v_, η2v_, nv_] := noonQFI[Normal @ noonLoss[η1v, η2v][noonState[nv]]["DensityMatrix"], KroneckerProduct[IdentityMatrix[nv + 1], DiagonalMatrix[Range[0, nv]]]]/nv;
noonPanel[η1v_] := With[{η2s = {1, 0.95, 0.9, 0.8}}, Show[
    ListPlot[Table[{nv, noonGain[η1v, η2v, nv]}, {η2v, η2s}, {nv, 20}], PlotLegends -> (Row[{Subscript["\[Eta]", 2], " = ", #}] & /@ η2s), PlotMarkers -> {Automatic, Small}],
    Plot[Evaluate[noonFisher/n /. {η1 -> η1v, η2 -> #} & /@ η2s], {n, 1, 20}],
    PlotRange -> {0, 11}, Frame -> True, FrameLabel -> {"n", "F/n"}, GridLines -> {None, {1}},
    PlotLabel -> Row[{Subscript["\[Eta]", 1], " = ", η1v}], ImageSize -> Small]];
noonPanels = noonPanel /@ {0.95, 0.9, 0.8};
Labeled[Legended[PlotGrid[{First /@ noonPanels}, ImageSize -> 660], legendBelow[Last[First[noonPanels]]]],
  With[{sub = {η1 -> Subscript["\[Eta]", 1], η2 -> Subscript["\[Eta]", 2]}},
   Style[Row[{"all ", n, " photons survive:  ", TraditionalForm[noonSurvival /. sub], ",     F = ", TraditionalForm[noonFisher /. sub]}], 13, FontFamily -> "Helvetica"]], Top]
```

The markers sit on the curves, which for equal arms reduce to $F=n^2\eta^n$. Since $(\eta_1\eta_2)^n$ eventually beats $n^2$, the gain peaks even if only one arm loses photons, and the more loss, the smaller the $n$ at which it peaks; with both arms at $\eta=0.8$ it falls back below shot noise within the plotted range.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Collapse and revival of an atom in a coherent field

An excited two-level atom, frequency $\omega_a$, enters a cavity of frequency $\omega_c$ that holds a coherent field with mean photon number $\bar n$, and couples to it at strength $g$. Does the atom's Rabi oscillation survive the spread of photon numbers in the field?

With $\hbar=1$ and $\hat\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$, the Jaynes-Cummings Hamiltonian $\omega_c \hat a^\dagger \hat a+\frac{\omega_a}{2}\hat\sigma_z+g(\hat\sigma_-\hat a^\dagger+\hat\sigma_+\hat a)$ becomes $\hat H=\frac{\Delta}{2}\hat\sigma_z+g(\hat\sigma_-\hat a^\dagger+\hat\sigma_+\hat a)$, $\Delta=\omega_a-\omega_c$, in the frame rotating at $\omega_c$. $\hat H$ couples $|e,n\rangle$ only to $|g,n+1\rangle$, so the propagator is a $2\times2$ block for each $n$, with off-diagonal element $g\sqrt{n+1}$. Exponentiating the block for general $n$, $g$, $\Delta$ and $t$ gives the inversion $w_n(t)=P_e-P_g$ from $|e,n\rangle$ in closed form, weighted with the Poisson distribution of the coherent field; time is in units of $1/g$:

```wl
jcBlock = {{Δ/2, g Sqrt[n + 1]}, {g Sqrt[n + 1], -Δ/2}};
jcU = FullSimplify[MatrixExp[-I t jcBlock], g > 0 && n >= 0 && Δ ∈ Reals];
jcInversion = FullSimplify[ComplexExpand[Abs[jcU[[1, 1]]]^2 - Abs[jcU[[2, 1]]]^2], g > 0 && n >= 0 && t > 0 && Δ ∈ Reals];
jcRecord[nbar_, Δv_] := With[{ms = Range[0, Ceiling[nbar + 8 Sqrt[nbar] + 10]]}, N[PDF[PoissonDistribution[nbar], ms]] . (jcInversion /. {n -> ms, g -> 1, Δ -> Δv})];
jcPanel[nbar_, Δv_] := Plot[Evaluate[jcRecord[nbar, Δv]], {t, 0, 60}, PlotPoints -> 2500, MaxRecursion -> 0, PlotRange -> {-1, 1},
    Frame -> True, FrameLabel -> {"g t", Row[{Subscript["P", "e"], " - ", Subscript["P", "g"]}]},
    PlotLabel -> Row[{OverBar["n"], " = ", nbar, ",   \[CapitalDelta]/g = ", Δv}], ImageSize -> 330];
jcPanels = AssociationMap[jcPanel @@ # &, Tuples[{{5, 20}, {0, 2, 4, 6}}]];
With[{formula = Style[Row[{Subscript["w", "n"], "(t) = ", TraditionalForm[jcInversion]}], 13, FontFamily -> "Helvetica"]},
  With[{controlNotes = controlNotes, jcPanels = jcPanels},
 Manipulate[jcPanels[{nb, d}],
    Row[{Column[{Control[{{nb, 20, OverBar["n"]}, {5, 20}, SetterBar}], Control[{{d, 0, "\[CapitalDelta]/g"}, {0, 2, 4, 6}, SetterBar}]}], Spacer[40], Column[{formula, Dynamic[controlNotes[{
      {Row[{OverBar["n"], " = ", nb}], <|5 -> "Revivals smear into one another.",
        20 -> "Revivals stand apart cleanly."|>[nb]},
      {Row[{"Δ/g = ", d}], <|0 -> "Collapses about zero, then revives.",
        2 -> "Oscillates about a raised level; the revival comes later.",
        4 -> "A higher level and a later revival.",
        6 -> "The inversion stays near 1: the atom emits little."|>[d]}}]]}, Spacings -> 1]}]]]]
```

The oscillation does not survive at first: the photon numbers rotate the atom at different frequencies $\sqrt{\Delta^2+4g^2(n+1)}$, so the inversion collapses within a few $1/g$, and it revives when their phases realign. On resonance the revivals stand apart cleanly only in the larger field. Detuning lifts the level around which the inversion oscillates, because each $w_n$ is pulled toward 1, and delays the revival; the larger the detuning, the closer the inversion stays to 1 and the less the atom emits.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### How much cavity Wigner negativity the atomic record certifies

An excited atom meets a cavity field, and after a time $t$ only the atom's inversion $z=P_e-P_g$ is recorded. The cavity, coupled to the atom at strength $g$, detuned by $\Delta$ and leaking photons at rate $\kappa$, can develop a Wigner function $W$ with negative regions. Fields with the same photon-number distribution $p_n$ give the atom the same record; how much negative volume $\int\max(0,-W)\,dx\,dp$ do all of them share?

With $\hbar=1$, $|e\rangle=|0\rangle$, $|g\rangle=|1\rangle$ and $\hat\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$, the atom and cavity, frequencies $\omega_a$ and $\omega_c$, follow the Jaynes-Cummings Hamiltonian in the frame rotating at $\omega_c$, $\hat H=\frac{\Delta}{2}\hat\sigma_z+g(\hat\sigma_-\hat a^\dagger+\hat\sigma_+\hat a)$ with $\Delta=\omega_a-\omega_c$, and the loss enters through $\dot\rho=-i[\hat H,\rho]+\kappa\,\mathcal D[\hat a]\rho$. The coupling conserves the excitation number $\hat\sigma_+\hat\sigma_-+\hat a^\dagger \hat a$ and loss only lowers it, so an atom starting in $|e\rangle$ writes into $z(t)$ only the photon-number distribution $p_n$ of the field. Averaging the field over its phase keeps $p_n$ and averages $W$ over the angle, which can cancel negative regions but never create them; the averaged $W$ depends only on the radius, so its negative volume is a radial integral.

For the phase-randomized field, with $r^2=x^2+p^2$ and $L_n$ the Laguerre polynomial, the negative volume follows from $p_n(t)$ alone:

$$
\bar N(t)=2\pi\int_0^\infty r\,\max\left(0,\,-\sum_n p_n(t)\,W_n(r)\right)\,dr,\qquad W_n(r)=\frac{(-1)^n}{\pi}\,L_n(2r^2)\,e^{-r^2}.
$$

The atom starts in $|e\rangle$ with a coherent field of mean photon number 4, and with its phase-randomized version $\sum_np_n|n\rangle\langle n|$. The left panel plots the record $z(t)=\langle\hat\sigma_z\rangle$; the right panel plots the negative volume $N(t)=\int\max(0,-W)\,dx\,dp$ of the coherent field (solid) and $\bar N(t)$ (dashed); time is in units of $1/g$:

```wl
negA = AnnihilationOperator[20, {2}]; negField = CoherentState[20][2.];
negH[Δ_] := Δ/2 QuantumOperator["Z"] + QuantumOperator["-"] @ SuperDagger[negA] + SuperDagger[QuantumOperator["-"]] @ negA;
negVolume[ρ_] := Total[Ramp[-Flatten[WignerRepresentation[ρ, {-5., 5.}, {-5., 5.}, "GridSize" -> 81]["ValuesOnGrid"]]]]/64;
negRadii = Range[0.005, 6, 0.01];
negFock = Table[(-1)^m LaguerreL[m, 2 negRadii^2] Exp[-negRadii^2]/π, {m, 0, 19}];
negRadial[ρ_] := 2 π 0.01 negRadii . Ramp[-Re[Diagonal[Normal[ρ["DensityMatrix"]]]] . negFock];
negRun[{κ_, Δ_}, field_, volume_] := With[{evo = QuantumEvolve[negH[Δ], {negA} -> {κ}, QuantumTensorProduct[QuantumState["0"], field], {t, 0, 16}]},
    AssociationThread[{"record", "negativity"} -> Transpose @ Table[{{s, QuantumPartialTrace[evo[s], {2}]["BlochVector"][[3]]},
       {s, volume[QuantumPartialTrace[evo[s], {1}]]}}, {s, 0, 16, 0.1}]]];
negCases = {{0, 0}, {0.1, 0}, {0, 2}, {0.1, 2}};
negData = AssociationMap[Merge[{negRun[#, negField, negVolume], negRun[#, QuantumState[DiagonalMatrix[negField["ProbabilitiesList"]], 20], negRadial]}, Identity] &, negCases];
negAxes = <|"record" -> {Row[{"\[LeftAngleBracket]", Subscript["\[Sigma]", "z"], "\[RightAngleBracket]"}], {-1, 1}}, "negativity" -> {"negative volume", {0, 0.4}}|>;
negPanel[key_, {κ_, Δ_}] := ListLinePlot[negData[{κ, Δ}, key], PlotStyle -> {Automatic, Dashed}, PlotRange -> negAxes[key][[2]],
    PlotLegends -> {"coherent field", "phase-randomized field"}, Frame -> True, FrameLabel -> {"g t", negAxes[key][[1]]},
    ImageSize -> 260];
negPanels = AssociationMap[Function[c, negPanel[#, c] & /@ Keys[negAxes]], negCases];
With[{legendBelow = legendBelow, controlNotes = controlNotes, negPanels = negPanels},
 Manipulate[Legended[Grid[{First /@ negPanels[{k, d}]}], legendBelow[Last[First[negPanels[{k, d}]]]]],
  Row[{Column[{Control[{{k, 0, "\[Kappa]/g"}, {0, 0.1}, SetterBar}], Control[{{d, 0, "\[CapitalDelta]/g"}, {0, 2}, SetterBar}]}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"κ/g = ", k}], <|0 -> "No loss: negativity builds after the collapse and returns.",
        0.1 -> "Loss: the guaranteed part (dashed) vanishes first, then all of it."|>[k]},
      {Row[{"Δ/g = ", d}], <|0 -> "The record swings about zero.",
        2 -> "The record sits above zero, and less negativity builds."|>[d]}}]]}]]]
```

The cavity's Wigner function shows what the two curves measure; red is positive and blue negative, on resonance and without loss, at four times in units of $1/g$:

```wl
negTimes = {0, 2, 6, 12};
negColor = Function[w, Blend[{RGBColor[0.2, 0.3, 0.8], White, RGBColor[0.85, 0.2, 0.15]}, 0.5 + 0.5 Sign[w] Sqrt[Min[Abs[w]/0.32, 1]]]];
negEvo[field_] := QuantumEvolve[negH[0], {negA} -> {0}, QuantumTensorProduct[QuantumState["0"], field], {t, 0, 16}];
negTile[evo_, s_] := With[{w = Re[WignerRepresentation[QuantumPartialTrace[evo[s], {1}], {-4., 4.}, {-4., 4.}, "GridSize" -> 81]["ValuesOnGrid"]]},
   ListDensityPlot[w, DataRange -> {{-4, 4}, {-4, 4}}, PlotRange -> All, ColorFunctionScaling -> False,
    ColorFunction -> negColor, Frame -> True, FrameTicks -> None, FrameStyle -> GrayLevel[0.7], ImageSize -> 110]];
Legended[Grid[Prepend[Function[f, Prepend[negTile[negEvo[Last[f]], #] & /@ negTimes, First[f]]] /@
    {"coherent field" -> negField, "phase-randomized field" -> QuantumState[DiagonalMatrix[negField["ProbabilitiesList"]], 20]},
   Prepend[Row[{"g t = ", #}] & /@ negTimes, ""]], Spacings -> {0.5, 0.5}], Placed[BarLegend[{negColor, {-0.32, 0.32}}, LegendLabel -> "W(x, p)"], Right]]
```

The two records coincide in every panel, so the atom cannot tell the coherent field from its phase-randomized version; in phase space the coherent field carries strong negative stripes, while its phase-randomized twin keeps only a thin negative ring. Any field with the same $p_n$ has at least the dashed negative volume, and the phase-randomized field reaches it, so the dashed curve is what they all share; it wiggles because the atom keeps trading photons with the field and reshapes $p_n$ on the Rabi time scale. The rest, carried by coherences between photon numbers, is most of the negativity between collapse and revival, and with loss the guaranteed part is the first to vanish.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Event-triggered control of a decaying qubit

A qubit decays from $|e\rangle$ at rate $\gamma$ under a drive of Rabi frequency $\Omega$, detuned by $\Delta$. A controller that tracks the excited population $P_e$ from the model, without measuring the qubit, switches the drive off when $P_e$ rises above $p+0.02$ and back on when it falls below $p-0.02$. A constant drive lets $P_e$ settle at or below $1/2$; can the switching hold it at a target $p$ above that?

With $\hbar=1$, $|e\rangle=|0\rangle$, $|g\rangle=|1\rangle$ and $\hat\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$, the driven qubit in the frame rotating at the drive frequency is

$$
\hat H=\frac{\omega_q}{2}\hat\sigma_z+u(t)\cos(\omega_d t)\,\hat\sigma_x\;\longrightarrow\;\frac{\Delta}{2}\hat\sigma_z+\frac{u(t)}{2}\hat\sigma_x,\qquad \Delta=\omega_q-\omega_d,\quad u(t)\in\{0,\Omega\},
$$

and $\dot\rho=-i[\hat H,\rho]+\gamma\,\mathcal D[\hat\sigma_-]\rho$ is, for the Bloch vector $(x,y,z)$ with $P_e=(1+z)/2$,

$$
\dot x=-\Delta y-\frac{\gamma}{2}x,\qquad \dot y=\Delta x-\frac{\gamma}{2}y-u\,z,\qquad \dot z=u\,y-\gamma(1+z).
$$

These are integrated from $|g\rangle$ with $u$ switched between its two values whenever the switching condition is met, against the constant drive $u=\Omega$ (dashed); time is in units of $1/\gamma$:

```wl
controlRun[Ω_, Δ_, p_] := NDSolveValue[{controlX'[t] == -Δ controlY[t] - controlX[t]/2,
    controlY'[t] == Δ controlX[t] - controlY[t]/2 - controlU[t] controlZ[t], controlZ'[t] == controlU[t] controlY[t] - 1 - controlZ[t],
    controlX[0] == 0, controlY[0] == 0, controlZ[0] == -1, controlU[0] == Ω,
    WhenEvent[(1 + controlZ[t])/2 > p + 0.02, controlU[t] -> 0], WhenEvent[(1 + controlZ[t])/2 < p - 0.02, controlU[t] -> Ω]},
    controlZ, {t, 0, 3}, DiscreteVariables -> {controlU}];
controlConstant[Ω_, Δ_] := First @ QuantumEvolve[Δ/2 QuantumOperator["Z"] + Ω/2 QuantumOperator["X"], {QuantumOperator["-"]} -> {1},
    QuantumState["1"], {t, 0, 3}]["ProbabilitiesList"];
controlPanel[Ω_, Δr_] := With[{ps = {0.6, 0.75, 0.9}},
    Plot[Evaluate[Append[(1 + controlRun[Ω, Δr Ω, #][t])/2 & /@ ps, controlConstant[Ω, Δr Ω]]], {t, 0, 3},
      PlotStyle -> {Automatic, Automatic, Automatic, Directive[Thick, Dashed]}, PlotPoints -> 400, MaxRecursion -> 0, PlotRange -> {0, 1},
      PlotLegends -> Append[Row[{"p = ", #}] & /@ ps, "constant drive"], Frame -> True, FrameLabel -> {"\[Gamma] t", Subscript["P", "e"]},
      PlotLabel -> Row[{"\[CapitalDelta]/\[CapitalOmega] = ", Δr}], ImageSize -> 300]];
controlPanels = AssociationThread[{5, 15, 40}, Outer[controlPanel, {5, 15, 40}, {0, 0.5}]];
With[{legendBelow = legendBelow, controlNotes = controlNotes, controlPanels = controlPanels},
 Manipulate[Legended[PlotGrid[{First /@ controlPanels[Ω]}, ImageSize -> 600], legendBelow[Last[controlPanels[5][[1]]]]], Row[{Control[{{Ω, 15, "\[CapitalOmega]/\[Gamma]"}, Keys[controlPanels], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"Ω/γ = ", Ω}], <|5 -> "Only p = 0.6 is held; p = 0.75 is clipped once; p = 0.9 is never reached.",
        15 -> "p = 0.6 and 0.75 are held; p = 0.9 is clipped once.",
        40 -> "Every band is held, a higher one for a shorter time."|>[Ω]},
      {"Δ/Ω = 0.5", Row[{Subscript["P", "e"], " stays below Ω²/(Ω²+Δ²); only the first peaks are clipped."}]}}]]}]]]
```

Without detuning, a drive that overshoots the band is held inside it, above $1/2$, for a time that shortens as the target rises, after which $P_e$ oscillates about $1/2$ as under constant drive; a drive whose peak barely reaches the band is only clipped once, and one that never reaches it gives the constant-drive curve. With $\Delta/\Omega=0.5$ the tilted axis keeps $P_e$ below $\Omega^2/(\Omega^2+\Delta^2)$; the switching clips only the first peaks, then the oscillation decays below every band.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A cavity mode thermalizes

A cavity mode of frequency $\omega$ exchanges photons with a bath at temperature $T$: it loses photons at rate $\kappa(n_\mathrm{th}+1)$ and gains them at rate $\kappa\,n_\mathrm{th}$, with $n_\mathrm{th}=1/(e^{\hbar\omega/k_BT}-1)$. Does the bath fix only the mean photon number, or the whole state of the field?

With $\hbar=1$ the Hamiltonian is $\hat H=\omega\,\hat a^\dagger \hat a$, and the Lindblad equation is

$$
\dot\rho=-i[\omega\,\hat a^\dagger \hat a,\rho]+\kappa\,(n_\mathrm{th}+1)\,\mathcal D[\hat a]\rho+\kappa\,n_\mathrm{th}\,\mathcal D[\hat a^\dagger]\rho .
$$

In the frame rotating at $\omega$ the Hamiltonian drops out and the two dissipators stay as they are. A steady state must balance the flow from $n$ down to $n-1$ against the flow back up, $\kappa(n_\mathrm{th}+1)\,n\,p_n=\kappa\,n_\mathrm{th}\,n\,p_{n-1}$, which fixes $p_n=n_\mathrm{th}^n/(n_\mathrm{th}+1)^{n+1}$. From the vacuum the mean grows as $n_\mathrm{th}(1-e^{-\kappa t})$ and the distribution stays thermal at that mean.

The figure starts the field in the vacuum $|0\rangle$, the Fock state $|4\rangle$ and the coherent state $|\alpha=2\rangle$, with $n_\mathrm{th}=2$ on 32 Fock levels. The top panel plots the trace distance $D=\frac12\mathrm{Tr}\,|\rho(t)-\rho_\mathrm{th}|$ to the thermal state, the largest difference any measurement could find between the two; the rows below show the Wigner function of each start at $\kappa t=0$, $0.5$, $2$ and $8$, red where it is positive and blue where it is negative:

```wl
{thermLevels, thermN, thermTimes} = {32, 2, {0, 0.5, 2, 8}};
thermA = AnnihilationOperator[thermLevels];
thermStarts = <|"|0\[RightAngleBracket]" -> FockState[0, thermLevels], "|4\[RightAngleBracket]" -> FockState[4, thermLevels], "|\[Alpha] = 2\[RightAngleBracket]" -> CoherentState[thermLevels][2.]|>;
thermEvo = QuantumEvolve[0 SuperDagger[thermA] @ thermA, {thermA, SuperDagger[thermA]} -> {thermN + 1, thermN}, #, {t, 0, 8}] & /@ thermStarts;
thermRho = DiagonalMatrix[thermN^Range[0, thermLevels - 1]/(thermN + 1)^Range[thermLevels]];
thermDistance[ρ_] := Total[Abs[Eigenvalues[(ρ + ConjugateTranspose[ρ])/2 - thermRho]]]/2;
thermDecay = ListLogPlot[Function[e, Table[{s, thermDistance[Normal[e[s]["DensityMatrix"]]]}, {s, 0, 8, 0.1}]] /@ Values[thermEvo],
    Joined -> True, PlotRange -> {10^-4, 1.2}, Frame -> True, AspectRatio -> 0.8, ImageSize -> 400,
    FrameLabel -> {"\[Kappa] t", "trace distance to \!\(\*SubscriptBox[\(\[Rho]\), \(th\)]\)"},
    PlotLegends -> Placed[LineLegend[Row[{"start ", #}] & /@ Keys[thermStarts], LegendMarkerSize -> {14, 8}, LabelStyle -> 10, Spacings -> {0.3, 0.1},
      LegendFunction -> (Framed[#, Background -> White, FrameStyle -> GrayLevel[0.8], FrameMargins -> 2] &)], {{0.03, 0.03}, {0, 0}}]];
thermTile[e_, s_] := With[{w = Re[WignerFunction[e[s], {x, p}]]},
    DensityPlot[w, {x, -5.01, 5}, {p, -5.01, 5}, PlotPoints -> 40, PlotRange -> All, ColorFunctionScaling -> False,
      ColorFunction -> (Blend[{RGBColor[0.2, 0.3, 0.8], White, RGBColor[0.85, 0.2, 0.15]}, 0.5 + 0.5 Sign[#] Sqrt[Min[Abs[#]/0.32, 1]]] &),
      Frame -> True, FrameTicks -> None, FrameStyle -> GrayLevel[0.7], ImageSize -> 90]];
Grid[{{thermDecay,
   Grid[Prepend[MapThread[Prepend, {Table[thermTile[e, s], {e, Values[thermEvo]}, {s, thermTimes}], Keys[thermStarts]}],
      Prepend[Row[{"\[Kappa] t = ", #}] & /@ thermTimes, ""]], Spacings -> {0.5, 0.5}]}}, Alignment -> Center, Spacings -> 2]
```

Every start ends in the same thermal state: the trace distance falls exponentially toward zero, and every Wigner function becomes the same round Gaussian centered at the origin. The bath erases the whole initial state, not only its mean photon number. How fast depends on what must be erased: the vacuum and $|4\rangle$ differ from the thermal state only in their populations, which relax at rate $\kappa$, while the coherent state also carries a displacement $\langle\hat a\rangle$, which decays only as $e^{-\kappa t/2}$, so its line falls at half the slope.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A cat in a warm bath: Caldeira-Leggett decoherence

A particle of mass $M$ in a trap of frequency $\Omega$ couples to a bath at temperature $T$ that damps its momentum at rate $2\gamma$. It starts in a cat state, the superposition $|\alpha\rangle+|-\alpha\rangle$ of two coherent states on either side of the trap. How fast does the bath turn it into a mixture of the two lobes?

With $\hbar=1$, the high-temperature Caldeira-Leggett master equation is

$$
\dot\rho=-i\left[\frac{\hat p^2}{2M}+\frac12M\Omega^2\hat x^2,\rho\right]-i\gamma\left[\hat x,\{\hat p,\rho\}\right]-2\gamma Mk_BT\,\left[\hat x,[\hat x,\rho]\right]-\frac{\gamma}{8Mk_BT}\left[\hat p,[\hat p,\rho]\right],
$$

where the last term, smaller than the others by a factor of order $(\Omega/k_BT)^2$, makes the generator a Lindblad generator. With jump operators $\hat x$ and $\hat p$ it takes the Hamiltonian $\hat H+\frac\gamma2\{\hat x,\hat p\}$ and the rate matrix $\begin{pmatrix}4\gamma Mk_BT & -i\gamma\\ i\gamma & \gamma/4Mk_BT\end{pmatrix}$.

The equation is linear, so the difference between the cat and the mixture of its two lobes, $\Delta\rho=\rho_\mathrm{cat}-\rho_\mathrm{mix}\propto C-s\left(|\alpha\rangle\langle\alpha|+|-\alpha\rangle\langle-\alpha|\right)$, with the cross term $C=|\alpha\rangle\langle-\alpha|+|-\alpha\rangle\langle\alpha|$ and the overlap $s=\langle-\alpha|\alpha\rangle=e^{-2\alpha^2}$, evolves on its own. The coherence left at time $t$ is its trace norm relative to the start,

$$
D(t)=\frac{\|\mathcal E_t(\Delta\rho)\|_1}{\|\Delta\rho\|_1},
$$

which reaches zero once the cat has become the mixture; the cross term alone would not, because its trace $2s$ is conserved.

The $[\hat x,[\hat x,\rho]]$ term damps $\langle x|C|x'\rangle$ at rate $2\gamma Mk_BT(x-x')^2$; the lobes sit $2\sqrt2\,\alpha\cos\Omega t/\sqrt{M\Omega}$ apart for $\hat x=(\hat a+\hat a^\dagger)/\sqrt{2M\Omega}$, which, for lobes of no width, predicts $D(t)=e^{-8\gamma k_BT\alpha^2(\Omega t+\sin2\Omega t/2)/\Omega^2}$.

$\Delta\rho$ evolves under the exponential of $\mathcal L$ on 40 Fock levels of the trap; the prediction is dashed, and units are $M=\Omega=1$:

```wl
qbmLevels = 40; qbmA = AnnihilationOperator[qbmLevels]; qbmX = (qbmA + SuperDagger[qbmA])/Sqrt[2]; qbmP = I (SuperDagger[qbmA] - qbmA)/Sqrt[2];
qbmStep[γ_, kT_] := qbmStep[γ, kT] = MatrixExp[π/32 N @ Normal @ QuantumOperator["Liouvillian"[(qbmP @ qbmP + qbmX @ qbmX)/2 + γ/2 (qbmX @ qbmP + qbmP @ qbmX),
      {qbmX, qbmP}, {{4 γ kT, -I γ}, {I γ, γ/(4 kT)}}]]["Matrix"]];
qbmDiff[α_] := With[{u = Normal[CoherentState[qbmLevels][N[α]]["StateVector"]], v = Normal[CoherentState[qbmLevels][-N[α]]["StateVector"]]},
    Flatten[Outer[Times, u, Conjugate[v]] + Outer[Times, v, Conjugate[u]] - Conjugate[v] . u (Outer[Times, u, Conjugate[u]] + Outer[Times, v, Conjugate[v]])]];
qbmCoherence[γ_, kT_, α_] := With[{c = Total[SingularValueList[Partition[#, qbmLevels]]] & /@ NestList[qbmStep[γ, kT] . # &, qbmDiff[α], 64]},
    Transpose[{Range[0, 2 π, π/32], c/First[c]}]];
qbmγs = {0.00005, 0.0001, 0.0002};
qbmPanel[α_, kT_] := Show[
    ListLogPlot[qbmCoherence[#, kT, α] & /@ qbmγs, Joined -> True, PlotLegends -> (Row[{"\[Gamma]/\[CapitalOmega] = ", #}] & /@ qbmγs)],
    LogPlot[Evaluate[Exp[-8 # kT α^2 (t + Sin[2 t]/2)] & /@ qbmγs], {t, 0, 2 π}, PlotStyle -> Directive[Gray, Dashed]],
    PlotRange -> {Log[0.18], Log[1.05]}, Axes -> False, Frame -> True, FrameLabel -> {"\[CapitalOmega] t", "D"},
    FrameTicks -> {{{Log[#], #} & /@ {0.2, 0.3, 0.5, 0.7, 1}, None}, {Table[{k π/2, k π/2}, {k, 0, 4}], None}}, GridLines -> {Table[k π/2, {k, 4}], None}, AspectRatio -> 1/2,
    PlotLabel -> Row[{"\[Alpha] = ", α, ",   ", Subscript["k", "B"], "T/\[CapitalOmega] = ", kT}], ImageSize -> 340];
qbmPanels = Outer[qbmPanel, {3, 4}, {5, 10}];
Legended[PlotGrid[Map[First, qbmPanels, {2}], ImageSize -> 720], legendBelow[Column[{Last[qbmPanels[[1, 1]]], LineLegend[{Directive[Gray, Dashed]}, {"closed form"}]}]]]
```

The coherence falls in steps: it drops while the two lobes sit apart in position, near $\Omega t=0,\pi,2\pi$, and stalls near $\pi/2$ and $3\pi/2$, where the trap has turned their separation into momentum, which the $[\hat x,[\hat x,\rho]]$ term does not see. The rate grows as $\gamma k_BT\alpha^2$, so a larger cat, a hotter bath or stronger friction makes every step deeper. The friction here is weak enough that the bath adds little noise to each lobe within a period, so the lobes stay sharp and the solid curves follow the prediction, which treats each lobe as a point. A gap opens only for the large cat in the hotter bath at the strongest friction, where the bath begins to heat the lobes themselves and the coherence decays more slowly than the prediction.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A driven, leaky cavity settles into a coherent state

A cavity mode of frequency $\omega_c$ is driven by a classical field of frequency $\omega_d$ and strength $G$, and its mirror leaks photons at rate $\kappa$. Does the field end in the same pure coherent state whatever its start?

With $\hbar=1$, the Hamiltonian, and its form in the frame rotating at $\omega_d$, are

$$
\hat H=\omega_c\,\hat a^\dagger \hat a+G\left(\hat a\,e^{i\omega_dt}+\hat a^\dagger e^{-i\omega_dt}\right)\;\longrightarrow\;\Delta\,\hat a^\dagger \hat a+G\left(\hat a+\hat a^\dagger\right),\qquad \Delta=\omega_c-\omega_d,
$$

the loss enters as $\dot\rho=-i[\hat H,\rho]+\kappa\,\mathcal D[\hat a]\rho$ with $\mathcal D[\hat L]\rho=\hat L\rho \hat L^\dagger-\frac12\{\hat L^\dagger \hat L,\rho\}$, and the mean field obeys $\langle\dot{\hat a}\rangle=-(i\Delta+\kappa/2)\langle\hat a\rangle-iG$, whose fixed point is $\beta=-iG/(\kappa/2+i\Delta)$. Shifted by $\beta$, the master equation describes the same detuned, lossy mode with no drive, so from the vacuum $\langle\beta|\rho(t)|\beta\rangle=e^{-|\beta|^2e^{-\kappa t}}$, from a thermal state of mean $\bar n$ it is $e^{-|\beta|^2e^{-\kappa t}/(1+\bar ne^{-\kappa t})}/(1+\bar ne^{-\kappa t})$, and from the number state $|n\rangle$ it is $s^ne^{-|\beta|^2e^{-\kappa t}}L_n\left(-|\beta|^2e^{-2\kappa t}/s\right)$ with $s=1-e^{-\kappa t}$.

The vacuum, the number state $|3\rangle$ and a thermal state with $\bar n=2$ evolve under the exponential of $\mathcal L$ on 30 Fock levels; points are their overlap $\langle\beta|\rho(t)|\beta\rangle$, with the closed forms dashed; rates are in units of $\kappa$:

```wl
{balLevels, balTimes} = {30, Range[0, 8, 0.1]};
balA = AnnihilationOperator[balLevels]; balFock = Function[{s, y}, Evaluate[Expand[s^3 LaguerreL[3, -y/s]]]];
balStarts = Flatten[Normal[#["DensityMatrix"]]] & /@ {FockState[0, balLevels], FockState[3, balLevels], ThermalState[2., balLevels]};
balOverlap[G_, Δ_] := With[{v = Normal[CoherentState[balLevels][N[-I G/(1/2 + I Δ)]]["StateVector"]],
     step = MatrixExp[0.1 N @ Normal @ QuantumOperator["Liouvillian"[Δ SuperDagger[balA] @ balA + G (balA + SuperDagger[balA]), {balA}, {1}]]["Matrix"]]},
    Transpose[{balTimes, Re[Conjugate[v] . Partition[#, balLevels] . v] & /@ NestList[step . # &, #, Length[balTimes] - 1]}] & /@ balStarts];
balPanel[G_, Δ_] := With[{b2 = G^2/(1/4 + Δ^2)}, Show[
    ListPlot[balOverlap[G, Δ][[All, ;; ;; 4]], PlotMarkers -> Automatic, PlotLegends -> {"|0\[RightAngleBracket]", "|3\[RightAngleBracket]", Row[{"thermal, ", OverBar["n"], " = 2"}]}],
    Plot[{Exp[-b2 Exp[-t]], balFock[1 - Exp[-t], b2 Exp[-2 t]] Exp[-b2 Exp[-t]], Exp[-b2 Exp[-t]/(1 + 2 Exp[-t])]/(1 + 2 Exp[-t])}, {t, 0, 8}, PlotStyle -> Directive[Gray, Dashed], PlotRange -> All],
    PlotRange -> {0, 1.02}, Frame -> True, FrameLabel -> {"\[Kappa] t", "\[LeftAngleBracket]\[Beta]|\[Rho]|\[Beta]\[RightAngleBracket]"},
    PlotLabel -> Row[{"G/\[Kappa] = ", G, ",   \[CapitalDelta]/\[Kappa] = ", Δ}], ImageSize -> 300]];
balPanels = Outer[balPanel, {0.5, 1.5}, {0, 1, 3}];
Legended[PlotGrid[Map[First, balPanels, {2}], GridLines -> Automatic], legendBelow[Column[{Last[balPanels[[1, 1]]], LineLegend[{Directive[Gray, Dashed]}, {"closed form"}]}]]]
```

From every start, the mixed thermal state included, the overlap reaches 1 after several $1/\kappa$, later the larger $|\beta|$, and every start lies on its closed form: the loss empties the shifted mode into its vacuum, and that vacuum is $|\beta\rangle$. The drive and the detuning only set where $\beta$ lies, so the vacuum and thermal starts begin lowest where $|\beta|=G/\sqrt{\kappa^2/4+\Delta^2}$ is largest.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A charge qubit read by a point contact: when the Rabi peaks merge

One electron tunnels between two quantum dots, left $|L\rangle=|0\rangle$ and right $|R\rangle=|1\rangle$, with tunnelling $\Omega$ and level offset $\varepsilon$, while a nearby quantum point contact passes a current that depends on which dot is occupied. The current noise carries the fluctuations of $\hat\sigma_z=|L\rangle\langle L|-|R\rangle\langle R|$. As the contact reads more strongly, do the Rabi peaks of that noise spectrum merge where the Liouvillian's eigenvectors coalesce?

With $\hbar=1$, $\hat n_L=|L\rangle\langle L|$ and $\mathcal D[\hat c]\rho=\hat c\rho \hat c^\dagger-\frac12\{\hat c^\dagger \hat c,\rho\}$,

$$
\dot\rho=\mathcal L\rho=-i\left[\frac\varepsilon2\hat\sigma_z+\frac\Omega2\hat\sigma_x,\rho\right]+\kappa\,\mathcal D[\hat n_L]\rho ,\qquad k=\kappa/4 ,
$$

since $\mathcal D[\hat n_L]=\frac14\mathcal D[\hat\sigma_z]$, the watched-qubit Liouvillian of the Zeno crossover with $\varepsilon$ for $\Delta$. By quantum regression, the symmetrized spectrum is $S(\omega)=2\,\mathrm{Re}\,\mathrm{Tr}\left[\hat\sigma_z\,(i\omega-\mathcal L)^{-1}\frac12\{\hat\sigma_z-\langle\hat\sigma_z\rangle_\mathrm{ss},\rho_\mathrm{ss}\}\right]$ with steady state $\rho_\mathrm{ss}$. A side peak exists when $dS/d\omega=0$ has a root at $\omega>0$; an exceptional point is a $k$ where two nonzero eigenvalues of $\mathcal L$ coincide.

Inverting $\mathcal L$ for general $\varepsilon$, $\Omega$ and $k$ gives $S(\omega)$ in closed form, with the largest $k$ that keeps side peaks and the $k$ where the discriminant of $\mathcal L$'s characteristic polynomial vanishes; on resonance these are:

```wl
qpcL = Normal[QuantumOperator["Liouvillian"[ε/2 QuantumOperator["Z"] + Ω/2 QuantumOperator["X"], {QuantumOperator[{{1, 0}, {0, 0}}]}, {4 k}]]["Matrix"]];
qpcSS = With[{v = ArrayReshape[First[NullSpace[qpcL]], {2, 2}]}, v/Tr[v]];
qpcSpec = With[{dz = PauliMatrix[3] - Tr[PauliMatrix[3] . qpcSS] IdentityMatrix[2]},
    Simplify[2 ComplexExpand[Re[Tr[PauliMatrix[3] . ArrayReshape[LinearSolve[I ω IdentityMatrix[4] - qpcL, Flatten[(dz . qpcSS + qpcSS . dz)/2]], {2, 2}]]]]]];
qpcSideEdge[εv_] := MaxValue[{k, Reduce[Exists[u, u > 0 && Numerator[Together[D[qpcSpec /. {ω -> Sqrt[u], Ω -> 1, ε -> εv}, u]]] == 0] && k > 0, k]}, k];
qpcDisc = Discriminant[Cancel[CharacteristicPolynomial[qpcL, λ]/λ], λ];
qpcEP[εv_] := Cases[Solve[(qpcDisc /. {Ω -> 1, ε -> εv}) == 0 && k > 0, k, Reals], {k -> v_} :> v];
<|"S(ω)" -> Simplify[qpcSpec /. ε -> 0],
  "side peaks" -> Simplify[Reduce[SeriesCoefficient[qpcSpec /. ε -> 0, {ω, 0, 2}] > 0 && k > 0 && Ω > 0, k], Ω > 0],
  "exceptional point" -> k == Normal[k /. First[Solve[(qpcDisc /. ε -> 0) == 0 && k > 0 && Ω > 0, k]]]|>
```

Each panel plots $S(\omega)$ for three measurement strengths, then for the largest $k$ that keeps side peaks and, where one exists, for the $k$ of each exceptional point; the gray lines mark the bare Rabi frequencies $\pm\sqrt{\Omega^2+\varepsilon^2}$, and frequencies and $k$ are in units of $\Omega$:

```wl
qpcKs = {0.25, 0.5, 1.5};
qpcPanel[εv_] := With[{ks = Join[qpcKs, {N[qpcSideEdge[Rationalize[εv]]]}, N[qpcEP[Rationalize[εv]]]], w = Sqrt[1 + εv^2]},
   Plot[Evaluate[qpcSpec /. {Ω -> 1, ε -> εv, k -> #} & /@ ks], {ω, -3, 3}, PlotRange -> All,
    GridLines -> {{-w, w}, None}, GridLinesStyle -> Directive[Gray, Dashed], Frame -> True, FrameLabel -> {"ω/Ω", "Ω S(ω)"},
    PlotLegends -> Placed[LineLegend[Row[{"k/Ω = ", Round[#, 0.01] /. x_Real /; x == Round[x] :> Round[x]}] & /@ ks, LegendLayout -> {"Row", 2}], Below],
    PlotLabel -> Row[{"ε/Ω = ", εv}], ImageSize -> 300]];
PlotGrid[{qpcPanel /@ {0, 0.3, 1}}, ImageSize -> 900]
```

On resonance the two peaks slide inward and meet at zero frequency at $k=\Omega/\sqrt2$, while the eigenvectors of $\mathcal L$ coalesce only at the exceptional point $k=\Omega$, where the spectrum has long shown one central peak. An offset raises the center of the spectrum and removes the side peaks at a smaller $k$; at $\varepsilon/\Omega=1$ they vanish although no exceptional point exists at all, so the merging of the peaks is a property of the line shape, not of eigenvector coalescence.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

## Measurement, noise and estimation

The examples in this section follow a system while it is being measured. A qubit read out continuously jumps toward an eigenstate, purifies, and stays inside the Bloch ball; a trapped particle watched in position is squeezed below its zero-point width; a laser's phase diffuses. The same records drive a quantum Bayesian update, a Kalman filter that tracks five numbers instead of a wavefunction, feedback that protects a code, and the tracking of error syndromes. The section ends with what finite data can tell: a four-outcome measurement that fixes a qubit, tomography of states and processes, undoing a measurement while its record survives, randomized benchmarking, entanglement made by measurement alone, and whether a GHZ probe beats product probes when every qubit dephases. The models are stochastic master equations written as WL Itô and Stratonovich processes and sampled with RandomFunction, with QF supplying the operators, the measurements and the state estimates.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Watched qubits pin and jump

A qubit is driven with Rabi frequency $\Omega$, detuned by $\Delta$ from its transition, while a detector continuously measures $\hat\sigma_z$ at strength $k$ and catches a fraction $\eta$ of the signal; averaged over the detector record, this is the qubit of the exceptional-point example, now followed run by run. Does watching stop the oscillation?

With $\hbar=1$, the driven qubit in the frame rotating at the drive frequency is

$$
\hat H=\frac{\omega_q}{2}\hat\sigma_z+\Omega\cos(\omega_d t)\,\hat\sigma_x\;\longrightarrow\;\frac{\Delta}{2}\hat\sigma_z+\frac{\Omega}{2}\hat\sigma_x,\qquad \Delta=\omega_q-\omega_d,
$$

and the state conditioned on the detector record obeys the Itô stochastic master equation

$$
d\rho=-i[\hat H,\rho]\,dt+k\,\mathcal D[\hat\sigma_z]\rho\,dt+\sqrt{\eta k}\left(\hat\sigma_z\rho+\rho\hat\sigma_z-2\langle\hat\sigma_z\rangle\rho\right)dW .
$$

Its average over records, without the $dW$ term, is the Lindblad equation. For the Bloch vector $(x,y,z)=(\langle\hat\sigma_x\rangle,\langle\hat\sigma_y\rangle,\langle\hat\sigma_z\rangle)$ it reads

$$
\begin{aligned}
dx&=(-2kx-\Delta y)\,dt-2\sqrt{\eta k}\,xz\,dW,\\
dy&=(\Delta x-2ky-\Omega z)\,dt-2\sqrt{\eta k}\,yz\,dW,\\
dz&=\Omega y\,dt+2\sqrt{\eta k}\,(1-z^2)\,dW.
\end{aligned}
$$

Three runs start from $|0\rangle$ ($z=1$), sampled with a step that shrinks as $k$ grows, against the Lindblad average (red, dashed); each run plots $\langle\hat\sigma_z\rangle$ conditioned on its own record, and rates are in units of $\Omega$:

```wl
measuredQubitSME[k_, η_, Δ_] := ItoProcess[{{-2 k x[t] - Δ y[t], Δ x[t] - 2 k y[t] - z[t], y[t]},
    {{-2 Sqrt[η k] x[t] z[t]}, {-2 Sqrt[η k] y[t] z[t]}, {2 Sqrt[η k] (1 - z[t]^2)}}}, {{x, y, z}, {0, 0, 1}}, {t, 0}];
measuredQubitAverage[k_, Δ_] := QuantumEvolve[Δ/2 QuantumOperator["Z"] + QuantumOperator["X"]/2,
    {QuantumOperator["Z"]} -> {k}, QuantumState["0"], {t, 0, 30}]["BlochVector"][[3]];
measuredQubitPanel[k_, {η_, Δ_}] := Show[
    ListLinePlot[#[[;; ;; Round[0.01/Min[0.01, 0.005/k]]]] & /@ RandomFunction[measuredQubitSME[k, η, Δ], {0., 30., Min[0.01, 0.005/k]}, 3, Method -> "StochasticRungeKuttaScalarNoise"]["PathComponent", 3]["Paths"], PlotRange -> {-1, 1}],
    Plot[Evaluate[measuredQubitAverage[k, Δ]], {t, 0, 30}, PlotRange -> {-1, 1}, PlotStyle -> Directive[Red, Dashed]],
    PlotRange -> {-1, 1}, Frame -> True, FrameLabel -> {"\[CapitalOmega] t", Row[{"\[LeftAngleBracket]", Subscript["\[Sigma]", "z"], "\[RightAngleBracket]"}]},
    Epilog -> Inset[Row[{"\[Eta] = ", η}], Scaled[{0.96, 0.96}], {Right, Top}], GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin], ImageSize -> 300];
measuredQubitPanels = BlockRandom[SeedRandom[1]; AssociationMap[Function[kd, measuredQubitPanel[First[kd], {#, Last[kd]}] & /@ {0.3, 1}], Tuples[{{0.1, 0.5, 1, 5, 10}, {0, 0.5, 1, 2}}]]];
measuredQubitLesson = <|0.1 -> "Runs oscillate; at η = 1 the average decays only because they fall out of phase.",
   0.5 -> "Runs still oscillate, kicked irregularly by the record.",
   1 -> "Crossover (on resonance): oscillation stops and runs linger near the poles.",
   5 -> "Zeno: runs stick at a pole and jump; the average only decays.",
   10 -> "Stronger watching, rarer jumps."|>;
With[{measuredQubitPanels = measuredQubitPanels, measuredQubitLesson = measuredQubitLesson},
 Manipulate[Legended[PlotGrid[{measuredQubitPanels[{k, d}]}, ImageSize -> 700],
   Placed[LineLegend[Append[ColorData[97] /@ Range[3], Directive[Red, Dashed]], {"run 1", "run 2", "run 3", "Lindblad average"}, LegendLayout -> {"Row", 1}], Below]],
  Row[{Column[{Control[{{k, 0.1, "measurement strength k/\[CapitalOmega]"}, {0.1, 0.5, 1, 5, 10}, SetterBar}], Control[{{d, 0, "detuning \[CapitalDelta]/\[CapitalOmega]"}, {0, 0.5, 1, 2}, SetterBar}]}],
    Spacer[20], Dynamic[Grid[{
      {Style[Row[{"k/\[CapitalOmega] = ", k}], Bold, 12], measuredQubitLesson[k]},
      {Style["\[Eta] < 1", Bold, 12], "Runs stay mixed and miss the poles."},
      {Style["\[CapitalDelta] \[NotEqual] 0", Bold, 12], "Weak watching only: smaller swing, slow drift between poles."}},
     Alignment -> {Left, Top}, ItemSize -> {{6, 44}}, Spacings -> {1, 0.6}, BaseStyle -> {12, LineIndent -> 0}]]}]]]
```

At $k/\Omega=0.1$ the runs keep Rabi-oscillating. At $k/\Omega=10$ they stay pinned near $z=1$, with brief spikes that fall back and now and then a full jump to the other pole: that is the quantum Zeno effect, which the average shows only as a slow decay. A detector that catches less of the signal leaves each run mixed, so under weak measurement its oscillation no longer reaches the poles. Detuning shrinks the Rabi swing to a fast wiggle near the starting pole, and under weak watching the record then carries the runs slowly from pole to pole; once the measurement is much stronger than the detuning, the runs look as they do on resonance.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Measurement purifies a qubit: Itô's lemma in spherical coordinates

A qubit with Hamiltonian $\hat H=\frac{\Delta}{2}\hat\sigma_z+\frac{\Omega}{2}\hat\sigma_x$ is measured continuously along $\hat\sigma_z$ at strength $k$ by a detector of efficiency $\eta$. Along one run, does watching it purify its state, as measured by the length $r$ of its Bloch vector, and what does an imperfect detector take away?

With $\hbar=1$, the state conditioned on the record follows the Itô stochastic master equation of a $\hat\sigma_z$ measurement: $\hat H$ rotates it, the term $k\,\mathcal D[\hat\sigma_z]\rho$ dephases it, and the record kicks it through $\sqrt{\eta k}\left(\hat\sigma_z\rho+\rho\hat\sigma_z-2\langle\hat\sigma_z\rangle\rho\right)dW$.

As an Itô process for the Bloch vector, Itô's lemma for $r$ in spherical coordinates $(r,\theta,\varphi)$, with $z=r\cos\theta$, gives the stochastic equation for $r$:

```wl
blochOfPurify[m_] := Simplify[Tr[m . #] & /@ PauliMatrix[{1, 2, 3}]];
blochSME[Δ_, Ω_, k_, η_, v0_] := With[{ρv = (IdentityMatrix[2] + {x[t], y[t], z[t]} . PauliMatrix[{1, 2, 3}])/2, hv = Δ/2 PauliMatrix[3] + Ω/2 PauliMatrix[1], sz = PauliMatrix[3]},
   ItoProcess[{blochOfPurify[-I (hv . ρv - ρv . hv) + k (sz . ρv . sz - ρv)],
     List /@ blochOfPurify[Sqrt[η k] (sz . ρv + ρv . sz - 2 z[t] ρv)]}, {{x, y, z}, v0}, t]];
drSph = FullSimplify[blochSME[Δ, Ω, k, η, {x0, y0, z0}]["Derivative", Sqrt[x[t]^2 + y[t]^2 + z[t]^2]] /.
    Thread[{x[t], y[t], z[t]} -> r {Sin[θ] Cos[φ], Sin[θ] Sin[φ], Cos[θ]}], r > 0 && 0 < θ < π && k > 0 && 0 <= η <= 1 && {Δ, Ω} ∈ Reals];
Row[{"dr = ", TraditionalForm[drSph[[1, 1]]], " dt + ", TraditionalForm[drSph[[2, 1, 1]] /. -1 + r^2 -> -HoldForm[1 - r^2]], " dW"}]
```

For each detector efficiency $\eta$, three runs start from $(x,y,z)=(0.3,0,0.4)$ under a resonant drive of strength $\Omega/k=0$, $1$ and $5$; the dashed line marks $r=\sqrt\eta$, where the drift changes sign, and time is in units of $1/k$:

```wl
panelPurify[ηv_, {Ωv_, Δv_}, label_] := ListLinePlot[Map[{#[[1]], Norm[#[[2]]]} &,
     RandomFunction[blochSME[Δv, Ωv, 1, ηv, {0.3, 0, 0.4}], {0., 4., 0.001}, 3, Method -> "StochasticRungeKuttaScalarNoise"]["Paths"], {2}],
    PlotRange -> {0, 1.05}, GridLines -> {Table[{x, Directive[GrayLevel[0.85], Dashed]}, {x, 1, 4}], Append[Table[{y, Directive[GrayLevel[0.85], Dashed]}, {y, 0.2, 1, 0.2}], {Sqrt[ηv], Directive[Gray, Dashed, AbsoluteThickness[1.5]]}]},
    Frame -> True, FrameLabel -> {"k t", "r"}, PlotLabel -> label, ImageSize -> 300];
purifyDrives = {{{0, 0}, "\[CapitalOmega]/k = 0"}, {{1, 0}, "\[CapitalOmega]/k = 1"}, {{5, 0}, "\[CapitalOmega]/k = 5"}};
purifyPanels = BlockRandom[SeedRandom[2]; AssociationMap[Function[ηv, panelPurify[ηv, ##] & @@@ purifyDrives], {0.5, 0.8, 1}]];
With[{controlNotes = controlNotes, purifyPanels = purifyPanels},
 Manipulate[Legended[PlotGrid[{purifyPanels[purifyEta]}, ImageSize -> 800],
   Placed[LineLegend[Append[ColorData[97] /@ Range[3], Directive[Gray, Dashed]], {"run 1", "run 2", "run 3", TraditionalForm[HoldForm[r == Sqrt[η]]]}, LegendLayout -> "Row"], Below]],
  Row[{Control[{{purifyEta, 1, "\[Eta]"}, Keys[purifyPanels], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"η = ", purifyEta}], <|0.5 -> "Drift turns inward above r = √η ≈ 0.71; runs purify only at a pole.",
        0.8 -> "Drift turns inward above r = √η ≈ 0.89; a strong drive keeps runs mixed.",
        1 -> "Every run climbs to r = 1 and stays pure."|>[purifyEta]}}]]}]]]
```

Neither term contains $\Delta$ or $\Omega$: the Hamiltonian only rotates the Bloch vector. The drift is positive inside $r=\sqrt\eta$ and the noise vanishes at $r=1$, so at $\eta=1$ every run climbs to the surface and stays there: a mixed state purifies and a pure state stays pure. At $\eta<1$ the drift at $r=1$ is negative except at the poles, so without a drive the runs purify by reaching a pole, a drive comparable to $k$ lets them reach the poles only part of the time, and a strong drive keeps them off the poles and below $r=1$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A monitored qubit stays in the Bloch ball: Itô's lemma on the sphere

A qubit is Rabi-driven at frequency $\Omega$, relaxes toward $z=1$ at rate $\gamma_1$ and dephases at rate $\gamma_\phi$. It is read out along $\hat\sigma_z$ by a detector that dephases it at rate $\Gamma_d$; the detector's noise enters $z$ at the informational rate $\Gamma_{CI}$ and rotates the phase at the back-action rate $\Gamma_{BA}$, and its efficiency is $\eta=(\Gamma_{CI}+\Gamma_{BA})/(2\Gamma_d)$. Does every run stay a density matrix, $r=|\vec r|\le1$, for every choice of rates?

With $\hbar=1$ and one Wiener noise $W$, the Bloch vector obeys the Itô equations

$$
\begin{aligned}
dx&=-\left(\frac{\gamma_1}{2}+\gamma_\phi+\Gamma_d\right)x\,dt-\left(\sqrt{\Gamma_{CI}}\,xz+\sqrt{\Gamma_{BA}}\,y\right)dW,\\
dy&=\left[-\left(\frac{\gamma_1}{2}+\gamma_\phi+\Gamma_d\right)y-\Omega z\right]dt-\left(\sqrt{\Gamma_{CI}}\,yz-\sqrt{\Gamma_{BA}}\,x\right)dW,\\
dz&=\left[\gamma_1(1-z)+\Omega y\right]dt+\sqrt{\Gamma_{CI}}\,(1-z^2)\,dW .
\end{aligned}
$$

Itô's lemma for $r^2$ on the sphere $r=1$, where $(x,y)=\sqrt{1-z^2}(\cos\varphi,\sin\varphi)$, gives the noise of $r^2$ there and the efficiencies for which its drift points outward somewhere:

```wl
monitoredQubit = ItoProcess[{
    {-(γ1/2 + γφ + Γd) x[t], -(γ1/2 + γφ + Γd) y[t] - Ω z[t], γ1 (1 - z[t]) + Ω y[t]},
    {{-Sqrt[ΓCI] x[t] z[t] - Sqrt[ΓBA] y[t]}, {-Sqrt[ΓCI] y[t] z[t] + Sqrt[ΓBA] x[t]}, {Sqrt[ΓCI] (1 - z[t]^2)}}}, {{x, y, z}, {x0, y0, z0}}, t];
{r2Drift, r2Noise} = Factor[Simplify[Flatten[monitoredQubit["Derivative", x[t]^2 + y[t]^2 + z[t]^2]] /.
     {x[t] -> Sqrt[1 - z^2] Cos[φ], y[t] -> Sqrt[1 - z^2] Sin[φ], z[t] -> z, ΓBA -> 2 η Γd - ΓCI}]];
ballOutwardCondition = Simplify[Reduce[Exists[z, -1 < z < 1, r2Drift > 0] && Γd > 0 && γφ >= 0 && γ1 >= 0, η, Reals], Γd > 0 && γφ >= 0 && γ1 >= 0];
TraditionalForm[<|"noise of r² on the sphere" -> r2Noise, "drift outward somewhere" -> ballOutwardCondition|> /.
   {Γd -> Subscript[Γ, "d"], γφ -> Subscript[γ, "φ"], γ1 -> Subscript[γ, 1]}]
```

Three runs start from the mixed state $(x,y,z)=(0.3,0,0.3)$, with $\Omega=2\Gamma_d$, $\gamma_1=0.2\,\Gamma_d$, no extra dephasing, $\gamma_\phi=0$, and the detector noise split equally, $\Gamma_{CI}=\Gamma_{BA}=\eta\Gamma_d$. Each panel plots the Bloch vector length $r$ for one efficiency, with the region $r>1$, where $\rho$ is not a density matrix, shaded; time is in units of $1/\Gamma_d$:

```wl
ballEtas = {0.5, 1, 3};
ballRun[ηv_] := ListLinePlot[Map[{#[[1]], Norm[#[[2]]]} &,
     RandomFunction[monitoredQubit /. {γ1 -> 0.2, γφ -> 0, Γd -> 1, Ω -> 2, ΓCI -> ηv, ΓBA -> ηv, x0 -> 0.3, y0 -> 0, z0 -> 0.3}, {0., 5., 0.001}, 3,
       Method -> "StochasticRungeKuttaScalarNoise"]["Paths"][[All, ;; ;; 5]], {2}],
    PlotRange -> {0, 1.6}, Prolog -> {GrayLevel[0.88], Rectangle[{0, 1}, {5, 1.6}]}, GridLines -> {None, {1}},
    Epilog -> {Inset[Style["not a density matrix", Gray, 11], Scaled[{0.97, 0.95}], {Right, Top}], Inset[Row[{"\[Eta] = ", ηv}], Scaled[{0.97, 0.06}], {Right, Bottom}]},
    Frame -> True, FrameLabel -> {Row[{Subscript["\[CapitalGamma]", "d"], " t"}], "Bloch vector length r"}, ImageSize -> 280];
BlockRandom[SeedRandom[3]; PlotGrid[{ballRun /@ ballEtas}, ImageSize -> 800]]
```

The measurement does two things to the Bloch vector: it dephases the qubit at rate $\Gamma_d$, which pulls the state inward, and each update from the record pushes it toward purity, at a rate set by $\eta\Gamma_d$. On the sphere the kicks only slide the state along it, so the drift decides, and it points outward somewhere exactly when the information outruns the disturbance, $\eta\Gamma_d>\Gamma_d+\gamma_\phi$, whatever the drive and the relaxation. A real detector has $\eta\le1$, so the runs at $\eta=0.5$ and $1$ stay in the ball, while $\eta=3$, a detector that would learn more than it disturbs, drives them out. Extra dephasing $\gamma_\phi$ disturbs without informing, so it only widens the margin.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A Hamiltonian with white noise: Stratonovich to Itô gives the dephasing

A qubit with Hamiltonian $\frac{\omega}{2}\hat\sigma_x$ also feels a white-noise field along $z$ with power $\gamma$: $\hat H(t)=\frac{\omega}{2}\hat\sigma_x+\sqrt\gamma\,\xi(t)\,\hat\sigma_z$, with $\xi$ white noise. Every run is a unitary rotation; what does the average over runs do?

With $\hbar=1$, white noise as the limit of smooth noise makes the equation of motion a Stratonovich equation,

$$
d\rho=-i\left[\frac{\omega}{2}\hat\sigma_x,\rho\right]dt-i\sqrt\gamma\,{}[\hat\sigma_z,\rho]\circ dW ,
$$

and only its Itô form, whose drift gains $\frac12(b\cdot\nabla)b$ from the noise $b=2\sqrt\gamma\,(-y,x,0)$ of the Bloch vector, gives the average. The Itô drift of $(x,y,z)$ is:

```wl
noisyBlochOf[m_] := Simplify[Tr[m . #] & /@ PauliMatrix[{1, 2, 3}]];
noisyH = With[{ρv = (IdentityMatrix[2] + {x[t], y[t], z[t]} . PauliMatrix[{1, 2, 3}])/2},
   StratonovichProcess[{noisyBlochOf[-I ω/2 (PauliMatrix[1] . ρv - ρv . PauliMatrix[1])],
     List /@ noisyBlochOf[-I Sqrt[γ] (PauliMatrix[3] . ρv - ρv . PauliMatrix[3])]}, {{x, y, z}, {0, 0, 1}}, t]];
TraditionalForm[ItoProcess[noisyH]["Drift"] /. {x[t] -> x, y[t] -> y, z[t] -> z}]
```

200 runs start from $z=1$ as alternating rotations, a random angle about $z$ and $\omega\,dt$ about $x$. Each panel draws three single runs (gray), the average of all 200 (dots) and the prediction of the Lindblad equation $\dot\rho=-i[\frac{\omega}{2}\hat\sigma_x,\rho]+\gamma\,\mathcal D[\hat\sigma_z]\rho$ (line); time is in units of $1/\omega$:

```wl
noisyRunsZ[γ_] := With[{dt = 0.01}, Transpose[FoldList[Function[{v, a}, With[{xr = v[[1]] Cos[a] - v[[2]] Sin[a], yr = v[[1]] Sin[a] + v[[2]] Cos[a]},
       {xr, Cos[dt] yr - Sin[dt] v[[3]], Sin[dt] yr + Cos[dt] v[[3]]}]], {ConstantArray[0., 200], ConstantArray[0., 200], ConstantArray[1., 200]},
     RandomVariate[NormalDistribution[0, 2 Sqrt[γ dt]], {2000, 200}]][[All, 3]]]];
lindbladNoisyH[γ_] := QuantumEvolve[QuantumOperator["X"]/2, {QuantumOperator["Z"]} -> {γ}, QuantumState["0"], {t, 0, 20}]["BlochVector"][[3]];
noisyRunStyle = Directive[GrayLevel[0.6], Opacity[0.6], AbsoluteThickness[1]];
panelNoisyH[γ_] := With[{zs = noisyRunsZ[γ], lz = lindbladNoisyH[γ]}, Show[
    ListLinePlot[Take[zs, 3], DataRange -> {0, 20}, PlotRange -> {-1, 1}, PlotStyle -> noisyRunStyle],
    ListPlot[{Transpose[{Range[0, 20, 0.4], Mean[zs][[;; ;; 40]]}], Table[{t, lz}, {t, 0, 20, 0.05}]}, Joined -> {False, True},
     PlotMarkers -> {{"\[FilledCircle]", 7}, None}, PlotLegends -> {"average of 200 runs", "Lindblad"}],
    PlotRange -> {-1, 1}, Frame -> True, FrameLabel -> {"ω t", Row[{"\[LeftAngleBracket]", Subscript["\[Sigma]", "z"], "\[RightAngleBracket]"}]},
    PlotLabel -> Row[{"γ/ω = ", γ}], ImageSize -> 220]];
BlockRandom[SeedRandom[3]; With[{panels = panelNoisyH /@ {0.1, 0.5, 2}},
  Legended[Grid[{First /@ panels}, Spacings -> 0],
   legendBelow[Column[{LineLegend[{noisyRunStyle}, {"single runs"}], Last[First[panels]]}]]]]]
```

The conversion adds $-2\gamma x$ and $-2\gamma y$ to the drift: dephasing at rate $2\gamma$ about the noise axis. The average over runs follows the Lindblad curve, which relaxes toward $z=0$. The decay is fastest near $\gamma=\omega$; stronger noise slows it again, because the fast phase noise freezes the rotation.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A qubit shaken by white noise: where on the Bloch sphere does each run end?

A qubit precesses about $x$ while a white-noise field turns it at random about $z$. Every run is a pure state, a point on the Bloch sphere. Where on the sphere do the runs end up after a long time?

With $\hbar=1$, the Hamiltonian of one run is

$$
\hat H(t)=\frac{\omega}{2}\hat\sigma_x+\sqrt\gamma\,\xi(t)\,\hat\sigma_z,\qquad \langle\xi(t)\,\xi(t')\rangle=\delta(t-t'),
$$

and the run's state is $\rho=\frac12(1+\mathbf r\cdot\hat{\boldsymbol\sigma})$ with Bloch vector $\mathbf r=(x,y,z)$. White noise is the limit of smooth noise, so $d\rho=-i[\frac{\omega}{2}\hat\sigma_x,\rho]\,dt-i\sqrt\gamma\,[\hat\sigma_z,\rho]\circ dW$ is a Stratonovich equation. Averages over runs follow from its Itô form, whose drift and noise for $\mathbf r$ are:

```wl
(* the Bloch vector of a qubit operator *)
sphBlochOf[m_] := Simplify[Tr[m . #] & /@ PauliMatrix[{1, 2, 3}]];
sphRho = (IdentityMatrix[2] + {x[t], y[t], z[t]} . PauliMatrix[{1, 2, 3}])/2;
sphRun = ItoProcess[StratonovichProcess[{
     sphBlochOf[-I ω/2 (PauliMatrix[1] . sphRho - sphRho . PauliMatrix[1])],
     List /@ sphBlochOf[-I Sqrt[γ] (PauliMatrix[3] . sphRho - sphRho . PauliMatrix[3])]}, {{x, y, z}, {0, 0, 1}}, t]];
TraditionalForm[{sphRun["Drift"], sphRun["Diffusion"]} /. {x[t] -> x, y[t] -> y, z[t] -> z}]
```

Itô's rule gives the drift and the noise of any function of $\mathbf r$ along a run. For the length $|\mathbf r|^2$ both are zero, so every run stays on the sphere:

```wl
Simplify[sphRun["Derivative", x[t]^2 + y[t]^2 + z[t]^2]]
```

A product of $k$ components of $\mathbf r$ drifts into a sum of products of $k$ components, so the averages of these products obey closed linear equations. In the long-time limit their rates of change vanish; with $|\mathbf r|^2=1$ on every run, this fixes them degree by degree. Below: the long-time averages of the products of two components, whether those of degree 2, 4 and 6 equal the averages over points spread uniformly on the sphere, and the averages of degree 2 again at $\omega=0$:

```wl
(* the products of k components, and the drift of their averages *)
sphProducts[k_] := Times @@@ (Power[{x[t], y[t], z[t]}, #] & /@ FrobeniusSolve[{1, 1, 1}, k]);
sphAvg[e_] := Total[KeyValueMap[#2 sphMoment[Times @@ ({x[t], y[t], z[t]}^#1)] &, Association[CoefficientRules[Expand[e], {x[t], y[t], z[t]}]]]] /. sphMoment[1] -> 1;
(* long-time conditions up to degree k: zero drift, and |r|^2 = 1 inside every average *)
sphConditions[k_, rule_] := Join[
   Flatten[Table[Thread[(sphAvg[sphRun["Derivative", #][[1, 1]] /. rule] & /@ sphProducts[j]) == 0], {j, 2, k, 2}]],
   Flatten[Table[Thread[(sphAvg[(x[t]^2 + y[t]^2 + z[t]^2) #] & /@ sphProducts[j - 2]) == (sphAvg /@ sphProducts[j - 2])], {j, 2, k, 2}]]];
sphLongTime[k_] := First[Solve[sphConditions[k, {}], sphMoment /@ Flatten[sphProducts /@ Range[2, k, 2]]]];
(* averages over points spread uniformly on the sphere *)
sphUniform[e_] := Integrate[(e /. {x[t] -> Sin[θ] Cos[φ], y[t] -> Sin[θ] Sin[φ], z[t] -> Cos[θ]}) Sin[θ], {θ, 0, Pi}, {φ, 0, 2 Pi}]/(4 Pi);
sphShow[e_] := e /. {x[t] -> x, y[t] -> y, z[t] -> z} /. sphMoment[m_] :> HoldForm[m];
<|"degree 2" -> AssociationThread[HoldForm /@ (sphProducts[2] /. {x[t] -> x, y[t] -> y, z[t] -> z}), sphMoment /@ sphProducts[2] /. sphLongTime[2]],
  "uniform up to degree 6" -> ((sphMoment /@ Flatten[sphProducts /@ {2, 4, 6}] /. sphLongTime[6]) === (sphUniform /@ Flatten[sphProducts /@ {2, 4, 6}])),
  "degree 2 at ω = 0" -> Reduce[sphConditions[2, ω -> 0], sphMoment /@ sphProducts[2]]|> // sphShow
```

For any $\omega$ and $\gamma$ the long-time averages are those of the uniform distribution, $\langle x^2\rangle=\langle y^2\rangle=\langle z^2\rangle=\frac13$ with no correlations, up to degree 6, and they do not depend on $\omega$, $\gamma$ or the starting point. At $\omega=0$ the same conditions leave $\langle z^2\rangle$ free: the noise alone only turns each run about $z$, so $z$ keeps its starting value. On a uniformly covered sphere $z$ is uniformly distributed on $[-1,1]$, with density $\frac12$ (Archimedes). Below, 2000 runs start at $z=1$ with $\gamma=\omega/2$; each is built from alternating small rotations, a random angle about $z$ and $\omega\,dt$ about $x$. The histograms of $z$ at three times are compared with the uniform density $\frac12$ (gridline):

```wl
(* 2000 runs from z = 1, steps of ω dt = 0.01, γ = ω/2: z of every run at ω t = 1, 5 and 50 *)
sphStep[v_, a_] := With[{dt = 0.01, xr = v[[1]] Cos[a] - v[[2]] Sin[a], yr = v[[1]] Sin[a] + v[[2]] Cos[a]},
   {xr, Cos[dt] yr - Sin[dt] v[[3]], Sin[dt] yr + Cos[dt] v[[3]]}];
sphZs = BlockRandom[SeedRandom[7]; Rest[FoldList[Fold[sphStep, #1, RandomVariate[NormalDistribution[0, 2 Sqrt[0.5 0.01]], {#2, 2000}]] &,
      {ConstantArray[0., 2000], ConstantArray[0., 2000], ConstantArray[1., 2000]}, {100, 400, 4500}]][[All, 3]]];
Grid[{MapThread[Histogram[#1, {-1, 1, 0.1}, "PDF", PlotRange -> {{-1, 1}, {0, All}}, GridLines -> {None, {1/2}}, Frame -> True,
     FrameLabel -> {"z", "density"}, PlotLabel -> Row[{"ω t = ", #2}], ImageSize -> 220] &, {sphZs, {1, 5, 50}}]}, Spacings -> 0]
```

At $\omega t=1$ the runs are still bunched together; by $\omega t=50$ the histogram is flat at $\frac12$. Each run stays a pure state on the sphere, and the runs spread evenly over it: the drive turns them about $x$ and the noise about $z$, and the two together turn them in every direction. Their average, the mixed state at the centre of the sphere, is the centre of this uniform cloud.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A qubit under telegraph noise: can its lost coherence come back?

A charge hopping at random between two traps near a qubit shifts the qubit's frequency up or down. Averaged over many runs, does the qubit's coherence only decay, or can it come back?

With $\hbar=1$, the Hamiltonian of one run is

$$
\hat H(t)=\frac a2\,\xi(t)\,\hat\sigma_z,
$$

where $\xi(t)$ is $+1$ or $-1$ and jumps to the other value at rate $\mu$. The qubit starts in $|+\rangle$, so in one run it picks up the phase $\varphi(t)=a\int_0^t\xi\,dt'$ and has $\langle\hat\sigma_x\rangle=\cos\varphi$; the coherence is the average over runs, $C(t)=\langle\cos\varphi\rangle$. Write $c_\pm(t)$ for the average of $e^{-i\varphi}$ over the runs with $\xi(t)=\pm1$, each weighted by the probability of that value. Between jumps $e^{-i\varphi}$ turns at the rate $\mp a$, and the jumps move weight between $c_+$ and $c_-$ at rate $\mu$:

$$
d_t\begin{pmatrix}c_+\\c_-\end{pmatrix}=\begin{pmatrix}-ia-\mu&\mu\\\mu&ia-\mu\end{pmatrix}\begin{pmatrix}c_+\\c_-\end{pmatrix},\qquad c_\pm(0)=\frac12 .
$$

Its solution gives $C=\mathrm{Re}(c_++c_-)$ exactly, for any $a$ and $\mu$:

```wl
telM = {{-I a - μ, μ}, {μ, I a - μ}};
telC = FullSimplify[ComplexExpand[Re[Total[MatrixExp[telM t] . {1/2, 1/2}]]], a > 0 && μ > 0 && t > 0 && a < μ];
TraditionalForm[telC]
```

The rate at which coherence is lost is $\Gamma(t)=-d_t\ln|C|$, so coherence comes back where $\Gamma<0$, that is, where $C$ and $d_tC$ have the same sign. For $a<\mu$ the formula holds as written and $d_tC<0<C$ at all times. For $a>\mu$ the square root is imaginary; with $a=\sqrt{\mu^2+\kappa^2}$ the hyperbolic functions turn into $\cos\kappa t$ and $\sin\kappa t$. Below: $d_tC$, and the times in the first period $0<t<2\pi/\kappa$ at which $\Gamma<0$, for any $\kappa$ and $\mu$:

```wl
telDC = FullSimplify[D[telC, t], a > 0 && μ > 0 && t > 0 && a < μ];
telCk = FullSimplify[ExpToTrig[telC /. a -> Sqrt[μ^2 + κ^2]], κ > 0 && μ > 0 && t > 0];
<|"dC/dt" -> TraditionalForm[telDC],
  "C for a > μ" -> TraditionalForm[telCk],
  "Γ < 0 for a > μ" -> FullSimplify[Reduce[telCk D[telCk, t] > 0 && 0 < t < 2 Pi/κ && κ > 0 && μ > 0, t], κ > 0 && μ > 0]|>
```

Is the return due to the noise remembering its value, or to its having only two values? The same switching gives the correlation $\langle\xi(t)\xi(0)\rangle$ below. A Gaussian noise with that correlation makes $\varphi$ Gaussian, so $C=e^{-\langle\varphi^2\rangle/2}$, and its rate of loss is:

```wl
(* the noise value: +1 and -1 swap with probability flow μ *)
telCorr = FullSimplify[{1, -1} . MatrixExp[{{-μ, μ}, {μ, -μ}} τ] . {1/2, -1/2}, μ > 0 && τ > 0];
telVar = a^2 Integrate[2 (telCorr /. τ -> t1 - t2), {t1, 0, t}, {t2, 0, t1}, Assumptions -> μ > 0 && t > 0];
<|"correlation" -> telCorr, "Gaussian rate" -> FullSimplify[D[telVar/2, t], μ > 0 && t > 0]|>
```

The Gaussian rate is positive at every time: noise with the same memory but a Gaussian distribution only ever destroys coherence. Below, in units of $1/\mu$, for a weak shift $a=\mu/2$ and a strong one $a=3\mu$: the exact $C$, $C$ for Gaussian noise with the same correlation, and the average of $\cos\varphi$ over 2000 simulated runs of the telegraph noise:

```wl
(* 2000 runs of the telegraph noise, each starting from +1 or -1 at random, steps of 0.01/μ, μ = 1 *)
telRuns[aa_] := BlockRandom[SeedRandom[5]; Mean[Table[With[{v = RandomChoice[{-1, 1}] RandomFunction[TelegraphProcess[1.], {0, 6, 0.01}]["Values"]},
       Cos[aa 0.01 Prepend[Accumulate[Most[v]], 0.]]], {2000}]]];
telPanel[aa_] := ListPlot[{Table[{t, telC /. a -> aa /. μ -> 1}, {t, 0.001, 6, 0.02}], Table[{t, Exp[-telVar/2] /. a -> aa /. μ -> 1}, {t, 0, 6, 0.02}],
    Transpose[{Range[0, 6, 0.01], telRuns[aa]}][[;; ;; 15]]}, Joined -> {True, True, False}, PlotMarkers -> {None, None, {"\[FilledCircle]", 6}},
   PlotLegends -> {"telegraph noise, exact", "Gaussian noise, same correlation", "2000 runs"}, PlotRange -> {-0.6, 1}, Frame -> True,
   FrameLabel -> {"μ t", "C"}, PlotLabel -> Row[{"a/μ = ", aa}], ImageSize -> 320];
With[{panels = telPanel /@ {1/2, 3}}, Legended[Grid[{First /@ panels}, Spacings -> 0], legendBelow[Last[First[panels]]]]]
```

For the weak shift all three curves fall together and never turn back. For the strong shift the exact $C$ and the runs swing below zero and return, while the Gaussian curve keeps falling. When the frequency shift beats the hopping, $a>\mu$, the noise holds each value long enough for the phase to swing past a half turn and come back, so coherence returns in every window from a zero of $C$ to the next multiple of $\pi/\kappa$. Noise with the same correlation but a Gaussian distribution cannot do this: the return comes from the noise taking only two values.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A driven qubit under telegraph noise: when does a single rate describe its decay?

A qubit is driven about $x$ while a charge hopping at random between two traps shifts its frequency. Started along the drive, the qubit would stay there forever without the noise. Does its polarization along the drive, $\langle x\rangle$, then decay at a rate, as a master equation with a fixed rate assumes, and what sets that rate?

With $\hbar=1$, the Hamiltonian of one run is

$$
\hat H(t)=\frac\omega2\hat\sigma_x+\frac a2\,\xi(t)\,\hat\sigma_z,
$$

where $\xi(t)$ is $+1$ or $-1$ and jumps to the other value at rate $\mu$. In one run the Bloch vector $\mathbf r$ turns about $x$ at rate $\omega$ and about $z$ at rate $a\xi$, starting from $\mathbf r=(1,0,0)$. Write $\mathbf r_\pm$ for the average of $\mathbf r$ over the runs with $\xi(t)=\pm1$, each weighted by the probability of that value, so $\langle\mathbf r\rangle=\mathbf r_++\mathbf r_-$. Between jumps $\mathbf r_\pm$ turn with the field of their noise value, and the jumps move weight between them at rate $\mu$; this linear equation, $d_t(\mathbf r_+,\mathbf r_-)=G\,(\mathbf r_+,\mathbf r_-)$, is exact:

```wl
(* rotations about x and z, acting on (x, y, z) *)
drvLx = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}}; drvLz = {{0, -1, 0}, {1, 0, 0}, {0, 0, 0}};
drvG0 = KroneckerProduct[ω drvLx, IdentityMatrix[2]] + KroneckerProduct[IdentityMatrix[3], {{-μ, μ}, {μ, -μ}}];
drvV = KroneckerProduct[drvLz, DiagonalMatrix[{1, -1}]];
drvG = drvG0 + a drvV;
(* the average <r>: sum over the noise value; the start: r = (1,0,0), each noise value with probability 1/2 *)
drvSum = KroneckerProduct[IdentityMatrix[3], {{1, 1}}]; drvStart = KroneckerProduct[IdentityMatrix[3], {{1/2}, {1/2}}];
TraditionalForm[MatrixForm[drvG]]
```

A master equation instead asks for an equation for $\langle\mathbf r\rangle$ alone, $d_t\langle\mathbf r\rangle=K(t)\langle\mathbf r\rangle$. Its generator follows from $\langle\mathbf r(t)\rangle=\Phi(t)\langle\mathbf r(0)\rangle$ as $K=d_t\Phi\,\Phi^{-1}$, and expanding $\Phi$ in the noise strength $a$ gives $K$ order by order; odd orders vanish. The term of order $a^n$ in $\Phi$ is a corner block of one larger exponential, with $G_0$ on its diagonal and the noise term on the diagonal above it. Below: the long-time limit of the $xx$ entry of $K$, minus the decay rate of $\langle x\rangle$, at orders $a^2$ and $a^4$:

```wl
(* the order-a^n term of Φ: a corner block of one exponential *)
drvPhi[n_] := drvSum . MatrixExp[ArrayFlatten[Table[Which[j == i, drvG0, j == i + 1, drvV, True, 0], {i, n + 1}, {j, n + 1}]] t][[1 ;; 6, -6 ;;]] . drvStart;
drvR = MatrixExp[ω drvLx t];
{drvPhi2, drvPhi4} = Simplify[drvPhi /@ {2, 4}, μ > 0 && ω > 0 && t > 0];
(* K = dΦ/dt Φ^-1, order by order in a *)
drvK2 = Simplify[(D[drvPhi2, t] - ω drvLx . drvPhi2) . Transpose[drvR]];
drvK4 = Simplify[(D[drvPhi4, t] - ω drvLx . drvPhi4 - drvK2 . drvPhi2) . Transpose[drvR]];
drvLong = Simplify[Limit[ExpToTrig[{drvK2[[1, 1]], drvK4[[1, 1]]}], t -> Infinity, Assumptions -> μ > 0 && ω > 0], μ > 0 && ω > 0];
<|"order a^2" -> a^2 drvLong[[1]], "order a^4" -> a^4 drvLong[[2]]|>
```

The rate at order $a^2$ is the noise spectrum at the drive frequency. The noise correlation $\langle\xi(\tau)\xi(0)\rangle$ and its spectrum $S(\omega)=\int d\tau\,e^{i\omega\tau}\langle\xi(\tau)\xi(0)\rangle$ follow from the jumps; below, whether the order-$a^2$ rate equals $\frac{a^2}2S(\omega)$, and whether the order-$a^4$ term is at most $a^2/(4\mu^2+\omega^2)$ times the order-$a^2$ term for every $\mu$ and $\omega$:

```wl
drvCorr = FullSimplify[{1, -1} . MatrixExp[{{-μ, μ}, {μ, -μ}} Abs[τ]] . {1/2, -1/2}, μ > 0];
drvS = FullSimplify[Integrate[Exp[I ω τ] drvCorr, {τ, -Infinity, Infinity}, Assumptions -> μ > 0 && ω > 0], μ > 0 && ω > 0];
<|"spectrum S(ω)" -> drvS, "rate = a^2 S(ω)/2" -> FullSimplify[-drvLong[[1]] == drvS/2],
  "|order a^4| ≤ a^2/(4μ^2+ω^2) |order a^2|" -> Resolve[ForAll[{μ, ω}, μ > 0 && ω > 0, Abs[drvLong[[2]]] <= Abs[drvLong[[1]]]/(4 μ^2 + ω^2)], Reals]|>
```

So the order-$a^4$ correction is smaller than the order-$a^2$ rate by at least the factor $a^2/(4\mu^2+\omega^2)$, and a drive faster than the hopping makes it small even when the noise is as strong as the hopping. Below, at $a=\mu$, in units of $1/\mu$: the exact $\langle x\rangle$ from the averaged equation, against the rate equation $d_t\langle x\rangle=K_{xx}(t)\langle x\rangle$ with $K$ kept to order $a^2$ and to order $a^4$, for a slow, a moderate and a fast drive:

```wl
drvExact[w_] := With[{g = N[drvG /. {a -> 1, μ -> 1, ω -> w}]}, Table[{s, (drvSum . MatrixExp[g s] . drvStart)[[1, 1]]}, {s, 0, 8, 0.05}]];
drvRate[w_, order_] := With[{k = Total[Take[{drvK2[[1, 1]], drvK4[[1, 1]]}, order/2]] /. {a -> 1, μ -> 1, ω -> w}},
   Table[{s, Exp[NIntegrate[k, {t, 0, s}]]}, {s, 0.05, 8, 0.05}]];
drvPanel[w_] := ListPlot[{drvExact[w], drvRate[w, 2], drvRate[w, 4]}, Joined -> True, PlotRange -> {0, 1}, Frame -> True,
   PlotLegends -> {"exact", Row[{"rate to order ", Superscript["a", 2]}], Row[{"rate to order ", Superscript["a", 4]}]},
   FrameLabel -> {"μ t", "⟨x⟩"}, PlotLabel -> Row[{"ω/μ = ", w}], ImageSize -> 220];
With[{panels = drvPanel /@ {1/2, 2, 6}}, Legended[Grid[{First /@ panels}, Spacings -> 0], legendBelow[Last[First[panels]]]]]
```

For the slow drive the order-$a^2$ rate decays too slowly, and the $a^4$ term brings it close to the exact curve. For the moderate and the fast drive both orders sit on the exact curve. At long times the polarization of a driven qubit decays at one rate, set by the noise spectrum at the drive frequency, $\frac{a^2}2S(\omega)$, whenever $a^2\ll4\mu^2+\omega^2$: a drive faster than the hopping reads the spectrum in its tail, where it is weak, and so keeps a single rate valid for noise as strong as the hopping.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A laser with a diffusing phase: the exact mean field and a non-stationary correlation

A laser field of frequency $\omega$ has a phase that diffuses at rate $\kappa$, starting from zero. What are the mean field and the two-time correlation $\langle E(t)E(t+\tau)\rangle$?

$$
E(t)=\cos\left(\omega t+\phi_t\right),\qquad d\phi=\sqrt{2\kappa}\,dW,\qquad \phi_0=0 .
$$

Both moments of $E$, a transformation of a Wiener process, are exact for general $\omega$, $\kappa$, $t$ and $\tau$:

```wl
laserField = TransformedProcess[Cos[ω t + ϕ[t]], ϕ \[Distributed] WienerProcess[0, Sqrt[2 κ]], t];
laserMeanField = Mean[laserField[t]];
laserCorrelation = Simplify /@ Expand[FullSimplify[ComplexExpand[AbsoluteCorrelationFunction[laserField, t, t + τ]], t > 0 && τ > 0 && ω ∈ Reals]];
Column[MapThread[Row[{#1, " = ", TraditionalForm[#2 /. Power[E, p_] :> Superscript[Style["e", Italic], p]]}] &, {{"⟨E(t)⟩", "⟨E(t) E(t+τ)⟩"}, {laserMeanField, laserCorrelation}}]]
```

For each diffusion rate $\kappa$, the left panel shows three runs against the exact mean field and the right panel the correlation at three times $t$; time is in units of $1/\omega$:

```wl
laserRunColors = ColorData[97] /@ Range[3]; laserTimeColors = ColorData[97] /@ {1, 3, 5};
laserTracesPanel[k_] := Legended[Show[
     ListLinePlot[RandomFunction[laserField /. {ω -> 1, κ -> k}, {0., 30., 0.02}, 3]["Paths"], PlotRange -> {-1, 1}, PlotStyle -> (Directive[#, AbsoluteThickness[1]] & /@ laserRunColors)],
     Plot[Evaluate[laserMeanField /. {ω -> 1, κ -> k}], {t, 0, 30}, PlotRange -> {-1, 1}, PlotStyle -> Directive[Red, AbsoluteThickness[2.5]]],
     PlotRange -> {-1, 1}, Frame -> True, FrameLabel -> {"ω t", "E(t)"}, ImageSize -> 360],
    Placed[LineLegend[Append[laserRunColors, Directive[Red, AbsoluteThickness[2.5]]], {"run 1", "run 2", "run 3", "exact ⟨E(t)⟩"}, LegendLayout -> "Row"], Below]];
laserCorrelationPanel[k_] := Legended[Plot[Evaluate[laserCorrelation /. {ω -> 1, κ -> k, t -> #/k} & /@ {0, 0.25, 2}], {τ, 0, 20},
     PlotRange -> {-1, 1}, PlotStyle -> laserTimeColors, Frame -> True, FrameLabel -> {"ω τ", "⟨E(t) E(t+τ)⟩"}, ImageSize -> 360],
    Placed[LineLegend[laserTimeColors, Row[{"κ t = ", #}] & /@ {0, 0.25, 2}, LegendLayout -> "Row"], Below]];
laserPanels = BlockRandom[SeedRandom[4]; AssociationMap[{laserTracesPanel[#], laserCorrelationPanel[#]} &, {0.02, 0.1, 0.5}]];
With[{controlNotes = controlNotes, laserPanels = laserPanels},
 Manipulate[Grid[{laserPanels[laserK]}, Alignment -> Top, Spacings -> 3], Row[{Control[{{laserK, 0.1, "κ/ω"}, Keys[laserPanels], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"κ/ω = ", laserK}], <|0.02 -> "Slow diffusion: the mean field rings for about eight periods.",
        0.1 -> "The mean field dies within about two periods.",
        0.5 -> "The phases spread within one period; the mean dies almost at once."|>[laserK]}}]]}]]]
```

The mean field oscillates at $\omega$ and decays as $e^{-\kappa t}$, although no trace loses amplitude: the decay is the spread of phases among runs. The correlation has a part that depends only on the lag $\tau$ and a part that depends on $t$ itself, because every run starts from the same phase. That second part dies on the time scale $1/4\kappa$, and by $\kappa t=2$ only the stationary $\frac12e^{-\kappa\tau}\cos\omega\tau$ is left.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### When the readout record fixes the population

A qubit, Rabi-driven at frequency $\Omega$ and relaxing toward $z=1$ at rate $\gamma_1$, is read out along $\hat\sigma_z$; the detector dephases it at rate $\Gamma_d$, its noise moves $z$ at rate $\Gamma_{CI}$ and the phase at rate $\Gamma_{BA}$, and $Q$ is the integrated readout. Is $z(t)=\tanh\left(\operatorname{arctanh}z_0+\sqrt{\Gamma_{CI}}\,Q(t)\right)$, with $z_0=z(0)$, on every run?

With $\hbar=1$, the population and the readout obey the Itô equations, driven by one Wiener noise $W$,

$$
\begin{aligned}
dz&=\left[\gamma_1(1-z)+\Omega y\right]dt+\sqrt{\Gamma_{CI}}\,(1-z^2)\,dW,\\
dQ&=\sqrt{\Gamma_{CI}}\,z\,dt+dW ,
\end{aligned}
$$

and $x$, $y$ follow the Bloch equations. The Itô derivative of $\operatorname{arctanh}z-\sqrt{\Gamma_{CI}}\,Q$, for general rates, is:

```wl
readoutV0 = {0.8, 0, -0.6, 0};
readoutIto = ItoProcess[{
    {-(γ1/2 + Γd) x[t], -(γ1/2 + Γd) y[t] - Ω z[t], γ1 (1 - z[t]) + Ω y[t], Sqrt[ΓCI] z[t]},
    {{-Sqrt[ΓCI] x[t] z[t] - Sqrt[ΓBA] y[t]}, {-Sqrt[ΓCI] y[t] z[t] + Sqrt[ΓBA] x[t]}, {Sqrt[ΓCI] (1 - z[t]^2)}, {1}}},
   {{x, y, z, q}, readoutV0}, t];
readoutStrat = StratonovichProcess[readoutIto];
readoutGap = Simplify[readoutIto["Derivative", ArcTanh[z[t]] - Sqrt[ΓCI] q[t]] /. {x[t] -> x, y[t] -> y, z[t] -> z}];
Row[{"d(arctanh z \[Minus] ", TraditionalForm[Sqrt[Subscript["\[CapitalGamma]", "CI"]]], " Q) = (",
   TraditionalForm[Collect[readoutGap[[1, 1]], {γ1, Ω}, Simplify] /. {γ1 -> Subscript["\[Gamma]", 1], Γd -> Subscript["\[CapitalGamma]", "d"]}], ") dt + ",
   TraditionalForm[readoutGap[[2, 1, 1]]], " dW"}]
```

Integration along a smooth path converges to the Stratonovich solution, so all four equations are put in Stratonovich form and integrated on one cubic interpolant of a sampled Wiener path, the same in every panel, from $(x,y,z)=(0.8,0,-0.6)$ with $\Gamma_{CI}/\Gamma_d=\Gamma_{BA}/\Gamma_d=0.5$. Each panel compares $z(t)$ with the formula built from the record; time is in units of $1/\Gamma_d$:

```wl
smoothWiener = BlockRandom[SeedRandom[5]; Interpolation[Transpose[{Subdivide[0., 4., 400],
      Prepend[Accumulate[RandomVariate[NormalDistribution[0, Sqrt[0.01]], 400]], 0.]}], InterpolationOrder -> 3]];
panelTanh[Ωv_, g1_] := With[{rates = {Γd -> 1, ΓCI -> 0.5, ΓBA -> 0.5, Ω -> Ωv, γ1 -> g1}},
   With[{sol = NDSolveValue[{Thread[D[{x[t], y[t], z[t], q[t]}, t] == (readoutStrat["Drift"] + Flatten[readoutStrat["Diffusion"]] smoothWiener'[t] /. rates)],
        Thread[{x[0], y[0], z[0], q[0]} == readoutV0]}, {z, q}, {t, 0, 4}, MaxStepSize -> 0.0025]},
    Plot[Evaluate[{sol[[1]][s], Tanh[ArcTanh[readoutV0[[3]]] + Sqrt[ΓCI] sol[[2]][s]]} /. rates], {s, 0, 4}, PlotStyle -> {Automatic, Dashed}, PlotRange -> {-1, 1},
     Frame -> True, FrameLabel -> {Row[{Subscript["\[CapitalGamma]", "d"], " t"}], "z"},
     PlotLabel -> Row[{"\[CapitalOmega]/", Subscript["\[CapitalGamma]", "d"], " = ", Ωv, ",   ", Subscript["\[Gamma]", 1], "/", Subscript["\[CapitalGamma]", "d"], " = ", g1}], ImageSize -> 300]]];
Legended[PlotGrid[Outer[panelTanh, {0, 1}, {0, 0.5}], ImageSize -> 500],
  Placed[LineLegend[{ColorData[97][1], Directive[ColorData[97][2], Dashed]},
    {"z(t)", Row[{"tanh(arctanh ", Subscript["z", "0"], " + ", Sqrt[Subscript["\[CapitalGamma]", "CI"]], " Q(t))"}]}, LegendLayout -> "Column"], Right]]
```

The noise term is zero for every rate, and the drift vanishes when $\Omega=\gamma_1=0$: then the record alone fixes $z$ on every run, and the two curves coincide. A drive or relaxation moves $z$ without writing it into the record, and the curves part.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Quantum Bayesian update: each reading divides the mixedness by $w^2$

A detector reads a Pauli observable $\hat A$ of a qubit over a short window and returns a noisy reading $I$. Two detectors take turns, one reading $\hat\sigma_z$ and one reading $\hat\sigma_\vartheta=\cos\vartheta\,\hat\sigma_z+\sin\vartheta\,\hat\sigma_x$. How does the mixedness $1-r^2$ of the state change with each reading?

Each reading updates the state by Bayes' rule, written as a Kraus operator (Korotkov):

$$
\rho\;\longrightarrow\;\frac{\hat M\rho\hat M}{w},\qquad \hat M(I)=e^{I\hat A/2D},\qquad w=\mathrm{Tr}\,\hat M\rho\hat M ,
$$

and $I$ is drawn from a Gaussian of variance $D$ centered on $+1$ or $-1$ with the Born probabilities of $\hat A$. $\det\hat M$, for every reading and every $\vartheta$, is:

```wl
krausGauss[i_, A_, d_] := MatrixExp[i/(2 d) A];
detKraus = FullSimplify[Det[krausGauss[iRead, Cos[ϑ] PauliMatrix[3] + Sin[ϑ] PauliMatrix[1], dVar]], {iRead, ϑ} ∈ Reals && dVar > 0]
```

A run of 20 readings starts from $(x,y,z)=(0.3,0,0.4)$, alternating the two detectors. The left panel takes every reading of ten runs at each $D$ and $\vartheta$ and plots how much it changed the mixedness $1-r^2=4\det\rho$ against $1/w^2$; the right panel shows five runs at each detector noise $D$:

```wl
bayesStep[{ρ_, _}, {A_, d_}] := With[{p = Re[Tr[ρ . (IdentityMatrix[2] + A)/2]]},
   {mk = krausGauss[RandomVariate[NormalDistribution[RandomChoice[{p, 1 - p} -> {1, -1}], Sqrt[d]]], A, d]}, {w = Re[Tr[mk . ρ . mk]]}, {mk . ρ . mk/w, w}];
bayesMixedness[ρ_] := 4 Re[ρ[[1, 1]] ρ[[2, 2]] - ρ[[1, 2]] ρ[[2, 1]]];
bayesRho0 = (IdentityMatrix[2] + 0.3 PauliMatrix[1] + 0.4 PauliMatrix[3])/2;
bayesRun[d_, ϑ_] := FoldList[bayesStep[#1, {#2, d}] &, {bayesRho0, 1.}, Flatten[Table[{PauliMatrix[3], Cos[ϑ] PauliMatrix[3] + Sin[ϑ] PauliMatrix[1]}, 10], 1]];
bayesSteps[run_] := MapThread[{1/Last[#2]^2, bayesMixedness[First[#2]]/bayesMixedness[First[#1]]} &, {Most[run], Rest[run]}];
bayesThetas = {0, π/4, π/2};
bayesLawPanel = With[{pts = BlockRandom[SeedRandom[6]; Table[Catenate[Catenate[Table[bayesSteps[bayesRun[d, ϑ]], {d, {2, 8}}, {10}]]], {ϑ, bayesThetas}]]},
   Legended[Show[
     ListLogLogPlot[pts, PlotMarkers -> {{"\[FilledCircle]", 8}, {"\[EmptySquare]", 9}, {"\[Times]", 9}}, PlotStyle -> ColorData[97] /@ Range[3]],
     LogLogPlot[x, {x, 0.05, 50}, PlotStyle -> Directive[Gray, Dashed]],
     PlotRange -> All, Frame -> True, FrameLabel -> {Row[{"1/", Superscript["w", 2]}], Row[{"det ", Subscript["\[Rho]", "after"], " / det ", Subscript["\[Rho]", "before"]}]},
     PlotLabel -> "every reading", GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.8], Dashed], AspectRatio -> 1, ImageSize -> 250],
    Placed[PointLegend[ColorData[97] /@ Range[3], Row[{"ϑ = ", #}] & /@ {0, "π/4", "π/2"}, LegendMarkers -> {{"\[FilledCircle]", 8}, {"\[EmptySquare]", 9}, {"\[Times]", 9}}, LegendLayout -> "Row"], Below]]];
bayesNoisePanel = With[{runs = BlockRandom[SeedRandom[7]; Table[bayesMixedness[First[#]] & /@ bayesRun[d, π/4], {d, {2, 8}}, {5}]]}, Legended[Show[
     MapThread[ListLogPlot[#1, Joined -> True, DataRange -> {0, 20}, PlotStyle -> Directive[#2, AbsoluteThickness[1.5]]] &, {runs, ColorData[97] /@ {4, 5}}],
     PlotRange -> All, Frame -> True, FrameLabel -> {"reading number", Row[{"1 \[Minus] ", Superscript["r", 2]}]}, PlotLabel -> "five runs each, ϑ = π/4", GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.8], Dashed], AspectRatio -> 1, ImageSize -> 250],
    Placed[LineLegend[ColorData[97] /@ {4, 5}, {"D = 2", "D = 8"}, LegendLayout -> "Row"], Below]]];
Grid[{{bayesLawPanel, bayesNoisePanel}}, Alignment -> Top, Spacings -> 3]
```

Every Kraus operator has unit determinant, for every reading and every $\vartheta$, so each update multiplies $\det\rho$, and with it the mixedness, by $1/w^2$: every reading lands on the diagonal, the unlikely ones that raise the mixedness (above 1) as well as the likely ones that lower it. At $D=2$ the mixedness falls by orders of magnitude along every run. At $D=8$ one reading carries little information, and twenty readings purify the state only partly.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Born's rule as a martingale: runs collapse to the poles with probability $(1\pm z_0)/2$

A qubit, Rabi-driven at frequency $\Omega$, starts in the pure state with $z=z_0$, and a perfect detector measures $\hat\sigma_z$ continuously at strength $k$. Without a drive, each run ends at a pole; with what probability does it end at $z=+1$?

With $\hbar=1$ and $\hat H=\frac{\Omega}{2}\hat\sigma_x$, the $z$ component of the conditioned state obeys the Itô equation $dz=\Omega y\,dt+2\sqrt{k}\,(1-z^2)\,dW$, and the detector records $dY=2\sqrt k\,z\,dt+dW$. In each step the record multiplies the amplitudes of $|0\rangle$ and $|1\rangle$ by $e^{\pm\sqrt k\,dY}$ and the drive rotates them.

The record is sampled as 400 runs for each start. The left panel takes seven starting values $z_0$ without a drive and plots the fraction of runs that end above $z=0$, with its standard error, against $(1+z_0)/2$; the right panel follows four runs and the mean of all 400 for the chosen start and drive. Time is in units of $1/k$:

```wl
bornRunsZ[Ω_, z0_, dt_ : 0.005] := With[{u = MatrixExp[-I Ω dt/2 PauliMatrix[1]]},
   Transpose[(Abs[#]^2 . {1, -1}) & /@ FoldList[
     Function[{amp, dw}, Normalize /@ ((amp Exp[Outer[Times, 2 (Abs[amp]^2 . {1, -1}) dt + dw, {1, -1}]]) . u)],
     ConstantArray[N[Sqrt[{1 + z0, 1 - z0}/2]], 400], RandomVariate[NormalDistribution[0, Sqrt[dt]], {800, 400}]]]];
bornStarts = {-0.5, 0.2, 0.8}; bornDrives = {0, 1};
bornFractions = BlockRandom[SeedRandom[7]; Function[z0, With[{f = Mean[UnitStep[bornRunsZ[0, z0][[All, -1]]]]}, {z0, Around[f, Sqrt[f (1 - f)/400]]}]] /@ {-0.8, -0.5, -0.2, 0, 0.2, 0.5, 0.8}];
bornLawPanel[z0_] := Legended[Show[
     Plot[(1 + s)/2, {s, -1, 1}, PlotStyle -> Directive[Red, AbsoluteThickness[2]]],
     ListPlot[bornFractions, PlotMarkers -> {"\[FilledCircle]", 8}, PlotStyle -> ColorData[97][1]],
     PlotRange -> {{-1, 1}, {0, 1}}, GridLines -> {{z0}, None}, GridLinesStyle -> Directive[Gray, Dashed], Frame -> True,
     FrameLabel -> {Subscript["z", 0], "fraction ending at +1"}, PlotLabel -> "no drive", AspectRatio -> 1, ImageSize -> 250],
    Placed[Column[{PointLegend[{ColorData[97][1]}, {"fraction of 400 runs"}, LegendMarkers -> {"\[FilledCircle]", 8}],
       LineLegend[{Directive[Red, AbsoluteThickness[2]]}, {Row[{"(1 + ", Subscript["z", 0], ")/2"}]}]}], Below]];
bornRunStyle = Directive[GrayLevel[0.6], Opacity[0.7], AbsoluteThickness[1]];
bornRunsPanel[{Ω_, z0_}] := With[{zs = bornRunsZ[Ω, z0]}, Legended[Show[
     ListLinePlot[Take[zs, 4], DataRange -> {0, 4}, PlotStyle -> bornRunStyle],
     ListPlot[Mean[zs][[;; ;; 20]], DataRange -> {0, 4}, PlotMarkers -> {"\[FilledCircle]", 6}, PlotStyle -> ColorData[97][1]],
     PlotRange -> {-1.05, 1.05}, GridLines -> {None, {z0}}, GridLinesStyle -> Directive[Red, Dashed], Frame -> True,
     FrameLabel -> {"k t", Row[{"\[LeftAngleBracket]", Subscript["\[Sigma]", "z"], "\[RightAngleBracket]"}]}, AspectRatio -> 1, ImageSize -> 250],
    Placed[Column[{LineLegend[{bornRunStyle}, {"single runs"}], PointLegend[{ColorData[97][1]}, {"mean of 400 runs"}, LegendMarkers -> {"\[FilledCircle]", 6}],
       LineLegend[{Directive[Red, Dashed]}, {Subscript["z", 0]}]}], Below]]];
bornRuns = BlockRandom[SeedRandom[8]; AssociationMap[bornRunsPanel, Tuples[{bornDrives, bornStarts}]]];
bornLaw = AssociationMap[bornLawPanel, bornStarts];
With[{controlNotes = controlNotes, bornLaw = bornLaw, bornRuns = bornRuns, bornStarts = bornStarts},
 Manipulate[Grid[{{bornLaw[bornZ0], bornRuns[{bornOmega, bornZ0}]}}, Alignment -> Top, Spacings -> 3],
  Row[{Column[{Control[{{bornZ0, 0.2, Subscript["z", 0]}, bornStarts, SetterBar}], Control[{{bornOmega, 0, "\[CapitalOmega]/k"}, bornDrives, SetterBar}]}], Spacer[20], Dynamic[controlNotes[{
      {Row[{Subscript["z", 0], " = ", bornZ0}], <|-0.5 -> "Undriven, a quarter of the runs end at z = +1.",
        0.2 -> "Undriven, 60% of the runs end at z = +1.",
        0.8 -> "Undriven, 90% of the runs end at z = +1."|>[bornZ0]},
      {Row[{"Ω/k = ", bornOmega}], <|0 -> "No drive: the mean stays at z₀ and every run settles on a pole.",
        1 -> "Drive: the mean leaves z₀ and runs keep jumping."|>[bornOmega]}}]]}]]]
```

Without a drive the drift of $z$ is zero: every run heads for a pole while the mean stays on $z_0$. A bounded process with constant mean that ends at $\pm1$ must end at $+1$ with probability $(1+z_0)/2$, and the fraction of runs ending above zero matches it within its standard error. A drive adds the drift $\Omega y$: the mean leaves $z_0$ and the runs keep jumping instead of settling.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A trapped particle watched continuously: squeezing below the zero-point

A particle of mass $m$ in a harmonic trap of frequency $\omega$ has its position measured continuously at rate $\lambda$ by a detector that catches a fraction $\eta$ of the signal. Can watching make it narrower in position than its ground state?

With $\hat H=\frac{\hat p^2}{2m}+\frac{m\omega^2\hat x^2}{2}$ and $\mathcal D[\hat x]\rho=\hat x\rho\hat x-\frac12\{\hat x^2,\rho\}$, the state conditioned on the record obeys

$$
d\rho=-\frac{i}{\hbar}[\hat H,\rho]\,dt+\lambda\,\mathcal D[\hat x]\rho\,dt+\sqrt{\eta\lambda}\left(\hat x\rho+\rho\hat x-2\langle\hat x\rangle\rho\right)dW .
$$

A Gaussian state stays Gaussian, and its covariances $\Sigma_x$, $C$, $\Sigma_p$ obey a Riccati equation with no noise in it:

$$
\dot\Sigma_x=\frac{2C}{m}-4\eta\lambda\Sigma_x^2,\qquad \dot C=\frac{\Sigma_p}{m}-m\omega^2\Sigma_x-4\eta\lambda\Sigma_xC,\qquad \dot\Sigma_p=-2m\omega^2C+\lambda\hbar^2-4\eta\lambda C^2 .
$$

The steady state is in closed form, keeping the root proved positive, and so is the squeezing condition; the curves integrate the flow from the ground state, dashed lines are the closed form, $\Sigma_x$ is in units of the zero-point variance $\hbar/(2m\omega)$, the strength is $\mu=2\hbar\lambda/(m\omega^2)$ and time is in units of $1/\omega$:

```wl
trapRiccati = {2 cxp/m - 4 η λ vx^2, vp/m - m ω^2 vx - 4 η λ vx cxp, -2 m ω^2 cxp + λ ℏ^2 - 4 η λ cxp^2};
trapDomain = m > 0 && λ > 0 && ω > 0 && ℏ > 0 && 0 < η <= 1;
trapSteady = SelectFirst[SolveValues[Thread[trapRiccati == 0], {vx, cxp, vp}],
    Resolve[ForAll[{m, λ, ω, ℏ, η}, trapDomain, (#[[1]] | #[[3]]) ∈ Reals && #[[1]] > 0 && #[[3]] > 0], Reals] &];
trapRatio = FullSimplify[trapSteady[[1]]/(ℏ/(2 m ω)) /. λ -> μ m ω^2/(2 ℏ), m > 0 && μ > 0 && ω > 0 && ℏ > 0 && 0 < η <= 1];
trapFlow[η0_, μ0_] := NDSolveValue[{Thread[{vxT'[t], cT'[t], vpT'[t]} == (trapRiccati /.
       {vx -> vxT[t], cxp -> cT[t], vp -> vpT[t], m -> 1, ω -> 1, ℏ -> 1, λ -> μ0/2, η -> η0})],
     vxT[0] == 1/2, cT[0] == 0, vpT[0] == 1/2}, vxT, {t, 0, 20}];
trapPanel[η0_] := Show[
    Plot[Evaluate[2 trapFlow[η0, #][t] & /@ {1/2, 5, 50}], {t, 0, 20}, PlotRange -> All, PlotLegends -> (Row[{"μ = ", #}] & /@ {1/2, 5, 50})],
    Plot[Evaluate[trapRatio /. {η -> η0, μ -> #} & /@ {1/2, 5, 50}], {t, 0, 20}, PlotStyle -> Dashed],
    PlotRange -> {0, 2.5}, Axes -> False, Frame -> True, GridLines -> {None, {1}}, FrameLabel -> {"ω t", "Σx / zero-point variance"},
    PlotLabel -> Row[{"η = ", η0, ",   squeezed for ", Reduce[trapRatio < 1 && μ > 0 /. η -> η0, μ, Reals]}], ImageSize -> 300];
trapPanels = trapPanel /@ {1, 1/2, 1/5};
Legended[PlotGrid[{First /@ trapPanels}, ImageSize -> 900], legendBelow[Last[First[trapPanels]]]]
```

A perfect detector squeezes the position below the zero-point at every strength. An imperfect one squeezes only above a threshold strength that grows as $\eta$ falls; below it, watching leaves the particle wider than its ground state.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The quantum Kalman filter: five numbers against a wavefunction

A particle of mass $m$ sits in the potential $V(x)=\frac12m\omega^2x^2+\epsilon x^4$, and a perfect detector reads its position continuously at rate $\lambda$. Can five numbers, updated from the readings alone, follow the mean position that the full conditional wavefunction carries?

In a step $dt$ the detector returns a reading $\bar x$, distributed as $|\psi(x)|^2$ blurred by a Gaussian of variance $\frac{1}{4\lambda\,dt}$. Bayes' rule updates the wavefunction, and the Hamiltonian $\hat H=\hat p^2/2m+V(\hat x)$ moves it ($\hbar=1$):

$$
\psi\;\to\;e^{-i\hat H\,dt}\,\frac{e^{-\lambda dt\,(\hat x-\bar x)^2}\psi}{\lVert e^{-\lambda dt\,(\hat x-\bar x)^2}\psi\rVert}.
$$

The Kalman filter assumes a Gaussian state in the harmonic trap, $\epsilon=0$, and carries only its means and covariances, corrected by the innovation $\bar x-\langle\hat x\rangle$, the reading minus the predicted mean:

$$
d\langle\hat x\rangle=\frac{\langle\hat p\rangle}{m}dt+4\lambda\Sigma_x(\bar x-\langle\hat x\rangle)dt,\qquad d\langle\hat p\rangle=-m\omega^2\langle\hat x\rangle dt+4\lambda C(\bar x-\langle\hat x\rangle)dt,
$$
and its covariances $\Sigma_x$, $C$, $\Sigma_p$ obey the Riccati equations of the trapped-particle slide at $\eta=1$, with $\hbar=1$.

The wavefunction runs on 256 grid points with a split-operator step, from a coherent state displaced to $x=3$, and the filter receives the same readings. Lengths are in units of $\sqrt{\hbar/(m\omega)}$, time in $1/\omega$, the strength is $\mu=2\hbar\lambda/(m\omega^2)$ and $\epsilon$ is in units of $m^2\omega^3/\hbar$:

```wl
kalmanX = 24. Range[-128, 127]/256; kalmanP = 2 Pi RotateLeft[Range[-128, 127], 128]/24.; kalmanDt = 0.002;
kalmanGrid[μ_, ε_] := With[{λ0 = μ/2, half = Exp[-I (kalmanX^2/2 + ε kalmanX^4) kalmanDt/2], kin = Exp[-I kalmanP^2 kalmanDt/2]},
   Reap[NestList[With[{xb = RandomChoice[Abs[#]^2 -> kalmanX] + RandomVariate[NormalDistribution[0, 1/Sqrt[4 λ0 kalmanDt]]]},
       half InverseFourier[kin Fourier[half Normalize[Exp[-λ0 kalmanDt (kalmanX - Sow[xb])^2] #]]]] &, Normalize[Exp[-(kalmanX - 3)^2/2]], 5000]]];
kalmanFilter[μ_, readings_] := With[{λ0 = μ/2}, FoldList[Function[{v, xb}, v /. {mx_, mp_, vx_, c_, vp_} :> With[{g = 4 λ0 (xb - mx) kalmanDt},
       {mx, mp, vx, c, vp} + {mp kalmanDt + g vx, -mx kalmanDt + g c, (2 c - 4 λ0 vx^2) kalmanDt, (vp - vx - 4 λ0 vx c) kalmanDt, (-2 c + λ0 - 4 λ0 c^2) kalmanDt}]],
     {3., 0., 0.5, 0., 0.5}, readings][[All, 1]]];
kalmanPanel[μ_, ε_] := With[{run = BlockRandom[SeedRandom[7]; kalmanGrid[μ, ε]]},
    ListLinePlot[{Abs[#]^2 . kalmanX & /@ First[run], kalmanFilter[μ, run[[2, 1]]]}, DataRange -> {0, 10}, PlotStyle -> {Automatic, Dashed},
     PlotRange -> All, Frame -> True, FrameLabel -> {"ω t", "⟨x⟩"}, PlotLabel -> Row[{"μ = ", μ, ",   ε = ", ε}], ImageSize -> 300,
     PlotLegends -> {"wavefunction, 256 amplitudes", "Kalman filter, 5 numbers"}]];
kalmanPanels = Outer[kalmanPanel, {1, 10}, {0, 0.01, 0.05}];
Legended[PlotGrid[Map[First, kalmanPanels, {2}], ImageSize -> 800], legendBelow[Last[kalmanPanels[[1, 1]]]]]
```

In the harmonic trap the filter lies on the wavefunction's mean at both strengths: the conditional state stays Gaussian, so the 256 amplitudes carry nothing the five numbers miss. A quartic term makes the state non-Gaussian and the filter's harmonic model wrong. It drifts away under gentle watching. Under strong watching each reading pulls it back, and it falls visibly behind the faster true oscillation only at the larger $\epsilon$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A watched Gaussian: the center wanders, the widths do not

A particle of mass $m$ in a harmonic trap of frequency $\omega$ is watched in position at rate $\lambda$ by a detector of efficiency $\eta$, and its conditional state is a Gaussian with means $\langle\hat x\rangle,\langle\hat p\rangle$, variances $\Sigma_x,\Sigma_p$ and covariance $C$. Every run moves the packet's center at random. Do the widths of a watched Gaussian wander too?

With $\hat H=\frac{\hat p^2}{2m}+\frac{m\omega^2\hat x^2}{2}$ and $[\hat x,\hat p]=i\hbar$, the conditional mean of any observable $\hat O$ obeys

$$
d\langle\hat O\rangle=\left\langle \frac{i}{\hbar}[\hat H,\hat O]-\frac{\lambda}{2}\left[\hat x,[\hat x,\hat O]\right]\right\rangle dt+\sqrt{\eta\lambda}\,\left\langle\{\hat x-\langle\hat x\rangle,\hat O\}\right\rangle\,dW,
$$

and the second moments pick up the Itô correction, e.g. $d\Sigma_x=d\langle\hat x^2\rangle-2\langle\hat x\rangle d\langle\hat x\rangle-(d\langle\hat x\rangle)^2$. The Gaussian has the ordered generating function $\langle e^{\alpha\hat x}e^{\beta\hat p}\rangle=\exp\!\left(\alpha\langle\hat x\rangle+\beta\langle\hat p\rangle+\frac12(\alpha^2\Sigma_x+2\alpha\beta C+\beta^2\Sigma_p)+\frac{i\hbar}{2}\alpha\beta\right)$, and its purity is $\hbar/(2\sqrt{\Sigma_x\Sigma_p-C^2})$.

Ordering every product with $x$ to the left of $p$ and reading each ordered monomial off the generating function gives the drift and noise of the five numbers for general parameters, and the purity of every steady state of the drift:

```wl
xpAlgebra = NonCommutativeAlgebra[<|"Generators" -> {{xo, po}}, "CommutationRelations" -> {po ** xo - xo ** po + I ℏ}|>];
gaussMean[o_] := Block[{α, β}, With[{mgf = Exp[α mx + β mp + (α^2 Σx + 2 α β Cxp + β^2 Σp)/2 + I ℏ α β/2],
     q = NonCommutativeExpand[o, xpAlgebra] /. {GeneralizedPower[NonCommutativeMultiply, g_, k_] :> g^k, NonCommutativeMultiply -> Times}},
    Total[(#2 D[mgf, {α, #1[[1]]}, {β, #1[[2]]}] /. {α -> 0, β -> 0}) & @@@ CoefficientRules[q, {xo, po}]]]];
gaussDrift[o_] := gaussMean[I/ℏ Commutator[po ** po/(2 m) + m ω^2 xo ** xo/2, o] - λ/2 Commutator[xo, Commutator[xo, o]]];
gaussNoise[o_] := Sqrt[η λ] (gaussMean[Anticommutator[xo, o]] - 2 mx gaussMean[o]);
gaussCov[{a_, ma_}, {b_, mb_}] := With[{ab = (a ** b + b ** a)/2},
   {gaussDrift[ab] - ma gaussDrift[b] - mb gaussDrift[a] - gaussNoise[a] gaussNoise[b], gaussNoise[ab] - ma gaussNoise[b] - mb gaussNoise[a]}];
gaussEqs = Simplify[Join[{gaussDrift[#], gaussNoise[#]} & /@ {xo, po}, gaussCov @@@ {{{xo, mx}, {xo, mx}}, {{xo, mx}, {po, mp}}, {{po, mp}, {po, mp}}}]];
gaussShow = {mx -> AngleBracket["x"], mp -> AngleBracket["p"], Σx -> Subscript["Σ", "x"], Σp -> Subscript["Σ", "p"], Cxp -> "C"};
gaussSteadyPurity = Union[FullSimplify[ℏ/(2 Sqrt[Σx Σp - Cxp^2]) /. Thread[{Σx, Cxp, Σp} -> #], m > 0 && ω > 0 && λ > 0 && ℏ > 0 && 0 < η <= 1] & /@
    SolveValues[Thread[gaussEqs[[3 ;;, 1]] == 0], {Σx, Cxp, Σp}]];
Style[Column[{Grid[Prepend[MapThread[{TraditionalForm[#1], TraditionalForm[#2 /. gaussShow], TraditionalForm[#3 /. gaussShow]} &,
      {{"⟨x⟩", "⟨p⟩", Subscript["Σ", "x"], "C", Subscript["Σ", "p"]}, gaussEqs[[All, 1]], gaussEqs[[All, 2]]}], {"", "drift (dt)", "noise (dW)"}],
    Frame -> All, Alignment -> Left, Spacings -> {2, 0.8}], Row[{"every steady state of the drift column: purity = ", Row[Riffle[TraditionalForm /@ gaussSteadyPurity, ", "]]}]}, Center],
   14, FontFamily -> "Helvetica"]
```

The two columns define an Itô process, sampled four times per panel from $\langle\hat x\rangle=2$ and three times the zero-point variances, with $\hbar=m=1$, $\mu=2\hbar\lambda/(m\omega^2)=4$, time in units of $1/\omega$ and $\sqrt\eta$ dashed:

```wl
gaussRuns[η0_] := BlockRandom[SeedRandom[4]; RandomFunction[ItoProcess[{gaussEqs[[All, 1]], List /@ gaussEqs[[All, 2]]} /. Thread[{mx, mp, Σx, Cxp, Σp} -> Through[{mx, mp, Σx, Cxp, Σp}[t]]] /.
        {m -> 1, ω -> 1, ℏ -> 1, λ -> 2, η -> η0}, {{mx, mp, Σx, Cxp, Σp}, {2, 0, 3/2, 0, 3/2}}, t], {0., 6., 0.001}, 4]["Paths"]];
gaussPanel[η0_, runs_, {label_, f_, range_, grid_, legend_}] := ListLinePlot[Map[{#[[1]], f[#[[2]]]} &, runs, {2}], PlotRange -> range, PlotStyle -> If[label === "purity", ColorData[97][5], Automatic], Frame -> True, Axes -> False,
    GridLines -> {Automatic, If[grid === None, Automatic, Append[Table[{y, Directive[GrayLevel[0.8], Dashed]}, {y, 0.2, 1, 0.2}], {First[grid], Directive[Gray, Dashed, AbsoluteThickness[1.5]]}]]},
    GridLinesStyle -> Directive[GrayLevel[0.8], Dashed], FrameLabel -> {"ω t", label}, PlotLabel -> Row[{"η = ", η0, ",   μ = 4"}],
    Epilog -> If[legend, Inset[LineLegend[ColorData[97] /@ Range[4], Row[{"run ", #}] & /@ Range[4], LegendMarkerSize -> {12, 8}, LabelStyle -> 9, Spacings -> {0.3, 0.1}, LegendFunction -> (Framed[#, Background -> White, FrameStyle -> GrayLevel[0.8], FrameMargins -> 1] &)], Scaled[{0.02, 0.02}], {Left, Bottom}], {}], ImageSize -> 300];
With[{rows = Transpose[Function[η0, With[{runs = gaussRuns[η0]}, gaussPanel[η0, runs, #] & /@
       {{"⟨x⟩", First, All, None, η0 == 1/5}, {"purity", 1/(2 Sqrt[#[[3]] #[[5]] - #[[4]]^2]) &, {0, 1.05}, {Sqrt[η0]}, False}}]] /@ {1/5, 1}]},
  Column[{PlotGrid[{First[rows]}, ImageSize -> 650], PlotGrid[{Show[#, AspectRatio -> 1/2] & /@ Last[rows]}, ImageSize -> 650]}, Spacings -> 0]]
```

The noise of all three widths is zero for every parameter: the four runs put the packet in four places, so the means fan out, but they give it the same widths at the same time, and the purity curves fall on one line. The widths obey the Riccati equation in the drift column, where the efficiency scales the information terms $\eta\lambda$ but not the heating $\lambda\hbar^2$, and every steady state of that equation has purity $\sqrt\eta$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Continuous syndrome tracking: four numbers are the whole quantum answer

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


#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Markovian feedback that protects the code space, and what the detector costs

Three qubits carry the bit-flip code, $|0_L\rangle=|000\rangle$, $|1_L\rangle=|111\rangle$, and each qubit flips at rate $\gamma$ through the channel $\hat c_i=\sqrt\gamma X_i$. Each channel is monitored by homodyne detection of efficiency $\eta$, and its current $I_i$ drives the qubits at once through the Hamiltonian $I_i\hat F_i$, with $\hat F_i=i\sqrt\gamma\,{}[\hat\Pi_\mathrm{code},X_i]$ and $\hat\Pi_\mathrm{code}=|000\rangle\langle000|+|111\rangle\langle111|$. How well does this loop hold an encoded state?

With $\hbar=1$ and $\mathcal D[\hat c]\rho=\hat c\rho\hat c^\dagger-\frac12\{\hat c^\dagger\hat c,\rho\}$, the Wiseman-Milburn feedback master equation is

$$
\dot\rho=-\frac{i}{2}\sum_{i=1}^3\left[\hat c_i^\dagger\hat F_i+\hat F_i\hat c_i,\rho\right]+\sum_{i=1}^3\mathcal D[\hat c_i-i\hat F_i]\rho+\frac{1-\eta}{\eta}\sum_{i=1}^3\mathcal D[\hat F_i]\rho .
$$

The raw current is fed back as it arrives, with no filtering, no estimate of the state and no delay, which is what keeps this equation closed in $\rho$; the part of the current that is detector noise reaches the qubits too, as the last term. The two identities $\hat c_i\hat F_i+\hat F_i\hat c_i=0$, which removes the Hamiltonian term, and $(\hat c_i-i\hat F_i)\hat\Pi_\mathrm{code}=0$ both hold exactly. The master equation evolves from $|0_L\rangle$ and from $|+_L\rangle=(|000\rangle+|111\rangle)/\sqrt2$, with $\mathcal D[\hat c_i]$ alone as the case without feedback; time is in units of $1/\gamma$:

```wl
fbFlips = Normal[QuantumOperator[#]["Matrix"]] & /@ {"XII", "IXI", "IIX"};
fbCode = DiagonalMatrix[UnitVector[8, 1] + UnitVector[8, 8]];
fbF = I (fbCode . # - # . fbCode) & /@ fbFlips;
fbChecks = {Max[Abs[MapThread[#1 . #2 + #2 . #1 &, {fbFlips, fbF}]]], Max[Abs[(# . fbCode) & /@ (fbFlips - I fbF)]]};
fbRho[ops_, rates_, ψ_] := Normal[QuantumEvolve[QuantumOperator[ConstantArray[0, {8, 8}]], QuantumOperator /@ ops -> rates, QuantumState[ψ], {t, 0, 2}]["DensityMatrix"]];
fbEtas = {1, 1/2, 1/10, 1/50};
fbStarts = {{Row[{"|", Subscript["0", "L"], "⟩"}], UnitVector[8, 1]}, {Row[{"|", Subscript["+", "L"], "⟩"}], (UnitVector[8, 1] + UnitVector[8, 8])/Sqrt[2]}};
fbCurves[ψ_] := Append[Function[η, fbRho[Join[fbFlips - I fbF, fbF], Join[{1, 1, 1}, ConstantArray[(1 - η)/η, 3]], ψ]] /@ fbEtas, fbRho[fbFlips, {1, 1, 1}, ψ]];
fbObs = {{Re[Tr[fbCode . #1]] &, "code-space population"}, {Re[Conjugate[#2] . #1 . #2] &, "fidelity with the start"}};
fbPanel[{name_, ψ_}, ρs_, {obs_, label_}] := With[{tag = Style[Row[{"start ", name}], 13, FontFamily -> "Helvetica"]},
   Plot[Evaluate[obs[#, ψ] & /@ ρs], {t, 0, 2}, PlotRange -> {0, 1.2}, AspectRatio -> 1/2, Frame -> True, FrameLabel -> {"γ t", label},
    FrameTicks -> {{Range[0, 1, 0.2], None}, {Automatic, None}}, GridLines -> {Automatic, Range[0, 1, 0.2]}, GridLinesStyle -> Directive[GrayLevel[0.8], Dashed],
    Epilog -> Inset[tag, Scaled[{0.97, 0.96}], {Right, Top}], PlotStyle -> {Automatic, Automatic, Automatic, Automatic, AbsoluteThickness[3.5]},
    PlotLegends -> Append[Row[{"η = ", #}] & /@ fbEtas, "no feedback"], ImageSize -> 340]];
fbPanels = Function[start, With[{ρs = fbCurves[Last[start]]}, fbPanel[start, ρs, #] & /@ fbObs]] /@ fbStarts;
Labeled[Legended[PlotGrid[Transpose[Map[First, fbPanels, {2}]], ImageSize -> 760], legendBelow[Last[fbPanels[[1, 1]]]]],
  Style[Row[{Subscript["c", "i"], Subscript["F", "i"], " + ", Subscript["F", "i"], Subscript["c", "i"], " = ", fbChecks[[1]], "   and   (",
     Subscript["c", "i"], " - i ", Subscript["F", "i"], ")", Subscript["Π", "code"], " = ", fbChecks[[2]], "   for each qubit i = 1, 2, 3"}], 14, FontFamily -> "Helvetica"], Top]
```

At $\eta=1$ the two identities make every encoded state a fixed point, for $|0_L\rangle$ and $|+_L\rangle$ alike. Below unit efficiency the $\mathcal D[\hat F_i]$ term feeds detector noise back onto the qubits: the plateau falls with $\eta$, and at low efficiency, with this feedback strength, the loop empties the code space faster than no feedback. From $|0_L\rangle$ the fidelity falls below the code-space population while from $|+_L\rangle$ the two agree: the noisy loop also flips $|0_L\rangle$ into $|1_L\rangle$, which no stabilizer sees.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Syndrome populations of a repetition code: a closed equation from a general state

Three qubits carry the bit-flip code with stabilizers $\hat S_1=Z_1Z_2$ and $\hat S_2=Z_2Z_3$, each qubit flips at rate $\gamma$, and a field may drive the first qubit through $\hat H=\Omega X_1$. The four syndrome sectors, with projectors $\hat\Pi_s=\frac14(1+s_1\hat S_1)(1+s_2\hat S_2)$, have populations $p_s=\mathrm{Tr}[\hat\Pi_s\rho]$. Do these four numbers obey a closed equation of their own?

With $\hbar=1$, the three-qubit state obeys the Lindblad equation

$$
\dot\rho=-i\,\Omega\,{}[X_1,\rho]+\gamma\sum_{k=1}^3\left(X_k\rho X_k-\rho\right).
$$

Since $\dot p_s=\mathrm{Tr}[\mathcal L^\dagger(\hat\Pi_s)\rho]$ with $\mathcal L^\dagger$ the adjoint generator, the populations obey a closed equation $\dot p=\gamma Ap$ for every $\rho$ exactly when each $\mathcal L^\dagger(\hat\Pi_s)$ is a combination $\gamma\sum_{s'}A_{ss'}\hat\Pi_{s'}$ of the projectors.

Applying the flip part of $\mathcal L^\dagger$ to the four projectors gives $A$; the full equation evolves from $|000\rangle$ and from a superposition of two sectors (solid), against $p(t)=e^{\gamma At}p(0)$ from the flip term alone (dashed), with time in units of $1/\gamma$:

```wl
synOp[o_, k_] := KroneckerProduct @@ ReplacePart[ConstantArray[IdentityMatrix[2], 3], k -> o];
synStabs = Normal[QuantumOperator[#]["Matrix"]] & /@ {"ZZI", "IZZ"};
synProj = (IdentityMatrix[8] + #[[1]] synStabs[[1]]) . (IdentityMatrix[8] + #[[2]] synStabs[[2]])/4 & /@ {{1, 1}, {-1, 1}, {-1, -1}, {1, -1}};
synAdj[gen_] := gen /@ synProj;
synFlipAdj = synAdj[Sum[synOp[PauliMatrix[1], k] . # . synOp[PauliMatrix[1], k] - #, {k, 3}] &];
synFlipA = Outer[Tr[#1 . #2]/2 &, synFlipAdj, synProj, 1];
synPanel[{name_, ψ0_}, Ω_] := With[{ρt = Normal[QuantumEvolve[QuantumOperator[Ω synOp[PauliMatrix[1], 1]],
       QuantumOperator[synOp[PauliMatrix[1], #]] & /@ Range[3] -> {1, 1, 1}, QuantumState[ψ0], {t, 0, 1.5}]["DensityMatrix"]]},
   Show[Plot[Evaluate[Re[Tr[# . ρt]] & /@ Take[synProj, 3]], {t, 0, 1.5}, PlotRange -> All,
     PlotLegends -> {Row[{"(", Subscript["S", 1], ", ", Subscript["S", 2], ") = (1, 1)"}], Row[{"(", Subscript["S", 1], ", ", Subscript["S", 2], ") = (\[Minus]1, 1)"}], Row[{"(", Subscript["S", 1], ", ", Subscript["S", 2], ") = (\[Minus]1, \[Minus]1) and (1, \[Minus]1): equal by symmetry"}]}],
    Plot[Evaluate[Take[MatrixExp[synFlipA t] . (Re[Conjugate[ψ0] . # . ψ0] & /@ synProj), 3]], {t, 0, 1.5}, PlotStyle -> Dashed, PlotRange -> All],
    PlotRange -> {0, 1}, Axes -> False, Frame -> True, FrameLabel -> {"γ t", "sector population"},
    GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.8], Dashed],
    Epilog -> Inset[Framed[Style[Row[{"start ", name, ",  Ω/γ = ", Ω}], 10], Background -> White, FrameStyle -> GrayLevel[0.8], FrameMargins -> 2], Scaled[{0.97, 0.97}], {Right, Top}], ImageSize -> 300]];
synPanels = Outer[synPanel, {{TraditionalForm[Ket[{"000"}]], UnitVector[8, 1]}, {TraditionalForm[HoldForm[Divide[Ket[{"000"}] + I Ket[{"100"}], Sqrt[2]]]], (UnitVector[8, 1] + I UnitVector[8, 5])/Sqrt[2]}}, {0, 1, 4}, 1];
Legended[PlotGrid[Map[First, synPanels, {2}], ImageSize -> 900], legendBelow[Column[{Last[synPanels[[1, 1]]], LineLegend[{Directive[Gray, Dashed]}, {"closed equation from the flip term alone"}]}]]]
```

The flip term closes with no remainder, $\dot p_s=\gamma\left(\sum_{s'}p_{s'}-4p_s\right)=\gamma(1-4p_s)$, so every sector relaxes to $1/4$ at rate $4\gamma$ whatever coherences the start carries. The drive term has no closed equation: $i[X_1,\hat\Pi_s]$ is orthogonal to every projector yet nonzero, so it reads the coherences between sectors, and once $\Omega\neq0$ the full evolution leaves the dashed curves, soonest from the superposition.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A parametric oscillator as a Langevin process in phase space

A single cavity mode leaks light through its mirror, while a pump splits each pump photon into a pair of cavity photons. Is the quantum master equation of this cavity exactly a classical diffusion equation in phase space, and if so, is its steady state the long-time distribution of one classical random walk?

With $\hbar=1$, cavity frequency $\omega_c$, pump frequency $2\omega_p$ and pair-creation strength $\varepsilon$, the Hamiltonian is $\hat H=\omega_c\,\hat a^\dagger\hat a+\frac{i\varepsilon}{2}(\hat a^{\dagger2}e^{-2i\omega_pt}-\hat a^2e^{2i\omega_pt})$, and in the frame rotating at $\omega_p$ it becomes

$$
\hat H=\Delta\,\hat a^\dagger\hat a+\frac{i\varepsilon}{2}\left(\hat a^{\dagger2}-\hat a^2\right),\qquad \Delta=\omega_c-\omega_p,
$$

and the loss of photons at rate $\kappa$ enters the master equation $d_t\rho=\mathcal L\rho=-i[\hat H,\rho]+\kappa\,\mathcal D[\hat a]\rho$. With the quadratures $\hat x=(\hat a+\hat a^\dagger)/\sqrt2$ and $\hat p=(\hat a-\hat a^\dagger)/i\sqrt2$, the state is equally described by its Wigner function on the phase-space point $\mathbf q=\begin{pmatrix}x\\p\end{pmatrix}$, $\mathcal W(\mathbf q,t)=\frac1{2\pi}\int dy\,e^{ipy}\,\langle x-\tfrac y2|\rho(t)|x+\tfrac y2\rangle$, where $|x\rangle$ are the eigenstates of $\hat x$. Because $\mathcal W$ fixes $\rho$ and is linear in it, the master equation fixes $\partial_t\mathcal W$ as a linear operation on $\mathcal W$. On $\mathcal W$, each ladder operator applied to $\rho$ becomes a coordinate plus one first derivative:

$$
\hat a\rho\to\tfrac1{\sqrt2}\left(x+ip+\tfrac12(\partial_x+i\partial_p)\right)\mathcal W,\qquad \rho\hat a\to\tfrac1{\sqrt2}\left(x+ip-\tfrac12(\partial_x+i\partial_p)\right)\mathcal W,
$$

$$
\hat a^\dagger\rho\to\tfrac1{\sqrt2}\left(x-ip-\tfrac12(\partial_x-i\partial_p)\right)\mathcal W,\qquad \rho\hat a^\dagger\to\tfrac1{\sqrt2}\left(x-ip+\tfrac12(\partial_x-i\partial_p)\right)\mathcal W.
$$

Each term of $\mathcal L\rho$ applies at most two of them, so $\partial_t\mathcal W$ is exactly a second-order differential operator,

$$
\partial_t\mathcal W=\sum_{j+k\le2}c_{jk}(x,p)\,\partial_x^j\partial_p^k\mathcal W,
$$

the form of a Fokker-Planck equation, in which $\mathcal W$ is carried along by a drift and spread by a diffusion. The same integral with $\rho/2\pi$ replaced by any operator gives that operator's Weyl symbol, its phase-space function, so $\mathcal W$ is the Weyl symbol of $\rho/2\pi$, and the rules hold for the Weyl symbol of any operator. So the six coefficients follow from the six test operators $\hat a^{\dagger m}\hat a^n$ with $m+n\le2$: the Weyl symbol of $\mathcal L$ applied to each must equal this operator applied to its Weyl symbol. Those that are not zero, exact and with $\varepsilon$, $\Delta$ and $\kappa$ symbolic, are:

```wl
(* one mode: its ladder operators and the Hamiltonian in the rotating frame *)
opoVars = FieldVariables[];
{opoAd, opoA} = Flatten[opoVars];
opoH = Δ opoAd ** opoA + I ε/2 (opoAd ** opoAd - opoA ** opoA);
(* the right-hand side of the master equation *)
opoL[ρ_] := -I Commutator[opoH, ρ] + κ (opoA ** ρ ** opoAd - Anticommutator[opoAd ** opoA, ρ]/2);
(* the Weyl symbol of an operator, with α = (x + i p)/√2 *)
opoW[o_] := Expand[SOrderedSymbol[BosonicNormalOrder[o, opoVars], opoVars, α, 0] /. {Conjugate[α] -> (x - I p)/Sqrt[2], α -> (x + I p)/Sqrt[2]}];
(* the most general second-order linear differential operator: c[j, k] multiplies ∂x^j ∂p^k *)
opoCs = Flatten[Table[c[j, k], {j, 0, 2}, {k, 0, 2 - j}]];
opoGen[w_] := Total[MapThread[#1 D[w, {x, #2[[1]]}, {p, #2[[2]]}] &, {opoCs, List @@@ opoCs}]];
(* test operators: every a†^m a^n with m + n <= deg *)
opoTests[deg_] := Flatten[Table[GeneralizedPower[NonCommutativeMultiply, opoAd, m] ** GeneralizedPower[NonCommutativeMultiply, opoA, n], {m, 0, deg}, {n, 0, deg - m}]] /. GeneralizedPower[_, _, 0] -> 1;
(* the c[j, k] for which the Weyl symbol of L[O] is the operator applied to that of O, for every test operator *)
opoCsol = First @ Solve[(opoW[opoL[#]] == opoGen[opoW[#]]) & /@ opoTests[2], opoCs];
(* the coefficients that are not zero *)
Select[AssociationThread[Subscript["c", StringJoin[ToString /@ List @@ #]] & /@ opoCs, Simplify[opoCs /. opoCsol]], # =!= 0 &]
```

The first-order coefficients are linear in $\mathbf q$ and the second-order ones constant, so the drift is a fixed matrix $A$ times $\mathbf q$ and the diffusion a constant symmetric matrix $B$:

$$
\partial_t\mathcal W=-\nabla\cdot\left(A\mathbf q\,\mathcal W\right)+\tfrac12\,\nabla\cdot\left(B\,\nabla \mathcal W\right),\qquad \nabla=\begin{pmatrix}\partial_x\\\partial_p\end{pmatrix},
$$

$A$ and $B$, read off the coefficients:

```wl
(* A from the first-order coefficients, (c10, c01) = -A.q; B from the second-order ones *)
opoDrift = -D[{c[1, 0], c[0, 1]} /. opoCsol, {{x, p}}];
opoDiffusion = {{2 c[2, 0], c[1, 1]}, {c[1, 1], 2 c[0, 2]}} /. opoCsol;
(* the derived Wigner equation: ∂t𝒲 = opoDtW[𝒲] *)
opoDtW[w_] := opoGen[w] /. opoCsol;
<|"drift A" -> MatrixForm[opoDrift], "diffusion B" -> MatrixForm[opoDiffusion]|>
```

A linear drift and a constant diffusion carry a Gaussian into a Gaussian, and when the drift alone carries every point to the origin, every normalized $\mathcal W$ forgets where it started and flows to one and the same Gaussian. So the stationary $\mathcal W$ is unique and Gaussian, $\mathcal W\propto e^{-(\mathbf q-\mathbf m)\cdot M(\mathbf q-\mathbf m)/2}$ with mean $\mathbf m$ and a real symmetric matrix $M$, and putting it into $\partial_t\mathcal W=0$ gives $\mathbf m$ and $M$:

```wl
(* a Gaussian with unknown mean m and symmetric M *)
opoMean = {m1, m2}; opoM = {{m11, m12}, {m12, m22}};
opoGauss = Exp[-({x, p} - opoMean) . opoM . ({x, p} - opoMean)/2];
(* ∂t𝒲 = 0 at every point: every coefficient of the polynomial ∂t𝒲/𝒲 in x and p vanishes *)
opoSS = First @ Solve[Flatten[CoefficientList[Simplify[opoDtW[opoGauss]/opoGauss], {x, p}]] == 0, {m1, m2, m11, m12, m22}];
(* the steady-state M, used below *)
opoMss = Simplify[opoM /. opoSS];
Grid[{{Style["mean m", Bold], TraditionalForm[opoMean /. opoSS]},
  {Style["M", Bold], TraditionalForm[opoMss]}},
 Frame -> All, Alignment -> {Left, Center}, Spacings -> {1, 0.8}]
```

In units of $\kappa$, $\mathcal W_{ss}$ is a Gaussian centred on the origin whose curves of constant height are the ellipses $\mathbf q\cdot M\mathbf q=\text{const}$; along an eigenvector $\mathbf v$ of $M$ its variance is $1/(\mathbf v\cdot M\mathbf v)$, against $1/2$ for the vacuum ($M=2I$ at $\varepsilon=0$). Below: the squeezed variance relative to the vacuum's, the ellipse of $\mathcal W_{ss}$ with its two quadratures at settings inside the region with a steady state, and, beside it, the directions, the variances and the condition for a steady state:

```wl
(* the eigenvectors of M, as unit vectors at the angle φ, and v.M.v along each, the inverse of the variance *)
opoSq = {Sin[φ/2], Cos[φ/2]}; opoAnti = {Cos[φ/2], -Sin[φ/2]};
opoQ = FullSimplify[{opoSq . opoMss . opoSq, opoAnti . opoMss . opoAnti} /. φ -> ArcTan[κ, 2 Δ], κ > 0 && ε >= 0 && Δ ∈ Reals];
opoRegion = Reduce[And @@ Thread[opoQ > 0] && κ > 0 && ε >= 0 && Δ ∈ Reals, ε];
(* at a setting (ε, Δ), the curve where 𝒲ss falls to e^-2 of its peak, q.M.q = 4, drawn small around that point, with the eigenvectors of M out to it *)
opoEllipse[{e_, d_}] := With[{m = N[opoMss /. {ε -> e, Δ -> d, κ -> 1}]}, With[{es = Eigensystem[m]},
   If[Min[First[es]] > 0.4,
    {EdgeForm[Black], FaceForm[White], Polygon[Table[{d, e} + 0.12 MatrixPower[m, -1/2] . {Cos[t], Sin[t]}, {t, 0, 2 π, π/40}]], AbsoluteThickness[1.4],
     MapThread[{If[#1 == Max[First[es]], ColorData[97][1], ColorData[97][4]], Line[{{d, e} - 0.12 #2/Sqrt[#1], {d, e} + 0.12 #2/Sqrt[#1]}]} &, es]}, {}]]];
opoColors = ColorData["BlueGreenYellow"][1 - 1.7 (1 - #)] &;
Grid[{{Show[
    DensityPlot[Evaluate[2/opoQ[[1]] /. κ -> 1], {Δ, -2, 2}, {ε, 0, 2}, RegionFunction -> Function[{Δ, ε}, Evaluate[Last[opoRegion] /. κ -> 1]],
     ColorFunction -> opoColors, ColorFunctionScaling -> False, PlotPoints -> 70, FrameLabel -> {"Δ/κ", "ε/κ"}, AspectRatio -> Automatic, ImageSize -> 300,
     PlotLegends -> BarLegend[{opoColors, {0.5, 1}}, LegendMarkerSize -> 120, LegendLabel -> Placed["squeezed variance / vacuum", Right, Rotate[#, π/2] &]]],
    Plot[Evaluate[Last[Last[opoRegion]] /. κ -> 1], {Δ, -2, 2}, PlotStyle -> Directive[Black, Thick]],
    Graphics[{Text["no steady state", {0, 1.5}], opoEllipse /@ Tuples[{{0.2, 0.5, 0.8, 1.1, 1.4, 1.7}, Range[-1.75, 1.75, 0.5]}]}]],
   Grid[{{Style["quadrature", Bold], Style["direction", Bold], Style["variance", Bold]},
     {Style["squeezed", Bold, ColorData[97][1]], TraditionalForm[MatrixForm[opoSq]], TraditionalForm[1/opoQ[[1]]]},
     {Style["anti-squeezed", Bold, ColorData[97][4]], TraditionalForm[MatrixForm[opoAnti]], TraditionalForm[1/opoQ[[2]]]},
     {Style["angle", Bold], TraditionalForm[HoldForm[tan[φ] == 2 Δ/κ]], SpanFromLeft},
     {Style["steady state", Bold], TraditionalForm[Last[opoRegion]], SpanFromLeft}},
    Frame -> All, Alignment -> {Left, Center}, Spacings -> {0.8, 0.6}]}}, Alignment -> Center, Spacings -> 1.5, ItemSize -> Full]
```

Along the squeezed quadrature the variance is below the vacuum's $1/2$; along the anti-squeezed quadrature it is above. The angle does not contain $\varepsilon$: the pump sets how strongly the state is squeezed, and the detuning $\Delta/\kappa$ alone sets the direction. At $\Delta=0$ the squeezed quadrature is $p$.

To answer the question, read the derived equation classically. It is the equation for the probability distribution of a point $\mathbf q(t)$ that drifts with velocity $A\mathbf q$ and is kicked by a random force, the Langevin equation

$$
d_t\mathbf q=A\mathbf q+\sqrt B\,\boldsymbol\xi(t),\qquad \langle\xi_i(t)\,\xi_j(t')\rangle=\delta_{ij}\,\delta(t-t').
$$

Since $\mathcal W_{ss}$ is positive, it can be that distribution. Follow one walker: one solution of the Langevin equation for one draw of the random force $\boldsymbol\xi(t)$. A single path is not something the cavity does; only the distribution of paths, $\mathcal W$, is physical. By the ergodic theorem, though, the time one long path spends in each region of phase space follows that distribution, so one walker run long enough carries the steady-state $\mathcal W$. One row of buttons picks $\varepsilon/\kappa$, the other $\Delta/\kappa$; some settings lie outside the steady-state region of the plot above. Left: the walker for $\kappa t\le100$. Middle: where it spent $100\le\kappa t\le20\,000$, colored by how often, with the ellipse where the theory $\mathcal W_{ss}$ falls to $e^{-2}$ of its peak and its squeezed and anti-squeezed quadratures. Right: the walker's variances along those two quadratures, averaged over a time $T$, against $T$, with their steady-state values $1/(\mathbf v\cdot M\mathbf v)$, the vacuum value $1/2$, and the spread expected after averaging over $T$, which follows from $A$ and $M$. The walker and every theory curve use the derived $A$, $B$ and $M$, evaluated at each setting:

```wl
(* the derived A, B and steady-state M at a setting (ε, Δ), with rates in units of κ *)
opoAt[expr_, {e_, d_}] := expr /. {ε -> e, Δ -> d, κ -> 1};
opoDriftAt[e_, d_] := opoAt[opoDrift, {e, d}];
opoDiffusionAt = opoDiffusion /. κ -> 1;
(* shared look: walker colors, dashed vacuum, legend swatches *)
opoCS = ColorData[97][1]; opoCA = ColorData[97][4];
opoVac = Directive[Black, AbsoluteThickness[2], AbsoluteDashing[{6, 4}]];
opoCF = Function[u, ColorData["SunsetColors"][1 - 0.88 Clip[u, {0, 1}]]];
opoItem = Function[{g, txt}, Row[{Graphics[g, ImageSize -> {26, 12}, PlotRange -> {{0, 1}, {-0.5, 0.5}}, AspectRatio -> 12/26], " ", txt}]];
(* an eigenvector v of M with eigenvalue μ, through the origin, out to where 𝒲ss falls to e^-2 of its peak *)
opoAxis = Function[{μ, v, c}, With[{e = 2 v/Sqrt[μ]}, {c, Opacity[0.6], AbsoluteThickness[1.2], Line[{-e, e}]}]];
(* one walker for κt = 20 000, sampled every κ h = 0.01. Over one step the Langevin equation moves q to e^(A h).q plus a Gaussian kick
   with covariance Σ, where A.Σ + Σ.Aᵀ = e^(A h).B.e^(Aᵀ h) - B: an exact update with no step-size error, a vector AR process *)
opoWalkFigure[{ε_, Δ_}] := Module[{h = 0.01, a = opoDriftAt[ε, Δ], φ, Σ, full, pts, m, col, edges = Range[-4, 4, 0.2], dens, mu, vec, vst, vsq, V, lsq, lst, var, idx, run, ymax, band},
   φ = MatrixExp[a h];
   (* ARProcess needs an exactly symmetric covariance; LyapunovSolve returns one up to rounding *)
   Σ = LyapunovSolve[a, φ . opoDiffusionAt . Transpose[φ] - opoDiffusionAt]; Σ = (Σ + Transpose[Σ])/2;
   full = Prepend[BlockRandom[SeedRandom[7]; RandomFunction[ARProcess[{φ}, Σ, {{0., 0.}}], {1, 2000000}]]["ValueList"][[1]], {0., 0.}];
   pts = Drop[full, 10000];
   m = opoAt[opoMss, {ε, Δ}];
   (* how often the walker visited each 0.2 x 0.2 cell *)
   dens = BinCounts[pts, {-4, 4, 0.2}, {-4, 4, 0.2}]; col = opoCF[#/Max[dens]] &;
   (* the larger eigenvalue of M marks the narrow axis *)
   {mu, vec} = Eigensystem[m]; {vst, vsq} = vec[[Ordering[mu]]];
   (* the steady-state variances along the two quadratures, 1/(v.M.v) *)
   V = Inverse[m]; {lsq, lst} = 1/{Max[mu], Min[mu]};
   (* for a Gaussian walker the time average of (v.q)² over T has variance (4/T) ∫₀^∞ (v.e^(Aτ).V.v)² dτ = (4/T) v.X.v, with A.X + X.Aᵀ = -(V.v)(V.v)ᵀ; T times that variance: *)
   var = Function[v, 4 v . LyapunovSolve[a, -Outer[Times, V . v, V . v]] . v];
   (* the walker's variances along the two quadratures, averaged over κt = 100 to 100 + T *)
   idx = Round[10^Range[2, Log10[Length[pts]], 0.02]];
   run = Transpose[{idx h, Accumulate[(pts . vsq)^2][[idx]]/idx, Accumulate[(pts . vst)^2][[idx]]/idx}];
   ymax = Max[1.6, 1.6 lst];
   band = Function[{l, v}, With[{s2 = var[v]}, Plot[{l - 2 Sqrt[s2/T], l + 2 Sqrt[s2/T]}, {T, 1, 20000}, ScalingFunctions -> {"Log", None}, PlotStyle -> None,
      Filling -> {1 -> {2}}, FillingStyle -> Directive[GrayLevel[0.5], Opacity[0.15]], PlotPoints -> 60, PlotRange -> All]]];
   Grid[{Style[#, 10, Bold] & /@ {"one walker, first \[Kappa]t = 100", "the same walker, \[Kappa]t = 100 to 20 000", "its time average settles on theory"},
     {Graphics[{opoCS, AbsoluteThickness[0.7], Line[full[[;; 10001]]], opoVac, Circle[{0, 0}, Sqrt[2]],
        Darker[Green], PointSize[0.03], Point[First[full]], Red, Point[full[[10001]]]},
       Frame -> True, FrameLabel -> {"x (position)", "p (momentum)"}, PlotRange -> {{-4, 4}, {-4, 4}}, ImageSize -> 200,
       Epilog -> Inset[Style[Row[{opoItem[{Darker[Green], AbsolutePointSize[9], Point[{0.5, 0}]}, "start"], opoItem[{Red, AbsolutePointSize[9], Point[{0.5, 0}]}, "final"],
           opoItem[{opoVac, Line[{{0, 0}, {1, 0}}]}, "vacuum"]}, "   "], 7], Scaled[{0.5, 0.98}], {Center, Top}]],
      Show[Graphics[{EdgeForm[Directive[GrayLevel[0.78], AbsoluteThickness[0.4]]], MapIndexed[{col[#1], Rectangle[edges[[#2]], edges[[#2]] + 0.2]} &, dens, {2}]}],
       (* the curve where 𝒲ss falls to e^-2 of its peak, q.M.q = 4 *)
       Graphics[{Black, Opacity[0.6], AbsoluteThickness[0.8], Line[Table[2 MatrixPower[m, -1/2] . {Cos[t], Sin[t]}, {t, 0, 2 π, π/60}]], CapForm["Round"], opoAxis[Max[mu], vsq, opoCS], opoAxis[Min[mu], vst, opoCA]}],
       Frame -> True, FrameLabel -> {"x (position)", "p (momentum)"}, PlotRange -> {{-4, 4}, {-4, 4}}, PlotRangePadding -> None, AspectRatio -> 1, ImageSize -> 200,
       Epilog -> {Inset[Style[Row[{opoItem[{opoCS, AbsoluteThickness[2], Line[{{0, 0}, {1, 0}}]}, "squeezed"], opoItem[{opoCA, AbsoluteThickness[2], Line[{{0, 0}, {1, 0}}]}, "anti-squeezed"]}, "   "], 7], Scaled[{0.5, 0.03}], {Center, Bottom}], Inset[BarLegend[{opoCF, {0, 1}}, LegendLabel -> Placed[Style["time spent / max", 8], Left], LegendLayout -> "Row", LegendMarkerSize -> 95, LabelStyle -> 7], Scaled[{0.97, 0.97}], {Right, Top}]}],
      Show[band[lsq, vsq], band[lst, vst],
       LogLinearPlot[{lsq, lst}, {T, 1, 20000}, PlotStyle -> Directive[Black, AbsoluteThickness[1.6]]], LogLinearPlot[1/2, {T, 1, 20000}, PlotStyle -> opoVac],
       ListLogLinearPlot[{run[[All, {1, 2}]], run[[All, {1, 3}]]},
        Joined -> True, PlotStyle -> {Directive[opoCS, AbsoluteThickness[2]], Directive[opoCA, AbsoluteThickness[2]]}],
       Frame -> True, FrameLabel -> {"averaging time \[Kappa]T", "time-averaged variance"}, PlotRange -> {{0, Log[20000]}, {0, ymax}}, ImageSize -> 200, AspectRatio -> 1,
       Epilog -> {Text[Style["anti-squeezed", 8, Bold, opoCA], Scaled[{0.97, (lst + 0.045 ymax/1.6)/ymax}], {1, -1}, Background -> White],
         Text[Style["vacuum", 8, Bold, Black], Scaled[{0.97, (0.5 + 0.045 ymax/1.6)/ymax}], {1, -1}, Background -> White],
         Text[Style["squeezed", 8, Bold, opoCS], Scaled[{0.97, (lsq - 0.045 ymax/1.6)/ymax}], {1, 1}, Background -> White]}]},
     {Style[Row[{opoItem[{AbsoluteThickness[2], opoCS, Line[{{0, -0.18}, {1, -0.18}}], opoCA, Line[{{0, 0.18}, {1, 0.18}}]}, "one walker"],
          opoItem[{Black, AbsoluteThickness[1.6], Line[{{0, 0}, {1, 0}}]}, "steady state, T \[Rule] \[Infinity]"],
          opoItem[{GrayLevel[0.5], Opacity[0.3], Rectangle[{0, -0.45}, {1, 0.45}]}, "expected spread over T"],
          opoItem[{opoVac, Line[{{0, 0}, {1, 0}}]}, "vacuum"]}, "     "], 9], SpanFromLeft, SpanFromLeft}}, Spacings -> {1, 0.5}]];
(* above the threshold M has a negative eigenvalue: the same walker, but only until it leaves the frame. q.M.q = 4 is now a hyperbola,
   the Gaussian formula for 𝒲ss grows along the anti-squeezed quadrature and cannot be normalized *)
opoRunawayFigure[{ε_, Δ_}] := Module[{h = 0.01, a = opoDriftAt[ε, Δ], φ, Σ, full, exit, pts, m, col, edges = Range[-4, 4, 0.2], dens, mu, vec, vst, vsq, idx, run, tExit, ymax, hyp},
   φ = MatrixExp[a h];
   Σ = LyapunovSolve[a, φ . opoDiffusionAt . Transpose[φ] - opoDiffusionAt]; Σ = (Σ + Transpose[Σ])/2;
   full = Prepend[BlockRandom[SeedRandom[7]; RandomFunction[ARProcess[{φ}, Σ, {{0., 0.}}], {1, 10000}]]["ValueList"][[1]], {0., 0.}];
   exit = LengthWhile[full, Max[Abs[#]] < 4 &] + 1; pts = Take[full, exit]; tExit = h (exit - 1);
   m = opoAt[opoMss, {ε, Δ}];
   dens = BinCounts[pts, {-4, 4, 0.2}, {-4, 4, 0.2}]; col = opoCF[#/Max[dens]] &;
   {mu, vec} = Eigensystem[m]; {vst, vsq} = vec[[Ordering[mu]]];
   (* q.M.q = 4 in the eigenbasis of M: Max[mu] a² - |Min[mu]| b² = 4, two branches *)
   hyp = Table[Line[Table[s1 (2/Sqrt[Max[mu]]) Cosh[u] vsq + (2/Sqrt[-Min[mu]]) Sinh[u] vst, {u, -3, 3, 0.05}]], {s1, {-1, 1}}];
   (* the walker's variances along the two quadratures, averaged from κt = 0 to T, followed past the frame until they pass 10^4 *)
   run = Transpose[{h Range[Length[full]], Accumulate[(full . vsq)^2]/Range[Length[full]], Accumulate[(full . vst)^2]/Range[Length[full]]}];
   run = Take[run, LengthWhile[run, Max[#[[2 ;;]]] < 10^4 &] + 1];
   Grid[{Style[#, 10, Bold] & /@ {"one walker, until it exits", Column[{"where it spent that time", "no steady state"}], Column[{"its time average", "keeps growing"}]},
     {Graphics[{opoCS, AbsoluteThickness[0.7], Line[pts], opoVac, Circle[{0, 0}, Sqrt[2]],
        Darker[Green], PointSize[0.03], Point[First[pts]], Red, Point[Last[pts]]},
       Frame -> True, FrameLabel -> {"x (position)", "p (momentum)"}, PlotRange -> {{-4, 4}, {-4, 4}}, ImageSize -> 200,
       Epilog -> Inset[Style[Row[{opoItem[{Darker[Green], AbsolutePointSize[9], Point[{0.5, 0}]}, "start"], opoItem[{Red, AbsolutePointSize[9], Point[{0.5, 0}]}, Row[{"exit, \[Kappa]t = ", NumberForm[tExit, {3, 1}]}]],
           opoItem[{opoVac, Line[{{0, 0}, {1, 0}}]}, "vacuum"]}, "   "], 7], Scaled[{0.5, 0.98}], {Center, Top}]],
      Show[Graphics[{EdgeForm[Directive[GrayLevel[0.78], AbsoluteThickness[0.4]]], MapIndexed[{col[#1], Rectangle[edges[[#2]], edges[[#2]] + 0.2]} &, dens, {2}]}],
       Graphics[{Black, Opacity[0.6], AbsoluteThickness[0.8], hyp, CapForm["Round"], opoAxis[Max[mu], vsq, opoCS],
         {opoCA, Opacity[0.6], AbsoluteThickness[1.2], Line[{-6 vst, 6 vst}]}}],
       Frame -> True, FrameLabel -> {"x (position)", "p (momentum)"}, PlotRange -> {{-4, 4}, {-4, 4}}, PlotRangePadding -> None, AspectRatio -> 1, ImageSize -> 200,
       Epilog -> {Inset[Style[Row[{opoItem[{opoCS, AbsoluteThickness[2], Line[{{0, 0}, {1, 0}}]}, "squeezed"], opoItem[{opoCA, AbsoluteThickness[2], Line[{{0, 0}, {1, 0}}]}, "anti-squeezed"]}, "   "], 7], Scaled[{0.5, 0.03}], {Center, Bottom}], Inset[BarLegend[{opoCF, {0, 1}}, LegendLabel -> Placed[Style["time spent / max", 8], Left], LegendLayout -> "Row", LegendMarkerSize -> 95, LabelStyle -> 7], Scaled[{0.97, 0.97}], {Right, Top}]}],
      (* one plot for all three curves: Show with a log plot would clip the range *)
      ListLogPlot[{run[[All, {1, 2}]], run[[All, {1, 3}]], {{0, 1/2}, {Last[run][[1]], 1/2}}}, Joined -> True,
       PlotStyle -> {Directive[opoCS, AbsoluteThickness[2]], Directive[opoCA, AbsoluteThickness[2]], opoVac},
       Frame -> True, FrameLabel -> {"averaging time \[Kappa]T", "time-averaged variance"}, PlotRange -> {All, {10^-2, 10^4}}, ImageSize -> 200, AspectRatio -> 1,
       Epilog -> {Text[Style["anti-squeezed", 8, Bold, opoCA], Scaled[{0.03, 0.97}], {-1, 1}, Background -> White],
         Text[Style["vacuum", 8, Bold, Black], Scaled[{0.97, (Log[1/2] - Log[10^-2])/(Log[10^4] - Log[10^-2]) + 0.02}], {1, -1}, Background -> White]}]},
     {Style[Row[{opoItem[{AbsoluteThickness[2], opoCS, Line[{{0, -0.18}, {1, -0.18}}], opoCA, Line[{{0, 0.18}, {1, 0.18}}]}, "one walker"],
          opoItem[{Black, Opacity[0.6], AbsoluteThickness[0.8], Line[{{0, 0}, {1, 0}}]}, "q\[CenterDot]M q = 4"],
          opoItem[{opoVac, Line[{{0, 0}, {1, 0}}]}, "vacuum"]}, "     "], 9], SpanFromLeft, SpanFromLeft}}, Spacings -> {1, 0.5}]];
(* every setting, computed once; the buttons only switch between them *)
{opoEpsValues, opoDeltaValues} = {{0.2, 0.4, 0.9, 1.6}, {-2, -1, 0, 1, 2}};
opoWalkFigures = AssociationMap[If[TrueQ[Last[opoRegion] /. {ε -> #[[1]], Δ -> #[[2]], κ -> 1}], opoWalkFigure[#], opoRunawayFigure[#]] &, Tuples[{opoEpsValues, opoDeltaValues}]];
With[{figs = opoWalkFigures, eps = opoEpsValues, dels = opoDeltaValues},
 Manipulate[figs[{e, d}],
  {{e, 0.4, Row[{"pump strength  ", Style["ε/κ", Italic]}]}, eps, ControlType -> SetterBar}, {{d, 1, Row[{"detuning  ", Style["Δ/κ", Italic]}]}, dels, ControlType -> SetterBar},
  Paneled -> False, SaveDefinitions -> False]]
```

Inside the steady-state region the walker's histogram fills the ellipse of $\mathcal W_{ss}$, and its time-averaged variances settle on the steady-state values, below the vacuum along the squeezed quadrature and above it along the anti-squeezed one: one classical random path reproduces the quantum steady state, because for a quadratic $\hat H$ and a linear loss the Fokker-Planck equation is exact. Outside it, $M$ has a negative eigenvalue, so $\mathbf q\cdot M\mathbf q=4$ is a hyperbola and the Gaussian formula cannot be normalized: the Langevin equation still holds, but the walker escapes along the anti-squeezed quadrature and its time average never settles.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A tetrahedron measurement on an unknown qubit

A qubit is in an unknown state $\rho=\frac12(I+\vec r\cdot\hat{\vec\sigma})$, pure when $\vec r=(\sin\theta\cos\phi,\sin\theta\sin\phi,\cos\theta)$, and a single detector with four outcomes measures it. What do the four outcome probabilities reveal about the state?

The detector is the symmetric informationally complete POVM of a qubit: four effects $\hat E_i=\frac12|\psi_i\rangle\langle\psi_i|$ with $\sum_i\hat E_i=I$ and equal overlaps $|\langle\psi_i|\psi_j\rangle|^2=\frac13$ for $i\neq j$, whose Bloch vectors are the vertices of a regular tetrahedron. Here the first vertex is $|\psi_1\rangle=|0\rangle$; the other three are $|\psi_k\rangle=(|0\rangle+\sqrt2\,e^{i\chi_k}|1\rangle)/\sqrt3$ with $(\chi_2,\chi_3,\chi_4)=(\frac{4\pi}3,\frac{2\pi}3,0)$. The Born rule gives $p_i=\operatorname{Tr}[\rho\hat E_i]$.

Applied to a general $\vec r$, the Born rule recovers $\vec r$ from the $p_i$; applied to general $\theta$ and $\phi$, it maps each probability over the sphere of pure states:

```wl
sicE = Normal /@ QuantumMeasurementOperator["TetrahedronSICPOVM"]["POVMElements"];
sicN = QuantumState[#/Tr[#]]["BlochVector"] & /@ sicE;
sicBorn[r_] := FullSimplify[ComplexExpand[Tr[Normal[QuantumState["BlochVector"[r]]["DensityMatrix"]] . #] & /@ sicE]];
sicP = sicBorn[{Sin[θ] Cos[φ], Sin[θ] Sin[φ], Cos[θ]}];
sicPanels = GeoDensityPlot[Rule @@ Transpose[Flatten[Table[{GeoPosition[{90 - θv 180/Pi, φv 180/Pi - 180}], # /. {θ -> θv, φ -> φv}}, {θv, 0, Pi, Pi/40}, {φv, 0, 2 Pi, Pi/40}], 1]],
     GeoProjection -> "Hammer", GeoBackground -> None, OpacityFunction -> None, GeoGridLines -> Automatic, GeoGridLinesStyle -> Gray,
     PlotRange -> {0, 1/2}, PlotLegends -> Automatic, ImageSize -> 300] & /@ sicP;
sicLabel[i_] := Style[Row[{Subscript["p", i], " = (1 + ", OverVector["r"], "\[CenterDot]", Subscript[OverVector["n"], i], ")/4"}], 13, FontFamily -> "Helvetica"];
Labeled[Legended[Grid[Partition[MapIndexed[Labeled[First[#1], sicLabel[First[#2]], Top] &, sicPanels], 2], Spacings -> {2, 2}], Placed[Last[First[sicPanels]], Right]],
 Style[Row[{"for ", OverVector["r"], " = (x, y, z):   ", Subscript["p", 1], " + ", Subscript["p", 2], " + ", Subscript["p", 3], " + ", Subscript["p", 4], " = ", Simplify[Total[sicBorn[{x, y, z}]]],
    ",   3 Σ ", Subscript["p", "i"], Subscript[OverVector["n"], "i"], " = ", FullSimplify[3 sicBorn[{x, y, z}] . sicN]}], 13, FontFamily -> "Helvetica"], Top]
```

Each probability is $\frac14$ plus a linear function of $\vec r$, largest, $\frac12$, at its own vertex and zero at the opposite point, and the four sum to one for every state. Inverting that linear map, $\vec r=3\sum_ip_i\vec n_i$ returns the Bloch vector of any state, mixed or pure: one measurement setting determines the state.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### State tomography from finite counts

An unknown qubit state $\rho=\frac12(I+\vec r\cdot\hat{\vec\sigma})$ is measured on $N$ copies in each of the three Pauli bases, and the state is estimated from the counts. How does the error of the estimate fall with $N$ for a maximally mixed and for a pure state?

In setting $k$ the counts $n_\pm$ give $\langle\hat\sigma_k\rangle\approx(n_+-n_-)/N$, each an average of $N$ outcomes $\pm1$ with variance $1-\langle\hat\sigma_k\rangle^2$, so the linear-inversion estimate has mean squared error $(3-|\vec r|^2)/N$. For a pure state the estimate is held inside the Bloch ball, which removes the outward half of the error along $\vec r$: $\left(2-\frac12(1-\sum_kr_k^4)\right)/N$. The estimator used here inverts the Born rule linearly, makes the result a valid state, and then climbs the likelihood of the counts by random steps, so the estimate is always a state.

The counts come from a true $\vec r$ off every measurement axis, along $(4,3,8.5)$; the figure plots $\sqrt N$ times the root-mean-square error $|\vec r_\mathrm{est}-\vec r|$ over 100 runs, against these two references (dashed); a flat curve means the error falls as $N^{-1/2}$:

```wl
tomoOps = QuantumMeasurementOperator /@ {"X", "Y", "Z"};
tomoNs = {30, 300, 3000};
tomoErr[len_] := BlockRandom[SeedRandom[7]; With[{r = len Normalize[{4, 3, 8.5}]},
    Table[{n, Sqrt[n Mean @ Table[Norm[QuantumStateEstimate[QuantumMeasurementSimulation[QuantumState["BlochVector"[r]], tomoOps, n]][
          "MaximumLikelihoodState"]["BlochVector"] - r]^2, 100]]}, {n, tomoNs}]]];
tomoLens = {0, 1};
ListPlot[Join[tomoErr /@ tomoLens, Function[len, {#, Sqrt[3 - len^2 - len^2 (1 - Total[Normalize[{4, 3, 8.5}]^4])/2]} & /@ tomoNs] /@ tomoLens], ScalingFunctions -> {"Log", None}, Joined -> True,
 PlotMarkers -> {Automatic, Automatic, None, None}, PlotStyle -> {Automatic, Automatic, Dashed, Dashed}, PlotRange -> {0, 2},
 PlotLegends -> Join[Row[{"|r| = ", #}] & /@ tomoLens, Row[{"projected linear-inversion reference, |r| = ", #}] & /@ tomoLens], Frame -> True,
 FrameLabel -> {"shots per setting N", Row[{Sqrt["N"], " \[Times] rms Bloch-vector error"}]}, ImageSize -> 460]
```

Both curves are flat, so the error falls as $N^{-1/2}$, and each scatters about its reference. The pure state is estimated more accurately at every $N$, partly because its outcomes are less random and partly because the estimate cannot leave the Bloch ball.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Process tomography of a decaying qubit

A qubit relaxes from $|1\rangle$ to $|0\rangle$ with probability $\gamma$. The channel is treated as unknown: four probe states go through it, and each output is reconstructed from $N$ shots per Pauli setting. How does the reconstructed channel approach the true one as $N$ grows?

With $\hat\sigma_z=|0\rangle\langle0|-|1\rangle\langle1|$, the amplitude-damping channel has Kraus operators $\hat K_0=|0\rangle\langle0|+\sqrt{1-\gamma}\,|1\rangle\langle1|$ and $\hat K_1=\sqrt\gamma\,|0\rangle\langle1|$. Any qubit channel acts on Bloch vectors as $\vec r\mapsto T\vec r+\vec c$. The probes $|0\rangle,|1\rangle,|{+}\rangle,|{+}i\rangle$ have Bloch vectors $\hat z,-\hat z,\hat x,\hat y$, so their outputs give

$$
\vec c=\frac12(\vec r_0+\vec r_1),\qquad T=\left(\vec r_+-\vec c,\ \ \vec r_{+i}-\vec c,\ \ \frac12(\vec r_0-\vec r_1)\right)\ \text{(columns)},
$$

with each output $\vec r$ estimated by maximum likelihood from the counts.

The figure draws the image of the input great circle in the $xz$ plane under the reconstructed $(T,\vec c)$ and under the exact channel:

```wl
ptProbes = QuantumState /@ {"0", "1", "Plus", "Right"};
ptOps = QuantumMeasurementOperator /@ {"X", "Y", "Z"};
ptMap[{r0_, r1_, rp_, ri_}] := With[{c = (r0 + r1)/2}, {Transpose[{rp - c, ri - c, (r0 - r1)/2}], c}];
ptCurve[{tm_, c_}] := (tm . {Sin[α], 0, Cos[α]} + c)[[{1, 3}]];
ptOut[γ_, n_] := BlockRandom[SeedRandom[n];
   QuantumStateEstimate[QuantumMeasurementSimulation[QuantumChannel["AmplitudeDamping"[γ]][#], ptOps, n]]["MaximumLikelihoodState"]["BlochVector"] & /@ ptProbes];
ptNs = {30, 300, 3000};
ptPanel[γ_] := With[{exact = ptMap[QuantumChannel["AmplitudeDamping"[γ]][#]["BlochVector"] & /@ ptProbes], rec = ptMap[Re[ptOut[γ, #]]] & /@ ptNs},
   ParametricPlot[Evaluate[Join[ptCurve /@ rec, {ptCurve[exact], {Sin[α], Cos[α]}}]], {α, 0, 2 Pi},
    PlotStyle -> {Automatic, Automatic, Automatic, Dashed, Dotted}, PlotLegends -> Join[Row[{"N = ", #}] & /@ ptNs, {"exact channel", "input great circle"}],
    PlotRange -> {{-1.05, 1.05}, {-1.05, 1.05}}, AspectRatio -> 1, Axes -> False, Frame -> True, FrameLabel -> {"x", "z"}, ImageSize -> 300,
    Epilog -> Inset[Framed[Style[Row[{"γ = ", γ}], 10], Background -> White, FrameStyle -> GrayLevel[0.8], FrameMargins -> 2], Scaled[{0.97, 0.97}], {Right, Top}]]];
ptPanels = ptPanel /@ {0.2, 0.5, 0.8};
Legended[PlotGrid[{First /@ ptPanels}, ImageSize -> 900], legendBelow[Last[First[ptPanels]]]]
```

The exact channel shrinks the circle to an ellipse pulled toward $|0\rangle$ at the top, flatter along $z$ than along $x$, and smaller as $\gamma$ grows. The reconstruction error falls as $N$ grows. The exact image touches the sphere at $|0\rangle$ with the sphere's own curvature, so the reconstruction errors carry part of the image of the sphere outside the Bloch ball, by less as $N$ grows: although every output it was built from is a state, the reconstructed map is not a channel.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Undoing a measurement while its record survives

A qubit in $|\psi\rangle=\cos\frac\theta2|0\rangle+e^{i\phi}\sin\frac\theta2|1\rangle$ is measured in the $Z$ basis, and the outcome is written on a pointer qubit instead of being read. Before the measurement is reversed, the environment partly decoheres the pointer, at strength $\lambda$. How much of $|\psi\rangle$ does the reversal return?

The measurement is the isometry $\hat V|\psi\rangle=\sum_k\hat P_k|\psi\rangle\otimes|k\rangle_\mathrm{P}$, $\hat P_k=|k\rangle\langle k|$, with $\hat V^\dagger\hat V=I$, so $\hat V^\dagger$ is its exact left inverse. Between the two, phase damping $\mathcal D_\lambda$ acts on the pointer with Kraus operators $|0\rangle\langle0|+\sqrt{1-\lambda}\,|1\rangle\langle1|$ and $\sqrt\lambda\,|1\rangle\langle1|$, which multiply the record's coherence by $\sqrt{1-\lambda}$: $\lambda=0$ keeps the record intact and $\lambda=1$ erases its coherence. From $\rho=|\psi\rangle\langle\psi|$ the returned state is $\rho_\mathrm{out}=\hat V^\dagger\,\mathcal D_\lambda(\hat V\rho\hat V^\dagger)\,\hat V$, with fidelity $F=\langle\psi|\rho_\mathrm{out}|\psi\rangle$.

The measurement's dilation $\hat V$ puts its pointer on wire 2, and measure, damp, un-measure run as one circuit for general $\theta$, $\phi$, $\lambda$; $\rho_\mathrm{out}$ and $F$ come out in closed form:

```wl
umPsi = QuantumState[{Cos[θ/2], Exp[I φ] Sin[θ/2]}];
umV = QuantumOperator[QuantumMeasurementOperator[{1}]["SuperOperator"], {{2, 1}, {1}}];
umRho = QuantumCircuitOperator[{umV, QuantumChannel["PhaseDamping"[λ], {2}], umV["Dagger"]}][umPsi]["DensityMatrix"];
umRhoOut = FullSimplify[Normal[umRho], {θ, φ} ∈ Reals && 0 <= λ <= 1];
umF = Collect[Expand[FullSimplify[ComplexExpand[Conjugate[Normal[umPsi["StateVector"]]] . umRhoOut . Normal[umPsi["StateVector"]]], {θ, φ} ∈ Reals && 0 <= λ <= 1] /.
     Cos[2 θ] -> 1 - 2 Sin[θ]^2], Sin[θ]^2, Simplify];
Style[Column[{Row[{Subscript["ρ", "out"], " = ", TraditionalForm[MatrixForm[umRhoOut]]}], Row[{"F = ", TraditionalForm[umF]}]}, Center, Spacings -> 1], 14, FontFamily -> "Helvetica"]
```

The fidelity is plotted against the input's polar angle:

```wl
umλs = {0, 0.36, 0.75, 1};
Plot[Evaluate[umF /. λ -> umλs], {θ, 0, Pi}, PlotRange -> {0.45, 1.02}, Frame -> True, FrameLabel -> {"θ", "fidelity F"},
 FrameTicks -> {{Automatic, None}, {{0, Pi/4, Pi/2, 3 Pi/4, Pi}, None}}, PlotLegends -> (Row[{"λ = ", #}] & /@ umλs), ImageSize -> 420]
```

The reversal returns $|\psi\rangle$ with its populations intact and its coherence multiplied by $\sqrt{1-\lambda}$: decohering the record dephases the qubit, so $F$ does not depend on $\phi$ and with the record intact every input returns exactly. As the record decoheres, the poles, which the $Z$ measurement does not disturb, still return intact while the equator loses most; at $\lambda=1$ the equatorial fidelity is $\frac12$, the value left by a completed measurement.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Randomized benchmarking: same decay, different floors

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Two qubits entangled by a measurement alone

Two qubits that never interact are read by one probe, a half-parity meter: its output $V$, averaged over a window $\Delta t$, is Gaussian about $-\delta v$ for $|00\rangle$, $+\delta v$ for $|11\rangle$ and $0$ for both $|01\rangle$ and $|10\rangle$, with white noise of spectral density $s$, and the meter also dephases the odd pair at rate $\gamma$. Starting from $|+\rangle|+\rangle$, can the record alone entangle the pair?

A window leaves a reading of variance $D=s/(2\Delta t)$. Coherences between states the meter tells apart are assumed to dephase fast, so the state keeps five numbers $x=(\rho_{00,00},\rho_{01,01},\rho_{10,10},\rho_{11,11},|\rho_{01,10}|)$, and Korotkov's quantum Bayes rule updates them for each reading:

$$
x_i\to\frac{x_iP_i(V)}{\sum_{j=1}^4x_jP_j(V)}\ (i\le4),\qquad x_5\to\frac{x_5P_2(V)\,e^{-\gamma\Delta t}}{\sum_{j=1}^4x_jP_j(V)},\qquad P_i(V)=e^{-(V-v_i)^2/2D},\quad v=(-\delta v,0,0,\delta v).
$$

On the states this rule produces, the Wootters concurrence is $C=2\max\left(0,\,x_5-\sqrt{x_1x_4}\right)$. Gaussian likelihoods multiply, so from $|+\rangle|+\rangle$ a record enters only through its running mean $\bar V$, and after a time $t$

$$
C(\bar V,t)=\max\!\left(0,\ \frac{e^{-\gamma t}-e^{-\delta v^2t/s}}{1+e^{-\delta v^2t/s}\cosh(2\delta v\,\bar V t/s)}\right).
$$

Five records per panel follow the update rule (lines), with $C(\bar V,t)$ marked at each record's own $\bar V$ (markers) and its ceiling $C(0,t)$ dashed; time is in units of $s/\delta v^2$:

```wl
hpmUpdate[x_, v_, dv_, var_, gdt_] := With[{p = Exp[-({-dv, 0, 0, dv} - v)^2/(2 var)]},
   Append[Take[x, 4] p, x[[5]] p[[2]] Exp[-gdt]]/(Take[x, 4] . p)];
hpmConc[vb_, τ_] := (Exp[-γ τ] - Exp[-δv^2 τ/s])/(1 + Exp[-δv^2 τ/s] Cosh[2 δv vb τ/s]);
hpmC[x_] := 2 Ramp[x[[5]] - Sqrt[x[[1]] x[[4]]]];
hpmDt = 0.01; hpmVar = 1/(2 hpmDt);
hpmRun[gs_, seed_] := BlockRandom[SeedRandom[seed]; NestList[With[{v = RandomChoice[Take[First[#], 4] -> {-1., 0., 0., 1.}] + RandomVariate[NormalDistribution[0, Sqrt[hpmVar]]]},
      {hpmUpdate[First[#], v, 1., hpmVar, gs hpmDt], Last[#] + v}] &, {ConstantArray[0.25, 5], 0.}, Round[5/hpmDt]]];
hpmPanel[gs_] := With[{runs = hpmRun[gs, #] & /@ Range[5], conc = Function[{vb, τ}, Ramp[hpmConc[vb, τ] /. {δv -> 1, s -> 1, γ -> gs}]]},
   Show[ListLinePlot[hpmC /@ #[[All, 1]] & /@ runs, DataRange -> {0, 5}, PlotRange -> All],
    ListPlot[Table[{k hpmDt, conc[#[[k + 1, 2]]/k, k hpmDt]}, {k, 25, Round[5/hpmDt], 25}] & /@ runs, PlotMarkers -> {Automatic, 9}, PlotRange -> All],
    Plot[conc[0, τ], {τ, 0, 5}, PlotStyle -> Directive[Gray, Dashed, Thick], PlotRange -> All],
    PlotRange -> {{0, 5}, {0, 1}}, Frame -> True, FrameLabel -> {Row[{Superscript["δv", 2], "t/s"}], "concurrence C"},
    PlotLabel -> Row[{"γ s/", Superscript["δv", 2], " = ", gs}], ImageSize -> 300]];
Labeled[Legended[PlotGrid[{hpmPanel /@ {0, 0.3, 1.5}}, ImageSize -> 900], legendBelow[Column[{"each color: one record",
    LineLegend[{Gray}, {"concurrence from the update rule"}], PointLegend[{Gray}, {Row[{"C(", OverBar["V"], ", t) at the record's running mean"}]}, LegendMarkers -> {"\[FilledCircle]", 9}],
    LineLegend[{Directive[Gray, Dashed, Thick]}, {"ceiling C(0, t)"}]}]]],
  Style[Row[{"ceiling:  ", TraditionalForm[hpmConc[0, t] /. Exp[e_] :> Superscript["e", Row[{"-", -e}]]], "  =  ", TraditionalForm[Normal[Series[hpmConc[0, t], {t, 0, 1}]]], " + O(", Superscript["t", 2], ")"}],
   13, FontFamily -> "Helvetica"], Top]
```

Each record's concurrence lands on the closed form at its own running mean: records that settle near $\bar V=0$ press against the dashed ceiling, while records pushed toward $\pm\delta v$ lose their concurrence. The ceiling starts with slope $(\delta v^2-\gamma s)/2s$: without dephasing it climbs toward $C=1$, with weak dephasing it peaks and falls, and once $\gamma s>\delta v^2$ its numerator stays negative and no record entangles the pair.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Dephasing: GHZ gains nothing, squeezing a bounded factor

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

## Exact quantum dynamics

The examples in this section are closed systems solved exactly. A qubit is driven by a rotating field, swept through an avoided crossing (Landau-Zener), or flipped by a Gaussian pulse; two spins exchange an excitation; a coherent state circles in a harmonic well; a speed limit bounds how far any drive can move a state; spins point along a direction and pass through a sequence of Stern-Gerlach magnets; and a chirped rotation is inverted for the Hamiltonian that drives it. Spectra come next: an NV center in a tilted field, a Heisenberg ring split by its symmetries, a variational bound on a ground-state energy, Fermi's golden rule emerging from a level coupled to a band, and the populations an atom settles at in a thermal cavity. QF builds the Hamiltonians and states, and WL solves the Schrödinger equation for the full propagator, often with every parameter left symbolic, so the answer is a formula that the figure then draws.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A qubit driven by a rotating field

A qubit with splitting $\omega_0$ is driven by a field of strength $\Omega$ rotating at frequency $\omega$, detuned by $\Delta=\omega_0-\omega$. How much population does the drive move out of $|0\rangle$, and how fast?

With $\hbar=1$, the lab-frame Hamiltonian is

$$
\hat H(t)=\frac{\omega_0}{2}\,\hat\sigma_z+\frac{\Omega}{2}\left(\cos\omega t\,\hat\sigma_x+\sin\omega t\,\hat\sigma_y\right),
$$

which does not commute with itself at different times; the propagator solves $i\,\dot U=\hat H(t)\,U$ with $U(0)=\mathbb 1$.

The propagator for general parameters gives $P(1)=|\langle1|U(t)|0\rangle|^2$:

```wl
rabiP = FullSimplify[ComplexExpand[Abs[Normal[QuantumEvolve[\[Omega]0/2 QuantumOperator["Z"] + \[CapitalOmega]/2 (Cos[\[Omega] t] QuantumOperator["X"] + Sin[\[Omega] t] QuantumOperator["Y"]), None, t]["Matrix"]][[2, 1]]]^2],
    {\[Omega]0, \[Omega], t} \[Element] Reals && \[CapitalOmega] > 0]
```

The plot takes three detunings, with time in units of $1/\Omega$:

```wl
rabiDetunings = {0, 1, 2};
Plot[Evaluate[rabiP /. {\[CapitalOmega] -> 1, \[Omega] -> \[Omega]0 - #} & /@ rabiDetunings], {t, 0, 4 Pi}, PlotRange -> {0, 1}, Frame -> True,
  FrameLabel -> {"\[CapitalOmega] t", "P(1)"}, ImageSize -> 420, PlotLegends -> (Row[{"\[CapitalDelta]/\[CapitalOmega] = ", #}] & /@ rabiDetunings)]
```

The drive moves at most $\Omega^2/(\Omega^2+\Delta^2)$ of the population, and it oscillates at the generalized Rabi frequency $\sqrt{\Omega^2+\Delta^2}$, faster than on resonance. Only the detuning enters: $\omega_0$ and $\omega$ separately drop out.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A Landau-Zener sweep

A qubit has its bias swept at rate $v$ through an avoided crossing with gap $\Delta$. It starts in $|0\rangle$ long before the crossing. How does it reach its final population?

With $\hbar=1$, the Hamiltonian is

$$
\hat H(t)=\frac{vt}{2}\,\hat\sigma_z+\frac{\Delta}{2}\,\hat\sigma_x,
$$

which does not commute with itself at different times; the propagator solves $i\,\dot U=\hat H(t)\,U$ with $U(0)=\mathbb 1$, and for an infinitely long sweep the probability to stay in $|0\rangle$ is the Landau-Zener value $e^{-\pi\Delta^2/(2v)}$.

The qubit starts in $|0\rangle$ at $\sqrt v\,t=-20$ under the propagator for general $v$, $\Delta$ and $t$; the figure plots $P(0)$ from $\sqrt v\,t=-10$, with the Landau-Zener value dashed:

```wl
lzU = Normal[QuantumEvolve[v t/2 QuantumOperator["Z"] + \[CapitalDelta]/2 QuantumOperator["X"], None, t]["Matrix"]];
lzStay[r_] := With[{u = N[First[lzU /. {v -> 1, \[CapitalDelta] -> Sqrt[r]}]]}, Abs[u . Conjugate[u /. t -> -20]]^2];
{lzRatios, lzTimes} = {{0.1, 0.6, 1.6}, Range[-10, 10, 0.05]};
Show[ListLinePlot[Table[Transpose[{lzTimes, lzStay[r] /. t -> lzTimes}], {r, lzRatios}], PlotRange -> All,
   PlotLegends -> (Row[{"\[CapitalDelta]\.b2/v = ", #}] & /@ lzRatios)],
  Plot[Evaluate[Exp[-Pi lzRatios/2]], {t, -10, 10}, PlotStyle -> Dashed],
  PlotRange -> {0, 1}, Frame -> True, Axes -> False, FrameLabel -> {Row[{Sqrt["v"], " t"}], "P(0)"}, ImageSize -> 420]
```

The qubit drops through the crossing at $t=0$ and then settles toward the Landau-Zener value through oscillations that fade as the levels separate; the asymptotic formula does not contain them. A slower sweep, larger $\Delta^2/v$, leaves less population in $|0\rangle$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A Gaussian pulse on a qubit

A qubit with splitting $\omega_0$ is driven at frequency $\omega$, detuned by $\Delta=\omega_0-\omega$, by a Gaussian pulse of peak Rabi frequency $\Omega_0$, width $\tau$, centered at $t_0$. How much population has the pulse moved into $|1\rangle$ by time $t$, on and off resonance?

With $\hbar=1$, the lab-frame Hamiltonian and its form in the frame rotating at $\omega$, after the rotating-wave approximation, are

$$
\hat H=\frac{\omega_0}{2}\,\hat\sigma_z+\Omega(t)\cos\omega t\,\hat\sigma_x\;\longrightarrow\;\frac{\Delta}{2}\,\hat\sigma_z+\frac{\Omega(t)}{2}\,\hat\sigma_x,\qquad \Omega(t)=\Omega_0\,e^{-(t-t_0)^2/2\tau^2},
$$

and the propagator solves $i\,\dot U=\hat H\,U$ with $U(0)=\mathbb 1$.

On resonance the whole $2\times2$ propagator is solved exactly for general parameters; off resonance it is solved numerically. Each panel plots $P(1)$ from $|0\rangle$ together with the pulse $\Omega(t)$, for pulses at $t_0=4\tau$ of total area $A=\sqrt{2\pi}\,\Omega_0\tau$; every $\Omega(t)$ is drawn in units of the $2\pi$ pulse's peak, and time is in units of $\tau$:

```wl
pulseEq[d_, w_] := {upul'[t] == -I (d/2 PauliMatrix[3] + w/2 Exp[-(t - t0)^2/(2 \[Tau]^2)] PauliMatrix[1]) . upul[t], upul[0] == IdentityMatrix[2]};
upulse = Normal[QuantumEvolve[\[CapitalOmega]0/2 Exp[-(t - t0)^2/(2 \[Tau]^2)] QuantumOperator["X"], None, t]["Matrix"]];
pulseNum[a_] := {\[CapitalOmega]0 -> a/Sqrt[2 Pi], \[Tau] -> 1, t0 -> 4};
pulseP1[0, a_] := Abs[upulse[[2, 1]]]^2 /. pulseNum[a];
pulseP1[d_, a_] := NDSolveValue[pulseEq[d, \[CapitalOmega]0] /. pulseNum[a], Abs[Indexed[upul[t], {2, 1}]]^2, {t, 0, 8}];
{pulseDetunings, pulseAreas} = {{0, 0.5, 2}, {{Pi/2, "\[Pi]/2"}, {Pi, "\[Pi]"}, {2 Pi, "2\[Pi]"}}};
pulsePanel[d_, {a_, label_}] := With[{p = pulseP1[d, a]},
    Plot[{p, a/(2 Pi) Exp[-(t - 4)^2/2]}, {t, 0, 8}, PlotRange -> {0, 1}, Frame -> True, FrameLabel -> {"t/\[Tau]", None}, ImageSize -> 300,
     PlotLabel -> Style[Row[{"A = ", label}], 13, FontFamily -> "Helvetica"]]];
panelsP = Outer[pulsePanel, pulseDetunings, pulseAreas, 1];
With[{controlNotes = controlNotes, panelsP = panelsP, pulseDetunings = pulseDetunings},
 Manipulate[Legended[PlotGrid[{panelsP[[pulseK]]}, ImageSize -> 900], Placed[LineLegend[{ColorData[97][1], ColorData[97][2]}, {"P(1)", Row[{"\[CapitalOmega](t), in units of the 2\[Pi] pulse's peak"}]}, LegendLayout -> "Row"], Below]],
 Row[{Control[{{pulseK, 2, "\[Tau]\[CapitalDelta]"}, MapIndexed[First[#2] -> #1 &, pulseDetunings], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"τΔ = ", pulseDetunings[[pulseK]]}], <|1 -> "Resonance: area π flips the qubit fully, 2π brings it back.",
        2 -> "The π pulse stops short of a full flip.",
        3 -> "Every pulse leaves almost nothing in |1⟩ at the end."|>[pulseK]}}]]}]]]
```

On resonance $\hat H$ points along $\hat\sigma_x$ at every instant, so the propagator is the rotation by the area swept so far and a pulse with $A=\pi$ is a full flip. Detuning tilts the rotation axis by an angle that changes along the pulse, so the same pulse moves less population: at $\tau\Delta=0.5$ the $\pi$ pulse stops short of a full flip, and at $\tau\Delta=2$ the pulses leave almost nothing in $|1\rangle$ at the end.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Two spins coupled by exchange: the √SWAP gate

Two electron spins in neighboring quantum dots interact by exchange while the barrier between the dots is lowered. Take an XXZ exchange with in-plane coupling $J$ and axial coupling $J_z$. The first spin is tilted from $|0\rangle$ and the second from $|1\rangle$, both by a polar angle $\vartheta$ toward $+x$. How entangled do they become, and which pulse is the √SWAP gate?

With $\hbar=1$ and Pauli operators $X,Y,Z$ on each spin,

$$
\hat H=J\,(XX+YY)+J_z\,ZZ,\qquad |\psi(0)\rangle=\left(\cos\frac{\vartheta}{2}|0\rangle+\sin\frac{\vartheta}{2}|1\rangle\right)\otimes\left(\sin\frac{\vartheta}{2}|0\rangle+\cos\frac{\vartheta}{2}|1\rangle\right).
$$

For general $J$, $J_z$, $\vartheta$ and $t$ the two-spin state is

```wl
xxzState = FullSimplify[ExpToTrig[QuantumEvolve[J (QuantumOperator["XX"] + QuantumOperator["YY"]) + Jz QuantumOperator["ZZ"],
     QuantumTensorProduct[QuantumState[{Cos[\[CurlyTheta]/2], Sin[\[CurlyTheta]/2]}], QuantumState[{Sin[\[CurlyTheta]/2], Cos[\[CurlyTheta]/2]}]], t]], {J, Jz, t, \[CurlyTheta]} \[Element] Reals];
xxzState["Formula"]
```

At the isotropic point $J_z=J$ the Hamiltonian is $J\,(2\,\mathrm{SWAP}-1)$, and a pulse of length $Jt=\pi/8$ acts on every input as the √SWAP gate, up to a global phase:

```wl
xxzInputs = {QuantumState["00"], QuantumState["01"], QuantumState["10"], QuantumState["11"],
   QuantumTensorProduct[QuantumState[{Cos[\[CurlyTheta]/2], Sin[\[CurlyTheta]/2]}], QuantumState[{Sin[\[CurlyTheta]/2], Cos[\[CurlyTheta]/2]}]]};
Grid[{{Show[QuantumCircuitOperator[{"RootSWAP"}]["Diagram"], ImageSize -> 140],
   Grid[Prepend[{#["Formula"], FullSimplify[QuantumOperator["RootSWAP"][#]]["Formula"]} & /@ xxzInputs, {"input", Row[{TraditionalForm[Sqrt["SWAP"]], " output"}]}], Frame -> All]}},
  Spacings -> 3, ItemSize -> Full]
```

√SWAP leaves $|00\rangle$ and $|11\rangle$ unchanged and turns $|01\rangle$ into an equal superposition of $|01\rangle$ and $|10\rangle$, a maximally entangled state; two such pulses make a full SWAP. Written as $J'\,\mathbf S_1\cdot\mathbf S_2$ with $\mathbf S=\boldsymbol\sigma/2$, the coupling is $J'=4J$, so √SWAP is a pulse of area $\int J'\,dt=\pi/2$.

The figure plots the von Neumann entropy $S=-\mathrm{Tr}\,\rho_1\log_2\rho_1$ of the first spin. Tracing out the second spin leaves a Bloch vector of length $r$, equal to 1 for a product state and 0 for a maximally entangled one, and $S$ is the binary entropy of $(1+r)/2$. Time is in units of $1/J$:

```wl
xxzBloch = With[{bv = QuantumPartialTrace[xxzState, {2}]["BlochVector"]},
  FullSimplify[Sqrt[Simplify[ComplexExpand[bv . bv], {J, Jz, t, \[CurlyTheta]} \[Element] Reals]], {J, Jz, t, \[CurlyTheta]} \[Element] Reals]];
xxzH2[b_?NumericQ] := With[{q = (1 + Min[b, 1])/2}, If[q == 1, 0, -q Log2[q] - (1 - q) Log2[1 - q]]];
{xxzTilts, xxzAxials} = {{0, Pi/4, Pi/2}, {0, 1, 2}};
xxzPanel[jz_] := Labeled[Plot[Evaluate[xxzH2[xxzBloch /. {J -> 1, Jz -> jz, \[CurlyTheta] -> #}] & /@ xxzTilts], {t, 0, Pi/2}, PlotRange -> {-0.02, 1.02},
    FrameLabel -> {"J t", "S (bits)"}], Row[{Subscript["J", "z"], "/J = ", jz}], Top];
Legended[PlotGrid[{xxzPanel /@ xxzAxials}, ImageSize -> 650],
  Placed[LineLegend[ColorData[97] /@ Range[Length[xxzTilts]], Row[{"\[CurlyTheta] = ", #}] & /@ xxzTilts, LegendLayout -> "Row"], Below]]
```

From $|01\rangle$ the excitation swaps between the spins at angular frequency $4J$, so the entropy reaches one bit whenever the excitation is shared equally, whatever $J_z$; in the middle panel that first maximum, at $Jt=\pi/8$, is the √SWAP pulse, and the return to zero at $Jt=\pi/4$ is the SWAP. Tilting the spins puts weight on $|00\rangle$ and $|11\rangle$, where $J_z$ acts, so the curves change with $J_z$. At the isotropic point $J_z=J$ the spins tilted to $\vartheta=\pi/2$ both point along $+x$, a symmetric product state that $\hat H$ leaves unchanged, so they never entangle.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A coherent state in a harmonic oscillator

A field mode of frequency $\omega$ starts in the coherent state $|\alpha\rangle$. Does it stay coherent, with and without a Kerr nonlinearity $\chi$?

With $\hbar=1$ and $\hat n=\hat a^\dagger\hat a$, the harmonic and Kerr Hamiltonians, the latter $\omega\hat n+\chi\hat n^2$ written in the frame rotating at $\omega$, and the expected harmonic answer are

$$
\hat H=\omega\left(\hat n+\frac12\right),\qquad \hat H_K=\chi\,\hat n^2,\qquad e^{-i\hat Ht}|\alpha\rangle=e^{-i\omega t/2}\,|\alpha e^{-i\omega t}\rangle .
$$

Both propagators, for general parameters and $t$ on 16 Fock levels, act on the unnormalized $|\alpha\rangle$ with general $\alpha$, and the harmonic answer is checked amplitude by amplitude. The figure plots the Wigner function $W(x,p)$, with $x+ip=\sqrt2\,\alpha$, of the evolved state at $\alpha=2$, every panel on one color scale from $-1/\pi$ to $1/\pi$, the bounds of $W$:

```wl
oscN = SuperDagger[AnnihilationOperator[]] @ AnnihilationOperator[];
oscAmps[h_] := (QuantumEvolve[h, None, t] @ CoherentState["Normalized" -> False])["AmplitudesList"];
{oscHarm, oscKerr} = {oscAmps[\[Omega] (oscN + 1/2)], oscAmps[\[Chi] oscN @ oscN]};
oscSameQ = Simplify[oscHarm == E^(-I \[Omega] t/2) CoherentState["Normalized" -> False][\[FormalAlpha] E^(-I \[Omega] t)]["AmplitudesList"]];
oscAxis = Range[-4.5, 4.5, 0.1];
oscSpecs = {{oscHarm, \[Omega], #} & /@ {0, Pi/3, 2 Pi/3, Pi}, {oscKerr, \[Chi], #} & /@ {Pi/16, Pi/4, Pi/2, Pi}};
oscW[{amps_, par_, wt_}] := With[{w = WignerRepresentation[QuantumState[N[Normalize[amps /. {\[FormalAlpha] -> 2, par -> 1, t -> wt}]], 16], {-4.5, 4.5}, {-4.5, 4.5}, "GridSize" -> 91]},
   Outer[w[#2, #1] &, oscAxis, oscAxis]];
oscData = Map[oscW, oscSpecs, {2}];
oscColors = Blend["WL14DefaultDensityGradient", (1 + Pi #)/2] &;
oscPanels = MapThread[ListDensityPlot[#1, DataRange -> {{-4.5, 4.5}, {-4.5, 4.5}}, PlotRange -> {-1/Pi, 1/Pi}, ColorFunction -> oscColors, ColorFunctionScaling -> False,
     FrameLabel -> {"x", "p"}, ImageSize -> 220, PlotLabel -> Style[Row[{#2[[2]], " t = ", TraditionalForm[#2[[3]]]}], 13, FontFamily -> "Helvetica"]] &, {oscData, oscSpecs}, 2];
Labeled[Legended[Grid[oscPanels], BarLegend[{oscColors, {-1/Pi, 1/Pi}}, LegendLabel -> "W"]],
  Style[Row[{Superscript["e", "\[Minus]iHt"], "|\[Alpha]\[RightAngleBracket] = ", Superscript["e", "\[Minus]i\[Omega]t/2"],
    "|\[Alpha]", Superscript["e", "\[Minus]i\[Omega]t"], "\[RightAngleBracket] for all 16 amplitudes: ", oscSameQ}], 13, FontFamily -> "Helvetica"], Top]
```

Under $\hat H$ the identity holds for every $\alpha$, $\omega$ and $t$, phase included: the round Gaussian moves clockwise on a circle of radius $\sqrt2\,|\alpha|$ without changing shape. The Kerr term turns the phase of level $n$ by $\chi n^2t$, so the Gaussian shears into a crescent, splits into four and then two copies at $\chi t=\pi/4$ and $\pi/2$, and is a coherent state again, reflected to $-\alpha$, at $\chi t=\pi$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The Mandelstam-Tamm bound for any drive

A quantum system is driven by an arbitrary time-dependent Hamiltonian. Can its state ever move farther from where it started than its accumulated energy spread allows?

With $\hbar=1$ and a Hamiltonian $\hat H(t)$ of undetermined entries,

$$
\frac{d}{dt}|\psi\rangle=-i\hat H|\psi\rangle,\qquad \frac{d}{dt}\langle\psi|=i\langle\psi|\hat H,\qquad \langle\dot\psi|\dot\psi\rangle-|\langle\psi|\dot\psi\rangle|^2=\Delta E^2 .
$$

The third relation equates the squared Fubini-Study speed with the energy variance, which bounds the distance $\arccos|\langle\psi_0|\psi_t\rangle|$ by the path length $\int_0^t\Delta E\,dt'$, the Mandelstam-Tamm bound in the geometric form of Anandan and Aharonov. For the runs, $\hat H(t)=h_0\mathbb 1+h_x\hat\sigma_x+h_y\hat\sigma_y+h_z\hat\sigma_z$ on a qubit with random amplitudes and frequencies of order $\epsilon$, and the constant drive $\hat H=\epsilon\,\hat\sigma_x$.

The identity is checked on a three-level system with every entry of $\hat H$ and the state general, using the Schrödinger equation only as a rule for time derivatives; three random drives are then integrated from $|0\rangle$ in units of $1/\epsilon$, with the path length dashed:

```wl
ehH = Array[ehh[##][t] &, {3, 3}];
{ehKet, ehBra} = {Array[ehc[#][t] &, 3], Array[ehb[#][t] &, 3]};
ehRules = Join[Thread[D[ehKet, t] -> -I ehH . ehKet], Thread[D[ehBra, t] -> I ehBra . ehH]];
speedResidual = Simplify[((D[ehBra, t] . D[ehKet, t] - (ehBra . D[ehKet, t]) (D[ehBra, t] . ehKet)) /. ehRules) - (ehBra . ehH . ehH . ehKet - (ehBra . ehH . ehKet)^2)];
mtDrive[seed_] := Total[MapThread[(#1[[1]] + #1[[2]] Cos[3 #1[[3]] s + 2 Pi #1[[4]]]) #2 &,
    {BlockRandom[SeedRandom[seed]; RandomReal[{-1, 1}, {4, 4}]], PauliMatrix[Range[0, 3]]}]];
mtRun[hn_] := With[{psi = {ehC1[s], ehC2[s]}},
    NDSolveValue[{D[psi, s] == -I hn . psi, (psi /. s -> 0) == {1, 0},
      ehLen'[s] == Sqrt[Abs[Conjugate[psi] . hn . hn . psi - (Conjugate[psi] . hn . psi)^2]], ehLen[0] == 0},
      {ArcCos[Min[1, Abs[ehC1[s]]]], ehLen[s]}, {s, 0, 6}]];
mtRuns = mtRun /@ Append[mtDrive /@ {1, 2, 3}, PauliMatrix[1]];
Legended[Show[Plot[Evaluate[First /@ mtRuns], {s, 0, 6}, PlotRange -> All],
  Plot[Evaluate[Last /@ mtRuns], {s, 0, 6}, PlotStyle -> Dashed, PlotRange -> All],
  PlotRange -> {0, All}, Frame -> True, FrameLabel -> {"\[Epsilon] t", Row[{"arccos|\[LeftAngleBracket]", Subscript["\[Psi]", 0], "|", Subscript["\[Psi]", "t"], "\[RightAngleBracket]|"}]}, ImageSize -> 440,
  PlotLabel -> Style[Row[{"three levels:  speed\.b2 \[Minus] \[CapitalDelta]E\.b2 = ", speedResidual}], 13, FontFamily -> "Helvetica"]],
 Column[{LineLegend[ColorData[97] /@ Range[4], {"drive 1", "drive 2", "drive 3", Row[{"constant ", Subscript["\[Sigma]", "x"]}]}],
   LineLegend[{Directive[Gray, Dashed]}, {"path length \[Integral]\[CapitalDelta]E dt"}]}]]
```

The residual vanishes for every drive and state, and nothing in the algebra uses the dimension, so no drive can move the state farther than its path length. Along each random drive the distance stays below its dashed path length; it can turn back toward $|0\rangle$ while the path length only grows. A constant drive between two levels runs along the bound, distance equal to path length, until the state is orthogonal to where it started.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A spin coherent state

A spin $j$ starts in $|j,j\rangle$, pointing along $+z$, and is rotated to point along the direction $\hat n$ with polar angle $\theta$ and azimuth $\varphi$. How is the rotated spin spread over the levels $m$ of $\hat J_z$?

With $\hat J_z|j,m\rangle=m|j,m\rangle$, the spin coherent state and its level populations are

$$
|j,\hat n\rangle=e^{-i\varphi\hat J_z}e^{-i\theta\hat J_y}|j,j\rangle,\qquad P(m)=|\langle j,m|j,\hat n\rangle|^2=\left|d^{\,j}_{mj}(\theta)\right|^2,
$$

where $d^{\,j}_{m'm}(\theta)=\langle j,m'|e^{-i\theta\hat J_y}|j,m\rangle$ is the Wigner small-$d$ matrix; $\varphi$ only multiplies each amplitude by a phase.

Applying $e^{-i\theta\hat J_y}$ to $|j,j\rangle$ for general $\theta$ gives $P(m)$, checked against the binomial law; the figure plots $P(m)$ against $m/j$, with the Gaussian of the same mean $j\cos\theta$ and variance $\frac j2\sin^2\theta$ dashed:

```wl
spinCohP[j_] := ComplexExpand[Abs[Normal[(QuantumOperator["WignerD"[j, -\[Theta]]] @ QuantumState[UnitVector[2 j + 1, 2 j + 1], 2 j + 1])["StateVector"]]]^2];
{spins, polars} = {{2, 10, 40}, {Pi/6, Pi/2, 5 Pi/6}};
spinCoh = AssociationMap[spinCohP, spins];
binomialQ = And @@ (Simplify[spinCoh[#] == Table[Binomial[2 #, # + m] Cos[\[Theta]/2]^(2 (# + m)) Sin[\[Theta]/2]^(2 (# - m)), {m, -#, #}], 0 < \[Theta] < Pi] & /@ spins);
spinPanel[j_] := Show[ListLinePlot[Table[Transpose[{Range[-j, j]/j, spinCoh[j] /. \[Theta] -> th}], {th, polars}], PlotMarkers -> Automatic, PlotRange -> All,
     PlotLegends -> (Row[{"\[Theta] = ", #}] & /@ polars)],
    Plot[Evaluate[PDF[NormalDistribution[j Cos[#], Sqrt[j/2] Sin[#]], j mj] & /@ polars], {mj, -1, 1}, PlotStyle -> Dashed, PlotRange -> All],
    PlotRange -> All, Axes -> False, Frame -> True, FrameLabel -> {"m/j", "P(m)"}, PlotLabel -> Row[{"j = ", j}], ImageSize -> 300];
spinPanels = spinPanel /@ spins;
Labeled[Legended[Grid[{First /@ spinPanels}], legendBelow[Last[First[spinPanels]]]],
  Style[Row[{"P(m) = ", TraditionalForm[HoldForm[Binomial[2 j, j + m] Cos[\[Theta]/2]^(2 (j + m)) Sin[\[Theta]/2]^(2 (j - m))]], " for 0 < \[Theta] < \[Pi] at j = 2, 10, 40: ", binomialQ}],
    13, FontFamily -> "Helvetica"], Top]
```

The populations are binomial: the spin-$j$ coherent state is $2j$ spin-$\frac12$ particles all pointing along $\hat n$, each found up with probability $\cos^2(\theta/2)$. As $j$ grows the binomial approaches the dashed Gaussian centered at $m=j\cos\theta$, and its width relative to $j$ shrinks as $1/\sqrt j$, so a large spin points like a classical arrow.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The Hamiltonian behind a chirped rotation

A qubit should follow the trajectory $U(t)=R_Z(\beta t^2)\,R_X(\Omega t)$: a rotation about $x$ at rate $\Omega$, followed by a $z$ rotation whose angle grows quadratically at chirp rate $\beta$. What control Hamiltonian drives it?

With $\hbar=1$, Pauli matrices $X,Y,Z$ and $R_Z(\vartheta)=e^{-i\vartheta Z/2}$, $R_X(\vartheta)=e^{-i\vartheta X/2}$, a propagator obeys $i\dot U=\hat HU$, so the Hamiltonian is $\hat H(t)=i\,\dot U(t)\,U^\dagger(t)$, written as $\hat H=h_x X+h_y Y+h_z Z$.

Differentiating $U(t)$ gives $i\dot UU^\dagger$, whose three Pauli coefficients are read off, and evolving under them is checked to return $U(t)$; units of $\Omega$, time in units of $1/\Omega$:

```wl
hfU = QuantumOperator["RZ"[β t^2]] @ QuantumOperator["RX"[Ω t]];
hfField = FullSimplify[ComplexExpand[#]] & /@ (I D[hfU, t] @ hfU["Dagger"])["PauliDecompose"];
hfBackQ = FullSimplify[Normal[QuantumEvolve[Total[KeyValueMap[#2 QuantumOperator[#1] &, hfField]], None, t]["Matrix"]] == Normal[hfU["Matrix"]], {β, Ω, t} ∈ Reals];
hfPanel[b_] := Plot[Evaluate[Lookup[hfField, {"X", "Y", "Z"}] /. {Ω -> 1, β -> b}], {t, 0, 6}, PlotRange -> All,
   PlotLegends -> {Subscript["h", "x"], Subscript["h", "y"], Subscript["h", "z"]}, Frame -> True, FrameLabel -> {"Ω t", "coefficient / Ω"},
   PlotLabel -> Row[{"β/", Superscript["Ω", 2], " = ", b}], ImageSize -> 300];
hfPanels = hfPanel /@ {0.05, 0.2, 0.5};
Labeled[Legended[PlotGrid[{First /@ hfPanels}, ImageSize -> 900], legendBelow[Last[First[hfPanels]]]],
 Style[Row[Append[Riffle[MapThread[Row[{Subscript["h", #1], " = ", TraditionalForm[#2]}] &, {{"x", "y", "z"}, Lookup[hfField, {"X", "Y", "Z"}]}], ",    "],
   Row[{";    evolving under H returns U(t): ", hfBackQ}]]], 13, FontFamily -> "Helvetica"], Top]
```

The $z$ field splits the levels by $2\beta t$, exactly the instantaneous frequency of the transverse field turning with phase $\beta t^2$, so the chirped drive stays resonant at every instant. In the frame that turns with it the qubit sees a constant field $\Omega/2$ along $x$, which is the rotation $R_X(\Omega t)$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Stern-Gerlach magnets in sequence

A beam of spin-$j$ atoms meets three Stern-Gerlach magnets. The first, along $z$, lets only its top beam $m=j$ through; the second, tilted by $\theta$ from $z$, again lets only its top beam through; the third, along $z$, splits what arrives into its $2j+1$ beams. What fraction of the atoms that leave the first magnet comes out of each beam of the third?

With $\hbar=1$, a magnet along $\hat n$ projects onto the eigenstates $|\hat n,m\rangle$ of $\hat n\cdot\hat{\mathbf J}$. Rotating the whole setup about $z$ puts the second axis at $\hat n=(\sin\theta,0,\cos\theta)$, so $|\hat n,j\rangle=e^{-i\theta\hat J_y}|z,j\rangle$, and Born's rule applied twice gives

$$
P(m)=\left|\langle z,j|\hat n,j\rangle\right|^2\left|\langle z,m|\hat n,j\rangle\right|^2=\left|d^{\,j}_{jj}(\theta)\right|^2\left|d^{\,j}_{mj}(\theta)\right|^2,\qquad d^{\,j}_{m'm}(\theta)=\langle z,m'|e^{-i\theta\hat J_y}|z,m\rangle .
$$

$|z,j\rangle$ is rotated by $e^{-i\theta\hat J_y}$ for general $\theta$, for $j=1/2$, $1$ and $3/2$:

```wl
sgFractions[j_] := With[{p = QuantumOperator["WignerD"[j, -θ]][QuantumState[UnitVector[2 j + 1, 2 j + 1], 2 j + 1]]["ProbabilitiesList"]},
   FullSimplify[Last[p] p, θ ∈ Reals]];
sgPanel[j_] := With[{fr = sgFractions[j]},
   Plot[Evaluate[Append[Reverse[fr], Total[fr]]], {θ, 0, π}, PlotRange -> All, PlotStyle -> Append[Table[Automatic, 2 j + 1], Dashed],
    PlotLegends -> Placed[Append[Table[Row[{"m = ", m}], {m, j, -j, -1}], "passes magnet 2"], Below],
    Frame -> True, FrameLabel -> {"θ", "fraction of atoms"}, FrameTicks -> {{Automatic, None}, {{#, Style[TraditionalForm[#], FractionBoxOptions -> {Beveled -> True}]} & /@ Range[0, π, π/4], None}},
    PlotLabel -> Style[Row[{"j = ", j, ":   P(m = \[Minus]j) = ", TraditionalForm[First[fr]]}], 13, FontFamily -> "Helvetica"], ImageSize -> 330]];
sgQ = And @@ (FullSimplify[sgFractions[#] == Table[Binomial[2 #, # + m] Cos[θ/2]^(4 # + 2 (# + m)) Sin[θ/2]^(2 (# - m)), {m, -#, #}], 0 < θ < π] & /@ {1/2, 1, 3/2});
Labeled[PlotGrid[{sgPanel /@ {1/2, 1, 3/2}}, ImageSize -> 990],
  Style[Row[{"P(m) = ", TraditionalForm[HoldForm[Binomial[2 j, j + m] Cos[θ/2]^(4 j + 2 (j + m)) Sin[θ/2]^(2 (j - m))]], " at j = 1/2, 1, 3/2: ", sgQ}], 13, FontFamily -> "Helvetica"], Top]
```

With the second magnet aligned with the first, every atom stays in the top beam. Tilting it refills beams the first magnet had emptied, the bottom beam included, even though the second magnet only removes atoms. The bottom beam carries $(\frac12\sin\theta)^{4j}$, largest when the middle magnet is perpendicular and exponentially weaker for larger spin.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The spin-1 NV center in a tilted magnetic field

The ground state of a nitrogen-vacancy center in diamond is a spin $S=1$. The crystal field lifts $m_s=\pm1$ above $m_s=0$ by the zero-field splitting $D$, strain adds a transverse anisotropy $E$, and a magnetic field $B$, tilted by $\vartheta$ from the defect axis $z$, couples through the electron's gyromagnetic ratio $\gamma$. Which level crossings survive strain and a tilted field?

With $\hbar=1$ and $\hat S_x,\hat S_y,\hat S_z$ the spin-1 matrices,

$$
\hat H=D\,\hat S_z^2+E\left(\hat S_x^2-\hat S_y^2\right)+\gamma B\left(\cos\vartheta\,\hat S_z+\sin\vartheta\,\hat S_x\right).
$$

The untilted spectrum is in closed form for general $D$, $E$ and $\gamma B$; the figure plots the three energy levels against the field for $E/D=0,\,0.1$ and $\vartheta=0,\,5^\circ,\,30^\circ$, in units of $D$:

```wl
{nvSx, nvSy, nvSz} = QuantumOperator /@ {"JX"[1], "JY"[1], "JZ"[1]};
nvMatrix = Normal[(nvD nvSz @ nvSz + nvE (nvSx @ nvSx - nvSy @ nvSy) + nvB (Cos[nvTheta] nvSz + Sin[nvTheta] nvSx))["MatrixRepresentation"]];
nvAxial = Simplify[Eigenvalues[nvMatrix /. nvTheta -> 0]];
nvCross = nvB /. First[Solve[Equal @@ Take[nvAxial, 2] && nvB > 0 && nvD > nvE > 0, nvB]];
nvLevels[b_?NumericQ, e_, th_] := Sort[Eigenvalues[N[nvMatrix /. {nvD -> 1, nvB -> b, nvE -> e, nvTheta -> th}]]];
nvLevel[k_, b_?NumericQ, e_, th_] := nvLevels[b, e, th][[k]];
nvPanel[e_, th_] := Plot[Evaluate[Table[nvLevel[k, b, e, th], {k, 3}]], {b, 0, 2}, PlotRange -> All, Frame -> True, Axes -> False, FrameLabel -> {"\[Gamma]B / D", "energy / D"},
   PlotLabel -> Row[{"E/D = ", e, ",   \[CurlyTheta] = ", th}], ImageSize -> 260];
Labeled[Grid[Outer[nvPanel, {0, 0.1}, {0, 5 Degree, 30 Degree}]],
  Style[Row[{"\[CurlyTheta] = 0:  levels ", TraditionalForm[nvAxial /. {nvD -> "D", nvE -> "E", nvB -> HoldForm[\[Gamma] B]}],
    ",   crossing at \[Gamma]B = ", TraditionalForm[Normal[nvCross] /. {nvD -> "D", nvE -> "E"}]}], 13, FontFamily -> "Helvetica"], Top]
```

Strain couples only $m_s=+1$ to $m_s=-1$, so it opens their crossing at zero field into a gap $2E$ but leaves the crossing of the lower level with $m_s=0$, moved to a slightly lower field, intact. A tilted field mixes $m_s=0$ with $m_s=\pm1$ and turns the crossing into an avoided one, with a gap that widens with the tilt.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A five-site Heisenberg ring split into symmetry sectors

Five spins $\frac12$ sit on a ring with antiferromagnetic exchange $J>0$ between neighbors. The Hamiltonian commutes with the total magnetization $\hat M=\sum_j\hat S^z_j$ and with the translation $\hat T$ that moves every spin one site along the ring, whose eigenvalues are $e^{ik}$ with $k=2\pi m/5$, $m=-2,\dots,2$. Which magnetization and momentum does the ground state carry?

With $\hat{\mathbf S}_j=\hat{\boldsymbol\sigma}_j/2$, $|0\rangle$ as spin up, and site 6 identified with site 1,

$$
\hat H=J\sum_{j=1}^{5}\hat{\mathbf S}_j\cdot\hat{\mathbf S}_{j+1},\qquad [\hat H,\hat M]=[\hat H,\hat T]=[\hat M,\hat T]=0 ;
$$

flipping every spin commutes with $\hat H$ and sends $\hat M\to-\hat M$, so the sectors with $M<0$ repeat those with $M>0$.

On the 32-dimensional space each joint eigenspace of $\hat M$ and $\hat T$ gets an exact orthonormal basis, and $\hat H$ is diagonalized in each in closed form; the figure plots $|\hat H|$ in the product basis, $|\hat H|$ in the basis sorted by $(M,k)$, and the energies of each sector, in units of $J$:

```wl
ringPairs = Table[{j, Mod[j, 5] + 1}, {j, 5}];
ringH = Normal[(Total[QuantumOperator @@@ Tuples[{{"XX", "YY", "ZZ"}, ringPairs}]]/4)["Matrix"]];
ringT = Normal[QuantumOperator["Permutation"[ConstantArray[2, 5], Cycles[{Range[5]}]]]["Matrix"]];
ringM = Diagonal[Normal[(Total[QuantumOperator["Z", {#}] & /@ Range[5]]/2)["Matrix"]]];
ringBasis[mm_, m_] := With[{p = Simplify[ComplexExpand[Total[Exp[-2 Pi I m #/5] MatrixPower[ringT, #] & /@ Range[0, 4]]/5]]},
   Normalize /@ DeleteDuplicatesBy[DeleteCases[Transpose[p][[Flatten[Position[ringM, mm]]]], {0 ..}], Unitize]];
ringSectors = DeleteCases[AssociationMap[ringBasis @@ # &, Tuples[{Range[5/2, -5/2, -1], Range[-2, 2]}]], {}];
ringV = Join @@ Values[ringSectors];
ringE = FullSimplify[Eigenvalues[Conjugate[#] . ringH . Transpose[#]]] & /@ ringSectors;
ringMs = {1/2, 3/2, 5/2};
Labeled[Row[{ArrayPlot[Abs[ringH], Frame -> True, Axes -> False, FrameTicks -> None, PlotLabel -> "product basis", ImageSize -> 220],
   ArrayPlot[Abs[N[Conjugate[ringV] . ringH . Transpose[ringV]]], Frame -> True, Axes -> False, FrameTicks -> None, PlotLabel -> "sorted by (M, k)", ImageSize -> 220],
   ListPlot[Table[Catenate[KeyValueMap[Thread[{Last[#1], N[#2]}] &, KeySelect[ringE, First[#] == mm &]]], {mm, ringMs}],
    PlotMarkers -> {{"\[EmptyCircle]", 22}, {"\[EmptySquare]", 14}, {"\[FilledCircle]", 7}}, Frame -> True, PlotRange -> {{-2.5, 2.5}, All}, Axes -> False,
    FrameLabel -> {TraditionalForm[HoldForm[5 k/(2 π)]], "E / J"}, ImageSize -> 300, PlotLegends -> Placed[Row[{"M = ", #}] & /@ ringMs, Below]]}, "   "],
  Style[Row[{Length[ringSectors], " nonempty sectors;  ground-state energy ", TraditionalForm[First[MinimalBy[Catenate[Values[ringE]], N]] J]}], 13, FontFamily -> "Helvetica"], Top]
```

The 32 levels fall into blocks no larger than $2\times2$, one for each nonempty pair $(M,k)$, so every energy is a root of a quadratic. The ground state sits at $M=\pm\frac12$ and $k=\pm2\pi/5$, four degenerate states. Every level of a larger $M$ reappears at the same $k$ in each smaller $M$, as the total-spin multiplets of a rotation-invariant $\hat H$ require.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A variational upper bound on the ground-state energy

Six spins on a ring have a ferromagnetic Ising coupling $J$ along $z$ and sit in a transverse field $h$ along $x$. The trial state tilts every spin by the same angle $\theta$ from $|0\rangle$ toward $|1\rangle$, a product state with no entanglement. How close does the best such state come to the true ground-state energy $E_0$?

With $Z_7\equiv Z_1$, the Hamiltonian, the trial state and the Rayleigh-Ritz bound are

$$
\hat H=-J\sum_{j=1}^{6}Z_jZ_{j+1}-h\sum_{j=1}^{6}X_j,\qquad |\theta\rangle=\left(\cos\frac\theta2\,|0\rangle+\sin\frac\theta2\,|1\rangle\right)^{\otimes6},\qquad E(\theta)=\langle\theta|\hat H|\theta\rangle\ge E_0 .
$$

$E(\theta)$ for general $\theta$, $J$ and $h$ and its minimum are in closed form (marked: $\sin\theta^*=h/2J$ below $h=2J$, $\theta^*=\pi/2$ above), against $E_0$ from the Jordan-Wigner closed form for the ring (dashed), both per spin in units of $J$:

```wl
isingH = -isingJ Total[QuantumOperator["ZZ", {#, Mod[#, 6] + 1}] & /@ Range[6]] - hx Total[QuantumOperator["X", {#}] & /@ Range[6]];
isingTrial = QuantumTensorProduct @@ ConstantArray[QuantumState[{Cos[isingTheta/2], Sin[isingTheta/2]}], 6];
isingE = FullSimplify[(isingTrial["Dagger"] @ isingH @ isingTrial)["Scalar"]/6, isingTheta ∈ Reals];
isingStar = Piecewise[{{ArcSin[hx/(2 isingJ)], hx < 2 isingJ}}, Pi/2];
isingEStar = FullSimplify[isingE /. isingTheta -> isingStar, isingJ > 0 && hx > 0];
isingE0 = -Total[Sqrt[isingJ^2 + hx^2 - 2 isingJ hx Cos[#]] & /@ (Pi Range[-5, 5, 2]/6)]/6;
isingFields = {0.5, 1, 2, 4};
Show[Plot[Evaluate[isingE /. {isingJ -> 1, hx -> #} & /@ isingFields], {isingTheta, 0, Pi}, PlotRange -> All, PlotLegends -> (Row[{"h/J = ", #}] & /@ isingFields)],
 Plot[Evaluate[isingE0 /. {isingJ -> 1, hx -> #} & /@ isingFields], {isingTheta, 0, Pi}, PlotStyle -> Dashed, PlotRange -> All],
 ListPlot[{{isingStar, isingEStar}} /. {isingJ -> 1, hx -> #} & /@ isingFields, PlotMarkers -> {Automatic, 10}],
 PlotRange -> {{0, Pi}, {-4.2, -0.4}}, Frame -> True, Axes -> False, FrameLabel -> {"\[Theta]", "energy per spin / J"}, ImageSize -> 420,
 PlotLabel -> Style[With[{pw = isingEStar /. {isingJ -> "J", hx -> "h"}}, Row[{"best product state:  E(\[Theta]*)/6 = ", TraditionalForm[pw[[1, 1, 1]]],
   " for h < 2J,   ", TraditionalForm[Last[pw]], " for h \[GreaterEqual] 2J"}]], 13, FontFamily -> "Helvetica"]]
```

Each trial curve stays above its dashed line, as the bound requires, and its marked minimum is the best product state. That state turns fully along $x$ at $h=2J$, twice the field $h=J$ where the infinite chain changes phase. The gap at the minimum, the energy a product state cannot reach, is tiny at $h/J=0.5$, grows up to $h/J=2$, and shrinks again at $h/J=4$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Fermi's golden rule from a level coupled to a band

A discrete level $|i\rangle$ at energy zero couples with the same matrix element $V$ to each level $|k\rangle$ of a band, levels spaced by $\delta$ from $-W/2$ to $W/2$. First-order perturbation theory predicts that $|i\rangle$ empties at the golden-rule rate $\Gamma$. When does the exact population of $|i\rangle$ follow $e^{-\Gamma t}$?

With $\hbar=1$ and $E_k=k\delta$ for $k=-K,\dots,K$, $W=2K\delta$,

$$
\hat H=\sum_kE_k|k\rangle\langle k|+V\sum_k\left(|i\rangle\langle k|+|k\rangle\langle i|\right),\qquad 1-P_i(t)\approx\sum_k\frac{4V^2\sin^2(E_kt/2)}{E_k^2}\;\longrightarrow\;\Gamma t,\qquad \Gamma=\frac{2\pi V^2}{\delta},
$$

where the limit treats the band as a continuum of density $1/\delta$.

Diagonalizing $\hat H$, with $V$ set by $\Gamma$, gives $P_i(t)=\left|\sum_n|\langle n|i\rangle|^2e^{-iE_nt}\right|^2$ as an exact finite sum of oscillating terms in $t$ over its eigenstates $|n\rangle$, compared with $e^{-\Gamma t}$ (dashed), with time in units of $1/\Gamma$:

```wl
fgrH[gd_, wg_] := With[{kk = Round[wg gd/2], fgrV = Sqrt[1/(2 Pi gd)]},
   N[Normal[SparseArray[{{1, j_} /; j > 1 -> fgrV, {j_, 1} /; j > 1 -> fgrV, {j_, j_} /; j > 1 -> (j - kk - 2)/gd}, {2 kk + 2, 2 kk + 2}]]]];
fgrP[gd_, wg_] := With[{es = Eigensystem[fgrH[gd, wg]]}, Abs[(Abs[es[[2, All, 1]]]^2) . Exp[-I es[[1]] t]]^2];
fgrPanel[wg_, gd_] := Show[Plot[Evaluate[fgrP[gd, wg]], {t, 0, 15}, PlotRange -> All], Plot[Exp[-t], {t, 0, 15}, PlotStyle -> Dashed, PlotRange -> All],
   PlotRange -> {0, 1.02}, Frame -> True, Axes -> False, FrameLabel -> {"\[CapitalGamma] t", Subscript["P", "i"]},
   PlotLabel -> Row[{"\[CapitalGamma]/\[Delta] = ", gd, ",   W/\[CapitalGamma] = ", wg}], ImageSize -> 280];
Grid[Outer[fgrPanel, {4, 40}, {0.5, 2, 8}]]
```

In the wide band the population follows $e^{-\Gamma t}$ until $t=2\pi/\delta$, when the levels come back into phase and return part of it; the smaller $\Gamma/\delta$, the earlier this revival: at $\Gamma/\delta=0.5$ it repeats several times within the plotted time, and at $\Gamma/\delta=8$ it comes after it. The narrow band breaks the rule at short times: the population starts flat, stays above $e^{-\Gamma t}$, then falls below it.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### An atom in a thermal cavity field: where the populations settle

A two-level atom, frequency $\omega_a$, starts with excited-state population $c$ in a cavity of frequency $\omega_c$ whose field is thermal with mean photon number $\bar n$, and couples to it at strength $g$. On average over long times, what ratio of excited to ground population does the atom settle at?

With $\hbar=1$, $|e\rangle=|0\rangle$, $\hat\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$ and $\Delta=\omega_a-\omega_c$, the Jaynes-Cummings Hamiltonian and its form in the frame rotating at $\omega_c$ are

$$
\hat H=\omega_c\,\hat a^\dagger\hat a+\frac{\omega_a}{2}\hat\sigma_z+g\left(\hat\sigma_-\hat a^\dagger+\hat\sigma_+\hat a\right)\;\longrightarrow\;\frac\Delta2\hat\sigma_z+g\left(\hat\sigma_-\hat a^\dagger+\hat\sigma_+\hat a\right),\qquad \rho_\mathrm{field}=\sum_{n\ge0}\frac{\bar n^{\,n}}{(\bar n+1)^{n+1}}|n\rangle\langle n| .
$$

$\hat H$ couples $|e,n\rangle$ only to $|g,n+1\rangle$, and the long-time average keeps only the part of $\rho(0)$ diagonal in the eigenbasis of each such pair. An atomic coherence links $|e,n\rangle$ to $|g,n\rangle$, which sit in different pairs, so it drops out, and the atom starts as $c|e\rangle\langle e|+(1-c)|g\rangle\langle g|$.

Each pair's populations, averaged from its eigenvectors and summed over the thermal distribution, give the closed form (curves); the time average of $\rho(0)$ in the eigenbasis of $\hat H$ on 100 Fock levels, for general $\bar n$, gives the markers; $\Delta$ is in units of $g$:

```wl
jctFromE[Δ_, m_] = Simplify[Total[#[[1]]^4/(# . #)^2 & /@ Eigenvectors[{{Δ/2, Sqrt[m + 1]}, {Sqrt[m + 1], -Δ/2}}]], m >= 0 && Δ ∈ Reals];
jctFromG[Δ_, m_] = Simplify[Total[#[[1]]^2 #[[2]]^2/(# . #)^2 & /@ Eigenvectors[{{Δ/2, Sqrt[m]}, {Sqrt[m], -Δ/2}}]], m > 0 && Δ ∈ Reals];
jctPe = Simplify[c Sum[nb^m/(nb + 1)^(m + 1) jctFromE[Δ, m], {m, 0, Infinity}] + (1 - c) Sum[nb^m/(nb + 1)^(m + 1) jctFromG[Δ, m], {m, 1, Infinity}], nb > 0 && Δ ∈ Reals];
jctRatio = jctPe/(1 - jctPe);
jctA = AnnihilationOperator[100, {2}]; jctLower = QuantumOperator["-"];
jctQF[Δ_] := With[{es = Eigensystem[N[Normal[(Δ/2 QuantumOperator["Z"] + jctLower @ SuperDagger[jctA] + SuperDagger[jctLower] @ jctA)["Matrix"]]]]},
   With[{w = Total[Abs[Transpose[es[[2, #]]] . Conjugate[es[[2, #]]]]^2 & /@ GatherBy[Range[200], Round[es[[1, #]], 10^-8] &]],
     ρ0 = Diagonal[Normal[QuantumTensorProduct[QuantumState[{{c, 0}, {0, 1 - c}}], ThermalState[nb, 100]]["DensityMatrix"]]]},
    #/(1 - #) &[Total[w[[1 ;; 100]]] . ρ0]]];
jctMarks = AssociationMap[jctQF, {0, 2, 5}];
jctPanel[cv_] := Show[Plot[Evaluate[jctRatio /. {c -> cv, Δ -> #} & /@ {0, 2, 5}], {nb, 0, 6}, PlotRange -> All, PlotLegends -> (Row[{"Δ/g = ", #}] & /@ {0, 2, 5})],
   ListPlot[Table[{x, jctMarks[#] /. {nb -> x, c -> cv}}, {x, {0.5, 1, 2, 3, 4.5, 6}}] & /@ {0, 2, 5}, PlotMarkers -> {Automatic, 9}],
   PlotRange -> All, Frame -> True, FrameLabel -> {OverBar["n"], Row[{OverBar[Subscript["P", "e"]], "/", OverBar[Subscript["P", "g"]]}]},
   PlotLabel -> Row[{"c = ", InputForm[cv]}], ImageSize -> 290];
jctPanels = jctPanel /@ {1, 1/2, 0};
Labeled[Legended[Row[First /@ jctPanels], legendBelow[Last[First[jctPanels]]]],
  Style[Row[{"Δ = 0:   ", OverBar[Subscript["P", "e"]], "/", OverBar[Subscript["P", "g"]], " = ", TraditionalForm[FullSimplify[jctRatio /. Δ -> 0, nb > 0] /. nb -> OverBar["n"]]}], 14, FontFamily -> "Helvetica"], Top]
```

On resonance the state $|g,0\rangle$ never evolves, so the ground state keeps an excess that fades as the field warms and every start approaches equal populations; an excited atom on resonance sits at equal populations for every $\bar n$. Detuning keeps the atom nearer its starting state, so an atom that starts in $|e\rangle$ or in $|g\rangle$ approaches equal populations more slowly.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

## Circuits, codes and algorithms

The examples in this section are quantum circuits. The textbook algorithms appear with their full output distributions: Grover search, phase estimation, Shor's factoring and his discrete logarithm on an elliptic curve, Deutsch-Jozsa and Bernstein-Vazirani, HHL, QAOA and a variational ground-state search. Alongside them come teleportation, a CHSH strategy imported from OpenQASM, the sign of a 2π rotation, Heisenberg-limited phase sensing, compiling a rotation from H and T, search on one qudit, and one site of a Trotterized Ising chain. Error correction runs through the section: the repetition, five-qubit, Shor and Steane codes, their syndromes and exact logical error rates, noise inside the measuring circuit, and a code watched continuously. Stabilizer methods carry a thousand-qubit GHZ state and keep measurement outcomes as symbolic bits. QF builds the circuits from named gates or imported QASM, runs them as state vectors, tensor networks or stabilizer tableaux, and returns probabilities and error rates as exact numbers or polynomials.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### QAOA on MaxCut: the exact landscape on graphs with a thousand vertices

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### QAOA on qutrits: balancing the three phases of a real feeder

In a low-voltage feeder each house hangs on one of three phases, and the transformer is loaded best when the three phases carry equal power. The IEEE European Low Voltage Test Feeder has 55 houses, each wired to a phase and each with a measured load profile at one-minute steps. With house $i$ drawing $a_i$ and sitting on phase $x_i\in\{0,1,2\}$, how close does one layer of QAOA, run on the whole feeder, come to equal phases?

The spread of the phase powers $P_k$ is set by their sum of squares, and

$$
\sum_k P_k^2=\sum_i a_i^2+2\sum_{i<j}a_ia_j\,\delta(x_i,x_j),\qquad \hat H_C=\sum_{i<j}a_ia_j\,\delta(\hat x_i,\hat x_j),\qquad |\psi\rangle=U_M(\theta)\,e^{-i\gamma \hat H_C}\,H^{\otimes n}|0\rangle,
$$

so balancing is a weighted Max-3-Cut with every assignment allowed. Each house is one qutrit, a three-level system whose levels are the three phases; $H$ is the three-level Hadamard (Fourier) gate, which spreads each qutrit evenly over the phases, and the mixer $U_M(\theta)=e^{-i\theta(J-I)}$, with $J$ the all-ones $3\times3$ matrix, treats the three phases alike. On qubits a house would need two qubits and a fourth level that means nothing.

In the Heisenberg picture $\delta(\hat x_1,\hat x_2)$ is carried backward through the circuit. The mixers on every other house cancel, and so does every phase gate on a pair that does not touch house 1 or 2, because these gates are all diagonal and commute with it. What is left is the Hadamard column, the phase gates touching house 1 or 2, and the two mixers on them, and each other house $k$ enters only as an average over its own three phases of a phase factor set by $a_ka_1$ and $a_ka_2$. So the one-layer $\langle \hat H_C\rangle$ is a sum over pairs of products over houses, a formula whose size grows as a power of the number of houses, not as $3^n$. The circuit (left) is the full one-layer circuit for the eight largest houses, one qutrit wire each, largest first: a gate is purple when it reaches $\delta(\hat x_1,\hat x_2)$ and grey when it cancels, and below it the formula is checked against the QuantumFramework state of five houses. The middle panel shows the three phase powers at 09:26 as wired and after the greedy rule, largest house first onto the lightest phase, with the mean as a line. The landscape (right) is the root-mean-square deviation of the three phase powers from their mean at 09:26, from the exact one-layer $\langle\hat H_C\rangle$ of all 55 houses, over $(\gamma,\theta)$:

```wl
(* IEEE European LV test feeder: 55 single-phase houses, the phase each is wired to, and its load profile in kW at one-minute steps *)
pbFeeder = Import["https://www.wolframcloud.com/obj/mohammadb/EU-Tour-2026/ieee-european-lv-feeder.wxf"];
pbLoads = pbFeeder["Loads"];
pbWired = pbLoads[[All, 4]] /. {"A" -> 0, "B" -> 1, "C" -> 2};
(* packed reals: the formula runs on whole arrays *)
pbProfiles = pbFeeder["Profiles (kW, one-minute steps)"];
pbMinute = 566; (* 09:26 *)
pbA = pbProfiles[[All, pbMinute]];
pbPhaseLoads[a_, x_] := Total /@ Lookup[GroupBy[Transpose[{x, a}], First -> Last], {0, 1, 2}, {0}];
pbCost[a_, x_] := Total[Times @@@ Subsets[a, {2}] Boole[SameQ @@@ Subsets[x, {2}]]];
(* root-mean-square deviation of the three phase powers from their mean, from the cost: Sum P^2 = Sum a^2 + 2 C *)
pbRms[a_, c_] := Sqrt[(Total[a^2] + 2 c - Total[a]^2/3)/3];
pbMixer[θ_] := MatrixExp[-I θ (ConstantArray[1, {3, 3}] - IdentityMatrix[3])];
(* one layer on qutrits: Fourier on each wire, a diagonal phase on each pair, the mixer on each wire *)
pbCircuit[a_, {γ_, θ_}] := With[{n = Length[a]}, QuantumCircuitOperator[Join[Thread["H"[3] -> List /@ Range[n]],
    QuantumOperator[DiagonalMatrix[Exp[-I γ Times @@ a[[#]] Boole[SameQ @@@ Tuples[Range[0, 2], 2]]]], #, "Label" -> "\[Delta]"] & /@ Subsets[Range[n], {2}],
    QuantumOperator[pbMixer[θ], {#}, "Label" -> "M"] & /@ Range[n]]]];
(* exact one-layer <δ(x_i, x_j)>: a sum over the phases {u, u', v, v'} of i and j on the two sides of the mixer,
   times the product over every other house k of its average over its three phases *)
pbPat = Tuples[Range[3], 4];
pbS = IdentityMatrix[3][[pbPat[[All, 2]]]] - IdentityMatrix[3][[pbPat[[All, 1]]]];
pbT = IdentityMatrix[3][[pbPat[[All, 4]]]] - IdentityMatrix[3][[pbPat[[All, 3]]]];
pbSame = Boole[Equal @@@ pbPat[[All, {2, 4}]]] - Boole[Equal @@@ pbPat[[All, {1, 3}]]];
pbMix[θ_] := With[{m = pbMixer[θ]}, Total[Conjugate[m[[All, pbPat[[All, 2]]]]] m[[All, pbPat[[All, 1]]]] Conjugate[m[[All, pbPat[[All, 4]]]]] m[[All, pbPat[[All, 3]]]]]/9];
pbPair[a_, {i_, j_}, γ_, mw_] := With[{ai = a[[i]], aj = a[[j]]},
   Total[mw Exp[I γ ai aj pbSame] Times @@ (Total[Exp[I γ Outer[Times, Delete[a, {{i}, {j}}], ai pbS + aj pbT]], {3}]/3)]];
pbExpected[a_, γ_?NumericQ, θ_?NumericQ] := With[{mw = pbMix[θ]}, Re[Total[Times @@ a[[#]] pbPair[a, #, γ, mw] & /@ Subsets[Range[Length[a]], {2}]]]];
(* the check: formula against the QuantumFramework state for the five largest houses *)
pbA5 = Take[Sort[pbA, Greater], 5];
pbCheck = Abs[pbExpected[pbA5, 0.03, 0.8] - pbCircuit[pbA5, {0.03, 0.8}][]["ProbabilitiesList"] . (pbCost[pbA5, #] & /@ Tuples[Range[0, 2], 5])];
(* the full one-layer circuit for the n largest houses: a gate is "in" when it reaches δ(x_1, x_2) and "out" when it cancels; within each column the "in" gates come first *)
pbReach[w_List] := If[IntersectingQ[w, {1, 2}], "in", "out"];
pbReachOps[n_] := Join[QuantumOperator["H"[3], {#}, "Label" -> "in"] & /@ Range[n], {"Barrier"},
   QuantumOperator[DiagonalMatrix[Exp[-I γ Boole[SameQ @@@ Tuples[Range[0, 2], 2]]]], #, "Label" -> pbReach[#]] & /@ SortBy[Subsets[Range[n], {2}], pbReach[#] =!= "in" &],
   QuantumOperator[pbMixer[θ], {#}, "Label" -> pbReach[{#}]] & /@ SortBy[Range[n], pbReach[{#}] =!= "in" &]];
(* the Hadamard column always reaches it; then the pairs and mixers that touch house 1 or 2 *)
pbReachCount[n_] := Row[{n, " houses: ", n + Count[Join[Subsets[Range[n], {2}], List /@ Range[n]], w_ /; pbReach[w] === "in"], " of ", n + n (n - 1)/2 + n, " gates"}];
(* the classical answers: as wired, a random assignment, and largest house first onto the lightest phase *)
pbGreedy[a_] := Lookup[Association[Fold[Function[{st, i}, With[{k = First[Ordering[st[[1]], 1]]},
       {ReplacePart[st[[1]], k -> st[[1, k]] + a[[i]]], Append[st[[2]], i -> k - 1]}]], {{0, 0, 0}, {}}, Ordering[a, All, Greater]][[2]]], Range[Length[a]]];
pbRandomC = Total[Times @@@ Subsets[pbA, {2}]]/3;
(* the one-layer landscape of all 55 houses, and its minimum refined from the best grid point *)
pbGs = Subdivide[0., 0.03, 15]; pbTs = Subdivide[0., 2 Pi/3, 15];
pbGrid = Table[pbExpected[pbA, g, t], {g, pbGs}, {t, pbTs}];
pbStart = Extract[Tuples[{pbGs, pbTs}], First[Ordering[Flatten[pbGrid], 1]]];
pbBest = FindMinimum[pbExpected[pbA, \[FormalG], \[FormalT]], {{\[FormalG], First[pbStart]}, {\[FormalT], Last[pbStart]}}, AccuracyGoal -> 6, PrecisionGoal -> 6];
Grid[{{
   Labeled[QuantumCircuitOperator[pbReachOps[8]]["Diagram", "ShowGateLabels" -> False, "WireLabels" -> None,
       "GateBackgroundStyle" -> {"in" -> RGBColor[0.55, 0.45, 0.85], "out" -> GrayLevel[0.93]},
       "GateBoundaryStyle" -> {"in" -> RGBColor[0.4, 0.3, 0.7], "out" -> GrayLevel[0.8]}, ImageSize -> {UpTo[400], UpTo[250]}] //. EventHandler[\[FormalE]_, ___] :> \[FormalE],
    Style[Column[{"the full one-layer circuit; purple gates reach \[Delta](x\:2081, x\:2082)", pbReachCount[8], pbReachCount[Length[pbA]],
       Row[{"|formula - QF state|, five houses: ", ScientificForm[pbCheck, 2]}]}, Alignment -> Center], 11, FontFamily -> "Helvetica", LineBreakWithin -> False], Top],
   BarChart[{pbPhaseLoads[pbA, pbWired], pbPhaseLoads[pbA, pbGreedy[pbA]]}, ChartLabels -> {{"as wired", "greedy"}, None},
    ChartLegends -> legendBelow[SwatchLegend[Automatic, {"phase A", "phase B", "phase C"}]], GridLines -> {None, {Total[pbA]/3}},
    FrameLabel -> {None, "phase power at 09:26 (kW)"}, Frame -> True, PlotLabel -> "the three phases", ImageSize -> 230],
   ListDensityPlot[Transpose[pbRms[pbA, pbGrid]], DataRange -> {{0, 0.03}, {0, 2 Pi/3}}, ColorFunction -> "SunsetColors", InterpolationOrder -> 1,
    FrameLabel -> {"γ", "θ"}, PlotLegends -> BarLegend[Automatic, LegendLabel -> "rms (kW)"], Epilog -> {White, PointSize[Large], Point[{\[FormalG], \[FormalT]} /. Last[pbBest]]},
    PlotLabel -> Style[Column[{Row[{"one layer, all 55 houses: ", NumberForm[pbRms[pbA, First[pbBest]], {3, 2}], " kW"}],
        Row[{"random: ", NumberForm[pbRms[pbA, pbRandomC], {3, 2}], " kW,  as wired: ", NumberForm[pbRms[pbA, pbCost[pbA, pbWired]], {3, 2}], " kW"}],
        Row[{"greedy: ", NumberForm[pbRms[pbA, pbCost[pbA, pbGreedy[pbA]]], {3, 2}], " kW"}]}, Alignment -> Center], 11], ImageSize -> 240]}},
 Spacings -> 2, Alignment -> Center]
```

One layer lowers the spread well below a random assignment and below the feeder as wired, with $3^{55}$ amplitudes never formed: the formula needs only the loads, two at a time against all the others. It stays far from the greedy rule, which here balances the phases almost exactly, so the result is an exact large-scale landscape of a qutrit QAOA, not a better balancer. The loads enter only as numbers in the formula, so the same expression gives the landscape at every minute of the day.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### SU(2) double cover from a controlled rotation

A rotation by $2\pi$ returns every Bloch vector to itself but multiplies the spinor by $-1$, so the rotated qubit alone cannot reveal it. An ancilla in superposition decides whether a target qubit, in an arbitrary pure state, is rotated by the angle $\alpha$ about an arbitrary axis $\mathbf n$. How often does the ancilla read 1 as a function of $\alpha$?

With the target $|\psi\rangle=\cos\frac\beta2|0\rangle+e^{i\phi}\sin\frac\beta2|1\rangle$, the axis $\mathbf n=(\sin\chi\cos\eta,\sin\chi\sin\eta,\cos\chi)$ and $R(\alpha)=e^{-i\alpha\,\mathbf n\cdot\hat{\boldsymbol\sigma}/2}$, the ancilla starts in $|0\rangle$ and the circuit is

$$
(H\otimes 1)\left(|0\rangle\langle0|\otimes 1+|1\rangle\langle1|\otimes R(\alpha)\right)(H\otimes 1)\;|0\rangle|\psi\rangle,
$$

followed by a measurement of the ancilla.

For general $\alpha$, $\beta$, $\phi$, $\chi$ and $\eta$, the probability of reading 1 comes out in closed form:

```wl
su2Circuit = QuantumCircuitOperator[{"H" -> 1, "C"["R"[α, {Sin[χ] Cos[η], Sin[χ] Sin[η], Cos[χ]} . (QuantumOperator /@ {"X", "Y", "Z"})] -> 2, {1}], "H" -> 1, {1}}];
ancillaProbs = Simplify[ComplexExpand[su2Circuit[QuantumTensorProduct[QuantumState["0"], QuantumState[{Cos[β/2], Exp[I ϕ] Sin[β/2]}]]]["ProbabilitiesList"]], 0 < α < 4 π];
Column[{Labeled[su2Circuit["Diagram", ImageSize -> 260], Style["the interference circuit", 13, FontFamily -> "Helvetica"], Top],
  Plot[Last[ancillaProbs], {α, 0, 4 π}, Frame -> True,
 FrameLabel -> {"α", "P(ancilla reads 1)"}, FrameTicks -> {{Automatic, None}, {Range[0, 4 π, π], None}},
 PlotLabel -> Row[{"P(1) = ", TraditionalForm[Last[ancillaProbs]]}], ImageSize -> 450]}, Center, Spacings -> 2]
```

This probability has no trace of the state or the axis: the ancilla sees only the real part of $\langle\psi|R(\alpha)|\psi\rangle=\cos\frac\alpha2-i\sin\frac\alpha2\langle\psi|\mathbf n\cdot\hat{\boldsymbol\sigma}|\psi\rangle$, and the state-dependent part is imaginary. At $\alpha=2\pi$, where every Bloch vector is back where it started, the $-1$ of the spinor makes the ancilla read 1 with certainty; it returns to 0 only at $4\pi$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Quantum Fisher information: n for product probes, n² for GHZ

A phase $\phi$ is written on $n$ qubits by $R_Z(\phi)$ on each, and any unbiased estimate of $\phi$ from $\nu$ repetitions has variance at least $1/(\nu F_Q)$. How does the quantum Fisher information $F_Q$ grow with $n$ for the product probe $|+\rangle^{\otimes n}$ and for the GHZ probe $(|0\cdots0\rangle+|1\cdots1\rangle)/\sqrt2$?

For a pure probe the phase family and its Fisher information, four times the Fubini-Study metric, are

$$
|\psi_\phi\rangle=\bigotimes_{k=1}^n e^{-i\phi Z_k/2}\,|\psi_0\rangle,\qquad F_Q=4\left(\langle\partial_\phi\psi_\phi|\partial_\phi\psi_\phi\rangle-\left|\langle\psi_\phi|\partial_\phi\psi_\phi\rangle\right|^2\right)=4\,\mathrm{Var}_{\psi_0}\left(\sum_k\frac{Z_k}{2}\right).
$$

The metric comes from differentiating the state for general $\phi$, for $n=1$ to $6$:

```wl
qfiPhase[probe_] := 4 FubiniStudyMetricTensor[
     QuantumCircuitOperator[{"RZ"[ϕ] -> Range[probe["Qudits"]]}][probe], "Matrix", "Parameters" -> {ϕ}][[1, 1]];
ListPlot[Table[{m, qfiPhase[probe[m]]}, {probe, {QuantumState[StringRepeat["+", #]] &, QuantumState["GHZ"[#]] &}}, {m, 6}],
 PlotLegends -> {"product", "GHZ"}, PlotMarkers -> Automatic, Joined -> True, Frame -> True, FrameLabel -> {"n", Subscript["F", "Q"]},
 PlotRange -> {0, 40}, ImageSize -> 400]
```

The product probe gives $F_Q=n$, the standard quantum limit, since the variances of independent qubits add; the GHZ probe gives $n^2$, the Heisenberg limit, since $\sum_kZ_k/2$ takes only the values $\pm n/2$ on it. At $n=1$ the two probes are the same state.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A coherent error on the three-qubit code, undone by measurement records

Encode a qubit in three, rotate the middle one by the angle $2\theta$ about $x$ (a coherent error, not a Pauli flip), measure the two parities, and flip back the qubit the parities point to; for comparison, rotate all three qubits instead. Each measurement outcome is kept as a record qubit, so each correction is a gate controlled by the records. Does the cycle restore the encoded state for every $\theta$?

With the input $|\psi\rangle=\cos\frac\beta2|0\rangle+e^{i\phi}\sin\frac\beta2|1\rangle$, the code word, the two errors and the measured parity bits are

$$
|\bar\psi\rangle=\cos\frac\beta2|000\rangle+e^{i\phi}\sin\frac\beta2|111\rangle,\qquad e^{-i\theta X_2}\ \text{ or }\ \prod_{k=1}^3e^{-i\theta X_k},\qquad m_{12}=\frac{1-Z_1Z_2}{2},\quad m_{23}=\frac{1-Z_2Z_3}{2},
$$

each measured by its two eigenspace projectors, which leave superpositions inside an eigenspace intact. The records $(m_{12},m_{23})=(1,0),(1,1),(0,1)$ trigger $X_1$, $X_2$, $X_3$.

For general $\theta$, $\beta$ and $\phi$, each panel shows the record probabilities and the fidelity $\sqrt{\langle\bar\psi|\rho|\bar\psi\rangle}$ of the three code qubits' state $\rho$ with $|\bar\psi\rangle$ for the inputs $|0\rangle$ and $|+\rangle$:

```wl
parityBit = (1 - QuantumOperator["ZZ"])/2;
qecIn = QuantumTensorProduct[QuantumState[{Cos[β/2], Exp[I ϕ] Sin[β/2]}], QuantumState["00"]];
qecEncoder = {"CNOT" -> {1, 2}, "CNOT" -> {1, 3}};
qecCode = QuantumCircuitOperator[qecEncoder][qecIn];
qecCircuit[err_] := QuantumCircuitOperator[Join[qecEncoder, {"RX"[2 θ] -> err,
    "Lueders"[parityBit] -> {1, 2}, "Lueders"[parityBit] -> {2, 3},
    "C"["X" -> 1, {0}, {-1}], "C"["X" -> 2, {0, -1}, {}], "C"["X" -> 3, {-1}, {0}]}]];
qecPanel[label_, err_] := With[{out = qecCircuit[err][qecIn]},
   {rec = FullSimplify[Diagonal[Normal[QuantumPartialTrace[out, {3, 4, 5}]["DensityMatrix"]]], {θ, β, ϕ} ∈ Reals],
     fid = FullSimplify[QuantumSimilarity[QuantumPartialTrace[out, {1, 2}], qecCode, "Fidelity"], {θ, β, ϕ} ∈ Reals]},
    Plot[Evaluate[{rec[[1]], rec[[2]] + rec[[3]], rec[[4]], fid /. {β -> 0, ϕ -> 0}, fid /. {β -> π/2, ϕ -> 0}}], {θ, 0, π},
     PlotRange -> {-0.05, 1.05}, PlotStyle -> {Automatic, Automatic, Automatic, Dashed, DotDashed}, Frame -> True,
     FrameLabel -> {"θ", "probability, fidelity"}, FrameTicks -> {{Automatic, None}, {{#, Style[TraditionalForm[#], FractionBoxOptions -> {Beveled -> True}]} & /@ Range[0, π, π/4], None}},
     PlotLegends -> {"records (0,0)", "one odd parity", "records (1,1)", "fidelity, input |0⟩", "fidelity, input |+⟩"},
     PlotLabel -> Column[{label, If[fid === 1, "fidelity 1 for all β, ϕ", "fidelity depends on β, ϕ"]}, Alignment -> Center],
     ImageSize -> 340]];
qecPanels = {qecPanel["RX(2θ) on qubit 2", {2}], qecPanel["RX(2θ) on every qubit", {1, 2, 3}]};
Column[{Labeled[qecCircuit[{2}]["Diagram", ImageSize -> 560], Style["encode, error on qubit 2, two parity measurements, corrections controlled by the records", 13, FontFamily -> "Helvetica"], Top],
  Legended[PlotGrid[{First /@ qecPanels}, ImageSize -> 680], legendBelow[Last[First[qecPanels]]]]}, Center, Spacings -> 2]
```

With the error on qubit 2 a single odd parity never occurs, so the measurement turns the rotation into either no error or a full flip of the middle qubit, and the record-controlled gates undo both branches for every $\theta$ and every input. When all three qubits rotate, two flips are mistaken for one and three go unseen, so each branch leaves a superposition of the code word and its logical flip $\bar X=XXX$: a logical rotation about $\bar x$. It lowers the fidelity of $|0\rangle$ but leaves $|+\rangle$, an eigenstate of $\bar X$, untouched, so the code fails and the damage depends on the input.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Teleportation with the classical channel as record wires

Alice holds an unknown qubit and one half of a Bell pair; Bob holds the other half. She measures her two qubits in the Bell basis, and Bob corrects his qubit according to her two outcomes. The outcomes are kept as record qubits, so Bob's corrections are gates controlled by the records. Does Bob end up with Alice's state, for every input?

With the input $|\psi\rangle=\cos\frac\beta2|0\rangle+e^{i\phi}\sin\frac\beta2|1\rangle$ on qubit 1, whose Bloch vector is $(\sin\beta\cos\phi,\sin\beta\sin\phi,\cos\beta)$, and $|00\rangle$ on qubits 2 and 3, the protocol is

$$
\underbrace{\mathrm{CNOT}_{23}\,H_2}_{\text{Bell pair}},\qquad \underbrace{H_1\,\mathrm{CNOT}_{12}}_{\text{Bell basis}},\qquad \text{measure qubits 1, 2}\to m_1,m_2,\qquad \text{Bob applies } Z^{m_1}X^{m_2}.
$$

The protocol runs for general $\beta$ and $\phi$ with both record-controlled corrections, with one of them, and with none. Bob's Bloch vector comes out in closed form, and the sphere evaluates it at twelve random inputs: a line joins each of Alice's inputs to the state Bob ends with, and the control chooses which corrections Bob applies:

```wl
teleportLabel[s_] := Style[s, Black, 12, FontFamily -> "Helvetica"];
teleportCircuit[corrections_] := QuantumCircuitOperator[Join[{
    QuantumCircuitOperator[{"H" -> 2, "CNOT" -> {2, 3}}, teleportLabel["Bell pair"]], "Barrier",
    QuantumCircuitOperator[{"CNOT" -> {1, 2}, "H" -> 1}, teleportLabel["Alice"]], {1}, {2}, "Barrier"},
   If[corrections === {}, {}, {QuantumCircuitOperator[corrections, teleportLabel["Bob"]]}]]];
bobBloch[corrections_] := FullSimplify[QuantumPartialTrace[Replace[
      teleportCircuit[corrections][
       QuantumTensorProduct[QuantumState[{Cos[β/2], Exp[I ϕ] Sin[β/2]}], QuantumState["00"]]], m_QuantumMeasurement :> m["State"]],
     {1, 2, 3, 4}]["BlochVector"], {β, ϕ} ∈ Reals];
teleportWires = {-1 -> Placed["m₂ to Bob", Right], 0 -> Placed["m₁ to Bob", Right], 1 -> Placed["Alice  |ψ⟩", Left], 2 -> Placed["Alice", Left], 3 -> Placed["Bob", Right]};
teleportCases = <|"X and Z" -> {"CNOT" -> {-1, 3}, "CZ" -> {0, 3}}, "X only" -> {"CNOT" -> {-1, 3}}, "Z only" -> {"CZ" -> {0, 3}}, "none" -> {}|>;
teleportInputs = BlockRandom[SeedRandom[11]; Table[{ArcCos[RandomReal[{-1, 1}]], RandomReal[{0, 2 π}]}, 12]];
teleportAlice = ({Sin[#1] Cos[#2], Sin[#1] Sin[#2], Cos[#1]} &) @@@ teleportInputs;
teleportSphere[bob_] := With[{bobs = (bob /. {β -> #1, ϕ -> #2} &) @@@ teleportInputs},
   Show[blochSphere, Graphics3D[{
      {GrayLevel[0.45], AbsoluteThickness[1.5], Line[Transpose[{teleportAlice, bobs}]]},
      {ColorData[97][2], Opacity[0.55], AbsolutePointSize[15], Point[teleportAlice]},
      {ColorData[97][1], AbsolutePointSize[8], Point[bobs]}}], ImageSize -> 250]];
teleportViews = AssociationThread[Keys[teleportCases], MapThread[Function[{corr, bob}, Column[{
       Grid[{{(teleportCircuit[corr]["Diagram", "WireLabels" -> teleportWires, ImageSize -> 450] //. EventHandler[\[FormalG]_, ___] :> \[FormalG]), teleportSphere[bob]}}, Spacings -> 2],
       Nothing}, Center]],
    {Values[teleportCases], bobBloch /@ Values[teleportCases]}]];
teleportLegend = legendBelow[Column[{PointLegend[{Directive[ColorData[97][2], Opacity[0.55]], ColorData[97][1]}, {"Alice's input", "Bob's state"}, LegendMarkers -> {{"\[FilledCircle]", 15}, {"\[FilledCircle]", 8}}],
    LineLegend[{Directive[GrayLevel[0.45], AbsoluteThickness[1.5]]}, {"Alice to Bob"}]}]];
With[{teleportViews = teleportViews, teleportLegend = teleportLegend, teleportCases = teleportCases},
 Manipulate[Legended[teleportViews[tpCase], teleportLegend],
 {{tpCase, "X and Z", "corrections Bob applies"}, Keys[teleportCases], SetterBar}]]
```

With both corrections Bob's Bloch vector equals the input's for every $\beta$ and $\phi$. With only one correction, the Pauli Bob did not undo flips two Bloch components at random, so only the component it leaves unflipped survives and his dots collapse onto one axis. With neither, Bob holds the maximally mixed state at the center of the sphere.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Noise caps Grover's speedup

A Boolean oracle accepts one of the $N=2^n$ bit strings, and Grover's search finds it in about $\frac\pi4\sqrt N$ iterations, where guessing needs $N$ tries. If every qubit is phase-flipped with probability $p$ before each iteration, how much noise can the search take before the speedup is gone?

With $|s\rangle=|+\rangle^{\otimes n}$, $x_*$ the accepted string and $\mathcal E_p(\rho)=(1-p)\rho+pZ\rho Z$ on each qubit, the iteration, the state after $k$ iterations and the success probability are

$$
G=\left(2|s\rangle\langle s|-1\right)O,\qquad \rho_{k+1}=G\,\mathcal E_p^{\otimes n}(\rho_k)\,G^\dagger,\quad \rho_0=|s\rangle\langle s|,\qquad P_k=\langle x_*|\rho_k|x_*\rangle .
$$

A run of $k$ iterations, checked with one more oracle call and repeated until it succeeds, costs on average $(k+1)/P_k$ oracle calls; the best $k$ gives the cost of the noisy search, against $N$ for guessing.

$G$ is QF's Grover iteration for the oracle accepting $x_*=5$. Phase flips on all qubits multiply each element $\rho_{xy}$ by $(1-2p)^{d(x,y)}$, with $d(x,y)$ the number of bits in which $x$ and $y$ differ, the same map as QF's `"PhaseFlip"` channel on every qubit. Left: $P_k$ for $N=256$ at four noise levels; right: the expected oracle calls against $p$ for $N=64$ and $256$, with guessing dashed:

```wl
grnG = AssociationMap[Re[N[Normal[QuantumCircuitOperator["GroverPhase"[BooleanFunction[2^5, #]]]["Matrix"]]]] &, {6, 8}];
grnDist = AssociationMap[Outer[DigitCount[BitXor[#1, #2], 2, 1] &, Range[0, 2^# - 1], Range[0, 2^# - 1]] &, {6, 8}];
(* success probability after k = 0, 1, ... iterations, every qubit phase-flipped with probability p before each iteration *)
grnSuccess[n_, p_] := With[{g = grnG[n], mask = (1 - 2 p)^grnDist[n]},
   #[[6, 6]] & /@ NestList[g . (mask #) . Transpose[g] &, ConstantArray[2.^-n, {2^n, 2^n}], Ceiling[π Sqrt[2^n]]]];
(* expected oracle calls: k iterations plus one call to check, repeated until success *)
grnCost[n_, p_] := Min[Rest[MapIndexed[First[#2]/#1 &, grnSuccess[n, p]]]];
grnPs = {0, 0.003, 0.01, 0.03};
grnLeft = ListPlot[grnSuccess[8, #] & /@ grnPs, DataRange -> {0, Ceiling[π Sqrt[256]]}, Joined -> True, PlotMarkers -> {Automatic, 5}, PlotRange -> {0, 1.02},
   Frame -> True, FrameLabel -> {"iterations k", "success probability"}, GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin],
   PlotLegends -> Placed[Row[{"p = ", #}] & /@ grnPs, Below], PlotLabel -> "N = 256, one accepted string", ImageSize -> 360];
grnPgrid = Append[10^Range[-4., -0.375, 0.125], 0.49];
grnCosts = Table[{p, grnCost[n, p]}, {n, {6, 8}}, {p, grnPgrid}];
grnRight = ListLogLogPlot[grnCosts, Joined -> True, PlotMarkers -> {Automatic, 5}, PlotRange -> {{10^-4, 0.49}, {3, 2000}},
   Frame -> True, FrameLabel -> {"phase‐flip probability p per qubit per iteration", "expected oracle calls"},
   GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin],
   Epilog -> {Dashed, ColorData[97][1], Line[{{Log[10^-4], Log[64]}, {Log[0.49], Log[64]}}], ColorData[97][2], Line[{{Log[10^-4], Log[256]}, {Log[0.49], Log[256]}}],
     AbsoluteDashing[{1, 3}], AbsoluteThickness[1.3], {ColorData[97][#1], Line[{{Log[#2], Log[3]}, {Log[#2], Log[2000]}}]} & @@@ {{1, 1/(6 Sqrt[64])}, {2, 1/(8 Sqrt[256])}},
     GrayLevel[0.3], Text[Style[Row[{"dotted: 1/(n", Sqrt["N"], ")"}], 10], Scaled[{0.03, 0.97}], {-1, 1}]},
   FrameTicks -> {{Automatic, None}, {{#, ToString[#]} & /@ {0.0001, 0.001, 0.01, 0.1}, None}}, PlotLegends -> Placed[{"Grover, N = 64", "Grover, N = 256"}, Below], PlotLabel -> "dashed: guessing, N calls", ImageSize -> 360];
Grid[{{grnLeft, grnRight}}, Spacings -> 3, Alignment -> Top]
```

Noise lowers each peak and pulls it to fewer iterations, so the best run stops earlier and has to be repeated more often. While a whole search, $n$ qubits over about $\frac\pi4\sqrt N$ iterations, collects well under one phase flip, the cost stays near $\frac\pi4\sqrt N$; once it collects about one, the cost climbs toward the classical $N$. So the noise a search tolerates per qubit and iteration while keeping its noiseless cost is roughly one over the number of chances it gives a phase flip, $1/(n\sqrt N)$: the larger the search, the better the qubits must be. A search that must run at least one iteration loses to guessing outright only at heavy noise, $p$ of order $0.2$ to $0.3$; running none is guessing itself.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Shor's discrete logarithm on a toy elliptic curve

The points of $y^2=x^3+x+1$ over the integers mod 23, with the point at infinity $\mathcal O$, form a cyclic group of order $r$ under point addition. A public key is $Q=\ell G$ for a generator $G$ and a secret integer $\ell$. Can the interference pattern of Shor's algorithm reveal $\ell$ from $G$ and $Q$ alone?

Two registers of $t=7$ qubits hold $a$ and $b$ in uniform superposition, a third register receives $f(a,b)=aG+bQ$ and is measured, and a Fourier transform on each input register gives the outcome $(c,d)$ with probability

$$
P(c,d)=\sum_{w}\left|\frac{1}{2^{2t}}\sum_{f(a,b)=w}\exp\left(-\frac{2\pi i\,(ac+bd)}{2^t}\right)\right|^2 .
$$

Since $f$ is constant along $a+\ell b\equiv\text{const} \pmod r$, the peaks sit near $(c,d)\approx(j,\,j\ell)\,2^t/r$, and every shot with $j$ invertible mod $r$ gives a candidate $\ell=\mathrm{round}(rd/2^t)\,j^{-1} \bmod r$, kept only if $\ell G=Q$.

Points add by the chord-and-tangent rule, $P(c,d)$ comes from a discrete Fourier transform, and 20 shots are drawn for three secret keys; each disk's area is $P(c,d)$, open circles mark the predicted peaks $(j,\,j\ell)\,2^t/r$, and each title gives the candidates that pass the check:

```wl
ecPrime = 23; ecBits = 7;
ecChord[{x1_, y1_}, x2_, s_] := With[{x3 = Mod[s^2 - x1 - x2, ecPrime]}, {x3, Mod[s (x1 - x3) - y1, ecPrime]}];
ecAdd[∞, q_] := q; ecAdd[q_, ∞] := q;
ecAdd[{x1_, y1_}, {x1_, y2_}] /; Mod[y1 + y2, ecPrime] == 0 := ∞;
ecAdd[pt : {x1_, y1_}, pt_] := ecChord[pt, x1, (3 x1^2 + 1) PowerMod[2 y1, -1, ecPrime]];
ecAdd[{x1_, y1_}, {x2_, y2_}] := ecChord[{x1, y1}, x2, (y2 - y1) PowerMod[x2 - x1, -1, ecPrime]];
ecMultiples[pt_] := NestList[ecAdd[#, pt] &, ∞, 2^ecBits - 1];
ecPoints = Select[Tuples[Range[0, ecPrime - 1], 2], Mod[#[[2]]^2 - #[[1]]^3 - #[[1]] - 1, ecPrime] == 0 &];
ecOrder = Length[ecPoints] + 1;
ecGen = SelectFirst[ecPoints, DuplicateFreeQ[Take[ecMultiples[#], ecOrder]] &];
ecGenMultiples = ecMultiples[ecGen];
shorRecover[pub_, shots_] := Select[DeleteDuplicates[
    With[{j = Mod[Round[ecOrder #[[1]]/2^ecBits], ecOrder], l = Mod[Round[ecOrder #[[2]]/2^ecBits], ecOrder]},
       If[CoprimeQ[j, ecOrder], Mod[l PowerMod[j, -1, ecOrder], ecOrder], Nothing]] & /@ shots], ecGenMultiples[[# + 1]] === pub &];
shorPanel[key_] := With[{pub = ecGenMultiples[[key + 1]]},
   {fab = Outer[ecAdd, ecGenMultiples, ecMultiples[pub], 1]},
    {probs = Total[Function[w, Abs[Fourier[Boole[Map[# === w &, fab, {2}]], FourierParameters -> {0, -1}]]^2] /@
         DeleteDuplicates[Flatten[fab, 1]]]/2^(2 ecBits)},
     {shots = RandomChoice[Flatten[probs] -> Tuples[Range[0, 2^ecBits - 1], 2], 20]},
      Show[Graphics[{Opacity[0.45], ColorData[97][1], Disk[Most[#], 3 Sqrt[Last[#]/Max[probs]]] & /@
          Select[Flatten[MapIndexed[Append[#2 - 1, #1] &, probs, {2}], 1], Last[#] > 10^-4 &]}],
       ListPlot[{Table[{j, Mod[j key, ecOrder]} 2^ecBits/ecOrder, {j, 0, ecOrder - 1}], shots}, PlotMarkers -> {{"\[EmptyCircle]", 13}, {"\[FilledCircle]", 7}}],
       PlotRange -> {{-3, 2^ecBits + 2}, {-3, 2^ecBits + 2}}, AspectRatio -> 1, Frame -> True, Axes -> False, FrameLabel -> {"c", "d"}, ImageSize -> 330,
       PlotLabel -> Row[{"secret key = ", key, ",   recovered: ", Row[shorRecover[pub, shots], ", "]}]]];
Legended[BlockRandom[SeedRandom[1]; PlotGrid[{shorPanel /@ {3, 7, 20}}, ImageSize -> 990]],
  legendBelow[Column[{PointLegend[{Directive[Opacity[0.45], ColorData[97][1]]}, {"P(c, d), disk area"}, LegendMarkers -> {"\[FilledCircle]", 14}],
    PointLegend[{ColorData[97][1]}, {Row[{"predicted peaks (j, j \[Times] key) ", Superscript[2, "t"], "/r"}]}, LegendMarkers -> {"\[EmptyCircle]", 13}],
    PointLegend[{ColorData[97][2]}, {"20 shots"}, LegendMarkers -> {"\[FilledCircle]", 7}]}]]]
```

The probability sits on a lattice of isolated peaks whose arrangement changes with $\ell$, and the shots land on those peaks. In every panel at least one of the 20 shots gives a candidate that passes $\ell G=Q$: the peak positions supply $\ell$, and the check only discards wrong candidates.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Five-qubit code: fifteen single-qubit errors, fifteen distinct syndromes

Five qubits store one logical qubit in the joint $+1$ eigenspace of four commuting checks. One or two qubits suffer an $X$, $Y$ or $Z$ error, and the four checks are measured. Which errors do the four outcomes tell apart?

The checks are the cyclic shifts of $XZZXI$, and the logical operators are

$$
g_1=XZZXI,\quad g_2=IXZZX,\quad g_3=XIXZZ,\quad g_4=ZXIXZ,\qquad \bar Z=ZZZZZ,\quad \bar X=XXXXX .
$$

After an error $E$ on a codeword $|\psi\rangle$, check $g_k$ reads the bit $s_k=\left(1-\langle\psi|E^\dagger g_kE|\psi\rangle\right)/2$, which is 1 exactly when $E$ anticommutes with $g_k$, whatever the codeword.

With $|0_L\rangle$ held as the tableau of $g_1,\dots,g_4,\bar Z$, each of the 15 single-qubit errors and each of the 90 two-qubit errors acts on it; the figure shows the four bits (black is 1) and counts the two-qubit errors that share each single-qubit syndrome:

```wl
fiveCode = PauliStabilizer["5QubitCode"]; fiveChecks = Most[fiveCode["Stabilizers"]];
fiveSyndrome[errors_] := (1 - fiveCode[errors]["Expectation", #] & /@ fiveChecks)/2;
fiveErrors = Flatten[Outer[Rule, {"X", "Y", "Z"}, Range[5]]];
fiveSingles = fiveSyndrome[{#}] & /@ fiveErrors;
fivePairs = Counts[fiveSyndrome /@ Flatten[Outer[Thread[#2 -> #1] &, Subsets[Range[5], {2}], Tuples[{"X", "Y", "Z"}, 2], 1], 1]];
fiveLabels = First[#] <> ToString[Last[#]] & /@ fiveErrors;
Column[{Labeled[ArrayPlot[Transpose[fiveSingles], Mesh -> All, Frame -> True, ImageSize -> 520,
    FrameTicks -> {{Transpose[{Range[4], fiveChecks}], None}, {Transpose[{Range[15], fiveLabels}], None}}],
   Style[Row[{"single-qubit errors: ", Length[DeleteCases[Union[fiveSingles], {0, 0, 0, 0}]], " distinct nonzero syndromes"}], 13, FontFamily -> "Helvetica"], Top],
  BarChart[Lookup[fivePairs, fiveSingles, 0], ChartLabels -> fiveLabels, Frame -> True, FrameLabel -> {None, "two-qubit errors"}, AspectRatio -> 1/4, ImageSize -> 520,
   PlotLabel -> Style[Row[{"two-qubit errors with the same syndrome; with zero syndrome: ", Lookup[fivePairs, Key[{0, 0, 0, 0}], 0]}], 13, FontFamily -> "Helvetica"]]}, Spacings -> 2]
```

Every single-qubit error gives a different nonzero four-bit word, and four bits have only fifteen nonzero values: the checks have no room to spare, which is why the code is called perfect. Every two-qubit error also trips the checks, but it shares its syndrome with a single-qubit error, so a decoder that inverts the table leaves a nontrivial error of weight at most three with zero syndrome, which can only be a logical operator. The code detects all two-qubit errors and corrects none of them.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A thousand-qubit GHZ state: entanglement entropy as a rank over F₂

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Stabilizer measurement kept symbolic: random outcomes as formal bits

Two qubits start in $|+\rangle$, and two CNOTs copy their parity onto a third qubit. Then an $X$ on qubit 1, an $X$ on qubit 3, or a $Z$ on qubit 1 may strike, and all three qubits are measured in the $Z$ basis. How is the third outcome fixed by the first two?

Before the error the state and its stabilizer generators are

$$
\mathrm{CNOT}_{23}\,\mathrm{CNOT}_{13}\,H_1H_2|000\rangle=\frac12\sum_{m_1,m_2}|m_1,m_2,m_1\veebar m_2\rangle,\qquad \langle X_1X_3,\;X_2X_3,\;Z_1Z_2Z_3\rangle .
$$

A measurement whose outcome is random does not branch: it allocates a formal bit $s_k$, which enters its generator as the sign $(-1)^{s_k}=1-2s_k$. A measurement whose outcome is already determined is stored as a Boolean function of the earlier bits.

Each state is measured once with formal bits; each run reports how many formal bits were allocated and the stored third outcome $m_3$, and the bars count 1000 shots drawn by substituting random values of $s_1,s_2$:

```wl
parityState = PauliStabilizer[3][{"H" -> 1, "H" -> 2, "CNOT" -> {1, 3}, "CNOT" -> {2, 3}}];
parityPanel[label_, ps_] := With[{ms = ps["SymbolicMeasure", {1, 2, 3}]},
   {s = Union[Cases[ms["Phase"], _\[FormalS], Infinity]], m3 = First[Values[ms["Outcomes"]]]},
    BarChart[Lookup[Counts[First[Keys[#["M", {1, 2, 3}]]] & /@ ms["SampleOutcomes", 1000]], Tuples[{0, 1}, 3], 0],
     ChartLabels -> (StringJoin[ToString /@ #] & /@ Tuples[{0, 1}, 3]), Frame -> True, FrameLabel -> {Row[Subscript["m", #] & /@ Range[3]], "shots"},
     PlotLabel -> Row[{label, ":  ", Length[s], " formal bits,  ", Subscript["m", 3], " = ", TraditionalForm[BooleanFunction[
          Thread[Tuples[{0, 1}, 2] -> (m3 /. Thread[s -> #] & /@ Tuples[{0, 1}, 2])], {Subscript["s", 1], Subscript["s", 2]}, "ANF"]]}], ImageSize -> 260]];
BlockRandom[SeedRandom[1]; Grid[{{parityPanel["no error", parityState], parityPanel["X on qubit 1", parityState[{"X" -> 1}]]},
  {parityPanel["X on qubit 3", parityState[{"X" -> 3}]], parityPanel["Z on qubit 1", parityState[{"Z" -> 1}]]}}]]
```

Each state allocates two formal bits, and the shots split evenly over four strings: two fair coins and one dependent bit. Without an error $m_3=s_1\veebar s_2$ and every shot has even parity. An $X$ on qubit 1 or on qubit 3 negates the stored function and moves every shot to odd parity, which is how a parity check detects a bit flip; a $Z$ error changes nothing that a $Z$ measurement sees.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### T gates as a sum of stabilizer states: how many terms survive compression

The gate $T=\mathrm{diag}(1,e^{i\pi/4})$ is not a Clifford gate, so a state made with $t$ T gates is stored as a sum of stabilizer states. On $n$ qubits, two circuits use $t$ T gates: in the first, qubits $1,\dots,t$ each get $H$ then $T$, and a CNOT ladder then entangles the chain; in the second, the ladder first makes a GHZ state and the T gates follow. How many terms does the frame keep after compression as $n$ grows?

As an operator, $T$ on qubit $q$ is a sum of two Pauli operators,

$$
T_q=\frac{1+e^{i\pi/4}}{2}\,\mathbb 1+\frac{1-e^{i\pi/4}}{2}\,Z_q,\qquad |\psi\rangle=\sum_{i=1}^{2^t}c_i\,|s_i\rangle ,
$$

so each T gate doubles the list of stabilizer states $|s_i\rangle$ in the frame. The overlaps $\langle s_i|s_j\rangle$ follow from the tableaux, and from them the reduction keeps a largest linearly independent subset of the $|s_i\rangle$ and recomputes the $c_i$ exactly, so $|\psi\rangle$ is unchanged.

The figure counts each state's terms after this reduction against the number of T gates, $t=1,\dots,5$, on a log scale, computed at $n=5,10,\dots,30$:

```wl
magicLadder[n_] := Table["CNOT" -> {i, i + 1}, {i, n - 1}];
magicProduct[n_, t_] := Join[Thread["H" -> Range[t]], Thread["T" -> Range[t]], magicLadder[n]];
magicGHZ[n_, t_] := Join[{"H" -> 1}, magicLadder[n], Thread["T" -> Range[t]]];
magicTerms[n_, gates_] := PauliStabilizer[n][gates]["Compress"]["Length"];
magicCounts = Table[magicTerms[n, #[n, t]], {t, 5}, {n, 5, 30, 5}] & /@ {magicProduct, magicGHZ};
ListLogPlot[Map[Transpose[{Range[5], First /@ #}] &, magicCounts], Joined -> True, PlotMarkers -> {Automatic, 12},
  PlotLegends -> {"H, T on qubits 1..t, then ladder", "ladder (GHZ), then T on qubits 1..t"}, Frame -> True, AspectRatio -> 0.7,
  FrameLabel -> {"T gates t", "stabilizer terms after compression"}, FrameTicks -> {{2^Range[0, 5], None}, {Range[5], None}}, PlotRange -> {All, {0.8, 45}},
  PlotLabel -> If[AllTrue[Flatten[magicCounts, 1], Equal @@ # &], "the same counts at every n = 5, 10, \[Ellipsis], 30", "the counts depend on n"], ImageSize -> 460]
```

When each T gate acts on its own $|+\rangle$, the $2^t$ terms are linearly independent and compression removes none, at every $n$, while the state vector has $2^n$ amplitudes. On the GHZ state the T gates only change the relative phase of $|0\cdots0\rangle$ and $|1\cdots1\rangle$, and two terms suffice for every $t$. For even $t$ that phase is a power of $i$, so the state is a single stabilizer state, yet the frame still keeps two terms: the count bounds the stabilizer rank from above.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Repetition code: the error rate of the decoded bit is a polynomial in the flip probability

One bit is stored in an odd number $n$ of qubits as $|0\cdots0\rangle$. Each qubit is flipped independently with probability $p$, and the bit is decoded by majority vote. For which $p$ does a longer code lower the probability $P_{\mathrm{bit}}$ that the decoded bit is wrong?

Each qubit passes through the bit-flip channel

$$
\mathcal E_p(\rho)=(1-p)\,\rho+p\,X\rho X,
$$

and majority vote fails when more than $n/2$ qubits flipped, so

$$
P_{\mathrm{bit}}(n)=\sum_{k>n/2}\binom nk p^k(1-p)^{n-k}=I_p\left(\frac{n+1}2,\frac{n+1}2\right).
$$

Whether majority vote fails depends only on how many qubits flipped, not on which ones. So for each $k=0,\dots,n$ the stabilizer state $|0\cdots0\rangle$ gets its first $k$ qubits flipped by $X$ gates, qubit $j$ reads 1 when its generator $Z_j$ has sign $-1$, and a tableau that decodes wrong contributes $\binom nk p^k(1-p)^{n-k}$, the weight of all patterns with $k$ flips. This gives $P_{\mathrm{bit}}(p)$ exactly from $n+1$ tableaux instead of $2^n$ branches, which reaches $n=101$, and it equals $I_p$ for every $n$ shown:

```wl
repFlipped[n_, k_] := QuantumCircuitOperator[Table["X" -> q, {q, k}]][PauliStabilizer[n]];
repRate[n_] := Total[Table[Boole[Count[repFlipped[n, k]["StabilizerSigns"], -1] > n/2] Binomial[n, k] p^k (1 - p)^(n - k), {k, 0, n}]];
repNs = {1, 3, 5, 7, 21, 101}; repRates = repRate /@ repNs;
repPanels = {Plot[Evaluate[repRates], {p, 0, 1}, WorkingPrecision -> 20, PlotLegends -> (Row[{"n = ", #}] & /@ repNs), Frame -> True, FrameLabel -> {"flip probability p of each qubit", Row[{Subscript["P", "bit"], ":  probability the majority vote is wrong"}]},
    Prolog -> {{Opacity[0.18], RGBColor[0.3, 0.75, 0.45], Rectangle[{0, 0}, {1/2, 1}]}, {Opacity[0.18], RGBColor[0.9, 0.4, 0.35], Rectangle[{1/2, 0}, {1, 1}]},
      Text[Style["longer code helps", 11, FontFamily -> "Helvetica"], {1/4, 0.94}], Text[Style["longer code hurts", 11, FontFamily -> "Helvetica"], {3/4, 0.06}]},
    PlotLabel -> Row[{Subscript["P", "bit"], "(n+2) < ", Subscript["P", "bit"], "(n)  \[DoubleLongLeftRightArrow]  ",
       First[Union[MapThread[Reduce[#2 < #1 && 0 < p < 1, p] &, {Most[Take[repRates, 4]], Rest[Take[repRates, 4]]}]]]}], ImageSize -> 320],
   LogLogPlot[Evaluate[repRates], {p, 10^-3, 1/2},
    WorkingPrecision -> 20, PlotRange -> {{10^-3, 1/2}, {10^-16, 1}},
    Prolog -> {{Opacity[0.18], RGBColor[0.3, 0.75, 0.45], Rectangle[Scaled[{0, 0}], Scaled[{1, 1}]]}, Text[Style["longer code helps", 11, FontFamily -> "Helvetica"], Scaled[{0.03, 0.06}], {-1, 0}]}, Frame -> True, FrameLabel -> {"flip probability p of each qubit", Row[{Subscript["P", "bit"], ":  probability the majority vote is wrong"}]},
    PlotLabel -> Row[{Subscript["P", "bit"], " \[TildeTilde] ", TraditionalForm[HoldForm[Binomial[n, (n + 1)/2] p^((n + 1)/2)]], "  at small p"}], ImageSize -> 320]};
Legended[Row[{First[First[repPanels]], Last[repPanels]}, Spacer[10]], legendBelow[Last[First[repPanels]]]]
```

For $n=3$ the rate has no linear term, so at small $p$ the code fails far less often than a bare qubit; on the log-log axes each code becomes a straight line at small $p$, with slope equal to the smallest number of flips that defeats the majority. All curves meet at $p=1/2$ and tend to a step there as $n$ grows, and the exact threshold is the same for each pair of neighboring codes drawn: below one half the longer code is better, above it worse. For every odd $n=2m+1$ the difference factors as $P_{\mathrm{bit}}(n+2)-P_{\mathrm{bit}}(n)=\binom{2m+1}{m}\,{}[p(1-p)]^{m+1}(2p-1)$, which has the sign of $2p-1$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Variational ground state: plain against natural gradient descent

A variational quantum eigensolver looks for the ground state of $\hat H=X$ by adjusting the two angles of a one-qubit circuit to lower $\langle\hat H\rangle$. Plain gradient descent steps against the gradient; quantum natural gradient descent first rescales it by the geometry of the state space. From different starting angles and learning rates $\eta$, which optimizer reaches the ground energy in fewer steps?

The circuit, its energy and the update rules are

$$
|\psi(\theta,\phi)\rangle=P(2\phi)\,R_Y(2\theta)|0\rangle=\cos\theta\,|0\rangle+e^{2i\phi}\sin\theta\,|1\rangle,\qquad E(\theta,\phi)=\langle\psi|X|\psi\rangle=\sin2\theta\cos2\phi,
$$

$$
\boldsymbol\theta_{k+1}=\boldsymbol\theta_k-\eta\,\nabla E\quad\text{(plain)},\qquad \boldsymbol\theta_{k+1}=\boldsymbol\theta_k-\eta\,g^{-1}\nabla E\quad\text{(natural)},
$$

with the Fubini-Study metric $g_{ij}=\mathrm{Re}\left(\langle\partial_i\psi|\partial_j\psi\rangle-\langle\partial_i\psi|\psi\rangle\langle\psi|\partial_j\psi\rangle\right)=\mathrm{diag}(1,\sin^22\theta)$. It vanishes in the $\phi$ direction at the poles $\theta=0,\pi/2$, where $\phi$ no longer changes the state.

The metric $g$ is that of the circuit's state; both optimizers run 40 steps on the exact gradient:

```wl
vqeState = QuantumCircuitOperator[{"RY"[2 \[FormalTheta]], "P"[2 \[FormalPhi]]}][];
vqeEnergy[th_, ph_] = ComplexExpand[vqeState["Dagger"][QuantumOperator["X"][vqeState]]["Scalar"]] /. {\[FormalTheta] -> th, \[FormalPhi] -> ph};
vqeGrad = Function[{th, ph}, Evaluate[D[vqeEnergy[th, ph], {{th, ph}}]]];
vqeMetric = FubiniStudyMetricTensor[vqeState, "Parameters" -> {\[FormalTheta], \[FormalPhi]}];
vqePanel[\[Eta]_, start_] := ListLinePlot[{
    vqeEnergy @@@ Re[QuantumNaturalGradientDescent[vqeEnergy, vqeMetric, "InitialPoint" -> start, "LearningRate" -> \[Eta], "MaxIterations" -> 40, "Gradient" -> vqeGrad]],
    vqeEnergy @@@ GradientDescent[vqeEnergy, start, "LearningRate" -> \[Eta], "MaxIterations" -> 40, "Gradient" -> vqeGrad]}, DataRange -> {0, 40},
   PlotRange -> {-1.1, 1.1}, PlotLegends -> {"natural gradient", "plain gradient"}, Axes -> False, Frame -> True, FrameLabel -> {"step", "E"},
   PlotLabel -> Row[{"\[Eta] = ", \[Eta], ",   (\[Theta], \[Phi]) = (", Row[start, ", "], ")"}], ImageSize -> 280];
vqePanels = Outer[vqePanel, {0.05, 0.2}, {{\[Pi]/12, \[Pi]/12}, {\[Pi]/3, \[Pi]/12}, {0.01, 1}}, 1];
Legended[Grid[Map[First, vqePanels, {2}]], legendBelow[Last[vqePanels[[1, 1]]]]]
```

At the smaller rate the natural gradient reaches the ground energy in fewer steps from every start. At the larger rate, from $(\pi/12,\pi/12)$ and $(0.01,1)$, its rescaled steps overshoot and the energy climbs back up before it falls, so plain descent gets there sooner. From $(\pi/3,\pi/12)$ plain descent, at either rate, stalls at $E=0$ at $(\theta,\phi)=(\pi/2,\pi/4)$, a point on the pole $\theta=\pi/2$ where $\partial_\theta E=-2\cos2\phi$ also vanishes, a saddle although $|1\rangle$ is not an eigenstate of $X$; the natural gradient follows the steepest descent on the states themselves and reaches the ground energy.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Quantum linear solver: HHL on four qubits

Solve $A\boldsymbol x=\boldsymbol b$ for $A=\begin{pmatrix}1&-1/3\\-1/3&1\end{pmatrix}$ and the unit vector $\boldsymbol b=(\cos\beta,\sin\beta)$. The Harrow-Hassidim-Lloyd (HHL) circuit loads $\boldsymbol b$ into one qubit, writes the eigenvalues of $A$ into a two-qubit clock by phase estimation, rotates an ancilla by an angle set by each eigenvalue, clears the clock, and keeps only the runs where the ancilla reads 1. Does the kept qubit give the probabilities $|x_j|^2/|\boldsymbol x|^2$ of the solution?

$A$ has eigenvalues $\lambda_j=2/3,\,4/3$ with eigenvectors $|u_j\rangle$, and $|b\rangle=\sum_jb_j|u_j\rangle$. Phase estimation of $U=e^{iAt}$ with $t=3\pi/4$ writes $\tilde\lambda_j=2^2\lambda_jt/2\pi=1,2$ into the clock, exactly, because the eigenvalue ratio is 2. The controlled rotation $R_Y(\theta_j)$ with $\sin(\theta_j/2)=1/\tilde\lambda_j$, followed by clearing the clock, gives

$$
\sum_jb_j\,|u_j\rangle\,|0_a\rangle\;\longrightarrow\;\sum_jb_j\,|u_j\rangle\left(\sqrt{1-\tilde\lambda_j^{-2}}\,|0_a\rangle+\tilde\lambda_j^{-1}\,|1_a\rangle\right),
$$

and the branch with the ancilla in $|1\rangle$ is proportional to $A^{-1}|b\rangle$.

Each clock value sets one bit, so each rotation needs a single control. The circuit is phase estimation without its initial $X$ and final measurements; the ancilla and solution qubit are measured for general $\beta$ and compared with the direct solution of the linear system:

```wl
hhlA = {{1, -1/3}, {-1/3, 1}};
hhlQPE = QuantumCircuitOperator["PhaseEstimation"[QuantumOperator[MatrixExp[I 3 \[Pi]/4 hhlA]], 2]][[2 ;; -3]];
hhlCircuit = QuantumCircuitOperator[{QuantumState[{Cos[\[Beta]], Sin[\[Beta]]}] -> {4}, hhlQPE -> {2, 3, 4},
    Splice[MapThread["C"["RY"[#1]] -> {#2, 1} &, {2 ArcSin[1/{1, 2}], {3, 2}}]], hhlQPE["Dagger"] -> {2, 3, 4}, {1}, {4}}];
hhlP = FullSimplify[ComplexExpand[hhlCircuit[]["ProbabilitiesList"]], \[Beta] \[Element] Reals];
hhlExact = Last[Normalize[LinearSolve[hhlA, {Cos[\[Beta]], Sin[\[Beta]]}]]]^2;
{hhlKept, hhlCond} = {#[[3]] + #[[4]], #[[4]]/(#[[3]] + #[[4]])} &[hhlP];
Column[{Labeled[hhlCircuit["Diagram", ImageSize -> 600], Style["HHL: phase estimation, controlled rotation of the ancilla, uncompute", 13, FontFamily -> "Helvetica"], Top],
  Plot[Evaluate[{hhlExact, hhlCond, hhlKept}], {\[Beta], 0, \[Pi]}, PlotStyle -> {Thick, Dashed, Automatic}, PlotRange -> {0, 1.05},
 Frame -> True, FrameLabel -> {"\[Beta]", "probability"}, FrameTicks -> {{Automatic, None}, {Range[0, \[Pi], \[Pi]/4], None}},
 PlotLegends -> {Row[{"LinearSolve:  ", Subsuperscript["x", 2, 2], "/|x|\.b2"}], "HHL:  P(solution qubit 1 | ancilla 1)", "HHL:  P(ancilla 1)"},
 PlotLabel -> Style[Row[{"HHL - LinearSolve = ", FullSimplify[hhlCond - hhlExact, \[Beta] \[Element] Reals],
     ",    P(ancilla 1) = ", TraditionalForm[TrigReduce[hhlKept]]}], 13, FontFamily -> "Helvetica"], ImageSize -> 480]}, Center, Spacings -> 2]
```

The HHL probability equals the direct solution identically in $\beta$: the kept qubit carries $|x_2|^2/|\boldsymbol x|^2$. The price is the post-selection: a run is always kept when $\boldsymbol b$ lies along the eigenvector of the smaller eigenvalue, whose rotation turns the ancilla fully to $|1\rangle$, and only a quarter of the time along the other. The identity holds because the two-qubit clock represents both eigenvalues exactly.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Compiling a rotation from H and T gates: each T gate buys a fixed factor in precision

A fault-tolerant qubit offers only a finite gate set: the Clifford gates generated by $H$ and $S=T^2$, which are cheap, and the $T$ gate, which is expensive. Any target rotation $U$ can only be approximated by a product of them. How many $T$ gates does a given precision cost?

With $T=\mathrm{diag}(1,e^{i\pi/4})$ and $S=T^2$, every product of these gates equals, up to a global phase, a normal form (Matsumoto and Amano)

$$
W=\left(T\ \text{or}\ 1\right)\,s_1s_2\cdots s_k\,C,\qquad s_i\in\{HT,\ SHT\},\qquad C\in\text{the 24 Cliffords},
$$

whose $T$ count is $k$ or $k+1$, so from $T$ count 1 on, each extra $T$ gate doubles the number of candidates. The error of $W$ is $\epsilon=1-\frac12|\mathrm{Tr}\,W^\dagger U|$, which ignores the global phase and grows as the square of the rotation angle of $W^\dagger U$. Rotations up to phase fill a three-dimensional space, so $2^T$ circuits cannot come closer to a typical target than a distance $\propto2^{-T/3}$, which sets the floor $\epsilon\propto2^{-2T/3}$; whether the circuits spread evenly enough to reach it is what the enumeration tests.

Every normal form up to $T$ count 16 is enumerated for 200 rotations drawn uniformly at random, and the smallest error so far is kept at each $T$ count; the orange line has the slope $2^{-2T/3}$ and passes through the median at $T$ count 10:

```wl
{ctH, ctS, ctT} = N[{HadamardMatrix[2], DiagonalMatrix[{1, I}], DiagonalMatrix[{1, Exp[I π/4]}]}];
ctMatrix[w_] := Fold[#2 . #1 &, IdentityMatrix[2], w /. {"H" -> ctH, "S" -> ctS}];
ctCliffords = DeleteDuplicatesBy[Catenate[Table[Tuples[{"H", "S"}, l], {l, 0, 6}]],
   With[{f = Flatten[ctMatrix[#]]}, Round[f Exp[-I Arg[SelectFirst[f, Abs[#] > 0.1 &]]], 10.^-6]] &];
ctLevels = NestList[Join[{#[[1]] . ctH . ctT, Join[{"T", "H"}, #[[2]]]} & /@ #, {#[[1]] . ctS . ctH . ctT, Join[{"T", "H", "S"}, #[[2]]]} & /@ #] &, {{IdentityMatrix[2], {}}}, 16];
ctForms[t_] := If[t == 0, ctLevels[[1]], Join[ctLevels[[t + 1]], {ctT . #[[1]], Append[#[[2]], "T"]} & /@ ctLevels[[t]]]];
ctOverlaps[t_, u_] := Abs[Flatten[Conjugate[ctForms[t][[All, 1]]], {{1}, {2, 3}}] . Transpose[Flatten[u . ConjugateTranspose[ctMatrix[#]]] & /@ ctCliffords]]/2;
ctRandomU[] := With[{q = Normalize[RandomVariate[NormalDistribution[], 4]]}, {{q[[1]] + I q[[2]], q[[3]] + I q[[4]]}, {-q[[3]] + I q[[4]], q[[1]] - I q[[2]]}}];
ctTargets = BlockRandom[SeedRandom[7]; Table[ctRandomU[], 200]];
ctBest = Transpose[Table[Max[ctOverlaps[t, u]], {t, 0, 16}, {u, ctTargets}]];
ctRun = 1 - FoldList[Max, #] & /@ ctBest;
ctQuant = Transpose[Quantile[#, {0.1, 0.5, 0.9}] & /@ Transpose[ctRun]];
ctLine = ctQuant[[2, 11]] 2^(-2 (Range[0, 16] - 10)/3);
Legended[Show[ListLogPlot[ctRun, DataRange -> {0, 16}, Joined -> True, PlotStyle -> Directive[GrayLevel[0.6, 0.25], Thin]],
  ListLogPlot[{ctQuant[[1]], ctQuant[[3]]}, DataRange -> {0, 16}, Joined -> True, PlotStyle -> Directive[ColorData[97][1], Dashed], Filling -> {1 -> {2}}, FillingStyle -> Directive[ColorData[97][1], Opacity[0.12]]],
  ListLogPlot[{ctQuant[[2]], ctLine}, DataRange -> {0, 16}, Joined -> True, PlotStyle -> {Directive[ColorData[97][1], Thick], Directive[ColorData[97][4], Opacity[.7], Thick]},
   PlotMarkers -> {{Automatic, 8}, None}],
  PlotRange -> {{0, 16}, {Log[10^-6], Log[0.3]}}, Frame -> True, FrameLabel -> {"T count", "best error ε"}, GridLines -> {Automatic, Log[10.^Range[-6, -1]]}, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin],
  PlotLabel -> Row[{Length[ctTargets], " random targets, all normal forms over ", Length[ctCliffords], " Cliffords"}], AspectRatio -> 1/2, ImageSize -> 520],
 Placed[LineLegend[{Directive[GrayLevel[0.6], Thin], Directive[ColorData[97][1], Dashed], Directive[ColorData[97][1], Thick], Directive[ColorData[97][4], Opacity[.7], Thick]},
   {"one target", "10% and 90% of targets", "median", Row[{"slope ", Superscript[2, "−2T/3"], " from counting circuits"}]}], Right]]
```

Each target's error falls in irregular steps: a target can sit far from every circuit of one $T$ count and close to one of the next. Across targets the steps average out, and the median follows the counting slope over the range shown, gaining about one decimal digit in $\epsilon$ for every five $T$ gates. The band shows how far luck moves a single target: a few $T$ gates either way.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Phase estimation: how many qubits resolve two eigenphases

A one-qubit unitary has the eigenphases $\varphi_1$ and $\varphi_2=\varphi_1+\delta$, and phase estimation is run with $t$ control qubits on a target that is an equal superposition of the two eigenvectors. How many control qubits separate the two phases in the measured distribution?

With $U|u_k\rangle=e^{2\pi i\varphi_k}|u_k\rangle$, the controls in $|+\rangle^{\otimes t}$ pick up the phases of $U^{2^{t-1}},\dots,U^2,U$ and an inverse Fourier transform reads them out. Each eigenvector contributes with its weight, so the outcome $x$ appears with probability

$$
P(x)=\sum_{k=1,2}\frac{\left|c_k\right|^2}{4^t}\left|\sum_{y=0}^{2^t-1}\exp\left(2\pi i\,y\left(\varphi_k-\frac{x}{2^t}\right)\right)\right|^2,\qquad \left|c_1\right|^2=\left|c_2\right|^2=\frac12 ,
$$

a peak of width about $2^{-t}$ around each $\varphi_k$.

Phase estimation runs on $U=\mathrm{diag}(e^{2\pi i\varphi_1},e^{2\pi i\varphi_2})$ with $\varphi_1=0.17$ and the target in $|+\rangle$; each row is the distribution for one number of control qubits, $t=3,\dots,9$, with bars of width $2^{-t}$, and dashed lines mark the two eigenphases:

```wl
qpePhi1 = 0.17;
qpeProbs[t_, δ_] := N[QuantumCircuitOperator["PhaseEstimation"[QuantumOperator[DiagonalMatrix[Exp[2 π I {qpePhi1, qpePhi1 + δ}]]], t]]][
    QuantumState[StringRepeat["0", t] <> "+"]]["ProbabilitiesList"];
qpePanel[δ_] := Graphics[{Table[With[{p = qpeProbs[t, δ]}, {ColorData[97][1], MapIndexed[Rectangle[{(First[#2] - 1)/2^t, t}, {First[#2]/2^t, t + 0.9 #1}] &, p]}], {t, 3, 9}],
    {Dashed, Gray, Line[{{#, 2.8}, {#, 10}}] & /@ {qpePhi1, qpePhi1 + δ}}}, PlotRange -> {{0, 0.5}, {2.8, 10}}, AspectRatio -> 0.9, Frame -> True,
   FrameLabel -> {Row[{"measured phase x / ", Superscript[2, "t"]}], "control qubits t"}, FrameTicks -> {{Range[3, 9], None}, {Automatic, None}},
   PlotLabel -> Row[{"\[Delta] = ", δ}], ImageSize -> 330];
Column[{Labeled[QuantumCircuitOperator["PhaseEstimation"[QuantumOperator[DiagonalMatrix[Exp[2 π I {qpePhi1, qpePhi1 + 0.1}]]], 3]]["Diagram", ImageSize -> 480], Style["phase estimation with t = 3 control qubits", 13, FontFamily -> "Helvetica"], Top],
  Legended[Grid[{qpePanel /@ {0.1, 0.02}}], legendBelow[Column[{SwatchLegend[{ColorData[97][1]}, {"P(x): bar height in each row"}], LineLegend[{Directive[Gray, Dashed]}, {Row[{"eigenphases ", Subscript["\[CurlyPhi]", 1], ", ", Subscript["\[CurlyPhi]", 2]}]}]}]]]}, Center, Spacings -> 2]
```

While $2^{-t}$ exceeds $\delta$ both phases fall on the same few bars; once $2^{-t}$ is a few times smaller than $\delta$ each phase has its own peak, so a smaller separation needs more control qubits. A phase that falls between grid points $x/2^t$ spreads its probability over the nearest bars.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Shor's algorithm factors 15 and 21

To factor $N$, pick $a$ coprime to $N$ and find its order $r$, the smallest $r$ with $a^r\equiv1 \pmod N$. If $r$ is even and $a^{r/2}\not\equiv-1$, then $\gcd(a^{r/2}\pm1,N)$ are factors. Can phase estimation find $r$ from a single distribution?

The work register holds $y\in\{0,\dots,N-1\}$ in as many qubits as $N$ has bits, and the multiplier $U_a|y\rangle=|ay\bmod N\rangle$ (identity on $y\ge N$) is unitary because $a$ is invertible mod $N$. Starting from $|1\rangle=\frac1{\sqrt r}\sum_{k=0}^{r-1}|u_k\rangle$, an equal superposition of eigenvectors with $U_a|u_k\rangle=e^{2\pi ik/r}|u_k\rangle$, phase estimation with $t$ control qubits returns $x$ with $x/2^t\approx k/r$, each $k$ with probability $1/r$. When $r$ divides $2^t$ the peaks are exact; otherwise each spreads over its neighbors. The outcome nearest $k/r$ lies within $2^{-t-1}$ of it, and since $2^t>N^2$ its continued-fraction convergent with denominator below $N$ is $k/r$ in lowest terms, so $r$ is the least common multiple of those denominators; outcomes further out carry no such guarantee.

Phase estimation runs with its initial $X$ gates removed and the work register in $|1\rangle$, with $t=8$ for $N=15$ and $t=9$ for $N=21$; each outcome of probability above $0.05$ is labeled with its continued-fraction convergent $k/r$, and each title gives the order read from them and the two greatest common divisors:

```wl
shorU[nN_, a_] := With[{d = 2^BitLength[nN]}, QuantumOperator[SparseArray[Thread[Transpose[{Join[Mod[a Range[0, nN - 1], nN], Range[nN, d - 1]], Range[0, d - 1]}] + 1 -> 1], {d, d}]]];
shorProbs[nN_, a_, t_] := N[QuantumCircuitOperator["PhaseEstimation"[shorU[nN, a], t]][[BitLength[nN] + 1 ;;]]][
    QuantumState[StringRepeat["0", t] <> IntegerString[1, 2, BitLength[nN]]]]["ProbabilitiesList"];
shorPanel[nN_, a_, t_] := With[{p = shorProbs[nN, a, t]}, {peaks = Pick[Range[0, 2^t - 1], UnitStep[p - 0.05], 1]},
   {fr = Last[Select[Convergents[#/2^t], Denominator[#] < nN &]] & /@ peaks}, {r = LCM @@ Denominator[fr], pts = Transpose[{peaks/2^t, p[[peaks + 1]], fr}]},
   ListPlot[{Transpose[{Range[0, 2^t - 1]/2^t, p}], Select[pts, Denominator[Last[#]] == r &][[All, ;; 2]], Select[pts, Denominator[Last[#]] < r &][[All, ;; 2]]},
    Filling -> {1 -> Axis}, PlotMarkers -> {{"\[FilledCircle]", 2}, {"\[FilledCircle]", 10}, {"\[EmptyCircle]", 10}}, PlotRange -> {{-0.03, 1.03}, {0, 0.62}}, Frame -> True,
    Epilog -> (Text[Style[TraditionalForm[#3], 11], {#1, #2 + 0.07}] & @@@ pts),
    FrameLabel -> {Row[{"x / ", Superscript[2, t]}], "P(x)"}, FrameTicks -> {{Automatic, None}, {{#, Style[TraditionalForm[#], FractionBoxOptions -> {Beveled -> True}]} & /@ Range[0, 1, 1/4], None}},
    PlotLabel -> Row[{"N = ", nN, ",  a = ", a, ",  r = ", r, If[EvenQ[r], Row[{",  gcd = ", GCD[a^(r/2) - 1, nN], ", ", GCD[a^(r/2) + 1, nN]}], " (odd)"]}], ImageSize -> 300]];
Column[{Labeled[QuantumCircuitOperator["PhaseEstimation"[shorU[15, 2], 4]][[BitLength[15] + 1 ;;]]["Diagram", ImageSize -> 560], Style["order finding for N = 15, a = 2, drawn with 4 of the 8 control qubits, and the four-qubit multiplier", 13, FontFamily -> "Helvetica"], Top],
  Legended[PlotGrid[{shorPanel[15, #, 8] & /@ {2, 11, 14}, shorPanel[21, #, 9] & /@ {2, 4, 13}}, ImageSize -> 900],
  legendBelow[PointLegend[ColorData[97] /@ {2, 3}, {"continued fraction gives r", "gives only a divisor of r"}, LegendMarkers -> {{"\[FilledCircle]", 10}, {"\[EmptyCircle]", 10}}]]]}, Center, Spacings -> 2]
```

For $N=15$ every distribution is $r$ equal peaks at the multiples of $1/r$; for $N=21$ a peak at a $k/r$ that falls between grid points spreads over neighboring $x$, and the continued fractions of the outcomes above the cutoff still return the order. The factors follow whenever $r$ is even and $a^{r/2}\not\equiv-1$: $a=14\equiv-1 \pmod{15}$ gives only trivial divisors and $a=4$ has odd order mod 21, so in both cases the algorithm restarts with another $a$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### One oracle query: Deutsch-Jozsa and Bernstein-Vazirani

An oracle evaluates a Boolean function $f$ of $n$ bits. Deutsch-Jozsa is promised that $f$ is constant or balanced (zero on exactly half of the inputs) and must say which; Bernstein-Vazirani is promised $f(x)=s\cdot x \bmod 2$ and must find the string $s$. Does a single query settle each problem?

Both algorithms query the phase oracle $O_f|x\rangle=(-1)^{f(x)}|x\rangle$ once on $|+\rangle^{\otimes n}$ and measure each qubit in the $X$ basis, which is $H^{\otimes n}$ followed by a computational-basis measurement. The Bernstein-Vazirani circuit here realizes the oracle with CNOTs onto an extra qubit in $|-\rangle$. The outcome $z$ appears with probability

$$
P(z)=\left|\frac{1}{2^n}\sum_{x}(-1)^{f(x)+z\cdot x}\right|^2,\qquad P(0)=\left(1-\frac{2w}{2^n}\right)^2,
$$

where $w$ is the number of inputs $x$ with $f(x)=1$, and for $f(x)=s\cdot x$ the sum is $2^n\delta_{z,s}$.

Deutsch-Jozsa runs on up to four random three-bit functions of each weight $w$ (points, offset sideways; the dashed curve is $P(0)$ above), and Bernstein-Vazirani on all sixteen four-bit secrets:

```wl
djN = 3;
djZeroProb[k_] := First[QuantumCircuitOperator["DeutschJozsaPhase"[BooleanFunction[k, djN]]][]["ProbabilitiesList"]];
djPoints = BlockRandom[SeedRandom[3]; Catenate[KeyValueMap[Function[{w, ks}, With[{sample = RandomSample[ks, UpTo[4]]},
       MapIndexed[{w + 0.12 (First[#2] - (Length[sample] + 1)/2), djZeroProb[#1]} &, sample]]],
     KeySort[GroupBy[Range[0, 2^2^djN - 1], DigitCount[#, 2, 1] &]]]]];
bvTable = Table[QuantumCircuitOperator["BernsteinVazirani"[IntegerString[s, 2, 4]]][]["ProbabilitiesList"], {s, 0, 15}];
Column[{Grid[{{Labeled[QuantumCircuitOperator["DeutschJozsaPhase"[BooleanFunction[15, djN]]]["Diagram", ImageSize -> 300], Style["Deutsch-Jozsa, one balanced f", 13, FontFamily -> "Helvetica"], Top],
    Labeled[QuantumCircuitOperator["BernsteinVazirani"["1011"]]["Diagram", ImageSize -> 360], Style["Bernstein-Vazirani, s = 1011", 13, FontFamily -> "Helvetica"], Top]}}, Spacings -> 4],
  Grid[{{Show[ListPlot[djPoints, PlotMarkers -> Automatic], Plot[(1 - 2 w/2^djN)^2, {w, 0, 2^djN}, PlotStyle -> Dashed], PlotRange -> {{-0.3, 2^djN + 0.3}, {-0.05, 1.05}},
    Frame -> True, FrameTicks -> {{Automatic, None}, {Range[0, 2^djN], None}}, FrameLabel -> {"weight w", Row[{"P(z = ", StringRepeat["0", djN], ")"}]}, PlotLabel -> Row[{"Deutsch-Jozsa, n = ", djN}], ImageSize -> 360],
   ArrayPlot[bvTable, Mesh -> All, Frame -> True, FrameLabel -> {"secret s", "outcome z"},
    FrameTicks -> {{Thread[{Range[1, 16, 3], Range[0, 15, 3]}], None}, {Thread[{Range[1, 16, 3], Range[0, 15, 3]}], None}},
    PlotLabel -> "Bernstein-Vazirani, n = 4: P(z | s), black = 1, white = 0", ImageSize -> 360]}}, Alignment -> Center]}, Center, Spacings -> 2]
```

The constant functions return all zeros with certainty and the balanced ones never do, so under the promise one query decides. Every other function lands on the curve in between, where one query cannot decide. For every secret, the Bernstein-Vazirani outcome is $s$ itself with probability 1.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Search on one qudit with no entangling gate

A single $d$-level system, basis $|0\rangle,\dots,|d-1\rangle$, hides one marked level $|w\rangle$. An oracle flips the sign of $|w\rangle$, and a diffusion step reflects the state about the uniform superposition $|s\rangle$. How many oracle calls does it take to find $w$?

Starting from $|s\rangle=F|0\rangle$, with $F$ the $d$-point Fourier transform, each call applies

$$
G=D\,O,\qquad O=\mathbb 1-2|w\rangle\langle w|,\qquad D=2|s\rangle\langle s|-\mathbb 1,\qquad P_k=\left|\langle w|G^k|s\rangle\right|^2 ,
$$

and $G$ rotates the state in the plane of $|s\rangle$ and $|w\rangle$ by $2\arcsin(1/\sqrt d)\approx2/\sqrt d$, so $P_k=\sin^2\!\left((2k+1)\arcsin(1/\sqrt d)\right)$, which approaches $\sin^2(2k/\sqrt d)$ (dashed) as $d$ grows, and reaching $|w\rangle$ takes about $(\pi/4)\sqrt d$ calls.

$G$ acts repeatedly with $w=2$ for four qudit sizes, and $P_k$ is plotted against $k/\sqrt d$:

```wl
quditSearch[d_, w_ : 2] := With[{basis = QuantumBasis[{d}]}, {step = QuantumOperator[2 ConstantArray[1./d, {d, d}] - IdentityMatrix[d], {1}, basis] @ QuantumOperator[DiagonalMatrix[1. - 2. UnitVector[d, w + 1]], {1}, basis]},
   MapIndexed[{(First[#2] - 1)/Sqrt[d], #1["ProbabilitiesList"][[w + 1]]} &,
    NestList[step, QuantumOperator["Fourier"[d]][QuantumState[UnitVector[d, 1], basis]], Floor[1.6 Sqrt[d]]]]];
quditSizes = {4, 16, 64, 256};
Show[ListLinePlot[quditSearch /@ quditSizes, PlotMarkers -> Automatic, PlotLegends -> (Row[{"d = ", #}] & /@ quditSizes)],
 Plot[Sin[2 u]^2, {u, 0, 1.6}, PlotStyle -> Dashed], PlotRange -> {{-0.05, 1.65}, {-0.03, 1.04}}, Frame -> True, FrameLabel -> {Row[{"k / ", Sqrt["d"]}], "P(w)"}, ImageSize -> 420]
```

Every gate here acts on one $d$-level particle, so there is no second subsystem and no entanglement at any step, yet the marked level is found after a number of calls that grows as $\sqrt d$: in the rescaled time the curves close in on the dashed limit as $d$ grows. The smallest qudit sits off the common curve because it starts a third of the way to $|w\rangle$ and turns by $\pi/3$ per call, so one call lands it on $|w\rangle$ with certainty.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### An imported CHSH circuit reaches the Tsirelson value exactly

A referee sends random bits $x$ to Alice and $y$ to Bob, who share an entangled pair and answer with bits $a$ and $b$; they win when $x\wedge y=a\oplus b$, which no classical strategy does more than $\frac34$ of the time. The strategy arrives as an OpenQASM 3 program in which Bob's measurement is set by a rotation angle $\theta_B$. How does the winning probability depend on $\theta_B$?

The program prepares $(|00\rangle+|11\rangle)/\sqrt2$ on Alice's qubit $q_0$ and Bob's $q_3$, and puts $q_1,q_2$ in $|{+}\rangle$ so that measuring them supplies $x$ and $y$. Alice applies a Hadamard to $q_0$ when $x=1$; Bob applies $R_Y(\theta_B)=U(\theta_B,0,0)$ to $q_3$, then a Hadamard when $y=0$; all four qubits are measured in $Z$, giving $(a,x,y,b)$.

For $\theta_B=k\pi/8$, $k=0,\dots,16$, the winning probability comes exactly from the joint outcome distribution of the program's circuit:

```wl
chshProgram = "OPENQASM 3.0;
qubit[4] q;
bit[4] c;
reset q[0];
reset q[3];
U(pi/2, 0, pi) q[3];
U(pi/2, 0, pi) q[0];
swap q[0], q[3];
ctrl(0) @ negctrl(1) @ U(pi/2, pi, pi) q[0], q[3];
ctrl(1) @ negctrl(0) @ U(pi/2, 0, 0) q[0], q[3];
reset q[1];
U(pi/2, 0, pi) q[1];
reset q[2];
U(pi/2, 0, pi) q[2];
ctrl(1) @ negctrl(0) @ U(pi/2, 0, pi) q[1], q[0];
U(THETAB, 0, 0) q[3];
ctrl(0) @ negctrl(1) @ U(pi/2, 0, pi) q[2], q[3];
c[0] = measure q[0];
c[1] = measure q[1];
c[2] = measure q[2];
c[3] = measure q[3];";
chshWin = Table[{k/8, FullSimplify @ Probability[BitAnd[xBit, yBit] == BitXor[aBit, bBit], {aBit, xBit, yBit, bBit} \[Distributed]
       QuantumCircuitOperator[StringReplace[chshProgram, "THETAB" -> ToString[k] <> "*pi/8"]][]["MultivariateDistribution"]]}, {k, 0, 16}];
chshBest = First[MaximalBy[chshWin, N @* Last]];
Column[{Labeled[QuantumCircuitOperator[StringReplace[chshProgram, "THETAB" -> "pi/4"]]["Diagram", ImageSize -> 600], Style["the imported OpenQASM program, at θ_B = π/4", 13, FontFamily -> "Helvetica"], Top],
  Show[ListPlot[chshWin, PlotMarkers -> {Automatic, 9}, PlotLegends -> {"imported program"}],
 Plot[{3/4, 1/2 + Cos[π u - π/4]/(2 Sqrt[2])}, {u, 0, 2}, PlotStyle -> {Dotted, Dashed},
  PlotLegends -> {"classical bound 3/4", TraditionalForm[HoldForm[1/2 + Cos[Subscript[θ, "B"] - π/4]/(2 Sqrt[2])]]}],
 PlotRange -> {{-0.05, 2.05}, {0, 1}}, Frame -> True, FrameLabel -> {Row[{Subscript["θ", "B"], "/π"}], "winning probability"},
 PlotLabel -> Style[Row[{"largest: ", TraditionalForm[Last[chshBest]], "  at  ", Subscript["θ", "B"], "/π = ", First[chshBest]}], 13, FontFamily -> "Helvetica"], ImageSize -> 460]}, Center, Spacings -> 2]
```

Every angle stays an exact multiple of $\pi$ through the import, so each probability is an exact number. The points lie on $\frac12+\cos(\theta_B-\pi/4)/(2\sqrt2)$, which beats the classical bound only for $0<\theta_B<\pi/2$ and peaks at the Tsirelson value $\cos^2\frac\pi8$ at $\theta_B=\pi/4$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A Toffoli written out for hardware: six CNOTs, seven T gates, and the same unitary

The Toffoli gate flips a target qubit when both of its control qubits are 1, $|a,b,c\rangle\mapsto|a,b,c\oplus ab\rangle$. A device executes only one- and two-qubit gates, so a program sent to it in OpenQASM 3, the text format hardware stacks read, must spell the Toffoli out in those. How many CNOTs and $T$ gates does the written program need, and does reading the program back give the Toffoli unitary again?

Every one-qubit line of the program is a rotation $U(\theta,\phi,\lambda)$, and the gates that occur are the Hadamard $H$, the phase gate $T$ and its inverse $T^\dagger$:

$$
U(\theta,\phi,\lambda)=\begin{pmatrix}\cos\frac{\theta}{2}&-e^{i\lambda}\sin\frac{\theta}{2}\\ e^{i\phi}\sin\frac{\theta}{2}&e^{i(\phi+\lambda)}\cos\frac{\theta}{2}\end{pmatrix},\qquad H=U\left(\frac{\pi}{2},0,\pi\right),\qquad T=U\left(0,0,\frac{\pi}{4}\right),\qquad T^\dagger=U\left(0,0,\frac{7\pi}{4}\right).
$$

The Toffoli with controls $q_0,q_1$ and target $q_2$ is exported, each one-qubit line is named $H$, $T$ or $T^\dagger$ from its angles, and the program is read back and its unitary compared entry by entry with the Toffoli matrix:

```wl
toffoliProgram = QuantumQASM[QuantumCircuitOperator["Toffoli"]];
toffoliBack = QuantumQASM[toffoliProgram];
toffoliGateName = <|{1/2, 1} -> "H", {0, 1/4} -> "T", {0, 7/4} -> Superscript["T", "†"]|>;
toffoliCounts = KeyTake[Counts[StringCases[toffoliProgram, {"cx " -> "CNOT",
     "U(" ~~ θ : NumberString ~~ ", 0., " ~~ λ : NumberString ~~ ")" :> toffoliGateName[Rationalize[ToExpression[{θ, λ}]/π, 10^-12]]}]], {"CNOT", "T", Superscript["T", "†"], "H"}];
Grid[{{Framed[Style[toffoliProgram, 11, FontFamily -> "Courier"], FrameStyle -> GrayLevel[0.7], FrameMargins -> 10],
   Column[{Grid[{Keys[toffoliCounts], Values[toffoliCounts]}, Frame -> All, Spacings -> {2, 1}, BaseStyle -> {14, FontFamily -> "Helvetica"}],
     Style[Row[{"largest entry of |", Subscript["U", "read back"], " \[Minus] ", Subscript["U", "Toffoli"], "|:  ",
        ScientificForm[Max[Abs[Normal[toffoliBack["Matrix"]] - Normal[QuantumCircuitOperator["Toffoli"]["Matrix"]]]], 2]}], 13, FontFamily -> "Helvetica"]}, Center, Spacings -> 3]}},
  Spacings -> 4, Alignment -> Center]
```

The program uses six CNOTs and seven $T$-type gates, four $T$ and three $T^\dagger$, with two Hadamards on the target. Six CNOTs is the fewest any Toffoli circuit can use (Shende and Markov), and seven is the fewest $T$ gates without extra qubits (Gosset, Kliuchnikov, Mosca and Russo). The angles are written as 16-digit decimals, so the program read back reproduces the Toffoli matrix to rounding error, not exactly.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### What a line of qubits costs the quantum Fourier transform

The quantum Fourier transform $F$ on $n$ qubits couples every pair of qubits through a controlled phase. A device offers a few native gates, here $\mathrm{CZ}$, $R_z$, $\sqrt X$ and $X$, and couples only some pairs; on a line, only neighbours. How many two-qubit gates does $F$ need on a line compared with full connectivity, and is the compiled circuit still $F$?

$F$ is a sequence of Hadamards and the $n(n-1)/2$ controlled phases $\mathrm{diag}(1,1,1,e^{2\pi i/2^{k}})$, $k\geq2$, ending in a reversal of the qubit order:

$$
F|x\rangle=\frac{1}{2^{n/2}}\sum_{y=0}^{2^n-1}e^{2\pi i\,xy/2^n}|y\rangle .
$$

Each controlled phase takes two $\mathrm{CZ}$ gates, and the reversal costs nothing if the outputs are relabeled, so full connectivity needs $n(n-1)$. On a line, following each controlled phase with a swap of the same pair carries every qubit past every other once and ends in the reversed order; a controlled phase together with a swap takes three $\mathrm{CZ}$ gates, so $\frac{3}{2}n(n-1)$ suffice.

For $n=2,\dots,8$ the circuit is compiled to the native gates on both couplings (best of five compiler seeds, input qubits held in place) and its $\mathrm{CZ}$ gates are counted; each compiled unitary $U$ must satisfy $UF^\dagger=P$ with $P$ a permutation of the qubits. The dashed and dotted curves are the two counts above:

```wl
qftCoupling = <|"all-to-all" -> (Select[Tuples[Range[0, # - 1], 2], Apply[Unequal]] &), "line" -> (Catenate[{{#, # + 1}, {# + 1, #}} & /@ Range[0, # - 2]] &)|>;
qftNative[n_, map_, seed_] := QuantumQASM[QuantumCircuitOperator["Fourier"[n]], "Target" -> <|"NumQubits" -> n, "BasisGates" -> {"cz", "rz", "sx", "x"},
     "CouplingMap" -> qftCoupling[map][n]|>, "OptimizationLevel" -> 3, "SeedTranspiler" -> seed, "InitialLayout" -> Range[0, n - 1]];
qftBest = Association @ Table[{map, n} -> First[MinimalBy[qftNative[n, map, #] & /@ Range[0, 4], StringCount[#, "cz "] &]], {map, Keys[qftCoupling]}, {n, 2, 8}];
qftOffPermutation[prog_, n_] := With[{m = Normal[QuantumQASM[prog]["Matrix"]] . ConjugateTranspose[Normal[QuantumCircuitOperator["Fourier"[n]]["Matrix"]]]},
   With[{p = Round[Abs[m]]}, Max[Abs[m - Tr[Transpose[p] . m]/2^n p]]]];
Show[ListPlot[Table[{n, StringCount[qftBest[{map, n}], "cz "]}, {map, Keys[qftCoupling]}, {n, 2, 8}], PlotMarkers -> {Automatic, 10},
   PlotLegends -> {"all-to-all", "line, nearest neighbours"}],
  Plot[{n (n - 1), 3 n (n - 1)/2}, {n, 2, 8}, PlotStyle -> {Dashed, Dotted},
   PlotLegends -> {TraditionalForm[HoldForm[n (n - 1)]], TraditionalForm[HoldForm[3 n (n - 1)/2]]}],
  Frame -> True, FrameLabel -> {"qubits n", "two-qubit gates (cz)"}, PlotRange -> {0, All}, ImageSize -> 480,
  PlotLabel -> Style[Row[{"largest deviation of ", Subscript["U", "transpiled"], Superscript["F", "\[Dagger]"], " from a qubit permutation: ",
      ScientificForm[Max[KeyValueMap[qftOffPermutation[#2, Last[#1]] &, qftBest]], 2]}], 13, FontFamily -> "Helvetica"]]
```

With every pair coupled the count is exactly $n(n-1)$: two $\mathrm{CZ}$ gates per controlled phase and none for the reversal. On the line the compiled count stays at or below $\frac{3}{2}n(n-1)$ up to $n=5$ and runs above it from $n=6$ on, so the compiler's heuristic routing misses the swap network. Every compiled circuit equals $F$ followed by a relabeling of qubits, to rounding error.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Entanglement held by a pump on an IBM processor: predicted, then measured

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Stabilizer pumping of a ten-qubit cluster state on a QPU: predicted, then measured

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### An infinite Ising chain from 2d − 1 sites: the light cone of a Trotter circuit

A chain of spins with coupling $J$ in a transverse field $h$ starts with every spin up, $|0\cdots0\rangle$, and evolves under the transverse-field Ising Hamiltonian, Trotterized with step $\delta t$. What is the magnetization $\langle Z_c\rangle$ of a site deep inside the chain after $d$ steps?

With $\hbar=1$, $\hat H=J\sum_iZ_iZ_{i+1}+h\sum_iX_i$, and one step is $\prod_iR_X^{(i)}(2h\,\delta t)\prod_iR_{ZZ}^{(i,i+1)}(2J\,\delta t)$ with $R_{ZZ}(\vartheta)=e^{-i\vartheta Z\otimes Z/2}$. After $d$ steps $\langle Z_c\rangle=\langle0|U^\dagger Z_cU|0\rangle$, unchanged when the sign of $\hat H$ flips, since $\hat H$ and the initial state are real, so the flip only complex-conjugates $U$; so the sign convention, opposite to that of the Ising-ring example, does not matter here. Every gate acts on one site or on two neighbors, so each step lets $Z_c$ reach one more site to each side; gates beyond that reach cancel against their conjugates. This light cone would span the $2d+1$ sites from $c-d$ to $c+d$, but the first $ZZ$ layer only multiplies $|0\cdots0\rangle$ by a phase, so it spans only the $2d-1$ sites from $c-d+1$ to $c+d-1$, and a window of that size gives the value for a chain of any length.

The circuit runs from $|0\cdots0\rangle$ on a window of $m$ sites centered on $c$ and gives $\langle Z_c\rangle$ for every odd $m$ up to $2d+3$, with $J\delta t=0.2$; the dashed lines mark $m=2d-1$ and the value of the largest window. The drawing shows the $2d+3$-site circuit, one box per Trotter step, with each gate colored by whether it reaches $Z_c$ (key above the drawing); the third control picks a window, framed on the circuit and circled on the plot:

```wl
lcJdt = 0.2;
lcTerms[m_, hJ_] := Join[QuantumOperator["ZZ", #] & /@ Partition[Range[m], 2, 1], hJ QuantumOperator["X", {#}] & /@ Range[m]];
lcTrotter[m_, d_, hJ_] := QuantumCircuitOperator["Trotterization"[lcTerms[m, hJ], 1, d, lcJdt d]];
lcZ[m_, d_, hJ_] := With[{st = QuantumCircuitOperator[{StringRepeat["0", m], lcTrotter[m, d, hJ]}][]}, Re[st["Dagger"][QuantumOperator["Z", {(m + 1)/2}][st]]["Scalar"]]];
lcStep[d_, j_, hJ_] := With[{m = 2 d + 3, c = d + 2, k = d - j + 1}, QuantumCircuitOperator[Join[
     QuantumOperator["R"[2 lcJdt, "ZZ"], {#, # + 1}, "Label" -> Which[j == 1, "phase", Max[Abs[# - c], Abs[# + 1 - c]] <= k, "in", True, "out"]] & /@ Join[Range[1, m - 1, 2], Range[2, m - 1, 2]],
     {"Barrier"}, QuantumOperator["RX"[2 hJ lcJdt], {#}, "Label" -> If[Abs[# - c] <= k - 1, "in", "out"]] & /@ Range[m]], "step " <> ToString[j]]];
lcCone[{hJ_, d_}] := With[{m = 2 d + 3, c = d + 2}, (QuantumCircuitOperator[lcStep[d, #, hJ] & /@ Range[d]]["Diagram", "ShowGateLabels" -> False, "BarrierStyle" -> Opacity[0],
    "GateBackgroundStyle" -> {"in" -> RGBColor[0.55, 0.45, 0.85], "out" -> GrayLevel[0.93], "phase" -> RGBColor[1, 0.87, 0.65]},
    "GateBoundaryStyle" -> {"in" -> RGBColor[0.4, 0.3, 0.7], "out" -> GrayLevel[0.8], "phase" -> RGBColor[0.9, 0.6, 0.2]},
    "WireLabels" -> Table[i -> Placed[Which[i == c, Style["c", Bold], i < c, "c \[Minus] " <> ToString[c - i], True, "c + " <> ToString[i - c]], Left], {i, m}], ImageSize -> {UpTo[520], UpTo[360]}] //. EventHandler[\[FormalG]_, ___] :> \[FormalG])];
lcWin = AssociationMap[Function[hd, Table[{m, lcZ[m, hd[[2]], hd[[1]]]}, {m, 1, 2 hd[[2]] + 3, 2}]], Tuples[{{0.5, 1, 2}, Range[2, 5]}]];
lcCones = AssociationMap[lcCone, Tuples[{{0.5, 1, 2}, Range[2, 5]}]];
lcColumn[i_] := If[OddQ[i], {0.625, 1.375}, {1.625, 2.375}];
lcWindow[hJ_, d_, m_] := With[{lo = d + 2 - (m - 1)/2, hi = d + 2 + (m - 1)/2, x = First[PlotRange /. AbsoluteOptions[lcCones[{hJ, d}], PlotRange]], p = 0.08},
   With[{xl = x[[1]] + 0.1, xr = x[[2]] - 0.05, yt = -lo + 0.45, yb = -hi - 0.45,
     top = If[lo > 1, Table[4 (j - 1) + lcColumn[lo - 1] + {-p, p}, {j, d}], {}], bot = If[hi < 2 d + 3, Table[4 (j - 1) + lcColumn[hi] + {-p, p}, {j, d}], {}]},
    Show[lcCones[{hJ, d}], Graphics[{ColorData[97][3], AbsoluteThickness[2.5], Dashed, Line[Join[
         {{xl, yt}}, Catenate[{{#[[1]], yt}, {#[[1]], -lo - 0.375 - p}, {#[[2]], -lo - 0.375 - p}, {#[[2]], yt}} & /@ top], {{xr, yt}, {xr, yb}},
         Catenate[{{#[[2]], yb}, {#[[2]], -hi + 0.375 + p}, {#[[1]], -hi + 0.375 + p}, {#[[1]], yb}} & /@ Reverse[bot]], {{xl, yb}, {xl, yt}}]]}]]]];
lcPurpleZ[hJ_, d_] := With[{m = 2 d + 3, c = d + 2}, With[{st = QuantumCircuitOperator[Join[{StringRepeat["0", m]}, Catenate[Table[With[{k = d - j + 1}, Join[
         QuantumOperator["R"[2 lcJdt, "ZZ"], {#, # + 1}] & /@ Select[Range[m - 1], j > 1 && Max[Abs[# - c], Abs[# + 1 - c]] <= k &],
         QuantumOperator["RX"[2 hJ lcJdt], {#}] & /@ Select[Range[m], Abs[# - c] <= k - 1 &]]], {j, d}]]]][]},
    Re[st["Dagger"][QuantumOperator["Z", {c}][st]]["Scalar"]]]];
lcPurple = AssociationMap[lcPurpleZ @@ # &, Tuples[{{0.5, 1, 2}, Range[2, 5]}]];
lcView3[hJ_, d_, m_] := With[{pts = lcWin[{hJ, d}], exact = lcWin[{hJ, d}][[-1, 2]]}, Grid[{{
     Labeled[lcWindow[hJ, d, m], Column[{Row[{"purple gates reach ", Subscript["Z", "c"], "; grey gates cancel; orange gates only add a phase to ", Ket[{"0\[CenterEllipsis]0"}]}],
        Row[{Style["dashed frame", ColorData[97][3]], ": the ", m, "-site window, stepping around the two-qubit gates it drops"}]}, Center] // Style[#, 12, FontFamily -> "Helvetica"] &, Top],
     ListPlot[{Select[pts, #[[1]] < 2 d - 1 &], Select[pts, #[[1]] >= 2 d - 1 &], {{2 d + 5, lcPurple[{hJ, d}]}}}, PlotStyle -> {Red, ColorData[97][1], RGBColor[0.55, 0.45, 0.85]},
      PlotMarkers -> {{"\[FilledCircle]", 12}, {"\[FilledCircle]", 12}, {"\[FivePointedStar]", 20}},
      PlotLegends -> Placed[PointLegend[{Red, ColorData[97][1], RGBColor[0.55, 0.45, 0.85]}, {"window cuts the light cone", "window contains the light cone", "purple gates only"},
        LegendMarkers -> {{"\[FilledCircle]", 12}, {"\[FilledCircle]", 12}, {"\[FivePointedStar]", 16}}], Below],
      GridLines -> {{2 d - 1}, {exact}}, GridLinesStyle -> Directive[Gray, Dashed], PlotRange -> {{0, 2 d + 6}, All}, PlotRangePadding -> {Automatic, {Scaled[0.05], Scaled[0.16]}},
      Epilog -> {Text[Style["light-cone width 2d \[Minus] 1", 10, Gray], Scaled[{(2 d - 1)/(2 d + 6), 0.5}], {0, -1.4}, {0, 1}], Text[Style["infinite chain", 10, Gray], {0.2, exact}, {-1, 1.4}],
        Inset[Style["\[EmptyCircle]", 30, ColorData[97][3]], {m, Cases[pts, {m, v_} :> v][[1]]}],
        Text[Style[d (2 #1 - 1), 9, GrayLevel[0.35]], {#1, #2}, {0, -2.8}] & @@@ pts, Text[Style[2 d^2 - d, 9, GrayLevel[0.35]], {2 d + 5, lcPurple[{hJ, d}]}, {0, -2.8}]},
      PlotLabel -> Style["numbers: gates in each circuit", 10, Gray],
      Frame -> True, FrameLabel -> {"window size m (sites)", Row[{"\[LeftAngleBracket]", Subscript["Z", "c"], "\[RightAngleBracket]", " at J t = ", Rationalize[lcJdt d]}]},
      FrameTicks -> {{Automatic, None}, {Append[Range[1, 2 d + 3, 2], {2 d + 5, "purple\nonly"}], None}}, ImageSize -> 320]}}, Spacings -> 3, Alignment -> Center]];
lcViews = Association[Flatten[Table[{hJ, d, m} -> lcView3[hJ, d, m], {hJ, {0.5, 1, 2}}, {d, 2, 5}, {m, 1, 2 d + 3, 2}]]];
With[{lcViews = lcViews},
 Manipulate[lcViews[{lcH, lcD, Min[lcM, 2 lcD + 3]}],
 Row[{Control[{{lcH, 1, "h/J"}, {0.5, 1, 2}, SetterBar}], Spacer[20], Control[{{lcD, 2, "Trotter steps d"}, Range[2, 5], SetterBar}], Spacer[20],
   "window m  ", Dynamic[SetterBar[Dynamic[lcM], Range[1, 2 lcD + 3, 2]]]}], {{lcM, 3}, ControlType -> None}]]
```

Every window that contains the light cone, $m\ge2d-1$, gives the same $\langle Z_c\rangle$, so the $2d-1$-site circuit already gives the value for a bulk site of an arbitrarily long chain, while every smaller window cuts the cone and misses it. Stepping through $d$, the magnetization falls faster as $h/J$ grows, and at $h/J=2$ it changes sign within the times shown.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The noise term in the syndrome equation of a watched code

Three qubits carry the bit-flip code, each qubit flips at rate $\gamma$, and the stabilizers $\hat S_1=Z_1Z_2$, $\hat S_2=Z_2Z_3$ are measured continuously at rate $\kappa$ by detectors of efficiency $\eta$. The four syndrome sectors $j$, with signs $s_{jk}=\pm1$ and projectors $\hat\Pi_j=\frac14(1+s_{j1}\hat S_1)(1+s_{j2}\hat S_2)$, have probabilities $p_j=\mathrm{Tr}[\hat\Pi_j\rho]$. Which term does the measurement record add to the equation for the $p_j$?

With $\mathcal D[\hat c]\rho=\hat c\rho \hat c^\dagger-\frac12\{\hat c^\dagger \hat c,\rho\}$, records $dJ_k=2\sqrt{\eta\kappa}\,\langle\hat S_k\rangle dt+dW_k$ and Wiener increments $dW_k$, the state conditioned on the records obeys

$$
d\rho=\gamma\sum_{i=1}^3\mathcal D[X_i]\rho\,dt+\kappa\sum_{k=1}^2\mathcal D[\hat S_k]\rho\,dt+\sqrt{\eta\kappa}\sum_{k=1}^2\left(\hat S_k\rho+\rho \hat S_k-2\langle\hat S_k\rangle\rho\right)dW_k ,
$$

and $dp_j=\mathrm{Tr}[\hat\Pi_j\,d\rho]$.

No matrix is ever built: $\rho$ is the most general element of the Pauli algebra, with 64 free coefficients, and requiring the identity for every coefficient turns the trace of $\hat\Pi_j$ against each term into a combination of the $p_j$. The flip term, the averaged stabilizer back-action and the record's noise term of the four-number equation are:

```wl
wsyGens = {wsyX1, wsyZ1, wsyX2, wsyZ2, wsyX3, wsyZ3};
wsyAlg = NonCommutativeAlgebra[<|"Generators" -> {wsyGens}, "CommutationRelations" -> (#[[2]] ** #[[1]] + #[[1]] ** #[[2]] & /@ Partition[wsyGens, 2]),
    "Relations" -> (# ** # - 1 & /@ wsyGens)|>];
wsyStab = {wsyZ1 ** wsyZ2, wsyZ2 ** wsyZ3};
wsySigns = {{1, 1}, {-1, 1}, {-1, -1}, {1, -1}};
wsyProj[{a_, b_}] := (1 + a wsyStab[[1]]) ** (1 + b wsyStab[[2]])/4;
wsyTr[w_] := 8 ((NonCommutativeExpand[w, wsyAlg] /. _NonCommutativeMultiply -> 0) /. Thread[wsyGens -> 0]);
wsyRho = Total[MapIndexed[wsyA[First[#2]] If[Length[#1] < 2, Times @@ #1, NonCommutativeMultiply @@ #1] &, Subsets[wsyGens]]];
wsyP = Array[Subscript[p, #] &, 4];
wsyInPops[tr_] := Array[wsyC, 4] . wsyP /. First[SolveAlways[tr == Array[wsyC, 4] . (wsyTr[wsyProj[#] ** wsyRho] & /@ wsySigns), Array[wsyA, 64]]];
wsyDrift = Function[j, Simplify[γ wsyInPops[Total[wsyTr[wsyProj[j] ** (# ** wsyRho ** # - wsyRho)] & /@ {wsyX1, wsyX2, wsyX3}]]]] /@ wsySigns;
wsyFlipM = D[wsyDrift, {wsyP}] /. γ -> 1;
wsyBack = Function[j, κ wsyInPops[Total[wsyTr[wsyProj[j] ** (# ** wsyRho ** # - wsyRho)] & /@ wsyStab]]] /@ wsySigns;
wsyMean = wsyInPops[wsyTr[# ** wsyRho]] & /@ wsyStab;
wsyRecord = Outer[Sqrt[η κ] (wsyInPops[wsyTr[wsyProj[#1] ** (#2 ** wsyRho + wsyRho ** #2)]] - 2 wsyInPops[wsyTr[#2 ** wsyRho]] wsyInPops[wsyTr[wsyProj[#1] ** wsyRho]]) &, wsySigns, wsyStab, 1];
wsyCheck = Simplify[wsyRecord == 2 Sqrt[η κ] wsyP (Transpose[Transpose[wsySigns] - wsyMean])];
wsyBar = Subscript[OverBar["s"], #] & /@ {1, 2};
wsyNoise = MapIndexed[2 Sqrt[η κ] Subscript[p, First[#2]] HoldForm[Evaluate[Simplify[#1/(2 Sqrt[η κ] Subscript[p, First[#2]])]]] &, wsyRecord /. Thread[wsyMean -> wsyBar], {2}];
Style[Column[{Grid[Prepend[MapThread[{#1, Row[{"(", #2[[1]], ", ", #2[[2]], ")"}], TraditionalForm[#3], TraditionalForm[#4], Sequence @@ (TraditionalForm /@ #5)} &,
      {Range[4], wsySigns, wsyDrift, wsyBack, wsyNoise}],
     {"sector j", Row[{"(", Subscript["s", "j1"], ", ", Subscript["s", "j2"], ")"}], "flips (dt)", "stabilizer back-action (dt)",
      Row[{"record (d", Subscript["W", 1], ")"}], Row[{"record (d", Subscript["W", 2], ")"}]}],
    Frame -> All, FrameStyle -> GrayLevel[0.75], Alignment -> Center, Spacings -> {1.5, 0.9}, Background -> {None, {GrayLevel[0.93]}}, ItemStyle -> {None, {Bold}}],
   Grid[{{Row[{Subscript[OverBar["s"], "k"], " = Tr[", Subscript["S", "k"], "\[Rho]]"}], Row[Riffle[MapThread[Row[{#1, " = ", TraditionalForm[#2]}] &, {wsyBar, wsyMean}], ",   "]]},
     {Row[{"record term = 2", Sqrt["\[Eta] \[Kappa]"], " ", Subscript["p", "j"], "(", Subscript["s", "jk"], " \[Minus] ", Subscript[OverBar["s"], "k"], ")  for every j, k"}], wsyCheck}},
    Alignment -> Left, Spacings -> {2, 0.8}]}, Center, Spacings -> 1.2], 13, FontFamily -> "Helvetica"]
```

The four-number equation is integrated from the code sector, three runs and the mean of 1000 against the mean from the flip term alone; time is in units of $1/\kappa$:

```wl
wsyRun[e_, g_, m_] := BlockRandom[SeedRandom[3]; NestList[Nest[With[{dW = RandomVariate[NormalDistribution[0, Sqrt[0.001]], {m, 2}]},
        # + g # . Transpose[wsyFlipM] 0.001 + 2 Sqrt[e] # (dW . Transpose[wsySigns] - Total[(# . wsySigns) dW, {2}])] &, #, 50] &,
     ConstantArray[{1., 0., 0., 0.}, m], 400]];
wsyPanel[e_, g_] := With[{run = wsyRun[e, g, 1000][[All, All, 1]],
    flipsOnly = MatrixExp[g wsyFlipM #][[1, 1]] & /@ Subdivide[0, 20, 400]},
   ListLinePlot[Join[Transpose[run[[All, 1 ;; 3]]], {Mean /@ run, flipsOnly}], DataRange -> {0, 20},
    PlotStyle -> {Thin, Thin, Thin, Thick, Dashed}, PlotLegends -> {"run 1", "run 2", "run 3", "mean of 1000 runs", "mean from the flip term alone"},
    PlotRange -> {{0, 20}, {-0.02, 1.02}}, Frame -> True, FrameLabel -> {"κ t", Subscript["p", "code"]}, PlotLabel -> Row[{"η = ", e, ",   γ/κ = ", g}], ImageSize -> 300]];
wsyPanels = Outer[wsyPanel, {1, 0.2}, {0.02, 0.1}];
Legended[PlotGrid[Map[First, wsyPanels, {2}], ImageSize -> 700], legendBelow[Last[wsyPanels[[1, 1]]]]]
```

Each sector is pushed by its own probability times how far its signs sit from the running means, so the four probabilities form a closed equation, and the averaged back-action of the stabilizer measurement moves no probability. Conditioned on its record, each run jumps between near 0 and near 1, more sharply for the efficient detector, while the mean over runs follows the relaxation set by the flips alone, because the noise term has zero mean.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Maximum-likelihood decoding: exact logical error rates of three codes

A code stores one qubit in $n$ physical qubits. Each qubit independently suffers $X$, $Y$ or $Z$ with probabilities $p_X$, $p_Y$, $p_Z$, the checks are read without error, and a decoder turns the syndrome into a correction. How much lower is the probability $P_L$ of a logical error when the decoder picks the most probable class of errors instead of the lightest error?

Each qubit passes through the Pauli channel

$$
\mathcal E(\rho)=(1-p_X-p_Y-p_Z)\,\rho+p_X\,X\rho X+p_Y\,Y\rho Y+p_Z\,Z\rho Z,
$$

depolarizing when $p_X=p_Y=p_Z=p/3$ and $Z$-biased here as $p_X=p_Y=p/10$, $p_Z=p$. An error $E$ on the $n$ qubits has a syndrome, the checks it anticommutes with, and a class, the logical operators it anticommutes with. The minimum-weight decoder answers each syndrome with the class of the lightest error that produces it, taking the first in a fixed order when several are equally light; the maximum-likelihood decoder answers with the class of largest total probability. A round fails when the answer is not the class of the error that occurred:

$$
P_L=\sum_{E}\Pr(E)\,\left[\operatorname{class}(E)\neq\operatorname{guess}(\operatorname{syndrome}(E))\right].
$$

Each code's check matrix, one row per stabilizer with its $X$ part in blue and its $Z$ part in orange, shows where degeneracy comes from: the Shor code's six $Z$ checks each touch only two neighboring qubits, so many light errors differ by a check and share a class. Summing over all $4^n$ errors gives $P_L$ as an exact polynomial in $p$ for each decoder. The maximum-likelihood decoder picks, for each syndrome, the class that is most probable at small $p$, and keeps that choice for every $p$; for $p$ up to $0.2$, the range of the top row, that choice stays the most probable:

```wl
mlDecCases = Append[MapThread[{#1, #2 <> ", depolarizing", QECNoiseModel["Depolarizing", p]} &, {{"5QubitCode", "ShorCode", "SteaneCode"}, {"five-qubit code", "Shor code", "Steane code"}}],
   {"SteaneCode", "Steane code, Z-biased", QECNoiseModel[<|"X" -> p/10, "Y" -> p/10, "Z" -> p|>]}];
mlDecRates[code_, noise_] := Expand[QECLogicalErrorRate[QECCode[code], noise, "Decoder" -> #, "DecoderReach" -> 3]] & /@ {"MaximumLikelihood", "MinimumWeight"};
mlDecPL = Association[(#[[2]] -> mlDecRates[#[[1]], #[[3]]]) & /@ mlDecCases];
mlCheckPlot[code_, title_] := With[{c = QECCode[code]}, With[{h = c["CheckMatrix"], n = c["Qubits"]},
   Labeled[ArrayPlot[MapThread[Join[#1, 2 #2] &, {h[[All, ;; n]], h[[All, n + 1 ;;]]}], ColorRules -> {0 -> White, 1 -> ColorData[97][1], 2 -> ColorData[97][2]},
     Mesh -> All, MeshStyle -> GrayLevel[0.85], Frame -> True, FrameTicks -> None, Epilog -> {GrayLevel[0.3], AbsoluteThickness[2], Line[{{n, 0}, {n, Length[h]}}]}, ImageSize -> 20 n],
    Column[{Style[title, 12, FontFamily -> "Helvetica"], Style[Row[{"[[", Row[c["Parameters"], ","], "]]"}], 11, Gray, FontFamily -> "Helvetica"]}, Center], Top]]];
mlChecks = Labeled[Row[MapThread[mlCheckPlot, {{"5QubitCode", "SteaneCode", "ShorCode"}, {"five‐qubit code", "Steane code", "Shor code"}}], Spacer[30]],
   Style[Column[{"check matrices:", "one row per stabilizer,", "one column per qubit", Row[{Style["X part", ColorData[97][1]], " | ", Style["Z part", ColorData[97][2]]}]}, Alignment -> Left, Spacings -> 0.3], 11, FontFamily -> "Helvetica"], Right];
Column[{mlChecks, Grid[Prepend[KeyValueMap[{#1, TraditionalForm[#2[[1]]], TraditionalForm[#2[[2]]]} &, mlDecPL], Style[#, Bold] & /@ {Row[{Subscript["P", "L"], ": total probability\nof a harmful correction"}], "maximum‐likelihood decoder", "minimum‐weight decoder"}],
 Alignment -> Left, Dividers -> {None, {2 -> True}}, Spacings -> {2, 1.2}, BaseStyle -> {12, FontFamily -> "Helvetica"}, FrameMargins -> 8]}, Spacings -> 2, Alignment -> Center]
```

The top row plots $P_L/p^2$, whose value at $p=0$ is the coefficient of $p^2$, the term that sets $P_L$ at small $p$; the bottom row sets $P_L$ against $p_X+p_Y+p_Z$, the probability that an unencoded qubit suffers an error, and marks the pseudothreshold, the $p$ below which the encoded qubit fails less often:

```wl
mlDecPanel[{code_, title_, noise_}] := With[{r = mlDecPL[title]},
   With[{label = Style[title, 11, FontFamily -> "Helvetica"],
     order2 = Style[Row[{"order ", Superscript["p", 2], ":  ", TraditionalForm[Coefficient[r[[1]], p, 2] p^2], "  against  ", TraditionalForm[Coefficient[r[[2]], p, 2] p^2]}], 11, FontFamily -> "Helvetica"]},
    Plot[Evaluate[Expand[r/p^2]], {p, 0, 0.2}, PlotStyle -> {Automatic, Dashed}, PlotRange -> All, PlotLegends -> {"maximum‐likelihood decoder:\nundoes the most probable class of errors", "minimum‐weight decoder:\nundoes the lightest error"}, Axes -> False, GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.8], Dashed],
     Frame -> True, FrameLabel -> {"p", Row[{Subscript["P", "L"], " / ", Superscript["p", 2]}]}, AspectRatio -> 1/2, ImageSize -> 290, PlotLabel -> label,
     Epilog -> Inset[order2, Scaled[{0.97, 0.94}], {Right, Top}]]]];
mlDecPanels = mlDecPanel /@ mlDecCases;
mlPTPanel[{code_, title_, noise_}] := With[{r = mlDecPL[title], bare = noise["MeanWeight"]},
  With[{pts = First[SortBy[p /. Solve[# == bare && 0 < p < 1, p, Reals], N]] & /@ r},
   LogLogPlot[Evaluate[Append[r, bare]], {p, 10^-3, 1/2}, PlotStyle -> {ColorData[97][1], Directive[ColorData[97][2], Dashed], Directive[ColorData[97][3], Dashed]},
    Frame -> True, FrameLabel -> {"p", Subscript["P", "L"]}, AspectRatio -> 1/2, GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin],
    PlotLabel -> Style[Row[{"pseudothreshold  ", Row[NumberForm[N[#], 2] & /@ pts, "  against  "]}], 11, FontFamily -> "Helvetica"], FrameTicks -> {{Automatic, None}, {{0.001, 0.01, 0.1}, None}}, ImageSize -> 290,
    Prolog -> With[{a = Log[10.^-4], b = Log[2.], ya = Log[N[bare /. p -> 10^-4]], yb = Log[N[bare /. p -> 2]], lo = Log[10.^-8], hi = Log[3.]},
      {{Opacity[0.12], ColorData[97][3], Polygon[{{a, ya}, {b, yb}, {b, lo}, {a, lo}}]}, {Opacity[0.12], ColorData[97][4], Polygon[{{a, ya}, {b, yb}, {b, hi}, {a, hi}}]},
       Text[Style["error correction helps", 10, ColorData[97][3], FontFamily -> "Helvetica"], Scaled[{0.72, 0.1}]], Text[Style["error correction hurts", 10, ColorData[97][4], FontFamily -> "Helvetica"], Scaled[{0.28, 0.9}]]}],
    Epilog -> {PointSize[0.03], MapThread[{#2, Point[Log[N[{#1, bare /. p -> #1}]]]} &, {pts, {ColorData[97][1], ColorData[97][2]}}]}]]];
mlPTPanels = mlPTPanel /@ mlDecCases;
Legended[Column[{PlotGrid[{First /@ mlDecPanels}, ImageSize -> 1200], PlotGrid[{mlPTPanels}, ImageSize -> 1200]}, Spacings -> 1.5],
 Placed[LineLegend[{ColorData[97][1], Directive[ColorData[97][2], Dashed], Directive[ColorData[97][3], Dashed]},
   {"maximum\[Hyphen]likelihood decoder:\nchoices fixed at small p, exact up to p = 0.2", "minimum\[Hyphen]weight decoder:\nundoes the lightest error", Row[{"unencoded qubit: error probability ", Subscript["p", "X"], " + ", Subscript["p", "Y"], " + ", Subscript["p", "Z"]}]}, LegendLayout -> {"Row", 1}], Below]]
```

Under depolarizing noise the two decoders give the same polynomial for each of the three codes, the same in both columns of the table. $X$, $Y$ and $Z$ are equally likely, so the lightest errors of a syndrome are also its most probable ones, and for these three codes the class the lightest error points to also carries the most probability; for the five-qubit code this is plain, since its fifteen nonzero syndromes come from the fifteen one-qubit errors. Under $Z$-biased noise the two part. A Steane syndrome left by two errors can also be left by two other errors of the same weight, one pair an $X$ and a $Z$, the other an $X$ and a $Y$, ten times less likely, and in different classes; counting weight alone, the minimum-weight decoder sometimes undoes the unlikely pair, while maximum likelihood weighs the classes and lowers the $p^2$ coefficient. Over the plotted range the maximum-likelihood curve never lies above the minimum-weight one.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A surface code measured by noisy gates: the exact chance that a round fails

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The toric code in a field: four ground states that split only at order $h^L$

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Noise inside the circuit that measures the checks

The five-qubit code corrects any one error when its checks are read perfectly; the bit-flip and phase-flip codes correct any one error of a single type. Here a circuit reads the checks, and every gate, reset and readout in it fails with probability $p$. What does noise inside the measuring circuit do to the protection the code gives?

Each check $g$ is measured with a reset ancilla: every data qubit in the support of $g$ is rotated so that its letter becomes $Z$ ($H$ for $X$), CNOTs copy those qubits' parity into the ancilla, the rotations are undone, and the ancilla is read. After each one-qubit gate $X$, $Y$ or $Z$ strikes with probability $p/3$ each, after each CNOT one of the 15 two-qubit Paulis with probability $p/15$ each, and each reset and each readout is flipped with probability $p$; waiting qubits do not err. One noisy round is followed by a perfect readout of the data, and the decoder reads the round's syndrome and its change at the final readout. The transversal extraction instead measures each check through a verified cat state with one qubit per data qubit of $g$, each coupled to its data qubit by one two-qubit gate, and keeps only shots that pass the verification. As a reference, code capacity puts depolarizing noise of rate $p$ on the data and reads the checks perfectly.

$P_L$ for the five-qubit code (checks the cyclic shifts of $XZZXI$) is an exact polynomial in $p$, shown with the transversal rate at six values of $p$; the second panel plots $P_L/p$ for the bit-flip code (checks $Z_1Z_2$, $Z_2Z_3$) and the phase-flip code (checks $X_1X_2$, $X_2X_3$):

```wl
faultCircNoise = <|"code capacity" -> QECNoiseModel["Depolarizing", p], "circuit, all locations" -> QECNoiseModel["Circuit", p],
   "circuit, one-qubit gates noiseless" -> QECNoiseModel["Circuit", <|"TwoQubit" -> p, "Measurement" -> p, "Reset" -> p|>]|>;
faultCircRate[code_, "code capacity"] := Expand[QECLogicalErrorRate[QECCode[code], faultCircNoise["code capacity"]]];
faultCircRate[code_, key_] := Expand[QECLogicalErrorRate[QECCode[code], faultCircNoise[key], "Rounds" -> 1]];
faultCircFive = faultCircRate["5QubitCode", #] & /@ {"code capacity", "circuit, all locations"};
faultCircTransversal = Table[{q, QECLogicalErrorRate[QECCode["5QubitCode"], QECNoiseModel["Circuit", q], "Rounds" -> 1, "Extraction" -> "Transversal"]}, {q, 10.^Range[-4, -1.5, 0.5]}];
faultCircPairs = Append[Tuples[{{"code capacity", "circuit, all locations"}, {"BitFlipCode", "PhaseFlipCode"}}], {"circuit, one-qubit gates noiseless", "PhaseFlipCode"}];
faultCircDual = faultCircRate[#2, #1] & @@@ faultCircPairs;
faultCircLabel[s_] := Style[s, 12, FontFamily -> "Helvetica"];
Grid[{{
   ListLogLogPlot[Append[Table[{q, # /. p -> q}, {q, 10.^Range[-4, -1.5, 0.05]}] & /@ faultCircFive, faultCircTransversal], Joined -> {True, True, False}, PlotMarkers -> {None, None, Automatic},
    PlotLegends -> Placed[{"code capacity", "bare-ancilla circuit", "transversal circuit, kept shots"}, Below], Frame -> True, FrameLabel -> {"p", Subscript["P", "L"]}, ImageSize -> 380,
    PlotLabel -> faultCircLabel[Column[{"five-qubit code", Row[{"bare ancilla:  ", Subscript["P", "L"], " = ", TraditionalForm[Coefficient[Last[faultCircFive], p, 1] p], " + O(", Superscript["p", 2], ")"}]}, Alignment -> Center]]],
   Plot[Evaluate[Expand[Cancel[faultCircDual/p]]], {p, 0, 0.05}, PlotStyle -> {Automatic, Dashed, Automatic, Dashed, DotDashed}, PlotRange -> All, Frame -> True,
    FrameLabel -> {"p", Row[{Subscript["P", "L"], " / p"}]}, ImageSize -> 380,
    PlotLegends -> Placed[LineLegend[Automatic, Row[{#2 /. {"BitFlipCode" -> "bit flip", "PhaseFlipCode" -> "phase flip"}, ", ", #1}] & @@@ faultCircPairs, LegendLayout -> "Column"], Below],
    PlotLabel -> faultCircLabel[Column[{"bit-flip and phase-flip codes", Row[{"all locations, bit flip ", TraditionalForm[Coefficient[faultCircDual[[3]], p, 1] p], ",  phase flip ", TraditionalForm[Coefficient[faultCircDual[[4]], p, 1] p]}]}, Alignment -> Center]]]
   }}, Alignment -> Top, Spacings -> 2]
```

With the bare ancilla the five-qubit code fails at first order in $p$: one fault on an ancilla partway through its CNOTs spreads to several data qubits. The transversal extraction restores the second-order slope of code capacity on the kept shots, although at the largest values of $p$ it fails more often than the bare ancilla. The bit-flip and phase-flip codes fail identically at code capacity but not once their checks are measured by a circuit, because only the $X$ checks need $H$ gates on the data: with one-qubit-gate noise switched off, the phase-flip code falls back onto the bit-flip curve.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A diagonal magic circuit as one phase polynomial

Start $n$ qubits in $|+\rangle^{\otimes n}$, apply $T$ to every qubit, $CZ$ to every neighboring pair and one $CCZ$ to qubits 1, 2, 3. Each $T$ doubles a sum of stabilizer states, so kept that way the state would need $2^n$ terms. What does one amplitude of the result cost as $n$ grows?

Every gate is diagonal in the computational basis, so it only multiplies $|x\rangle$ by a power of $\omega=e^{i\pi/4}$: $T_q$ by $\omega^{x_q}$, $CZ$ by $\omega^{4x_qx_{q+1}}$, $CCZ$ by $\omega^{4x_1x_2x_3}$. The whole circuit is one phase polynomial over $\mathbb Z_8$,

$$
U|+\rangle^{\otimes n}=2^{-n/2}\sum_{x\in\{0,1\}^n}\omega^{\varphi(x)}|x\rangle,\qquad \varphi(x)=\sum_{q=1}^{n}x_q+4\sum_{q=1}^{n-1}x_qx_{q+1}+4x_1x_2x_3 \bmod 8,
$$

so an amplitude is the single term $\langle y|U|+\rangle^{\otimes n}=2^{-n/2}\,\omega^{\varphi(y)}$.

$\varphi$ is held as a phase polynomial, with the register starting in $|+\rangle^{\otimes n}$; the figure times, fastest of three, building it, reading the amplitude of $|10\cdots0\rangle$, and reading the same amplitude from the dense state vector of the circuit with an $H$ layer in front:

```wl
phasePolyGates[n_] := Join[Thread["T" -> Range[n]], Table["CZ" -> {q, q + 1}, {q, n - 1}], {"C"["Z" -> 3, {1, 2}]}];
phasePolyState[n_] := QuantumCircuitOperator[phasePolyGates[n]][Method -> {"Stabilizer", "Compress" -> "PhasePolynomial"}];
phasePolyY[n_] := PadRight[{1}, n];
SetAttributes[phasePolyTime, HoldFirst];
phasePolyTime[expr_] := Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[expr], 3];
phasePolyTimes = {
   Table[{n, phasePolyTime[phasePolyState[n]]}, {n, 10, 100, 10}],
   Table[With[{s = phasePolyState[n]}, {n, phasePolyTime[s["Amplitude", phasePolyY[n]]]}], {n, 10, 100, 10}],
   Table[{n, phasePolyTime[QuantumCircuitOperator[Join[Thread["H" -> Range[n]], phasePolyGates[n]]][]["StateVector"][[2^(n - 1) + 1]]]}, {n, 4, 18, 2}]};
ListLogPlot[phasePolyTimes, Joined -> True, PlotMarkers -> Automatic, Frame -> True, FrameLabel -> {"qubits n", "seconds"},
  PlotLegends -> {"build the phase polynomial", "one amplitude from it", "dense state vector"},
  PlotLabel -> Style[Row[{"\[LeftAngleBracket]10\[CenterEllipsis]0|\[Psi]\[RightAngleBracket] at n = 20:  ", TraditionalForm[phasePolyState[20]["Amplitude", phasePolyY[20]]]}], 13, FontFamily -> "Helvetica"],
  ImageSize -> 480]
```

The dense state vector rises from a fixed floor into exponential growth, a straight line on the log scale. Building $\varphi$ and reading one amplitude from it grow slowly with $n$ and continue to $n=100$, where a dense vector of $2^{100}$ entries cannot be stored, because an amplitude is $\varphi$ evaluated at one bit string rather than a sum over $2^n$ terms. At $n=20$ that amplitude is a single term: the $2^{-n/2}$ of a flat superposition times the phase $\omega$ that the one $T$ acting on $x_1=1$ wrote into it.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

## Light: interferometers and phase space

The examples in this section are light in linear optical networks and in phase space. Photons meet at beam splitters: the Hong-Ou-Mandel dip with loss and with partly distinguishable photons, bunching, suppression laws in Fourier interferometers, the cost of one boson-sampling amplitude, and a nonlinear sign gate built from linear optics. Squeezed vacua, cat states, heralded states and squeezed thermal light are then drawn as Wigner and Husimi functions, where negative regions mark nonclassical light, and homodyne detection reads their quadratures. QF describes the network by its transfer matrix and gives output probabilities with the photon numbers, angles and phases left symbolic where it can; WL turns states into quasi-probability distributions and draws them.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A beam splitter with symbolic photon numbers

$n_1$ and $n_2$ photons enter the two ports of a beam splitter with mixing angle $\theta$ and phase $\varphi$. What is the probability of finding $m$ photons in the first output, for every photon number at once?

The splitter rotates the creation operators,

$$
\hat a_1^\dagger\to\cos\theta\,\hat a_1^\dagger+e^{i\varphi}\sin\theta\,\hat a_2^\dagger,\qquad \hat a_2^\dagger\to-e^{-i\varphi}\sin\theta\,\hat a_1^\dagger+\cos\theta\,\hat a_2^\dagger,
$$

so it conserves the photon number, and the second output holds $n_1+n_2-m$ photons.

QF returns the amplitude for general $n_1,n_2,m,\theta,\varphi$ as a Wigner D-function, and the probability as its square:

```wl
splitterAmp = Simplify[QuantumInterferometer[{"BS"[θ, φ]}]["Amplitude", {n1, n2} -> {m, n1 + n2 - m}] /.
    WignerD[{j_, a_, b_}, ψ_, β_, χ_] :> Exp[I (a ψ + b χ)] WignerD[{j, a, b}, β], Element[{θ, φ, n1, n2, m}, Reals]]
splitterProb = Simplify[Abs[splitterAmp]^2, Element[{θ, φ, n1, n2, m}, Reals]]
```

Each panel fixes the input photon numbers:

```wl
twinPanel[{p_, q_}] := Plot[Evaluate[FullSimplify[Table[splitterProb /. {n1 -> p, n2 -> q, m -> j}, {j, 0, p + q}], Element[{θ, φ}, Reals]]],
    {θ, 0, π/2}, PlotRange -> {-0.04, 1.04}, PlotStyle -> Table[Directive[If[OddQ[j], Dashed, {}], AbsoluteThickness[If[j < 2, 3, 1.6]]], {j, 0, p + q}],
    PlotLegends -> Table[Row[{"m = ", j}], {j, 0, p + q}], GridLines -> {{π/4}, None}, Frame -> True,
    FrameTicks -> {{Automatic, None}, {{#, Style[TraditionalForm[#], FractionBoxOptions -> {Beveled -> True}]} & /@ Range[0, π/2, π/8], None}}, FrameLabel -> {"θ", "P(m)"},
    PlotLabel -> Row[{"|", p, ", ", q, "⟩  →  |m, ", p + q, " − m⟩"}], ImageSize -> 270];
twinPanels = twinPanel /@ {{1, 1}, {2, 2}, {1, 3}};
Legended[PlotGrid[{First /@ twinPanels}, ImageSize -> 810], legendBelow[Last[Last[twinPanels]]]]
```

The probability is the squared Wigner D-function of a spin $j=(n_1+n_2)/2$ rotated by $2\theta$: two modes holding $N$ photons carry the spin-$N/2$ representation of SU(2), and the splitter rotates it. The phase $\varphi$ enters the D-function only as a phase factor, so it drops out of the probability. At the balanced splitter (vertical line) equal inputs never leave an odd $m$ (dashed), with $n_1=n_2=1$ the Hong-Ou-Mandel zero, while one and three photons never leave two in each output.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Photon loss, and a Hong-Ou-Mandel zero that survives it

One photon enters each input of a beam splitter with angle $\theta$ and phase $\varphi$, and attenuators of transmissivities $\eta_1$ and $\eta_2$ sit on the two outputs. Does the two-photon coincidence zero survive the loss?

Pure loss mixes the mode with a vacuum mode $\hat b$ and discards $\hat b$: $\hat a\to\sqrt\eta\,\hat a+\sqrt{1-\eta}\,\hat b$, so each photon survives independently with probability $\eta$. The splitter $\hat a_1^\dagger\to\cos\theta\,\hat a_1^\dagger+e^{i\varphi}\sin\theta\,\hat a_2^\dagger$, $\hat a_2^\dagger\to-e^{-i\varphi}\sin\theta\,\hat a_1^\dagger+\cos\theta\,\hat a_2^\dagger$ acts first, then the loss on each output, and the coincidence probability is

$$
P(1,1)=\eta_1\eta_2\cos^2 2\theta \quad\text{for every }\varphi .
$$

The coincidence probability for general $\theta,\varphi,\eta_1,\eta_2$ comes out in closed form:

```wl
lossyCoincidence = FullSimplify[QuantumInterferometer[{"BS"[θ, φ], "Loss"[η1] -> 1, "Loss"[η2] -> 2}]["Probability", {1, 1} -> {1, 1}]];
lossPairs = {{1, 1}, {0.9, 0.5}, {0.6, 0.3}};
Plot[Evaluate[lossyCoincidence /. Thread[{η1, η2} -> #] & /@ lossPairs], {θ, 0, π/2}, PlotRange -> {0, 1},
    PlotLegends -> (Row[{Subscript["η", 1], " = ", #1, ",  ", Subscript["η", 2], " = ", #2}] & @@@ lossPairs), GridLines -> {{π/4}, None}, Frame -> True,
    FrameTicks -> {{Automatic, None}, {Range[0, π/2, π/8], None}}, FrameLabel -> {"θ", "P(1, 1)"}, PlotLabel -> Style[TraditionalForm[lossyCoincidence /. {η1 -> Subscript[η, 1], η2 -> Subscript[η, 2]}], 14, FontFamily -> "Times"], ImageSize -> 420]
```

Loss only scales the coincidence curve by $\eta_1\eta_2$, the chance that both photons survive, so its zero at the balanced splitter stays for every pair of transmissivities, equal or not: a coincidence needs both photons to survive, and a surviving pair carries the lossless amplitude.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Two squeezed vacua on a balanced beam splitter

Each of two modes is squeezed from the vacuum, with complex parameters $\xi_1$ and $\xi_2$, and the modes meet on a balanced beam splitter. When does one photon appear in each output?

Each squeezer is $\hat S(\xi)=\exp\!\left[(\xi^*\hat a^2-\xi\,\hat a^{\dagger2})/2\right]$; the splitter then maps $\hat a_1^\dagger\to(\hat a_1^\dagger+\hat a_2^\dagger)/\sqrt2$, $\hat a_2^\dagger\to(\hat a_2^\dagger-\hat a_1^\dagger)/\sqrt2$.

The coincidence probability $P(1,1)$ for general $\xi_1,\xi_2$ is plotted for $\xi_1=r$, $\xi_2=q\,re^{i\phi}$ with $q=|\xi_2|/|\xi_1|$ together with the pair probabilities $P(m,m)$ for opposite squeezers $\pm r$ for general $r$, all in closed form:

```wl
pairProb = QuantumInterferometer[{"S"[ξ1] -> 1, "S"[ξ2] -> 2, "BS"[π/4]}]["Probability", {0, 0} -> {1, 1}];
oppositeSqueezers = QuantumInterferometer[{"S"[r] -> 1, "S"[-r] -> 2, "BS"[π/4]}];
squeezerPairLaw = FullSimplify[Table[oppositeSqueezers["Probability", {0, 0} -> {m, m}], {m, 0, 3}], r > 0];
coincidencePanel[q_] := Plot[Evaluate[Table[pairProb /. {ξ1 -> r, ξ2 -> q r Exp[I p]}, {p, {0, π/2, π}}]], {r, 0, 2},
    PlotRange -> {-0.005, 0.26}, PlotLegends -> {"ϕ = 0", "ϕ = π/2", "ϕ = π"}, Frame -> True, FrameLabel -> {"r", "P(1, 1)"},
    PlotLabel -> Row[{"|", Subscript["ξ", 2], "|/|", Subscript["ξ", 1], "| = ", ToString[q, InputForm]}], ImageSize -> 300];
coincidencePanels = coincidencePanel /@ {1/2, 1};
Grid[{{Labeled[Legended[Grid[{First /@ coincidencePanels}], legendBelow[Last[Last[coincidencePanels]]]],
    Style[TraditionalForm[pairProb /. {ξ1 -> Subscript[ξ, 1], ξ2 -> Subscript[ξ, 2]}], 13, FontFamily -> "Times"], Top],
  Plot[Evaluate[squeezerPairLaw], {r, 0, 2}, PlotRange -> {0, 1}, PlotLegends -> Table[Row[{"m = ", m - 1, ":  ", TraditionalForm[squeezerPairLaw[[m]]]}], {m, 4}],
    Frame -> True, FrameLabel -> {"r", "P(m, m)"}, PlotLabel -> Row[{Subscript["ξ", 1], " = r,  ", Subscript["ξ", 2], " = -r"}], ImageSize -> 300]}}]
```

The coincidence vanishes only for identical squeezers ($q=1$, $\phi=0$): the pair generator $\hat a_1^{\dagger2}+\hat a_2^{\dagger2}$ is unchanged by the splitter, so the output is again two independent squeezed vacua, each holding only even photon numbers. Any difference in strength or phase lets coincidences through, most for opposite squeezers, whose outputs carry $m$ photons each with the two-mode squeezed vacuum statistics $P(m,m)=\tanh^{2m}r/\cosh^2r$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Fourier interferometers with one photon per port

One photon enters each port of an $N$-mode interferometer whose transfer matrix is the discrete Fourier matrix. Which output patterns occur?

The network maps $\hat a_k^\dagger\to\sum_j W_{jk}\,\hat a_j^\dagger$ with $W_{jk}=\omega^{(j-1)(k-1)}/\sqrt N$ and $\omega=e^{2\pi i/N}$; each output amplitude is a permanent of an $N\times N$ matrix built from $W$.

The figure gives the exact probability of every output pattern $\{m_1,\dots,m_N\}$ from $|1,\dots,1\rangle$, for $N=2$, $3$ and $4$:

```wl
fourierProbabilities[d_] := QuantumInterferometer[FourierMatrix[d]]["Probabilities", ConstantArray[1, d]];
fourierChart[d_] := With[{pr = fourierProbabilities[d]}, BarChart[Values[pr], ChartLabels -> Placed[StringJoin[ToString /@ #["Name"]] & /@ Keys[pr], Axis, Rotate[#, Pi/2] &],
    PlotRange -> {0, 0.55}, Frame -> True, FrameLabel -> {None, "probability"}, PlotLabel -> Row[{"output patterns,  N = ", d}], AspectRatio -> Full, ImageSize -> 400]];
fourierViews = AssociationMap[Grid[{{QuantumInterferometer[FourierMatrix[#]]["Diagram", "ShowParameters" -> True, ImageSize -> {Automatic, 200}], fourierChart[#]}}, Spacings -> 3, Alignment -> Center] &, {2, 3, 4}];
With[{fourierViews = fourierViews},
 Manipulate[fourierViews[fN], Row[{Control[{{fN, 3, "modes N"}, Keys[fourierViews], SetterBar}], Spacer[20], Dynamic[Pane[Style[<|2 -> "A balanced beam splitter: {1,1} is the Hong‐Ou‐Mandel zero, so both photons leave through the same port.",
       3 -> "Only all three photons in one port, or one photon in each port, can come out; two in one port and one in another never do.",
       4 -> "Ten of the 35 patterns occur; the input pattern {1,1,1,1} itself never comes out."|>[fN], 12, LineIndent -> 0], ImageSize -> 520]]}]]]
```

Most patterns are exactly zero, among them every two-plus-one pattern at $N=3$ and the input pattern $\{1,1,1,1\}$ itself at $N=4$. Relabeling the input ports cyclically leaves the input unchanged but multiplies the amplitude of $\{m_1,\dots,m_N\}$ by $\omega^{\sum_j (j-1)m_j}$, so a pattern can occur only if that sum is a multiple of $N$, and in every network shown every pattern that passes this test does occur.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Which outputs of a tritter can go dark: every phase setting at once

One photon enters each port of a three-mode interferometer with the splitting ratios of the Fourier tritter, $1/2$, $1/3$ and $1/2$, whose three internal phases $\alpha$, $\beta$, $\gamma$ are free. Which of the ten output patterns can be made dark, and for which settings?

`QuantumInterferometer` gives all ten probabilities in closed form. Written with $\delta=\alpha-\gamma$ they no longer contain $\alpha$ or $\beta$, and `Reduce` finds, for each pattern, every $\delta$ that makes it dark:

```wl
triNet = QuantumInterferometer[{"BS"[Pi/4, α] -> {1, 2}, "BS"[ArcCos[1/Sqrt[3]], β] -> {2, 3}, "BS"[Pi/4, γ] -> {1, 2}}, 3];
triP = Simplify[ComplexExpand[TrigToExp[#]] /. γ -> α - δ, Element[{α, β, δ}, Reals]] & /@ triNet["Probabilities", {1, 1, 1}];
Enclose[ConfirmAssert[FreeQ[Values[triP], α | β] && Simplify[Total[triP]] === 1], Abort[] &];
Grid[Prepend[KeyValueMap[{#1, TraditionalForm[TrigReduce[#2]], Replace[Reduce[#2 == 0 && 0 <= δ < 2 Pi, δ, Reals], {False -> "never", r_ /; r === Reduce[0 <= δ < 2 Pi, δ, Reals] -> "always", r_ :> TraditionalForm[r]}]} &, triP],
   Style[#, Bold] & /@ {"output", "probability", "dark when"}], Alignment -> Left, Spacings -> {2, 0.8}, Dividers -> {None, {2 -> True}}]
```

Only the difference of the two outer phases matters: the middle phase $\beta$ drops out of every probability. Two patterns are dark for every setting, a zero fixed by the layout rather than tuned by interference, and $|0,0,3\rangle$ keeps the same probability throughout. The rest split into two families: $|1,1,1\rangle$ goes dark when $\delta$ is a multiple of $\pi$, four other patterns when it is an odd multiple of $\pi/2$, so one phase difference moves the darkness from one family to the other, and two patterns can never be dark.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The nonlinear sign gate of Knill, Laflamme and Milburn

A signal mode holds $c_0|0\rangle+c_1|1\rangle+c_2|2\rangle$; two auxiliary modes hold one photon and the vacuum. A three-mode network mixes them, and the auxiliary detectors herald success when they count $\{1,0\}$. A phase shifter cannot flip the sign of $c_2$ alone, since it multiplies $|n\rangle$ by $e^{in\alpha}$. What does the heralded output look like?

The network maps $\hat a_k^\dagger\to\sum_j W_{jk}\,\hat a_j^\dagger$ with the real transfer matrix (Knill, Laflamme and Milburn, Nature 409, 46 (2001))

$$
W=\begin{pmatrix}1-\sqrt2 & 2^{-1/4} & \sqrt{3/\sqrt2-2}\\ 2^{-1/4} & 1/2 & (1-\sqrt2)/2\\ \sqrt{3/\sqrt2-2} & (1-\sqrt2)/2 & \sqrt2-1/2\end{pmatrix},
$$

so the heralded output is $\sum_m c_m\langle m,1,0|\hat U|m,1,0\rangle\,|m\rangle$.

$W$ factors into beam splitters with angle and phase $(\theta,\varphi)$ and a phase shifter $\phi$; the network gives these amplitudes for $m=0,\dots,5$ (bars), and the first three give the heralded output for general $c_0,c_1,c_2$:

```wl
nsGate = QuantumInterferometer[{{1 - Sqrt[2], 2^(-1/4), Sqrt[3/Sqrt[2] - 2]}, {2^(-1/4), 1/2, (1 - Sqrt[2])/2},
    {Sqrt[3/Sqrt[2] - 2], (1 - Sqrt[2])/2, Sqrt[2] - 1/2}}];
nsAmps = RootReduce[Table[nsGate["Amplitude", {m, 1, 0} -> {m, 1, 0}], {m, 0, 5}]];
heraldedOutput = {c0, c1, c2} Take[nsAmps, 3];
Grid[{{nsGate["Diagram", "ShowParameters" -> True], Labeled[BarChart[nsAmps, PlotLabels -> Range[0, 5],
    LabelingFunction -> (Placed[TraditionalForm[#1], If[#1 >= 0, Above, Below]] &), PlotRangePadding -> {Automatic, Scaled[0.12]},
    Frame -> True, FrameLabel -> {"signal photons m", "⟨m,1,0|U|m,1,0⟩"}, ImageSize -> 400],
  Style[Row[{"heralded output  ", TraditionalForm[heraldedOutput]}], 13, FontFamily -> "Helvetica"], Top]}}, Spacings -> 3, Alignment -> Center]
```

For zero, one and two signal photons the amplitudes have the same size and only the two-photon one is negative, so every input comes out with $c_2$ flipped and the same overall factor: the gate works with a probability that does not depend on the input. From three signal photons on the amplitudes differ, so the gate works only on inputs with at most two signal photons.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A heralded two-photon phase gate: its best success for every phase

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Bosons, distinguishable particles and fermions at one beam splitter

Two particles, one in each input of a beam splitter with angle $\theta$ and phase $\varphi$, can both be transmitted or both be reflected. How likely is it that they leave through different ports?

With transfer matrix $W=\begin{pmatrix}\cos\theta & -e^{-i\varphi}\sin\theta\\ e^{i\varphi}\sin\theta & \cos\theta\end{pmatrix}$, bosons add the two histories with a plus sign, fermions with a minus sign, and distinguishable particles add their probabilities:

$$
P_\mathrm{B}=|\operatorname{Per}W|^2,\qquad P_\mathrm{F}=|\det W|^2,\qquad P_\mathrm{D}=\operatorname{Per}\left(|W_{jk}|^2\right).
$$

For general $\theta,\varphi$ the three coincidence probabilities follow from $W$ in closed form (legend):

```wl
statisticsW = QuantumInterferometer[{"BS"[θ, φ]}]["Unitary"];
statisticsCoincidences = FullSimplify[{Abs[Permanent[statisticsW]]^2, Permanent[Abs[statisticsW]^2], Abs[Det[statisticsW]]^2}, Element[{θ, φ}, Reals]];
Plot[Evaluate[statisticsCoincidences], {θ, 0, π/2}, PlotRange -> {0, 1.05}, GridLines -> {{π/4}, None},
  PlotLegends -> MapThread[Row[{#1, ":  ", TraditionalForm[#2]}] &, {{"bosons", "distinguishable", "fermions"}, statisticsCoincidences}],
  Frame -> True, FrameTicks -> {{Automatic, None}, {Range[0, π/2, π/8], None}}, FrameLabel -> {"θ", "P(1, 1)"}, ImageSize -> 420,
  Epilog -> Inset[QuantumInterferometer[{"BS"[θ, φ]}]["Diagram", "ShowParameters" -> True, ImageSize -> 85], Scaled[{0.015, 0.02}], {Left, Bottom}]]
```

The phase $\varphi$ drops out of all three. Bosons never separate at the balanced splitter, fermions separate at every $\theta$, and distinguishable particles lie between them. Bosons and fermions differ only in the sign of the exchange term; distinguishable particles have none, so their curve is the average of the other two.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Hong-Ou-Mandel with partially distinguishable photons

Two photons meet at a beam splitter with angle $\theta$ and phase $\varphi$. The first is horizontally polarized, the second is polarized at angle $\chi$, $\cos\chi\,|H\rangle+\sin\chi\,|V\rangle$, and the detectors do not resolve polarization. How does the coincidence probability depend on $\theta$ and $\chi$?

Each port carries two modes, one per polarization, so the network has four wires, ordered $1_H,2_H,2_V,1_V$. The one physical splitter, the transformation of the beam-splitter example, treats both polarizations alike, so it appears twice: once on the $H$ pair and once on the $V$ pair. Both photons enter horizontal, $|1,1,0,0\rangle$, and a waveplate on port 2 turns the second photon's polarization by $\chi$: it mixes $2_H$ and $2_V$ as a beam splitter of angle $\chi$ would. The coincidence sums over the four outputs $T$ with one photon in each port:

$$
P_\mathrm{coinc}=\sum_T\left|A(1100\to T)\right|^2 .
$$

The network, each wire labeled by its port and polarization, and $P_\mathrm{coinc}(\theta,\chi)$ for general $\theta,\varphi,\chi$ in closed form; it depends on $\chi$ only through $\cos2\chi$, so it is written as its value at $\chi=0$ times $\cos^2\chi$ plus its value at $\chi=\pi/2$ times $\sin^2\chi$:

```wl
polarizedHOM = QuantumInterferometer[{"BS"[χ, 0] -> {2, 3}, "BS"[θ, φ] -> {1, 2}, "BS"[θ, φ] -> {4, 3}}, 4];
homRaw = FullSimplify[ComplexExpand[Total[Abs[polarizedHOM["Amplitude", {1, 1, 0, 0} -> #]]^2 & /@ {{1, 1, 0, 0}, {1, 0, 1, 0}, {0, 1, 0, 1}, {0, 0, 1, 1}}]], Element[{θ, φ, χ}, Reals]];
partialCoincidence = FullSimplify[homRaw /. χ -> 0] Cos[χ]^2 + FullSimplify[homRaw /. χ -> π/2] Sin[χ]^2;
homDiagramPol = Show[polarizedHOM["Diagram", "ShowParameters" -> True, "ModeLabels" -> False],
   Graphics[{MapThread[Text[Column[{Style[#1, 11, FontFamily -> "Helvetica"], Style[#3, 10, Italic, GrayLevel[0.5]]}, Alignment -> Right, Spacings -> 0], {0.12, -#2}, {1, 0}] &,
       {{"port 1, H", "port 2, H", "port 2, V", "port 1, V"}, Range[4], {"photon a", "photon b", "empty", "empty"}}],
     Text[Style["waveplate on port 2", 11, GrayLevel[0.4]], {1, -3.3}, {0, 1}],
     Text[Style["H pair", 11, GrayLevel[0.4]], {2.85, -1.5}, {-1, 0}], Text[Style["V pair", 11, GrayLevel[0.4]], {2.85, -3.5}, {-1, 0}]}],
   PlotRange -> {{-1.05, 3.4}, {-4.75, -0.3}}, ImageSize -> 300];
homPlotPol = Plot[Evaluate[Table[partialCoincidence /. χ -> c, {c, {0, π/8, π/4, 3 π/8, π/2}}]], {θ, 0, π/2}, PlotRange -> {0, 1},
  PlotLegends -> {"χ = 0 (identical)", "χ = π/8", "χ = π/4", "χ = 3π/8", "χ = π/2 (orthogonal)"}, GridLines -> {{π/4}, None},
  Epilog -> Text[Style["balanced", 10, GrayLevel[0.5]], {π/4, 0.97}, {-1.1, 0}],
  Frame -> True, FrameTicks -> {{Automatic, None}, {Range[0, π/2, π/8], None}}, FrameLabel -> {"splitter angle θ", "P(one photon in each output port)"},
  PlotLabel -> Row[{"P = ", TraditionalForm[partialCoincidence]}], ImageSize -> 400];
Grid[{{homDiagramPol, homPlotPol}}, Spacings -> 3, Alignment -> Center]
```

The phase $\varphi$ drops out, and $P_\mathrm{coinc}$ is the Hong-Ou-Mandel curve $\cos^22\theta$ of identical photons weighted by the squared polarization overlap $\cos^2\chi$, plus the distinguishable-particle curve $(3+\cos4\theta)/4=\cos^4\theta+\sin^4\theta$ weighted by $\sin^2\chi$. At the balanced splitter only the second term survives, so the depth of the dip measures how indistinguishable the photons are.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### When n photons per port return to their inputs

$n$ photons enter each port of a beam splitter with reflectivity $R=\sin^2\theta$ and phase $\varphi$. For which reflectivities does the probability that they leave as they came, $n$ in each output, vanish?

The splitter maps $\hat a_1^\dagger\to\cos\theta\,\hat a_1^\dagger+e^{i\varphi}\sin\theta\,\hat a_2^\dagger$, $\hat a_2^\dagger\to-e^{-i\varphi}\sin\theta\,\hat a_1^\dagger+\cos\theta\,\hat a_2^\dagger$.

The amplitude $\langle n,n|\hat U|n,n\rangle$ for general $n,\theta,\varphi$ comes out in closed form (shown at $\varphi=0$); the curves substitute $n=1,\dots,4$ and $\theta=\arcsin\sqrt R$:

```wl
returnAmplitude = QuantumInterferometer[{"BS"[θ, φ]}]["Amplitude", {n, n} -> {n, n}];
Labeled[Plot[Evaluate[Table[Abs[returnAmplitude /. {n -> j, θ -> ArcSin[Sqrt[R]]}]^2, {j, 4}]], {R, 0, 1}, PlotRange -> {0, 1},
    PlotLegends -> Table[Row[{"n = ", j}], {j, 4}], Frame -> True, FrameLabel -> {"R", "P(n, n → n, n)"}, ImageSize -> 420],
  Style[TraditionalForm[returnAmplitude /. φ -> 0], 14, FontFamily -> "Times"], Top]
```

The return amplitude is the rotation matrix element $d^{\,n}_{00}(2\theta)$, which is the Legendre polynomial $P_n(\cos2\theta)=P_n(1-2R)$, so $n$ photons per port never return at the $n$ zeros of $P_n$. Since $P_n(-x)=(-1)^nP_n(x)$, every curve is symmetric about $R=1/2$, and the balanced splitter, where $x=0$, is a zero for every odd $n$ and never for even $n$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A Schrödinger-cat state in phase space

A field mode holds a superposition of two coherent states of real amplitude $\pm\alpha$ with relative phase $\varphi$. What sets the sign of its Wigner function at the origin?

With $\hat x=(\hat a+\hat a^\dagger)/\sqrt2$ and $\hat p=(\hat a-\hat a^\dagger)/i\sqrt2$, the state and its Wigner function are

$$
|\psi\rangle=\mathcal N\left(|\alpha\rangle+e^{i\varphi}|{-\alpha}\rangle\right),\qquad W(x,p)=\frac1\pi\int\langle x-y|\rho|x+y\rangle\,e^{2ipy}\,dy,
$$

and the photon-number parity $\hat\Pi=(-1)^{\hat a^\dagger\hat a}$ maps $|\alpha\rangle$ to $|{-\alpha}\rangle$. Since $\pi W(0,0)=\langle\hat\Pi\rangle$ for every state, the overlap $\langle\alpha|{-\alpha}\rangle=e^{-2\alpha^2}$ fixes the value at the origin in closed form.

$\pi W$ comes from the state on a Fock space cut at 40 levels. Each panel draws $\pi W$ as a surface over phase space, prints the computed $\pi W(0,0)$, marks $W=0$ with a white line, and all panels share one color scale:

```wl
catColors = ColorData["Rainbow"][(1 + #)/2] &;
catParity = (Exp[-2 α^2] + Cos[φ])/(1 + Exp[-2 α^2] Cos[φ]);
catPanel[amp_, phase_] := With[{w = WignerRepresentation[CatState[40][N[amp], N[phase]], {-6, 6}, {-3, 3}, "GridSize" -> 61]},
  Plot3D[π w[x, p], {x, -6, 6}, {p, -3, 3}, PlotRange -> {-1, 1}, ColorFunction -> (catColors[#3] &), ColorFunctionScaling -> False, PlotPoints -> 40, MaxRecursion -> 0,
   MeshFunctions -> {#3 &}, Mesh -> {{0}}, MeshStyle -> Directive[GrayLevel[1, 0.4], Thin], BoxRatios -> {2, 1, 0.6}, AxesLabel -> {"x", "p", "πW"}, ImageSize -> 250, PlotStyle -> Opacity[0.6], ViewPoint -> {1.2, -2.8, 0.55},
   PlotLabel -> Column[{Row[{"α = ", amp, ",   φ = ", StringReplace[ToString[phase, InputForm], "Pi" -> "π"]}], Row[{"computed πW(0,0) = ", NumberForm[π w[0, 0], {4, 3}, ExponentFunction -> (Null &)]}]}, Alignment -> Center]]];
catPanels = AssociationThread[{0.5, 1, 1.5, 2, 3}, Outer[catPanel, {0.5, 1, 1.5, 2, 3}, {0, π/2, π}]];
With[{controlNotes = controlNotes, catPanels = catPanels, catColors = catColors, catParity = catParity},
 Manipulate[Labeled[Legended[Grid[{catPanels[amp]}], Placed[BarLegend[{catColors, {-1, 1}}, LegendLabel -> "πW", LegendLayout -> "Row"], Below]],
  Style[Row[{"πW(0,0) = ⟨Π⟩ = ", TraditionalForm[catParity]}], 15, FontFamily -> "Helvetica"], Top], Row[{Control[{{amp, 2, "α"}, Keys[catPanels], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"α = ", amp}], <|0.5 -> "The lobes merge: the even cat looks like the vacuum, the odd cat like one photon, with πW = −1 at the origin.",
        1 -> "The lobes still overlap, yet W already goes negative.",
        1.5 -> "The lobes separate; fringes form between them.",
        2 -> "The lobes pull apart; fringes between them dip below zero.",
        3 -> "The fringes crowd together; at φ = π/2 the origin sits near zero."|>[amp]}}]]}]]]
```

As $\alpha$ grows the two coherent lobes, at $x=\pm\sqrt2\,\alpha$, pull apart, and the fringes along $p$ between them dip below zero and crowd together; at $\alpha=1$ the lobes still overlap, yet $W$ already goes negative. In every panel the origin takes the closed-form parity: $\varphi=0$ and $\varphi=\pi$ give parity eigenstates at $\pm1$ for every $\alpha$, while at $\varphi=\pi/2$ the parity is $e^{-2\alpha^2}$, so the origin falls toward zero, between a positive and a negative fringe.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Squeezed thermal light: Wigner against Husimi

A field mode in thermal equilibrium, with mean photon number $\bar n$, is squeezed by a degenerate parametric amplifier with squeeze parameter $r$. How do its Wigner and Husimi ellipses compare with the vacuum's?

With $\hat x=(\hat a+\hat a^\dagger)/\sqrt2$ and $\hat p=(\hat a-\hat a^\dagger)/i\sqrt2$, the state is

$$
\rho=\hat S(r)\,\rho_\mathrm{th}\,\hat S^\dagger(r),\qquad \hat S(r)=e^{r\left(\hat a^2-\hat a^{\dagger2}\right)/2},\qquad \rho_\mathrm{th}=\sum_n\frac{\bar n^{\,n}}{(1+\bar n)^{n+1}}\,|n\rangle\langle n| .
$$

The state is Gaussian, so its Wigner function is the Gaussian $W\propto e^{-v\cdot\sigma^{-1}v/2}$ in $v=(x,p)$, fixed by the quadrature covariance matrix $\sigma$ ($\sigma=\frac12$ for the vacuum). The Husimi function $Q(x,p)=\langle\alpha|\rho|\alpha\rangle/2\pi$, with $\alpha=(x+ip)/\sqrt2$, is $W$ smoothed by the vacuum's Wigner function, so it is the Gaussian with $\sigma+\frac12$. Half the peak of either lies on the ellipse $v\cdot\sigma^{-1}v=2\ln2$. Here $\sigma=(\bar n+\frac12)\,\mathrm{diag}(e^{-2r},e^{2r})$, so the $W$ ellipse enters the vacuum's circle once $r>\frac12\ln(2\bar n+1)$.

$\sigma$ comes from the state on a Fock space cut at 140 levels. Each panel draws the half-peak ellipses of $W$ and $Q$ and, dashed, those of the vacuum:

```wl
sqLevels = 140;
sqCovariance[nb_, r_] := CovarianceMatrix[SqueezeOperator[N[r], sqLevels][ThermalState[N[nb], sqLevels]]["Normalized"]];
sqPanel[nb_, r_] := With[{cov = sqCovariance[nb, r], v = {x, p}},
  ContourPlot[Evaluate[{v . Inverse[cov] . v == 2 Log[2], v . Inverse[cov + IdentityMatrix[2]/2] . v == 2 Log[2], v . v == Log[2], v . v == 2 Log[2]}],
   {x, -5, 5}, {p, -5, 5}, ContourStyle -> {Automatic, Automatic, Dashed, Dashed}, PlotLegends -> {"Wigner W", "Husimi Q", "vacuum W", "vacuum Q"},
   FrameLabel -> {"x", "p"}, PlotLabel -> Row[{OverBar["n"], " = ", nb, ",   r = ", r}], ImageSize -> 260]];
sqPanels = AssociationThread[{0, 0.5, 1}, Outer[sqPanel, {0, 0.5, 1}, {0, 0.5, 1}]];
With[{legendBelow = legendBelow, controlNotes = controlNotes, sqPanels = sqPanels},
 Manipulate[Legended[PlotGrid[{First /@ sqPanels[nb]}, ImageSize -> 780], legendBelow[Last[sqPanels[0][[1]]]]], Row[{Control[{{nb, 0.5, OverBar["n"]}, Keys[sqPanels], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{OverBar["n"], " = ", nb}], <|0 -> "Any squeezing pushes W inside the vacuum circle.",
        0.5 -> "r = 0.5 already pushes W inside the vacuum circle.",
        1 -> "r = 0.5 stays just outside; only r = 1 pushes W inside."|>[nb]}}]]}]]]
```

Squeezing narrows both ellipses along $x$ and stretches them along $p$, while thermal noise widens them in every direction, so at $\bar n=1$ the Wigner ellipse at $r=0.5$ still sits just outside the vacuum's circle and only $r=1$ pushes it inside, as the threshold predicts. $Q$ is $W$ smoothed by the vacuum, so every $Q$ ellipse is its $W$ ellipse widened by one vacuum's worth of noise: it never enters the vacuum's $W$ circle, yet it enters the vacuum's own $Q$ circle exactly when $W$ enters the vacuum's $W$ circle. Only the width of $W$ is the quadrature noise itself.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### One photon or a coherent pulse in a Mach-Zehnder interferometer

A single photon, or a coherent pulse of amplitude $\alpha$, enters port 2 of a Mach-Zehnder interferometer whose arms differ in phase by $\varphi$ and whose two beam splitters have mixing angle $\theta$. Detectors $D_1$ and $D_2$ count the photons leaving the two output ports. What does a single photon do that a classical pulse cannot?

Each splitter maps $\hat a_1^\dagger\to\cos\theta\,\hat a_1^\dagger+\sin\theta\,\hat a_2^\dagger$, $\hat a_2^\dagger\to-\sin\theta\,\hat a_1^\dagger+\cos\theta\,\hat a_2^\dagger$, and arm 1 adds $\hat a_1^\dagger\to e^{i\varphi}\hat a_1^\dagger$, so the network maps $\hat a_k^\dagger\to\sum_j W_{jk}\,\hat a_j^\dagger$. The input is $|0\rangle_1|1\rangle_2$ or $|0\rangle_1|\alpha\rangle_2$; a coherent input leaves as the coherent state with amplitudes $\beta=W(0,\alpha)$, and detector $D_j$ then fires with probability $1-e^{-|\beta_j|^2}$.

With $W$ and the photon's probabilities for general $\theta,\varphi$, the panels show the share of the light that reaches $D_1$ and the probability that both detectors fire:

```wl
mzNet = QuantumInterferometer[{"BS"[θ], "PS"[φ] -> 1, "BS"[θ]}];
mzBeta = mzNet["TransferMatrix"] . {0, α};
mzShare = {mzNet["Probability", {0, 1} -> {1, 0}], Abs[First[mzBeta]]^2/Abs[α]^2};
mzBoth = {mzNet["Probability", {0, 1} -> {1, 1}], Times @@ (1 - Exp[-Abs[mzBeta]^2])};
mzPanel[{photon_, pulse_}, label_, th_] := Plot[Evaluate[{photon, pulse /. α -> 1, pulse /. α -> 2} /. θ -> th], {φ, 0, 2 π},
    PlotRange -> {-0.02, 1.02}, FrameTicks -> {{Automatic, None}, {Range[0, 2 π, π/2], None}}, PlotStyle -> {Thick, Dashed, Dotted},
    PlotLegends -> {"|1⟩", "|α = 1⟩", "|α = 2⟩"}, Frame -> True, FrameLabel -> {"φ", label}, PlotLabel -> Row[{"θ = ", th}], ImageSize -> 300];
mzPanels = Table[mzPanel[Sequence @@ ql, th], {ql, {{mzShare, Row[{"share at ", Subscript["D", 1]}]}, {mzBoth, "P(both fire)"}}}, {th, {π/4, π/8}}];
Legended[Grid[Map[First, mzPanels, {2}]], legendBelow[Last[mzPanels[[1, 1]]]]]
```

The share reaching $D_1$ is one fringe for the photon and both pulses alike, the intensity split of a classical wave, blind to the statistics of the light; unbalanced splitters shrink it for all three. The single photon never fires both detectors, at any phase or splitting. A coherent pulse does, more often as $\alpha$ grows, except at the phases where the fringe sends all of its light to one port.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Photon statistics behind a beam splitter

Light from a source holding $\langle\hat n\rangle$ photons on average (a photon-number state $|n\rangle$, a laser in a coherent state, or a thermal lamp) falls on a beam splitter of mixing angle $\theta$, with vacuum in the other port, and a detector counts the photons in each output. Do the joint counts tell the three sources apart, whatever the splitting?

The splitter mixes the source mode $\hat a$ with the empty mode $\hat b$, and $\hat N_c,\hat N_d$ count the photons in its two outputs. The splitter, the source's second-order coherence and the detectors' normalized joint count are

$$
\hat B(\theta)=e^{\theta\left(\hat a\,\hat b^\dagger-\hat a^\dagger \hat b\right)},\qquad g^{(2)}(0)=\frac{\langle \hat a^{\dagger2}\hat a^2\rangle}{\langle \hat a^\dagger \hat a\rangle^2},\qquad \frac{\langle \hat N_c\hat N_d\rangle}{\langle \hat N_c\rangle\langle \hat N_d\rangle} .
$$

With vacuum in $\hat b$, $n$ source photons split binomially, $P(k\mid n)=\binom nk\cos^{2k}\theta\,\sin^{2(n-k)}\theta$, so $\langle \hat N_c\hat N_d\rangle=\cos^2\theta\sin^2\theta\,\langle \hat a^{\dagger2}\hat a^2\rangle$ and $\langle \hat N_c\rangle\langle \hat N_d\rangle=\cos^2\theta\sin^2\theta\,\langle \hat a^\dagger \hat a\rangle^2$: for every splitting the joint count is $g^{(2)}(0)$.

The markers are $g^{(2)}(0)$ of each source, and the lines the joint counts from the source's photon-number distribution and the splitter's exact law $P(k\mid n)$, on 70 levels:

```wl
hbtLevels = 70;
hbtSources[nb_] := hbtSources[nb] = <|"Fock |n⟩" -> FockState[nb, hbtLevels], "coherent" -> CoherentState[hbtLevels][N[Sqrt[nb]]],
    "thermal" -> ThermalState[N[nb], hbtLevels]|>;
hbtLaw = QuantumInterferometer[{"BS"[θ]}]["Probability", {n, 0} -> {k, n - k}];
hbtMoments[th_] := hbtMoments[th] = Transpose @ Table[With[{pk = N[Table[hbtLaw, {k, 0, nn}] /. {n -> nn, θ -> th}], ks = Range[0, nn]},
    {ks . pk, (nn - ks) . pk, (ks (nn - ks)) . pk}], {nn, 0, hbtLevels - 1}];
hbtRatio[th_][src_] := With[{p = src["ProbabilitiesList"], m = hbtMoments[th]}, p . m[[3]]/((p . m[[1]]) (p . m[[2]]))];
hbtData[f_] := Transpose[Table[{nb, f[#]} & /@ Values[hbtSources[nb]], {nb, 4}]];
hbtMarkers = ListPlot[hbtData[G2Coherence], PlotMarkers -> Automatic, PlotLegends -> Keys[hbtSources[1]]];
Legended[Show[First[hbtMarkers], ListLinePlot[hbtData[hbtRatio[π/4]], PlotStyle -> Dashed],
    ListLinePlot[hbtData[hbtRatio[π/8]], PlotStyle -> Dotted], PlotRange -> {{0.8, 4.2}, {-0.05, 2.2}}, Frame -> True,
    FrameTicks -> {{Automatic, None}, {Range[4], None}}, FrameLabel -> {"⟨n⟩", Row[{Superscript["g", "(2)"], "(0),   ⟨", Subscript["N", "c"], Subscript["N", "d"], "⟩/⟨",
      Subscript["N", "c"], "⟩⟨", Subscript["N", "d"], "⟩"}]}, ImageSize -> 420],
  {Last[hbtMarkers], LineLegend[Directive[Black, #] & /@ {Dashed, Dotted}, {"joint counts, θ = π/4", "joint counts, θ = π/8"}]}]
```

The joint counts at both splittings lie on the source's $g^{(2)}(0)$. The photon-number state sits below 1, at $1-1/n$, the laser at 1 and the thermal lamp at 2, so the joint counts sort the sources by their statistics while the mean photon number cannot.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### What one boson-sampling amplitude costs

$n$ identical photons enter a random lossless network of $M=2n$ modes with occupation list $S=\{s_1,\dots,s_M\}$, and we ask for the amplitude of one output list $T$. How does the cost of that one number depend on $n$ and on how the photons share the modes?

With $W$ the $M\times M$ transfer matrix and $W_{T,S}$ the $n\times n$ matrix that repeats column $k$ $s_k$ times and row $j$ $m_j$ times,

$$
A(T\leftarrow S)=\frac{\operatorname{Per}W_{T,S}}{\sqrt{\prod_k s_k!\,\prod_j m_j!}} .
$$

Ryser's and Glynn's formulas evaluate a permanent in about $n\,2^n$ operations. When modes hold several photons, the amplitude can instead be grouped into a sum of $\min\{\prod_k(s_k+1),\prod_j(m_j+1)\}$ terms, each costing about one multiply per pair of occupied input and output modes; the computation here takes this grouped sum only when its estimated cost is about 50 times below $n\,2^n$.

Each amplitude is timed as the fastest of five runs, each with cleared caches, with the input in the first $n$ modes and the output pattern moved to the last $n$:

```wl
bsOccupations[n_] := PadRight[#, 2 n] & /@ <|"collision-free" -> ConstantArray[1, n],
    "pairs" -> Append[ConstantArray[2, Quotient[n, 2]], Mod[n, 2]], "bunched" -> {n}|>;
bsNetwork[n_] := BlockRandom[SeedRandom[1107 + 1000 n]; QuantumInterferometer["Random"[2 n]]];
bsSeconds[q_, s_] := With[{t = RotateRight[s, Total[s]]}, Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[q["Amplitude", s -> t]], 5]];
bsTimes = AssociationMap[Function[n, With[{q = bsNetwork[n]}, bsSeconds[q, #] & /@ bsOccupations[n]]], {12, 14, 16, 18, 20}];
ListLogPlot[Transpose[bsTimes], Joined -> True, PlotMarkers -> Automatic,
  Frame -> True, FrameLabel -> {"photons n  (M = 2n modes)", "seconds per amplitude"}, ImageSize -> 450]
```

The collision-free amplitude grows exponentially, a straight line on the log scale. For pairs at these photon numbers the grouped sum is not cheap enough (it overtakes the permanent only near $n=44$), so the permanent is computed and the paired curve tracks the collision-free one within timing noise, while the fully bunched amplitude needs only $n+1$ terms and stays essentially free.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Cascaded beam splitters with symbolic photon numbers

Three modes are chained by beam splitters: the first mixes modes 1 and 2, the second modes 2 and 3, the third modes 1 and 2 again, splitter $i$ with mixing angle $\theta_i$ and phase $\phi_i$. With $n$ photons entering each of modes 1 and 2 and mode 3 empty, how likely is the pattern $|n,n,0\rangle$ to come back out, for every $n$ at once?

The network is

$$
\hat U=\hat B_{12}(\theta_3,\phi_3)\,\hat B_{23}(\theta_2,\phi_2)\,\hat B_{12}(\theta_1,\phi_1),\qquad \hat B_{jk}(\theta,\phi)=e^{\theta\left(e^{i\phi}\hat a_j\hat a_k^\dagger-e^{-i\phi}\hat a_j^\dagger \hat a_k\right)} .
$$

For this return the phase $\phi_2$ cancels, because its $D$-function has equal indices, and $\phi_1,\phi_3$ enter only through $\phi_1-\phi_3$. The return probability for general $n$, every angle and every phase comes out as a sum over one index; the panels evaluate it at $\theta_1=\pi/4$ and $\phi_1=\phi_3$:

```wl
cascade = QuantumInterferometer[{"BS"[θ1, ϕ1] -> {1, 2}, "BS"[θ2, ϕ2] -> {2, 3}, "BS"[θ3, ϕ3] -> {1, 2}}, 3];
cascadeProb = cascade["Probability", {n, n, 0} -> {n, n, 0}];
cascadeReturn = cascadeProb /. {θ1 -> Pi/4, ϕ1 -> 0, ϕ2 -> 0, ϕ3 -> 0};
cascadeAngles = {-Pi/4, Pi/8, Pi/3};
cascadePanel[a2_] := ListPlot[Table[Activate[N[cascadeReturn /. {θ2 -> a2, θ3 -> a3, n -> k}]], {a3, cascadeAngles}, {k, 12}], DataRange -> {1, 12},
    Joined -> True, PlotMarkers -> Automatic, PlotRange -> {-0.02, 1.02}, Frame -> True, FrameLabel -> {"n", "P(|n,n,0\[RightAngleBracket] \[Rule] |n,n,0\[RightAngleBracket])"},
    PlotLabel -> Row[{Subscript["\[Theta]", 2], " = ", a2}], PlotLegends -> (Row[{Subscript["\[Theta]", 3], " = ", #}] & /@ cascadeAngles), ImageSize -> 300];
cascadePanels = cascadePanel /@ {0, Pi/8, Pi/4};
Labeled[Legended[PlotGrid[{First /@ cascadePanels}, ImageSize -> 900], legendBelow[Last[First[cascadePanels]]]],
  Style[TraditionalForm[cascadeProb /. Thread[{θ1, θ2, θ3, ϕ1, ϕ2, ϕ3} -> {Subscript[θ, 1], Subscript[θ, 2], Subscript[θ, 3], Subscript[ϕ, 1], Subscript[ϕ, 2], Subscript[ϕ, 3]}]], 13, FontFamily -> "Helvetica"], Top]
```

The probability is one finite sum over $K$, the photon number in mode 1 between the first and the last splitter; no detector sees $K$, so its values interfere. One formula gives the return for every $n$: without a leak into mode 3, $\theta_3=-\pi/4$ undoes the first splitter and the pattern always returns, while any leak makes that return fall steadily with $n$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The phase of a light field

A field mode holds $\bar n$ photons on average, either in the number state $|\bar n\rangle$, in the coherent state $|\alpha\rangle$ with $\alpha=\sqrt{\bar n}\,e^{i\pi/3}$, or in a thermal state. How sharply does each of them define a phase?

Following Susskind and Glogower, the phase exponential $\hat E=(\hat a\hat a^\dagger)^{-1/2}\hat a=\sum_n|n\rangle\langle n+1|$ has the unnormalizable eigenstates $|\varphi\rangle$, which are not orthogonal but resolve the identity, so a state $\rho$ has the phase distribution $P(\varphi)$:

$$
\hat E|\varphi\rangle=e^{i\varphi}|\varphi\rangle,\qquad |\varphi\rangle=\sum_{n\ge0}e^{in\varphi}|n\rangle,\qquad \frac1{2\pi}\int_{-\pi}^{\pi}|\varphi\rangle\langle\varphi|\,d\varphi=1,\qquad P(\varphi)=\frac{\langle\varphi|\rho|\varphi\rangle}{2\pi}.
$$

With the number and coherent states on 60 Fock levels and the thermal state on 200, the figure plots $2\pi P(\varphi)$, so a uniform distribution sits at 1; the dotted curve is the large-$\bar n$ limit of the coherent state, $\sqrt{8\pi\bar n}\,e^{-2\bar n(\varphi-\pi/3)^2}$, a Gaussian of width $1/(2\sqrt{\bar n})$:

```wl
phaseKet[φ_, d_] := Exp[I φ Range[0, d - 1]];
phaseStates[nb_] := {FockState[nb, 60], CoherentState[60][N[Sqrt[nb] Exp[I Pi/3]]], ThermalState[N[nb], 200]};
phasePanel[nb_] := With[{ms = Normal[#["DensityMatrix"]] & /@ phaseStates[nb], φs = Subdivide[-N[Pi], N[Pi], 360]},
   ListLinePlot[Append[Table[With[{v = phaseKet[φ, Length[m]]}, Re[Conjugate[v] . m . v]], {m, ms}, {φ, φs}], Sqrt[8 Pi nb] Exp[-2 nb (φs - Pi/3)^2]], DataRange -> {-Pi, Pi}, PlotRange -> All,
    PlotStyle -> {Thick, Automatic, Dashed, Dotted}, PlotLegends -> {"number state", "coherent state", "thermal state", Row[{"large-", OverBar["n"], " Gaussian"}]},
    Frame -> True, FrameTicks -> {{Automatic, None}, {Range[-Pi, Pi, Pi/3], None}}, FrameLabel -> {"\[CurlyPhi]", "2\[Pi] P(\[CurlyPhi])"},
    PlotLabel -> Row[{OverBar["n"], " = ", nb}], ImageSize -> 300]];
phasePanels = phasePanel /@ {1, 4, 16};
Legended[Row[First /@ phasePanels, Spacer[10]], legendBelow[Last[First[phasePanels]]]]
```

The number and thermal states lie flat at 1 for every $\bar n$: their density matrices are diagonal in $n$, so $\langle\varphi|\rho|\varphi\rangle=\sum_n\rho_{nn}=1$ and no phase is preferred. The coherent state, a superposition of number states with locked relative phases, peaks at $\arg\alpha=\pi/3$ and narrows onto the Gaussian as $\bar n$ grows, so its phase is defined to within $1/(2\sqrt{\bar n})$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Balanced homodyne detection of squeezed light

A signal mode $\hat a$ in the displaced squeezed state $\hat D(\alpha)\hat S(r)|0\rangle$, with real $\alpha$ and $r$, meets a local oscillator, a coherent state $|\beta e^{i\varphi}\rangle$ in mode $\hat b$, on a balanced beam splitter, and two detectors count the photons $\hat N_c$ and $\hat N_d$ in its outputs. How strong must the local oscillator be for the difference count to show the signal's quadrature noise?

With $\hat S(r)=e^{r(\hat a^2-\hat a^{\dagger2})/2}$ and $\hat D(\alpha)=e^{\alpha(\hat a^\dagger-\hat a)}$, the splitter and the quadrature that the oscillator's phase $\varphi$ selects are

$$
\hat B=e^{\frac\pi4\left(\hat a\,\hat b^\dagger-\hat a^\dagger \hat b\right)},\qquad \hat X(\varphi)=\frac12\left(\hat a\,e^{-i\varphi}+\hat a^\dagger e^{i\varphi}\right),
$$

$\hat B$ turns the difference count, up to its sign, into $\hat a^\dagger \hat b+\hat b^\dagger \hat a$, and its square is normal-ordered; with $\hat b$ coherent this gives $\operatorname{Var}(\hat N_c-\hat N_d)=4|\beta|^2\operatorname{Var}\hat X(\varphi)+\langle \hat a^\dagger \hat a\rangle$, the second term coming from the signal's own photons beating with the oscillator's vacuum fluctuations.

With the two modes sent through $\hat B$ on 40 Fock levels each, the markers are $\operatorname{Var}(\hat N_c-\hat N_d)/4|\beta|^2$ from the joint photon-count distribution and the curves the closed form $\operatorname{Var}\hat X(\varphi)+\langle \hat a^\dagger \hat a\rangle/4|\beta|^2$ with $\langle \hat a^\dagger \hat a\rangle=\alpha^2+\sinh^2r$, with $\operatorname{Var}\hat X(\varphi)$ from the signal's covariance matrix dashed:

```wl
hdVars = FieldVariables[{\[FormalA], \[FormalB]}];
hdCount = hdVars[[1, 1]] ** hdVars[[2, 2]] + hdVars[[1, 2]] ** hdVars[[2, 1]];
hdLevels = 40; hdK = Range[0, hdLevels - 1]; hdDiff = Outer[Subtract, hdK, hdK];
hdSplitter = BeamSplitterOperator[{N[Pi/4], 0}, hdLevels];
hdNoise[sig_, β_][φ_] := With[{pr = ArrayReshape[hdSplitter[QuantumTensorProduct[sig, PhaseShiftOperator[φ, hdLevels] @ CoherentState[hdLevels][β]]]["ProbabilitiesList"], {hdLevels, hdLevels}]},
   (Total[hdDiff^2 pr, 2] - Total[hdDiff pr, 2]^2)/(4 β^2)];
hdPanel[α_, r_] := With[{sig = (DisplacementOperator[N[α], hdLevels] @ SqueezeOperator[N[r], hdLevels] @ FockState[0, hdLevels])["Normalize"], φs = Subdivide[0., N[Pi], 12]},
   With[{varX = With[{σ = CovarianceMatrix[sig]}, {Cos[#], Sin[#]} . σ . {Cos[#], Sin[#]}/2 &]}, Show[
     LogPlot[Evaluate[Append[Table[varX[φ] + (α^2 + Sinh[r]^2)/(4 β^2), {β, {0.5, 1, 3}}], varX[φ]]], {φ, 0, Pi}, PlotStyle -> {Automatic, Automatic, Automatic, Dashed},
      PlotLegends -> {"|\[Beta]| = 0.5", "|\[Beta]| = 1", "|\[Beta]| = 3", "Var X(\[CurlyPhi])"}],
     ListLogPlot[Table[Transpose[{φs, hdNoise[sig, β] /@ φs}], {β, {0.5, 1., 3.}}], PlotMarkers -> Automatic],
    PlotRange -> {{0, Pi}, Log[{0.04, 6}]}, GridLines -> {None, {Log[1/4]}}, Axes -> False,
    Frame -> True, FrameTicks -> {{{Log[#], #} & /@ {0.05, 0.1, 0.25, 0.5, 1, 2, 5}, None}, {Range[0, Pi, Pi/4], None}},
    FrameLabel -> {"\[CurlyPhi]", Row[{"Var(", Subscript["N", "c"], " - ", Subscript["N", "d"], ") / 4|\[Beta]|\.b2"}]},
    PlotLabel -> Row[{"\[Alpha] = ", α, ",   r = ", r}], ImageSize -> 300]]];
hdPanels = Outer[hdPanel, {0.5, 1}, {0, 0.4, 0.8}];
Labeled[Legended[Grid[Map[First, hdPanels, {2}]], legendBelow[Last[hdPanels[[1, 1]]]]],
  Style[Row[{"normal-ordered  ", Superscript[Row[{"(", Superscript["a", "\[Dagger]"], "b + ", Superscript["b", "\[Dagger]"], "a)"}], 2], "  =  ",
     TraditionalForm[BosonicNormalOrder[hdCount ** hdCount, hdVars] /. GeneralizedPower[NonCommutativeMultiply, o_, k_] :> Superscript[o, k] /. NonCommutativeMultiply -> (Row[{##}] &) /.
       {SuperDagger[\[FormalA]] -> Superscript["a", "\[Dagger]"], SuperDagger[\[FormalB]] -> Superscript["b", "\[Dagger]"], \[FormalA] -> "a", \[FormalB] -> "b"}]}], 13, FontFamily -> "Helvetica"], Top]
```

The markers lie on the closed form and above the dashed curve, so a weak oscillator buries the quadrature noise under the signal's own photons, the more so for the brighter, more displaced signal. The strongest oscillator dips below the coherent state's flat $1/4$ (grid line) near $\varphi=0$ and $\pi$ in every squeezed panel, and $|\beta|=1$ does so only for the dimmer, less squeezed signal. Even then the markers stay above $\operatorname{Var}\hat X(\varphi)$, because the signal's photons must be small next to $|\beta|^2$ times the squeezed variance, not merely next to $|\beta|^2$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Dressed states and atom-field entanglement

A two-level atom with transition frequency $\omega_a$ enters a cavity of frequency $\omega_c$ that holds a coherent field $|\alpha\rangle$ with real $\alpha=\sqrt{\bar n}$, and couples to it at strength $g$. Which initial atomic states stay nearly unentangled with the field?

With $\hbar=1$, $|e\rangle=|0\rangle$ and $\hat\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$, the interaction $g(\hat a\hat\sigma_++\hat a^\dagger\hat\sigma_-)$ couples only $|e,n\rangle$ and $|g,n+1\rangle$. In the frame rotating at $\omega_c$, where $\hat H=\frac\Delta2\hat\sigma_z+g(\hat a\hat\sigma_++\hat a^\dagger\hat\sigma_-)$ with $\Delta=\omega_a-\omega_c$, each such pair splits into the dressed states

$$
|n,+\rangle=\cos\frac{\Phi_n}2|e,n\rangle+\sin\frac{\Phi_n}2|g,n+1\rangle,\qquad |n,-\rangle=-\sin\frac{\Phi_n}2|e,n\rangle+\cos\frac{\Phi_n}2|g,n+1\rangle,\qquad \cos\Phi_n=\frac{\Delta}{\Omega_n},\quad \sin\Phi_n=\frac{2g\sqrt{n+1}}{\Omega_n},
$$

with $\Omega_n=\sqrt{\Delta^2+4g^2(n+1)}$ and energies $\pm\Omega_n/2$ (plus $\omega_c(n+\frac12)$ in the lab frame). Replacing $\sqrt{n+1}$ by $\alpha$ gives the atomic states $|\pm_\alpha\rangle$, the eigenstates of the atom in the classical field $\alpha$.

$|\psi_A\rangle|\alpha\rangle$ evolves for $|\psi_A\rangle=|e\rangle,|+_\alpha\rangle,|-_\alpha\rangle$ on 40 Fock levels, and the figure plots the atom's von Neumann entropy $S=-\mathrm{Tr}\,\rho_A\log_2\rho_A$ with $\rho_A=\mathrm{Tr}_\mathrm{field}\,|\psi(t)\rangle\langle\psi(t)|$; time is in units of $1/g$:

```wl
jcdA = AnnihilationOperator[40, {2}]; jcdLower = QuantumOperator["-"];
jcdAtoms[nb_, Δ_] := With[{Φ = ArcTan[Δ, 2 Sqrt[nb]]}, QuantumState /@ N[{{1, 0}, {Cos[Φ/2], Sin[Φ/2]}, {-Sin[Φ/2], Cos[Φ/2]}}]];
jcdEntropy[nb_, Δ_][atom_] := With[{ρA = Normal[QuantumPartialTrace[QuantumEvolve[Δ/2 QuantumOperator["Z"] + SuperDagger[jcdLower] @ jcdA + jcdLower @ SuperDagger[jcdA],
       QuantumTensorProduct[atom, CoherentState[40][N[Sqrt[nb]]]], {t, 0, 30}], {2}]["DensityMatrix"]]},
   Table[{s, QuantityMagnitude[QuantumState[ρA /. t -> s]["VonNeumannEntropy"]]}, {s, 0, 30, 0.1}]];
jcdPanel[nb_, Δ_] := ListLinePlot[jcdEntropy[nb, Δ] /@ jcdAtoms[nb, Δ], PlotRange -> {0, 1.02}, PlotStyle -> {Automatic, Thick, Dashed},
    PlotLegends -> {"|e\[RightAngleBracket]", Row[{"|", Subscript["+", "\[Alpha]"], "\[RightAngleBracket]"}], Row[{"|", Subscript["-", "\[Alpha]"], "\[RightAngleBracket]"}]},
    Frame -> True, FrameLabel -> {"g t", "S (bits)"}, PlotLabel -> Row[{OverBar["n"], " = ", nb, ",   \[CapitalDelta]/g = ", Δ}], ImageSize -> 300];
jcdPanels = Outer[jcdPanel, {4, 16}, {0, 3}];
Legended[Grid[Map[First, jcdPanels, {2}]], legendBelow[Last[jcdPanels[[1, 1]]]]]
```

An excited atom is strongly entangled within a few $1/g$; in the larger field its entropy dips near $gt=\pi\sqrt{\bar n}$, midway to the revival, almost to zero on resonance, before rising again. In the larger field, which acts more like the classical amplitude $\alpha$, an atom started in a dressed state $|\pm_\alpha\rangle$ stays far less entangled than the excited atom except near that dip; in the weaker field on resonance it does so only briefly. Detuning lowers the excited atom's peaks and raises its dip, and separates the two dressed starts, which coincide on resonance.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Where a two-mode squeezed vacuum is squeezed

Two field modes $\hat a$ and $\hat b$ start in the vacuum and are squeezed together, $|\psi\rangle=\hat S_2(r)|0,0\rangle$. Where in the four-dimensional phase space is the state squeezed below the vacuum?

The two-mode squeezer $\hat S_2(r)=\exp{}[r(\hat a\hat b-\hat a^\dagger \hat b^\dagger)]$ creates and destroys photons in pairs, one in each mode. With $\hat x_k=(\hat a_k+\hat a_k^\dagger)/\sqrt2$, $\hat p_k=(\hat a_k-\hat a_k^\dagger)/i\sqrt2$ and $\hat{\mathbf r}=(\hat x_1,\hat p_1,\hat x_2,\hat p_2)$, the covariance matrix is $\sigma_{kl}=\frac12\langle\{\Delta\hat r_k,\Delta\hat r_l\}\rangle$, with $\sigma=\frac12\mathbb 1$ for the vacuum; here
$$
\sigma=\frac12\begin{pmatrix}c&0&-s&0\\0&c&0&s\\-s&0&c&0\\0&s&0&c\end{pmatrix},\qquad c=\cosh2r,\quad s=\sinh2r,
$$
so $\hat x_1+\hat x_2$ and $\hat p_1-\hat p_2$ have variance $e^{-2r}$, against 1 for the vacuum. In each plane of two quadratures the Wigner marginal falls to $e^{-1/2}$ of its peak on the ellipse $\mathbf r^T\sigma^{-1}\mathbf r=1$ built from that plane's $2\times2$ block of $\sigma$.

$\hat S_2(r)$, a matrix exponential on 30 Fock levels per mode, acts on $|0,0\rangle$, and the covariance matrix $\sigma$ of the result gives the markers; each panel draws the closed-form ellipse in one plane (curves), with the vacuum's circle dashed:

```wl
tmsA = AnnihilationOperator[30, {1}]; tmsB = AnnihilationOperator[30, {2}];
tmsSigma[r_] := tmsSigma[r] = CovarianceMatrix[MatrixExp[r (tmsA @ tmsB - SuperDagger[tmsA] @ SuperDagger[tmsB]), FockState[{0, 0}, 30]]];
tmsClosed[r_] := {{Cosh[2 r], 0, -Sinh[2 r], 0}, {0, Cosh[2 r], 0, Sinh[2 r]}, {-Sinh[2 r], 0, Cosh[2 r], 0}, {0, Sinh[2 r], 0, Cosh[2 r]}}/2;
tmsEllipse[σ_] := Table[MatrixPower[σ, 1/2] . {Cos[u], Sin[u]}, {u, 0, 2 Pi, Pi/60}];
tmsPanel[{i_, j_}] := With[{labels = {Subscript["x", 1], Subscript["p", 1], Subscript["x", 2], Subscript["p", 2]}},
   Show[ListLinePlot[Append[tmsEllipse[tmsClosed[#][[{i, j}, {i, j}]]] & /@ {0.3, 0.6, 1.}, tmsEllipse[IdentityMatrix[2]/2]],
     PlotStyle -> {Automatic, Automatic, Automatic, Dashed}, PlotLegends -> {"r = 0.3", "r = 0.6", "r = 1", "vacuum"}],
    ListPlot[tmsEllipse[tmsSigma[#][[{i, j}, {i, j}]]][[;; ;; 10]] & /@ {0.3, 0.6, 1.}, PlotMarkers -> {Automatic, 7}],
    AspectRatio -> 1, PlotRange -> {{-2.5, 2.5}, {-2.5, 2.5}}, Frame -> True, FrameLabel -> labels[[{i, j}]],
    PlotLabel -> Row[{"(", labels[[i]], ", ", labels[[j]], ") plane"}], ImageSize -> 280]];
tmsPanels = tmsPanel /@ {{1, 2}, {1, 3}, {2, 4}};
Legended[Row[First /@ tmsPanels, Spacer[10]], legendBelow[Last[First[tmsPanels]]]]
```

On its own, mode 1 is a circle wider than the vacuum's, an isotropic Gaussian, so it is thermal light, noisier for larger $r$. The squeezing lives only in joint quadratures: $\hat x_1$ and $\hat x_2$ are anticorrelated and $\hat p_1$ and $\hat p_2$ correlated, so $\hat x_1+\hat x_2$ and $\hat p_1-\hat p_2$ fall inside the vacuum circle along the narrow axes of the tilted ellipses, further for larger $r$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Six photons that the suppression law does not darken

One photon enters each port of a six-mode lossless network whose transfer matrix is the discrete Fourier matrix. The suppression law of Tichy and coworkers says that an output pattern $\{m_1,\dots,m_6\}$ is dark whenever $\sum_j (j-1)\,m_j$ is not a multiple of 6. Is every pattern the law allows actually bright?

The network maps $\hat a_k^\dagger\to\sum_j W_{jk}\,\hat a_j^\dagger$ with $W_{jk}=\omega^{(j-1)(k-1)}/\sqrt6$ and $\omega=e^{2\pi i/6}$. With one photon per input port, a pattern $T$ has probability

$$
P(T)=\frac{\left|\operatorname{Per}W_{T}\right|^2}{\prod_j m_j!},
$$

where $W_T$ uses every column of $W$ once and repeats row $j$ $m_j$ times.

The probabilities of all $\binom{11}{6}$ output patterns from $|1,1,1,1,1,1\rangle$ are exact rational numbers, so a zero is exact; the patterns are sorted by $\sum_j (j-1)\,m_j \bmod 6$:

```wl
fourierProbs[m_] := KeyMap[#["Name"] &, QuantumInterferometer[FourierMatrix[m]]["Probabilities", ConstantArray[1, m]]];
sixPhotonProbs = fourierProbs[6];
sixPhotonResidue = Mod[Range[0, 5] . #, 6] &;
sixPhotonCounts = GroupBy[Keys[sixPhotonProbs], {sixPhotonResidue, sixPhotonProbs[#] === 0 &}, Length];
sixPhotonAllowedDark = Select[Keys[sixPhotonProbs], sixPhotonResidue[#] == 0 && sixPhotonProbs[#] === 0 &];
sixPhotonExtra[m_] := Count[Normal @ fourierProbs[m], (t_ -> p_) /; Divisible[Range[0, m - 1] . t, m] && Chop[N[p]] == 0];
Labeled[BarChart[Table[Lookup[sixPhotonCounts[r], {False, True}, 0], {r, 0, 5}], ChartLayout -> "Stacked",
    ChartLabels -> {Range[0, 5], None}, ChartLegends -> {"bright", "exactly dark"}, Frame -> True,
    FrameLabel -> {Row[{"\[Sum] (j \[Minus] 1) ", Subscript["m", "j"], "  mod 6"}], "output patterns"}, ImageSize -> 480],
  Style[Column[{Row[{"allowed by the law, yet exactly dark (", Subscript["m", "1"], "\[Ellipsis]", Subscript["m", "6"], "):"}], Grid[Partition[Row /@ sixPhotonAllowedDark, 6], Spacings -> {2, 0.5}],
      Row[{"allowed yet dark, N = 2, 3, 4, 5, 6 modes:  ", Row[Append[sixPhotonExtra /@ Range[2, 5], Length[sixPhotonAllowedDark]], ", "]}]}, Alignment -> Center], 13, FontFamily -> "Helvetica"], Top]
```

Every pattern whose sum is not a multiple of 6 is exactly dark, as the law requires. Most patterns with sum 0 are bright, but some are exactly dark as well, each with one or two ports holding two photons. The law is sufficient for darkness but not necessary, and six ports is the smallest Fourier network where it fails to be necessary.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Fully bunched photons are n! times likelier

$n$ photons enter the first $n$ ports of a six-mode lossless network with transfer matrix $W$, one per port, and all of them leave through the same port $j$. How much likelier is this for identical photons than for distinguishable ones, whatever $W$ is?

With $W_T$ the $n\times n$ matrix that takes columns $1,\dots,n$ of $W$ and repeats row $j$ of $W$ $t_j$ times for an output pattern $T$, identical (B) and distinguishable (D) photons give

$$
P_\mathrm{B}(T)=\frac{\left|\operatorname{Per}W_T\right|^2}{\prod_j t_j!},\qquad P_\mathrm{D}(T)=\frac{\operatorname{Per}\left(|(W_T)_{ab}|^2\right)}{\prod_j t_j!},
$$

and for the fully bunched pattern $W_T$ is $n$ copies of one row, so $\operatorname{Per}W_T=n!\prod_{k\le n}W_{jk}$ and $\operatorname{Per}|W_T|^2=n!\prod_{k\le n}|W_{jk}|^2$. Then $P_\mathrm{B}=n!\prod_k|W_{jk}|^2$ and $P_\mathrm{D}=\prod_k|W_{jk}|^2$, so $P_\mathrm{B}=n!\,P_\mathrm{D}$ for every $W$.

The figure plots $P_\mathrm{B}/P_\mathrm{D}$ for every output pattern of one Haar-random network, each strip sorted by the ratio:

```wl
nfactRows[t_] := Catenate @ MapIndexed[ConstantArray[First[#2], #1] &, t];
nfactInput[n_] := PadRight[ConstantArray[1, n], 6];
nfactDist[w_, n_, t_] := Permanent[Abs[w[[nfactRows[t], Range[n]]]]^2]/Times @@ (t!);
nfactNetwork = BlockRandom[SeedRandom[61]; QuantumInterferometer["Random"[6]]];
nfactW = nfactNetwork["Unitary"];
nfactStrip[n_] := With[{r = SortBy[KeyValueMap[{Max[#1["Name"]] == n, #2/nfactDist[nfactW, n, #1["Name"]]} &, nfactNetwork["Probabilities", nfactInput[n]]], Last]},
   GroupBy[MapThread[{First[#1], {#2, Last[#1]}} &, {r, Subdivide[n - 0.3, n + 0.3, Length[r] - 1]}], First -> Last]];
nfactStrips = nfactStrip /@ Range[2, 6];
ListLogPlot[{Catenate[Lookup[nfactStrips, False]], Catenate[Lookup[nfactStrips, True]],
    Catenate[Table[{{n - 0.4, n!}, {n + 0.4, n!}, {n + 0.5, None}}, {n, 2, 6}]]},
  Joined -> {False, False, True}, PlotStyle -> {Automatic, Automatic, Dashed}, PlotMarkers -> {{Automatic, 5}, {Automatic, 11}, None},
  PlotLegends -> {"other patterns", "fully bunched patterns", "n!"}, PlotRange -> All, Frame -> True,
  FrameTicks -> {{Automatic, None}, {Range[2, 6], None}}, FrameLabel -> {"photons n", Row[{Subscript["P", "B"], " / ", Subscript["P", "D"]}]}, ImageSize -> 480]
```

In the sampled network every fully bunched pattern sits on $n!$, and every other pattern lies below it, spread over orders of magnitude. Since every row of $W_T$ is the same, the factor $n!$ holds for every $W$, not only the sampled one.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### How often identical photons share an output port

$n$ identical photons enter $n$ of the $m$ ports of a lossless network drawn from the Haar measure on $U(m)$, one per port. Averaged over networks, how likely is it that some port receives two or more photons, as $m$ grows with $n$?

The Haar average of $U|S\rangle\langle S|U^\dagger$ commutes with every network, and the $n$-photon states, $\binom{n+m-1}{n}$ of them, carry an irreducible representation of $U(m)$, so by Schur's lemma the average is the identity over that dimension: every output pattern is equally likely. Only $\binom mn$ patterns have at most one photon per port, so

$$
\overline{P}_\mathrm{bunch}(n,m)=1-\binom mn\Big/\binom{n+m-1}{n}.
$$

The law is drawn for $m=n$, $m=n^2$ and $m=4n^2$ (lines), with its limit $n\to\infty$ in closed form for $m=n$ and for $m=c\,n^2$ (dashed), against the average of the exact output probabilities over 400 Haar-random networks (markers):

```wl
haarBunchLaw[n_, m_] := 1 - Binomial[m, n]/Binomial[n + m - 1, n];
haarBunchLimits = {Limit[haarBunchLaw[n, n], n -> Infinity], Limit[haarBunchLaw[n, c n^2], n -> Infinity, Assumptions -> c > 0]};
haarBunchModes = {# &, #^2 &, 4 #^2 &};
haarBunchSample[n_, m_] := BlockRandom[SeedRandom[100 n + m];
   Mean @ Table[Total @ KeySelect[QuantumInterferometer["Random"[m]]["Probabilities", PadRight[ConstantArray[1, n], m]], Max[#["Name"]] >= 2 &], 400]];
Labeled[Show[
   ListLinePlot[Table[{n, haarBunchLaw[n, f[n]]}, {f, haarBunchModes}, {n, 2, 12}], PlotRange -> All,
    PlotLegends -> {"m = n", Row[{"m = ", Superscript["n", 2]}], Row[{"m = 4", Superscript["n", 2]}]}],
   ListLinePlot[Table[{{2, l}, {12, l}}, {l, {First[haarBunchLimits], Last[haarBunchLimits] /. c -> 1, Last[haarBunchLimits] /. c -> 4}}], PlotStyle -> Dashed, PlotRange -> All],
   ListPlot[MapThread[Table[{n, haarBunchSample[n, #1[n]]}, {n, 2, #2}] &, {haarBunchModes, {4, 3, 2}}], PlotMarkers -> {Automatic, 11}, PlotRange -> All],
   PlotRange -> {{1.6, 12.4}, {0, 1.02}}, Frame -> True, FrameLabel -> {"photons n", "Haar-averaged probability of a shared port"}, ImageSize -> 480],
  Style[Row[{"n \[Rule] \[Infinity]:   m = n gives ", First[haarBunchLimits], ",   m = c ", Superscript["n", 2], " gives ", TraditionalForm[Last[haarBunchLimits]]}], 13, FontFamily -> "Helvetica"], Top]
```

A shared port becomes certain when the ports grow only as fast as the photons, while with $m=c\,n^2$ the probability stays below 1 and falls as $c$ grows, so a large multiple of $n^2$ ports keeps most detection events free of collisions at every $n$. The Haar averages of the exact probabilities fall on the law.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Twin Fock states on a balanced beam splitter

$n$ photons enter each port of a balanced beam splitter. What is the probability of finding $t_1$ photons in the first output, for every $n$?

The splitter maps $\hat a_1^\dagger\to(\hat a_1^\dagger+\hat a_2^\dagger)/\sqrt2$ and $\hat a_2^\dagger\to(\hat a_2^\dagger-\hat a_1^\dagger)/\sqrt2$, so each input pair becomes $\hat a_1^\dagger \hat a_2^\dagger\to(\hat a_2^{\dagger2}-\hat a_1^{\dagger2})/2$ and

$$
|n,n\rangle=\frac{(\hat a_1^\dagger \hat a_2^\dagger)^n}{n!}|0,0\rangle\;\to\;\frac{(\hat a_2^{\dagger2}-\hat a_1^{\dagger2})^n}{2^n\,n!}|0,0\rangle .
$$

Only even $t_1=2k$ occur, and the binomial expansion gives

$$
P(2k)=\binom{2k}{k}\binom{2n-2k}{n-k}\Big/4^n,\qquad P(2k+1)=0 .
$$

$P(2k)$ for general $n$ and $k$ comes out in closed form (solid line), against the law (dashed), the exact probabilities of every output $t_1=0,\dots,2n$ (markers), and the large-$n$ limit $1/\left(\pi\sqrt{k(n-k)}\right)$ (dotted):

```wl
twinFockLaw[n_, k_] := Binomial[2 k, k] Binomial[2 (n - k), n - k]/4^n;
twinFockSplitter = QuantumInterferometer[{"BS"[\[Pi]/4]}];
twinFockQF = twinFockSplitter["Probability", {n, n} -> {2 k, 2 n - 2 k}];
twinFockPanel[m_] := ListPlot[{KeyValueMap[{First[#1["Name"]], #2} &, twinFockSplitter["Probabilities", {m, m}]],
    Table[{2 j, twinFockQF /. {n -> m, k -> j}}, {j, 0, m}], Table[{2 j, twinFockLaw[m, j]}, {j, 0, m}],
    Table[{u, 1/(π Sqrt[u/2 (m - u/2)])}, {u, Subdivide[0., 2 m, 200][[2 ;; -2]]}]},
   Joined -> {False, True, True, True}, Filling -> {1 -> Axis}, PlotStyle -> {Automatic, Automatic, Dashed, Dotted}, PlotMarkers -> {{Automatic, 9}, None, None, None}, Axes -> False,
   PlotLegends -> {"QF, every output", Row[{"QF, symbolic n, at ", Subscript["t", "1"], " = 2k"}], Row[{"law at ", Subscript["t", "1"], " = 2k"}], "large-n limit"},
   PlotRange -> {{-0.5, 2 m + 0.5}, {-0.012, 1.15 twinFockLaw[m, 0]}}, Frame -> True,
   FrameLabel -> {Subscript["t", "1"], Row[{"P(", Subscript["t", "1"], ")"}]}, PlotLabel -> Row[{"n = ", m}], ImageSize -> 300];
twinFockPanels = twinFockPanel /@ {2, 5, 10};
Labeled[Legended[Row[First /@ twinFockPanels], legendBelow[Last[First[twinFockPanels]]]],
  Style[Row[{"QF for symbolic n and k:   P(2k) = ", TraditionalForm[twinFockQF]}], 13, FontFamily -> "Helvetica"], Top]
```

Every odd output is exactly zero, and the even outputs, for general $n$ and numeric, lie on the law for each $n$. The distribution is largest at the edges and smallest near the middle, the shape of the limit it approaches as $n$ grows, so the likeliest outcome sends all $2n$ photons out of one port.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Exact beam-splitter settings for an exact interferometer

A lossless interferometer on $m$ modes is fixed by its unitary transfer matrix $W$, here the discrete Fourier matrices $F_3$ and $F_4$, with $(F_m)_{jk}=e^{2\pi i(j-1)(k-1)/m}/\sqrt m$. Any such $W$ can be built from $m(m-1)/2$ beam splitters and $m$ phase shifters. When $W$ is known exactly, are the splitter settings exact numbers too?

The network maps $\hat a_k^\dagger\to\sum_j W_{jk}\,\hat a_j^\dagger$. A splitter on modes $p,q$ acts there by the block

$$
B(\theta,\varphi)=\begin{pmatrix}\cos\theta & -e^{-i\varphi}\sin\theta\\ e^{i\varphi}\sin\theta & \cos\theta\end{pmatrix},
$$

and a phase shifter multiplies one mode by $e^{i\alpha}$. Each splitter of the mesh is chosen to null one entry of $W$, so its $\theta$ is an arctangent of a ratio of moduli of entries and its $\varphi$ a difference of their arguments.

$F_3$ and $F_4$ are decomposed into a Clements mesh, the settings reduced, and the rebuilt mesh compared with $F_m$:

```wl
meshSettings[m_] := FullSimplify[FullSimplify[QuantumInterferometer[FourierMatrix[m]]["Elements"]] /. Arg[r_Root] :> Arg[ToRadicals[RootReduce[r/Abs[r]]]]] /.
   {"BS"[t_, f_] :> "BS"[t, Mod[f, 2 π]], "PS"[f_] :> "PS"[Mod[f, 2 π]]};
meshRow["BS"[t_, f_] -> q_] := {"splitter", Row[q, ", "], TraditionalForm[t], TraditionalForm[f]};
meshRow["PS"[f_] -> q_] := {"phase", Row[q, ", "], "", TraditionalForm[f]};
meshPanel[m_] := With[{el = meshSettings[m]}, With[{mesh = QuantumInterferometer[el, m]}, Labeled[
    Column[{mesh["Diagram", ImageSize -> 320],
      Style[Grid[Prepend[meshRow /@ el, {"element", "modes", "θ", "φ or α"}], Frame -> All, Spacings -> {1.5, 0.6}], 13, FontFamily -> "Helvetica"]}, Center, Spacer[10]],
    Style[Row[{"m = ", m, ":   rebuilt mesh equals ", Subscript["F", m], ":  ", AllTrue[Flatten @ FullSimplify[mesh["Unitary"] - FourierMatrix[m]], # === 0 &]}], 13, FontFamily -> "Helvetica"], Top]]];
Grid[{{meshPanel[3], meshPanel[4]}}, Alignment -> {Center, Top}, Spacings -> 4]
```

Every setting of both meshes comes out in closed form, the phases as rational multiples of $\pi$, and the mesh rebuilt from them equals $F_m$ exactly, so the decomposition is exact algebra, not a numerical fit.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A beam splitter in the ladder-operator algebra, with no photon cutoff

Two modes with annihilation operators $\hat a_1,\hat a_2$ meet on a beam splitter with mixing angle $\theta$ and phase $\varphi$, and $n_1$, $n_2$ photons enter. Without truncating the Fock space, what does the splitter do to the creation operators?

The splitter is $\hat B=e^{\hat G}$ with $\hat G=\theta\left(e^{i\varphi}\hat a_1\hat a_2^\dagger-e^{-i\varphi}\hat a_1^\dagger \hat a_2\right)$ and $[\hat a_j,\hat a_k^\dagger]=\delta_{jk}$. By $e^{\hat G}\hat a_k^\dagger e^{-\hat G}=\hat a_k^\dagger+[\hat G,\hat a_k^\dagger]+\frac1{2!}[\hat G,[\hat G,\hat a_k^\dagger]]+\dots$, if $[\hat G,\cdot\,]$ maps $(\hat a_1^\dagger,\hat a_2^\dagger)$ linearly by a matrix $M$, then $\hat a_k^\dagger\to\sum_j W_{jk}\hat a_j^\dagger$ with $W=e^{M}$. The vacuum stays put, so $|n_1,n_2\rangle$ leaves as $(\sum_j W_{j1}x_j)^{n_1}(\sum_j W_{j2}x_j)^{n_2}/\sqrt{n_1!\,n_2!}$ with $x_j$ standing for $\hat a_j^\dagger$, and $x_1^{m_1}x_2^{m_2}$ is $\sqrt{m_1!\,m_2!}\,|m_1,m_2\rangle$.

The commutators for general $\theta,\varphi$ give $e^{M}$, compared with the network's transfer matrix; the curves are the probabilities of $m_1$ photons in output 1 read off the polynomial, and the markers the Fock-space beam-splitter operator at $\varphi=\pi/3$:

```wl
algBSVars = FieldVariables[{\[FormalA], \[FormalB]}];
algBSGen = θ (Exp[I φ] algBSVars[[2, 1]] ** algBSVars[[1, 2]] - Exp[-I φ] algBSVars[[1, 1]] ** algBSVars[[2, 2]]);
algBSComm = BosonicNormalOrder[Commutator[algBSGen, #], algBSVars] & /@ algBSVars[[1]];
algBSW = FullSimplify[MatrixExp[Transpose[Coefficient[#, algBSVars[[1]]] & /@ algBSComm]]];
algBSProb[{n1_, n2_}] := With[{x = Array[\[FormalX], 2]}, KeySort @ Association[(First[#1] -> FullSimplify[Abs[#2]^2 Times @@ (#1!)/(n1! n2!), Element[{θ, φ}, Reals]]) & @@@
     CoefficientRules[Expand[(x . algBSW[[All, 1]])^n1 (x . algBSW[[All, 2]])^n2], x]]];
algBSFock[{n1_, n2_}] := With[{d = n1 + n2 + 1}, Transpose @ Table[With[{pr = ArrayReshape[BeamSplitterOperator[{t, π/3}, d][FockState[{n1, n2}, d]]["ProbabilitiesList"], {d, d}]},
      Table[{t, pr[[j + 1, n1 + n2 - j + 1]]}, {j, 0, n1 + n2}]], {t, 0., N[π/2], N[π/16]}]];
algBSPanel[in_] := Show[Plot[Evaluate[Values[algBSProb[in]]], {θ, 0, π/2}, PlotRange -> All, PlotLegends -> Table[Row[{Subscript["m", 1], " = ", j}], {j, 0, Total[in]}]],
    ListPlot[algBSFock[in], PlotMarkers -> Automatic], PlotRange -> {-0.02, 1.02}, Frame -> True, FrameTicks -> {{Automatic, None}, {{#, Style[TraditionalForm[#], FractionBoxOptions -> {Beveled -> True}]} & /@ Range[0, π/2, π/8], None}},
    FrameLabel -> {"θ", Row[{"P(", Subscript["m", 1], ")"}]}, PlotLabel -> Row[{"input  |", Subscript["n", 1], ", ", Subscript["n", 2], "⟩ = |", in[[1]], ", ", in[[2]], "⟩"}], ImageSize -> 300];
algBSPanels = algBSPanel /@ {{2, 1}, {3, 1}, {3, 2}};
algBSCoef[c_] := If[MatchQ[c, Times[-1, __]], Row[{"\[Minus]", TraditionalForm[-c]}], TraditionalForm[c]];
Labeled[Legended[PlotGrid[{First /@ algBSPanels}, ImageSize -> 900], legendBelow[Last[Last[algBSPanels]]]],
  Style[Row[{"[G, ", Superscript[Subscript["a", 1], "\[Dagger]"], "] = ", algBSCoef[Coefficient[algBSComm[[1]], algBSVars[[1, 2]]]], " ", Superscript[Subscript["a", 2], "\[Dagger]"],
     ",   [G, ", Superscript[Subscript["a", 2], "\[Dagger]"], "] = ", algBSCoef[Coefficient[algBSComm[[2]], algBSVars[[1, 1]]]], " ", Superscript[Subscript["a", 1], "\[Dagger]"],
     ",     ", Superscript["e", "M"], " = W of QuantumInterferometer:  ", algBSW === QuantumInterferometer[{"BS"[θ, φ]}]["Unitary"]}], 13, FontFamily -> "Helvetica"], Top]
```

The commutator turns each creation operator into a multiple of the other, so the whole series sums to the $2\times2$ transfer matrix and the splitter simply rotates $\hat a_1^\dagger,\hat a_2^\dagger$. The output amplitudes are then coefficients of a polynomial of degree $n_1+n_2$, and their squares need no value of $\varphi$ and sit on the Fock-space markers for each input shown, although no photon-number cutoff entered the algebra.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A parametric amplifier across threshold, with no photon cutoff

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
(* the coefficient of op^2 in the exponent that holds it, and the base of the number-operator power *)
paSquare[op_] := With[{sq = GeneralizedPower[NonCommutativeMultiply, op, 2]}, First @ Cases[paOrdered, Power[E, x_] /; ! FreeQ[x, sq] :> Coefficient[x, sq], Infinity]];
(* its three factors *)
paFactors = {paSquare[paAd], First @ Cases[paOrdered, Power[b_, paAd ** paA] :> b, Infinity], paSquare[paA]};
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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Heralding a state from one photon and coherent light

One photon enters port 1 of a beam splitter with mixing angle $\theta$ and phase $\varphi$, and a coherent state $|\beta\rangle$ with complex $\beta$ enters port 2. A photon counter on output 1 registers exactly one photon. What state does that leave in output 2?

The splitter maps $\hat a_1^\dagger\to\cos\theta\,\hat a_1^\dagger+e^{i\varphi}\sin\theta\,\hat a_2^\dagger$ and splits the coherent amplitude into $-e^{-i\varphi}\beta\sin\theta$ in output 1 and $\beta\cos\theta$ in output 2. Projecting output 1 onto $|1\rangle$ keeps two terms, the photon transmitted with the coherent part giving no photon, or the photon reflected with the coherent part giving one, so the unnormalized state of output 2 is

$$
|\psi\rangle=e^{-|\beta|^2\sin^2\theta/2}\left(\cos\theta-\beta\sin^2\theta\,\hat a^\dagger\right)|\beta\cos\theta\rangle ,
$$

with the phase $\varphi$ cancelling between the two terms. Since $\hat a^\dagger|\gamma\rangle=\hat D(\gamma)(\hat a^\dagger+\gamma^*)|0\rangle$, this is a displaced superposition of $|0\rangle$ and $|1\rangle$,

$$
|\psi\rangle\propto \hat D(\beta\cos\theta)\left[\cos\theta\,(1-|\beta|^2\sin^2\theta)\,|0\rangle-\beta\sin^2\theta\,|1\rangle\right].
$$

The amplitudes $\langle 1,k|\hat U|1,\beta\rangle$ for $k\le14$ and general $\theta,\varphi,\beta$ are compared with $\langle k|\psi\rangle$; the panels show $\pi W$ of the normalized state built from them, at $\arg\beta=\pi/4$, with quadratures $\hat x,\hat p$ defined by $\hat a=(\hat x+i\hat p)/\sqrt2$, every panel on one color scale from $-1$ to $1$, the bounds of $\pi W$; the white line encloses $\pi W<-0.01$:

```wl
heraldAmps = Table[QuantumInterferometer[{"BS"[θ, φ]}]["Amplitude", {1, "Coherent"[β]} -> {1, k}], {k, 0, 14}];
heraldModel = Table[Exp[-Abs[β]^2/2] (Cos[θ] (β Cos[θ])^k - k β Sin[θ]^2 (β Cos[θ])^(k - 1))/Sqrt[k!], {k, 0, 14}];
heraldWigner[t_, b_] := WignerRepresentation[QuantumState[N[heraldAmps /. {θ -> t, β -> b Exp[I π/4]}], 15]["Normalized"], {-4.5, 4.5}, {-4.5, 4.5}, "GridSize" -> 121];
heraldColors = ColorData["Rainbow"][(1 + #)/2] &;
heraldPanel[t_, b_] := With[{w = heraldWigner[t, b]},
   Plot3D[π w[x, p], {x, -4.5, 4.5}, {p, -4.5, 4.5}, PlotRange -> {-1, 1}, ColorFunction -> (heraldColors[#3] &), ColorFunctionScaling -> False, PlotPoints -> 40, MaxRecursion -> 0,
    MeshFunctions -> {#3 &}, Mesh -> {{-0.01}}, MeshStyle -> Directive[White, Thick], BoxRatios -> {1, 1, 0.5}, AxesLabel -> {"x", "p", "πW"},
    PlotLabel -> Row[{"θ = ", t, ",   |β| = ", b}], ImageSize -> 280]];
heraldPanels = AssociationThread[{π/8, π/4, 3 π/8}, Outer[heraldPanel, {π/8, π/4, 3 π/8}, {0.5, 1, 2}]];
heraldLabel = Style[Row[{"QF:  ", TraditionalForm[FullSimplify[heraldAmps[[;; 2]], Element[θ, Reals]]], " for k = 0, 1;    all k ≤ 14 equal ⟨k|ψ⟩:  ",
     FullSimplify[heraldAmps - heraldModel, Element[θ, Reals]] === ConstantArray[0, 15]}], 13, FontFamily -> "Helvetica"];
With[{controlNotes = controlNotes, heraldPanels = heraldPanels, heraldColors = heraldColors, heraldLabel = heraldLabel},
 Manipulate[Labeled[Legended[Grid[{heraldPanels[θv]}], BarLegend[{heraldColors, {-1, 1}}, LegendLabel -> "πW"]], heraldLabel, Top],
  Row[{Control[{{θv, π/4, "θ"}, Keys[heraldPanels], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"θ = ", θv}], <|π/8 -> "Weak light looks like the coherent bump |β cos θ⟩.",
        π/4 -> "The negative dip deepens as |β| grows.",
        3 π/8 -> "|β| = 1 heralds nearly a single photon; at |β| = 2 the dip is shallower again."|>[θv]}}]]}]]]
```

Output 2 is a displaced superposition of $|0\rangle$ and $|1\rangle$, so its Wigner function is negative somewhere whenever the reflected photon contributes; with weak light and a small $\theta$ that negative region is too shallow to reach the white contour at $\pi W=-0.01$, and output 2 looks like the coherent bump $|\beta\cos\theta\rangle$. A larger $\theta$ or a brighter $\beta$ deepens it, beside a crescent of positive $W$, until $|\beta|\sin\theta$ reaches about 1, where the click heralds a displaced single photon; past that the vacuum part returns and the dip grows shallower again, as at $\theta=3\pi/8$, $|\beta|=2$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A Kerr medium in a Mach-Zehnder interferometer

A beam splitter $\hat B(\theta,\varphi)$ opens a Mach-Zehnder interferometer, arm 1 carries a linear phase $\alpha$ and a Kerr medium with nonlinear phase $\chi$, and the inverse splitter $\hat B^\dagger$ closes it. Either one photon enters port 1, or one photon enters each port. What does the Kerr phase change that the linear phase cannot?

The network is

$$
\hat U=\hat B(\theta,\varphi)^\dagger\,e^{i\chi\,\hat n_1(\hat n_1-1)/2}\,e^{i\alpha\,\hat n_1}\,\hat B(\theta,\varphi),\qquad \hat B(\theta,\varphi)=e^{\theta\left(e^{i\varphi}\hat a_1\hat a_2^\dagger-e^{-i\varphi}\hat a_1^\dagger \hat a_2\right)},
$$

with $\hat n_1=\hat a_1^\dagger \hat a_1$; the Kerr factor is 1 on zero or one photon in the arm. The two linear pieces become Fock-space circuits on three levels per mode, enough for two photons, with $\theta,\varphi,\alpha$ still general; the Kerr medium is a diagonal operator between them.

The figure plots, for general $\theta,\varphi,\alpha,\chi$, the probability that the input pattern comes back; the markers are the permanent formula for the linear network ($\chi=0$) at $\varphi=\pi/3$:

```wl
kerrMZIn = QuantumInterferometer[{"BS"[θ, φ], "PS"[α] -> 1}];
kerrMZOut = QuantumInterferometer[{"BS"[θ, φ]}]["Dagger"];
kerrMZKerr = QuantumOperator[DiagonalMatrix[SparseArray[Exp[I χ Range[0, 2] (Range[0, 2] - 1)/2]]], {1}, 3];
kerrMZCircuit = QuantumCircuitOperator[{kerrMZIn["CircuitOperator", 3], kerrMZKerr, kerrMZOut["CircuitOperator", 3]}];
kerrMZReturn[in_] := FullSimplify[Abs[(SuperDagger[FockState[in, 3]] @ kerrMZCircuit[FockState[in, 3]])["Scalar"]]^2, Element[{θ, φ, α, χ}, Reals]];
{kerrMZ1, kerrMZ2} = kerrMZReturn /@ {{1, 0}, {1, 1}};
kerrMZLinear = kerrMZOut[kerrMZIn]["Probability", # -> #] & /@ {{1, 0}, {1, 1}};
kerrMZPanel[t_] := Show[
    Plot[Evaluate[Prepend[Table[kerrMZ2 /. {θ -> t, χ -> c}, {c, {0, π/2, π}}], kerrMZ1 /. θ -> t]], {α, 0, 2 π}, PlotRange -> All, PlotStyle -> {Dashed, Automatic, Automatic, Automatic},
     PlotLegends -> {"one photon |1, 0⟩", "pair |1, 1⟩,  χ = 0", "pair |1, 1⟩,  χ = π/2", "pair |1, 1⟩,  χ = π"}],
    ListPlot[Table[{a, # /. {θ -> t, φ -> π/3, α -> a}}, {a, 0, 2 π, π/8}] & /@ kerrMZLinear, PlotMarkers -> Automatic],
    PlotRange -> {-0.02, 1.02}, Frame -> True, FrameTicks -> {{Automatic, None}, {{#, Style[TraditionalForm[#], FractionBoxOptions -> {Beveled -> True}]} & /@ Range[0, 2 π, π/2], None}},
    FrameLabel -> {"α", "return probability"}, PlotLabel -> Row[{"θ = ", t}], ImageSize -> 320];
kerrMZPanels = kerrMZPanel /@ {π/4, π/8};
Labeled[Legended[PlotGrid[{First /@ kerrMZPanels}, ImageSize -> 640], legendBelow[Last[First[kerrMZPanels]]]],
  Style[Column[{Row[{"P(|1, 0⟩ → |1, 0⟩) = ", TraditionalForm[kerrMZ1]}], Row[{"P(|1, 1⟩ → |1, 1⟩) = ", TraditionalForm[kerrMZ2]}]}], 13, FontFamily -> "Helvetica"], Top]
```

Neither return probability contains $\varphi$, and the one-photon fringe contains no $\chi$ either: a single photon in the arm picks up no Kerr phase, so the Kerr medium acts on photon pairs alone. On the balanced splitter the pair swings fully between returning and never returning, and $\chi$ only shifts that swing in $\alpha$. At $\theta=\pi/8$ the one-photon fringe no longer empties, and $\chi$ changes the shape of the pair fringe as well as its position.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

## Entanglement, information and contextuality

The examples in this section ask what quantum states can do as a resource. GHZ and W states are two inequivalent kinds of three-qubit entanglement, entanglement is monogamous, and Nielsen's majorization decides which pure states local operations can convert. Information comes next: the Holevo bound, the capacity of a noisy qubit channel, and the secret key that BB84 and the six-state protocol distill from a noisy line. Then nonclassical correlations: Bell violations up to the Tsirelson bound, a qutrit that beats every noncontextual model, magic counted by negative discrete Wigner values, and Gleason's theorem. QF builds the states, channels and measurements, computes entropies, fidelities and partial transposes, and WL optimizes over the free parameters to find the bounds exactly.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### GHZ and W: arbitrarily close, never connected

Three qubits share $|\mathrm{GHZ}\rangle=(|000\rangle+|111\rangle)/\sqrt2$ or $|W\rangle=(|001\rangle+|010\rangle+|100\rangle)/\sqrt3$. Each party may apply any invertible local map $A$, $B$, $C$, even one that succeeds only with some probability. Can such maps turn GHZ into W?

The maps act as $|\psi\rangle\mapsto(A\otimes B\otimes C)|\psi\rangle$, followed by normalization. Cut the amplitudes $\psi_{ijk}$ into the two $2\times2$ slices $M_i=(\psi_{ijk})_{jk}$; the Cayley hyperdeterminant $\operatorname{Det}\psi$ is the discriminant of the quadratic $\det(M_0+xM_1)$, and the three-tangle of a normalized state is $\tau_3=4|\operatorname{Det}\psi|$. It is the part of qubit 1's entanglement that no single pair carries, $\tau_3=\mathcal C_{1|23}^2-\mathcal C_{12}^2-\mathcal C_{13}^2$ (Coffman, Kundu and Wootters), with $\mathcal C$ the concurrence: $1$ for GHZ and $\frac89-\frac49-\frac49=0$ for W. The family

$$
|\psi_\varepsilon\rangle\propto A_\varepsilon^{\otimes3}|\mathrm{GHZ}\rangle\propto(|0\rangle+\varepsilon|1\rangle)^{\otimes3}-|000\rangle,\qquad A_\varepsilon=\begin{pmatrix}1&-1\\ \varepsilon&0\end{pmatrix},\quad\det A_\varepsilon=\varepsilon,
$$

is GHZ moved by an invertible map for every $\varepsilon>0$.

With all twelve entries of $A$, $B$, $C$ left as symbols, both states are transformed and their hyperdeterminants compared with $(\det A\det B\det C)^2$; the family $\psi_\varepsilon$ gives $\tau_3$ and the infidelity with W in closed form:

```wl
hyperdetSLOCC[v_] := With[{m = ArrayReshape[Normal[v], {2, 2, 2}]}, With[{c = CoefficientList[Det[m[[1]] + \[FormalX] m[[2]]], \[FormalX], 3]}, c[[2]]^2 - 4 c[[1]] c[[3]]]];
{ghzSLOCC, wSLOCC} = QuantumState[#[3]] & /@ {"GHZ", "W"};
mapSLOCC = QuantumTensorProduct @@ (QuantumOperator[Array[#, {2, 2}]] & /@ {slA, slB, slC});
detsSLOCC = Times @@ (Det[Array[#, {2, 2}]] & /@ {slA, slB, slC});
{ghzMapSLOCC, wMapSLOCC} = Normal[mapSLOCC[#]["StateVector"]] & /@ {ghzSLOCC, wSLOCC};
{ghzRuleQ, wRuleQ} = {Expand[hyperdetSLOCC[ghzMapSLOCC] - detsSLOCC^2/4] === 0, Expand[hyperdetSLOCC[wMapSLOCC]] === 0};
vecSLOCC = ghzMapSLOCC /. Flatten[Thread[Flatten[Array[#, {2, 2}]] -> {1, -1, \[Epsilon], 0}] & /@ {slA, slB, slC}];
{tau3SLOCC, infidSLOCC} = Simplify[{4 Abs[hyperdetSLOCC[vecSLOCC]]/(vecSLOCC . vecSLOCC)^2, 1 - (Normal[wSLOCC["StateVector"]] . vecSLOCC)^2/(vecSLOCC . vecSLOCC)}, \[Epsilon] > 0];
Grid[{{Subscript["\[Tau]", 3], "=", TraditionalForm[tau3SLOCC]}, {Row[{"1 - |\[LeftAngleBracket]W|", Subscript["A", "\[Epsilon]"], Subscript["A", "\[Epsilon]"], Subscript["A", "\[Epsilon]"], "|GHZ\[RightAngleBracket]|²"}], "=", TraditionalForm[infidSLOCC]},
  {Row[{"Det((A\[CircleTimes]B\[CircleTimes]C)GHZ) = (det A det B det C", Superscript[")", 2], "/4"}], "", ghzRuleQ}, {"Det((A\[CircleTimes]B\[CircleTimes]C)W) = 0", "", wRuleQ}},
  Alignment -> {{Right, Center, Left}}, Spacings -> {1, 1.2}, BaseStyle -> {13, FontFamily -> "Helvetica"}]
```

The same rule for 300 invertible maps with random complex integer entries (left), and the family $\psi_\varepsilon$ as $\varepsilon$ shrinks (right):

```wl
(* 300 invertible maps with random Gaussian-integer entries, exact arithmetic *)
entriesSLOCC = Flatten[Array[#, {2, 2}] & /@ {slA, slB, slC}];
samplesSLOCC = BlockRandom[SeedRandom[3]; Select[Table[Thread[entriesSLOCC -> RandomInteger[{-9, 9}, 12] + I RandomInteger[{-9, 9}, 12]], 400], (detsSLOCC /. #) =!= 0 &][[;; 300]]];
pointsSLOCC = {Abs[detsSLOCC^2/4], Abs[hyperdetSLOCC[ghzMapSLOCC]], Abs[hyperdetSLOCC[wMapSLOCC]]} /. # & /@ samplesSLOCC;
sampledSLOCC = ListLogLogPlot[{pointsSLOCC[[All, {1, 2}]], {#, 10^3} & /@ pointsSLOCC[[All, 1]]},
 PlotRange -> {{10^5, 10^13}, {10^2.5, 10^13}}, Frame -> True,
 FrameLabel -> {Row[{"(det A det B det C", Superscript[")", 2], "/4"}], Row[{"hyperdeterminant of A\[CircleTimes]B\[CircleTimes]C|\[Psi]\[RightAngleBracket]"}]},
 FrameTicks -> {{{{10^3, 0}, {10^6, Superscript[10, 6]}, {10^9, Superscript[10, 9]}, {10^12, Superscript[10, 12]}}, None}, {Automatic, None}},
 Epilog -> {Directive[GrayLevel[0.5], Thin], Line[{{Log[10^5], Log[10^5]}, {Log[10^13], Log[10^13]}}]},
 PlotLegends -> Placed[{"|\[Psi]\[RightAngleBracket] = |GHZ\[RightAngleBracket]", "|\[Psi]\[RightAngleBracket] = |W\[RightAngleBracket]"}, {Left, Top}], PlotLabel -> "300 random invertible local maps", AspectRatio -> 0.75, ImageSize -> 400];
labelSLOCC = Style[Column[{Row[{Subscript["\[Tau]", 3], " = ", RawBoxes[ToBoxes[TraditionalForm[tau3SLOCC]]]}], Row[{"1 - |\[LeftAngleBracket]W|", Subscript["A", "\[Epsilon]"], Subscript["A", "\[Epsilon]"], Subscript["A", "\[Epsilon]"], "|GHZ\[RightAngleBracket]|²", " = ", RawBoxes[ToBoxes[TraditionalForm[infidSLOCC]]]}]}, Spacings -> 1], 12];
limitSLOCC = LogLogPlot[{tau3SLOCC, infidSLOCC}, {\[Epsilon], 10^-3, 1}, PlotRange -> All, PlotStyle -> {Automatic, Dashed},
 PlotLegends -> Placed[{Subscript["\[Tau]", 3], Row[{"1 - |\[LeftAngleBracket]W|", Subscript["A", "\[Epsilon]"], Subscript["A", "\[Epsilon]"], Subscript["A", "\[Epsilon]"], "|GHZ\[RightAngleBracket]|²"}]}, {Right, Bottom}], Frame -> True, FrameLabel -> {Row[{"\[Epsilon],  the determinant of each local map ", Subscript["A", "\[Epsilon]"]}], None}, AspectRatio -> 0.75, ImageSize -> 400, PlotLabel -> Row[{"GHZ moved toward W by ", Subscript["A", "\[Epsilon]"], " on every qubit"}],
 Epilog -> Inset[labelSLOCC, Scaled[{0.04, 0.96}], {Left, Top}]];
Grid[{{sampledSLOCC, limitSLOCC}}, Spacings -> 4, Alignment -> Top]
```

Every map puts GHZ on the diagonal: its hyperdeterminant after the map is exactly $(\det A\det B\det C)^2/4$, never zero, while W stays at zero. An invertible local map can only rescale the hyperdeterminant, so no such map turns GHZ into W or W into GHZ. Yet $\psi_\varepsilon$ stays in the GHZ class for every $\varepsilon>0$ while its $\tau_3$ and its infidelity with W both vanish as $\varepsilon^2$: W sits on the boundary of the GHZ class, reached only in the limit $\varepsilon\to0$, where the map stops being invertible.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Monogamy of entanglement: the CKW inequality

Three qubits $A$, $B$, $C$ share $|\psi_{p,\phi}\rangle=\sqrt p\,|\mathrm{GHZ}\rangle+e^{i\phi}\sqrt{1-p}\,|W\rangle$, a superposition of the two orthogonal states $(|000\rangle+|111\rangle)/\sqrt2$ and $(|001\rangle+|010\rangle+|100\rangle)/\sqrt3$. How much of qubit $A$'s entanglement with the pair $BC$ can it hold with $B$ and with $C$ separately?

$A$'s entanglement with $BC$ is the tangle $\tau_{A|BC}=C_{A|BC}^2=4\det\rho_A$. What it shares with $B$ alone is the Wootters concurrence $C_{AB}$ of the two-qubit state $\rho_{AB}=\operatorname{Tr}_C|\psi\rangle\langle\psi|$, and likewise $C_{AC}$. The Coffman-Kundu-Wootters inequality says

$$
\tau_{A|BC}\;\ge\;C_{AB}^2+C_{AC}^2,\qquad \tau_3=\tau_{A|BC}-C_{AB}^2-C_{AC}^2\ge0 ,
$$

and for a pure state the residual is the three-tangle $\tau_3=4|\operatorname{Det}\psi|$, with $\operatorname{Det}$ the Cayley hyperdeterminant of the amplitudes: the residual tangle that the pairwise concurrences do not account for.

$\tau_{A|BC}$ comes from $\rho_A$ in closed form, the pairwise concurrences are the markers, and $\tau_3$ comes from the amplitudes:

```wl
{ghzCKW, wCKW} = Normal[QuantumState[#[3]]["StateVector"]] & /@ {"GHZ", "W"};
vecCKW[p_, \[Phi]_] := Sqrt[p] ghzCKW + Exp[I \[Phi]] Sqrt[1 - p] wCKW;
hyperdetCKW[v_] := With[{m = ArrayReshape[v, {2, 2, 2}]}, With[{c = CoefficientList[Det[m[[1]] + \[FormalX] m[[2]]], \[FormalX], 3]}, c[[2]]^2 - 4 c[[1]] c[[3]]]];
tangleCKW = Simplify[ComplexExpand[4 Det[Normal[QuantumPartialTrace[QuantumState[vecCKW[\[FormalP], \[FormalPhi]], {2, 2, 2}], {2, 3}]["DensityMatrix"]]]], 0 < \[FormalP] < 1];
tau3CKW = 4 Abs[hyperdetCKW[vecCKW[\[FormalP], \[FormalPhi]]]];
pairsCKW[p_, \[Phi]_] := Total[QuantumEntanglementMonotone[QuantumPartialTrace[QuantumState[vecCKW[p, \[Phi]], {2, 2, 2}], {#}], "Concurrence"]^2 & /@ {3, 2}];
panelCKW[\[Phi]_] := Show[
   Plot[Evaluate[{tangleCKW - tau3CKW, tangleCKW, tau3CKW} /. \[FormalPhi] -> \[Phi]], {\[FormalP], 0, 1}, PlotStyle -> {Dashed, Automatic, Dotted}, PlotRange -> All,
    PlotLegends -> {Row[{Subsuperscript["C", "AB", 2], " + ", Subsuperscript["C", "AC", 2], ": QF (markers), ", Subscript["\[Tau]", "A|BC"], " - ", Subscript["\[Tau]", 3], " (curve)"}], Subscript["\[Tau]", "A|BC"], Row[{Subscript["\[Tau]", 3], " = 4|Det \[Psi]|"}]}],
   ListPlot[Table[{p, pairsCKW[p, \[Phi]]}, {p, 0., 1., 0.1}], PlotMarkers -> {"\[EmptyCircle]", 12}],
   PlotRange -> {{0, 1}, {-0.02, 1.02}}, Frame -> True, FrameLabel -> {"p", None}, ImageSize -> 300, ImagePadding -> {{Automatic, Automatic}, {Automatic, 30}}, PlotLabel -> Style[Row[{"\[Phi] = ", \[Phi]}], 13, FontFamily -> "Helvetica"]];
panelsCKW = panelCKW /@ {0, Pi/2, Pi};
Legended[PlotGrid[{First /@ panelsCKW}, ImageSize -> 900], legendBelow[Last[First[panelsCKW]]]]
```

The pairwise sums fall on $\tau_{A|BC}-\tau_3$ at every sampled weight and phase, below the tangle: $A$ cannot hold more with $B$ and $C$ one at a time than with the pair, and the shortfall is exactly the three-tangle. W ($p=0$) spends all of it on pairs and GHZ ($p=1$) none. At $\phi=\pi$ the three-tangle touches zero at one intermediate weight, a superposition whose three-tangle vanishes as W's does, although, like W, it is entangled across every cut.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Which pure states LOCC can convert: Nielsen's majorization

Alice and Bob share a pure state and may use local operations and classical communication (LOCC). Two qutrit pairs have Schmidt weights $\lambda^\psi=(\frac12,\frac3{10},\frac15)$ and $\lambda^\phi=(\frac35,\frac15,\frac15)$, and two ququart pairs have $\lambda^\psi=(\frac25,\frac25,\frac1{10},\frac1{10})$ and $\lambda^\phi=(\frac12,\frac14,\frac14,0)$; a qubit pair $\chi$ with weights $(\frac35,\frac25)$ can be borrowed and must be returned. Which conversions succeed with certainty?

Write each state as $|\psi\rangle=\sum_k\sqrt{\lambda_k}\,|k\rangle_A|k\rangle_B$ with $\lambda_1\ge\lambda_2\ge\dots$. Nielsen's theorem: $|\psi\rangle\to|\phi\rangle$ by LOCC with certainty if and only if $\lambda^\psi$ is majorized by $\lambda^\phi$,

$$
\lambda^\psi\prec\lambda^\phi\iff\sum_{i\le k}\lambda^\psi_i\le\sum_{i\le k}\lambda^\phi_i\quad\text{for every }k .
$$

With $\chi$ borrowed, the question is $|\psi\rangle|\chi\rangle\to|\phi\rangle|\chi\rangle$, where Alice holds both first halves.

Each state is prepared with the discrete Fourier transform on both sides, so its Schmidt basis is hidden; the weights come back exactly as the eigenvalues of Alice's reduced state. The first panel shows, for every ordered qutrit target $(\lambda_1,\lambda_2,1-\lambda_1-\lambda_2)$, whether $\psi$ converts to it or it converts to $\psi$; the others plot the partial sums $\sum_{i\le k}\lambda_i$ against $k$, and $\psi\to\phi$ when the curve of $\phi$ is never below that of $\psi$:

```wl
schmidtNielsen[w_] := With[{f = FourierMatrix[Length[w]]}, QuantumState[KroneckerProduct[f, f] . Flatten[DiagonalMatrix[Sqrt[w]]], {1, 1} Length[w]]];
aliceNielsen[s_] := ReverseSort[Simplify[QuantumPartialTrace[s, Range[2, s["Qudits"], 2]]["Eigenvalues"]]];
majorizedNielsen[x_, y_] := And @@ Thread[Accumulate[x] <= Accumulate[y]];
{psiNielsen, phiNielsen} = aliceNielsen[schmidtNielsen[#]] & /@ {{1/2, 3/10, 1/5}, {3/5, 1/5, 1/5}};
regionNielsen = RegionPlot[Evaluate[(l1 >= l2 >= 1 - l1 - l2 >= 0 && #) & /@ {majorizedNielsen[psiNielsen, {l1, l2, 1 - l1 - l2}], majorizedNielsen[{l1, l2, 1 - l1 - l2}, psiNielsen]}],
   {l1, 1/3, 1}, {l2, 0, 1/2}, PlotPoints -> 60, PlotLegends -> {"\[Psi] \[RightArrow] target", "target \[RightArrow] \[Psi]"},
   Epilog -> {Black, {Dashed, Line[{{1/3, 1/3}, {1/2, 1/2}, {1, 0}, {1/3, 1/3}}]}, PointSize[Large], Point[{psiNielsen[[;; 2]], phiNielsen[[;; 2]]}], Text[Style["\[Psi]", 14], psiNielsen[[;; 2]], {-2, 0}], Text[Style["\[Phi]", 14], phiNielsen[[;; 2]], {-2, 0}]},
   Frame -> True, FrameLabel -> {Subscript["\[Lambda]", 1], Subscript["\[Lambda]", 2]}, ImageSize -> 300, PlotLabel -> Style["qutrit targets", 13, FontFamily -> "Helvetica"]];
catalystNielsen = schmidtNielsen[{3/5, 2/5}];
pairsNielsen = With[{w = {{2/5, 2/5, 1/10, 1/10}, {1/2, 1/4, 1/4, 0}}}, {schmidtNielsen /@ w, QuantumTensorProduct[schmidtNielsen[#], catalystNielsen] & /@ w}];
panelNielsen[{s1_, s2_}, title_] := With[{w1 = aliceNielsen[s1], w2 = aliceNielsen[s2]},
   ListLinePlot[{Accumulate[Prepend[w1, 0]], Accumulate[Prepend[w2, 0]]}, DataRange -> {0, Length[w1]}, PlotMarkers -> {Automatic, 9}, PlotStyle -> {Automatic, Dashed},
    PlotRange -> {0, 1.02}, Frame -> True, FrameTicks -> {{Automatic, None}, {Range[0, Length[w1]], None}}, FrameLabel -> {"k", Row[{"\[Sum]", Subscript["\[Lambda]", "i \[LessEqual] k"]}]}, ImageSize -> 300, PlotLegends -> {"\[Psi]", "\[Phi]"},
    PlotLabel -> Style[Column[{title, Row[{"\[Psi] \[RightArrow] \[Phi]: ", majorizedNielsen[w1, w2], ",   \[Phi] \[RightArrow] \[Psi]: ", majorizedNielsen[w2, w1]}]}, Alignment -> Center], 13, FontFamily -> "Helvetica"]]];
panelsNielsen = MapThread[panelNielsen, {pairsNielsen, {"ququart pairs", Row[{"ququart pairs with ", "\[Chi]"}]}}];
Grid[{{regionNielsen, Legended[Row[First /@ panelsNielsen], legendBelow[Last[First[panelsNielsen]]]]}}]
```

Inside the dashed triangle of ordered qutrit weights, every target in the right-hand region, $\phi$ among them, is reachable from $\psi$, the targets in the left-hand region reach $\psi$, and the rest are incomparable: LOCC can only make the weights steeper. The ququart curves cross, so neither state converts to the other, yet with $\chi$ borrowed the crossing disappears and $|\psi\rangle|\chi\rangle$ converts to $|\phi\rangle|\chi\rangle$, which hands $\chi$ back unchanged.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The Holevo bound on accessible information

A sender picks $X\in\{1,2\}$ with $P(X=1)=p$ and sends a qubit $\rho_X$ whose Bloch vector $\vec r_X$ has length $r$; $\vec r_1$ and $\vec r_2$ are $\theta$ apart. The receiver measures and gets an outcome $Y$. How much of $X$ can a measurement recover?

The recovered information is the mutual information $I(X{:}Y)=H(Y)-\sum_xP(x)H(Y|x)$, in bits. Holevo's theorem bounds it for every measurement by

$$
\chi=S\left(\sum_x P(x)\,\rho_x\right)-\sum_xP(x)\,S(\rho_x)\;\ge\;I(X{:}Y),
$$

with $S$ the von Neumann entropy. A projective measurement along a unit vector $\hat n$ returns $\pm1$ with probability $P(\pm|x)=\frac12(1\pm\vec r_x\cdot\hat n)$.

$\chi$ (dashed) comes from the entropies of the two states and of their mixture, and $I(X{:}Y)$ (solid) is plotted for $\hat n$ in the plane of the two Bloch vectors, at angle $\phi$ from $\vec r_1$:

```wl
blochHolevo[r_, \[Theta]_] := QuantumState["BlochVector"[N[#]]] & /@ {{0, 0, r}, r {Sin[\[Theta]], 0, Cos[\[Theta]]}};
chiHolevo[pr_, qs_] := QuantityMagnitude[Total[{pr, 1 - pr} qs]["VonNeumannEntropy"] - {pr, 1 - pr} . Through[qs["VonNeumannEntropy"]]];
h2Holevo[x_] := If[0 < x < 1, -x Log2[x] - (1 - x) Log2[1 - x], 0];
infoHolevo[pr_, r_, \[Theta]_, \[CurlyPhi]_] := With[{plus = (1 + r Cos[{0, \[Theta]} - \[CurlyPhi]])/2}, h2Holevo[{pr, 1 - pr} . plus] - {pr, 1 - pr} . (h2Holevo /@ plus)];
\[Theta]sHolevo = {Pi/4, Pi/2, 3 Pi/4};
panelHolevo[r_, pr_] := Show[
   Plot[Evaluate[infoHolevo[pr, r, #, \[CurlyPhi]] & /@ \[Theta]sHolevo], {\[CurlyPhi], 0, Pi}, PlotRange -> All, PlotLegends -> (Row[{"\[Theta] = ", #}] & /@ \[Theta]sHolevo)],
   Plot[Evaluate[chiHolevo[N[pr], blochHolevo[r, #]] & /@ \[Theta]sHolevo], {\[CurlyPhi], 0, Pi}, PlotStyle -> Dashed, PlotRange -> All],
   PlotRange -> {0, All}, Frame -> True, FrameLabel -> {"\[Phi]", "bits"}, ImageSize -> 260, FrameTicks -> {{Automatic, None}, {{0, Pi/4, Pi/2, 3 Pi/4, Pi}, None}},
   PlotLabel -> Style[Row[{"r = ", r, ",   p = ", pr}], 13, FontFamily -> "Helvetica"]];
panelsHolevo = Outer[panelHolevo, {1, 1/2}, {1/2, 3/4, 9/10}];
Legended[Grid[Map[First, panelsHolevo, {2}]], legendBelow[Last[panelsHolevo[[1, 1]]]]]
```

In every panel each solid curve stays below its dashed $\chi$ for every direction $\phi$, and falls to zero at $\phi=\theta/2$, where both states give the same outcome probabilities. For pure states the best direction stays well below $\chi$; at $r=1/2$, $\chi$ itself is lower and the best direction comes close to it.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Classical and quantum capacity of a noisy qubit channel

A qubit crosses a dephasing channel or a depolarizing channel at noise strength $p$. A classical sender encodes one bit with equal priors in the $z$ basis $\{|0\rangle,|1\rangle\}$ or the $x$ basis $\{|+\rangle,|-\rangle\}$; a quantum sender keeps a reference $R$ entangled with the input. How many bits per use does each sender get across?

With Pauli matrices $X,Y,Z$ the two channels are

$$
\mathcal N_\mathrm{deph}(\rho)=(1-p)\rho+pZ\rho Z,\qquad \mathcal N_\mathrm{dep}(\rho)=\left(1-\frac{3p}4\right)\rho+\frac p4\,(X\rho X+Y\rho Y+Z\rho Z).
$$

A pair of input states $\{\rho_1,\rho_2\}$ carries at most its Holevo quantity $\chi=S\left(\mathcal N(\frac{\rho_1+\rho_2}2)\right)-\frac12\sum_iS(\mathcal N(\rho_i))\le\log_22=1$ bit. The one-use quantum rate is $Q^{(1)}=\max_\rho I_c$, with coherent information $I_c=S(B)-S(RB)$ for the purified input. For both channels the maximally mixed input $I/2$ maximizes $I_c$ wherever the maximum is positive, and past that point a pure input's $I_c=0$ is the maximum, so $Q^{(1)}=\max(0,I_c)$ at $I/2$; the dephasing channel is degradable, so for it $Q^{(1)}$ is the quantum capacity.

The channels act, for general $p$, on the code states, their average and the purified $I/2$; the entropies come from the closed-form output spectra, in bits:

```wl
capS[st_] := -Total[If[# > 0, # Log2[#], 0] & /@ Simplify[Eigenvalues[Normal[st["DensityMatrix"]]], 0 <= \[FormalP] <= 1]];
capRates[name_] := With[{out = QuantumChannel[name[\[FormalP]], {1}], rb = QuantumState[IdentityMatrix[2]/2]["Purify"]},
   Append[(capS[out[Total[#]/2]] - Total[capS[out[#]] & /@ #]/2) & /@ Map[QuantumState[#]["MatrixState"] &, {{"0", "1"}, {"+", "-"}}, {2}],
    Max[0, capS[QuantumPartialTrace[out[rb], {2}]] - capS[out[rb]]]]];
panelCap[name_, title_] := Plot[Evaluate[capRates[name]], {\[FormalP], 0, 1}, PlotStyle -> {Automatic, Dashed, Directive[Opacity[0.4], AbsoluteThickness[7]]},
   PlotRange -> {-0.02, 1.02}, Frame -> True, FrameLabel -> {"p", "bits per use"}, ImageSize -> 320,
   PlotLegends -> {"\[Chi], z basis", "\[Chi], x basis", Superscript["Q", "(1)"]}, PlotLabel -> Style[title, 13, FontFamily -> "Helvetica"]];
panelsCap = MapThread[panelCap, {{"PhaseFlip", "Depolarizing"}, {"dephasing", "depolarizing"}}];
Legended[PlotGrid[{First /@ panelsCap}, ImageSize -> 640], legendBelow[Last[First[panelsCap]]]]
```

Dephasing never touches the $z$-basis states, which reach the one-bit ceiling at every $p$, while the $x$-basis states and the quantum rate fall together to zero at $p=1/2$: there a full classical bit crosses a channel that carries no quantum information. The depolarizing channel treats both bases alike, and its $Q^{(1)}$ hits zero at a noise level where classical bits still get through. That curve is a one-use rate, so for this channel it is only a lower bound on the quantum capacity.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A secret key over a noisy line: BB84 against the six-state protocol

Alice sends Bob single qubits, each in an eigenstate of $Z$ or of $X$ (BB84) or of $Z$, $X$ or $Y$ (six-state), and Bob measures each in a basis he picks at random. They keep the rounds where the bases agree, read the key from the $z$ rounds, and compare a sample to find the error rates. Every error is blamed on an eavesdropper. The line flips $Z$, flips $Y$, or depolarizes, with strength $p$. How much noise can each protocol take before no secret key is left?

A Pauli channel $\mathcal N(\rho)=\lambda_I\rho+\lambda_XX\rho X+\lambda_YY\rho Y+\lambda_ZZ\rho Z$ flips a $z$ bit on an $X$ or $Y$ error and an $x$ bit on a $Z$ or $Y$ error, so $e_z=\lambda_X+\lambda_Y$ and $e_x=\lambda_Z+\lambda_Y$; the $Y$ basis adds $e_y=\lambda_X+\lambda_Z$. In the limit of many rounds, with one-way error correction and privacy amplification, the secret key per kept qubit is

$$
r_\mathrm{BB84}=1-h(e_z)-h(e_x),\qquad r_\mathrm{six}=1-H(\lambda_I,\lambda_X,\lambda_Y,\lambda_Z),\qquad H(\lambda)\le h(e_z)+h(e_x),
$$

with $h$ the binary entropy. BB84 measures only the two marginals $e_z$ and $e_x$ and must assume the worst joint distribution, in which bit and phase errors are independent; the three six-state rates fix all four $\lambda$. $H(\lambda)$ is also the entropy $S(RB)$ of a Bell pair whose half $B$ crossed the line, so $r_\mathrm{six}$ is the coherent information of the channel at the maximally mixed input. The depolarizing channel is $\left(1-\frac{3p}4\right)\rho+\frac p4(X\rho X+Y\rho Y+Z\rho Z)$, as on the previous slide.

For general $p$, the error rates come from sending the four BB84 states through each channel and $H(\lambda)$ from sending half of a Bell pair; the six-state rate is dashed and a gray line marks where each key ends:

```wl
qkdS[st_] := -Total[If[# > 0, # Log2[#], 0] & /@ Simplify[Eigenvalues[Normal[st["DensityMatrix"]]], 0 <= \[FormalP] <= 1]];
qkdH[x_] := If[0 < x < 1, -x Log2[x] - (1 - x) Log2[1 - x], 0];
qkdErr[ch_, {s_, t_}] := With[{r = Normal[QuantumState[#]["DensityMatrix"]] & /@ {s, t}, out = Normal[ch[QuantumState[#]["MatrixState"]]["DensityMatrix"]] & /@ {s, t}},
   Simplify[(Tr[r[[2]] . out[[1]]] + Tr[r[[1]] . out[[2]]])/2, 0 <= \[FormalP] <= 1]];
qkdErrs[ch_] := qkdErr[ch, #] & /@ {{"0", "1"}, {"+", "-"}};
qkdRates[ch_] := {1 - Total[qkdH /@ qkdErrs[ch]], 1 - qkdS[ch[QuantumState[IdentityMatrix[2]/2]["Purify"]]]};
qkdEdge[f_] := If[(f /. \[FormalP] -> 0.4999) < 0, \[FormalP] /. FindRoot[f, {\[FormalP], 0.01, 0.4999}, Method -> "Brent"], 1/2];
panelQKD[name_, title_] := With[{ch = QuantumChannel[name[\[FormalP]], {1}]}, With[{r = qkdRates[ch], e = qkdErrs[ch]}, With[{edge = qkdEdge /@ r},
   Plot[Evaluate[r], {\[FormalP], 0, 1/2}, PlotStyle -> {Automatic, Dashed}, PlotRange -> {0, 1.02}, GridLines -> {edge, None},
    Frame -> True, FrameLabel -> {"p", "key bits per kept qubit"}, ImageSize -> 300, PlotLegends -> {"BB84", "six-state"},
    PlotLabel -> Style[Column[{title, Row[{Subscript["e", "z"], " = ", TraditionalForm[e[[1]] /. \[FormalP] -> p], ",   ", Subscript["e", "x"], " = ", TraditionalForm[e[[2]] /. \[FormalP] -> p]}],
       Row[{"key ends at p = ", NumberForm[N[edge[[1]]], 3], " (BB84), ", NumberForm[N[edge[[2]]], 3], " (six-state)"}]}, Alignment -> Center], 13, FontFamily -> "Helvetica"]]]]];
panelsQKD = MapThread[panelQKD, {{"PhaseFlip", "BitPhaseFlip", "Depolarizing"}, {"Z flips", "Y flips", "depolarizing"}}];
Legended[PlotGrid[{First /@ panelsQKD}, ImageSize -> 900], legendBelow[Last[First[panelsQKD]]]]
```

Under $Z$ flips the two rates are one curve: only the $x$ basis sees errors, bit and phase errors are trivially independent, and both keys last until the $x$ basis turns random at $p=1/2$. Under $Y$ flips every error hits both bases at once. BB84 cannot tell that the two errors are one, pays for them twice, and loses the key at the known 11% error rate, while the six-state protocol sees the correlation through $e_y$ and keeps a key until $p=1/2$. Depolarizing noise lies in between: the six-state key outlasts BB84, and its rate is the one-use quantum rate $Q^{(1)}$ of the previous slide.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Bell-CHSH violation and the Tsirelson bound for a family of states

Two qubits share $\rho=p\,|\psi_\theta\rangle\langle\psi_\theta|+(1-p)\,I/4$, a partly entangled pure state $|\psi_\theta\rangle=\cos\theta|00\rangle+\sin\theta|11\rangle$ mixed with white noise. Alice measures $\vec a_1\cdot\hat{\vec\sigma}$ or $\vec a_2\cdot\hat{\vec\sigma}$, Bob $\vec b_1\cdot\hat{\vec\sigma}$ or $\vec b_2\cdot\hat{\vec\sigma}$, all with outcomes $\pm1$. For which $p$ and $\theta$ can the correlations violate the CHSH inequality?

Local models obey the CHSH inequality $|\langle\mathcal B\rangle|\le2$ for

$$
\mathcal B=\vec a_1\cdot\hat{\vec\sigma}\otimes(\vec b_1+\vec b_2)\cdot\hat{\vec\sigma}+\vec a_2\cdot\hat{\vec\sigma}\otimes(\vec b_1-\vec b_2)\cdot\hat{\vec\sigma} ,
$$

while quantum states reach at most $2\sqrt2$ (Tsirelson). With the correlation matrix $T_{ij}=\operatorname{Tr}\rho\,\hat\sigma_i\otimes\hat\sigma_j$, the Horodecki theorem gives the best value over all settings, $\max\langle\mathcal B\rangle=2\sqrt{t_1+t_2}$, where $t_1,t_2$ are the two largest eigenvalues of $T^{\mathsf T}T$. For two qubits $\rho$ is entangled exactly when its partial transpose has a negative eigenvalue (Peres-Horodecki).

For general $p$ and $\theta$ the optimal $\langle\mathcal B\rangle$ is in closed form; the figure maps, over every $(\theta,p)$, where the partial transpose has a negative eigenvalue, where the optimal settings violate CHSH, and where the settings optimal for a Bell state ($\vec a_{1,2}=\hat z,\hat x$, $\vec b_{1,2}=(\hat z\pm\hat x)/\sqrt2$) do:

```wl
rhoCHSH = \[FormalP] QuantumState[{Cos[\[FormalTheta]], 0, 0, Sin[\[FormalTheta]]}, 2]["MatrixState"] + (1 - \[FormalP]) QuantumState[IdentityMatrix[4]/4, {2, 2}];
corrCHSH = Simplify[Table[Tr[Normal[rhoCHSH["DensityMatrix"]] . KroneckerProduct[PauliMatrix[i], PauliMatrix[j]]], {i, 3}, {j, 3}], 0 < \[FormalTheta] < Pi/2];
bestCHSH = With[{ev = Eigenvalues[Transpose[corrCHSH] . corrCHSH]}, Simplify[2 Sqrt[Total[ev] - Min[ev]], 0 < \[FormalP] <= 1 && 0 < \[FormalTheta] < Pi/2]];
bellCHSH = Sqrt[2] (corrCHSH[[3, 3]] + corrCHSH[[1, 1]]);
ptCHSH = Simplify[QuantumPartialTranspose[rhoCHSH, {2}]["Eigenvalues"], 0 < \[FormalTheta] < Pi/2];
RegionPlot[Evaluate[{Min[ptCHSH] < 0, bestCHSH > 2, bellCHSH > 2}], {\[FormalTheta], 0, Pi/2}, {\[FormalP], 0, 1}, PlotPoints -> 50,
 PlotLegends -> {"entangled (negative partial transpose)", "violates CHSH, best settings", "violates CHSH, Bell-state settings"},
 Frame -> True, FrameLabel -> {"\[Theta]", "p"}, FrameTicks -> {{Automatic, None}, {Range[0, Pi/2, Pi/8], None}}, ImageSize -> 420,
 PlotLabel -> Style[Row[{"max\[LeftAngleBracket]\[ScriptCapitalB]\[RightAngleBracket] = ", TraditionalForm[bestCHSH /. {\[FormalP] -> p, \[FormalTheta] -> \[Theta]}]}], 13, FontFamily -> "Helvetica"]]
```

Every violating state is entangled, but below the violating region lies a band of entangled states that no CHSH settings detect, and as $\theta\to0$ it fills almost all of the entangled region. The optimal value reaches the Tsirelson value $2\sqrt2$ only for the Bell state at $p=1$. The Bell-state settings find only part of the violating region once $\theta\neq\pi/4$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A qutrit beats every noncontextual model

Five projectors $\hat\Pi_k=|v_k\rangle\langle v_k|$ on a qutrit form a pentagon: each can be measured jointly with its two neighbors, and no two neighbors both answer yes. If every test had a predetermined answer, whatever it is measured with, then $\sum_k\langle\hat\Pi_k\rangle\le2$ (Klyachko, Can, Binicioğlu and Shumovsky); the qutrit is in $\rho=p\,|\psi_\alpha\rangle\langle\psi_\alpha|+(1-p)\,\mathbb 1/3$, a pure state tilted by $\alpha$ from $|2\rangle$ mixed with white noise. Which of these states break the bound?

With $|0\rangle,|1\rangle,|2\rangle$ as the $x,y,z$ axes of a real space, the five rays sit on a cone around $|2\rangle$, one turned from the next by $4\pi/5$:

$$
v_k=R_z\!\left(\frac{4\pi k}{5}\right)\left(\sin\vartheta,\,0,\,\cos\vartheta\right),\qquad \cos^2\vartheta=\frac1{\sqrt5}\;\Longleftrightarrow\; v_k\cdot v_{k+1}=0,\qquad |\psi_\alpha\rangle=\sin\alpha\,|0\rangle+\cos\alpha\,|2\rangle .
$$

With $\hat K=\sum_k\hat\Pi_k$ and neighboring rays checked orthogonal, the figure maps where $\langle\hat K\rangle=\mathrm{Tr}\,\rho\hat K$ exceeds the noncontextual bound over every tilt and noise weight:

```wl
kcbsRays = Table[RotationMatrix[4 Pi k/5, {0, 0, 1}] . {Sqrt[1 - 1/Sqrt[5]], 0, 5^(-1/4)}, {k, 0, 4}];
kcbsExclusiveQ = FullSimplify[MapThread[Dot, {kcbsRays, RotateLeft[kcbsRays]}]] === ConstantArray[0, 5];
kcbsK = Total[KroneckerProduct[#, #] & /@ kcbsRays];
kcbsMean = FullSimplify[Tr[kcbsK . (\[FormalP] Outer[Times, #, #] &[{Sin[\[FormalAlpha]], 0, Cos[\[FormalAlpha]]}] + (1 - \[FormalP]) IdentityMatrix[3]/3)]];
RegionPlot[kcbsMean > 2, {\[FormalAlpha], 0, Pi/2}, {\[FormalP], 0, 1}, PlotPoints -> 50, Frame -> True, FrameLabel -> {"\[Alpha]", "p"},
 FrameTicks -> {{Automatic, None}, {Range[0, Pi/2, Pi/8], None}}, ImageSize -> 400, PlotLegends -> {Row[{"\[LeftAngleBracket]K\[RightAngleBracket] > 2"}]},
 PlotLabel -> Style[Column[{Row[{"neighbors orthogonal: ", kcbsExclusiveQ}], Row[{"\[LeftAngleBracket]K\[RightAngleBracket] = ", TraditionalForm[kcbsMean /. {\[FormalP] -> p, \[FormalAlpha] -> \[Alpha]}]}]}, Alignment -> Center], 13, FontFamily -> "Helvetica"]]
```

Only states close to the cone axis, with little noise, break the bound; the axis state tolerates the most noise, and tilting or mixing pulls $\langle\hat K\rangle$ down. A state tilted far enough toward the plane perpendicular to the axis stays below 2 even when pure.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Qutrit magic in the discrete Wigner function: Clifford gates only move it

A qutrit state maps to a quasi-probability $W(q,p)$ on the nine points of a $3\times3$ phase space. For odd dimension a pure state has $W\ge0$ exactly when it is a stabilizer state (Gross), so the sum-negativity $\mathrm{sn}=\sum_{W<0}|W|$ measures magic. Starting from the stabilizer state $|+\rangle$ and from $(|1\rangle-|2\rangle)/\sqrt2$, which of the Clifford gates $F$, $XZ$ and the non-Clifford gate $T$ changes the negativity?

With $\omega=e^{2\pi i/3}$, $\zeta=e^{2\pi i/9}$ and indices mod 3, the gates are

$$
X|j\rangle=|j+1\rangle,\quad Z|j\rangle=\omega^{-j}|j\rangle,\quad F|j\rangle=\frac1{\sqrt3}\sum_k\omega^{jk}|k\rangle,\quad T=\mathrm{diag}\!\left(1,\zeta,\zeta^{-1}\right),\qquad |+\rangle=F|0\rangle .
$$

After each gate $W$ is read from the state; each panel shows the nine values of $W$, negative ones in bold and framed, with its sum-negativity:

```wl
magicFmt[x_] := NumberForm[x, {3, 2}];
magicStates = <|TraditionalForm[Ket[{"+"}]] -> QuantumState[{1, 1, 1}/Sqrt[3], 3],
    TraditionalForm[HoldForm[Divide[Ket[{1}] - Ket[{2}], Sqrt[2]]]] -> QuantumState[{0, 1, -1}/Sqrt[2], 3]|>;
magicGates = <|"no gate" -> QuantumOperator["I"[3]], "F" -> QuantumOperator["H"[3]],
    "XZ" -> QuantumOperator["X"[3]] @ QuantumOperator["Z"[3]], "T" -> QuantumOperator[DiagonalMatrix[{1, Exp[2 Pi I/9], Exp[-2 Pi I/9]}], {1}, 3]|>;
qutritMagicPanel[gate_, state_] := With[{w = Re[N[Normal[magicGates[gate][magicStates[state]]["PhaseSpace"]]]]}, Style[
   Labeled[Grid[Append[Reverse[MapThread[Prepend, {Map[If[# < -10^-9, Item[Style[magicFmt[#], Bold], Frame -> True, FrameStyle -> Thick], magicFmt[#]] &, w, {2}], Range[0, 2]}]],
      {"p\\q", 0, 1, 2}], Dividers -> {{2 -> True}, {-2 -> True}}, ItemSize -> {3.5, 1.6}, Alignment -> Center],
    Column[{Row[{gate, ",  ", state}], Row[{"sn = ", magicFmt[Total[Select[Flatten[-w], Positive]]]}]}, Center], Top, LabelStyle -> {FontFamily -> "Helvetica", 13}],
   FontFamily -> "Helvetica", 13]];
Grid[Outer[qutritMagicPanel, Keys[magicGates], Keys[magicStates]]\[Transpose], Spacings -> {3, 2}]
```

The two Clifford gates only rearrange the nine numbers, so the sum-negativity never changes: $|+\rangle$ stays nonnegative, and the single negative entry of $(|1\rangle-|2\rangle)/\sqrt2$ moves to another phase-space point under $XZ$. $T$ changes the numbers themselves: it gives $|+\rangle$ three negative entries, creating magic from a stabilizer state, and it changes the negativity of the other state too.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Gleason's theorem needs three outcomes

Gleason's theorem says that in dimension three or more the only rule that assigns probabilities to measurement outcomes, adding to 1 over every measurement, is the Born rule $\langle\psi|\rho|\psi\rangle$; Busch's theorem extends this to a qubit once generalized measurements (POVMs) are allowed. Which measurements expose a rule that is not Born's?

Take the rule that replaces each Born probability $p$ by $g(p)=3p^2-2p^3$, which is increasing and maps $[0,1]$ onto itself. A qubit basis has two outcomes, $p$ and $1-p$; a qutrit basis, or the qubit trine POVM with effects $\hat E_k=\frac13\left(1+\hat n_k\cdot\hat{\boldsymbol\sigma}\right)$ and $\hat n_k$ at $120^\circ$ in the $xz$ plane, has three, $u$, $v$ and $w=1-u-v$. The rule is consistent only where

$$
g(p)+g(1-p)=1\quad\text{(two outcomes)},\qquad g(u)+g(v)+g(w)=1\quad\text{(three outcomes)}.
$$

Both sums simplify in closed form, and the three-outcome sum is plotted over the triangle of probabilities, with the outcome probabilities of the trine on twelve pure qubit states with Bloch vectors in the $xz$ plane and of a qutrit basis on twelve random pure states:

```wl
gleasonG[s_] := 3 s^2 - 2 s^3;
gleasonEffects = Table[(IdentityMatrix[2] + {Sin[2 π k/3], 0, Cos[2 π k/3]} . PauliMatrix[{1, 2, 3}])/3, {k, 0, 2}];
gleasonTrine = Table[Most[QuantumMeasurementOperator[gleasonEffects][QuantumState["BlochVector"[{Sin[φ], 0, Cos[φ]}]]]["ProbabilitiesList"]], {φ, 0, 11 π/6, π/6}];
gleasonQutrit = BlockRandom[SeedRandom[5]; Table[Most[QuantumState["RandomPure", 3]["ProbabilitiesList"]], 12]];
Grid[{{Plot[{gleasonG[p], p}, {p, 0, 1}, PlotStyle -> {Automatic, Dashed}, PlotLegends -> Placed[{"g(p)", "Born: p"}, Below],
    Frame -> True, FrameLabel -> {"Born probability p", "assigned probability"}, ImageSize -> 330,
    PlotLabel -> Style[Row[{"two outcomes: g(p) + g(1\[Minus]p) = ", Simplify[gleasonG[p] + gleasonG[1 - p]]}], 13, FontFamily -> "Helvetica"]],
   Show[DensityPlot[gleasonG[u] + gleasonG[v] + gleasonG[1 - u - v], {u, 0, 1}, {v, 0, 1}, RegionFunction -> (#1 + #2 <= 1 &), PlotLegends -> Automatic],
    ListPlot[{gleasonTrine, gleasonQutrit}, PlotMarkers -> {"\[FilledCircle]", "\[FilledSquare]"}, PlotLegends -> Placed[{"qubit trine POVM", "qutrit basis"}, Below]],
    Frame -> True, FrameLabel -> {"u", "v"}, AspectRatio -> 1, ImageSize -> 400,
    PlotLabel -> Style[Row[{"three outcomes: g(u) + g(v) + g(w) = 1 \[Minus] ", Simplify[(1 - gleasonG[u] - gleasonG[v] - gleasonG[1 - u - v])/(u v (1 - u - v))], " u v w"}], 13, FontFamily -> "Helvetica"]]}}, Alignment -> Top]
```

For two outcomes the sum is 1 identically, so a qubit basis cannot tell $g$ from the Born rule. For three outcomes the sum falls below 1 everywhere inside the triangle and reaches 1 only on its edges, where one outcome is impossible. The qutrit basis and the qubit trine put most states inside, so either measurement rules $g$ out.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Fidelity of two mixed qubits in closed form

Two qubit states $\rho_1=\frac12(I+\vec r_1\cdot\hat{\vec\sigma})$ and $\rho_2=\frac12(I+\vec r_2\cdot\hat{\vec\sigma})$ have Bloch vectors of lengths $r_1,r_2\le1$ at an angle $\theta$. Uhlmann's fidelity is defined through nested matrix square roots; does it reduce to a formula in the Bloch vectors alone?

$$
F(\rho_1,\rho_2)=\left(\operatorname{Tr}\sqrt{\sqrt{\rho_1}\,\rho_2\sqrt{\rho_1}}\right)^2\;\overset{?}{=}\;\frac12\left(1+\vec r_1\cdot\vec r_2+\sqrt{(1-r_1^2)(1-r_2^2)}\right).
$$

$F$ is unchanged when both states are rotated together, so $\vec r_1=r_1\hat z$ and $\vec r_2=r_2(\sin\theta,0,\cos\theta)$ cover every pair.

The definition, square roots included, is compared with the formula for general $r_1$, $r_2$, $\theta$; the figure draws the formula against $\theta$ and, as markers, the fidelity of random pairs of states with the same lengths and angle, each pair turned by a random rotation:

```wl
uhlBloch[r_] := (IdentityMatrix[2] + r . PauliMatrix[{1, 2, 3}])/2;
uhlDefinition[r1_, r2_] := With[{s = MatrixPower[uhlBloch[r1], 1/2]}, Tr[MatrixPower[s . uhlBloch[r2] . s, 1/2]]^2];
uhlFormula[r1_, r2_] := (1 + r1 . r2 + Sqrt[(1 - r1 . r1) (1 - r2 . r2)])/2;
uhlPair[l1_, l2_, θ_] := {{0, 0, l1}, l2 {Sin[θ], 0, Cos[θ]}};
uhlIdentity = FullSimplify[uhlDefinition @@ uhlPair[l1, l2, θ] == uhlFormula @@ uhlPair[l1, l2, θ], 0 <= l1 <= 1 && 0 <= l2 <= 1 && 0 <= θ <= π];
uhlRandom[l1_, l2_, θ_] := With[{rot = RotationMatrix[RandomReal[{0, 2 π}], RandomPoint[Sphere[]]]}, QuantumSimilarity[##, "Fidelity"]^2 & @@ (QuantumState["BlochVector"[rot . #]] & /@ uhlPair[l1, l2, θ])];
uhlPanel[l1_] := Show[
   Plot[Evaluate[uhlFormula @@ uhlPair[l1, #, θ] & /@ {0, 0.5, 1}], {θ, 0, π}, PlotRange -> All,
    PlotLegends -> (Row[{Subscript["r", 2], " = ", #}] & /@ {0, 0.5, 1}), PlotStyle -> {Automatic, Automatic, Dashed}],
   BlockRandom[SeedRandom[5]; ListPlot[Table[{θ, uhlRandom[l1, #, θ]}, {θ, 0, π, π/8}] & /@ {0, 0.5, 1}, PlotMarkers -> {"\[EmptyCircle]", 14}]],
   PlotRange -> {{0, π}, {-0.02, 1.02}}, Axes -> False, Frame -> True, FrameLabel -> {"angle θ between the Bloch vectors", "F"},
   FrameTicks -> {{Automatic, None}, {Table[{x, x}, {x, 0, π, π/4}], None}}, PlotLabel -> Row[{Subscript["r", 1], " = ", l1}], ImageSize -> 300];
uhlPanels = Map[uhlPanel, {{0, 0.5}, {0.9, 1}}, {2}];
Labeled[Legended[Grid[Map[First, uhlPanels, {2}]], legendBelow[Last[uhlPanels[[1, 1]]]]],
  Style[Row[{"definition = formula for all ", Subscript["r", 1], ", ", Subscript["r", 2], ", θ:  ", uhlIdentity}], 13, FontFamily -> "Helvetica"], Top]
```

The nested square roots collapse exactly: the definition equals the formula for every pair of lengths and every angle, and the randomly rotated pairs fall on the curves. $F$ reaches zero, at $\theta=\pi$, only when both states are pure; any mixedness keeps opposite Bloch vectors from being perfectly distinguishable. The maximally mixed state ($r_1=0$) has the same fidelity with every state of a given length $r_2$, whatever its direction.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Two qutrits entangled with a positive partial transpose

Five orthonormal product states of two qutrits, the Tiles basis, leave a four-dimensional subspace, and $\rho$ is the normalized projector onto it; $\rho_p=(1-p)\,\rho+p\,I/9$ adds white noise of weight $p$. Its partial transpose has no negative eigenvalue, so the Peres test is silent. Is $\rho$ nevertheless entangled?

With qutrit states $|0\rangle,|1\rangle,|2\rangle$, the Tiles states and the state are

$$
|0\rangle|0{-}1\rangle,\ \ |2\rangle|1{-}2\rangle,\ \ |0{-}1\rangle|2\rangle,\ \ |1{-}2\rangle|0\rangle,\ \ |0{+}1{+}2\rangle|0{+}1{+}2\rangle,\qquad \rho=\frac14\left(I-\sum_{k=1}^{5}|\psi_k\rangle\langle\psi_k|\right),
$$

with $|i{\pm}j\rangle$ normalized. A separable $\rho$ would be a mixture of product states in its range, that is, product states orthogonal to all five $|\psi_k\rangle$. The realignment test $\|R(\rho)\|_1>1$, with $R(\rho)_{ij,kl}=\rho_{ik,jl}$, is a second, independent proof of entanglement.

The search is for a product vector $|a\rangle|b\rangle$ with complex amplitudes, $|a\rangle,|b\rangle\neq0$, orthogonal to all five; the smallest eigenvalue of $\rho^{T_B}$ is exact, and the figure plots the realignment value $\|R(\rho_p)\|_1-1$ against $p$, marking where it crosses zero:

```wl
tilesStates = With[{e = IdentityMatrix[3], u = {1, 1, 1}}, Normalize[Flatten[KroneckerProduct @@ #]] & /@ {{e[[1]], e[[1]] - e[[2]]}, {e[[3]], e[[2]] - e[[3]]}, {e[[1]] - e[[2]], e[[3]]}, {e[[2]] - e[[3]], e[[1]]}, {u, u}}];
tilesRho = (IdentityMatrix[9] - Total[KroneckerProduct[#, #] & /@ tilesStates])/4;
tilesNoisy[p_] := (1 - p) tilesRho + p IdentityMatrix[9]/9;
tilesProductQ = With[{a = Array[tilesA, 3], b = Array[tilesB, 3]},
   Reduce[And @@ Thread[tilesStates . Flatten[KroneckerProduct[a, b]] == 0] && Or @@ Thread[a != 0] && Or @@ Thread[b != 0], Join[a, b]]];
tilesRegroup[r_, perm_] := ArrayReshape[Transpose[ArrayReshape[r, {3, 3, 3, 3}], perm], {9, 9}];
tilesMinPT = Min[QuantumPartialTranspose[QuantumState[tilesRho, {3, 3}], {2}]["Eigenvalues"]];
tilesRealign[p_?NumericQ] := Total[SingularValueList[N[tilesRegroup[tilesNoisy[p], {1, 3, 2, 4}]], Tolerance -> 0]] - 1;
tilesPStar = \[FormalP] /. FindRoot[tilesRealign[\[FormalP]] == 0, {\[FormalP], 0.1}];
Labeled[Plot[tilesRealign[p], {p, 0, 0.2}, PlotRange -> All, Frame -> True, GridLines -> {{tilesPStar}, {0}}, GridLinesStyle -> Dashed,
   FrameLabel -> {"noise weight p", Row[{"\[LeftDoubleBracketingBar]", "R(", Subscript["\[Rho]", "p"], ")", "\[RightDoubleBracketingBar]", Subscript["", 1], " - 1"}]}, ImageSize -> 420],
  Style[Column[{Row[{"product vector orthogonal to all five Tiles states exists:  ", tilesProductQ}], Row[{"smallest eigenvalue of ", Superscript["\[Rho]", Subscript["T", "B"]], ":  ", tilesMinPT}]}, Alignment -> Center], 13, FontFamily -> "Helvetica"], Top]
```

No product vector is orthogonal to the Tiles states, so the range of $\rho$ contains no product state and $\rho$ is entangled, although its partial transpose has no negative eigenvalue. Realignment sees the entanglement from $p=0$ up to the marked noise weight and is silent beyond it.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

## Theorems by quantifier elimination

The examples in this section are theorems rather than simulations. Each states a claim for every state, measurement or parameter in a range: the input that maximizes the coherent information of amplitude damping, the data-processing inequality, the Helstrom bound on telling two states apart, the Robertson-Schrödinger uncertainty relation, an entropic uncertainty relation, the absence of bound entanglement for two qubits, the Werner threshold in every dimension, and the error bound of a circuit's arithmetic. QF supplies the states and channels as exact formulas, and WL decides the statement with quantifier elimination (Reduce and Resolve over the reals), which returns either a proof that it holds everywhere or the exact region where it fails.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Coherent information of amplitude damping, maximized over the input

A qubit holds $\rho_p=(1-p)|0\rangle\langle0|+p\,|1\rangle\langle1|$, with $|1\rangle$ excited, and a reference qubit $R$ purifies it. Only the qubit crosses an amplitude-damping channel, which drops $|1\rangle$ to $|0\rangle$ with probability $\gamma$. Which input population $p$ carries the most quantum information across?

The channel and the coherent information, in bits, are

$$
\mathcal N_\gamma(\rho)=\hat K_0\rho \hat K_0^\dagger+\hat K_1\rho \hat K_1^\dagger,\quad \hat K_0=\begin{pmatrix}1&0\\0&\sqrt{1-\gamma}\end{pmatrix},\quad \hat K_1=\begin{pmatrix}0&\sqrt\gamma\\0&0\end{pmatrix},\qquad I_c=S(B)-S(RB),
$$

with $B$ the channel output and $S$ the von Neumann entropy. The channel commutes with phase rotations about $z$, and for $\gamma\le1/2$ it is degradable, so $I_c$ is concave in the input and a diagonal input is optimal: maximizing over $p$ maximizes over every input.

$I_c$ for general $p$ and $\gamma$ is compared with the binary-entropy form $h_2((1-\gamma)p)-h_2(\gamma p)$; the best input at each $\gamma<1/2$ is a dot:

```wl
icAD = QuantityMagnitude @ Simplify[With[{out = QuantumChannel["AmplitudeDamping"[γ], {1}][QuantumState[DiagonalMatrix[{1 - p, p}]]["Purify"]]},
     QuantumPartialTrace[out, {2}]["VonNeumannEntropy"] - out["VonNeumannEntropy"]], 0 < p < 1 && 0 < γ < 1];
h2AD[x_] := -x Log2[x] - (1 - x) Log2[1 - x];
icClosedQ = Simplify[icAD - (h2AD[(1 - γ) p] - h2AD[γ p]), 0 < p < 1 && 0 < γ < 1] === 0;
γsAD = {1/10, 1/4, 1/3, 1/2, 3/4};
belowHalfAD = Reduce[(D[h2AD[(1 - γ) p] - h2AD[γ p], p] /. p -> 1/2) >= 0 && 0 < γ < 1/2, γ, Reals];
bestAD = Through[{ArgMax, MaxValue}[{icAD /. γ -> #, 0 <= p <= 1}, p]] & /@ Select[γsAD, # < 1/2 &];
Show[Plot[Evaluate[icAD /. γ -> # & /@ γsAD], {p, 0, 1}, PlotRange -> All, PlotLegends -> (Row[{"γ = ", #}] & /@ γsAD)],
  ListPlot[List /@ N[bestAD], PlotMarkers -> {Automatic, 10}],
  PlotRange -> All, Frame -> True, FrameLabel -> {"p", Row[{Subscript["I", "c"], " (bits)"}]},
  PlotLabel -> Column[{Row[{Subscript["I", "c"], " = ", Subscript["h", 2], "((1-γ)p) - ", Subscript["h", 2], "(γp):  ", icClosedQ}],
    Row[{"slope at p = 1/2 ≥ 0 for some γ < 1/2:  ", belowHalfAD}]}, Alignment -> Center], ImageSize -> 420]
```

The output keeps the population $(1-\gamma)p$ and the environment receives $\gamma p$. Below $\gamma=1/2$ the slope at $p=1/2$ is negative for every $\gamma$, so the best input has $p<1/2$, fewer excitations than the maximally mixed state. At $\gamma=1/2$, $I_c$ vanishes for every input, and at $\gamma=3/4$ no input gives a positive $I_c$: the environment then gets the larger share.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Data-processing inequality under named channels

Two qubit states $\rho$ and $\sigma$ have Bloch vectors of length $3/5$ and $4/5$ at an angle $\theta$, so they do not commute. Both pass through the same channel at noise strength $p$. Can any $p$ make one of these pairs easier to tell apart?

Their distinguishability is the relative entropy $S(\rho\|\sigma)=\operatorname{Tr}\rho\,(\log_2\rho-\log_2\sigma)$, and the data-processing inequality says $S(\mathcal N_p(\rho)\|\mathcal N_p(\sigma))\le S(\rho\|\sigma)$ for every channel $\mathcal N_p(\rho)=\sum_k \hat K_k\rho \hat K_k^\dagger$. The four channels have Kraus operators

$$
\text{depolarizing: }\sqrt{1-\frac{3p}{4}}\,I,\ \frac{\sqrt p}{2}X,\ \frac{\sqrt p}{2}Y,\ \frac{\sqrt p}{2}Z;\qquad \text{bit flip: }\sqrt{1-p}\,I,\ \sqrt p\,X;\qquad \text{phase flip: }\sqrt{1-p}\,I,\ \sqrt p\,Z;\qquad \text{phase damping: }\begin{pmatrix}1&0\\0&\sqrt{1-p}\end{pmatrix},\ \begin{pmatrix}0&0\\0&\sqrt p\end{pmatrix}.
$$

Bit flip and phase flip mix the identity with a unitary $\hat U$, so joint convexity gives $S(\mathcal N_p(\rho)\|\mathcal N_p(\sigma))\le(1-p)\,S(\rho\|\sigma)+p\,S(\hat U\rho \hat U^\dagger\|\hat U\sigma \hat U^\dagger)=S(\rho\|\sigma)$ for every $p$.

The processed relative entropy is a closed form in $p$, with $\rho$ along $z$ and $\sigma$ in the $xz$ plane, and all of $0<p<1$ is searched exactly for a depolarizing or phase-damping value above $S(\rho\|\sigma)$ (dashed):

```wl
relEnt[a_, b_] := Simplify[QuantityMagnitude @ QuantumDistance[a, b, "RelativeEntropy"], 0 < p < 1];
channelsDPI = {"Depolarizing", "BitFlip", "PhaseFlip", "PhaseDamping"};
panelDPI[θ_] := With[{pair = QuantumState["BlochVector"[#]] & /@ {{0, 0, 3/5}, 4/5 {Sin[θ], 0, Cos[θ]}}},
   With[{before = relEnt @@ pair, after = relEnt @@ (QuantumChannel[#[p]] /@ pair) & /@ channelsDPI},
    Plot[Evaluate[after], {p, 0, 1}, PlotRange -> {0, All}, PlotLegends -> channelsDPI, GridLines -> {None, {before}}, GridLinesStyle -> Directive[Thick, Dashed],
     Frame -> True, FrameLabel -> {"p", "S(\[ScriptCapitalN](ρ)||\[ScriptCapitalN](σ)) (bits)"}, ImageSize -> 300,
     PlotLabel -> Row[{"θ = ", θ, ",   Reduce, p raising S: ", Or @@ (Reduce[# > before && 0 < p < 1, p, Reals] & /@ after[[{1, 4}]])}]]]];
panelsDPI = panelDPI /@ {Pi/3, Pi/2, 2 Pi/3};
Legended[Row[First /@ panelsDPI], legendBelow[Last[First[panelsDPI]]]]
```

No noise strength raises the relative entropy, for any $p$, not only the points drawn. Depolarizing noise only lowers it, down to zero at $p=1$ where both states become the maximally mixed state; phase damping only lowers it too. Bit flip and phase flip become the unitaries $X$ and $Z$ at $p=1$, so their curves climb back exactly to the dashed line there.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Two qubits have no bound entanglement

A bound-entangled state is entangled, yet its partial transpose $\rho^{T_B}$ is still positive, so no local protocol can distill a Bell pair from it. Can a two-qubit state be bound entangled?

Write every two-qubit state as $\rho=\sum_{i,j=0}^{3}c_{ij}\,\hat\sigma_i\otimes\hat\sigma_j$ with 16 real symbols $c_{ij}$. Wootters' concurrence $C=\max(0,\lambda_1-\lambda_2-\lambda_3-\lambda_4)$ vanishes exactly on separable states, where $\lambda_1\ge\dots\ge\lambda_4$ are the square roots of the eigenvalues of $R=\rho\,(\hat\sigma_y\otimes\hat\sigma_y)\,\rho^*(\hat\sigma_y\otimes\hat\sigma_y)$. Since $\sum_k\lambda_k^2=\operatorname{Tr}R$, $\sum_k\lambda_k^4=\operatorname{Tr}R^2$ and $\prod_k\lambda_k=\det\rho$, the claim is

$$
16\det\rho^{T_B}=(\operatorname{Tr}R)^2-2\operatorname{Tr}R^2+8\det\rho=\prod_{k=1}^{4}\left(2\lambda_k-\sum_j\lambda_j\right),
$$

and a nonnegative product forces $\lambda_1\le\lambda_2+\lambda_3+\lambda_4$, that is $C=0$.

The first equality is tested for general $c_{ij}$, all 16 of them, and the second for general $\lambda_k$; the second statement is decided over every ordered quadruple $\lambda_1\ge\lambda_2\ge\lambda_3\ge\lambda_4\ge0$, and the figure draws, in units of $\lambda_1$, where $C>0$ and where the product is nonnegative:

```wl
paulis2q = Flatten[Outer[KroneckerProduct, #, #, 1] &[PauliMatrix[{0, 1, 2, 3}]], 1];
yyPPT = KroneckerProduct[PauliMatrix[2], PauliMatrix[2]];
ρ2q = Array[c, 16] . paulis2q;
r2q = ρ2q . yyPPT . ComplexExpand[Conjugate[ρ2q]] . yyPPT;
detTB = Det[Normal @ QuantumPartialTranspose[QuantumState[ρ2q, 2], {2}]["DensityMatrix"]];
λsPPT = Array[l, 4];
identityQ = Expand[16 detTB - (Tr[r2q]^2 - 2 Tr[r2q . r2q] + 8 Det[ρ2q])] === 0 &&
   Expand[Times @@ (2 λsPPT - Total[λsPPT]) - (Total[λsPPT^2]^2 - 2 Total[λsPPT^4] + 8 Times @@ λsPPT)] === 0;
noBoundQ = With[{λ = λsPPT}, Resolve[ForAll[λ, GreaterEqual @@ Append[λ, 0] && Times @@ (2 λ - Total[λ]) >= 0, First[λ] - Total[Rest[λ]] <= 0], Reals]];
panelPPT[l4_] := RegionPlot[{v <= u && 1 - u - v - l4 > 0, v <= u && Times @@ (2 {1, u, v, l4} - (1 + u + v + l4)) >= 0}, {u, l4, 1}, {v, l4, 1}, PlotPoints -> 60, PlotLegends -> {"C > 0", Row[{"16 det ", Superscript["ρ", Subscript["T", "B"]], " ≥ 0"}]},
   Frame -> True, FrameLabel -> {Row[{Subscript["λ", 2], "/", Subscript["λ", 1]}], Row[{Subscript["λ", 3], "/", Subscript["λ", 1]}]},
   PlotLabel -> Row[{Subscript["λ", 4], "/", Subscript["λ", 1], " = ", l4}], ImageSize -> 260];
panelsPPT = panelPPT /@ {0, 1/10, 1/5};
Labeled[Legended[PlotGrid[{First /@ panelsPPT}, ImageSize -> 780], legendBelow[Last[First[panelsPPT]]]], Style[Row[{"both identities: ", identityQ, ",   Resolve: ", noBoundQ}], 13, FontFamily -> "Helvetica"], Top]
```

The two regions never overlap and together fill the ordered triangle $\lambda_3\le\lambda_2$ of every panel: wherever the determinant of the partial transpose is nonnegative, the concurrence is zero, and this is proved for every quadruple, not just the slices drawn. A positive partial transpose has a nonnegative determinant, so it forces $C=0$, which is separability. A two-qubit state is either separable or has a negative partial transpose, and every two-qubit state with a negative partial transpose can be distilled (Horodecki 1997), so nothing is left to be bound.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Robertson-Schrödinger slack for every qubit state and observable pair

Two observables $\hat A=\vec a\cdot\hat{\vec\sigma}$ and $\hat B=\vec b\cdot\hat{\vec\sigma}$ act on a qubit $\rho=\frac12(I+\vec r\cdot\hat{\vec\sigma})$ with $|\vec r|\le1$; a multiple of the identity added to either drops out of every term below, so these are all qubit observables. How far above the bound does each state sit?

With $\langle\hat O\rangle=\operatorname{Tr}\hat O\rho$ and $\sigma_O^2=\langle\hat O^2\rangle-\langle\hat O\rangle^2$, the Robertson-Schrödinger relation is

$$
\sigma_A^2\,\sigma_B^2\;\ge\;\left(\frac12\langle\{\hat A,\hat B\}\rangle-\langle\hat A\rangle\langle\hat B\rangle\right)^2+\left(\frac1{2i}\langle[\hat A,\hat B]\rangle\right)^2 .
$$

Both sides, for all nine parameters general, give a slack (left minus right) that factors; the figure puts unit $\vec a$ on $z$, unit $\vec b$ at angle $\gamma$, and $\vec r$ at angle $\beta$ in that plane (left side solid, right side dashed with dots):

```wl
{rvRS, avRS, bvRS} = {{r1, r2, r3}, {a1, a2, a3}, {b1, b2, b3}};
{lhsRS, rhsRS} = With[{σv = PauliMatrix[{1, 2, 3}]}, {ρq = (IdentityMatrix[2] + rvRS . σv)/2, opA = avRS . σv, opB = bvRS . σv}, {ev = Tr[# . ρq] &},
   Expand[{(ev[opA . opA] - ev[opA]^2) (ev[opB . opB] - ev[opB]^2),
      (ev[(opA . opB + opB . opA)/2] - ev[opA] ev[opB])^2 + (ev[opA . opB - opB . opA]/(2 I))^2}]];
factorsQ = Expand[lhsRS - rhsRS - Total[Cross[avRS, bvRS]^2] (1 - rvRS . rvRS)] === 0;
rLengthsRS = {0, 1/2, 1};
panelRS[γ_] := With[{sides = {lhsRS, rhsRS} /. {a1 -> 0, a2 -> 0, a3 -> 1, b1 -> Sin[γ], b2 -> 0, b3 -> Cos[γ]}},
   With[{curves = Table[sides /. {r1 -> ρr Sin[β], r2 -> 0, r3 -> ρr Cos[β]}, {ρr, rLengthsRS}]},
    Show[Plot[Evaluate[curves[[All, 1]]], {β, 0, 2 Pi}, PlotRange -> All, PlotLegends -> (Row[{"|r| = ", #}] & /@ rLengthsRS)],
     Plot[Evaluate[curves[[All, 2]]], {β, 0, 2 Pi}, PlotRange -> All, PlotStyle -> Dashed, Mesh -> 16, MeshStyle -> PointSize[0.018]],
     PlotRange -> {-0.02, 1.02}, Frame -> True, FrameLabel -> {"β", Row[{Superscript[Subscript["σ", "A"], 2], Superscript[Subscript["σ", "B"], 2], " (solid),  right side (dashed)"}]}, PlotLabel -> Row[{"γ = ", γ}], ImageSize -> 300]]];
panelsRS = panelRS /@ {Pi/6, Pi/3, Pi/2};
Labeled[Legended[Row[First /@ panelsRS], legendBelow[Last[First[panelsRS]]]], Style[Row[{"slack = |a×b|²(1 \[Minus] |r|²): ", factorsQ}], 13, FontFamily -> "Helvetica"], Top]
```

For $|\vec r|>0$ both sides swing as the state turns, but the gap between them does not move: it depends on the state only through its mixedness $1-|\vec r|^2$ and on the observables only through how far they are from commuting. That slack is never negative, so no state and no pair of observables violates the relation, and it closes for every pure state.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The Helstrom bound, minimized over every measurement

One of two qubit states arrives, $\rho_1$ with prior $p$ or $\rho_2$ with prior $1-p$; their Bloch vectors have equal length $r$ and meet at angle $\theta$. One two-outcome measurement $\{\hat E_1,\hat E_2\}$ must name it, with $\hat E_2$ meaning "it was $\rho_2$". What is the smallest possible error?

$$
P_\mathrm{err}=p\operatorname{Tr}\rho_1\hat E_2+(1-p)\operatorname{Tr}\rho_2\hat E_1=(1-p)+\operatorname{Tr}\Lambda \hat E_2,\qquad \Lambda=p\rho_1-(1-p)\rho_2,\qquad \hat E_1=I-\hat E_2,\quad 0\le \hat E_2\le I .
$$

A unitary maps the set of effects to itself, so in the eigenbasis of $\Lambda=\mathrm{diag}(l_1,l_2)$ the most general effect is $\hat E_2=\begin{pmatrix}a&b+ic\\b-ic&e\end{pmatrix}$ with $\hat E_2\ge0$ and $I-\hat E_2\ge0$.

Every $k$ with $\operatorname{Tr}\Lambda \hat E_2\ge k$ for all such effects is found exactly, giving the lowest error $(1-p)+\max k$ (dashed, thinner for larger $\theta$), against the projective $\hat E_2=\frac12(I+\hat m\cdot\hat{\vec\sigma})$ with $\hat m$ at angle $\phi$ from $\rho_1$'s Bloch vector in their plane (solid):

```wl
helstromK = Reduce[ForAll[{ea, eb, ec, ee}, 0 <= ea <= 1 && 0 <= ee <= 1 && ea ee >= eb^2 + ec^2 && (1 - ea) (1 - ee) >= eb^2 + ec^2,
    Tr[DiagonalMatrix[{l1, l2}] . {{ea, eb + I ec}, {eb - I ec, ee}}] >= k], k, Reals];
blochRho[v_] := (IdentityMatrix[2] + v . PauliMatrix[{1, 2, 3}])/2;
θsHel = {Pi/4, Pi/2, Pi};
panelHel[r_, pr_] := With[{ρ1 = blochRho[{0, 0, r}], ρ2s = blochRho[r {Sin[#], 0, Cos[#]}] & /@ θsHel, e2 = blochRho[{Sin[φ], 0, Cos[φ]}]},
   Show[Plot[Evaluate[pr Tr[ρ1 . e2] + (1 - pr) Tr[# . (IdentityMatrix[2] - e2)] & /@ ρ2s], {φ, 0, 2 Pi}, PlotRange -> All, PlotLegends -> (Row[{"θ = ", #}] & /@ θsHel)],
    Plot[Evaluate[(1 - pr) + MaxValue[{k, helstromK /. Thread[{l1, l2} -> Eigenvalues[pr ρ1 - (1 - pr) #]]}, k] & /@ ρ2s], {φ, 0, 2 Pi}, PlotStyle -> (Directive[Dashed, AbsoluteThickness[#]] & /@ {4, 2.5, 1})],
    PlotRange -> {0, 1}, Axes -> False, Frame -> True, FrameLabel -> {"φ", Subscript["P", "err"]}, PlotLabel -> Row[{"r = ", r, ",   p = ", pr}], ImageSize -> 280]];
panelsHel = Outer[panelHel, {1, 1/2}, {1/2, 3/4, 9/10}];
Labeled[Legended[Grid[Map[First, panelsHel, {2}]], legendBelow[Last[panelsHel[[1, 1]]]]], Style[Row[{"Reduce: ", TraditionalForm[helstromK /. {l1 -> Subscript["l", 1], l2 -> Subscript["l", 2]}]}], 13, FontFamily -> "Helvetica"], Top]
```

The largest $k$ is the sum of the negative eigenvalues of $\Lambda$, so with $\operatorname{Tr}\Lambda=2p-1$ the lowest error is the Helstrom bound $\frac12(1-\|\Lambda\|_1)$. When $\Lambda$ has one negative and one nonnegative eigenvalue, the best rank-one projector touches the bound; when both are negative, which needs $p<1/2$, the optimum is $\hat E_2=I$ (always guess $\rho_2$). For mixed states with a strong prior $\Lambda$ has no negative eigenvalue, the optimum is $\hat E_2=0$ (always guess $\rho_1$), and a rank-one projector reaches it only when $\Lambda$ has a zero eigenvalue.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The Werner-state entanglement threshold in every dimension

Two qudits of dimension $d$ share a Werner state: weight $p$ on the symmetric subspace and $1-p$ on the antisymmetric one, each spread evenly. At which $p$ does its partial transpose turn negative in each dimension $d$?

With $\hat F$ the swap of the two qudits,

$$
\rho_W(p)=\frac{p}{d_s}\,\hat\Pi_s+\frac{1-p}{d_a}\,\hat\Pi_a,\qquad \hat\Pi_{s,a}=\frac{I\pm \hat F}{2},\qquad d_{s,a}=\frac{d(d\pm1)}{2},
$$

so for $d=2$, $\hat\Pi_a$ is the singlet projector. A negative eigenvalue of the partial transpose $\rho_W^{T_B}$ proves the state entangled. Writing $\rho_W=\alpha I+\beta \hat F$ and using $\hat F^{T_B}=d\,|\Phi^+\rangle\langle\Phi^+|$, the eigenvalues of $\rho_W^{T_B}$ are $\alpha$ and $\alpha+d\beta$ in every dimension.

The region where $\alpha+d\beta<0$ is found for general $d\ge2$ and checked against the partial-transpose eigenvalues at $d=2,3,4$; the eigenvalue that can turn negative is drawn, with the entangled range shaded:

```wl
ptEigenW = AssociationMap[Union @ Simplify @ QuantumPartialTranspose[QuantumState["Werner"[p, #]], {2}]["Eigenvalues"] &, {2, 3, 4}];
{entangledW, tiedW, lowFormW} = With[{α = p/(d (d + 1)) + (1 - p)/(d (d - 1)), β = p/(d (d + 1)) - (1 - p)/(d (d - 1))},
   {Reduce[α + d β < 0 && 0 <= p <= 1 && d >= 2, p, Reals],
    AllTrue[Keys[ptEigenW], Simplify[SortBy[{α, α + d β} /. d -> #, # /. p -> 0 &] - SortBy[ptEigenW[#], # /. p -> 0 &]] === {0, 0} &], Factor[α + d β]}];
ptLowW = First[SortBy[#, # /. p -> 0 &]] & /@ Values[ptEigenW];
Plot[Evaluate[ptLowW], {p, 0, 1}, PlotLegends -> (Row[{"d = ", #}] & /@ Keys[ptEigenW]), PlotRange -> {{0, 1}, {-0.55, 0.55}},
  Prolog -> {Opacity[0.12], ColorData[97][4], Rectangle[{0, -1}, {1/2, 1}]}, Epilog -> Text[Style["entangled", 14, ColorData[97][4]], {0.25, 0.35}],
  Frame -> True, FrameLabel -> {"p", Row[{"eigenvalue α + dβ of ", Superscript["ρ", Subscript["T", "B"]]}]},
  PlotLabel -> Column[{Row[{"α + dβ = ", TraditionalForm[lowFormW]}],
     If[tiedW, Row[{"negative for ", TraditionalForm[entangledW]}], "QF eigenvalues differ from α + dβ"]}, Alignment -> Center], ImageSize -> 420]
```

In every dimension the same eigenvalue crosses zero at the same weight, so the threshold does not depend on $d$. Below it the state is entangled. For Werner states a positive partial transpose means separable in every $d$ (Werner 1989), so $p<1/2$ is exactly the entangled range for all $d$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Entropic uncertainty for a qubit in two mutually unbiased bases

A qubit with Bloch vector $(x,y,z)$, $x^2+y^2+z^2\le1$, is measured in the $X$ basis or in the $Z$ basis. The two bases are mutually unbiased: every overlap $|\langle\pm|0\rangle|^2$, $|\langle\pm|1\rangle|^2$ is $1/2$. Can any state be sharp in both?

The Maassen-Uffink relation bounds the Shannon entropies of the two outcome distributions for every state by the largest overlap $c^2=1/2$:

$$
H(X)+H(Z)\;\ge\;-\log_2c^2=1\ \text{bit},\qquad H(X)=h(x),\quad H(Z)=h(z),\quad h(u)=-\frac{1+u}{2}\log_2\frac{1+u}{2}-\frac{1-u}{2}\log_2\frac{1-u}{2}.
$$

Since $h(u)\ge1-u^2$ on $[-1,1]$ (both sides are $0$ at $u=\pm1$), $H(X)+H(Z)\ge2-x^2-z^2\ge1$.

Both $h(u)<1-u^2$ and $h(u)=1-u^2$ are decided exactly on $-1<u<1$, and the figure draws $H(X)+H(Z)$ over every $(x,z)$ a state can have, with the four states on the bound marked:

```wl
hMU[u_] := -(1 + u)/2 Log2[(1 + u)/2] - (1 - u)/2 Log2[(1 - u)/2];
stepMU = Reduce[hMU[u] < 1 - u^2 && -1 < u < 1, u, Reals];
eqMU = Reduce[hMU[u] == 1 - u^2 && -1 < u < 1, u, Reals];
Show[ContourPlot[hMU[u] + hMU[w], {u, w} ∈ Disk[], Contours -> Range[1.1, 1.9, 0.1], PlotLegends -> Automatic],
  ListPlot[{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}, PlotStyle -> PointSize[0.025]],
  Frame -> True, FrameLabel -> {"x", "z"}, PlotRange -> {{-1.05, 1.05}, {-1.05, 1.05}},
  PlotLabel -> Column[{"H(X) + H(Z) in bits", Row[{"on -1 < u < 1:   h(u) < 1 - ", Superscript["u", 2], ": ", stepMU, ";   h(u) = 1 - ", Superscript["u", 2], ": ", eqMU}]}, Alignment -> Center], ImageSize -> 420]
```

The sum never drops below one bit. Equality needs $x^2+z^2=1$ and $x,z\in\{0,\pm1\}$, which are the four marked eigenstates of $X$ and $Z$: a state sharp in one basis is completely uncertain in the other. Every mixed state, and every state with $y\ne0$, has $x^2+z^2<1$ and sits strictly above the bound.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A $1/\sqrt{x}$ phase oracle: its gate error proved for every input

A phase oracle $|x\rangle\mapsto e^{2\pi i/\sqrt x}|x\rangle$ is built from fixed-point arithmetic. It writes $x=4^km$ with $1\le m<4$, looks up a quadratic for the interval holding $m$ ($3\cdot2^r$ intervals), and evaluates it in $w$-bit registers that round after each step. How far is the built gate $U$ from the ideal gate $V$, for every input and every rounding? WL proves $\|U-V\|\le2\pi\epsilon$, a bound that holds for every state the oracle acts on.

The circuit, and the six quadratics for $r=1$, $w=8$:

```wl
intervalsCert[r_, w_] := With[{h = 2^-r, e = 2^-(w + 1), nodes = 2^-r (1 - Cos[Pi (2 Range[3] - 1)/6])/2, ts = Subdivide[0., 2.^-r, 200]}, Table[
     With[{cs = Round[2^w CoefficientList[InterpolatingPolynomial[Transpose[{nodes, N[1/Sqrt[a + nodes], 30]}], \[FormalT]], \[FormalT]]]/2^w},
      With[{horner = Function[{t, d1, d2}, (cs[[3]] t + cs[[2]] + d1) t + cs[[1]] + d2], corners = Tuples[{-e, e}, 2]},
       With[{eta = Ceiling[1.02 2^40 Max[Abs[Sqrt[a + ts] # - 1] & /@ (horner[ts, ##] & @@@ corners)]]/2^40},
        <|"a" -> a, "h" -> h, "poly" -> cs . \[FormalT]^Range[0, 2], "horner" -> horner, "corners" -> corners, "eta" -> eta,
         "proof" -> Resolve[ForAll[{\[FormalT], \[FormalD], \[FormalE]}, 0 <= \[FormalT] <= h && Abs[\[FormalD]] <= e && Abs[\[FormalE]] <= e,
            horner[\[FormalT], \[FormalD], \[FormalE]] > 0 && (1 - eta)^2 <= (a + \[FormalT]) horner[\[FormalT], \[FormalD], \[FormalE]]^2 <= (1 + eta)^2], Reals]|>]]], {a, 1, 4 - h, h}]];
worstCase[iv_, m_] := Max[Function[c, Abs[Sqrt[m] iv["horner"][m - iv["a"], c[[1]], c[[2]]] - 1]] /@ iv["corners"]];
lookupLabel = Style[Column[{Row[{"j \[RightArrow] ", Subscript["c", 0], ", ", Subscript["c", 1], ", ", Subscript["c", 2]}], Row[{"j: 1 of 3\[CenterDot]", Superscript[2, "r"], " pieces"}]}, Alignment -> Center], Black];
lookupStripes = LinearGradientFilling[Flatten[Table[{(j - 1)/6 -> Lighter[ColorData[97][j], 0.25], j/6 -> Lighter[ColorData[97][j], 0.25]}, {j, 6}]], Bottom];
blk[label_, wires_] := QuantumOperator[IdentityMatrix[2^Length[wires]], wires, "Label" -> label];
phaseSteps = QuantumCircuitOperator[{
    blk[Row[{"x = ", Superscript[4, "k"], " m"}], {1, 2}],
    blk[lookupLabel, {1, 3}],
    blk[Row[{"y = ", Subscript["c", 0], " + ", Subscript["c", 1], " t + ", Subscript["c", 2], " ", Superscript["t", 2]}], {1, 3, 4}],
    blk[Row[{Superscript[2, "\[Minus]k"], " y"}], {2, 4}],
    blk[Superscript["e", Row[{"2\[Pi]i y"}]], {4}],
    blk["undo", {1, 2, 3, 4}]}];
phaseKey = Style[Grid[{
     {Row[{"x = ", Superscript[4, "k"], " m"}], Row[{"scale x into [1, 4)"}]},
     {Row[{"j \[RightArrow] ", Subscript["c", 0], ", ", Subscript["c", 1], ", ", Subscript["c", 2]}], Row[{"look up the quadratic for the interval holding m"}]},
     {Row[{"y = ", Subscript["c", 0], " + ", Subscript["c", 1], " t + ", Subscript["c", 2], " ", Superscript["t", 2]}], Row[{"evaluate it in w‐bit fixed point, rounding each step"}]},
     {Row[{Superscript[2, "\[Minus]k"], " y"}], Row[{"shift back, so y \[TildeTilde] 1/", Sqrt["x"]}]},
     {Superscript["e", Row[{"2\[Pi]i y"}]], Row[{"write y into the phase, one controlled phase gate per bit"}]},
     {"undo", Row[{"run the arithmetic backwards to clear the work registers"}]}}, Alignment -> {Left, Top}, Spacings -> {1.5, 0.6}, ItemSize -> {{Automatic, 30}}], 12, FontFamily -> "Helvetica", LineIndent -> 0];
phaseCircuit = Column[{phaseSteps["Diagram", "ShowConnectors" -> True, "GateBackgroundStyle" -> {lookupLabel -> lookupStripes}, "WireLabels" -> {"|x\[RightAngleBracket]", "k", Column[{Row[{Subscript["c", 0], ", ", Subscript["c", 1], ", ", Subscript["c", 2]}], "w bits each"}, Alignment -> Right], "y"}, ImageSize -> 400], phaseKey}, Spacings -> 1.5, Alignment -> Center];
problemIvs = intervalsCert[1, 8];
problemPanels = With[{iv = First[problemIvs], ms = 1 + Subdivide[0, 1/2, 20]}, {
    Show[Plot[1/Sqrt[m], {m, 1, 4}, PlotStyle -> Directive[GrayLevel[0.6], AbsoluteThickness[7]]],
     Plot[Evaluate[Piecewise[{{#poly /. \[FormalT] -> m - #a, #a <= m < #a + #h}}, Indeterminate] & /@ problemIvs], {m, 1, 4}, PlotStyle -> (Directive[ColorData[97][#], AbsoluteThickness[2]] & /@ Range[6]), Exclusions -> None],
     Graphics[{GrayLevel[0.5], Dashed, Line[{{#, 0.45}, {#, 1.02}}] & /@ Range[1, 4, 1/2]}],
     Prolog -> {Opacity[0.18], ColorData[97][1], Rectangle[{1, 0.45}, {1.5, 1.02}]},
     Epilog -> {Text[Style[Column[{"zoomed", "below"}, Alignment -> Center], 11, FontFamily -> "Helvetica"], {1.25, 0.52}],
       Table[Text[Style[Row[{"j = ", j - 1}], 11, Bold, ColorData[97][j], FontFamily -> "Helvetica"], {1 + (j - 1/2)/2, 0.98}], {j, 6}]},
     PlotRange -> {{1, 4}, {0.45, 1.02}}, Frame -> True, Axes -> False, FrameLabel -> {"m", None}, ImageSize -> 250,
     PlotLabel -> Style[Column[{Row[{"gray: exact ", 1/Sqrt["m"]}], "colors: the circuit's six quadratics, one per piece"}, Alignment -> Center], 12, FontFamily -> "Helvetica"]],
    Show[ListPlot[Transpose[{ms, N[worstCase[iv, #] & /@ ms]}], PlotStyle -> Directive[ColorData[97][1], AbsolutePointSize[6]]],
     Plot[N[iv["eta"]], {m, 1, 3/2}, PlotStyle -> Directive[ColorData[97][2], Dashed]],
     PlotRange -> {{1, 3/2}, {0, 1.08 N[iv["eta"]]}}, PlotRangePadding -> Scaled[0.03], Prolog -> {Opacity[0.18], ColorData[97][1], Rectangle[Scaled[{0, 0}], Scaled[{1, 1}]]}, Frame -> True, Axes -> False, FrameLabel -> {"m", "|relative error|"}, ImageSize -> 200,
     Epilog -> Inset[Style[Grid[{{Graphics[{ColorData[97][1], Disk[]}, ImageSize -> 7], "samples"},
          {Graphics[{ColorData[97][2], AbsoluteDashing[{4, 3}], AbsoluteThickness[1.5], Line[{{0, 0}, {1, 0}}]}, ImageSize -> {26, 6}, AspectRatio -> 6/26, PlotRange -> {{0, 1}, {-0.1, 0.1}}], Row[{"bound ", "\[Eta]", " suggested by samples"}]}}, Alignment -> {{Center, Left}, Center}, Spacings -> {0.6, 0.4}], 11, FontFamily -> "Helvetica"], Scaled[{0.97, 0.04}], {Right, Bottom}]]}];
Row[{Column[problemPanels, Spacings -> 2, Alignment -> Center], phaseCircuit}, Spacer[30], Alignment -> Center]
```

On each interval $m=a+t$, $0\le t\le h=2^{-r}$, the error claim is a polynomial inequality, which `Resolve` decides exactly over the reals:

$$
\forall\,t\in{}[0,h],\ |\delta_1|,|\delta_2|\le2^{-w-1}:\quad (1-\eta)^2\le(a+t)\,P^2\le(1+\eta)^2,\qquad P=(c_2t+c_1+\delta_1)\,t+c_0+\delta_2,
$$

with $c_0,c_1,c_2$ the quadratic's coefficients, $\delta_1,\delta_2$ the two roundings and $\eta$ the relative error bound to be proved:

```wl
certs = AssociationMap[intervalsCert @@ # &, Tuples[{{1, 2}, {8, 12, 16}}]];
panelCert[{r_, w_}] := With[{ivs = certs[{r, w}]},
   Show[Plot[Evaluate[Piecewise[Function[iv, {worstCase[iv, m], iv["a"] <= m < iv["a"] + iv["h"]}] /@ ivs]], {m, 1, 4}, PlotRange -> All, PlotPoints -> 100, Exclusions -> None],
    Plot[Evaluate[Piecewise[N[{#eta, #a <= m < #a + #h}] & /@ ivs]], {m, 1, 4}, PlotStyle -> Directive[ColorData[97][2], Dashed], PlotRange -> All, Exclusions -> None],
    PlotRange -> {0, All}, Axes -> False, Frame -> True, FrameLabel -> {"m", "|relative error|"}, ImageSize -> 280,
    PlotLabel -> Style[Column[{Row[{"r = ", r, ":  ", Length[ivs], " intervals of width ", 2^-r}], Row[{"w = ", w, ":  every register in steps of ", Superscript[2, -w]}]}, Alignment -> Center], 13, FontFamily -> "Helvetica"]]];
Legended[Grid[Map[panelCert, Outer[List, {1, 2}, {8, 12, 16}], {2}]], legendBelow[LineLegend[{ColorData[97][1], Directive[ColorData[97][2], Dashed]},
  {"worst case over the circuit's rounding", If[And @@ Flatten[Lookup[#, "proof"] & /@ Values[certs]], "bound \[Eta] on each interval, proved by Resolve on all of them", "bound \[Eta] on each interval: NOT proved on every interval"]}]]]
```

Proved on every interval, for every register width shown. The bound on $1/\sqrt x$ becomes a bound on the gate: each phase is off by at most $2\pi|y-1/\sqrt x|\le2\pi\eta/\sqrt x$, so $\|U-V\|\le2\pi\epsilon$ with $\epsilon=\max_x\eta/\sqrt x$. For a 4-bit register:

```wl
phaseGates[ivs_, w_, n_] := With[{xs = Range[2^n - 1], rnd = Round[2^w #]/2^w &},
   With[{rows = Function[x, With[{k = IntegerLength[x, 4] - 1}, With[{m = x/4^k}, With[{iv = SelectFirst[ivs, #a <= m < #a + #h &]},
          With[{c = CoefficientList[iv["poly"], \[FormalT]], t = m - iv["a"]},
           {2^-k (rnd[rnd[c[[3]] t + c[[2]]] t] + c[[1]]), iv["eta"]/Sqrt[x]}]]]]] /@ xs},
    <|"x" -> xs, "y" -> rows[[All, 1]], "bound" -> rows[[All, 2]], "eps" -> Max[rows[[All, 2]]],
     "built" -> QuantumOperator["Diagonal"[Prepend[Exp[2 Pi I rows[[All, 1]]], 1]], Range[n]],
     "ideal" -> QuantumOperator["Diagonal"[Prepend[Exp[2 Pi I/Sqrt[xs]], 1]], Range[n]]|>]];
gates = phaseGates[problemIvs, 8, 4];
gateGap = <|Row[{"2\[Pi]\[Epsilon]"}] -> N[2 Pi gates["eps"]],
   Row[{"\[LeftDoubleBracketingBar]U \[Minus] V\[RightDoubleBracketingBar]"}] -> Norm[N[gates["built"]["Matrix"] - gates["ideal"]["Matrix"]]],
   Row[{"trace distance on ", Superscript["|+\[RightAngleBracket]", "\[CircleTimes]4"]}] -> QuantumDistance[N[gates["built"][QuantumState["UniformSuperposition"[4]]]], N[gates["ideal"][QuantumState["UniformSuperposition"[4]]]], "Trace"]|>;
With[{bar = Graphics[{ColorData[97][2], AbsoluteThickness[1.5], Line[{{-1, 0}, {1, 0}}]}, PlotRange -> {{-1, 1}, {-1, 1}}, ImageSize -> 12]}, Row[{Legended[Show[
    Plot[N[2 Pi gates["eps"]], {x, 0, 16}, PlotStyle -> Directive[Lighter[ColorData[97][2], 0.4], Dashed]],
    ListPlot[{Transpose[{gates["x"], N[Abs[Exp[2 Pi I gates["y"]] - Exp[2 Pi I/Sqrt[gates["x"]]]]]}], Transpose[{gates["x"], N[2 Pi gates["bound"]]}]},
     PlotStyle -> {Directive[ColorData[97][1], AbsolutePointSize[7]], ColorData[97][2]}, PlotMarkers -> {Automatic, bar}],
    PlotRange -> {{0, 16}, {0, All}}, Frame -> True, Axes -> False, FrameLabel -> {"x", "phase error"}, ImageSize -> 320],
   Placed[Column[{PointLegend[{ColorData[97][1], ColorData[97][2]}, {Row[{"|", Superscript["e", "2\[Pi]i y(x)"], " \[Minus] ", Superscript["e", Row[{"2\[Pi]i/", Sqrt["x"]}]], "|"}], Row[{"2\[Pi]\[Eta]/", Sqrt["x"], ", \[Eta] of the interval holding m = x/", Superscript[4, "k"]}]}, LegendMarkers -> {"\[FilledCircle]", bar}],
      LineLegend[{Directive[Lighter[ColorData[97][2], 0.4], Dashed]}, {Row[{"2\[Pi]\[Epsilon], \[Epsilon] = max over x of \[Eta]/", Sqrt["x"]}]}]}], Below]],
  Grid[KeyValueMap[List, gateGap], Alignment -> Left, Dividers -> All, Spacings -> {1.5, 0.8}, BaseStyle -> {FontFamily -> "Helvetica"}]}, Spacer[20]]]
```

The built gate sits within the proved distance of the ideal one.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

## Algebra beyond quantum states

The examples in this section use the same symbolic machinery outside the usual quantum state. Tensor identities and determinant and trace rules are proved at symbolic dimension; the Bianchi identity of the Riemann tensor follows from its Young diagram, and Young diagrams also give the energies of all-to-all exchange and a qubit spectrum estimated by Schur sampling. Dirac matrices are built for a curved metric of any signature, Snyder spacetime is set up as a noncommutative algebra and momenta are added on it, and a particle bound by its own gravity is solved with finite elements. WL's tensor, representation-theory, noncommutative-algebra and PDE tools carry these, and QF shows how it stores numbers against declared bases.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Tensor identities proved at symbolic dimension

Tensors in dimension $d$ are given only by their index symmetries, never by entries: an antisymmetric $A$, a symmetric $S$, an inverse metric $g$, and a tensor $R$ with the pair symmetries of the Riemann tensor; in three dimensions, the Levi-Civita symbol $\varepsilon$ and a Hessian $H_{jk}=\partial_j\partial_k f$. Which of these contractions vanish by symmetry alone?

$$
A_{ij}=-A_{ji},\quad S_{ij}=S_{ji},\quad g^{ij}=g^{ji},\quad R_{abcd}=-R_{bacd}=-R_{abdc}=R_{cdab},\quad \varepsilon_{ijk}\ \text{totally antisymmetric},\quad H_{jk}=H_{kj},
$$

and the Ricci tensor is $R_{bd}=R_{abcd}\,g^{ac}$ (repeated indices summed).

Each contraction reduces to a canonical form from these declarations alone:

```wl
tensorDeclarations = {aT ∈ Arrays[{d, d}, Reals, Antisymmetric[{1, 2}]], sT ∈ Arrays[{d, d}, Reals, Symmetric[{1, 2}]],
   gT ∈ Arrays[{d, d}, Reals, Symmetric[{1, 2}]], rT ∈ Arrays[{d, d, d, d}, Reals, {{Cycles[{{1, 2}}], -1}, {Cycles[{{3, 4}}], -1}, {Cycles[{{1, 3}, {2, 4}}], 1}}],
   epsT ∈ Arrays[{3, 3, 3}, Reals, Antisymmetric[{1, 2, 3}]], hT ∈ Arrays[{3, 3}, Reals, Symmetric[{1, 2}]]};
ricciT = TensorContract[TensorProduct[rT, gT], {{1, 5}, {3, 6}}];
reduceT = TensorReduce[#, Assumptions -> tensorDeclarations] &;
reducesToZero = MatchQ[reduceT[#], 0 | _SymbolicZerosArray] &;
Style[Grid[{{"contraction", "reduces to zero by symmetry"},
    {Row[{Subscript["A", "ij"], Subscript["S", "ij"]}], reducesToZero[TensorContract[TensorProduct[aT, sT], {{1, 3}, {2, 4}}]]},
    {Row[{Subscript["R", "bd"], " \[Minus] ", Subscript["R", "db"]}], reduceT[ricciT] === reduceT[TensorTranspose[ricciT, {2, 1}]]},
    {Row[{Subscript["\[CurlyEpsilon]", "ijk"], Subscript["H", "jk"]}], reducesToZero[TensorContract[TensorProduct[epsT, hT], {{2, 4}, {3, 5}}]]},
    {Row[{Subscript["A", "ij"], Subscript["A", "ij"]}], reducesToZero[TensorContract[TensorProduct[aT, aT], {{1, 3}, {2, 4}}]]}},
   Frame -> All, Alignment -> Left, Spacings -> {2, 1}], 14, FontFamily -> "Helvetica"]
```

Symmetry alone makes $A_{ij}S_{ij}$ vanish for every $d$, makes the Ricci tensor symmetric, and makes the curl of a gradient vanish in three dimensions. The sum of squares $A_{ij}A_{ij}$, which no symmetry forces to vanish, is correctly not reduced to zero.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The first Bianchi identity from the Riemann tensor's Young diagram

The Riemann tensor $R_{abcd}$ in $d$ dimensions has the pair symmetries $R_{abcd}=-R_{bacd}=-R_{abdc}=R_{cdab}$ and the first Bianchi identity $R_{abcd}+R_{acdb}+R_{adbc}=0$. Suppose only that $R$ lies in the image of the Young projector of shape $\{2,2\}$, which is one irreducible representation of $GL(d)$ inside the $\{2,2\}$ sector of $S_4$ acting on the four slots. Does that projector alone impose the first Bianchi identity?

For the tableau with rows $\{1,3\},\{2,4\}$ the projector is

$$
P_{\{2,2\}}\,T=\frac{2}{4!}\;\mathcal A_{\{1,2\}}\mathcal A_{\{3,4\}}\,\mathcal S_{\{1,3\}}\mathcal S_{\{2,4\}}\,T,
$$

where $\mathcal S$ sums over the permutations of a row of slots, $\mathcal A$ sums over the permutations of a column with their signs, and $2$ is the dimension of the $S_4$ representation $\{2,2\}$.

Each relation is a linear map on four-index tensors, and every tensor in the projector's image obeys it exactly when the map times the projector is zero. On four-index tensors in $d=4$ the 24 slot permutations act faithfully (Schur–Weyl duality), so an identity between such maps that holds there holds in the group algebra of the permutations, and so in every dimension. The cell builds the projector and each relation as exact $256\times256$ matrices and multiplies them, with a control relation that is not a Riemann symmetry. It then compares, for symbolic $d$, the projector's rank, the dimension $s_{\{2,2\}}(d)$ of its $GL(d)$ representation from TensorNetworks' `SchurDimension`, with the number of components the pair symmetries and Bianchi leave: the pair symmetries make $R$ a symmetric matrix on the $N=d(d-1)/2$ antisymmetric pairs, and Bianchi then only sets the totally antisymmetric part $R_{[abcd]}$ to zero, which removes $\binom d4$ more:

```wl
riemannTableau = YoungTableau[{{1, 3}, {2, 4}}];
(* every operator as an exact 256 x 256 matrix on 4-index tensors in d = 4 *)
slotOperator[f_] := Transpose[Flatten[f[ArrayReshape[#, {4, 4, 4, 4}]]] & /@ IdentityMatrix[256]];
projectorM = slotOperator[YoungProject[#, riemannTableau] &];
relationM = <|
   Row[{Subscript["R", "abcd"], " + ", Subscript["R", "acdb"], " + ", Subscript["R", "adbc"]}] -> slotOperator[Function[T, Table[T[[a, b, c, e]] + T[[a, c, e, b]] + T[[a, e, b, c]], {a, 4}, {b, 4}, {c, 4}, {e, 4}]]],
   Row[{Subscript["R", "abcd"], " + ", Subscript["R", "bacd"]}] -> slotOperator[Function[T, T + Transpose[T, {2, 1, 3, 4}]]],
   Row[{Subscript["R", "abcd"], " + ", Subscript["R", "abdc"]}] -> slotOperator[Function[T, T + Transpose[T, {1, 2, 4, 3}]]],
   Row[{Subscript["R", "abcd"], " \[Minus] ", Subscript["R", "cdab"]}] -> slotOperator[Function[T, T - Transpose[T, {3, 4, 1, 2}]]]|>;
relationHolds = (Max[Abs[# . projectorM]] == 0) & /@ relationM;
controlM = slotOperator[Function[T, T + Transpose[T, {1, 3, 2, 4}]]];
controlNonzero = Count[Flatten[controlM . projectorM], x_ /; x != 0];
dimRiemann = With[{np = d (d - 1)/2}, np (np + 1)/2] - Binomial[d, 4];
dimImage = SchurDimension[{2, 2}, d];
Grid[Join[
   {{Item[Style["on every tensor in the image of the projector, exactly:", Bold], Alignment -> Left], SpanFromLeft}},
   KeyValueMap[{Row[{#1, " = 0"}], #2} &, relationHolds],
   {{Row[{"control:  ", Subscript["R", "abcd"], " + ", Subscript["R", "acbd"], " = 0"}], Row[{"False  (", controlNonzero, " of the 65536 entries are nonzero)"}]}},
   {{Item[Style["dimensions, for symbolic d:", Bold], Alignment -> Left], SpanFromLeft},
    {Row[{"rank of ", Subscript["P", "{2,2}"], " = ", Subscript["s", "{2,2}"], "(d)"}], TraditionalForm[Factor[dimImage]]},
    {Row[{"pair symmetries and Bianchi:  N(N+1)/2 \[Minus] ", TraditionalForm[HoldForm[Binomial[d, 4]]]}], TraditionalForm[Factor[FunctionExpand[dimRiemann]]]},
    {"equal for every d", Simplify[FunctionExpand[dimRiemann - dimImage] == 0]}}],
  Alignment -> {{Right, Left}, Center}, Spacings -> {2, 0.9}, BaseStyle -> {13, FontFamily -> "Helvetica"}]
```

The two counts and their difference against $d$, the closed forms as lines and, as dots, the counts for $d=2,\dots,6$ taken directly from `SymmetrizedIndependentComponents` and the projector's rank:

```wl
pairCount[dd_] := Length[SymmetrizedIndependentComponents[{dd, dd, dd, dd}, {{Cycles[{{1, 2}}], -1}, {Cycles[{{3, 4}}], -1}, {Cycles[{{1, 3}, {2, 4}}], 1}}]];
projectorRank[dd_] := MatrixRank[Flatten[YoungProject[ArrayReshape[#, {dd, dd, dd, dd}], riemannTableau]] & /@ IdentityMatrix[dd^4]];
countTable = Table[{dd, pairCount[dd], projectorRank[dd]}, {dd, 2, 6}];
Show[Plot[Evaluate[{dimRiemann + Binomial[d, 4], dimImage, Binomial[d, 4]} /. d -> x], {x, 2, 6.2}, PlotStyle -> (Directive[ColorData[97][#], Opacity[0.6]] & /@ {1, 2, 3}),
   PlotLegends -> Placed[{"pair symmetries only, N(N+1)/2", Row[{"rank of ", Subscript["P", "{2,2}"], ", the Riemann count"}], Row[{"difference, ", TraditionalForm[HoldForm[Binomial[d, 4]]]}]}, {Left, Top}]],
 ListPlot[{countTable[[All, {1, 2}]], countTable[[All, {1, 3}]], {#1, #2 - #3} & @@@ countTable}, PlotMarkers -> {Automatic, 9}, PlotStyle -> (ColorData[97] /@ {1, 2, 3})],
 PlotRange -> {{1.8, 6.3}, {-5, 125}}, Frame -> True, FrameTicks -> {{Automatic, None}, {Range[2, 6], None}}, Axes -> False,
 FrameLabel -> {"dimension d", "independent components"}, GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin],
 PlotLabel -> "dots: counted directly;  lines: closed forms", ImageSize -> 420]
```

The projector alone makes every tensor in its image antisymmetric in each pair, symmetric under exchanging the pairs, and obey the first Bianchi identity. Its rank equals the number of components those relations leave, for every $d$, so it imposes nothing else: the Riemann symmetries are exactly the statement that $R$ lies in the image of this tableau's Young projector of shape $\{2,2\}$, with Bianchi included rather than added. The identity removes no component for $d\le3$, one in four dimensions and $\binom d4$ in general.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Estimating a qubit's spectrum by Schur sampling

Take $n$ copies of a qubit in an unknown state $\rho=\frac12(\mathbb 1+\vec b\cdot\hat{\vec\sigma})$ and measure only which Young diagram $\lambda$, that is which irreducible representation of the group $S_n$ permuting the copies, the joint state occupies. What does the outcome reveal about $\rho$?

The outcome probabilities are

$$
\Pr(\lambda)=\operatorname{Tr}\!\left[\hat P_\lambda\,\rho^{\otimes n}\right]=f^\lambda\,s_\lambda(x,y),\qquad s_{\{\lambda_1,\lambda_2\}}(x,y)=(xy)^{\lambda_2}\sum_{k=0}^{\lambda_1-\lambda_2}x^ky^{\lambda_1-\lambda_2-k},\qquad x,y=\frac12(1\pm|\vec b|),
$$

where $\hat P_\lambda$ is the orthogonal projector onto the $\lambda$ block of $(\mathbb C^2)^{\otimes n}$, $f^\lambda$ counts the standard tableaux of shape $\lambda$, and $s_\lambda$ is the Schur polynomial at the eigenvalues of $\rho$ (Schur-Weyl duality); for qubits only diagrams with at most two rows occur. The projector itself is $\hat P_\lambda=\hat M\hat M^{+}$ with $\hat M=\sum_T\hat P_T$, the sum of the Young projectors of the standard tableaux $T$ and $\hat M^+$ its pseudoinverse.

The closed form is checked against $\hat P_\lambda$ built from the Young projectors at $n=4$ for general $\vec b$, and the figure plots $\Pr(\lambda)$ against $(\lambda_1-\lambda_2)/n$:

```wl
schurPr[{l1_, l2_ : 0}, b_] := With[{x = (1 + b)/2, y = (1 - b)/2},
   TableauDimension[DeleteCases[{l1, l2}, 0]] (x y)^l2 Total[x^Range[0, l1 - l2] y^Range[l1 - l2, 0, -1]]];
schurProjector[n_, λ_] := With[{tableaux = Select[YoungTableau[TakeList[#, λ]] & /@ Permutations[Range[n]], StandardTableauQ]},
   With[{m = Transpose[Flatten[Total[Function[t, YoungProject[ArrayReshape[#, ConstantArray[2, n]], t]] /@ tableaux]] & /@ IdentityMatrix[2^n]]},
    m . PseudoInverse[m]]];
schurRho = (IdentityMatrix[2] + {bx, by, bz} . PauliMatrix[{1, 2, 3}])/2;
schurCheck = AllTrue[IntegerPartitions[4, 2], Expand[Tr[schurProjector[4, #] . KroneckerProduct @@ ConstantArray[schurRho, 4]] -
      (Expand[schurPr[#, bLength]] /. bLength -> Sqrt[bx^2 + by^2 + bz^2])] === 0 &];
schurPanel[n_] := ListPlot[Table[{(n - 2 l2)/n, schurPr[{n - l2, l2}, b]}, {b, {0, 1/2, 0.9}}, {l2, 0, Floor[n/2]}], Joined -> True,
   PlotMarkers -> Automatic, PlotRange -> {{-0.03, 1.03}, All}, GridLines -> {{0, 1/2, 0.9}, None}, GridLinesStyle -> Dashed,
   PlotLegends -> (Row[{"|b| = ", #}] & /@ {0, 1/2, 0.9}), Frame -> True, FrameLabel -> {Row[{"(", Subscript["λ", 1], " \[Minus] ", Subscript["λ", 2], ")/n"}], "Pr(λ)"},
   PlotLabel -> Row[{"n = ", n}], ImageSize -> 300];
schurPanels = schurPanel /@ {6, 20, 60};
Labeled[Legended[Row[First /@ schurPanels], legendBelow[Last[First[schurPanels]]]],
  Style[Row[{"n = 4:  Tr[", Subscript["P", "λ"], Superscript["ρ", "⊗4"], "] = ", Superscript["f", "λ"], Subscript["s", "λ"], "(x, y) for every ", OverVector["b"], ":  ", schurCheck}], 13, FontFamily -> "Helvetica"], Top]
```

Every probability depends on $\vec b$ only through $|\vec b|$, so the diagram reveals the eigenvalues $(1\pm|\vec b|)/2$ and nothing about the eigenbasis. As $n$ grows the distribution of $(\lambda_1-\lambda_2)/n$ narrows around $|\vec b|$ (dashed), but it stays biased toward longer first rows, most visibly for the maximally mixed state.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Snyder's Lorentz-covariant quantum spacetime

Snyder made the spacetime coordinates $x^\mu$ noncommuting without breaking Lorentz symmetry: their commutator is a Lorentz generator $M^{\mu\nu}$ times the square of a fundamental length $a$. Is there a quadratic combination of the ten generators that commutes with all of them?

With $\eta=\operatorname{diag}(1,-1,-1,-1)$, the algebra is

$$
[x^\mu,x^\nu]=ia^2M^{\mu\nu},\qquad [M^{\mu\nu},x^\rho]=i\left(\eta^{\nu\rho}x^\mu-\eta^{\mu\rho}x^\nu\right),\qquad [M^{\mu\nu},M^{\rho\sigma}]=i\left(\eta^{\nu\rho}M^{\mu\sigma}-\eta^{\nu\sigma}M^{\mu\rho}-\eta^{\mu\rho}M^{\nu\sigma}+\eta^{\mu\sigma}M^{\nu\rho}\right),
$$

and the ansatz is $x^2+c\,\frac12M_{\mu\nu}M^{\mu\nu}$, with $x^2=\eta_{\mu\nu}x^\mu x^\nu$ and the Lorentz Casimir $\frac12M_{\mu\nu}M^{\mu\nu}$.

With commutators reduced to an ordered basis by the relations, the commutator with $x^1$ fixes $c$, and each table entry says whether the reduced commutator with a generator is zero:

```wl
snyderEta[μ_, ν_] := DiagonalMatrix[{1, -1, -1, -1}][[μ + 1, ν + 1]];
lorentzM[μ_, ν_] := Which[μ == ν, 0, μ < ν, snyderM[μ, ν], True, -snyderM[ν, μ]];
lorentzPairs = Subsets[Range[0, 3], {2}];
snyderGenerators = Join[snyderX /@ Range[0, 3], snyderM @@@ lorentzPairs];
snyderAlgebra = NonCommutativeAlgebra[<|"Generators" -> {snyderGenerators}, "ScalarVariables" -> {snyderA, snyderC},
    "CommutationRelations" -> Join[
      Commutator[snyderX[#2], snyderX[#1]] + I snyderA^2 snyderM[#1, #2] & @@@ lorentzPairs,
      Flatten[Table[Commutator[snyderM[μ, ν], snyderX[ρ]] - I (snyderEta[ν, ρ] snyderX[μ] - snyderEta[μ, ρ] snyderX[ν]), {μ, 0, 3}, {ν, μ + 1, 3}, {ρ, 0, 3}]],
      Replace[Subsets[lorentzPairs, {2}], {{μ_, ν_}, {ρ_, σ_}} :> Commutator[snyderM[ρ, σ], snyderM[μ, ν]] +
         I (snyderEta[ν, ρ] lorentzM[μ, σ] - snyderEta[ν, σ] lorentzM[μ, ρ] - snyderEta[μ, ρ] lorentzM[ν, σ] + snyderEta[μ, σ] lorentzM[ν, ρ]), {1}]]|>];
xSquared = Sum[snyderEta[μ, μ] snyderX[μ] ** snyderX[μ], {μ, 0, 3}];
lorentzCasimir = Sum[snyderEta[μ, μ] snyderEta[ν, ν] snyderM[μ, ν] ** snyderM[μ, ν], {μ, 0, 3}, {ν, μ + 1, 3}];
snyderCoef = First[SolveValues[Coefficient[NonCommutativeExpand[Commutator[xSquared + snyderC lorentzCasimir, snyderX[1]], snyderAlgebra], snyderX[1]] == 0, snyderC]];
snyderCasimirLabel = Row[{"½ ", Subscript["M", "μν"], Superscript["M", "μν"]}];
Style[Labeled[Grid[Prepend[MapThread[Prepend, {Outer[If[NonCommutativeExpand[Commutator[#1, #2], snyderAlgebra] === 0, 0, "\[NotEqual] 0"] &,
       {xSquared, lorentzCasimir, xSquared + snyderCoef lorentzCasimir}, snyderGenerators],
      {Superscript["x", 2], snyderCasimirLabel, Row[{Superscript["x", 2], " + (", snyderCoef /. snyderA -> "a", ") ", snyderCasimirLabel}]}}],
    Prepend[Replace[snyderGenerators, {snyderX[μ_] :> Superscript["x", μ], snyderM[μ_, ν_] :> Superscript["M", Row[{μ, ν}]]}, {1}], "commutator with"]],
   Frame -> All, Spacings -> {1.5, 1}], Row[{"[", Superscript["x", 2], " + c ", snyderCasimirLabel, ", ", Superscript["x", 1], "] = 0  \[DoubleLongRightArrow]  c = ", snyderCoef /. snyderA -> "a"}], Top],
  16, FontFamily -> "Helvetica"]
```

$x^2$ and the Lorentz Casimir each commute with every $M^{\mu\nu}$, as Lorentz scalars must, but neither commutes with the coordinates. Commuting with one coordinate fixes $c=-a^2$, and that combination then commutes with all ten generators: Snyder's spacetime keeps a central quadratic element, the Minkowski $x^2$ corrected at order $a^2$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Dirac matrices for a curved metric

At one point of a curved spacetime the metric $g_{\mu\nu}$ is a real symmetric matrix, in general not diagonal, with $p$ positive and $n-p$ negative eigenvalues. Does the vielbein construction give gamma matrices obeying the Clifford relation and the flat-space contraction identities for every such metric?

The gamma matrices must satisfy the Clifford relation, and a vielbein $e$ reduces $g$ to its signature $\eta=\operatorname{diag}(\pm1)$:

$$
\{\gamma_\mu,\gamma_\nu\}=2g_{\mu\nu}\mathbb 1,\qquad g=e^{T}\eta\,e,\qquad \gamma_\mu=e^{a}{}_{\mu}\,\Gamma_a ,
$$

where the flat $\Gamma_a$ are $2^{\lfloor n/2\rfloor}$-dimensional tensor products of Pauli matrices (the Brauer-Weyl construction), multiplied by $i$ where $\eta_{aa}=-1$. Indices are raised with $g^{\mu\nu}$. Any real symmetric nondegenerate $g$ has a real vielbein (Sylvester's law of inertia), and then

$$
\{\gamma_\mu,\gamma_\nu\}=e^a{}_\mu e^b{}_\nu\{\Gamma_a,\Gamma_b\}=2e^a{}_\mu e^b{}_\nu\eta_{ab}\mathbb 1=2g_{\mu\nu}\mathbb 1,
$$

while $\gamma^\mu\gamma_\nu\gamma_\mu=e^b{}_\nu\,\Gamma^a\Gamma_b\Gamma_a=(2-n)\gamma_\nu$ carries over from flat space.

The construction is tested on one random non-diagonal machine-number metric per $(n,p)$, with eigenvalue magnitudes between $0.1$ and $10$, for $n=2,\dots,8$ and $p=0,\dots,n$, and for one exact integer metric. On the left, the anticommutators for one random non-diagonal Lorentzian metric are drawn as a $4\times4$ grid of $4\times4$ blocks beside $2g_{\mu\nu}$, on one color scale; on the right, each cell gives the error of the Clifford relation, relative to the largest metric entry, for one signature $(n,p)$:

```wl
gammaErrors[n_, p_] := With[{g = RandomCurvedMetric[p, n - p, 1, 1]}, With[{γ = GammaMatrices[g]},
   {Max[Abs[Outer[#1 . #2 + #2 . #1 &, γ, γ, 1] - 2 TensorProduct[g, IdentityMatrix[Length[First[γ]]]]]]/Max[Abs[g]],
    Max[Max[Abs[Total[MapThread[Function[{up, dn}, up . # . dn], {Inverse[g] . γ, γ}]] - (2 - n) #]]/Max[Abs[#]] & /@ γ]}]];
gammaResults = BlockRandom[SeedRandom[1]; Table[gammaErrors[n, p], {n, 2, 8}, {p, 0, n}]];
gammaExactMetric = {{1, 2, 0}, {2, -3, 1}, {0, 1, 2}};
gammaLorentz = BlockRandom[SeedRandom[3]; RandomCurvedMetric[1, 3, 1, 1]];
gammaShade = With[{m = 2 Max[Abs[gammaLorentz]]}, ColorData["RedBlueTones"][Rescale[#, {m, -m}]] &];
gammaBlocks = Grid[{{ArrayPlot[Re[ArrayFlatten[Outer[#1 . #2 + #2 . #1 &, #, #, 1]]] &[GammaMatrices[gammaLorentz]], ColorFunction -> gammaShade, ColorFunctionScaling -> False,
     Mesh -> {{4, 8, 12}, {4, 8, 12}}, MeshStyle -> Gray, ImageSize -> 260, PlotLabel -> Row[{"{", Subscript["γ", "μ"], ", ", Subscript["γ", "ν"], "}: 4 × 4 blocks of 4 × 4"}]],
    ArrayPlot[2 gammaLorentz, ColorFunction -> gammaShade, ColorFunctionScaling -> False, Mesh -> All, MeshStyle -> Gray, ImageSize -> 150, PlotLabel -> Row[{"2", Subscript["g", "μν"]}]]}}, Spacings -> 2];
gammaMap = Legended[Graphics[Flatten[MapIndexed[With[{n = First[#2] + 1, p = Last[#2] - 1, e = Log10[First[#1]]},
       {ColorData["TemperatureMap"][Rescale[e, {-17, -14}]], Rectangle[{p - 0.5, n - 0.5}, {p + 0.5, n + 0.5}], Black, Text[Style[NumberForm[e, {3, 1}], 10], {p, n}]}] &, gammaResults, {2}], 2],
     Frame -> True, FrameLabel -> {"positive eigenvalues p", "dimension n"}, FrameTicks -> {{Range[2, 8], None}, {Range[0, 8], None}}, ImageSize -> 340,
     PlotLabel -> Row[{Subscript["log", 10], " of the Clifford error, every signature"}]], BarLegend[{"TemperatureMap", {-17, -14}}]];
Labeled[Grid[{{gammaBlocks, gammaMap}}, Spacings -> 4],
  Style[Column[{Row[{"random Lorentzian metric (left):  every block of {", Subscript["γ", "μ"], ", ", Subscript["γ", "ν"], "} is 2", Subscript["g", "μν"], " times the identity"}],
     Row[{Superscript["γ", "μ"], Subscript["γ", "ν"], Subscript["γ", "μ"], " = (2 \[Minus] n)", Subscript["γ", "ν"], ":  largest relative error over all signatures ", ScientificForm[Max[gammaResults[[All, All, 2]]], 1]}],
     Row[{"exact metric ", MatrixForm[gammaExactMetric], ":  Clifford residual = ",
       Max[Abs[RootReduce[Outer[#1 . #2 + #2 . #1 &, #, #, 1] &[GammaMatrices[gammaExactMetric]] - 2 TensorProduct[gammaExactMetric, IdentityMatrix[2]]]]]}]}, Center], 13, FontFamily -> "Helvetica"], Top]
```

Both relations hold to rounding error in every dimension and signature tried, and exactly for the integer metric. The identity above already guarantees them for every metric, so the figure tests that the vielbein and the flat $\Gamma_a$ are built correctly, including for indefinite, non-diagonal metrics.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A particle bound by its own gravity

A particle of mass $m$ moves in the Newtonian potential $\Phi$ sourced by its own mass density $m|\psi|^2$: quantum spreading pushes the wave out, self-gravity pulls it in. What is the energy of its stationary bound state once the finite computational box of radius $R$ is removed?

The Schrödinger-Newton equations are

$$
i\hbar\,\partial_t\psi=-\frac{\hbar^2}{2m}\nabla^2\psi+m\Phi\,\psi,\qquad \nabla^2\Phi=4\pi Gm\,|\psi|^2 .
$$

With $\hbar=m=G=1$, lengths in units of $\hbar^2/Gm^3$, a spherically symmetric stationary state $\psi=e^{-iEt}\,u(r)/(\sqrt{4\pi}\,r)$ obeys

$$
\Phi''+\frac{2}{r}\Phi'=\frac{u^2}{r^2},\qquad -\frac12u''+\Phi\,u=E\,u,\qquad u(0)=u(R)=\Phi(R)=0,\quad \int_0^R u^2\,dr=1 .
$$

Far from the particle $\Phi\approx-1/r$, so setting $\Phi(R)=0$ raises the energy by about $1/R$. Without a box, the ground state found by Moroz, Penrose and Tod (1998) follows by shooting: $S=u/r$ and $W=\Phi-E$ obey $S''+2S'/r=2WS$, $W''+2W'/r=S^2$ with $S(0)=1$, $W(0)$ is bisected until $S$ decays without a node, outside the particle $W=W(\infty)-\mathcal N/r$ with $\mathcal N=\int S^2r^2dr=r^2W'$ (Gauss's law), so $W(\infty)=W+rW'$, and rescaling to unit norm gives $E=-W(\infty)/\mathcal N^2$.

Finite elements on a mesh of 1000 elements graded toward $r=0$ solve Newton's equation for $\Phi$ given $u$, then the lowest eigenpair given $\Phi$, repeated from a normalized Gaussian until $E$ changes by less than $10^{-7}$, in four boxes; the shooting energy is the reference:

```wl
selfPotential[uR_, mesh_] := NDSolveValue[{Laplacian[snPhi[snR], {snR, θ, φ}, "Spherical"] == uR^2/snR^2,
    DirichletCondition[snPhi[snR] == 0, snR == mesh["Bounds"][[1, 2]]]}, snPhi, {snR} ∈ mesh];
solitonGroundState[ϕ_, mesh_] := First /@ NDEigensystem[{SchrodingerPDEComponent[{snU[snR], {snR}}, <|"ReducedPlanckConstant" -> 1, "SchrodingerPotential" -> ϕ[snR]|>],
     DirichletCondition[snU[snR] == 0, True]}, snU[snR], {snR} ∈ mesh, 1, Method -> {"Eigensystem" -> {"Arnoldi", "Shift" -> -1}}];
solitonEnergy[boxR_] := With[{mesh = ToGradedMesh[{Line[{{0}, {boxR}}], <|"Alignment" -> "Left", "ElementCount" -> 1000|>}]},
   Re @ First @ NestWhile[solitonGroundState[selfPotential[Last[#], mesh], mesh] &,
      solitonGroundState[selfPotential[With[{snU0 = snR Exp[-snR^2/9]}, snU0/Sqrt[Integrate[snU0^2, {snR, 0, Infinity}]]], mesh], mesh], Abs[First[#1] - First[#2]] > 10^-7 &, 2, 60]];
boxEnergies = {#, solitonEnergy[#]} & /@ {20, 40, 80, 160};
snEquations[w_] := {snS''[snR] + 2 snS'[snR]/snR == 2 snW[snR] snS[snR], snW''[snR] + 2 snW'[snR]/snR == snS[snR]^2, snS[10^-6] == 1, snS'[10^-6] == 0, snW[10^-6] == w, snW'[10^-6] == 0};
snNodeQ[w_?NumericQ] := Reap[NDSolve[Join[snEquations[w], {WhenEvent[snS[snR] < 0, Sow[True]; "StopIntegration"], WhenEvent[snS'[snR] > 0, Sow[False]; "StopIntegration"]}],
      {snS, snW}, {snR, 10^-6, 60}, WorkingPrecision -> 30]][[2, 1, 1]];
snW0 = First[Nest[With[{mid = Mean[#]}, If[snNodeQ[mid], {mid, Last[#]}, {First[#], mid}]] &, N[{-2, 0}, 30], 45]];
snShooting = With[{sol = First[NDSolve[snEquations[snW0], {snS, snW}, {snR, 10^-6, 12}, WorkingPrecision -> 30]]}, -(snW[12] + 12 snW'[12])/(144 snW'[12])^2 /. sol];
ListPlot[{boxEnergies, {#1, #2 - 1/#1} & @@@ boxEnergies, {{0, snShooting}, {170, snShooting}}}, Joined -> True,
  PlotStyle -> {Automatic, Automatic, Directive[Thick, Dotted]}, PlotMarkers -> {{Automatic, 12}, {Automatic, 12}, None},
  PlotLegends -> {"E(R)", "E(R) \[Minus] 1/R", "free space, by shooting"}, PlotRange -> {{0, 170}, All}, Frame -> True, ImageSize -> 420,
  FrameLabel -> {Row[{"box radius R (", Superscript["ℏ", 2], "/G", Superscript["m", 3], ")"}], Row[{"energy E (", Superscript["G", 2], Superscript["m", 5], "/", Superscript["ℏ", 2], ")"}]}]
```

A bound state exists in every box, and its energy falls toward the free-space value as the box grows. Subtracting $1/R$ puts every box on the shooting energy (dotted): the box shifts the energy by the cut-off $-1/r$ tail, and what remains is below the resolution of the plot.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Stored numbers, declared bases and composition

An operator can be specified by the numbers it takes in a chosen basis: store the numbers $C=\operatorname{diag}(1,-1)$ together with that basis as the operator $R$. What does applying $Z$ after $R$ give?

If the columns of $F$ are the declared basis vectors, the stored matrix $C$ represents the map $A=F\,C\,F^{-1}$ in the computational basis; $F$ only needs to be invertible. For an orthonormal basis $A$ is the observable with outcomes $\pm1$ in that basis; for a basis that is not orthonormal, such as $\{|0\rangle,|+\rangle\}$, $A$ is not Hermitian, a linear map rather than an observable. Composition contracts the shared wire after both operators are written in one basis, so $Z\circ R$ is the product $ZA$. Contracting the stored numbers as they sit would give $ZC$ instead.

For $R$ in four declared bases, the table lists the map $A$ it represents, the composite $Z\circ R$, and whether that composite equals $ZA$, after $C$ and $ZC$:

```wl
semNames = {"{|0⟩, |1⟩}", "{|+⟩, |−⟩}", "{|+i⟩, |−i⟩}", "{|0⟩, |+⟩}"};
semBases = {"Computational", "PauliX", "PauliY", QuditBasis[{{1, 0}, {1, 1}/Sqrt[2]}]};
semC = PauliMatrix[3];
semRow[b_] := With[{r = QuantumOperator[semC, b]}, With[{am = Simplify[Normal[r["MatrixRepresentation"]]], zam = Simplify[Normal[QuantumOperator["Z"][r]["MatrixRepresentation"]]]},
    {TraditionalForm[MatrixForm[am]], TraditionalForm[MatrixForm[zam]], Simplify[zam - semC . am] === ConstantArray[0, {2, 2}]}]];
Style[Labeled[Grid[Prepend[MapThread[Prepend[semRow[#1], #2] &, {semBases, semNames}],
    {"declared basis", "represented A", "Z after R in QF", "= Z A"}], Frame -> All, Spacings -> {2, 1}],
  Row[{"C = ", TraditionalForm[MatrixForm[semC]], ",   Z C = ", TraditionalForm[MatrixForm[semC . semC]], " in every basis"}], Top], 13, FontFamily -> "Helvetica"]
```

The same numbers $C$ represent $Z$, $X$, $Y$, or, in the non-orthogonal basis, a map that is not Hermitian, and the composite is $Z$ times that map in every row. Multiplying the stored numbers gives the identity whatever the basis, which is the right answer only when the declared basis is the computational one.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Adding two momenta on a noncommuting spacetime

A plane wave $e^{i\alpha_\mu x^\mu}$ carries momentum $\alpha_\mu$, and when the coordinates $x^\mu$ do not commute, the product of two plane waves defines a deformed sum $\alpha\oplus\beta$. Snyder's spacetime has a fundamental length $a$, and $\kappa$-Minkowski spacetime has a mass scale $\kappa$. Does the deformed sum depend on which momentum comes first?

With $\eta=\operatorname{diag}(1,-1,-1,-1)$ and Lorentz generators $M^{\mu\nu}$, the two algebras are

$$
\text{Snyder:}\ \ [x^\mu,x^\nu]=ia^2M^{\mu\nu},\quad [M^{\mu\nu},x^\rho]=i\left(\eta^{\nu\rho}x^\mu-\eta^{\mu\rho}x^\nu\right);\qquad \kappa\text{-Minkowski:}\ \ [x^0,x^j]=\frac{i}{\kappa}\,x^j,\quad [x^j,x^k]=0,
$$

with the Lorentz algebra for $[M,M]$. Writing $e^{X}e^{Y}=e^{Z}$, the Baker-Campbell-Hausdorff series to fourth order is

$$
Z=X+Y+\frac12[X,Y]+\frac1{12}\left([X,[X,Y]]+[Y,[Y,X]]\right)-\frac1{24}[Y,[X,[X,Y]]],\qquad X=i\alpha_\mu x^\mu,\ Y=i\beta_\mu x^\mu.
$$

In $\kappa$-Minkowski spacetime $Z$ is a combination of the $x^\mu$ alone, and $(\alpha\oplus\beta)_\mu$ is the coefficient of $ix^\mu$ in $Z$, the momentum of the symmetrically ordered plane wave. The matrices $x^0=\frac{i}{\kappa}E_{11}$, $x^1=E_{12}$ obey the relations, so $e^Xe^Y$ can be multiplied and its logarithm taken in closed form. Writing the same plane wave with $x^0$ to the right, $e^{ik_jx^j}e^{ik_0x^0}$, relabels the momentum as $k_0=\gamma_0$, $k_j=\gamma_j\,\kappa\left(1-e^{-\gamma_0/\kappa}\right)/\gamma_0$, and turns the sum into the bicrossproduct law $k\oplus q=\left(k_0+q_0,\ k_j+e^{-k_0/\kappa}q_j\right)$. Back in the symmetric labels the exact sum is $(\alpha\oplus\beta)_j=\left(\alpha_je^{\beta_0/\kappa}\varphi(\alpha_0/\kappa)+\beta_j\varphi(\beta_0/\kappa)\right)/\varphi\left((\alpha_0+\beta_0)/\kappa\right)$ with $\varphi(x)=(e^x-1)/x$: each spatial momentum is weighted by a factor that depends only on the energies.

In Snyder's algebra $Z$ also carries Lorentz generators, starting with $\frac12[X,Y]=-\frac{i}{2}a^2\alpha_\mu\beta_\nu M^{\mu\nu}$, and they cannot be dropped: $M^{\mu\nu}$ does not commute with $x^\rho$, so $e^{i\gamma_\mu x^\mu+i\omega_{\mu\nu}M^{\mu\nu}}$ is not a plane wave of momentum $\gamma$. Instead the product is split as $e^Xe^Y=e^{i(\alpha\oplus\beta)_\mu x^\mu}e^{i\omega_{\mu\nu}M^{\mu\nu}}$; the Lorentz factor leaves the Lorentz-invariant vacuum unchanged, so $\alpha\oplus\beta$ is the momentum of the product. Comparing the two Baker-Campbell-Hausdorff series, $(\alpha\oplus\beta)_\mu$ is the coefficient of $ix^\mu$ in

$$
X+Y-\frac16[X,[X,Y]]+\frac13[Y,[Y,X]],
$$

and since Snyder's relations are unchanged under $x\to-x$, $M\to M$, the next correction is fifth order. The $5\times5$ matrices of the de Sitter algebra, $x^\mu=aL^{\mu4}$ and $M^{\mu\nu}=L^{\mu\nu}$ with metric $\operatorname{diag}(1,-1,-1,-1,-1)$, obey Snyder's relations and give the exact sum: $e^Xe^Y$ carries the point $(0,0,0,0,1)$ of de Sitter space to a new point, and $\alpha\oplus\beta$ is the $\gamma$ for which $e^{i\gamma_\mu x^\mu}$ carries it to the same place. Each spatial $x^j$ rotates that point in a compact plane, so these coordinates label points uniquely only while $a\sqrt{-\gamma\cdot\gamma}<\pi$; beyond that, different $\gamma$ carry $(0,0,0,0,1)$ to the same point. The momenta below stay well inside that range.

Each set of relations reduces the series for general $\alpha$, $\beta$; the figure shows two momenta in the $(p_0,p_1)$ plane, in units of $1/a$ for Snyder and of $\kappa$ for $\kappa$-Minkowski, for $\alpha=s\,(1,\frac12,0,0)$ and $\beta=s\,(\frac35,-\frac45,0,0)$ at three scales $s$, with the exact sums from the $5\times5$ and $2\times2$ matrices:

```wl
composeEta = DiagonalMatrix[{1, -1, -1, -1}]; composeG = DiagonalMatrix[{1, -1, -1, -1, -1}];
composeL[A_, A_] = 0; composeL[A_, B_] := If[A < B, composeJ[A, B], -composeJ[B, A]];
composePairs = Subsets[Range[0, 4], {2}];
{composeAl, composeBe} = {composeα /@ Range[0, 3], composeβ /@ Range[0, 3]};
composeRelations["Snyder"] = Replace[Subsets[composePairs, {2}], {{A_, B_}, {C_, D_}} :> Commutator[composeJ[C, D], composeJ[A, B]] +
     I (composeG[[B + 1, C + 1]] composeL[A, D] - composeG[[B + 1, D + 1]] composeL[A, C] - composeG[[A + 1, C + 1]] composeL[B, D] + composeG[[A + 1, D + 1]] composeL[B, C]), {1}];
composeRelations["κ-Minkowski"] = Join[Commutator[composeT[#], composeT[0]] + I composeT[#]/composeK & /@ Range[3], Commutator[composeT[#2], composeT[#1]] & @@@ Subsets[Range[3], {2}]];
composeAlgebra["Snyder"] = NonCommutativeAlgebra[<|"Generators" -> {composeJ @@@ composePairs}, "ScalarVariables" -> Join[{composeA}, composeAl, composeBe], "CommutationRelations" -> composeRelations["Snyder"]|>];
composeAlgebra["κ-Minkowski"] = NonCommutativeAlgebra[<|"Generators" -> {composeT /@ Range[0, 3]}, "ScalarVariables" -> Join[{composeK}, composeAl, composeBe], "CommutationRelations" -> composeRelations["κ-Minkowski"]|>];
composeFrame["Snyder"] = {composeA, composeJ[#, 4] & /@ Range[0, 3]}; composeFrame["κ-Minkowski"] = {1, composeT /@ Range[0, 3]};
composeBCH["Snyder"][x_, y_] := x + y - Commutator[x, Commutator[x, y]]/6 + Commutator[y, Commutator[y, x]]/3;
composeBCH["κ-Minkowski"][x_, y_] := x + y + Commutator[x, y]/2 + (Commutator[x, Commutator[x, y]] + Commutator[y, Commutator[y, x]])/12 - Commutator[y, Commutator[x, Commutator[x, y]]]/24;
composeSeriesSum[name_] := composeSeriesSum[name] = With[{c = First[composeFrame[name]], e = Last[composeFrame[name]]},
    Simplify[Coefficient[NonCommutativeExpand[composeBCH[name][I c composeAl . e, I c composeBe . e], composeAlgebra[name]], #]/(I c) & /@ e]];
composeSwap = {composeα -> composeβ, composeβ -> composeα};
composeDot[u_, v_] := u . composeEta . v;
composeLmat[A_, B_] := I (composeG[[A + 1, A + 1]] SparseArray[{A + 1, B + 1} -> 1, {5, 5}] - composeG[[B + 1, B + 1]] SparseArray[{B + 1, A + 1} -> 1, {5, 5}]);
composeSinhOverTheta[z_] := Hypergeometric0F1[3/2, z/4]; composeCoshTerm[z_] := Hypergeometric0F1[3/2, z/16]^2/2;
composeBoost[α_] := With[{v = I α . (composeLmat[#, 4] & /@ Range[0, 3])}, IdentityMatrix[5] + composeSinhOverTheta[composeDot[α, α]] v + composeCoshTerm[composeDot[α, α]] v . v];
composeThetaOverSinh[c_] := Hypergeometric2F1[1, 1, 3/2, (1 - c)/2];
composeExactSum["Snyder"][α_, β_] := With[{p = composeBoost[composeA α] . composeBoost[composeA β] . UnitVector[5, 5]}, composeThetaOverSinh[p[[5]]] {-p[[1]], p[[2]], p[[3]], p[[4]]}/composeA];
composePhi[x_] := Exp[x/2] Hypergeometric0F1[3/2, x^2/16];
composeExactSum["κ-Minkowski"][α_, β_] := Prepend[(Rest[α] Exp[β[[1]]/composeK] composePhi[α[[1]]/composeK] + Rest[β] composePhi[β[[1]]/composeK])/composePhi[(α[[1]] + β[[1]])/composeK], α[[1]] + β[[1]]];
composeKappaRep = {{{I/composeK, 0}, {0, 0}}, {{0, 1}, {0, 0}}};
composeChecks = {
   "5×5 matrices obey Snyder's relations" -> AllTrue[Flatten[Normal[composeRelations["Snyder"] /. {p_ ** q_ :> (p /. composeJ -> composeLmat) . (q /. composeJ -> composeLmat), composeJ -> composeLmat}]], # === 0 &],
   "2×2 matrices: e^X e^Y = exp(i(α ⊕ β)·x), exact κ sum" -> (Simplify[MatrixExp[I composeAl[[;; 2]] . composeKappaRep] . MatrixExp[I composeBe[[;; 2]] . composeKappaRep] -
        MatrixExp[I composeExactSum["κ-Minkowski"][composeAl, composeBe][[;; 2]] . composeKappaRep]] === {{0, 0}, {0, 0}}),
   "exact − series = O(5th order), Snyder" -> (Simplify[Normal[Series[composeExactSum["Snyder"][t composeAl, t composeBe] - (composeSeriesSum["Snyder"] /. {composeα[μ_] :> t composeα[μ], composeβ[μ_] :> t composeβ[μ]}), {t, 0, 4}]]] === {0, 0, 0, 0}),
   "exact − series = O(1/κ⁴), κ-Minkowski" -> (Simplify[Normal[Series[(composeExactSum["κ-Minkowski"][composeAl, composeBe] - composeSeriesSum["κ-Minkowski"]) /. composeK -> 1/ε, {ε, 0, 3}]]] === {0, 0, 0, 0}),
   "Snyder, (0, 5/2, 0, 0) ⊕ (0, 3/2, 0, 0) = (0, 4 − 2π, 0, 0) in units 1/a" -> (Simplify[composeExactSum["Snyder"][{0, 5/2, 0, 0}, {0, 3/2, 0, 0}] /. composeA -> 1] === {0, 4 - 2 Pi, 0, 0})};
composeSnyderSplit = With[{u = Array[composeU, 3], v = Array[composeV, 3], s = {composeDot[composeAl, composeAl], composeDot[composeBe, composeBe], composeDot[composeAl, composeBe]}},
   {u, v} /. First[SolveAlways[Thread[composeSeriesSum["Snyder"] - (composeSeriesSum["Snyder"] /. composeSwap) == (u . s) composeAl + (v . s) composeBe], Join[composeAl, composeBe]]]];
composeAssoc[name_, unit_, a_, b_, c_] := With[{f = Chop[N[composeExactSum[name][#1, #2] /. unit]] &}, Chop[f[f[a, b], c] - f[a, f[b, c]]]];
composeTriple = 3/5 {{1, 1/2, 0, 0}, {3/5, -4/5, 0, 0}, {1/2, 0, 1/2, 0}};
composeShow = {composeα[μ_] :> Subscript["α", μ], composeβ[μ_] :> Subscript["β", μ], composeK -> "κ", composeA -> "a"};
composePanel[name_, unit_, s_] := With[{pts = Thread[Join[composeAl, composeBe] -> s Join[{1, 1/2, 0, 0}, {3/5, -4/5, 0, 0}]]},
   With[{α = composeAl /. pts, β = composeBe /. pts},
    ListPlot[List /@ Chop[N[{α + β, composeSeriesSum[name] /. pts, composeSeriesSum[name] /. composeSwap /. pts, composeExactSum[name][α, β], composeExactSum[name][β, α]} /. unit]][[All, ;; 2]],
     PlotMarkers -> {{"\[FilledSquare]", 14}, {"\[EmptyCircle]", 16}, {"\[EmptyCircle]", 30}, {"+", 14}, {"\[Times]", 14}},
     PlotLegends -> {"α + β", "α ⊕ β, fourth order", "β ⊕ α, fourth order", "α ⊕ β, exact", "β ⊕ α, exact"},
     Epilog -> {Gray, Arrow[{{0, 0}, α[[;; 2]]}], Text["α", 0.55 α[[;; 2]], {0, -1.5}], Dashed, Arrow[{{0, 0}, β[[;; 2]]}], Text["β", 0.55 β[[;; 2]], {-1.5, 0}]},
     PlotRange -> s {{-0.1, 1.9}, {-1.1, 0.7}}, AspectRatio -> Automatic, Frame -> True, FrameLabel -> {Subscript["p", 0], Subscript["p", 1]},
     PlotLabel -> Row[{name, ",   s = ", s}], ImageSize -> 260]]];
composePanels = Table[composePanel[Sequence @@ m, s], {m, {{"Snyder", composeA -> 1}, {"κ-Minkowski", composeK -> 1}}}, {s, {0.3, 0.6, 0.9}}];
Labeled[Legended[Grid[Map[First, composePanels, {2}]], legendBelow[Last[composePanels[[2, 1]]]]],
  Style[Column[{
     Row[{"Snyder, fourth order:  α ⊕ β − β ⊕ α = (", TraditionalForm[Factor[composeSnyderSplit[[1]] . {Superscript["α", 2], Superscript["β", 2], "α·β"}] /. composeShow], ") α + (",
       TraditionalForm[Factor[composeSnyderSplit[[2]] . {Superscript["α", 2], Superscript["β", 2], "α·β"}] /. composeShow], ") β"}],
     Row[{"κ-Minkowski, fourth order:  α ⊕ β − β ⊕ α = ", TraditionalForm[Factor[composeSeriesSum["κ-Minkowski"] - (composeSeriesSum["κ-Minkowski"] /. composeSwap)] /. composeShow]}],
     Row[{"grouping, exact, α, β, γ = ", Row[composeTriple, ",  "], " in units 1/a or κ:  (α ⊕ β) ⊕ γ − α ⊕ (β ⊕ γ) = ", NumberForm[composeAssoc["Snyder", composeA -> 1, Sequence @@ composeTriple], 2], " (Snyder),  ", composeAssoc["κ-Minkowski", composeK -> 1, Sequence @@ composeTriple], " (κ-Minkowski)"}],
     If[AllTrue[Values[composeChecks], TrueQ], "checks passed: the 5×5 matrices obey Snyder's relations, the 2×2 product gives the exact κ sum, both exact sums match their series, and a spatial Snyder momentum wraps around",
      Row[{"checks failed: ", Row[Keys[Select[Association[composeChecks], Not @* TrueQ]], ", "]}]]}], 13, FontFamily -> "Helvetica"], Top]
```

The deformed sum moves away from $\alpha+\beta$ in both spacetimes, more so at larger $s$, and in both it depends on which momentum comes first. In Snyder's spacetime the two orders split by $-\frac{a^2}{2}\left(\alpha^2\beta-\beta^2\alpha+(\alpha\cdot\beta)(\beta-\alpha)\right)$, cubic in the momenta and zero when they are parallel: the order is recorded in the Lorentz factor that the product leaves behind. In $\kappa$-Minkowski spacetime the split is already quadratic, a spatial term proportional to $\alpha_0\beta_j-\alpha_j\beta_0$. The exact $\kappa$-Minkowski sums sit on the fourth-order points; the exact Snyder sums begin to separate from theirs at $s=0.6$ and clearly leave them at the largest $s$, where the momenta approach $1/a$ and the fifth-order term is no longer small. Grouping separates the two: adding three momenta in Snyder's spacetime depends on which pair is added first, because its momentum space is de Sitter space, a coset rather than a group, while in $\kappa$-Minkowski spacetime the momenta form a group and the grouping does not matter.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Determinant and trace rules proved at symbolic dimension

$A$ and $B$ are arbitrary complex $n\times n$ matrices, and $K$ is an arbitrary $m\times m$ matrix acting on a second system of $m$ levels; no entry and no value of $n$ or $m$ is given. Which of the textbook determinant and trace rules can be proved for every $n$ and $m$ at once?

The candidates are

$$
\det(AB)=\det A\,\det B,\quad \det e^{A}=e^{\operatorname{Tr}A},\quad \operatorname{Tr}(BAB^{-1})=\operatorname{Tr}A,\quad (AB)^{-1}=B^{-1}A^{-1},\quad \det(A\otimes K)=(\det A)^m(\det K)^n,\quad \operatorname{Tr}(A\otimes K)=\operatorname{Tr}A\,\operatorname{Tr}K,
$$

and two rules that are false in general, $\det(A+B)=\det A+\det B$ and $\operatorname{Tr}e^{A}=e^{\operatorname{Tr}A}$.

Each column tries to reduce the difference of the two sides to zero, with index symmetries only, then with the matrix-algebra identities by expansion and by simplification, all at general $n$ and $m$; the last column substitutes random complex matrices for every $n=2,3,4$ and $m=2,3$:

```wl
matIdDims = matIdA ∈ Matrices[{n, n}] && matIdB ∈ Matrices[{n, n}] && matIdK ∈ Matrices[{m, m}];
matIdRules = {{"det(AB) = det A det B", Det[matIdA . matIdB] - Det[matIdA] Det[matIdB]},
   {"det exp(A) = exp(Tr A)", Det[MatrixExp[matIdA]] - Exp[Tr[matIdA]]},
   {Row[{"Tr(B A ", Superscript["B", -1], ") = Tr A"}], Tr[matIdB . matIdA . Inverse[matIdB]] - Tr[matIdA]},
   {Row[{Superscript["(AB)", -1], " = ", Superscript["B", -1], Superscript["A", -1]}], Inverse[matIdA . matIdB] - Inverse[matIdB] . Inverse[matIdA]},
   {Row[{"det(A ⊗ K) = ", Superscript["(det A)", "m"], Superscript["(det K)", "n"]}], Det[KroneckerProduct[matIdA, matIdK]] - Det[matIdA]^m Det[matIdK]^n},
   {"Tr(A ⊗ K) = Tr A Tr K", Tr[KroneckerProduct[matIdA, matIdK]] - Tr[matIdA] Tr[matIdK]},
   {"det(A + B) = det A + det B", Det[matIdA + matIdB] - Det[matIdA] - Det[matIdB]},
   {"Tr exp(A) = exp(Tr A)", Tr[MatrixExp[matIdA]] - Exp[Tr[matIdA]]}};
matIdZeroQ = If[MatchQ[#, 0 | _SymbolicZerosArray], "0", "not 0"] &;
matIdNumericQ[expr_] := BlockRandom[SeedRandom[3]; AllTrue[Tuples[{{2, 3, 4}, {2, 3}}],
     Max[Abs[expr /. {n -> #[[1]], m -> #[[2]], matIdA -> RandomComplex[{-1 - I, 1 + I}, {#[[1]], #[[1]]}], matIdB -> RandomComplex[{-1 - I, 1 + I}, {#[[1]], #[[1]]}],
          matIdK -> RandomComplex[{-1 - I, 1 + I}, {#[[2]], #[[2]]}]}]] < 10^-9 &]];
Grid[Prepend[{#[[1]], matIdZeroQ[TensorReduce[#[[2]], Assumptions -> matIdDims]], matIdZeroQ[ArrayExpand[#[[2]], matIdDims]],
      matIdZeroQ[ArraySimplify[#[[2]], matIdDims]], If[matIdNumericQ[#[[2]]], "holds", "fails"]} & /@ matIdRules,
   {"rule", "TensorReduce", "ArrayExpand", "ArraySimplify", "random matrices"}],
  Frame -> All, Alignment -> {{Left, Center, Center, Center, Center}}, Spacings -> {2, 1}, BaseStyle -> {14, FontFamily -> "Helvetica"}]
```

Index symmetries alone settle only the trace of a Kronecker product, which is a pure index contraction. The matrix-algebra identities prove all six true rules for every $n$ and $m$, and leave the two false rules standing, as the random matrices confirm.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Energies of all-to-all exchange from Young diagrams

$n$ identical sites, each with $d$ levels, are coupled pairwise by the exchange $\hat P_{ij}$, which swaps the states of sites $i$ and $j$, with one coupling $J$ for every pair; for $d=2$, $\hat P_{ij}=\frac12(1+\hat{\vec\sigma}_i\cdot\hat{\vec\sigma}_j)$ is the Heisenberg exchange. What are the energies and their degeneracies for every $n$ and $d$?

$$
\hat H=J\sum_{i<j}\hat P_{ij}\quad\text{on}\quad(\mathbb C^d)^{\otimes n}=\bigoplus_{\lambda\vdash n}V_\lambda\otimes W_\lambda(d),
$$

where the sum runs over Young diagrams $\lambda$ with $n$ boxes (Schur-Weyl duality): $V_\lambda$ carries the permutations of the sites, with $\dim V_\lambda=f^\lambda$ standard tableaux, and $W_\lambda(d)$ the common unitaries $U^{\otimes n}$, with $\dim W_\lambda(d)=s_\lambda(d)$, a polynomial in $d$ that vanishes when $\lambda$ has more than $d$ rows. The sum of all transpositions acts on block $\lambda$ as its content sum, so

$$
E_\lambda=J\,c(\lambda),\qquad c(\lambda)=\sum_{(r,k)\in\lambda}(k-r),\qquad \text{block dimension } f^\lambda s_\lambda(d),
$$

with $(r,k)$ the row and column of each box. The degeneracy of a level $E=Jc$ is the sum of $f^\lambda s_\lambda(d)$ over all diagrams with content sum $c$; up to $n=5$ every diagram has its own content sum, and the first coincidences come at $n=6$: $c(4,1,1)=c(3,3)=3$ and, for the conjugate diagrams, $c(3,1,1,1)=c(2,2,2)=-3$.

The figure plots each predicted level, with degeneracy $f^\lambda s_\lambda(d)$, against the eigenvalues of the $d^n\times d^n$ matrix of $\hat H$ built from qudit SWAPs, energies in units of $J$, with the $n=4$ levels for general $d$:

```wl
permSumContent[λ_] := Total[Flatten[Table[k - r, {r, Length[λ]}, {k, λ[[r]]}]]];
permSumLevels[nn_, dd_] := Select[{permSumContent[#], TableauDimension[#] SchurDimension[#, dd]} & /@ IntegerPartitions[nn], Last[#] > 0 &];
permSumEigen[nn_, dd_] := permSumEigen[nn, dd] = Eigenvalues[N[Normal[Total[QuantumOperator["SWAP"[dd], #] & /@ Subsets[Range[nn], {2}]]["Matrix"]]]];
permSumNumeric[nn_, dd_] := Tally[Round[permSumEigen[nn, dd]]];
permSumPanel[dd_, nn_] := ListPlot[{permSumLevels[nn, dd], permSumNumeric[nn, dd]}, Filling -> {1 -> Axis}, PlotMarkers -> {{"\[FilledCircle]", 9}, {"\[EmptyCircle]", 20}},
   PlotLegends -> {Row[{"J c(λ), ", Superscript["f", "λ"], Subscript["s", "λ"], "(d)"}], "eigenvalues of H"}, PlotRange -> {{-nn (nn - 1)/2 - 1, nn (nn - 1)/2 + 1}, {-0.06, 1.1} Max[permSumLevels[nn, dd][[All, 2]]]},
   Frame -> True, FrameLabel -> {"E / J", "degeneracy"}, PlotLabel -> Row[{"d = ", dd, ",   n = ", nn}], ImageSize -> 250];
permSumPanels = AssociationThread[{2, 3, 4}, Outer[permSumPanel, {2, 3, 4}, {3, 4, 5}]];
permSumLabel = Style[Column[Append[Row[{"λ = ", #, ":   E = ", permSumContent[#], " J,   degeneracy ", TraditionalForm[Factor[TableauDimension[#] SchurDimension[#, d]]]}] & /@ IntegerPartitions[4],
     Row[{"every eigenvalue within ", Superscript[10, -8], " J of an integer: ", Max[Abs[# - Round[#]] &[Flatten[Outer[permSumEigen, {3, 4, 5}, {2, 3, 4}]]]] < 10^-8}]]], 13, FontFamily -> "Helvetica"];
With[{legendBelow = legendBelow, controlNotes = controlNotes, permSumPanels = permSumPanels, permSumLabel = permSumLabel},
 Manipulate[Labeled[Legended[Grid[{First /@ permSumPanels[dd]}], legendBelow[Last[permSumPanels[2][[1]]]]], permSumLabel, Top], Row[{Control[{{dd, 3, "d"}, Keys[permSumPanels], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"d = ", dd}], <|2 -> "Two-row diagrams only: no antisymmetric level for n ≥ 3.",
        3 -> "n = 3 gains its antisymmetric level; n = 4, 5 still lack it.",
        4 -> "Only n = 5 still lacks its antisymmetric level."|>[dd]}}]]}]]]
```

Every eigenvalue of $\hat H$ sits on a predicted level with the predicted degeneracy, in every panel. A level exists only when its diagram fits in $d$ rows, so the most negative energies appear one at a time as $d$ grows, the fully antisymmetric level $-n(n-1)/2$ only once $d\ge n$. The degeneracy of a diagram with $r$ rows carries the factors $(d-1)\cdots(d-r+1)$, so it vanishes for every $d<r$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Exchange symmetry of two spins from Young projectors

Two particles of spin $j$, each with $d=2j+1$ states, share the space $\mathbb C^d\otimes\mathbb C^d$, which splits into a part symmetric under exchanging the particles and a part antisymmetric under it; for $j=\frac12$ these are the triplet and the singlet. Which total spins $S$ lie in each part, for every $j$?

With $\hat P_{12}$ the operator that swaps the two particles and $\hat{\vec s}$ the spin-$j$ matrices of one particle, the two parts are the images of the Young projectors of the one-row and the one-column diagram with two boxes, and the total spin is the sum of the two spins:

$$
\hat P_{\{2\}}=\frac12\left(\mathbb 1+\hat P_{12}\right),\qquad \hat P_{\{1,1\}}=\frac12\left(\mathbb 1-\hat P_{12}\right),\qquad \hat{\vec S}=\hat{\vec s}\otimes\mathbb 1+\mathbb 1\otimes\hat{\vec s},\qquad \hat{\vec S}^{\,2}=S(S+1),\quad S=0,1,\dots,2j .
$$

The figure gives every total spin $S$ found among the eigenvalues of $\hat{\vec S}^{\,2}$ on the image of each projector, for $j=\frac12,1,\dots,3$; filled circles mark the symmetric part and open squares the antisymmetric part:

```wl
twoSpinOps[j_] := With[{m = Range[j, -j, -1]}, With[{sp = SparseArray[{i_, k_} /; i == k - 1 :> Sqrt[j (j + 1) - m[[k]] (m[[k]] + 1)], {2 j + 1, 2 j + 1}]},
   {(sp + Transpose[sp])/2, (sp - Transpose[sp])/(2 I), DiagonalMatrix[m]}]];
twoSpinS2[j_] := Total[MatrixPower[KroneckerProduct[#, IdentityMatrix[2 j + 1]] + KroneckerProduct[IdentityMatrix[2 j + 1], #], 2] & /@ twoSpinOps[j]];
twoSpinBlock[j_, shape_] := With[{d = 2 j + 1}, With[{basis = Orthogonalize[DeleteCases[RowReduce[
        Flatten[YoungProject[ArrayReshape[#, {d, d}], YoungTableau[shape]]] & /@ IdentityMatrix[d^2]], {0 ..}]]},
   Union[(Sqrt[1 + 4 #] - 1)/2 & /@ Eigenvalues[Conjugate[basis] . twoSpinS2[j] . Transpose[basis]]]]];
twoSpinJs = Range[1/2, 3, 1/2];
ListPlot[Table[Flatten[Table[{j, s}, {j, twoSpinJs}, {s, twoSpinBlock[j, shape]}], 1], {shape, {{2}, {1, 1}}}],
  PlotMarkers -> {{"\[FilledCircle]", 14}, {"\[EmptySquare]", 16}}, PlotRange -> {{0.25, 3.25}, {-0.3, 6.3}},
  PlotLegends -> {Row[{"image of ", Subscript["P", "{2}"], ", symmetric"}], Row[{"image of ", Subscript["P", "{1,1}"], ", antisymmetric"}]},
  GridLines -> {None, Range[0, 6]}, Frame -> True, FrameLabel -> {"spin j of each particle", "total spin S"},
  FrameTicks -> {{Range[0, 6], None}, {{#, TraditionalForm[#]} & /@ twoSpinJs, None}}, ImageSize -> 440]
```

The two parts alternate from the top: the symmetric part holds $S=2j,2j-2,\dots$ and the antisymmetric part $S=2j-1,2j-3,\dots$, so a total spin is symmetric under exchange exactly when $2j-S$ is even. For $j=\frac12$ this is the triplet $S=1$ and the singlet $S=0$. Two identical spin-1 bosons in an exchange-symmetric orbital state, as in an s-wave collision, can therefore meet only with total spin 0 or 2.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Splitting n qudits into Young-diagram blocks

The space of $n$ sites with $d$ levels each carries two commuting actions, the permutations of the sites and the same unitary $U$ on every site, and it splits into blocks labelled by Young diagrams $\lambda$ with $n$ boxes. A standard tableau $T$ of shape $\lambda$ numbers the boxes $1,\dots,n$ increasing along every row and down every column, and its Young projector $\hat P_T$ picks out one copy of the unitary group's representation $\lambda$. Do the projections $\hat P_T\psi$ of a state $\psi$ over all standard tableaux add back to $\psi$, for every $n$?

$$
(\mathbb C^d)^{\otimes n}=\bigoplus_{\lambda\vdash n}V_\lambda\otimes W_\lambda(d),\qquad \dim\left(V_\lambda\otimes W_\lambda(d)\right)=f^\lambda s_\lambda(d),\qquad \hat P_T=\frac{f^\lambda}{n!}\,\mathcal A_T\,\mathcal S_T,\qquad \sum_T\hat P_T\overset{?}{=}\mathbb 1,
$$

where $f^\lambda=\dim V_\lambda$ is the number of standard tableaux of shape $\lambda$, $s_\lambda(d)=\dim W_\lambda(d)$ is a polynomial in $d$ that vanishes when $\lambda$ has more than $d$ rows, $\mathcal S_T$ sums over the permutations within each row of $T$, and $\mathcal A_T$ sums over the permutations within each column with their signs. Each $\hat P_T$ is idempotent, $\hat P_T^2=\hat P_T$.

The label writes out the block sizes $f^\lambda\times s_\lambda(d)$ for $n=3$ at general $d$, and compares the excess of the sum at $n=5$ with products of projectors of two tableaux of the same shape, on an integer tensor with $d=5$, where every diagram with five boxes fits; the figure gives the part of a random real state $\psi$ that the sum misses, for $n=2,\dots,7$:

```wl
youngStandard[n_] := Select[Flatten[Function[λ, YoungTableau[TakeList[#, λ]] & /@ Permutations[Range[n]]] /@ IntegerPartitions[n]], StandardTableauQ];
youngMiss[n_, dd_] := With[{ψ = BlockRandom[SeedRandom[n + 10 dd]; RandomReal[{-1, 1}, ConstantArray[dd, n]]]},
   Norm[Flatten[Total[YoungProject[ψ, #] & /@ youngStandard[n]] - ψ]]/Norm[Flatten[ψ]]];
youngPairs = Map[YoungTableau, {{{{1, 3, 5}, {2, 4}}, {{1, 2, 3}, {4, 5}}}, {{{1, 4}, {2, 5}, {3}}, {{1, 2}, {3, 4}, {5}}}}, {2}];
youngExcess = With[{ψ = BlockRandom[SeedRandom[5]; RandomInteger[{-9, 9}, ConstantArray[5, 5]]]},
   Norm[Flatten[Total[YoungProject[ψ, #] & /@ youngStandard[5]] - ψ - Total[YoungProject[YoungProject[ψ, #2], #1] & @@@ youngPairs]]]];
youngShow[t_] := Grid[TableauRows[t], Frame -> All, ItemSize -> 1.2];
youngP[i_] := Subscript["P", Subscript["T", i]];
Labeled[ListPlot[Table[{n, youngMiss[n, dd]}, {dd, {2, 3}}, {n, 2, 7}], Joined -> True, PlotMarkers -> Automatic, PlotRange -> {{1.7, 7.3}, {-0.03, 1}},
   PlotLegends -> {"qubits, d = 2", "qutrits, d = 3"}, Frame -> True, FrameTicks -> {{Automatic, None}, {Range[2, 7], None}},
   FrameLabel -> {"number of sites n", Row[{"\[LeftDoubleBracketingBar]", Subscript["\[Sum]", "T"], Subscript["P", "T"], "\[Psi] \[Minus] \[Psi]\[RightDoubleBracketingBar] / \[LeftDoubleBracketingBar]\[Psi]\[RightDoubleBracketingBar]"}]}, ImageSize -> 440],
  Style[Column[{Row[{"n = 3:   ", Row[Row[{TableauDimension[#], " \[Times] ", TraditionalForm[Factor[SchurDimension[#, d]]]}] & /@ IntegerPartitions[3], "  +  "], "  =  ",
       TraditionalForm[Expand[Total[TableauDimension[#] SchurDimension[#, d] & /@ IntegerPartitions[3]]]]}],
     Row[{"n = 5:   ", Row[MapThread[Row[{Subscript["T", #1], " = ", youngShow[#2]}] &, {Range[4], Flatten[youngPairs]}], ",   "]}],
     Row[{"integer \[Psi], d = 5:   \[LeftDoubleBracketingBar]", Subscript["\[Sum]", "T"], Subscript["P", "T"], "\[Psi] \[Minus] \[Psi] \[Minus] ", youngP[1], youngP[2], "\[Psi] \[Minus] ", youngP[3], youngP[4], "\[Psi]\[RightDoubleBracketingBar] = ", youngExcess}]},
    Spacings -> 1.2], 13, FontFamily -> "Helvetica"], Top]
```

At $n=3$ the blocks hold $d^3$ states in all; for three qubits they are a spin-$\frac32$ quartet, two spin-$\frac12$ doublets and no antisymmetric state. Through $n=4$ the projections add back to the state, for qubits and for qutrits; from $n=5$ to $n=7$ a sizable part is missing. At $n=5$ the excess is exactly $\hat P_{T_1}\hat P_{T_2}\psi+\hat P_{T_3}\hat P_{T_4}\psi$, so $\sum_T\hat P_T=\mathbb 1+\hat P_{T_1}\hat P_{T_2}+\hat P_{T_3}\hat P_{T_4}$: two pairs of standard tableaux of the same shape whose projectors do not annihilate each other. The pair of shape $\{2,2,1\}$ needs three levels, so for qubits only the first product remains.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Dicke and W states from the symmetric Young projector

$n$ qubits start in a computational basis state $|x\rangle$ with $k$ excitations: $k$ sites in $|1\rangle$ and the rest in $|0\rangle$. A measurement asks whether the state is symmetric under every permutation of the sites, that is, it projects with the Young projector of the one-row diagram. With what probability does the state pass, and what comes out?

$$
\hat P_{\{n\}}=\frac{1}{n!}\sum_{\pi\in S_n}\hat\pi,\qquad |D_n^k\rangle=\binom{n}{k}^{-1/2}\sum_{y:\;k\text{ ones}}|y\rangle,\qquad \hat S_z|D_n^k\rangle=\left(\frac n2-k\right)|D_n^k\rangle,\qquad \hat{\vec S}^{\,2}|D_n^k\rangle=\frac n2\left(\frac n2+1\right)|D_n^k\rangle,
$$

where $\hat\pi$ permutes the sites, the sum runs over all $\binom nk$ strings $y$ with $k$ ones, $\hat{\vec S}=\frac12\sum_i\hat{\vec\sigma}_i$ is the total spin with $\hat\sigma_z|0\rangle=|0\rangle$, and $|D_n^1\rangle$ is the W state. The image of $\hat P_{\{n\}}$ is the spin-$\frac n2$ multiplet, $n+1$ states out of $2^n$, spanned by the Dicke states $|D_n^k\rangle$.

The figure gives the passing probability $\|\hat P_{\{n\}}|x\rangle\|^2$ as markers for $n=4,6,8$ and every $k$, with $\binom nk^{-1}$ as lines, and the label gives the normalized output for $n=5$, $k=1$:

```wl
dickeString[n_, k_] := Normal[SparseArray[Join[ConstantArray[2, k], ConstantArray[1, n - k]] -> 1, ConstantArray[2, n]]];
dickeOut[n_, k_] := Flatten[YoungProject[dickeString[n, k], YoungTableau[{n}]]];
dickeNs = {4, 6, 8};
dickeW = With[{v = dickeOut[5, 1]}, With[{pos = Flatten[Position[v, _?Positive]]},
    Row[{TraditionalForm[v[[First[pos]]]/Norm[v]], " (", Row[Ket[{StringJoin[ToString /@ IntegerDigits[# - 1, 2, 5]]}] & /@ pos, " + "], ")"}]]];
Labeled[ListLogPlot[Join[Table[{k, 1/Binomial[n, k]}, {n, dickeNs}, {k, 0, n}], Table[{k, Norm[dickeOut[n, k]]^2}, {n, dickeNs}, {k, 0, n}]],
   Joined -> {True, True, True, False, False, False}, PlotStyle -> ColorData[97] /@ {1, 2, 3, 1, 2, 3}, PlotMarkers -> {None, None, None, {Automatic, 11}, {Automatic, 11}, {Automatic, 11}},
   PlotLegends -> {Row[{"n = ", 4}], Row[{"n = ", 6}], Row[{"n = ", 8}], None, None, None}, PlotRange -> {{-0.3, 8.3}, {0.01, 1.5}},
   Frame -> True, FrameLabel -> {"number of excitations k", "probability to pass"}, ImageSize -> 440],
  Style[Column[{Row[{"markers: \[LeftDoubleBracketingBar]", Subscript["P", "{n}"], Ket[{"1\[Ellipsis]10\[Ellipsis]0"}], Superscript["\[RightDoubleBracketingBar]", 2], ",   lines: ", TraditionalForm[HoldForm[1/Binomial[n, k]]]}],
     Row[{"n = 5, k = 1:   ", Subscript["P", "{5}"], Ket[{"10000"}], " / \[LeftDoubleBracketingBar]\[CenterEllipsis]\[RightDoubleBracketingBar]  =  ", dickeW}]}, Spacings -> 1.2], 13, FontFamily -> "Helvetica"], Top]
```

The projector averages $|x\rangle$ over all its rearrangements, and each of the $\binom nk$ distinct strings with $k$ ones appears equally often, so the output is the Dicke state $|D_n^k\rangle$, the W state with amplitudes $1/\sqrt5$ for $n=5$, $k=1$, and the state passes with probability $\binom nk^{-1}$, as the markers confirm at every $n$ and $k$ plotted. Only $k=0$ and $k=n$, already symmetric, pass for sure; the probability is smallest at half filling, $k=n/2$, and falls there as $n$ grows.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The AKLT ring: from a matrix-product state to an exact ground state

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

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The entanglement profile of an Ising ring, and the bond dimension it needs

A ring of $n$ spins in its ground state is cut into a block of $\ell$ neighboring sites and the rest. How does the entanglement entropy $S(\ell)$ of the block depend on $\ell$, in the ordered phase, at the critical point and in the paramagnet, and what bond dimension $\chi$ does a matrix-product state of the ground state need? Keeping the $\chi$ largest Schmidt values at a cut discards the weight of the rest, and $\chi$ needed is the smallest number that keeps the discarded weight below $10^{-6}$.

With $Z_i$, $X_i$ the Pauli operators of site $i$ and $Z_{n+1}\equiv Z_1$, the transverse-field Ising ring is

$$
\hat H=-J\sum_{i=1}^{n}Z_iZ_{i+1}-h\sum_{i=1}^{n}X_i ,\qquad S(\ell)=-\operatorname{Tr}\rho_\ell\ln\rho_\ell ,
$$

with $\rho_\ell$ the reduced state of sites $1,\dots,\ell$. At the critical point $h=J$ conformal field theory predicts (Calabrese and Cardy 2004)

$$
S(\ell)=\frac c3\,\ln\!\Big[\frac n\pi\sin\frac{\pi\ell}{n}\Big]+s_1 ,
$$

with central charge $c$ and a constant $s_1$.

The ground state is found by exact diagonalization at $h/J=\frac12$, $1$ and $2$ and written as a matrix-product state with no truncation, and the Schmidt values at each bond give $S(\ell)$ and $\chi$. Top: the state for $n=16$, each bond drawn as thick as the $\chi$ it needs; bottom left: $S(\ell)$, with the critical profile fitted to the formula above; bottom right: $\chi$ at the middle cut for rings of $n=8$ to $18$:

```wl
epSite[n_, ops_Association] := KroneckerProduct @@ Table[Lookup[ops, k, IdentityMatrix[2, SparseArray]], {k, n}];
epH[n_, hJ_] := -Sum[epSite[n, <|i -> SparseArray[{{1, 0}, {0, -1}}], Mod[i, n] + 1 -> SparseArray[{{1, 0}, {0, -1}}]|>], {i, n}] - hJ Sum[epSite[n, <|i -> SparseArray[{{0, 1}, {1, 0}}]|>], {i, n}];
epGround[n_, hJ_] := First[Eigenvectors[-N[epH[n, hJ]], 1, Method -> {"Arnoldi", "Criteria" -> "RealPart"}]];
epStep[{_, r_}, _] := With[{m = ArrayReshape[r, {2 Length[r], Length[First[r]]/2}]},
   With[{svd = SingularValueDecomposition[m, Min[Dimensions[m]]]}, {svd[[1]], svd[[2]] . ConjugateTranspose[svd[[3]]]}]];
epMPS[n_, psi_] := With[{steps = Rest[FoldList[epStep, {None, {psi}}, Range[n - 1]]]},
   TensorNetwork[Join[{Transpose[steps[[1, 1]]]}, Transpose[ArrayReshape[#, {Length[#]/2, 2, Last[Dimensions[#]]}], {1, 3, 2}] & /@ steps[[2 ;;, 1]], {steps[[-1, 2]]}],
    Join[{{1, n + 1}}, Table[{i - 1, i, n + i}, {i, 2, n - 1}], {{n - 1, 2 n}}]]];
chiNeeded[s_, tol_] := Count[Reverse[Accumulate[Reverse[s^2]]], _?(# > tol &)];
epHs = {1/2, 1, 2}; epNames = {"ordered", "critical", "paramagnet"};
epMPS16 = epMPS[16, epGround[16, #]] & /@ epHs;
epChi = Table[chiNeeded[MPSSchmidtValues[mps, l], 10^-6], {mps, epMPS16}, {l, 15}];
epS = Table[MPSEntanglementEntropy[mps, l], {mps, epMPS16}, {l, 15}];
epFit = Fit[Transpose[{Log[(16/Pi) Sin[Pi Range[15]/16]], epS[[2]]}], {1, x}, x];
epDraw[k_] := Graphics[{
    MapIndexed[{ColorData[97][k], AbsoluteThickness[1 + 1.2 #1], Line[{{First[#2], 0}, {First[#2] + 1, 0}}], Black, Text[Style[#1, 9], {First[#2] + 0.5, 0.45}]} &, epChi[[k]]],
    Table[{GrayLevel[0.5], Line[{{i, 0}, {i, -0.6}}], EdgeForm[GrayLevel[0.3]], White, Disk[{i, 0}, 0.22]}, {i, 16}]},
   PlotLabel -> Row[{epNames[[k]], ",  h/J = ", epHs[[k]]}], ImageSize -> 560, PlotRange -> {{0.4, 16.6}, {-0.8, 0.8}}];
epChain = Labeled[Column[epDraw /@ Range[3], Spacings -> 1], Style[Row[{"n = 16: each bond drawn as thick as the bond dimension that keeps the discarded weight below ", Superscript[10, -6]}], 12, FontFamily -> "Helvetica"], Top];
epProfile = Legended[ListPlot[Append[Transpose[{Range[15], #}] & /@ epS, Table[{l, epFit /. x -> Log[(16/Pi) Sin[Pi l/16]]}, {l, 1, 15, 0.1}]],
   Joined -> {False, False, False, True}, PlotMarkers -> {Automatic, Automatic, Automatic, None}, PlotStyle -> {Automatic, Automatic, Automatic, Dashed},
   PlotLegends -> Placed[PointLegend[Automatic, Row[{"h/J = ", Style[TraditionalForm[#], FractionBoxOptions -> {Beveled -> True}]}] & /@ epHs, LegendLayout -> {"Row", 1}], {0.5, 0.47}],
   Epilog -> Text[Style["ln 2", 10, GrayLevel[0.35]], {0.15, Log[2]}, {-1, -1.1}], AspectRatio -> 1/2,
   GridLines -> {Automatic, Append[Range[0, 0.8, 0.2], {Log[2], Directive[GrayLevel[0.4], Dashed]}]}, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin], Frame -> True, FrameLabel -> {Row[{"block size ", Style["\[ScriptL]", FontFamily -> "Times"]}], Row[{"entanglement entropy S(", Style["\[ScriptL]", FontFamily -> "Times"], ")"}]}, PlotRange -> {0, 0.85}, PlotLabel -> "n = 16", ImageSize -> 330], Placed[LineLegend[{Directive[ColorData[97][4], Dashed]}, {Row[{"(c/3) ln[(n/\[Pi]) sin(\[Pi]", Style["\[ScriptL]", FontFamily -> "Times"], "/n)] + ", Subscript["s", 1], ", c = ", NumberForm[3 Coefficient[epFit, x], 2]}]}], Below]];
epNs = {8, 10, 12, 14, 16, 18};
epGrowth = Table[chiNeeded[MPSSchmidtValues[epMPS[n, epGround[n, hJ]], n/2], 10^-6], {hJ, epHs}, {n, epNs}];
epScale = ListPlot[Transpose[{epNs, #}] & /@ epGrowth, Joined -> True, PlotMarkers -> Automatic, PlotRange -> {0, 15}, AspectRatio -> 1/2,
   PlotLegends -> Placed[LineLegend[Automatic, Row[{"h/J = ", Style[TraditionalForm[#], FractionBoxOptions -> {Beveled -> True}]}] & /@ epHs, LegendMarkers -> Automatic, LegendLayout -> {"Row", 1}], {0.55, 0.2}],
   GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin], Frame -> True, FrameLabel -> {"ring size n", "bond dimension at the middle cut"}, PlotLabel -> Row[{"bond dimension needed (discarded weight < ", Superscript[10, -6], ")"}], ImageSize -> 330];
Column[{epChain, Row[{epProfile, Spacer[30], epScale}]}, Alignment -> Center, Spacings -> 2]
```

In the ordered phase and in the paramagnet the entropy hardly depends on $\ell$, so the bonds stop thickening a few sites in from the ends and $\chi$ at the middle cut levels off as the ring grows: it stays at 6 in the ordered phase and reaches 6 by $n=10$ in the paramagnet. At $h/J=\frac12$ the entropy sits near $\ln2$, the one bit of a state close to the cat state $\frac1{\sqrt2}(|{\uparrow\cdots\uparrow}\rangle+|{\downarrow\cdots\downarrow}\rangle)$ that the symmetric ground state of a finite ring forms; at $h/J=2$ it stays small. At the critical point the entropy follows the conformal profile with $c$ close to $\frac12$, the central charge of the Ising critical point, and the bonds keep thickening toward the middle: over the sizes shown, the bond dimension a critical chain needs grows with the system, while that of a gapped chain does not.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Truncating a quenched Ising chain: does the error equal the discarded Schmidt weight?

An open chain of $n$ spins starts in $|0\cdots0\rangle$ and evolves under the critical Ising Hamiltonian. At time $t$ its matrix-product state is cut to bond dimension $\chi$ at every bond. How fast does the infidelity $1-F$ fall with $\chi$, and does it equal the Schmidt weight the cuts discard?

With $\hbar=1$, $Z_i$, $X_i$ the Pauli operators of site $i$, and $\lambda^{(k)}_1\ge\lambda^{(k)}_2\ge\dots$ the Schmidt values of $|\psi(t)\rangle$ at the bond between sites $k$ and $k+1$,

$$
\hat H=-J\sum_{i=1}^{n-1}Z_iZ_{i+1}-J\sum_{i=1}^{n}X_i ,\qquad |\psi(t)\rangle=e^{-i\hat Ht}|0\cdots0\rangle ,\qquad
F=|\langle\psi(t)|\psi_\chi\rangle|^2 ,\qquad \varepsilon_\chi=\sum_{k=1}^{n-1}\sum_{\alpha>\chi}\big(\lambda^{(k)}_\alpha\big)^2 ,
$$

where $|\psi_\chi\rangle$ is the normalized truncated state. The truncation sweeps from left to right and keeps the $\chi$ largest singular values at each bond. Those are the Schmidt values only when every tensor to the right of the bond is an isometry, the right-canonical form, so the state is brought to that form first.

The state of $n=14$ spins is computed exactly at $Jt=\frac12$, $1$ and $2$; filled circles are $1-F$ after truncation from the right-canonical form, the dashed line is $\varepsilon_\chi$, and open circles are $1-F$ when the same sweep starts from the left-canonical form:

```wl
qtN = 14;
qtSite[ops_Association] := KroneckerProduct @@ Table[Lookup[ops, k, IdentityMatrix[2, SparseArray]], {k, qtN}];
qtH = -Sum[qtSite[<|i -> SparseArray[{{1, 0}, {0, -1}}], i + 1 -> SparseArray[{{1, 0}, {0, -1}}]|>], {i, qtN - 1}] - Sum[qtSite[<|i -> SparseArray[{{0, 1}, {1, 0}}]|>], {i, qtN}];
qtStep[{_, r_}, _] := With[{m = ArrayReshape[r, {2 Length[r], Length[First[r]]/2}]},
   With[{svd = SingularValueDecomposition[m, Min[Dimensions[m]]]}, {svd[[1]], svd[[2]] . ConjugateTranspose[svd[[3]]]}]];
qtMPS[psi_] := With[{steps = Rest[FoldList[qtStep, {None, {psi}}, Range[qtN - 1]]]},
   TensorNetwork[Join[{Transpose[steps[[1, 1]]]}, Transpose[ArrayReshape[#, {Length[#]/2, 2, Last[Dimensions[#]]}], {1, 3, 2}] & /@ steps[[2 ;;, 1]], {steps[[-1, 2]]}],
    Join[{{1, qtN + 1}}, Table[{i - 1, i, qtN + i}, {i, 2, qtN - 1}], {{qtN - 1, 2 qtN}}]]];
qtPanel[Jt_] := With[{left = qtMPS[MatrixExp[-I N[Jt] qtH, N[UnitVector[2^qtN, 1]]]]},
   With[{right = MPSCanonicalForm[left, "Right"], schmidt = Table[MPSSchmidtValues[left, k], {k, qtN - 1}]},
    ListLogPlot[Select[#, Last[#] > 10^-13 &] & /@ {
       Table[{chi, 1 - Abs[MPSOverlap[MPSTruncate[right, chi], left]]^2}, {chi, 12}],
       Table[{chi, Total[Total[Drop[#, UpTo[chi]]^2] & /@ schmidt]}, {chi, 12}],
       Table[{chi, 1 - Abs[MPSOverlap[MPSTruncate[left, chi], left]]^2}, {chi, 12}]},
     Joined -> {False, True, False}, PlotStyle -> {Automatic, Dashed, Automatic}, PlotMarkers -> {{"\[FilledCircle]", 10}, None, {"\[EmptyCircle]", 14}},
     PlotLegends -> {"1 \[Minus] F, right-canonical", Row[{Subscript["\[CurlyEpsilon]", "\[Chi]"], ", discarded weight"}], "1 \[Minus] F, left-canonical"},
     PlotRange -> {10^-13, 2}, Frame -> True, FrameLabel -> {"\[Chi]", "error"}, PlotLabel -> Row[{"J t = ", Jt}], ImageSize -> 300]]];
qtPanels = qtPanel /@ {1/2, 1, 2};
Legended[PlotGrid[{First /@ qtPanels}, ImageSize -> 900], legendBelow[Last[First[qtPanels]]]]
```

From the right-canonical form the infidelity sits on, or just below, the summed discarded weight at every $\chi$ and every time, so the Schmidt values predict the error before any truncation is done. The error falls steeply with $\chi$, and the later the time, the more slowly: the entanglement the quench builds up raises the bond dimension a given accuracy needs. Started from the left-canonical form, where the singular values the sweep sees are not the Schmidt values, the same bond dimensions lose most of the state.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### What it costs to compute the norm of a matrix-product state

A matrix-product state on $n$ sites with physical dimension $d$ and bond dimension $\chi$ has the norm $\langle\psi|\psi\rangle$, a closed network of $2n$ tensors. In which order should it be contracted, and how does the cost of the cheapest order grow with $n$ and $\chi$, compared with first building the $d^n$ amplitudes?

With $A^{(k)}$ the tensor of site $k$, bond indices $a_k$ of range $\chi$ and physical indices $m_k$ of range $d$,

$$
\langle\psi|\psi\rangle=\sum_{\{a\},\{a'\},\{m\}}A^{(1)}_{a_1m_1}A^{(2)}_{a_1a_2m_2}\cdots A^{(n)}_{a_{n-1}m_n}\;\bar A^{(1)}_{a'_1m_1}\bar A^{(2)}_{a'_1a'_2m_2}\cdots\bar A^{(n)}_{a'_{n-1}m_n} .
$$

Contracting two tensors costs the product of the ranges of all their indices, in multiply-adds; the cost of an order is the sum over its steps. Sweeping a $\chi\times\chi$ boundary matrix through the chain, one ket tensor and one bra tensor at a time, costs $2d\chi^3$ per site.

Only the shapes of the tensors decide the order, so the tensors are left as symbols. For $d=2$ and $\chi=4$ and $16$, filled circles are the cost of the cheapest order found by exhaustive search, open circles the cost of contracting the ket and the bra into $d^n$ amplitudes each and then taking their product, both divided by $2d\chi^3$; the dashed line is $n$:

```wl
ncNet[n_, chi_, d_] := TensorNetwork[Join @@ Table[Join[{ArraySymbol[s, {chi, d}]}, ConstantArray[ArraySymbol[s, {chi, chi, d}], n - 2], {ArraySymbol[s, {chi, d}]}], {s, {"A", "Abar"}}],
   Join @@ Table[Join[{{o + 1, 2 n - 1}}, Table[{o + i - 1, o + i, 2 n - 2 + i}, {i, 2, n - 1}], {{o + n - 1, 3 n - 2}}], {o, {0, n - 1}}], {}];
ncCost[net_, path_] := With[{dim = net["IndexDimensions"]},
   First[Fold[Function[{acc, step}, With[{all = Union @@ acc[[2]][[step]], rest = Delete[acc[[2]], List /@ step]},
       {acc[[1]] + Times @@ Lookup[dim, all], Append[rest, Select[all, MemberQ[Catenate[rest], #] &]]}]], {0, net["Hyperedges"]}, path]]];
ncVectorFirst[n_] := Join[{{1, 2}}, Table[{1, 2 n - k}, {k, n - 2}], {{1, 2}}, Table[{1, n - k + 1}, {k, n - 2}], {{1, 2}}];
ncPanel[chi_] := With[{ns = Range[4, 24, 2]},
   ListPlot[{Table[{n, ncCost[ncNet[n, chi, 2], OptimalContractionPath[ncNet[n, chi, 2], Method -> "flops"]]/(4 chi^3)}, {n, ns}],
     Table[{n, ncCost[ncNet[n, chi, 2], ncVectorFirst[n]]/(4 chi^3)}, {n, ns}], Table[{n, n}, {n, MinMax[ns]}]},
    Joined -> {False, False, True}, PlotStyle -> {Automatic, Automatic, Dashed}, PlotMarkers -> {{"\[FilledCircle]", 10}, {"\[EmptyCircle]", 14}, None},
    PlotLegends -> {"cheapest order", Row[{"amplitudes first"}], TraditionalForm[HoldForm[n]]}, PlotRange -> {0, 30}, Frame -> True,
    FrameLabel -> {"n", Row[{"cost / ", TraditionalForm[HoldForm[2 d \[Chi]^3]]}]}, PlotLabel -> Row[{"\[Chi] = ", chi, ",  d = 2"}], ImageSize -> 340]];
ncPanels = ncPanel /@ {4, 16};
Legended[PlotGrid[{First /@ ncPanels}, ImageSize -> 680], legendBelow[Last[First[ncPanels]]]]
```

Once the chain is long enough that $\chi\le d^{n/2}$, the cheapest order runs parallel to the dashed line: each added site costs exactly $2d\chi^3$, so the norm costs time linear in $n$ and cubic in $\chi$. Building the amplitudes first costs about as much only on the shortest chains; its cost, divided by $2d\chi^3$, grows as $d^n/\chi$ and leaves the plot within a few sites, later for the larger $\chi$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### How close GHZ and W states come to a product state

The geometric measure of entanglement asks how far a state is from the nearest product state. For the $n$-qubit GHZ and W states, what is the largest overlap $\Lambda^2$ with any product state, and how does it depend on $n$?

$$
|\mathrm{GHZ}_n\rangle=\frac{|0\cdots0\rangle+|1\cdots1\rangle}{\sqrt2},\qquad |W_n\rangle=\frac{|10\cdots0\rangle+|010\cdots0\rangle+\dots+|0\cdots01\rangle}{\sqrt n},\qquad
\Lambda^2(\psi)=\max_{\phi_1,\dots,\phi_n}\big|\langle\phi_1\cdots\phi_n|\psi\rangle\big|^2 ,
$$

where the overlap is the contraction $\langle\phi_1\cdots\phi_n|\psi\rangle=\sum_{i_1\dots i_n}\bar\phi^{(1)}_{i_1}\cdots\bar\phi^{(n)}_{i_n}\,\psi_{i_1\cdots i_n}$. Both states are symmetric under exchange of qubits, so a nearest product state can be taken symmetric, $|\phi\rangle^{\otimes n}$ (Hübener et al. 2009), and since their amplitudes are nonnegative, $|\phi\rangle=\cos\frac\theta2|0\rangle+\sin\frac\theta2|1\rangle$ with $0\le\theta\le\pi$.

The overlap is contracted exactly for general $\theta$ and maximized exactly for $n=2,\dots,8$; the labels give the exact maxima, and the dashed line is $1/e$:

```wl
geoGHZ[n_] := ArrayReshape[UnitVector[2^n, 1] + UnitVector[2^n, 2^n], ConstantArray[2, n]]/Sqrt[2];
geoW[n_] := ArrayReshape[Total[UnitVector[2^n, 2^# + 1] & /@ Range[0, n - 1]], ConstantArray[2, n]]/Sqrt[n];
geoOverlap[psi_] := With[{n = ArrayDepth[psi]},
   ActivateTensors[EinsteinSummation[Append[List /@ Range[n], Range[n]] -> {}, Append[ConstantArray[{Cos[\[Theta]/2], Sin[\[Theta]/2]}, n], psi]]]];
geoMax[psi_] := RootReduce[First[Maximize[{geoOverlap[psi]^2, 0 <= \[Theta] <= Pi}, \[Theta]]]];
geoTab = Table[{n, geoMax[geoGHZ[n]], geoMax[geoW[n]]}, {n, 2, 8}];
ListPlot[{geoTab[[All, {1, 2}]], Callout[{#1, #3}, TraditionalForm[#3], Below] & @@@ geoTab, {{2, 1/E}, {8, 1/E}}},
  Joined -> {False, False, True}, PlotStyle -> {Automatic, Automatic, Dashed}, PlotMarkers -> {{"\[FilledSquare]", 10}, {"\[FilledCircle]", 10}, None},
  PlotLegends -> {Row[{"|", Subscript["GHZ", "n"], "\[RightAngleBracket]"}], Row[{"|", Subscript["W", "n"], "\[RightAngleBracket]"}], TraditionalForm[HoldForm[1/E]]}, PlotRange -> {0.3, 0.55},
  Frame -> True, FrameLabel -> {"n", TraditionalForm[HoldForm[\[CapitalLambda]^2]]}, ImageSize -> 460]
```

The GHZ state reaches overlap exactly $\frac12$ for every $n$. The W state's maxima are exactly $\big(\frac{n-1}n\big)^{n-1}$, namely $\frac49,\frac{27}{64},\frac{256}{625},\dots$, falling toward $1/e$, so for every $n\ge3$ the W state is farther from all product states than the GHZ state, and at $n=2$ both are the same Bell state with $\Lambda^2=\frac12$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### How much entanglement each tensor-network family can carry

A tensor-network state of fixed bond dimension $\chi$ can hold only so much entanglement between a region $A$ of its sites and the rest. How does that maximum grow with the number of sites $|A|$ for a matrix-product state on a chain, a binary tree tensor network over a chain, and a projected entangled-pair state (PEPS) on a square grid?

Any cut through the network that separates the physical legs of $A$ from the others bounds the Schmidt rank by the product of the dimensions of the legs it crosses. With every leg, bond or physical, of dimension $\chi$,

$$
S(A)\le|\gamma_A|\,\ln\chi ,
$$

where $|\gamma_A|$ is the smallest number of legs any such cut crosses, the minimal cut.

The minimal cut is the maximum flow from the legs of $A$ to the rest, with one unit of capacity per leg. It is computed for a chain of 128 sites and a tree with 128 leaves, with $A$ a block of $|A|=1,2,4,\dots,64$ neighboring sites, and for a $16\times16$ PEPS with $A$ an $\ell\times\ell$ square, each averaged over every position of $A$ that does not touch the edge of the network; the dashed line is the perimeter of the square, $4\sqrt{|A|}$:

```wl
mcCut[edges_, region_] := With[{holders = GroupBy[Catenate[MapIndexed[Thread[#1 -> First[#2]] &, edges]], First -> Last]},
   With[{bonds = Values[Select[holders, Length[#] == 2 &]], phys = Keys[Select[holders, Length[#] == 1 &]]},
    FindMaximumFlow[Graph[Join[UndirectedEdge @@@ bonds, UndirectedEdge[First[holders[#]], {"leg", #}] & /@ phys,
       UndirectedEdge["A", {"leg", #}] & /@ region, UndirectedEdge[{"leg", #}, "rest"] & /@ Complement[phys, region]],
      EdgeCapacity -> Join[ConstantArray[1, Length[bonds] + Length[phys]], ConstantArray[Infinity, Length[phys]]]], "A", "rest"]]];
mcLegs[edges_] := Sort[Keys[Select[Counts[Catenate[edges]], # == 1 &]]];
mcBlocks[edges_] := With[{legs = mcLegs[edges]}, Table[{l, Mean[Table[mcCut[edges, legs[[a ;; a + l - 1]]], {a, 2, Length[legs] - l}]]}, {l, 2^Range[0, 6]}]];
mcMPS = mcBlocks[RandomTensorNetwork["MPS"[128, 2, 2]]["Hyperedges"]];
mcTree = mcBlocks[Select[RandomTensorNetwork["TTN"[8, 2, 2]]["Hyperedges"], Length[#] > 1 &]];
mcPEPS = With[{edges = RandomTensorNetwork["PEPS"[{16, 16}, 2, 2]]["Hyperedges"]}, With[{grid = Partition[mcLegs[edges], 16]},
    Table[{l^2, Mean[Catenate[Table[mcCut[edges, Catenate[grid[[r ;; r + l - 1, c ;; c + l - 1]]]], {r, 2, 16 - l}, {c, 2, 16 - l}]]]}, {l, 8}]]];
ListLogLinearPlot[{mcMPS, mcTree, mcPEPS, Table[{a, 4 Sqrt[a]}, {a, 1, 64}]}, Joined -> True, PlotStyle -> {Automatic, Automatic, Automatic, Dashed},
  PlotMarkers -> {Automatic, Automatic, Automatic, None}, PlotLegends -> {"matrix-product state", "binary tree", "PEPS, square region", TraditionalForm[HoldForm[4 Sqrt[Abs[A]]]]},
  Frame -> True, FrameLabel -> {"|A|", Row[{"|", Subscript["\[Gamma]", "A"], "|"}]}, ImageSize -> 460]
```

The three families separate by how their cuts grow. A block of two or more sites inside a matrix-product state is cut by exactly two bonds, whatever its size, so the state carries at most $2\ln\chi$: enough for a gapped chain, whose entropy saturates, but not for a critical chain, whose entropy grows as $\ln|A|$. The tree's cut grows by about the same amount each time the block doubles, the logarithmic growth of a critical chain. The PEPS cut is the perimeter $4\sqrt{|A|}$ for every square from $4\times4$ up, and smaller squares are cut more cheaply through their own physical legs: the area law of a gapped two-dimensional ground state.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

## Pulses and hardware models

The examples in this section model superconducting qubits as hardware. A transmon is an anharmonic oscillator, so a fast π pulse leaks into its third level unless a DRAG correction is added; two coupled transmons make a CZ gate; pulse area sets the rotation; the dispersive readout separates two pointer states; the qubit frequency depends on the offset charge less and less as the Josephson energy grows; and on IQCC's Arbel processor a measurement can trigger a π pulse within the same shot, which resets a qubit far faster than waiting for it to decay; a Ramsey run and a Hahn echo on the same Arbel qubit tell the slow drift of its frequency apart from faster dephasing. QF evolves the pulse Hamiltonians, the TransmonLab and QUALink paclets supply readout models and pulse programs, QUALink also runs those programs on Arbel, and WL's Mathieu functions give the exact transmon spectrum.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Leakage of a fast π pulse on a transmon

A transmon is an anharmonic oscillator, frequency $\omega_q$ and anharmonicity $\alpha<0$, so its $|1\rangle\to|2\rangle$ transition sits only $|\alpha|$ below the qubit transition. A π pulse of length $\tau$, detuned by $\delta$ from the qubit, is meant to flip $|0\rangle$ to $|1\rangle$, and a DRAG term of strength $\lambda$ adds a second quadrature that follows the slope of the envelope. Where does the population end up after the pulse: outside the qubit, or left in $|0\rangle$?

For a typical transmon, $E_J/E_C=50$ and $E_C/h=250$ MHz, TransmonLab draws the circuit and gives its lowest levels, drawn in the cosine potential of the junction:

```wl
(* E_J/E_C = 50 and E_C/h = 250 MHz, a typical transmon; energies in units of E_C *)
{tmRatio, tmEC} = {50, 0.25};
tmSpec = TransmonSpectrum[tmRatio, 4];
tmLevels = Min[Eigenvalues[N[CPBHamiltonian[tmRatio, 0, 20]]]] + tmSpec["Eigenvalues"];
tmCross[e_] := ArcCos[-e/tmRatio];
tmGHz[x_] := Row[{NumberForm[tmEC x, 3], " GHz"}];
tmLevelPlot = Show[Plot[-tmRatio Cos[φ], {φ, -2.2, 2.2}, PlotStyle -> GrayLevel[0.6]],
   Graphics[{MapIndexed[{ColorData[97][1], AbsoluteThickness[2], Line[{{-tmCross[#1], #1}, {tmCross[#1], #1}}],
        GrayLevel[0.5], Text[Style[Row[{"|", First[#2] - 1, "\[RightAngleBracket]"}], 12], {tmCross[#1] + 0.06, #1}, {-1, 0}]} &, tmLevels],
     Arrowheads[0.04], ColorData[97][2], Arrow[{{-0.12, tmLevels[[1]]}, {-0.12, tmLevels[[2]]}}], ColorData[97][4], Arrow[{{0.12, tmLevels[[2]]}, {0.12, tmLevels[[3]]}}],
     GrayLevel[0.5], Text[Style[Row[{Subscript["\[Omega]", "01"], "/2\[Pi] = ", tmGHz[tmSpec["Frequency"]]}], 11], {-0.3, Mean[tmLevels[[;; 2]]]}, {1, 0}],
     Text[Style[Row[{Subscript["\[Omega]", "12"], "/2\[Pi] = ", tmGHz[tmSpec["Frequency"] + tmSpec["Anharmonicity"]]}], 11], {0.3, Mean[tmLevels[[2 ;; 3]]]}, {-1, 0}]}],
   PlotRange -> {{-2.2, 2.2}, {-52, tmLevels[[4]] + 6}}, Axes -> False, Frame -> True, FrameLabel -> {"phase \[CurlyPhi] across the junction", Row[{"energy / ", Subscript["E", "C"]}]},
   PlotLabel -> Row[{Subscript["E", "J"], "/", Subscript["E", "C"], " = ", tmRatio, ",  \[Alpha]/2\[Pi] = ", tmGHz[tmSpec["Anharmonicity"]]}], ImageSize -> 250];
Grid[{{TransmonCircuitPlot["Circuit", Background -> White, ImageSize -> 550], tmLevelPlot}}, Spacings -> 2, Alignment -> Center]
```

The model below keeps only the lowest levels of this spectrum, through the qubit frequency $\omega_q$ and the anharmonicity $\alpha$, which is close to $-E_C$. With $\hbar=1$, the driven transmon and its form in the frame rotating at the drive frequency $\omega_d=\omega_q-\delta$, after the rotating-wave approximation, are

$$
\hat H=\omega_q \hat b^\dagger \hat b+\frac{\alpha}{2}\hat b^{\dagger2}\hat b^2+\left[\Omega(t)\cos\omega_d t-\frac{\lambda\dot\Omega(t)}{\alpha}\sin\omega_d t\right](\hat b+\hat b^\dagger)\;\longrightarrow\;\frac{\alpha}{2}\hat b^{\dagger2}\hat b^2+\delta\,\hat b^\dagger \hat b+\frac{\Omega(t)}{2}(\hat b+\hat b^\dagger)-\frac{\lambda\dot\Omega(t)}{2\alpha}\,i(\hat b^\dagger-\hat b),
$$

with the raised-cosine envelope $\Omega(t)=\frac{\pi}{\tau}\left(1-\cos\frac{2\pi t}{\tau}\right)$, whose area is $\pi$, and the oscillator kept to its five lowest levels.

Starting from $|0\rangle$, the figure plots the leakage $P(n\ge2)$ (solid) and the population left in $|0\rangle$, $P(0)$ (dashed), during the pulse, whose envelope is drawn in gray, and lists the leakage left at the end; times and frequencies are in units of $|\alpha|$:

```wl
dragB = AnnihilationOperator[5]; dragN = SuperDagger[dragB] @ dragB;
dragEnvelope[τ_] := Pi/τ (1 - Cos[2 Pi t/τ]);
dragH[α_, τ_, λ_, δ_] := α/2 (dragN @ dragN - dragN) + δ dragN + dragEnvelope[τ]/2 (dragB + SuperDagger[dragB]) -
    λ D[dragEnvelope[τ], t]/(2 α) I (SuperDagger[dragB] - dragB);
dragB2 = AnnihilationOperator[2];
dragPops[τ_, λ_, δ_] := QuantumEvolve[dragH[-1, τ, λ, δ], FockState[0, 5], {t, 0, τ}][t]["ProbabilitiesList"];
dragλs = {0, 0.5, 1};
dragPercent[x_] := If[x >= 10^-4, Row[{NumberForm[100 x, 2], "%"}], Row[{NumberForm[ScientificForm[100 x, 1]], "%"}]];
dragPanel[τ_, δ_] := With[{pops = dragPops[τ, #, δ] & /@ dragλs},
   Show[LogPlot[Evaluate[Total[#[[3 ;;]]] & /@ pops], {t, 0, τ}, PlotRange -> All, PlotLegends -> (Row[{"λ = ", #}] & /@ dragλs)],
    LogPlot[Evaluate[First /@ pops], {t, 0, τ}, PlotRange -> All, PlotStyle -> Dashed],
    PlotRange -> {Log[10^-9], Log[2]}, Frame -> True, GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.5, 0.35], Thin],
    Prolog -> With[{pts = Table[{s, Log[10^-9] - Log[10^-9] (1 - Cos[2 Pi s/τ])/2}, {s, 0, τ, τ/200}]},
      {{Opacity[0.12], GrayLevel[0.5], Polygon[Join[{{0, Log[10^-9]}}, pts, {{τ, Log[10^-9]}}]]}, {GrayLevel[0.5, 0.6], AbsoluteThickness[0.8], Line[pts]}}],
    FrameLabel -> {"|α| t", "population"},
    Epilog -> Inset[Style[Column[Prepend[MapThread[Style[Row[{"λ = ", #1, ":  ", dragPercent[Total[#2[[3 ;;]]] /. t -> τ]}], #3] &,
         {dragλs, pops, ColorData[97] /@ Range[3]}], "leaked at the end"], Alignment -> Center, Spacings -> 0.2], 10, FontFamily -> "Helvetica"],
      Scaled[{0.5, 0.04}], {Center, Bottom}], PlotLabel -> Row[{"δ/|α| = ", δ}], ImageSize -> 300]];
dragPanels = AssociationThread[{5, 10, 20}, Outer[dragPanel, {5, 10, 20}, {-0.05, 0, 0.05}]];
With[{legendBelow = legendBelow, controlNotes = controlNotes, dragPanels = dragPanels},
 Manipulate[Legended[PlotGrid[{First /@ dragPanels[τv]}, ImageSize -> 700], Placed[Row[{First[legendBelow[Last[dragPanels[5][[1]]]]], Spacer[30],
     LineLegend[{Directive[Gray], Directive[Gray, Dashed], Directive[GrayLevel[0.5, 0.6], AbsoluteThickness[0.8]]}, {"leakage P(n \[GreaterEqual] 2)", "left in |0\[RightAngleBracket]", "pulse envelope \[CapitalOmega](t) (shape)"}, LegendLayout -> {"Row", 1}]}], Below]], Row[{Control[{{τv, 10, Column[{"pulse length |α|τ", Style["α: anharmonicity", 10]}, Alignment -> Right, Spacings -> 0]}, Keys[dragPanels], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {"", <|5 -> "Shortest pulse: without DRAG, leakage grows to the end.",
        10 -> "Leakage peaks and partly returns; the two shifts nearly cancel at λ = 1/2.",
        20 -> "The lowest leakage; the shifts nearly cancel at λ = 1/2."|>[τv]}}]]}]]]
```

The drive couples only neighboring levels, so leakage builds up through $|1\rangle$ during the pulse; only the shortest pulse without DRAG keeps leaking to the end, and otherwise it peaks and partly returns. At $\lambda=1$ the population left outside the qubit drops by orders of magnitude, and a longer pulse lowers it further. Most of the remaining error is population left in $|0\rangle$: a resonant π pulse on a two-level qubit would empty it, so what stays there mostly reflects how far the qubit transition has moved. This error stays inside the qubit, where calibration can reduce it. The qubit transition is shifted by the $|2\rangle$ level and, in the opposite direction, by the DRAG quadrature itself; for the longer pulses the two shifts nearly cancel at $\lambda=1/2$, and retuning the drive undoes much of what is left, a negative detuning without DRAG and a positive one at $\lambda=1$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The CZ gate from two coupled transmons

Two transmons, frequencies $\omega_j$ and anharmonicities $\alpha_j$ (equal, $\alpha_1=\alpha_2=\alpha$, in the figures), exchange excitations at coupling $g$. A flux pulse tunes transmon 1 until $|11\rangle$ is detuned by $\delta$ from $|02\rangle$, holds it there for a time $t$, and tunes it back, both tunings taken as instant. How does this hold become a controlled-Z, and what does it need?

With $\hbar=1$ and three levels per transmon, the pair Hamiltonian is

$$
\hat H=\sum_{j=1,2}\left[\omega_j\,\hat n_j+\frac{\alpha_j}{2}\,\hat n_j(\hat n_j-1)\right]+g\left(\hat b_1^\dagger \hat b_2+\hat b_2^\dagger \hat b_1\right),\qquad \hat n_j=\hat b_j^\dagger \hat b_j,\qquad \delta=\omega_1-\omega_2-\alpha_2 .
$$

It conserves the total excitation number, so $|01\rangle$ and $|10\rangle$ couple only to each other, and $|11\rangle$ only to $|02\rangle$ and $|20\rangle$. Each transmon alone gives its states phases; the gate is what remains once they are removed, which for $|11\rangle$ is the conditional amplitude $c=U_{11,11}\,e^{-i\arg(U_{01,01}U_{10,10}/U_{00,00})}$.

On resonance, $\delta=0$, the figure follows each computational state on all nine levels for one full swap, $t=\pi/(\sqrt2\,g)$, with $\omega_2=0$ and rates in units of $g$:

```wl
czLower = DiagonalMatrix[Sqrt[{1, 2}], 1];
{czB1, czB2} = {KroneckerProduct[czLower, IdentityMatrix[3]], KroneckerProduct[IdentityMatrix[3], czLower]};
czDuffing[bj_, w_, a_] := With[{nj = Transpose[bj] . bj}, w nj + a/2 nj . (nj - IdentityMatrix[9])];
czH = czDuffing[czB1, ω1, α1] + czDuffing[czB2, ω2, α2] + g (Transpose[czB1] . czB2 + Transpose[czB2] . czB1);
czIndex = AssociationMap[1 + FromDigits[#, 3] &, {{0, 0}, {0, 1}, {1, 0}, {1, 1}, {0, 2}, {2, 0}}];
czU[d_, a_, s_] := MatrixExp[-I s N[czH /. {ω2 -> 0, α1 -> a, α2 -> a, ω1 -> a + d, g -> 1}]];
czCond[u_] := u[[czIndex[{1, 1}], czIndex[{1, 1}]]] Exp[-I Arg[u[[czIndex[{0, 1}], czIndex[{0, 1}]]] u[[czIndex[{1, 0}], czIndex[{1, 0}]]]/u[[czIndex[{0, 0}], czIndex[{0, 0}]]]]];
czSwap = N[π/Sqrt[2]];
czTimes = Subdivide[0, czSwap, 200];
czKet[l_] := Ket[{Row[l]}];
czDynamics[a_] := With[{us = czU[0, a, #] & /@ czTimes},
   {Transpose[{czTimes, #}] & /@ Join[
      Table[Abs[#[[czIndex[f], czIndex[{1, 1}]]]]^2 & /@ us, {f, {{1, 1}, {0, 2}, {2, 0}}}],
      {Abs[#[[czIndex[{0, 1}], czIndex[{0, 1}]]]]^2 & /@ us}],
    Transpose[{czTimes, #}] & /@ Transpose[ReIm[czCond /@ us]]}];
czPopPanel[a_] := ListLinePlot[czDynamics[a][[1]], PlotStyle -> {Automatic, Automatic, Automatic, Dashed}, PlotRange -> {-0.02, 1.02},
   PlotLegends -> Placed[LineLegend[{"P(|11⟩ → |11⟩)", "P(|11⟩ → |02⟩)", "P(|11⟩ → |20⟩)", "P(|01⟩ → |01⟩) = P(|10⟩ → |10⟩)"}, LegendLayout -> {"Column", 2}], Below],
   Frame -> True, FrameLabel -> {"g t", "transition probability"}, ImagePadding -> {{50, 10}, {40, 10}}, ImageSize -> 330];
czAmpPanel[a_] := ListLinePlot[czDynamics[a][[2]], PlotRange -> {-1.05, 1.05},
   PlotLegends -> Placed[LineLegend[{"Re c", "Im c"}, LegendLayout -> "Row"], Below], GridLines -> {None, {0}}, Frame -> True, FrameLabel -> {"g t", "amplitude c of |11⟩"}, ImagePadding -> {{50, 10}, {40, 10}}, ImageSize -> 330];
czStep1 = AssociationMap[{czPopPanel[#], czAmpPanel[#]} &, {-3, -10, -40}];
With[{controlNotes = controlNotes, czStep1 = czStep1},
 Manipulate[Grid[{czStep1[czα]}, Alignment -> Top], Row[{Control[{{czα, -10, "α/g"}, Keys[czStep1], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"α/g = ", czα}], <|-3 -> "|20⟩ joins in, |11⟩ does not fully return, |01⟩ and |10⟩ exchange.",
        -10 -> "|11⟩ swaps to |02⟩ and back, returning as c = -1.",
        -40 -> "A clean swap: |11⟩ returns close to c = -1."|>[czα]}}]]}]]]
```

From $|11\rangle$ the population moves to $|02\rangle$ and back, while $|01\rangle$ and $|10\rangle$ stay where they are. The amplitude $c$ stays nearly real, passes through zero when the state is entirely in $|02\rangle$, and returns close to $-1$ at $\alpha/g=-40$. When $|\alpha|$ is comparable to $g$ this blurs: $|20\rangle$ joins in, $|11\rangle$ does not fully return, and $|01\rangle$ and $|10\rangle$, now close in energy, exchange population.

Dropping $|20\rangle$ leaves a two-level system on $\{|11\rangle,|02\rangle\}$, coupled by $\sqrt2\,g$ and detuned by $\delta$. One full swap turns its Bloch vector once around, and a two-level system turned by $2\pi$ returns with a factor $-1$ for any $\delta$; off resonance the energy offset of $|11\rangle$ adds a phase $\delta t/2$, so after one swap

$$
\phi=\pi\left(1+\frac{\delta}{\sqrt{\delta^2+8g^2}}\right).
$$

The figure draws the turn on the Bloch sphere of the pair, and the phase after one swap against $\delta$, from this closed form (gray) and from all nine levels (points):

```wl
czBlock[d_] := {{d, Sqrt[2]}, {Sqrt[2], 0}};
czBlockPath[d_] := With[{T = 2 Pi/Sqrt[d^2 + 8]}, Table[QuantumState[MatrixExp[-I s N[czBlock[d]]] . {1, 0}]["BlochVector"], {s, Subdivide[0, T, 150]}]];
czδs = {0, 1, 3};
czBloch = Graphics3D[{{Opacity[0.12], Sphere[]}, {GrayLevel[0.6], Line[{{0, 0, -1}, {0, 0, 1}}], Line[Table[{Cos[u], Sin[u], 0}, {u, 0, 2 Pi, Pi/60}]]},
    MapIndexed[{ColorData[97][First[#2]], AbsoluteThickness[3], Line[czBlockPath[#1]]} &, czδs],
    Text[Style["|11⟩", 15], {0, 0, 1.22}], Text[Style["|02⟩", 15], {0, 0, -1.22}]},
   Boxed -> False, ViewPoint -> {2.6, -1.4, 0.8}, Lighting -> "Neutral", ImageSize -> 300];
czPhase[d_] := 1 + d/Sqrt[d^2 + 8];
czPhase9[d_, a_] := Mod[Arg[czCond[czU[d, a, 2 Pi/Sqrt[d^2 + 8]]]]/Pi, 2];
czPhasePanel = Show[Plot[czPhase[d], {d, -6, 6}, PlotStyle -> Gray, PlotRange -> {0, 2}, PlotLegends -> Placed[LineLegend[{"2×2 block"}], {{0.03, 0.97}, {0, 1}}]],
   ListPlot[Table[{d, czPhase9[d, a]}, {a, {-3, -10, -40}}, {d, -6, 6, 0.5}], PlotMarkers -> {Automatic, Small}, PlotLegends -> Placed[LineLegend[Row[{"α/g = ", #}] & /@ {-3, -10, -40}, LegendLayout -> "Row"], Below]],
   Frame -> True, FrameLabel -> {"δ/g", "conditional phase / π"}, GridLines -> {{0}, {1}}, AspectRatio -> 1, ImagePadding -> {{50, 10}, {40, 10}}, ImageSize -> 300];
Grid[{{Legended[czBloch, Placed[LineLegend[ColorData[97] /@ Range[3], Row[{"δ/g = ", #}] & /@ czδs, LegendLayout -> "Row"], Below]], czPhasePanel}}, Alignment -> Top]
```

On resonance the turn passes through $|02\rangle$ and the phase is exactly $\pi$; detuning tilts the turn away from $|02\rangle$ and adds to the phase, so the controlled-Z needs $\delta=0$. The nine-level phases follow the closed form closely at $\alpha/g=-10$ and $-40$ and fall away from it at $\alpha/g=-3$.

After one full swap, the gate on all nine levels, with each transmon's own phases removed, is shown by its real and imaginary parts; the white square marks the four computational states:

```wl
czOrder = {{0, 0}, {0, 1}, {1, 0}, {1, 1}, {0, 2}, {2, 0}, {1, 2}, {2, 1}, {2, 2}};
czGate[d_, a_] := With[{u = czU[d, a, 2 Pi/Sqrt[d^2 + 8]][[1 + FromDigits[#, 3] & /@ czOrder, 1 + FromDigits[#, 3] & /@ czOrder]]},
   With[{φ0 = Arg[u[[1, 1]]], φ2 = Arg[u[[2, 2]]] - Arg[u[[1, 1]]], φ1 = Arg[u[[3, 3]]] - Arg[u[[1, 1]]]},
    DiagonalMatrix[Exp[-I (φ0 + φ1 #[[1]] + φ2 #[[2]])] & /@ czOrder] . u]];
czColor = ColorData["ThermometerColors"][Rescale[#, {-1, 1}]] &;
czTicks = Transpose[{Range[9], "|" <> StringJoin[ToString /@ #] <> "\[RightAngleBracket]" & /@ czOrder}];
czMatrix[m_, label_] := MatrixPlot[m, ColorFunction -> czColor, ColorFunctionScaling -> False, Mesh -> All, MeshStyle -> GrayLevel[0.5],
   FrameTicks -> {{czTicks, None}, {czTicks, None}}, PlotLabel -> label,
   Epilog -> {White, AbsoluteThickness[3], Line[{{0, 5}, {4, 5}, {4, 9}, {0, 9}, {0, 5}}]}, ImageSize -> 260];
czStep3 = AssociationMap[With[{u = czGate @@ #}, {czMatrix[Re[u], "Re U"], czMatrix[Im[u], "Im U"]}] &, Tuples[{{0, 1, 3}, {-3, -10, -40}}]];
With[{controlNotes = controlNotes, czStep3 = czStep3, czColor = czColor},
 Manipulate[Legended[Grid[{czStep3[{czδ, czα}]}], Placed[BarLegend[{czColor, {-1, 1}}], Right]],
  Row[{Column[{Control[{{czδ, 0, "δ/g"}, {0, 1, 3}, SetterBar}], Control[{{czα, -40, "α/g"}, {-3, -10, -40}, SetterBar}]}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"δ/g = ", czδ}], <|0 -> "Resonance: |11⟩ picks up close to -1, nearer as |α|/g grows.",
        1 -> "|11⟩ picks up a complex phase, not -1.",
        3 -> "|11⟩ picks up a complex phase, further from -1."|>[czδ]},
      {Row[{"α/g = ", czα}], <|-3 -> "|01⟩ and |10⟩ mix; |11⟩ leaks into |20⟩.",
        -10 -> "Nearly isolated from the other levels.",
        -40 -> "The corner is cut off from the other levels."|>[czα]}}]]}]]]
```

On resonance and with $|\alpha|\gg g$, the corner is $\mathrm{diag}(1,1,1,-1)$, a controlled-Z, and nothing connects it to the other levels. Detuning keeps the corner diagonal but gives $|11\rangle$ a complex phase; a small $|\alpha|$ mixes $|01\rangle$ with $|10\rangle$ inside the corner and leaks $|11\rangle$ into $|20\rangle$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Pulse area sets the rotation

A qubit is driven for a time $T$ by a pulse $\Omega(t)=\Omega_0\,\varepsilon(t)$ of shape $\varepsilon$ with peak 1, detuned by $\delta=\omega_d-\omega_q$. Does only the pulse area set the rotation, for any shape and detuning?

With $\hbar=1$, ground state $|0\rangle$ and $\hat\sigma_z|0\rangle=|0\rangle$, the qubit in the frame rotating at $\omega_d$ has

$$
\hat H=\frac{\delta}{2}\,\hat\sigma_z+\frac{\Omega(t)}{2}\,\hat\sigma_x,\qquad \theta=\int_0^T\Omega\,dt,
$$

where $\varepsilon(t)$ is a Gaussian of width $T/5$ centred at $T/2$ and cut off at the pulse edges, a raised cosine $\sin^2(\pi t/T)$, or a square. On resonance $\hat H$ commutes with itself at all times and rotates the qubit by the area $\theta$, so $P(1)=\sin^2(\theta/2)$; the square pulse is solvable at any detuning, $P(1)=\frac{\theta^2}{\theta^2+\delta^2T^2}\sin^2\frac{\sqrt{\theta^2+\delta^2T^2}}{2}$.

From $|0\rangle$, the figure plots $P(1)$ at the end of the pulse against $\theta$ (points), with time in units of $T$ and the exact square-pulse formula dashed:

```wl
rabiShapes = <|"Gaussian" -> Exp[-25 (t - 1/2)^2/2], "Cosine" -> Sin[Pi t]^2, "Square" -> 1|>;
rabiArea = Integrate[#, {t, 0, 1}] & /@ rabiShapes;
rabiP1[shape_, δT_, θ_] := QuantumEvolve[δT/2 QuantumOperator["Z"] + N[θ/(2 rabiArea[shape])] rabiShapes[shape] QuantumOperator["X"],
     QuantumState["0"], {t, 0, 1}][1]["ProbabilitiesList"][[2]];
rabiPanel[δT_] := ListPlot[Prepend[Table[{θ, rabiP1[s, δT, θ]}, {s, Keys[rabiShapes]}, {θ, Subdivide[0, 2 Pi, 24]}],
     Table[{θ, θ^2/4 Sinc[Sqrt[θ^2 + δT^2]/2]^2}, {θ, Subdivide[0, 2 Pi, 120]}]],
   Joined -> {True, False, False, False}, PlotStyle -> {Dashed, Automatic, Automatic, Automatic}, PlotMarkers -> {"", "\[FilledCircle]", "\[FilledSquare]", "\[FilledUpTriangle]"},
   PlotLegends -> Prepend[Keys[rabiShapes], "square, exact"], PlotRange -> {{0, 2 Pi}, {0, 1}}, Frame -> True, FrameTicks -> {{Automatic, None}, {{#, Style[TraditionalForm[#], FractionBoxOptions -> {Beveled -> True}]} & /@ Range[0, 2 Pi, Pi/2], None}}, FrameLabel -> {"θ", "P(1)"},
   PlotLabel -> Row[{"T δ = ", δT}], ImageSize -> 300];
rabiPanels = rabiPanel /@ {0, 1, 3};
Legended[PlotGrid[{First /@ rabiPanels}, ImageSize -> 900], legendBelow[Last[First[rabiPanels]]]]
```

On resonance all three shapes fall on $\sin^2(\theta/2)$: only the area matters. Detuning breaks this, and the square pulse, which follows the exact formula, departs most: it spreads the area over the whole window, so its spectrum is the narrowest and a given detuning falls furthest down it.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Dispersive readout pointer states

A readout cavity of linewidth $\kappa$, coupled to a transmon, has its frequency pulled by $+\chi$ or $-\chi$ depending on the qubit state, and is driven by a readout pulse $\varepsilon_r(t)$ of peak amplitude $\epsilon_{\max}$. How does the cavity field separate for the two qubit states as $\kappa/2|\chi|$ changes?

The circuit and its Hamiltonian at three levels of approximation; hovering over a part of the circuit highlights its term, and Level 2 is the dispersive Hamiltonian used below:

```wl
TransmonCircuitPlot[]
```

With $\hbar=1$, in the frame of the readout drive, the cavity holds a coherent state $|\alpha_j\rangle$ for qubit state $j$, with

$$
\dot\alpha_{0}=-\left(\frac{\kappa}{2}+i\chi\right)\alpha_0-\frac{i}{2}\epsilon_{\max}\varepsilon_r(t),\qquad \dot\alpha_{1}=-\left(\frac{\kappa}{2}-i\chi\right)\alpha_1-\frac{i}{2}\epsilon_{\max}\varepsilon_r(t),
$$

so under a constant drive $\alpha_j$ settles at $-i\epsilon_{\max}/(\kappa\pm2i\chi)$. The field leaking out of the cavity, which the measurement records, is $\sqrt\kappa\,\alpha_j$.

For a 4 μs flat-top readout the figure plots, up to the fall of the drive, the intracavity field $\alpha_j(t)$ with its steady states as points, and the output separation $\sqrt\kappa\,|\alpha_0-\alpha_1|$ in units of $\sqrt{2|\chi|}$. The transmon has qubit-cavity coupling 50 MHz and $T_1=T_2=10$ μs, so $\chi$ comes from the dispersive formula and the drive is $\epsilon_{\max}\approx9|\chi|$:

```wl
pointerSystem[κHz_] := TransmonSystem["Coupling" -> 50*^6, "CavityLinewidth" -> κHz, "T1" -> 10.*^-6, "T2" -> 10.*^-6];
pointerChiHz = Abs[TransmonSystem["Coupling" -> 50*^6]["Chi"]];
pointerRs = {0.3, 0.6, 2};
pointerDR = AssociationMap[DispersiveReadout[pointerSystem[2 # pointerChiHz], Pulse["FlatTop", 4000, "RiseTime" -> 50]] &, pointerRs];
pointerEnd = 4000*^-9 - 50*^-9;
pointerSep[r_, x_] := Sqrt[r] Abs[pointerDR[r]["Alpha0"][x/(2 Pi pointerChiHz)] - pointerDR[r]["Alpha1"][x/(2 Pi pointerChiHz)]];
pointerXEnd = 2 Pi pointerChiHz pointerEnd;
pointerIQ = Flatten[Table[ReIm[{pointerDR[r]["Alpha0"][s], pointerDR[r]["Alpha1"][s]}], {r, pointerRs}, {s, 0, pointerEnd, pointerEnd/400}], 2];
pointerRange = {{Min[#], Max[#]} &[pointerIQ[[All, 1]]], {Min[#], Max[#]} &[pointerIQ[[All, 2]]]};
pointerSepMax = 1.05 Max[Table[pointerSep[r, x], {r, pointerRs}, {x, 0, pointerXEnd, pointerXEnd/400}]];
pointerPanel[r_] := With[{dr = pointerDR[r]},
   Show[ParametricPlot[Evaluate[ReIm[{dr["Alpha0"][s], dr["Alpha1"][s]}]], {s, 0, pointerEnd},
     PlotLegends -> Placed[LineLegend[{"qubit in |0⟩", "qubit in |1⟩"}, LegendMarkerSize -> 15, LegendLayout -> "Row"], {{0.5, 0.02}, {0.5, 0}}]], ListPlot[List /@ ReIm[Values[dr["SteadyState"]]], PlotStyle -> PointSize[Large]],
    GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.8], Dashed], PlotRange -> pointerRange, PlotRangePadding -> {Scaled[0.04], {Scaled[0.14], Scaled[0.04]}}, Axes -> False, AspectRatio -> 1, Frame -> True, FrameLabel -> {"Re α", "Im α"}, ImagePadding -> {{60, 10}, {45, 10}}, ImageSize -> 300]];
pointerOutput[r_] := Plot[pointerSep[r, x], {x, 0, pointerXEnd}, PlotStyle -> ColorData[97][3], PlotRange -> {0, pointerSepMax}, GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.8], Dashed], AspectRatio -> 1, Frame -> True,
   FrameLabel -> {"|χ| t", Row[{"output separation / ", Sqrt[Row[{2, "|χ|"}]]}]}, ImagePadding -> {{60, 10}, {45, 10}}, ImageSize -> 300];
pointerPanels = AssociationMap[{pointerPanel[#], pointerOutput[#]} &, pointerRs];
With[{controlNotes = controlNotes, pointerPanels = pointerPanels, pointerRs = pointerRs},
 Manipulate[Grid[{pointerPanels[r]}], Row[{Control[{{r, 0.6, "cavity linewidth over dispersive shift κ/2|χ|"}, pointerRs, SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{"κ/2|χ| = ", r}], <|0.3 -> "Narrow cavity: long spirals, steady states far apart inside.",
        0.6 -> "The output separation ends largest.",
        2 -> "Wide cavity: the output separation settles soonest."|>[r]}}]]}]]]
```

The cavity rings up along a different spiral for each qubit state and settles on its steady state; a narrower cavity spirals more and ends with the two states farther apart inside. The output separation is not ordered the same way: it settles soonest in the widest cavity, but ends largest at the intermediate linewidth.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Where a DRAG pulse puts no power

A DRAG pulse has a Gaussian envelope $I(t)=e^{-(t-t_0)^2/2\sigma^2}$ ($\sigma=5$ ns, $t_0=20$ ns, 40 ns long) and a quadrature $Q(t)=-\beta\dot I(t)$, with $\beta$ to be calibrated by a sweep; the controller plays 1 ns samples. Where in frequency does each compiled pulse put no power?

With $\omega$ measured from the carrier and $\tilde f(\omega)=\int f(t)\,e^{i\omega t}dt$, the transform of $\dot I$ is $-i\omega\tilde I$, so the complex envelope has

$$
\widetilde{I+iQ}(\omega)=(1-\beta\omega)\,\tilde I(\omega),
$$

a spectral zero at $\omega=1/\beta$. With $\beta=\lambda/\alpha$, the DRAG pulse of the leakage slide ($\lambda=1$) puts it at $|\omega|=|\alpha|$, on the $|1\rangle\to|2\rangle$ transition; the sweep here, $|\beta|=\sigma$, puts it at $|\omega|=1/\sigma$.

For the sweep $\beta/\sigma\in\{-1,0,1\}$ the figure plots the closed-form power spectrum $|\widetilde{I+iQ}|^2$ (line) and that of each compiled pulse's samples (points), with $\omega$ in rad/ns:

```wl
quaσ = 5; quaI = Exp[-(t - 20)^2/(2 quaσ^2)];
quaProg = QUAProgram["Qubit" -> {5.105*^9, {quaI, -β D[quaI, t]}, {t, 0, 40}}, "Resonator" -> 6.012*^9, "β" -> quaσ {-1, 0, 1}];
quaSpectrum = FullSimplify[Abs[FourierTransform[quaI - I β D[quaI, t], t, ω, FourierParameters -> {1, 1}]]^2, {β, ω} ∈ Reals];
quaSamples[pulse_] := quaProg["Waveforms"] /@ Values[quaProg["Config"]["pulses"][pulse]["waveforms"]];
quaSweep = quaProg["SweepValues"];
quaPoints = MapThread[With[{iq = quaSamples[#1]}, Table[{w, Abs[(iq[[1]] + I iq[[2]]) . Exp[I w Range[0, 39]]]^2}, {w, -0.6, 0.6, 0.04}]] &,
   {Select[Keys[quaProg["Config"]["pulses"]], StringStartsQ["qubit_drive"]], quaSweep}];
Show[LogPlot[Evaluate[quaSpectrum /. β -> # & /@ quaSweep], {ω, -0.6, 0.6}, PlotRange -> All, PlotPoints -> 100,
   PlotLegends -> Placed[LineLegend[Automatic, Row[{"β/σ = ", #/quaσ}] & /@ quaSweep, LegendLayout -> {"Row", 1}], Below]],
  ListLogPlot[quaPoints],
  PlotRange -> {Log[10^-3], Log[10^3]}, Axes -> {False, True}, Frame -> True, FrameLabel -> {"ω (rad/ns)", "power (ns²)"}, ImageSize -> 400]
```

The played samples (points) follow the closed-form spectrum (line) for every sweep value. At $\beta=0$ the spectrum is the Gaussian's, symmetric about the carrier; a nonzero $\beta$ tilts it, and the closed form has a zero at $\omega=1/\beta$, on the side set by the sign of $\beta$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### The transmon spectrum against offset charge

A Cooper-pair box is a superconducting island, charging energy $E_C$, joined to a reservoir by a Josephson junction of energy $E_J$; a gate sets the offset charge $n_g$, in units of $2e$. How do its lowest levels depend on $n_g$ as $E_J/E_C$ grows?

With $\hat n$ the number of Cooper pairs on the island and $\hat\varphi$ the conjugate phase,

$$
\hat H=4E_C\,(\hat n-n_g)^2-E_J\cos\hat\varphi .
$$

In the phase basis this is Mathieu's equation, so the levels are $E_C\,a_{\nu}(-E_J/2E_C)$ with $\nu=2(n_g+k)$ over integers $k$, where $a_\nu$ is replaced by $b_{|\nu|}$ for $\nu<0$; the two differ only at integer and half-integer $n_g$, where $b$ supplies the odd partner level.

The figure shows the three lowest levels $E_m(n_g)$, measured from $E_0$ at $n_g=1/2$ in units of the qubit splitting $E_{01}=E_1-E_0$ there:

```wl
cpbLevels[ej_, ng_] := Take[Sort @ Table[With[{ν = N[2 (ng + k)]}, If[ν >= 0, MathieuCharacteristicA[ν, -ej/2.], MathieuCharacteristicB[-ν, -ej/2.]]], {k, -3, 3}], 3];
cpbPanel[ej_] := With[{ref = cpbLevels[ej, 1/2]},
   ListLinePlot[Transpose[Table[(cpbLevels[ej, ng] - ref[[1]])/(ref[[2]] - ref[[1]]), {ng, -1, 1, 1/100}]], DataRange -> {-1, 1}, PlotRange -> All,
    GridLines -> {None, {2}}, Frame -> True, PlotLegends -> (Row[{"m = ", #}] & /@ Range[0, 2]), ImageSize -> 260,
    FrameLabel -> {Subscript["n", "g"], TraditionalForm[HoldForm[Divide[Subscript["E", "m"][Subscript["n", "g"]] - Subscript["E", "0"][1/2], Subscript["E", "01"][1/2]]]]},
    PlotLabel -> Row[{Subscript["E", "J"], "/", Subscript["E", "C"], " = ", ej}]]];
cpbPanels = AssociationMap[cpbPanel, {1, 5, 10, 50}];
With[{legendBelow = legendBelow, controlNotes = controlNotes, cpbPanels = cpbPanels},
 Manipulate[Legended[First[cpbPanels[ej]], legendBelow[Last[cpbPanels[1]]]], Row[{Control[{{ej, 10, Row[{Subscript["E", "J"], "/", Subscript["E", "C"]}]}, Keys[cpbPanels], SetterBar}], Spacer[20], Dynamic[controlNotes[{
      {Row[{Subscript["E", "J"], "/", Subscript["E", "C"], " = ", ej}], <|1 -> Row[{"Charge parabolas split at ", Subscript["n", "g"], " = 1/2; the qubit frequency swings strongly."}],
        5 -> Row[{"The bands flatten, but the qubit frequency still moves with ", Subscript["n", "g"], "."}],
        10 -> "The qubit band is nearly flat; the m = 2 band still moves.",
        50 -> "Flat bands; E₁₂ - E₀₁ is small, negative and fixed."|>[ej]}}]]}]]]
```

At $E_J/E_C=1$ the levels are charge parabolas that the junction splits at $n_g=1/2$, and the qubit frequency swings strongly with offset charge. As $E_J/E_C$ grows the bands flatten. The price is the anharmonicity: at $E_J/E_C=50$ the $m=2$ band sits flat just below the gridline at 2, so $E_{12}-E_{01}$ is small, negative and fixed.

How flat the bands become is measured by the charge dispersion of the qubit frequency, its full range over offset charge,

$$
\epsilon_{01}=\left|E_{01}(0)-E_{01}(\frac12)\right|,
$$

which for large $E_J/E_C$ tends to $2^5\sqrt{2/\pi}\left[(E_J/2E_C)^{3/4}+2^4(E_J/2E_C)^{5/4}\right]E_C\,e^{-\sqrt{8E_J/E_C}}$ (Koch et al. 2007), dashed:

```wl
cpbE01[ej_, ng_] := Subtract @@ Reverse @ Take[cpbLevels[ej, ng], 2];
Show[ListLogPlot[Table[{Sqrt[8 ej], Abs[cpbE01[ej, 0] - cpbE01[ej, 1/2]]}, {ej, 1, 80}], Joined -> True],
   ListLogPlot[Table[{Sqrt[8 ej], 2^5 Sqrt[2/Pi] ((ej/2)^(3/4) + 2^4 (ej/2)^(5/4)) Exp[-Sqrt[8 ej]]}, {ej, 1, 80}], Joined -> True, PlotStyle -> Dashed],
   PlotRange -> {{2.5, All}, All}, Frame -> True, FrameLabel -> {Sqrt[Row[{8, Subscript["E", "J"], "/", Subscript["E", "C"]}]], Row[{Subscript["\[Epsilon]", "01"], " / ", Subscript["E", "C"]}]}, ImageSize -> 300]
```

Once the bands are nearly flat, $\epsilon_{01}$ falls on a straight line on this logarithmic scale: it decreases exponentially in $\sqrt{8E_J/E_C}$, the exponent of phase tunneling between neighboring wells of the cosine potential, which is the only way the offset charge reaches the levels. The asymptote overshoots where the bands are still charge parabolas and closes in on the exact dispersion from above in the transmon regime, where offset charge barely moves the qubit frequency; its next-order corrections still keep it visibly above the exact curve at the right edge of the plot.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Active reset on Arbel: a feedback loop inside the controller

Arbel, the IQCC transmon processor driven by Quantum Machines controllers, runs pulse programs rather than gate circuits, and the controller can act on a measurement within the same shot. Measure qubit qA1 and play a π pulse only if it reads excited; repeat. How fast does this empty the qubit, and how low does it go, compared with waiting for it to decay?

Let $p$ be the excited population. In one round the π pulse clears a fraction $\eta$ of it and the readout itself excites the qubit with probability $\varepsilon$, so

$$
p_{n+1}=a+b\,p_n,\qquad a=\varepsilon,\quad b=(1-\eta)(1-\varepsilon),\qquad p_n=p^\star+b^n\,(p_0-p^\star),\quad p^\star=\frac{a}{1-b}.
$$

Left alone, the population relaxes as $p(t)=c+A\,e^{-t/T_1}$.

In QUALink the loop is a `"Sequence"`: `"Readout" -> r` stores the demodulated signal in a controller variable `r`, and `If[r > threshold, "x180"]` becomes a branch the controller evaluates in real time, firing the calibrated π pulse. The cell plays qA1's calibrated square readout pulse, sets the threshold from two single-shot readout clouds, and runs 0 to 8 rounds from $|1\rangle$ and from the thermal state and a waiting sweep from $|1\rangle$, 2000 shots each, keeping every shot's demodulated $(I,Q)$; it needs an IQCC cloud token, which QUALink reads from the IQCC client's configuration, and ends with the single-shot assignment fidelity:

```wl
#| eval: false
arQM = QUAConnect["arbel", "Mode" -> "Cloud", "Backend" -> "arbel"]; arCal = arQM["Calibration", "qA1"];
{arAngle0, arReadoutLength} = Lookup[arCal, {"IntegrationWeightsAngle", "ReadoutDuration"}];
arRun[angle_, opts___] := QUAFetch[QUAExecute[arQM, QUAProgram["Qubit" -> {arCal["XYFrequency"], Exp[-(t - 24)^2/200], {t, 0, 48}},
     "Resonator" -> arCal["ResonatorFrequency"], opts, "ReadoutShape" -> "Square", "ReadoutAngle" -> angle, "Averages" -> 2000, "Thermalization" -> 100000,
     "Measurement" -> <|"Resonator" -> <|"Mode" -> "DualDemodFull", "SaveAll" -> True|>|>, "DriveShape" -> "Calibrated",
     "Hardware" -> arQM, "QubitMap" -> <|"Qubit" -> "qA1.xy", "Resonator" -> "qA1.rr"|>]]];
arIQ[m_] := Transpose[Normal[m[All, ExtendedKey["Resonator", #]]] & /@ {"I", "Q"}];
{arG, arE} = arIQ[arRun[arAngle0, "Sequence" -> #]] & /@ {{"Readout"}, {"Qubit", "Readout"}};
arRO = IQAnalysis[<|"i" -> Join[arG, arE][[All, 1]], "q" -> Join[arG, arE][[All, 2]]|>, "z", "SignConvention" -> "Calibration",
   "CalibrationData" -> <|"ground" -> <|"i" -> arG[[All, 1]], "q" -> arG[[All, 2]]|>, "excited" -> <|"i" -> arE[[All, 1]], "q" -> arE[[All, 2]]|>|>];
arAxis = {Cos[#], Sin[#]} &[arRO["ReadoutAngle"]["z"]];
arThr = Mean[arAxis . # & /@ arRO["BlobCentroids"]["z"]]; arUp = Mean[arE . arAxis] > Mean[arG . arAxis];
arRound[k_] := With[{r = Symbol["arR" <> ToString[k]]}, {"Readout" -> r, If[If[arUp, r > arThr, r < arThr], "x180"]}];
arAngle = arAngle0 + arRO["ReadoutAngle"]["z"];
arNs = {0, 1, 2, 3, 5, 8};
arShots = AssociationMap[arIQ[arRun[arAngle, "Sequence" -> Flatten[{If[First[#] == 1, "Qubit", {}], arRound /@ Range[Last[#]], "Readout"}]]] &,
   Tuples[{{1, 0}, arNs}]];
arPass = arRun[arAngle, "Wait" -> Range[16, 40016, 2500]];
arWaitShots = GroupBy[Transpose[{Normal[arPass[All, "SweepValue"]], arIQ[arPass]}], First -> Last];
arRO["AssignmentFidelity"]["z"]
```

The same connection draws the device's current calibration as a map of the lattice, with the qubits numbered in alphabetical order of their names, so qA1 is 0: an edge's color is its CZ error per gate from randomized benchmarking and its thickness the fidelity of the Bell state it prepares; a qubit's color is its T1 and its size its readout error:

```wl
#| eval: false
arQM["ErrorMap"]
```

The last cell reads each program's shots on one line, the line through the two zero-round centroids, and counts a shot as excited on the $|1\rangle$ side of their midpoint; each round takes one readout plus about 60 ns for the pulse. Its first lines load the shots recorded on 14 August 2026, taken with the square readout pulse, into `arShots` and `arWaitShots`; after a fresh hardware run, drop those lines and the same cell plots the new run. The model is fitted to the data, with $p^\star$ and $b$ shared by the two starting states:

```wl
arSaved = Import["https://www.wolframcloud.com/obj/mohammadb/EU-Tour-2026/arbel-active-reset-2026-08-14.wxf"];
arRaw = arSaved["Raw"]; arReadoutLength = arSaved["ReadoutLength (ns)"];
arNs = {0, 1, 2, 3, 5, 8};
arShots = AssociationMap[Transpose[Lookup[arRaw["ar" <> ToString[First[#]] <> "_N" <> ToString[Last[#]]], {"I", "Q"}]] &, Tuples[{{1, 0}, arNs}]];
arWaitShots = GroupBy[Transpose[{arRaw["passive"]["SweepValue"], Transpose[Lookup[arRaw["passive"], {"I", "Q"}]]}], First -> Last];
Block[{pS, b, n, s, c, A, T1, t},
 With[{mid = Mean[Mean /@ Lookup[arShots, {{0, 0}, {1, 0}}]], dir = Mean[arShots[{1, 0}]] - Mean[arShots[{0, 0}]], tRound = (arReadoutLength + 60)/1000.},
  With[{excited = N[Mean[Boole[Positive[(# - mid) . dir & /@ #]]]] &},
   With[{from1 = excited[arShots[{1, #}]] & /@ arNs, from0 = excited[arShots[{0, #}]] & /@ arNs,
     wait = KeyValueMap[{#1/1000., excited[#2]} &, KeySort[arWaitShots]]},
    With[{fit = NonlinearModelFit[Join[Thread[{arNs, 1, from1}], Thread[{arNs, 0, from0}]],
        {pS + (s First[from1] + (1 - s) First[from0] - pS) b^n, 0 <= pS <= 1, 0 <= b <= 1}, {{pS, 0.01}, {b, 0.3}}, {n, s}],
      decay = NonlinearModelFit[wait, c + A Exp[-t/T1], {{c, 0.02}, {A, 0.9}, {T1, 20}}, t]},
     ListLogPlot[{Thread[{tRound arNs, from1}], Thread[{tRound arNs, from0}], wait,
       Table[{tRound k, fit[k, 1]}, {k, 0, 8}], Table[{tRound k, fit[k, 0]}, {k, 0, 8}], Table[{u, decay[u]}, {u, 0, 41, 1/2}]},
      Joined -> {False, False, False, True, True, True},
      PlotMarkers -> {{"\[FilledCircle]", 14}, {"\[FilledSquare]", 12}, {"\[FilledDiamond]", 14}, None, None, None},
      PlotStyle -> {ColorData[97][1], ColorData[97][2], ColorData[97][3], Directive[ColorData[97][1], Dashed], Directive[ColorData[97][2], Dashed], Directive[ColorData[97][3], Dashed]},
      PlotLegends -> {"Arbel: active reset from |1\[RightAngleBracket]", "Arbel: active reset from thermal", "Arbel: waiting from |1\[RightAngleBracket]",
        Sequence @@ (Row[{"fit: ", TraditionalForm[#]}] & /@ {HoldForm[Superscript[p, "*"] + b^n (Subscript[p, 0] - Superscript[p, "*"])],
           HoldForm[Superscript[p, "*"] + b^n (Subscript[p, 0] - Superscript[p, "*"])], HoldForm[c + A E^(-t/Subscript[T, 1])]})},
      PlotRange -> {{0, 41}, {5*^-4, 1.2}}, Frame -> True, ImageSize -> 480,
      FrameLabel -> {"time (\[Mu]s)", "fraction of shots read as excited"},
      PlotLabel -> Style[Row[{"loop settles at ", NumberForm[pS /. fit["BestFitParameters"], 2], ";  ", Subscript["T", 1], " = ",
          NumberForm[T1 /. decay["BestFitParameters"], 3], " \[Mu]s"}], 13, FontFamily -> "Helvetica"]]]]]]]
```

From $|1\rangle$ the excited fraction drops about tenfold per round, and from either start the loop reaches the same level of a few parts in a thousand within two or three rounds, lower than the thermal state it started from. Waiting from $|1\rangle$ leaves most of the population excited over the same few microseconds and about a quarter after 40 µs. These are raw fractions of shots read as excited; an excited qubit that decays during the readout is read as ground, so they can only undercount.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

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

