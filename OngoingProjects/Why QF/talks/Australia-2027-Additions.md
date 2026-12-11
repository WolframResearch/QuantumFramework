---
Template: Default
Name: Quantum in Wolfram Mathematica
---

<!-- Build: MarkdownToNotebook["Australia-2027-Additions.md", "Australia-2027-Additions.nb", "EvaluateSeparator" -> None]. Each example is self-contained: it loads its own packages and helpers from what is installed on this machine, and reads its data from local files. Example bodies are taken verbatim from Modeling-Slides.md; only the feeder data of the QAOA example is read from the local copy instead of the cloud. -->

# Quantum in Wolfram Mathematica

#| style: Subtitle

Australia, February 2027: examples beyond the core deck

#| style: Subsubtitle

Mads Bahrami, Wolfram Research, February 2027


## A charge qubit read by a point contact: the noise in its current

This example uses QuantumFramework from the local checkout:

```wl
(* QuantumFramework, from the local checkout *)
PacletDirectoryLoad["/Users/mohammadb/Documents/GitHub/QuantumFramework/QuantumFramework/"];
Needs["Wolfram`QuantumFramework`"];
```


One electron tunnels between two quantum dots, left $|L\rangle=|0\rangle$ and right $|R\rangle=|1\rangle$, with tunnelling $\Omega$ and level offset $\varepsilon$, while a nearby quantum point contact passes a current that depends on which dot is occupied. The current noise carries the fluctuations of $\hat\sigma_z=|L\rangle\langle L|-|R\rangle\langle R|$. As the contact reads more strongly, how does the noise spectrum of that current change?

With $\hbar=1$, $\hat n_L=|L\rangle\langle L|$ and $\mathcal D[\hat c]\rho=\hat c\rho \hat c^\dagger-\frac12\{\hat c^\dagger \hat c,\rho\}$,

$$
\dot\rho=\mathcal L\rho=-i\left[\frac\varepsilon2\hat\sigma_z+\frac\Omega2\hat\sigma_x,\rho\right]+\kappa\,\mathcal D[\hat n_L]\rho ,\qquad k=\kappa/4 .
$$

Because $\hat n_L=(1+\hat\sigma_z)/2$, the dissipator is $\kappa\,\mathcal D[\hat n_L]=k\,\mathcal D[\hat\sigma_z]$: the point contact measures which dot holds the electron, at rate $k=\kappa/4$. The current noise is the spectrum of $\hat\sigma_z$, the Fourier transform of its symmetrized correlation over the delay $\tau$. By quantum regression that correlation evolves under the master equation itself, so the transform over $\tau\ge0$ is the resolvent $(i\omega-\mathcal L)^{-1}=\int_0^\infty e^{-i\omega\tau}e^{\mathcal L\tau}\,d\tau$, and the negative delays add its complex conjugate:

$$
S(\omega)=2\,\mathrm{Re}\,\mathrm{Tr}\left[\hat\sigma_z\,(i\omega-\mathcal L)^{-1}\frac12\{\hat\sigma_z-\langle\hat\sigma_z\rangle_\mathrm{ss},\rho_\mathrm{ss}\}\right],
$$

with $\rho_\mathrm{ss}$ the steady state. Each eigenvalue $\lambda$ of $\mathcal L$ adds a term $1/(i\omega-\lambda)$: a part of the correlation that oscillates at frequency $\mathrm{Im}\,\lambda$ and decays at rate $-\mathrm{Re}\,\lambda$.

Inverting $i\omega-\mathcal L$ for general $\varepsilon$, $\Omega$ and $k$ gives the noise spectrum in closed form:

```wl
qpcL = Normal[QuantumOperator["Liouvillian"[ε/2 QuantumOperator["Z"] + Ω/2 QuantumOperator["X"], {QuantumOperator[{{1, 0}, {0, 0}}]}, {4 k}]]["Matrix"]];
qpcSS = With[{v = ArrayReshape[First[NullSpace[qpcL]], {2, 2}]}, v/Tr[v]];
qpcSpec = With[{dz = PauliMatrix[3] - Tr[PauliMatrix[3] . qpcSS] IdentityMatrix[2]},
    Simplify[2 ComplexExpand[Re[Tr[PauliMatrix[3] . ArrayReshape[LinearSolve[I ω IdentityMatrix[4] - qpcL, Flatten[(dz . qpcSS + qpcSS . dz)/2]], {2, 2}]]]]]];
FullSimplify[qpcSpec, k > 0 && Ω > 0 && ε ∈ Reals && ω ∈ Reals]
```

Drag either slider to set the level offset $\varepsilon$ and the measurement strength $k$, both in units of $\Omega$. The gray dashed lines mark $\pm\mathrm{Im}\,\lambda$ for the eigenvalues of $\mathcal L$ at those values: the frequency at which $\langle\hat\sigma_z\rangle$ oscillates while it is measured:

```wl
(* the closed-form spectrum as a function of the offset, the strength and the frequency, in units of Ω *)
qpcS = Function[{εv, kv, ωv}, Evaluate[qpcSpec /. {Ω -> 1, ε -> εv, k -> kv, ω -> ωv}]];
(* 𝓛 in units of Ω; the largest imaginary part of its eigenvalues is the oscillation frequency under measurement *)
qpcLn = Function[{εv, kv}, Evaluate[qpcL /. {Ω -> 1, ε -> εv, k -> kv}]];
(* shared look of both sliders: grey track, blue fill up to the value, white knob *)
qpcTrack = Function[{lo, hi, v, ticks}, {GrayLevel[0.75], AbsoluteThickness[4], CapForm["Round"], Line[{{lo, 0}, {hi, 0}}],
    RGBColor[0.2, 0.5, 0.9], Line[{{lo, 0}, {v, 0}}],
    GrayLevel[0.5], AbsoluteThickness[1], Table[{Line[{{x, -0.12}, {x, -0.22}}], Text[Style[x, 10, Gray], {x, -0.42}]}, {x, ticks}]}];
qpcKnob = Function[v, {RGBColor[0.2, 0.5, 0.9], Polygon[{Offset[{0, 3}, {v, 0}], Offset[{-7, 15}, {v, 0}], Offset[{7, 15}, {v, 0}]}]}];
(* sliders: click or drag sets the value under the mouse *)
(* ε slider, 0 to 1.5 *)
qpcESlider = Function[εv, Graphics[{
     qpcTrack[0, 1.5, εv, {0, 0.5, 1, 1.5}], qpcKnob[εv]},
    PlotRange -> {{-0.0375, 1.8375}, {-0.6, 0.85}}, AspectRatio -> 0.2, ImageSize -> 300]];
(* k slider, 0.05 to 2 *)
qpcKSlider = Function[kv, Graphics[{qpcTrack[0.05, 2, kv, {0, 0.5, 1, 1.5, 2}], qpcKnob[kv]},
    PlotRange -> {{-0.05, 2.45}, {-0.6, 0.85}}, AspectRatio -> 0.2, ImageSize -> 300]];
With[{qpcS = qpcS, qpcESlider = qpcESlider /. {HoldPattern[qpcTrack] -> qpcTrack, HoldPattern[qpcKnob] -> qpcKnob},
  qpcKSlider = qpcKSlider /. {HoldPattern[qpcTrack] -> qpcTrack, HoldPattern[qpcKnob] -> qpcKnob}, qpcLn = qpcLn},
 Manipulate[
  With[{im = Chop[Max[Abs[Im[Eigenvalues[N[qpcLn[ε, k]]]]]], 10^-8]},
   Plot[qpcS[ε, k, ω], {ω, -3, 3}, PlotRange -> {0, All}, PlotStyle -> AbsoluteThickness[2],
    GridLines -> {{-im, im}, None}, GridLinesStyle -> Directive[Gray, Dashed], Frame -> True,
    FrameLabel -> {"\[Omega]/\[CapitalOmega]", "\[CapitalOmega] S(\[Omega])"}, ImageSize -> 380, AspectRatio -> 1/2,
    PlotLabel -> Style[Row[{"dashed lines: \[PlusMinus]Im \[Lambda] of \[ScriptCapitalL] = \[PlusMinus]", NumberForm[im, {3, 2}], " \[CapitalOmega]"}], 11, Gray]]],
  Grid[{{Column[{
    Column[{Row[{Style["level offset \[CurlyEpsilon]/\[CapitalOmega] = ", 12, Bold], Style[Dynamic[NumberForm[ε, {3, 2}]], 12, Bold]}], Pane[Style["energy difference between the two dots", 11], 300]}, Spacings -> 0.1],
    Control[{{ε, 0, ""}, EventHandler[Dynamic[qpcESlider[ε]], {"MouseDown" :> With[{p = MousePosition["Graphics"]}, If[ListQ[p], ε = Clip[Round[First[p], 0.01], {0, 1.5}]]],
        "MouseDragged" :> With[{p = MousePosition["Graphics"]}, If[ListQ[p], ε = Clip[Round[First[p], 0.01], {0, 1.5}]]]}] &}]}, Spacings -> 0.3],
    Column[{Column[{Row[{Style["measurement strength k/\[CapitalOmega] = ", 12, Bold], Style[Dynamic[NumberForm[k, {3, 2}]], 12, Bold]}], Pane[Style["how strongly the point contact reads which dot holds the electron", 11], 340]}, Spacings -> 0.1],
    Control[{{k, 0.5, ""}, EventHandler[Dynamic[qpcKSlider[k]], {"MouseDown" :> With[{p = MousePosition["Graphics"]}, If[ListQ[p], k = Clip[Round[First[p], 0.01], {0.05, 2}]]],
        "MouseDragged" :> With[{p = MousePosition["Graphics"]}, If[ListQ[p], k = Clip[Round[First[p], 0.01], {0.05, 2}]]]}] &}]}, Spacings -> 0.3]}}, Spacings -> 3, Alignment -> {Left, Top}]]]
```

On resonance the oscillating eigenvalues of $\mathcal L$ are $-k\pm\sqrt{k^2-\Omega^2}$, so the dashed lines sit at $\pm\sqrt{\Omega^2-k^2}$: they start at the bare Rabi frequency and move inward as the contact reads more strongly, reaching zero at $k=\Omega$, beyond which $\langle\hat\sigma_z\rangle$ no longer oscillates. Below that point the decay rate $k$ grows with the measurement and the spectrum broadens. Above it one eigenvalue approaches zero as $-\Omega^2/(2k)$: the stronger measurement holds the electron in its dot longer, and the spectrum narrows into a line at zero frequency of half-width $\Omega^2/(2k)$. An offset raises the center of the spectrum, because part of $\hat\sigma_z$ then lies along the Hamiltonian's axis and does not oscillate.

## A parametric oscillator as a Langevin process in phase space

This example uses QuantumFramework and its second-quantization layer from the local checkout:

```wl
(* QuantumFramework, from the local checkout *)
PacletDirectoryLoad["/Users/mohammadb/Documents/GitHub/QuantumFramework/QuantumFramework/"];
Needs["Wolfram`QuantumFramework`"];
(* its second-quantization layer: Fock states, ladder operators, covariance matrices *)
Needs["Wolfram`QuantumFramework`SecondQuantization`"];
```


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

## A Hamiltonian with white noise: Stratonovich to Itô gives the dephasing

This example uses QuantumFramework from the local checkout and one plot helper:

```wl
(* QuantumFramework, from the local checkout *)
PacletDirectoryLoad["/Users/mohammadb/Documents/GitHub/QuantumFramework/QuantumFramework/"];
Needs["Wolfram`QuantumFramework`"];
(* move a plot's legend below it, laid out in a row *)
legendBelow = Function[\[FormalL], Placed[\[FormalL] /. Placed[\[FormalX]_, ___] :> \[FormalX] /. Column[\[FormalY]_List, ___] :> Row[\[FormalY], Spacer[20]] /.
    (\[FormalH] : LineLegend | PointLegend | SwatchLegend)[\[FormalA]__] :> \[FormalH][Sequence @@ DeleteCases[{\[FormalA]}, LegendLayout -> _], LegendLayout -> {"Row", 1}], Below]];
```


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

## A qubit shaken by white noise: where on the Bloch sphere does each run end?

This example uses only built-in functions.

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

## A qubit under telegraph noise: can its lost coherence come back?

This example uses only built-in functions and one plot helper:

```wl
(* move a plot's legend below it, laid out in a row *)
legendBelow = Function[\[FormalL], Placed[\[FormalL] /. Placed[\[FormalX]_, ___] :> \[FormalX] /. Column[\[FormalY]_List, ___] :> Row[\[FormalY], Spacer[20]] /.
    (\[FormalH] : LineLegend | PointLegend | SwatchLegend)[\[FormalA]__] :> \[FormalH][Sequence @@ DeleteCases[{\[FormalA]}, LegendLayout -> _], LegendLayout -> {"Row", 1}], Below]];
```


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

## A driven qubit under telegraph noise: when does a single rate describe its decay?

This example uses only built-in functions and one plot helper:

```wl
(* move a plot's legend below it, laid out in a row *)
legendBelow = Function[\[FormalL], Placed[\[FormalL] /. Placed[\[FormalX]_, ___] :> \[FormalX] /. Column[\[FormalY]_List, ___] :> Row[\[FormalY], Spacer[20]] /.
    (\[FormalH] : LineLegend | PointLegend | SwatchLegend)[\[FormalA]__] :> \[FormalH][Sequence @@ DeleteCases[{\[FormalA]}, LegendLayout -> _], LegendLayout -> {"Row", 1}], Below]];
```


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

## The transmon spectrum against offset charge

This example uses only built-in functions and two plot helpers:

```wl
(* move a plot's legend below it, laid out in a row *)
legendBelow = Function[\[FormalL], Placed[\[FormalL] /. Placed[\[FormalX]_, ___] :> \[FormalX] /. Column[\[FormalY]_List, ___] :> Row[\[FormalY], Spacer[20]] /.
    (\[FormalH] : LineLegend | PointLegend | SwatchLegend)[\[FormalA]__] :> \[FormalH][Sequence @@ DeleteCases[{\[FormalA]}, LegendLayout -> _], LegendLayout -> {"Row", 1}], Below]];
(* a table of notes beside a plot's controls, the first column in bold *)
controlNotes = Function[\[FormalR], Grid[MapAt[Style[#, Bold] &, \[FormalR], {All, 1}], Alignment -> {Left, Top}, ItemSize -> {{Automatic, 40}},
    Spacings -> {1, 0.6}, BaseStyle -> {12, LineIndent -> 0}]];
```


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

## Where a DRAG pulse puts no power

This example uses QUALink, as installed on this machine:

```wl
(* QUALink, the compiler for the Quantum Machines controller *)
Needs["WolframQuantumComputation`QUALink`"];
```


A DRAG pulse has a Gaussian envelope $I(t)=e^{-(t-t_0)^2/2\sigma^2}$ ($\sigma=5$ ns, $t_0=20$ ns, 40 ns long) and a quadrature $Q(t)=-\beta\dot I(t)$, with $\beta$ to be calibrated by a sweep; the controller plays 1 ns samples. Where in frequency does each compiled pulse put no power?

With $\omega$ measured from the carrier and $\tilde f(\omega)=\int f(t)\,e^{i\omega t}dt$, the transform of $\dot I$ is $-i\omega\tilde I$, so the complex envelope has

$$
\widetilde{I+iQ}(\omega)=(1-\beta\omega)\,\tilde I(\omega),
$$

a spectral zero at $\omega=1/\beta$. With $\beta=\lambda/\alpha$, where $\alpha<0$ is the transmon's anharmonicity and $\lambda$ the DRAG strength, the usual choice $\lambda=1$ puts it at $|\omega|=|\alpha|$, on the $|1\rangle\to|2\rangle$ transition through which the qubit leaks; the sweep here, $|\beta|=\sigma$, puts it at $|\omega|=1/\sigma$.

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

## The Helstrom bound, minimized over every measurement

This example uses only built-in functions and one plot helper:

```wl
(* move a plot's legend below it, laid out in a row *)
legendBelow = Function[\[FormalL], Placed[\[FormalL] /. Placed[\[FormalX]_, ___] :> \[FormalX] /. Column[\[FormalY]_List, ___] :> Row[\[FormalY], Spacer[20]] /.
    (\[FormalH] : LineLegend | PointLegend | SwatchLegend)[\[FormalA]__] :> \[FormalH][Sequence @@ DeleteCases[{\[FormalA]}, LegendLayout -> _], LegendLayout -> {"Row", 1}], Below]];
```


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

## QAOA on qutrits: balancing the three phases of a real feeder

This example uses QuantumFramework from the local checkout, and one plot helper:

```wl
(* QuantumFramework, from the local checkout *)
PacletDirectoryLoad["/Users/mohammadb/Documents/GitHub/QuantumFramework/QuantumFramework/"];
Needs["Wolfram`QuantumFramework`"];
(* move a plot's legend below it, laid out in a row *)
legendBelow = Function[\[FormalL], Placed[\[FormalL] /. Placed[\[FormalX]_, ___] :> \[FormalX] /. Column[\[FormalY]_List, ___] :> Row[\[FormalY], Spacer[20]] /.
    (\[FormalH] : LineLegend | PointLegend | SwatchLegend)[\[FormalA]__] :> \[FormalH][Sequence @@ DeleteCases[{\[FormalA]}, LegendLayout -> _], LegendLayout -> {"Row", 1}], Below]];
```


In a low-voltage feeder each house hangs on one of three phases, and the transformer is loaded best when the three phases carry equal power. The IEEE European Low Voltage Test Feeder has 55 houses, each wired to a phase and each with a measured load profile at one-minute steps. With house $i$ drawing $a_i$ and sitting on phase $x_i\in\{0,1,2\}$, how close does one layer of QAOA, run on the whole feeder, come to equal phases?

The spread of the phase powers $P_k$ is set by their sum of squares, and

$$
\sum_k P_k^2=\sum_i a_i^2+2\sum_{i<j}a_ia_j\,\delta(x_i,x_j),\qquad \hat H_C=\sum_{i<j}a_ia_j\,\delta(\hat x_i,\hat x_j),\qquad |\psi\rangle=U_M(\theta)\,e^{-i\gamma \hat H_C}\,H^{\otimes n}|0\rangle,
$$

so balancing is a weighted Max-3-Cut with every assignment allowed. Each house is one qutrit, a three-level system whose levels are the three phases; $H$ is the three-level Hadamard (Fourier) gate, which spreads each qutrit evenly over the phases, and the mixer $U_M(\theta)=e^{-i\theta(J-I)}$, with $J$ the all-ones $3\times3$ matrix, treats the three phases alike. On qubits a house would need two qubits and a fourth level that means nothing.

In the Heisenberg picture $\delta(\hat x_1,\hat x_2)$ is carried backward through the circuit. The mixers on every other house cancel, and so does every phase gate on a pair that does not touch house 1 or 2, because these gates are all diagonal and commute with it. What is left is the Hadamard column, the phase gates touching house 1 or 2, and the two mixers on them, and each other house $k$ enters only as an average over its own three phases of a phase factor set by $a_ka_1$ and $a_ka_2$. So the one-layer $\langle \hat H_C\rangle$ is a sum over pairs of products over houses, a formula whose size grows as a power of the number of houses, not as $3^n$. The circuit (left) is the full one-layer circuit for the eight largest houses, one qutrit wire each, largest first: a gate is purple when it reaches $\delta(\hat x_1,\hat x_2)$ and grey when it cancels, and below it the formula is checked against the QuantumFramework state of five houses. The middle panel shows the three phase powers at 09:26 as wired and after the greedy rule, largest house first onto the lightest phase, with the mean as a line. The landscape (right) is the root-mean-square deviation of the three phase powers from their mean at 09:26, from the exact one-layer $\langle\hat H_C\rangle$ of all 55 houses, over $(\gamma,\theta)$:

```wl
(* IEEE European LV test feeder: 55 single-phase houses, the phase each is wired to, and its load profile in kW at one-minute steps *)
pbDir = "/Users/mohammadb/Documents/GitHub/QuantumFramework/OngoingProjects/Why QF/talks/data/ieee-european-lv";
pbLoads = Select[Import[FileNameJoin[{pbDir, "Loads.csv"}], "CSV"], StringQ[First[#]] && StringStartsQ[First[#], "LOAD"] &];
pbWired = pbLoads[[All, 4]] /. {"A" -> 0, "B" -> 1, "C" -> 2};
(* packed reals: the formula runs on whole arrays *)
pbProfiles = Developer`ToPackedArray[N[Rest[Import[FileNameJoin[{pbDir, "Load_Profiles", StringReplace[#, "Shape_" -> "Load_profile_"] <> ".csv"}], "CSV"]][[All, 2]] & /@ pbLoads[[All, 10]]]];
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
