```wl
PacletDirectoryLoad["/Users/mohammadb/Documents/GitHub/QuantumFramework/QuantumFramework"];
Needs["Wolfram`QuantumFramework`"]; Needs["Wolfram`QuantumFramework`SecondQuantization`"];
```

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### A driven, leaky cavity settles into a coherent state

A cavity mode of frequency $\omega_c$ is driven by a classical field of frequency $\omega_d$ and strength $G$, and its mirror leaks photons at rate $\kappa$. Does the field end in the same pure coherent state whatever its start?

With $\hbar=1$, the Hamiltonian, and its form in the frame rotating at $\omega_d$, are

$$
H=\omega_c\,a^\dagger a+G\left(a\,e^{i\omega_dt}+a^\dagger e^{-i\omega_dt}\right)\;\longrightarrow\;\Delta\,a^\dagger a+G\left(a+a^\dagger\right),\qquad \Delta=\omega_c-\omega_d,
$$

the loss enters as $\dot\rho=-i[H,\rho]+\kappa\,\mathcal D[a]\rho$ with $\mathcal D[L]\rho=L\rho L^\dagger-\tfrac12\{L^\dagger L,\rho\}$, and the mean field obeys $\langle\dot a\rangle=-(i\Delta+\kappa/2)\langle a\rangle-iG$, whose fixed point is $\beta=-iG/(\kappa/2+i\Delta)$.

QF evolves the vacuum, the number state $|3\rangle$ and a thermal state with $\bar n=2$ on 30 Fock levels and plots their overlap $\langle\beta|\rho(t)|\beta\rangle$ with the coherent state $|\beta\rangle$; rates are in units of $\kappa$:

```wl
balA = AnnihilationOperator[30];
balStarts = {FockState[0, 30], FockState[3, 30], ThermalState[2., 30]};
balOverlap[G_, Δ_] := With[{v = Normal[CoherentState[30][N[-I G/(1/2 + I Δ)]]["StateVector"]]},
   Re[Conjugate[v] . Normal[QuantumEvolve[Δ SuperDagger[balA] @ balA + G (balA + SuperDagger[balA]), {balA} -> {1}, #, {t, 0, 8}]["DensityMatrix"]] . v] & /@ balStarts];
balPanel[G_, Δ_] := Plot[Evaluate[balOverlap[G, Δ]], {t, 0, 8}, PlotRange -> {0, 1.02}, Frame -> True,
    PlotLegends -> {"|0\[RightAngleBracket]", "|3\[RightAngleBracket]", Row[{"thermal, ", OverBar["n"], " = 2"}]},
    FrameLabel -> {"\[Kappa] t", "\[LeftAngleBracket]\[Beta]|\[Rho]|\[Beta]\[RightAngleBracket]"},
    PlotLabel -> Row[{"G/\[Kappa] = ", G, ",   \[CapitalDelta]/\[Kappa] = ", Δ}], ImageSize -> 300];
balPanels = Outer[balPanel, {0.5, 1.5}, {0, 1, 3}];
Legended[Grid[Map[First, balPanels, {2}]], Last[balPanels[[1, 1]]]]
```

From every start, the mixed thermal state included, the overlap reaches 1 within a few $1/\kappa$: shifted by $\beta$, the master equation describes a detuned, lossy mode with no drive, which the loss empties into its vacuum, and that vacuum is $|\beta\rangle$. The drive and the detuning only set where $\beta$ lies, so the vacuum and thermal starts begin lowest where $|\beta|=G/\sqrt{\kappa^2/4+\Delta^2}$ is largest.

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

### The phase of a light field

A field mode holds $\bar n$ photons on average, either in the number state $|\bar n\rangle$, in the coherent state $|\alpha\rangle$ with $\alpha=\sqrt{\bar n}\,e^{i\pi/3}$, or in a thermal state. How sharply does each of them define a phase?

Following Susskind and Glogower, the phase exponential $E=(aa^\dagger)^{-1/2}a=\sum_n|n\rangle\langle n+1|$ has the unnormalizable eigenstates $|\varphi\rangle$, which are not orthogonal but resolve the identity, so a state $\rho$ has the phase distribution $P(\varphi)$:

$$
E|\varphi\rangle=e^{i\varphi}|\varphi\rangle,\qquad |\varphi\rangle=\sum_{n\ge0}e^{in\varphi}|n\rangle,\qquad \frac1{2\pi}\int_{-\pi}^{\pi}|\varphi\rangle\langle\varphi|\,d\varphi=1,\qquad P(\varphi)=\frac{\langle\varphi|\rho|\varphi\rangle}{2\pi}.
$$

QF builds the three states on 60 Fock levels, and the cell plots $2\pi P(\varphi)$, so a uniform distribution sits at 1:

```wl
phaseKet[φ_] := Exp[I φ Range[0, 59]];
phaseStates[nb_] := {FockState[nb, 60], CoherentState[60][N[Sqrt[nb] Exp[I Pi/3]]], ThermalState[N[nb], 60]};
phasePanel[nb_] := With[{ms = Normal[#["DensityMatrix"]] & /@ phaseStates[nb], φs = Subdivide[-N[Pi], N[Pi], 360]},
   ListLinePlot[Table[Re[Conjugate[phaseKet[φ]] . m . phaseKet[φ]], {m, ms}, {φ, φs}], DataRange -> {-Pi, Pi}, PlotRange -> All,
    PlotStyle -> {Thick, Automatic, Dashed}, PlotLegends -> {"number state", "coherent state", "thermal state"},
    Frame -> True, FrameTicks -> {{Automatic, None}, {Range[-Pi, Pi, Pi/3], None}}, FrameLabel -> {"\[CurlyPhi]", "2\[Pi] P(\[CurlyPhi])"},
    PlotLabel -> Row[{OverBar["n"], " = ", nb}], ImageSize -> 300]];
phasePanels = phasePanel /@ {1, 4, 16};
Legended[Row[First /@ phasePanels, Spacer[10]], Last[First[phasePanels]]]
```

The number and thermal states lie flat at 1 for every $\bar n$: their density matrices are diagonal in $n$, so $\langle\varphi|\rho|\varphi\rangle=\sum_n\rho_{nn}=1$ and no phase is preferred. The coherent state, a superposition of number states with locked relative phases, peaks at $\arg\alpha=\pi/3$, and the peak narrows as $\bar n$ grows.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Balanced homodyne detection of squeezed light

A signal mode $a$ in the displaced squeezed state $D(\alpha)S(r)|0\rangle$, with real $\alpha$ and $r$, meets a local oscillator, a coherent state $|\beta e^{i\varphi}\rangle$ in mode $b$, on a balanced beam splitter, and two detectors count the photons $N_c$ and $N_d$ in its outputs. How strong must the local oscillator be for the difference count to show the signal's quadrature noise?

With $S(r)=e^{r(a^2-a^{\dagger2})/2}$ and $D(\alpha)=e^{\alpha(a^\dagger-a)}$, the splitter and the quadrature that the oscillator's phase $\varphi$ selects are

$$
B=e^{\frac\pi4\left(a\,b^\dagger-a^\dagger b\right)},\qquad X(\varphi)=\tfrac12\left(a\,e^{-i\varphi}+a^\dagger e^{i\varphi}\right),
$$

and the noise of the difference count is exactly $\operatorname{Var}(N_c-N_d)=4|\beta|^2\operatorname{Var}X(\varphi)+\langle a^\dagger a\rangle$, the second term coming from the signal's own photons beating with the oscillator's vacuum fluctuations.

QF sends the two modes through $B$ on 40 Fock levels each, computes $\operatorname{Var}(N_c-N_d)/4|\beta|^2$ from the joint photon-count distribution (markers), and $\operatorname{Var}X(\varphi)$ from the signal's covariance matrix (dashed):

```wl
hdLevels = 40; hdK = Range[0, hdLevels - 1];
hdSplitter = BeamSplitterOperator[{N[Pi/4], 0}, hdLevels];
hdNoise[sig_, β_][φ_] := With[{lo = PhaseShiftOperator[φ, hdLevels] @ CoherentState[hdLevels][β], dn = Outer[Subtract, hdK, hdK]},
   With[{pr = ArrayReshape[hdSplitter[QuantumTensorProduct[sig, lo]]["ProbabilitiesList"], {hdLevels, hdLevels}]}, (Total[dn^2 pr, 2] - Total[dn pr, 2]^2)/(4 β^2)]];
hdPanel[α_, r_] := With[{sig = (DisplacementOperator[N[α], hdLevels] @ SqueezeOperator[N[r], hdLevels] @ FockState[0, hdLevels])["Normalize"], φs = Subdivide[0., N[Pi], 24]},
   With[{σ = CovarianceMatrix[sig]}, ListLogPlot[Append[Table[Transpose[{φs, hdNoise[sig, β] /@ φs}], {β, {0.5, 1., 3.}}],
      Table[{φ, {Cos[φ], Sin[φ]} . σ . {Cos[φ], Sin[φ]}/2}, {φ, Subdivide[0., N[Pi], 120]}]],
    Joined -> {False, False, False, True}, PlotStyle -> {Automatic, Automatic, Automatic, Dashed}, PlotMarkers -> {Automatic, Automatic, Automatic, None},
    PlotLegends -> {"|\[Beta]| = 0.5", "|\[Beta]| = 1", "|\[Beta]| = 3", "Var X(\[CurlyPhi])"}, PlotRange -> {0.04, 6},
    Frame -> True, FrameTicks -> {{Automatic, None}, {Range[0, Pi, Pi/4], None}},
    FrameLabel -> {"\[CurlyPhi]", Row[{"Var(", Subscript["N", "c"], " - ", Subscript["N", "d"], ") / 4|\[Beta]|\.b2"}]},
    PlotLabel -> Row[{"\[Alpha] = ", α, ",   r = ", r}], ImageSize -> 300]]];
hdPanels = Outer[hdPanel, {0.5, 1}, {0, 0.4, 0.8}];
Legended[Grid[Map[First, hdPanels, {2}]], Last[hdPanels[[1, 1]]]]
```

The markers sit above the dashed curve, so a weak oscillator buries the quadrature noise under the signal's own photons, the more so for the brighter, more displaced signal. Only the strongest oscillator dips below the coherent state's flat $1/4$ near $\varphi=0$ and $\pi$. Even it stays above $\operatorname{Var}X(\varphi)$ there, because the signal's photons must be small next to $|\beta|^2$ times the squeezed variance, not merely next to $|\beta|^2$.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Dressed states and atom-field entanglement

A two-level atom with transition frequency $\omega_a$ enters a cavity of frequency $\omega_c$ that holds a coherent field $|\alpha\rangle$ with real $\alpha=\sqrt{\bar n}$, and couples to it at strength $g$. Which initial atomic states stay nearly unentangled with the field?

With $\hbar=1$, $|e\rangle=|0\rangle$ and $\sigma_z=|e\rangle\langle e|-|g\rangle\langle g|$, the interaction $g(a\sigma_++a^\dagger\sigma_-)$ couples only $|e,n\rangle$ and $|g,n+1\rangle$. In the frame rotating at $\omega_c$, where $H=\tfrac\Delta2\sigma_z+g(a\sigma_++a^\dagger\sigma_-)$ with $\Delta=\omega_a-\omega_c$, each such pair splits into the dressed states

$$
|n,+\rangle=\cos\tfrac{\Phi_n}2|e,n\rangle+\sin\tfrac{\Phi_n}2|g,n+1\rangle,\qquad |n,-\rangle=-\sin\tfrac{\Phi_n}2|e,n\rangle+\cos\tfrac{\Phi_n}2|g,n+1\rangle,\qquad \cos\Phi_n=\frac{\Delta}{\Omega_n},\quad \sin\Phi_n=\frac{2g\sqrt{n+1}}{\Omega_n},
$$

with $\Omega_n=\sqrt{\Delta^2+4g^2(n+1)}$ and energies $\pm\Omega_n/2$ (plus $\omega_c(n+\tfrac12)$ in the lab frame). Replacing $\sqrt{n+1}$ by $\alpha$ gives the atomic states $|\pm_\alpha\rangle$, the eigenstates of the atom in the classical field $\alpha$.

QF evolves $|\psi_A\rangle|\alpha\rangle$ for $|\psi_A\rangle=|e\rangle,|+_\alpha\rangle,|-_\alpha\rangle$ on 40 Fock levels and plots the atom's von Neumann entropy $S=-\mathrm{Tr}\,\rho_A\log_2\rho_A$ with $\rho_A=\mathrm{Tr}_{\rm field}\,|\psi(t)\rangle\langle\psi(t)|$; time is in units of $1/g$:

```wl
jcdA = AnnihilationOperator[40, {2}]; jcdLower = QuantumOperator["-"];
jcdAtoms[nb_, Δ_] := With[{Φ = ArcTan[Δ, 2 Sqrt[nb]]}, QuantumState /@ N[{{1, 0}, {Cos[Φ/2], Sin[Φ/2]}, {-Sin[Φ/2], Cos[Φ/2]}}]];
jcdEntropy[nb_, Δ_][atom_] := With[{ρA = Normal[QuantumPartialTrace[QuantumEvolve[Δ/2 QuantumOperator["Z"] + SuperDagger[jcdLower] @ jcdA + jcdLower @ SuperDagger[jcdA],
       QuantumTensorProduct[atom, CoherentState[40][N[Sqrt[nb]]]], {t, 0, 30}], {2}]["DensityMatrix"]]},
   With[{λ = Clip[Re[Eigenvalues[ρA /. t -> #]], {10.^-16, 1}]}, -λ . Log2[λ]] &];
jcdPanel[nb_, Δ_] := With[{fs = jcdEntropy[nb, Δ] /@ jcdAtoms[nb, Δ]},
   Plot[{fs[[1]][s], fs[[2]][s], fs[[3]][s]}, {s, 0, 30}, PlotPoints -> 400, MaxRecursion -> 0, PlotRange -> {0, 1.02}, PlotStyle -> {Automatic, Thick, Dashed},
    PlotLegends -> {"|e\[RightAngleBracket]", Row[{"|", Subscript["+", "\[Alpha]"], "\[RightAngleBracket]"}], Row[{"|", Subscript["-", "\[Alpha]"], "\[RightAngleBracket]"}]},
    Frame -> True, FrameLabel -> {"g t", "S (bits)"}, PlotLabel -> Row[{OverBar["n"], " = ", nb, ",   \[CapitalDelta]/g = ", Δ}], ImageSize -> 300]];
jcdPanels = Outer[jcdPanel, {4, 16}, {0, 3}];
Legended[Grid[Map[First, jcdPanels, {2}]], Last[jcdPanels[[1, 1]]]]
```

An excited atom is strongly entangled within a few $1/g$; in the larger field its entropy dips near $gt=\pi\sqrt{\bar n}$, midway to the revival, almost to zero on resonance, before rising again. An atom started in a dressed state $|\pm_\alpha\rangle$ stays far less entangled throughout in the larger field, which acts more like the classical amplitude $\alpha$, but on resonance only briefly in the weaker one. Detuning lowers the excited atom's peaks but keeps its dip from reaching zero, and separates the two dressed starts, which coincide on resonance.

#| style: SlideShowNavigationBar
#| tags: SlideShowHeader

&nbsp;

### Where a two-mode squeezed vacuum is squeezed

Two field modes $a$ and $b$ start in the vacuum and are squeezed together, $|\psi\rangle=S_2(\xi)|0,0\rangle$ with $\xi=re^{i\theta}$. Where in the four-dimensional phase space is the state squeezed below the vacuum?

The two-mode squeezer creates and destroys photons in pairs, one in each mode,

$$
S_2(\xi)=\exp\left(\xi^*ab-\xi\,a^\dagger b^\dagger\right),
$$

and a phase $\theta$ only rotates mode $b$'s phase space, since $S_2(re^{i\theta})|0,0\rangle=e^{i\theta b^\dagger b}S_2(r)|0,0\rangle$, so $\xi=r$ here. With $a_1=a$, $a_2=b$, $x_k=(a_k+a_k^\dagger)/\sqrt2$ and $p_k=(a_k-a_k^\dagger)/i\sqrt2$ collected in $\mathbf r=(x_1,p_1,x_2,p_2)$, the covariance matrix is $\sigma_{kl}=\tfrac12\langle\{\Delta r_k,\Delta r_l\}\rangle$, equal to $\tfrac12\mathbb 1$ for the vacuum. $S_2$ is quadratic, so the state stays Gaussian: its Wigner function is $\propto e^{-\mathbf r^T\sigma^{-1}\mathbf r/2}$, and its marginal on any plane of two quadratures falls to $e^{-1/2}$ of its peak on the ellipse $\mathbf r^T\sigma^{-1}\mathbf r=1$ built from that plane's $2\times2$ block of $\sigma$.

QF builds $S_2(r)$ as a matrix exponential on 30 Fock levels per mode, applies it to $|0,0\rangle$, and takes $\sigma$ with `CovarianceMatrix`; each panel draws the ellipse in one plane, with the vacuum's circle dashed:

```wl
tmsA = AnnihilationOperator[30, {1}]; tmsB = AnnihilationOperator[30, {2}];
tmsSigma[r_] := tmsSigma[r] = CovarianceMatrix[MatrixExp[r (tmsA @ tmsB - SuperDagger[tmsA] @ SuperDagger[tmsB]), FockState[{0, 0}, 30]]];
tmsEllipse[σ_] := Table[MatrixPower[σ, 1/2] . {Cos[u], Sin[u]}, {u, 0, 2 Pi, Pi/60}];
tmsPanel[{i_, j_}] := With[{labels = {Subscript["x", 1], Subscript["p", 1], Subscript["x", 2], Subscript["p", 2]}},
   ListLinePlot[Append[tmsEllipse[tmsSigma[#][[{i, j}, {i, j}]]] & /@ {0.3, 0.6, 1.}, tmsEllipse[IdentityMatrix[2]/2]],
    PlotStyle -> {Automatic, Automatic, Automatic, Dashed}, PlotLegends -> {"r = 0.3", "r = 0.6", "r = 1", "vacuum"},
    AspectRatio -> 1, PlotRange -> {{-2.5, 2.5}, {-2.5, 2.5}}, Frame -> True, FrameLabel -> labels[[{i, j}]],
    PlotLabel -> Row[{"(", labels[[i]], ", ", labels[[j]], ") plane"}], ImageSize -> 280]];
tmsPanels = tmsPanel /@ {{1, 2}, {1, 3}, {2, 4}};
Legended[Row[First /@ tmsPanels, Spacer[10]], Last[First[tmsPanels]]]
```

On its own, mode 1 is a circle wider than the vacuum's, an isotropic Gaussian, so it is thermal light, noisier for larger $r$. The squeezing lives only in joint quadratures: $x_1$ and $x_2$ are anticorrelated and $p_1$ and $p_2$ correlated, so $x_1+x_2$ and $p_1-p_2$ fall inside the vacuum circle along the narrow axes of the tilted ellipses, further for larger $r$.
