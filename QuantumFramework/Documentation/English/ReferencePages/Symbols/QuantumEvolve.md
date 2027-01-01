---
Template: Symbol
Name: QuantumEvolve
Context: Wolfram`QuantumFramework`
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/ref/QuantumEvolve
Keywords: [quantum evolution, Schrodinger equation, Lindblad equation, time evolution, NDSolveValue, Hamiltonian, Liouvillian, open system]
SeeAlso: [QuantumState, QuantumOperator]
RelatedGuides: [WolframQuantumComputationFramework]
---

<!--
Faithful md source for Documentation/English/ReferencePages/Symbols/QuantumEvolve.nb,
re-verified cell by cell against the repo kernel at 10b99e7e (2026-06-11).
Deliberate deviations from the .nb, each verified against the live kernel:
  1. The T1 and T2 example scales its jump operators so that the difference of the
     populations decays as Exp[-t/T1] and the coherences as Exp[-t/T2].
  2. The WhenEvent example drops the original trailing // Quiet: the cell runs
     message-free on the current kernel, so there is nothing to suppress.
  3. Prose typos fixed ("is solve", "separatedly", "NDSovle", "loses it balance")
     plus light grammar copyediting of captions (articles, agreement); a few
     captions carry an added one-line physics gloss (the Heisenberg trace
     identity, the sub/superradiant rates). The
     MergeInterpolatingFunctions section describes the two forms of the equations.
  4. Typeset PlotLegends box-strings ("\!\(\*SubscriptBox[\(r\),\(x\)]\)" and the
     FractionBox Bell-state labels) simplified to plain expressions/strings; greek
     long-name escapes written as Unicode. The structure has the same
     12 headings.
-->

## Usage

<code>[QuantumEvolve]()[*op*]</code> evolves the register state symbolically under the Hamiltonian *op*, or under a Liouvillian $\mathcal{L}$ given as *op* $=i\mathcal{L}$. The time is the first entry of <code>*op*["Parameters"]</code>, or the formal symbol `\[FormalT]` if that list is empty.

<code>[QuantumEvolve]()[*op*, *qs*, *t*]</code> evolves the initial state or observable *qs* symbolically from time 0 to *t*.

<code>[QuantumEvolve]()[*op*, *qs*, {*t*, $t_{i}$, $t_{f}$}]</code> evolves *qs* numerically from time $t_{i}$ to $t_{f}$.

<code>[QuantumEvolve]()[*op*, [None](), …]</code> gives the evolution operator.

<code>[QuantumEvolve]()[*op*, {$\mathit{L}_{1}$, $\mathit{L}_{2}$, …}, *qs*, {*t*, $t_{i}$, $t_{f}$}]</code> represents a numeric quantum state or operator as the solution of the Lindblad equation with the Hamiltonian *op* and the Lindblad operators $L_{j}$, from the initial numeric state or operator *qs*, with variable *t* as time in the range $t_{i}$ to $t_{f}$.

<code>[QuantumEvolve]()[*op*, {$\mathit{L}_{1}$, $\mathit{L}_{2}$, …} -> {$\gamma_{1}$, $\gamma_{2}$, …}, *qs*, {*t*, $t_{i}$, $t_{f}$}]</code> represents a numeric quantum state or operator as the solution of the Lindblad equation with the Hamiltonian *op* and the Lindblad operators $L_{j}$ with rates $\gamma_{j}$, from the initial numeric state or operator *qs*, with variable *t* as time in the range $t_{i}$ to $t_{f}$.

## Details & Options

- [QuantumEvolve]() evolves a quantum state symbolically or numerically. It takes a quantum operator as Hamiltonian or Liouvillian. Under a Hamiltonian alone, a state vector obeys the Schrodinger equation and a density matrix the Liouville-von Neumann equation. With Lindblad operators, a state vector too evolves as a density matrix, by the Lindblad master equation. For a Liouvillian superoperator $\mathcal{L}$, as given by `QuantumOperator["Liouvillian"[…]]` for $\mathrm{d}\rho/\mathrm{d}t=\mathcal{L}\rho$, use $i\mathcal{L}$ as *op*.

- The [Lindblad master equation](https://en.wikipedia.org/wiki/Lindbladian) is $\frac{\mathrm{d}\rho}{\mathrm{d}t} = -i[H,\rho] + \sum_i \left( L_i \rho L_i^\dagger - \tfrac{1}{2}\{L_i^\dagger L_i, \rho\} \right)$ with $\rho$ the density operator, $H$ the Hamiltonian, and $L_i$ the Lindblad operators (also called jump operators). With explicit jump rates it reads $\frac{\mathrm{d}\rho}{\mathrm{d}t} = -i[H,\rho] + \sum_i \gamma_i \left( L_i \rho L_i^\dagger - \tfrac{1}{2}\{L_i^\dagger L_i, \rho\} \right)$ with $\gamma_i$ the rates, which are real. A rate that depends on time can be negative at some times, as in the master equation of a system whose environment has memory. For rates that are not negative, one can also feed the Lindblad operators as $\sqrt{\gamma_i}\, L_i$.

- A Lindblad operator can act on some of the qudits of the Hamiltonian, and then acts as the identity on the others. On the qudits they share, the dimensions must be the same.

- The initial state can be a vector (pure state) or a density matrix. The solution is given as a density matrix or a pure state. If an initial operator is given, the Heisenberg equation is solved and a time-evolved operator is returned.

- [QuantumEvolve]() gives the solution either numerically or symbolically, depending on the inputs.

- [QuantumEvolve]() accepts the options of [DSolveValue]() and [NDSolveValue](). A numerical solver controls the error of each step, and these errors can accumulate, so a numerical density matrix can have eigenvalues a little below 0. Larger values of [AccuracyGoal]() and [PrecisionGoal]() usually reduce the errors. For such a density matrix, <code>*qs*["Physical"]</code> gives the nearest one without negative eigenvalues, and [QuantumDistance](), [QuantumSimilarity](), [QuantumEntanglementMonotone]() and [QuantumEntangledQ]() take a bound on its error as the option [Tolerance]().

- The option `"AdditionalEquations"` can be used to add any additional equations to the differential equation, e.g. using [WhenEvent]().

|   |   |   |
|:---|:---|:---|
| `"AdditionalEquations"` | `{}` | additional conditions or differential equations to be added to the Lindblad equation |

- The option `"ReturnEquations"` can be used to see the differential equations without solving them.

|   |   |   |
|:---|:---|:---|
| `"ReturnEquations"` | [False]() | when [True](), the equations, the dependent variable and the time specification are returned as a list, for an initial state or [None]() |

- For a numerical evolution with interpolating functions of time in the Hamiltonian or the Lindblad operators, the option `"MergeInterpolatingFunctions"` chooses between two ways of writing the same equations. A symbolic evolution ignores it.

|   |   |   |
|:---|:---|:---|
| `"MergeInterpolatingFunctions"` | [True]() | when [True](), the entries of sparse matrices are computed at each time from the values of the functions; when [False](), the solver is given full matrices that contain the functions. A system of more than 1024 unknowns is always solved in the first way |

## Basic Examples

Evolve a symbolic quantum state by a time-independent Hamiltonian, with independent variable *t*:

```wl
ψf = QuantumEvolve[QuantumOperator["X"], QuantumState[{α, β}], t]
```

<!-- => QuantumState; state vector {α Cos[t] - I β Sin[t], β Cos[t] - I α Sin[t]} -->

Start with the register state, without specifying any independent variable (the formal symbol $t$ is used as the time parameter):

```wl
QuantumEvolve[QuantumOperator["X"]]
```

<!-- => QuantumState; Cos[FormalT] |0⟩ - I Sin[FormalT] |1⟩ -->

If the initial state is [None](), [QuantumEvolve]() returns an evolution operator as a [QuantumOperator]():

```wl
U = QuantumEvolve[QuantumOperator["X"], None, t]
```

<!-- => Cos[t] |0⟩⟨0| - I Sin[t] |0⟩⟨1| - I Sin[t] |1⟩⟨0| + Cos[t] |1⟩⟨1| -->

Evolve $|0\rangle$ by the above unitary:

```wl
U[]
```

<!-- => Cos[t] |0⟩ - I Sin[t] |1⟩ -->

---

Define a time-dependent Hamiltonian:

```wl
h = Subscript[ω, 1]/2 Cos[α] QuantumOperator["Z"] +
  Subscript[ω, 1]/2 Sin[α] (Cos[ω t] QuantumOperator["X"] + Sin[ω t] QuantumOperator["Y"])
```

Define a symbolic initial state:

```wl
ψi = QuantumState[{Cos[α/2], Sin[α/2]}]
```

Evolve the initial state with the Hamiltonian:

```wl
ψf = QuantumEvolve[h, ψi, t];
```

Show the final state vector, with $\lambda = \sqrt{-\omega^2 + 2\omega\cos\alpha\,\omega_1 - \omega_1^2}$:

```wl
FullSimplify[Normal[ψf["StateVector"]]] /. {Sqrt[_] -> λ, 1/Sqrt[_] -> 1/λ}
```

<!-- => {E^(-I t ω/2) Cos[α/2] (Cosh[t λ/2] + I (ω - Subscript[ω,1]) Sinh[t λ/2]/λ),
        E^(I t ω/2) Sin[α/2] (Cosh[t λ/2] - I (ω + Subscript[ω,1]) Sinh[t λ/2]/λ)};
   spot-checked against a direct NDSolve integration to 2*10^-8 -->

---

Define a time-dependent Hamiltonian:

```wl
hamiltonian = ω0 QuantumOperator["JZ"] + 2 ωp Cos[ω0 t] QuantumOperator["JX"];
```

Set numerical values for the Hamiltonian parameters:

```wl
ω0 = 2 π; ωp = π/10;
tf = 2 π/ωp;
```

Find the final state:

```wl
r1 = QuantumEvolve[hamiltonian, {t, 0, tf}];
```

Plot the evolution of the Bloch vector components:

```wl
Plot[Evaluate[Re[r1[t]["BlochVector"]]], {t, 0, tf}, PlotRange -> All,
 PlotLegends -> {Subscript[r, x], Subscript[r, y], Subscript[r, z]}]
```

<!-- => Graphics; pure state, Bloch vector stays on the sphere (norm 1 to 3*10^-6) -->

Include relaxation dynamics with raising and lowering spin angular momentum operators, in a Lindblad dynamical equation:

```wl
γ = 1/20;
r2 = QuantumEvolve[hamiltonian, Sqrt[γ] {QuantumOperator["J+"], QuantumOperator["J-"]}, {t, 0, 2 tf}];
```

Plot the evolution of the Bloch vector components:

```wl
Plot[Evaluate[Re[r2[t]["BlochVector"]]], {t, 0, 2 tf}, PlotRange -> All,
 PlotLegends -> {Subscript[r, x], Subscript[r, y], Subscript[r, z]}]
```

<!-- => Graphics; Bloch vector decays toward the center (norm 0.05 at t = 2 tf) -->

---

Relaxation of a spin with equal populations in the long-time limit, with relaxation times $T_1$ for the populations and $T_2\leq 2T_1$ for the coherences:

```wl
Ls = {Sqrt[1/(2 T1)] QuantumOperator["J+"], Sqrt[1/(2 T1)] QuantumOperator["J-"], Sqrt[2/T2 - 1/T1] QuantumOperator["JZ"]};
```

Show the density matrix:

```wl
$Assumptions = T1 > 0 && 0 < T2 < 2 T1 && Ω0 > 0;
```

```wl
FullSimplify /@ Normal[QuantumEvolve[Ω0 QuantumOperator["JZ"], Ls,
     QuantumState[Array[ρ, {2, 2}]], t]["Computational"]["DensityMatrix"]] // MatrixForm
```

<!-- => {{(ρ[1,1] + ρ[2,2] + E^(-t/T1) (ρ[1,1] - ρ[2,2]))/2, E^(-t/T2 - I t Ω0) ρ[1,2]},
        {E^(-t/T2 + I t Ω0) ρ[2,1], (ρ[1,1] + ρ[2,2] - E^(-t/T1) (ρ[1,1] - ρ[2,2]))/2}} -->

## Generalizations & Extensions

### Lindblad master equation for the density matrix (Schrodinger picture)

One can solve the Lindblad master equation for the density matrix, $\partial_t \rho = -i[H,\rho] + \sum_i \gamma_i \left( L_i \rho L_i^\dagger - \tfrac{1}{2}\{L_i^\dagger L_i, \rho\} \right)$, with $\rho$ the density matrix, $L_i$ the jump operators and $\gamma_i$ the corresponding damping rates.

Set the $\Omega$, $\gamma$ and $n$ parameters of a finite-temperature amplitude-damping mechanism:

```wl
Ω = 50; γ = 1; n = 3;
```

Initial state:

```wl
ρ0 = QuantumState[{Cos[π/8], Exp[I π/4] Sin[π/8]}]
```

Set up the Hamiltonian, the jump operators and their corresponding rates. The state $|1\rangle$ has the lower energy, and `"J-"` takes $|0\rangle$ to $|1\rangle$:

```wl
H = Ω/2 QuantumOperator["Z"];
Ls = QuantumOperator /@ {"J-", "J+"};
γs = γ {n + 1, n};
```

With *H* a quantum operator as Hamiltonian, $L_i$ the jump operators, and $\gamma_i$ the corresponding rates, determine the state:

```wl
ρt = QuantumEvolve[H, Ls -> γs, ρ0, {t, 0, 1}]
```

<!-- => QuantumState (mixed, parameter t); relaxing toward populations
   {n/(2n+1), (n+1)/(2n+1)} = {3/7, 4/7} -->

Plot the evolution:

```wl
Show[QuantumState["UniformMixture"]["BlochPlot"],
 ParametricPlot3D[Evaluate[Re[ρt[t]["BlochVector"]]], {t, 0, 1}]]
```

<!-- => Graphics3D -->

Rates that are not negative can also be incorporated into the definition of the operators as $\sqrt{\gamma_i}\, L_i$. Call <code>[QuantumEvolve]()[*H*, {$\mathit{L}_{1}$, $\mathit{L}_{2}$, …}, *qs*, {*t*, $t_{i}$, $t_{f}$}]</code>:

```wl
ρt2 = QuantumEvolve[H, Sqrt[γs] Ls, ρ0, {t, 0, 1}]
```

<!-- => QuantumState; its density matrices agree with those of ρt to numerical precision -->

Plot the evolution:

```wl
Show[QuantumState["UniformMixture"]["BlochPlot"],
 ParametricPlot3D[Evaluate[Re[ρt2[t]["BlochVector"]]], {t, 0, 1}]]
```

<!-- => Graphics3D -->

One can also create the Liouvillian superoperator $\mathcal{L}$ of $\mathrm{d}\rho/\mathrm{d}t = \mathcal{L}\rho$:

```wl
ℒ = QuantumOperator["Liouvillian"[H, Ls, γs]]
```

<!-- => QuantumOperator (4x4 matrix, acting on the vectorized density matrix) -->

Compute the evolution superoperator and apply it to the initial state, $\rho_t = e^{\mathcal{L} t} \rho_0$:

```wl
expℒ = QuantumEvolve[I ℒ, None, {t, 0, 1}];
ρt3[t_] := expℒ[t][ρ0]
```

<!-- ρt3 agrees with ρt to 10^-6 -->

Plot the evolution:

```wl
Show[QuantumState["UniformMixture"]["BlochPlot"],
 ParametricPlot3D[Evaluate[Re[ρt3[t]["BlochVector"]]], {t, 0, 1}]]
```

<!-- => Graphics3D -->

Since the Liouvillian is time independent, one can also exponentiate it directly:

```wl
ρt4[t_] := Exp[ℒ t][ρ0]
```

<!-- ρt4 agrees with ρt to 10^-6 -->

Plot the evolution:

```wl
Show[QuantumState["UniformMixture"]["BlochPlot"],
 ParametricPlot3D[Evaluate[Re[ρt4[t]["BlochVector"]]], {t, 0, 1}]]
```

<!-- => Graphics3D -->

### Lindblad master equation for the operators (Heisenberg picture)

One can solve the Lindblad master equation for operators. When $H$, $L_i$ and $\gamma_i$ do not depend on time, it is $\partial_t X = i[H,X] + \sum_i \gamma_i \left( L_i^\dagger X L_i - \tfrac{1}{2}\{L_i^\dagger L_i, X\} \right)$, with $X$ the matrix representation of an operator, $L_i$ the jump operators and $\gamma_i$ the corresponding damping rates. In general, the adjoint of the evolution superoperator of the state evolves the operator, as in the following example.

Create a time-dependent random Hamiltonian of a qubit:

```wl
H = 3 Sin[t] QuantumOperator["RandomHermitian"];
```

Create three random jump operators and random damping rates:

```wl
Ls = Table[QuantumOperator["RandomHermitian"], 3];
γs = RandomReal[1, 3];
```

Create a random mixed state:

```wl
ρ0 = QuantumState["RandomMixed"];
```

Create the Liouvillian operator:

```wl
ℒ = QuantumOperator["Liouvillian"[H, Ls, γs]];
```

Generate the time evolution:

```wl
expℒ = QuantumEvolve[I ℒ, None, {t, 0, 10}];
```

Apply it to the initial state:

```wl
ρf = expℒ@ρ0;
```

Generate a random Hermitian operator:

```wl
a0 = QuantumOperator["RandomHermitian"];
```

Find the time evolution of the operator:

```wl
af = expℒ["Dagger"][a0["MatrixQuantumState"]]["Operator"];
```

Show two equivalent ways of calculating the time-dependent average value, $\operatorname{Tr}[A_0\, \rho(t)] = \operatorname{Tr}[A(t)\, \rho_0]$:

```wl
Plot[{Re[Tr[a0["Matrix"] . ρf["DensityMatrix"]]],
  Re[Tr[af["Matrix"] . ρ0["DensityMatrix"]]]}, {t, 0, 10}, PlotRange -> All]
```

<!-- => Graphics; the two curves coincide (verified equal to 10^-10 at sample times) -->

### Kossakowski equation (Lindblad generalization)

It is also possible to solve a more general form of the Lindblad equation, called the Kossakowski equation: $\partial_t \rho = -i[H,\rho] + \sum_{ij} \beta_{ij} \left( L_i \rho L_j^\dagger - \tfrac{1}{2}\{L_j^\dagger L_i, \rho\} \right)$, where $\rho$ is the density matrix, $L_i$ are the jump operators, and $\beta_{ij}$ is a positive-semidefinite matrix that encodes the rates and correlations of the jump operators. If the matrix is diagonal, the equation reduces to the Lindblad master equation.

Consider the decay of two atoms. Set the frequencies, the decay rate of each atom and the rate that couples the two decays:

```wl
γ = 0.5;
γ12 = 0.45;
ω1 = 0.9;
ω2 = 0.7;
```

Define the Hamiltonian, including only the bare energies with frequencies $\omega_1$ and $\omega_2$:

```wl
H = QuantumOperator[ω1/2 "ZI" + ω2/2 "IZ"];
```

Define the jump operators associated with the decay of each atom:

```wl
jumpOps = QuantumTensorProduct[QuantumOperator[#], QuantumOperator[#2]] & @@@ {{"-", "I"}, {"I", "-"}};
```

Create a positive-semidefinite rate matrix; a simple case is a symmetric one (positive semidefinite for $\gamma \geq |\gamma_{12}|$):

```wl
βdisp = {{γ, γ12}, {γ12, γ}};
```

Create the operator that represents the Kossakowski equation:

```wl
ℒ = QuantumOperator["Liouvillian"[H, jumpOps, βdisp]];
```

Define the initial states:

```wl
states = QuantumState /@ {"01", "PsiMinus", "PsiPlus"};
```

Generate the evolved states by applying the evolution operator to the initial states:

```wl
evolvedStates = QuantumEvolve[I ℒ, #, {t, 0, 5}] & /@ states;
```

Operator representing the total number of excitations:

```wl
totalExcitation = Total@With[{mat = {{1, 0}, {0, 0}}}, Array[QuantumOperator[mat, {#}] &, 2]];
```

Sample the observable at different times:

```wl
excitations = Table[Tr[#[t]["DensityMatrix"] . totalExcitation["Matrix"]], {t, 0, 5, 0.05}] & /@ evolvedStates;
```

The correlations between the jump operators affect the decay of different states; the singlet decays at first at the subradiant rate $\gamma - \gamma_{12}$ and the triplet at the superradiant rate $\gamma + \gamma_{12}$. The two frequencies differ, which mixes the two states, so their later decay is not exponential:

```wl
ListLinePlot[excitations, DataRange -> {0, 5},
 PlotLegends -> {"|01⟩ moderate decay", "(|01⟩-|10⟩)/√2 slow decay", "(|01⟩+|10⟩)/√2 fast decay"}]
```

<!-- => Graphics; all three curves start at 1; at t = 5 the singlet retains the most
   excitation and the triplet the least (verified ordering) -->

## Options

### "AdditionalEquations"

Any additional equations or specifications can be included in the solution, especially for piecewise or hybrid systems.

Define a Hamiltonian with a time-dependent Rabi drive and constant detuning:

```wl
Clear[hamiltonian];
hamiltonian[t_] = 10. Sin[π t] QuantumOperator["X"] - QuantumState["1"]["Operator"];
```

Find the time-dependent state, starting from the register state $|0\rangle$:

```wl
ψ = QuantumEvolve[hamiltonian[t], {t, 0, 2}];
```

Plot the probability of $|0\rangle$ in time:

```wl
Plot[ψ[t]["Probability"][[1]], {t, 0, 2}, PlotRange -> {0, 1}]
```

<!-- => Graphics -->

Redefine the time evolution, sowing the times at which the state populations cross one half (the dependent variable of the internal differential equation is the formal symbol `\[FormalS]`):

```wl
{sol, points} = Reap@QuantumEvolve[hamiltonian[t], {t, 0, 5},
   "AdditionalEquations" -> WhenEvent[Abs[Indexed[\[FormalS][t], 1]]^2 == 0.5, Sow[t]]];
```

<!-- => 20 crossings in [0, 5]; each verified to satisfy |ψ1|^2 = 0.5 to 2*10^-5 -->

Visualize it:

```wl
Plot[sol[t]["Probability"][[1]], {t, 0, 2}, Mesh -> points,
 MeshShading -> {Green, Orange}, PlotRange -> {0, 1}]
```

<!-- => Graphics -->

### "ReturnEquations"

`"ReturnEquations"` is [False]() by default. When [True](), the equations are returned together with the dependent variable and the time specification:

```wl
eqs = QuantumEvolve[QuantumOperator["XX"], {t, 0, 1}, "ReturnEquations" -> True]
```

<!-- => {{Derivative[1][FormalS][t] == SparseArray[...] . FormalS[t], FormalS[0] == SparseArray[...]}, FormalS, {t, 0, 1}} -->

Convert the sparse arrays to lists and solve the equations with [NDSolveValue]():

```wl
NDSolveValue @@ (eqs /. a_SparseArray :> Normal[a])
```

<!-- => InterpolatingFunction -->

### "MergeInterpolatingFunctions"

When interpolating functions of time appear in the Hamiltonian, this option chooses between two ways of writing the same equations.

Set the time grid and the other variables of the Hamiltonian:

```wl
time = {0, .8, 4 - .8, 4};
ω = {0, 15.8, 15.8, 0};
δ = {-16.33, -16.33, 16.33, 16.33};
Ω = ListInterpolation[ω, {time}, InterpolationOrder -> 1][t];
Δ = ListInterpolation[δ, {time}, InterpolationOrder -> 1][t];
```

Create the Hamiltonian operator:

```wl
hamiltonian = Sum[Ω/2 QuantumOperator["X", {j}] - Δ/2 QuantumOperator["I" - "Z", {j}], {j, 10}];
```

Evolve the quantum state:

```wl
ψ1 = QuantumEvolve[hamiltonian, {t, 0, 1}];
```

Plot the probability of observing the register state:

```wl
Plot[ψ1[t]["ProbabilitiesList"][[1]], {t, 0, 1}, PlotLabel -> "Population of register state in time"]
```

<!-- => Graphics -->

By default, the right side of the equation is a single function of two arguments: the list of the interpolating functions and the quantum state. At each time it computes the entries of the sparse Hamiltonian matrix from the values of the interpolating functions and multiplies the state by that matrix:

```wl
QuantumEvolve[hamiltonian, {t, 0, 1}, "ReturnEquations" -> True]
```

<!-- => equations of the form FormalS'[t] == SparseLinearFunction[{f1[t], f2[t]}, FormalS[t]] -->

With [False](), the interpolating functions stay in the entries of a single matrix:

```wl
QuantumEvolve[hamiltonian, {t, 0, 1}, "MergeInterpolatingFunctions" -> False, "ReturnEquations" -> True]
```

<!-- => equations of the form FormalS'[t] == SparseArray[...] . FormalS[t], with the
   InterpolatingFunction objects kept inside the sparse array entries -->

## Possible Issues

A numerical density matrix can have an eigenvalue a little below 0. Load the functions for harmonic oscillators:

```wl
Needs["Wolfram`QuantumFramework`SecondQuantization`"]
```

Solve the Lindblad equation of a damped oscillator from a coherent state, with the default and with larger solver goals:

```wl
a = AnnihilationOperator[];
{ρdefault, ρfine} = QuantumEvolve[a["Dagger"] @ a, {a} -> {1/5}, CoherentState[][1], {t, 0, 5}, AccuracyGoal -> #, PrecisionGoal -> #] & /@ {Automatic, 12};
```

The larger goals bring the smallest eigenvalue closer to 0:

```wl
Min[Re[Eigenvalues[Normal[#[2]["DensityMatrix"]]]]] & /@ {ρdefault, ρfine}
```

<!-- => {-2.7*10^-7, -2.2*10^-10} -->

They also bring the solution closer to the coherent state with the exact amplitude, which rotates and decays:

```wl
QuantumDistance[CoherentState[][Exp[-2. I - 0.2]], #[2], "Trace", Tolerance -> 10^-5] & /@ {ρdefault, ρfine}
```

<!-- => {7.1*10^-7, 1.2*10^-8} -->

---

If [DSolveValue]() cannot find a symbolic solution, a message is issued and the unevaluated call is returned:

```wl
Clear[ω, γ];
QuantumEvolve[1/2 Subscript[ω, 0] QuantumOperator["Z"] + γ Cos[Subscript[ω, p] t] QuantumOperator["X"], t]
```

<!-- => QuantumEvolve::error message, then the unevaluated
   DSolveValue[...] with the differential equation and the initial condition -->
