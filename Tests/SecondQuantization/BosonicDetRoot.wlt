Needs["Wolfram`QuantumFramework`"]
Needs["Wolfram`QuantumFramework`SecondQuantization`"]

(* The ordered form of e^(-I t H), H = 1/2 xi.h.xi with xi = (q1..qn, p1..pn), carries Det[D]^(-1/2), D a block of
   MatrixExp of the generator's matrix.  Det[D] winds around 0 as t grows, and the root must be the one continued
   from t = 0.  Each test compares the vacuum amplitude QF reads from its ordered form with the vacuum amplitude of
   MatrixExp on a truncated Fock space, which needs no root; the cutoffs are large enough that truncation stays
   below the tolerance at these times. *)

$truncatedAmplitude[h_, lin_, t_, d_] := Module[{n = Length[h]/2, a1, ops, xi, hm, vac},
    a1 = SparseArray[Band[{1, 2}] -> Sqrt[N @ Range[d - 1]], {d, d}];
    ops = Table[Fold[KroneckerProduct, ReplacePart[ConstantArray[IdentityMatrix[d, SparseArray], n], k -> a1]], {k, n}];
    xi = Join[(ConjugateTranspose[#] + #)/Sqrt[2.] & /@ ops, I (ConjugateTranspose[#] - #)/Sqrt[2.] & /@ ops];
    hm = Total[Flatten[Table[N[h[[i, j]]]/2 xi[[i]] . xi[[j]], {i, 2 n}, {j, 2 n}], 1]] + N[lin] . xi;
    vac = SparseArray[{1 -> 1.}, d^n];
    vac . MatrixExp[-I t hm, Normal @ vac]
]

$ladderHamiltonian[h_, lin_] := Module[{n = Length[h]/2, v, xi},
    v = FieldVariables[Range[n]];
    xi = Join[(v[[1]] + v[[2]])/Sqrt[2], I (v[[1]] - v[[2]])/Sqrt[2]];
    {v, BosonicNormalOrder[Total[Flatten[Table[h[[i, j]]/2 xi[[i]] ** xi[[j]], {i, 2 n}, {j, 2 n}]]] + lin . xi, v]}
]

$orderedAmplitude[h_, lin_, t_, ordering_ : "Normal"] := With[{vh = $ladderHamiltonian[h, lin]},
    N @ BosonicVEV[BosonicExpOrder[Exp[-I t vh[[2]]], vh[[1]], "Ordering" -> ordering], vh[[1]]]]

(* mode 1 stable (frequency 1), mode 2 slowly unstable (rate 0.14), coupled by hopping: Det[D] has no dominant term *)
$stableUnstable = {{1, 1/5, 0, 0}, {1/5, 1/5, 0, 0}, {0, 0, 1, 1/5}, {0, 0, 1/5, -1/10}};
$positivePair = {{2, 0, 1/2, 1/5}, {0, 3/2, 1/3, 0}, {1/2, 1/3, 1, 0}, {1/5, 0, 0, 2}};


BeginTestSection["BosonicDetRoot - the continued root"]

(* m = diag(-I th, I th) has D = e^(I th); past th = Pi the principal root of e^(I th) is the negative of e^(-I th/2) *)
VerificationTest[
    BosonicDetRoot[{{-5 I, 0}, {0, 5 I}}, E^(5 I)],
    E^(-5 I/2),
    SameTest -> (PossibleZeroQ[N[#1 - #2, 30]] &),
    TestID -> "BosonicDetRoot-RotationPastPi"
]

VerificationTest[
    Head[BosonicDetRoot[\[FormalT] {{-I, 0}, {0, I}}, E^(I \[FormalT])]],
    BosonicDetRoot,
    TestID -> "BosonicDetRoot-SymbolicStaysUnevaluated"
]

(* MatrixExp[s {{0, 1}, {-1, 0}} Pi/2] has the lower-right entry Cos[s Pi/2], which vanishes at s = 1 *)
VerificationTest[
    BosonicDetRoot[N[{{0, Pi/2}, {-Pi/2, 0}}], 10.^-20],
    BosonicDetRoot[N[{{0, Pi/2}, {-Pi/2, 0}}], 10.^-20],
    {BosonicDetRoot::sing},
    TestID -> "BosonicDetRoot-SingularPath"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - root continued along t"]

VerificationTest[
    Max[Abs[$orderedAmplitude[$stableUnstable, {0, 0, 0, 0}, #] - $truncatedAmplitude[$stableUnstable, {0, 0, 0, 0}, #, 80]] & /@ {2., 5., 8., 12.}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicDetRoot-StableUnstableNumericTime"
]

VerificationTest[
    With[{vh = $ladderHamiltonian[$stableUnstable, {0, 0, 0, 0}]},
        With[{u = BosonicExpOrder[Exp[-I \[FormalT] vh[[2]]], vh[[1]]]},
            {! FreeQ[u, BosonicDetRoot],
             Max[Abs[N[BosonicVEV[u /. \[FormalT] -> #, vh[[1]]]] - $truncatedAmplitude[$stableUnstable, {0, 0, 0, 0}, #, 80]] & /@ {5, 8}]}]],
    {True, 0.},
    SameTest -> (#1[[1]] === #2[[1]] && Abs[#1[[2]] - #2[[2]]] < 10^-9 &),
    TestID -> "BosonicDetRoot-StableUnstableSymbolicTime"
]

VerificationTest[
    With[{vh = $ladderHamiltonian[$stableUnstable, {0, 0, 0, 0}]},
        With[{r = BosonicVEV[BosonicExpOrder[Exp[-I \[FormalT] vh[[2]]], vh[[1]]] /. \[FormalT] -> 5, vh[[1]]]},
            {Precision[r], Abs[N[r] - $truncatedAmplitude[$stableUnstable, {0, 0, 0, 0}, 5., 80]] < 10^-9}]],
    {Infinity, True},
    TestID -> "BosonicDetRoot-StableUnstableExactTime"
]

VerificationTest[
    Max[Abs[$orderedAmplitude[$stableUnstable, {1/5, 0, 0, 1/7}, #] - $truncatedAmplitude[$stableUnstable, {1/5, 0, 0, 1/7}, #, 90]] & /@ {4., 6., 8.}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicDetRoot-StableUnstableWithDrive"
]

VerificationTest[
    Max[Abs[$orderedAmplitude[$stableUnstable, {0, 0, 0, 0}, #, "Antinormal"] - $truncatedAmplitude[$stableUnstable, {0, 0, 0, 0}, #, 80]] & /@ {4., 6., 8.}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicDetRoot-StableUnstableAntinormal"
]

(* a free particle (no restoring force) coupled to an oscillator: Det[D] winds while one mode drifts *)
VerificationTest[
    Abs[$orderedAmplitude[{{1, 1/5, 0, 0}, {1/5, 0, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}, {0, 0, 0, 0}, 5.] -
        $truncatedAmplitude[{{1, 1/5, 0, 0}, {1/5, 0, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}, {0, 0, 0, 0}, 5., 120]],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-8 &),
    TestID -> "BosonicDetRoot-FreeParticleCoupled"
]

(* three modes: an unstable mode between two stable ones *)
VerificationTest[
    Max[Abs[$orderedAmplitude[#, ConstantArray[0, 6], 2.] - $truncatedAmplitude[#, ConstantArray[0, 6], 2., 18]] & @
        N[{{1, 1/5, 0, 0, 0, 0}, {1/5, 1/5, 1/5, 0, 0, 0}, {0, 1/5, 3/2, 0, 0, 0},
           {0, 0, 0, 1, 1/5, 0}, {0, 0, 0, 1/5, -1/10, 1/5}, {0, 0, 0, 0, 1/5, 3/2}}]],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-8 &),
    TestID -> "BosonicDetRoot-ThreeModesMixed"
]

(* complex time: the generator is not that of a unitary, and the root advances in small steps *)
VerificationTest[
    Max[Abs[$orderedAmplitude[$positivePair, {0, 0, 0, 0}, #] - $truncatedAmplitude[$positivePair, {0, 0, 0, 0}, #, 50]] & /@ {3. - 0.5 I, 10. - 0.2 I}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicDetRoot-ComplexTime"
]

(* one mode keeps its closed rule; a numeric generator goes through the continued root *)
VerificationTest[
    Max[Abs[$orderedAmplitude[{{2, 1/2}, {1/2, 1}}, {0, 0}, #] - $truncatedAmplitude[{{2, 1/2}, {1/2, 1}}, {0, 0}, #, 60]] & /@ {3., 5., 12.}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicDetRoot-OneModeLongTime"
]

EndTestSection[]
