Needs["Wolfram`QuantumFramework`"]
Needs["Wolfram`QuantumFramework`SecondQuantization`"]

(* The ordered form of e^(-I t H), H = 1/2 xi.h.xi + lin.xi with xi = (q1..qn, p1..pn), carries Det[D]^(-1/2), D a block
   of MatrixExp of the generator's matrix.  Det[D] winds around 0 as t grows, and the root must be the one continued
   from t = 0.  Each test compares the vacuum amplitude QF reads from its ordered form with the vacuum amplitude
   <0|MatrixExp[-I t H]|0> on a truncated Fock space, which needs no root.  Those reference amplitudes are stored in
   $reference: each was computed at the cutoff named beside it and changes by less than 10^-10 when the cutoff is
   lowered by 15 to 20 per mode. *)

$ladderHamiltonian[h_, lin_] := Module[{n = Length[h]/2, v, xi},
    v = FieldVariables[Range[n]];
    xi = Join[(v[[1]] + v[[2]])/Sqrt[2], I (v[[1]] - v[[2]])/Sqrt[2]];
    {v, BosonicNormalOrder[Total[Flatten[Table[h[[i, j]]/2 xi[[i]] ** xi[[j]], {i, 2 n}, {j, 2 n}]]] + lin . xi, v]}
]

$orderedAmplitude[h_, lin_, t_] := With[{vh = $ladderHamiltonian[h, lin]},
    N @ BosonicVEV[BosonicExpOrder[Exp[-I t vh[[2]]], vh[[1]]], vh[[1]]]]

(* mode 1 stable (frequency 1), mode 2 slowly unstable (rate 0.14), coupled by hopping: Det[D] has no dominant term *)
$stableUnstable = {{1, 1/5, 0, 0}, {1/5, 1/5, 0, 0}, {0, 0, 1, 1/5}, {0, 0, 1/5, -1/10}};
$positivePair = {{2, 0, 1/2, 1/5}, {0, 3/2, 1/3, 0}, {1/2, 1/3, 1, 0}, {1/5, 0, 0, 2}};
(* a free particle (no restoring force) coupled to an oscillator *)
$freeCoupled = {{1, 1/5, 0, 0}, {1/5, 0, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
(* three modes: an unstable mode between two stable ones *)
$threeModes = {{1, 1/5, 0, 0, 0, 0}, {1/5, 1/5, 1/5, 0, 0, 0}, {0, 1/5, 3/2, 0, 0, 0},
    {0, 0, 0, 1, 1/5, 0}, {0, 0, 0, 1/5, -1/10, 1/5}, {0, 0, 0, 0, 1/5, 3/2}};

$reference = <|
    (* cutoff 80 per mode *)
    "StableUnstable" -> <|
        2. -> 0.4879420494948277 - 0.8482849446096761 I,
        4. -> -0.46170250312198513 - 0.7993474217550107 I,
        5. -> -0.7674399864766895 - 0.4436982150841681 I,
        6. -> -0.8455333634377309 - 0.0011881531890517434 I,
        8. -> -0.38171389841195663 + 0.6536219216667478 I,
        12. -> 0.5861142155192739 + 0.009900030335851248 I|>,
    (* lin = {1/5, 0, 0, 1/7}, cutoff 90 per mode *)
    "StableUnstableDrive" -> <|
        4. -> -0.36655462137001754 - 0.7446820623056234 I,
        6. -> -0.7256621820758106 - 0.03356984515025287 I,
        8. -> -0.2910899744499087 + 0.5100352339639912 I|>,
    (* cutoff 120 per mode *)
    "FreeCoupled" -> <|5. -> -0.5585924587925921 - 0.03173930649032436 I|>,
    (* cutoff 18 per mode *)
    "ThreeModes" -> <|2. -> -0.8121220232871194 - 0.5466987407325451 I|>,
    (* cutoff 50 per mode *)
    "ComplexTime" -> <|
        3. - 0.5 I -> -0.09293844808926711 + 0.4429451265164525 I,
        10. - 0.2 I -> -0.5371059755736369 - 0.48678864374868297 I|>,
    (* h = {{2, 1/2}, {1/2, 1}}, cutoff 60 *)
    "OneMode" -> <|
        3. -> -0.41488352821408303 - 0.870896572953592 I,
        5. -> -0.9754877957687554 + 0.18344539012336308 I,
        12. -> -0.09385219550378374 - 0.9936240696152204 I|>
|>;

$maxDeviation[f_, case_, ts_] := Max[Abs[f[#] - $reference[case][N[#]]] & /@ ts]


BeginTestSection["BosonicExpOrder - root continued along t"]

VerificationTest[
    $maxDeviation[$orderedAmplitude[$stableUnstable, {0, 0, 0, 0}, #] &, "StableUnstable", {2., 5., 8., 12.}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicExpOrderBranch-StableUnstableNumericTime"
]

(* symbolic t with no dominant term in Det[D]: the principal root is kept, and the warning says its sign can flip *)
VerificationTest[
    With[{vh = $ladderHamiltonian[$stableUnstable, {0, 0, 0, 0}]},
        FreeQ[BosonicExpOrder[Exp[-I \[FormalT] vh[[2]]], vh[[1]]], Exp[_. vh[[2]]]]],
    True,
    {BosonicExpOrder::branch},
    TestID -> "BosonicExpOrderBranch-SymbolicTimeWarns"
]

(* a dominant term fixes the branch for every t, so symbolic t is silent and continues the root *)
VerificationTest[
    With[{vh = $ladderHamiltonian[{{1, 0, 1/5, 0}, {0, 3/2, 0, 1/4}, {1/5, 0, 1, 0}, {0, 1/4, 0, 3/2}}, {0, 0, 0, 0}]},
        With[{u = BosonicExpOrder[Exp[-I \[FormalT] vh[[2]]], vh[[1]]]},
            Max[Abs[N[BosonicVEV[u /. \[FormalT] -> #, vh[[1]]]] - N[BosonicVEV[BosonicExpOrder[Exp[-I # vh[[2]]], vh[[1]]], vh[[1]]]]] & /@ {3., 9., 23.}]]],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicExpOrderBranch-DominantSymbolicTimeSilent"
]

VerificationTest[
    With[{vh = $ladderHamiltonian[$stableUnstable, {0, 0, 0, 0}]},
        With[{r = BosonicVEV[BosonicExpOrder[Exp[-5 I vh[[2]]], vh[[1]]], vh[[1]]]},
            {Precision[r], Abs[N[r] - $reference["StableUnstable"][5.]] < 10^-9}]],
    {Infinity, True},
    TestID -> "BosonicExpOrderBranch-StableUnstableExactTime"
]

VerificationTest[
    $maxDeviation[$orderedAmplitude[$stableUnstable, {1/5, 0, 0, 1/7}, #] &, "StableUnstableDrive", {4., 6., 8.}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicExpOrderBranch-StableUnstableWithDrive"
]

VerificationTest[
    $maxDeviation[$orderedAmplitude[$freeCoupled, {0, 0, 0, 0}, #] &, "FreeCoupled", {5.}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicExpOrderBranch-FreeParticleCoupled"
]

VerificationTest[
    $maxDeviation[$orderedAmplitude[N[$threeModes], ConstantArray[0, 6], #] &, "ThreeModes", {2.}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicExpOrderBranch-ThreeModesMixed"
]

(* complex time: the generator is not that of a unitary, and the root advances in small steps *)
VerificationTest[
    $maxDeviation[$orderedAmplitude[$positivePair, {0, 0, 0, 0}, #] &, "ComplexTime", {3. - 0.5 I, 10. - 0.2 I}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicExpOrderBranch-ComplexTime"
]

(* one mode keeps its closed rule; a numeric generator goes through the continued root *)
VerificationTest[
    $maxDeviation[$orderedAmplitude[{{2, 1/2}, {1/2, 1}}, {0, 0}, #] &, "OneMode", {3., 5., 12.}],
    0.,
    SameTest -> (Abs[#1 - #2] < 10^-9 &),
    TestID -> "BosonicExpOrderBranch-OneModeLongTime"
]


(* exp(Pi/4 (a^2 + ad^2)) has D = Cos[Pi/2] = 0: no continued root, so it stays unordered *)
VerificationTest[
    With[{v = FieldVariables[]},
        BosonicExpOrder[Exp[Pi/4 (GeneralizedPower[NonCommutativeMultiply, v[[2, 1]], 2] + GeneralizedPower[NonCommutativeMultiply, v[[1, 1]], 2])], v] ===
            Exp[Pi/4 (GeneralizedPower[NonCommutativeMultiply, v[[2, 1]], 2] + GeneralizedPower[NonCommutativeMultiply, v[[1, 1]], 2])]],
    True,
    {BosonicExpOrder::sing},
    TestID -> "BosonicExpOrderBranch-SingularPath"
]

(* e^(alpha a^2) e^(beta ad^2) diverges for real 4 alpha beta >= 1: its vacuum element is Sum Binomial[2n, n] (alpha beta)^n.
   At 4 alpha beta = 2 the disentangled formula would give a finite value, so the product stays unordered with a message *)
VerificationTest[
    With[{v = FieldVariables[]},
        With[{e = Exp[GeneralizedPower[NonCommutativeMultiply, v[[2, 1]], 2]] ** Exp[GeneralizedPower[NonCommutativeMultiply, v[[1, 1]], 2] / 2]},
            BosonicExpOrder[e, v] === e]],
    True,
    {BosonicExpOrder::sing},
    TestID -> "BosonicExpOrderBranch-DivergentProduct"
]

(* <x|S(r)|y> written as a vacuum element: a real squeeze only rescales x, so the kernel is a delta and a wing pair
   meets 1 - 4 be de = 1 - Sech[r]^2 - Tanh[r]^2, zero for every r; the product must stop with ::sing, not divide by it *)
VerificationTest[
    With[{v = FieldVariables[]},
        With[{a = v[[2, 1]], ad = v[[1, 1]]},
            Quiet[Check[BosonicExpOrder[Exp[Sqrt[2] x a - GeneralizedPower[NonCommutativeMultiply, a, 2]/2] ** Exp[r/2 (GeneralizedPower[NonCommutativeMultiply, a, 2] - GeneralizedPower[NonCommutativeMultiply, ad, 2])] **
                Exp[Sqrt[2] y ad - GeneralizedPower[NonCommutativeMultiply, ad, 2]/2], v, Assumptions -> r > 0], "sing", BosonicExpOrder::sing], BosonicExpOrder::sing]]],
    "sing",
    TestID -> "BosonicExpOrderBranch-SymbolicSingularWings"
]

EndTestSection[]
