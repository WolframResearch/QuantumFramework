(* ::Package:: *)

(* ============================================================================
   Tests/CorrectedErrors.wlt

   Cases in which the package once gave a wrong number, refused valid input or
   accepted invalid input.  Each section states the physical rule, and compares the
   package with a value obtained another way: a closed form, a state vector, dense
   Pauli matrices, or exact rational arithmetic.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];
Get[FileNameJoin[{DirectoryName[FindFile["Wolfram`QuantumFramework`"], 3], "Tests", "QEC", "StateVector.wl"}]];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

hierarchyLevel[u_, opts___] := QuantumOperator[u]["CliffordHierarchyLevel", opts];

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];

ceScope[name_] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];

ceSteane = QECCode["SteaneCode"];
ceFive = QECCode["5QubitCode"];
ceRep = QECCode["Repetition"[#]] &;
(* a self-dual-type [[17, 1, 5]] code: the same eight rows for the X and the Z checks,
   every word of weight divisible by four *)
ceRows17 = {
    {1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0},
    {1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0, 1, 0, 0, 0},
    {0, 1, 0, 0, 0, 1, 0, 1, 0, 1, 1, 1, 1, 0, 0, 0, 1},
    {0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0, 1, 1, 1},
    {1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0},
    {1, 1, 1, 0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1, 1},
    {0, 0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 1, 1},
    {1, 1, 1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0}
};
ceCode17 = QECCode["CSS"[ceRows17, ceRows17]];
(* one logical qubit on nine, distance one: X on the first eight qubits, and the pairs ZZ on them *)
ceCode9 = QECCode["CSS"[{{1, 1, 1, 1, 1, 1, 1, 1, 0}}, NestList[RotateRight, {1, 1, 0, 0, 0, 0, 0, 0, 0}, 6]]];
(* the Steane code beside a four-qubit GHZ state *)
ceGHZ = QECCode[Join[StringJoin[#, "IIII"] & /@ ceSteane["Generators"], StringJoin["IIIIIII", #] & /@ {"XXXX", "ZZII", "IZZI", "IIZZ"}]];
(* a stabilizer state: no logical qubit *)
ceBell = QECCode[{"XX", "ZZ"}];

(* an answer worked out from the start, with nothing remembered *)
ceFresh = Function[expr, Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[]; expr, HoldAll];
ceTag[f_] := If[FailureQ[f], First[f], f];

(* dense Pauli products *)
cePauli[s_String] := With[{sign = If[StringStartsQ[s, "-"], -1, 1]},
    sign KroneckerProduct @@ (PauliMatrix[# /. {"I" -> 0, "X" -> 1, "Y" -> 2, "Z" -> 3}] & /@ Characters[StringDelete[s, "-" | "+"]])]


(* ============================================================================
   1.  Two logical classes that are equally likely: the lowest-numbered one is chosen
   ============================================================================ *)

(* At p = 3/4 depolarizing noise makes every Pauli equally likely, so every syndrome is a tie. *)
VerificationTest[
    ceFresh[Expand[QECLogicalErrorRate[QECCode[{"XXX", "ZZI"}], "Depolarizing"[p], "Decoder" -> {"MaximumLikelihood", 3/4}]]],
    5 p/3 - 8 p^2/9,
    TestID -> "QEC-Corrected-01-ties-take-the-lowest-class"
]


(* ============================================================================
   2, 10.  A decoder's reference rate has to make every Pauli rate a probability, and
           one check decides that for every route
   ============================================================================ *)

VerificationTest[
    ceTag @ ceRep[3]["LogicalPauliProbabilities", "BitFlip"[p], "Decoder" -> {"MaximumLikelihood", 2}],
    "refrate",
    {QECLogicalErrorRate::refrate},
    TestID -> "QEC-Corrected-02-reference-above-one-refused-for-class-probabilities"
]

(* p_Z = p - 1/100 is negative at p = 1/200, and at the automatic reference point *)
ceShifted = <|"X" -> p, "Z" -> p - 1/100|>;

VerificationTest[
    ceTag @ QECLogicalErrorRate[ceRep[3], ceShifted, "Decoder" -> {"MaximumLikelihood", 1/200}],
    "refrate",
    {QECLogicalErrorRate::refrate},
    TestID -> "QEC-Corrected-02-reference-with-a-negative-Pauli-rate-refused"
]

VerificationTest[
    ceTag @ QECLogicalErrorRate[ceRep[3], ceShifted, "Decoder" -> {"MaximumLikelihood", 1/1000}],
    "refrate",
    {QECLogicalErrorRate::refrate},
    TestID -> "QEC-Corrected-02-automatic-reference-with-a-negative-Pauli-rate-refused"
]

(* at p = 1/20 both rates are probabilities; the rate is that of a majority vote for the X
   part and of no correction for the Z part, whose parity no ZZ check sees *)
VerificationTest[
    With[{x = p, z = p - 1/100},
        Expand[# - (1 - Sum[If[i <= 1 && EvenQ[j], Multinomial[i, j, 3 - i - j] x^i z^j (1 - x - z)^(3 - i - j), 0], {i, 0, 3}, {j, 0, 3 - i}])] &[
            ceFresh[QECLogicalErrorRate[ceRep[3], ceShifted, "Decoder" -> {"MaximumLikelihood", 1/20}]]]],
    0,
    TestID -> "QEC-Corrected-02-physical-reference-gives-the-counted-rate"
]

VerificationTest[
    ceTag @ QECDetectorModel[ceRep[3], {"BitFlip"[p], "MeasurementError" -> p}, 1]["LogicalErrorRate", {"MaximumLikelihood", 2}],
    "refrate",
    {QECLogicalErrorRate::refrate},
    TestID -> "QEC-Corrected-10-detector-model-uses-the-same-reference-check"
]


(* A point that leaves a rate open does not show it is a probability: here the one-qubit
   rate is negative whatever q is. *)
VerificationTest[
    ceTag @ QECDetectorModel[ceRep[3], "Circuit"[<|"Measurement" -> p, "OneQubit" -> 1/100 - p - Abs[q]^2|>], 1]["LogicalErrorRate", {"MaximumLikelihood", p -> 1/20}],
    "refrate",
    {QECLogicalErrorRate::refrate},
    TestID -> "QEC-Corrected-10-point-that-leaves-a-rate-open-refused"
]

(* The one-qubit rate has no effect on this extraction, so no row of the model carries it:
   the point p = 2 is refused all the same, and p = 1/2 gives the rate of the readout errors. *)
ceHiddenRate = QECDetectorModel[ceRep[3], "Circuit"[<|"Measurement" -> 1/20, "OneQubit" -> p|>], 1];

VerificationTest[
    ceTag @ ceHiddenRate["LogicalErrorRate", {"MaximumLikelihood", p -> 2}],
    "refrate",
    {QECLogicalErrorRate::refrate},
    TestID -> "QEC-Corrected-10-rate-that-is-in-no-row-is-checked-too"
]

VerificationTest[
    {FreeQ[ceHiddenRate["Probabilities"], p], ceHiddenRate["LogicalErrorRate", {"MaximumLikelihood", p -> 1/2}]},
    {True, 0},
    TestID -> "QEC-Corrected-10-possible-rate-that-is-in-no-row-is-accepted"
]


(* ============================================================================
   3.  The halves of a Steane error-correction gadget are the halves of its own circuit
   ============================================================================ *)

VerificationTest[
    Table[
        With[{g = QECCircuit[ceSteane, "SteaneCorrection", "Ancilla" -> mode, "Order" -> order]},
            {halves = If[order === "BitFlipFirst", Identity, Reverse][{g["BitFlipInstructions"], g["PhaseInstructions"]}]},
            Join @@ halves === g["Instructions"]],
        {mode, {"Verified", "Encoder"}}, {order, {"BitFlipFirst", "PhaseFirst"}}],
    {{True, True}, {True, True}},
    TestID -> "QEC-Corrected-03-halves-joined-are-the-whole-gadget"
]


(* ============================================================================
   4.  The acceptance checks of the T rectangle, part by part in the order the circuit
       measures them
   ============================================================================ *)

(* Each EC gadget verifies two ancillas on seven outcomes each.  The test of the magic state
   reads four cat checks one by one and then the parity of the seven cat qubits. *)
VerificationTest[
    With[{d = ceScope["buildExtendedRectangle"][ceSteane, "T"]},
        {d["HeraldChecks"][[All, 1]], Count[d["Instructions"], {"MH", _}], d["HeraldChecks"][[9, 2]]}],
    {TakeList[Range[53], {7, 7, 7, 7, 1, 1, 1, 1, 7, 7, 7}], 53, {{1, 1, 1, 1, 1, 1, 1}}},
    TestID -> "QEC-Corrected-04-T-rectangle-checks-cover-every-herald-once-in-order"
]


(* ============================================================================
   5.  One rule for a cat state, on its own or inside a Pauli measurement
   ============================================================================ *)

(* A weight-one Pauli is measured through a single |+>, with nothing to verify. *)
VerificationTest[
    With[{cat = QECCircuit[ceSteane, "PauliMeasurement"["IIXIIII"]]["Cat"]},
        {cat["Instructions"], cat["Pairs"], cat["Heralds"], cat["ChecksCoverQ"]}],
    {{"Reset" -> 8, "H" -> 8}, {}, 0, True},
    TestID -> "QEC-Corrected-05-single-qubit-measurement-has-its-cat-state"
]

VerificationTest[
    ceTag /@ {
        QECCircuit[ceSteane, "PauliMeasurement"["XXXXIII"], "Pairs" -> {{1, 9}}],
        QECCircuit["CatState"[4], "Pairs" -> {{1, 9}}],
        QECCircuit[ceSteane, "PauliMeasurement"["XXXXIII"], "CatRepetitions" -> 0],
        QECCircuit["CatState"[4], "Repetitions" -> 0]
    },
    {"catpairs", "catpairs", "catreps", "catreps"},
    {QECCircuit::catpairs, QECCircuit::catpairs, QECCircuit::catreps, QECCircuit::catreps},
    TestID -> "QEC-Corrected-05-measurement-and-cat-state-refuse-the-same-input"
]


(* ============================================================================
   6.  Probabilities that differ by a tiny irrational amount are compared exactly
   ============================================================================ *)

(* Just above 1/2 a flip is the likelier event, so the majority is wrong: the rate is the
   probability that at most one of three qubits flips. *)
VerificationTest[
    ceFresh[Expand[QECLogicalErrorRate[ceRep[3], "BitFlip"[p], "Decoder" -> {"MaximumLikelihood", 1/2 + Sqrt[2] 10^-30}]]],
    Expand[(1 - p)^3 + 3 p (1 - p)^2],
    TestID -> "QEC-Corrected-06-near-tie-at-an-irrational-reference-decided-exactly"
]


VerificationTest[
    ceFresh[Expand[QECLogicalErrorRate[ceRep[3], "BitFlip"[p], "Decoder" -> {"MaximumLikelihood", 1/2 + # Sqrt[2] 10^-80}]]] & /@ {1, -1},
    {Expand[(1 - p)^3 + 3 p (1 - p)^2], Expand[p^3 + 3 p^2 (1 - p)]},
    TestID -> "QEC-Corrected-06-nearer-tie-on-either-side-of-one-half"
]

(* Seventeen qubits, past the enumeration: every syndrome is a near tie. *)
VerificationTest[
    Expand[QECLogicalErrorRate[ceRep[17], "BitFlip"[p], "Decoder" -> {"MaximumLikelihood", 1/2 + Sqrt[2] 10^-30}] -
        Sum[Binomial[17, k] p^k (1 - p)^(17 - k), {k, 0, 8}]],
    0,
    TestID -> "QEC-Corrected-06-near-ties-of-a-larger-code"
]

(* Closer than a thousand digits can tell the classes stay unresolved, and a message says so. *)
VerificationTest[
    ceFresh[Expand[QECLogicalErrorRate[ceRep[3], "BitFlip"[p], "Decoder" -> {"MaximumLikelihood", 1/2 + Sqrt[2] 10^-950}]]],
    p,
    {QECLogicalErrorRate::neartie},
    TestID -> "QEC-Corrected-06-unresolved-comparison-is-reported"
]

(* The factors are primes the modular arithmetic of the transform uses: a difference that is a
   multiple of them is still a difference. *)
VerificationTest[
    ceFresh[Expand[QECLogicalErrorRate[ceRep[3], "BitFlip"[p], "Decoder" -> {"MaximumLikelihood", 1/2 + Sqrt[2] 4194301 4194287 4194277 10^-970}]]],
    p,
    {QECLogicalErrorRate::neartie},
    TestID -> "QEC-Corrected-06-unresolved-difference-divisible-by-the-primes-is-reported"
]

(* A tie that holds at every rate is a tie at an irrational one too, and needs no warning:
   the XXX, ZZI code under depolarizing noise has classes related by symmetry. *)
VerificationTest[
    ceFresh[Expand[QECLogicalErrorRate[QECCode[{"XXX", "ZZI"}], "Depolarizing"[p], "Decoder" -> {"MaximumLikelihood", #}]]] & /@ {Sqrt[2]/20, 7/100} // Apply[SameQ],
    True,
    TestID -> "QEC-Corrected-06-symmetric-tie-at-an-irrational-rate-is-exact"
]

(* where the longer arithmetic stops, the undecided syndromes are reported *)
VerificationTest[
    With[{limit = First[Names["Wolfram`QuantumFramework`QEC`*`$demMixDigitsBits"]]},
        Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];
        Block @@ Join[ToExpression["{" <> limit <> " = 1, $QECLimits = <|\"ErrorList\" -> 1|>}", InputForm, Hold],
            Hold[PolynomialQ[QECLogicalErrorRate[ceRep[3], "BitFlip"[p], "Decoder" -> {"MaximumLikelihood", 1/2 + Sqrt[2] 10^-30}], p]]]],
    True,
    {QECLogicalErrorRate::neartie},
    TestID -> "QEC-Corrected-06-undecided-near-ties-are-reported"
]


(* ============================================================================
   7.  Maximum likelihood is computed or refused, never replaced by another decoder
   ============================================================================ *)

VerificationTest[
    ceTag /@ (QECLogicalErrorRate[QECCode["DistanceTwo"[24]], "BitFlip"[1/50], 10, "Decoder" -> #] & /@
        {"MaximumLikelihood", {"MaximumLikelihood", Automatic}}),
    {"carried", "carried"},
    {QECLogicalErrorRate::carried, QECLogicalErrorRate::carried},
    TestID -> "QEC-Corrected-07-both-spellings-refuse-a-code-too-large"
]


(* ============================================================================
   8.  An unknown order of the two corrections is refused by every gadget that takes one
   ============================================================================ *)

VerificationTest[
    ceTag /@ {
        QECCircuit[ceSteane, "FaultTolerant"[{"Reset" -> 1, "Measurement" -> 1}], "Order" -> "Sideways"],
        QECCircuit[ceSteane, "SteaneCorrection", "Order" -> "Sideways"],
        QECCircuit[ceSteane, "ExtendedRectangle"["Wait"], "Order" -> "Sideways"]
    },
    {"order", "order", "order"},
    {QECCircuit::order, QECCircuit::order, QECCircuit::order, General::stop},
    TestID -> "QEC-Corrected-08-unknown-correction-order-refused"
]


(* ============================================================================
   9.  A run is accepted when the checks its faults trip cancel, whatever each fault
       would do alone
   ============================================================================ *)

(* Fault A fires the detector and trips the check; fault B flips the logical operator and
   trips the same check.  Alone, each is rejected.  Together the run is accepted, the
   detector has fired and the logical operator is flipped: the best table answers "flipped",
   so nothing accepted is decoded wrongly.  A table of single faults has no answer and fails
   with probability a b. *)
cePair = <|
    "DetectorMatrix" -> {{1}, {0}}, "ObservableMatrix" -> {{0}, {1}}, "HeraldMatrix" -> {{1}, {1}},
    "Probabilities" -> {1/10, 1/7}, "Locations" -> {{"A", 1}, {"B", 2}},
    "Detectors" -> 1, "Observables" -> 1, "Heralds" -> 1, "Rounds" -> 1, "Checks" -> 1
|>;

VerificationTest[
    With[{r = ceScope["demExactFailure"][cePair, #]}, {r["Failure"], r["Acceptance"]}] & /@ {<|0 -> 0|>, ceScope["demMaximumLikelihoodTable"][cePair]},
    With[{both = 1/10 1/7}, {{both, 9/10 6/7 + both}, {0, 9/10 6/7 + both}}],
    TestID -> "QEC-Corrected-09-two-faults-with-cancelling-heralds-are-decoded"
]


(* ============================================================================
   11.  Failures far rarer than the rounding of one survive the transform
   ============================================================================ *)

(* A majority vote fails when more than half of the qubits flip; above 1/2 the best decoder
   answers the opposite. *)
ceTail[n_, q_] := With[{e = Min[q, 1 - q]}, Sum[Binomial[n, k] e^k (1 - e)^(n - k), {k, (n + 1)/2, n}]];

VerificationTest[
    Function[{n, typed, exact},
        Abs[ceFresh[QECLogicalErrorRate[ceRep[n], "BitFlip"[typed], "Decoder" -> "MaximumLikelihood"]] / ceTail[n, exact] - 1] < 10^-10
    ] @@@ {
        {3, N[10^-30, 20], 10^-30}, {7, N[10^-8, 20], 10^-8}, {3, 1. - 2.^-53, 1 - 2^-53}, {3, 10^-30, 10^-30}, {3, 1.*^-30, 10^-30}},
    {True, True, True, True, True},
    TestID -> "QEC-Corrected-11-rare-failures-match-the-binomial-tail"
]


(* Four probabilities whose decimals add up to one only after rounding: the largest is one
   minus the others. *)
VerificationTest[
    Abs[ceFresh[QECLogicalErrorRate[ceRep[3], {1.*^-30, 1, 0, 0}]] / ceTail[3, 1 - 10^-30] - 1] < 10^-10,
    True,
    TestID -> "QEC-Corrected-11-tiny-probability-of-no-error-kept"
]


(* ============================================================================
   12.  A threshold needs the larger code to be the better one at low noise
   ============================================================================ *)

(* Under depolarizing noise a repetition code votes away X and Y flips but never sees the
   parity of the Z and Y errors, and that parity gets worse with size. *)
ceVote[n_, q_] := 1 - Sum[If[x + y <= (n - 1)/2 && EvenQ[y + z], Multinomial[x, y, z, n - x - y - z] (q/3)^(x + y + z) (1 - q)^(n - x - y - z), 0],
    {x, 0, n}, {y, 0, n - x}, {z, 0, n - x - y}];

VerificationTest[
    With[{th = QECThreshold["Repetition"[{3, 5, 7}], "Depolarizing"[p], All]},
        {Simplify[th["Rates"][#] - ceVote[#, p], 0 < p < 3/4] & /@ {3, 5, 7},
         Coefficient[ceVote[#, p], p] & /@ {3, 5, 7},
         th["Value"], Values[th["Crossings"]]}],
    {{0, 0, 0}, {2, 10/3, 14/3}, Missing["NoLowNoiseAdvantage"], {Missing["NoLowNoiseAdvantage"], Missing["NoLowNoiseAdvantage"]}},
    TestID -> "QEC-Corrected-12-repetition-codes-have-no-depolarizing-threshold"
]

VerificationTest[
    With[{th = QECThreshold["Repetition"[{3, 5, 7}], "BitFlip"[p], All]}, {th["Value"], Values[th["Crossings"]]}],
    {1/2, {Missing["NoCrossing"], Missing["NoCrossing"]}},
    TestID -> "QEC-Corrected-12-bit-flip-threshold-of-the-repetition-code-kept"
]

(* The rule on differences whose shape is known: a tangency at 1/4 before a true crossing at
   1/2; a difference that only touches zero; one that starts positive; and one with equal
   leading terms, whose sign at low noise is that of the cubic term. *)
VerificationTest[
    With[{roots = Union[x /. Solve[# == 0 && 0 < x < 1, x, Reals]]}, ceScope["exactCrossingFrom"][#, x, 0, 1, roots]] & /@
        {x (x - 1/4)^2 (x - 1/2), -x^2 (x - 1/4)^2, x^2 (x - 1/3) (x - 2/3), x^3 (x - 1/3) (2/3 - x)},
    (* the crossing, and the end of the range next to zero, where the curves may only touch *)
    {{1/2, 1/4}, {Missing["NoCrossing"], 1/4}, {Missing["NoLowNoiseAdvantage"], Missing["NoLowNoiseAdvantage"]}, {1/3, 1/3}},
    TestID -> "QEC-Corrected-12-first-change-from-negative-to-positive"
]

VerificationTest[
    QECThreshold[{ceRep[3], ceRep[3]}, "BitFlip"[p]],
    Missing["IdenticalCurves"],
    TestID -> "QEC-Corrected-12-identical-curves-reported-as-such"
]

(* One pair without a low-noise advantage does not hide another pair's crossing. *)
VerificationTest[
    With[{th = QECThreshold[{ceFive, ceSteane, QECCode["ShorCode"]}, "Depolarizing"[p], All, "Decoder" -> {"MaximumLikelihood", 1/1000}]},
        {th["Crossings"][{5, 7}], MissingQ[th["Crossings"][{7, 9}]], AnyTrue[th["Caveats"], StringContainsQ["No crossing was found for the sizes {5, 7}"]]}],
    {Missing["NoLowNoiseAdvantage"], False, True},
    TestID -> "QEC-Corrected-12-pairs-reported-separately"
]

(* Sampled curves with differences given in standard errors, point by point: a supported
   crossing; the larger code better throughout; worse throughout; nothing resolved; and a
   low-noise disadvantage before an apparent crossing. *)
ceSamples[z_] := MapThread[{#1, Around[1/10., 0.001/Sqrt[2]], Around[1/10. + 0.001 #2, 0.001/Sqrt[2]]} &, {Range[Length[z]]/20., z}];

VerificationTest[
    First[ceScope["sampledCrossing"][ceSamples[#], {}]] & /@ {
        {-4, -5, -3, -1, 1, 4, 5}, {-4, -5, -3, -1, -2, -4, -5}, {4, 5, 3, 2, 2, 3, 3}, {.5, -.2, .1, .4, -.5, .3, .2}, {5, 4, -6, -5, 5, 5, 6}
    } // MapAt[Function[a, Abs[a - Sqrt[0.2 0.25]] < 10^-10], 1],
    {True, Missing["AboveRange"], Missing["BelowRange"], Missing["Unresolved"], Missing["Unresolved"]},
    TestID -> "QEC-Corrected-12-sampled-crossing-needs-support-on-both-sides"
]

(* The rate of the noise can be written on any scale. *)
VerificationTest[
    QECThreshold["Repetition"[{3, 5}], "BitFlip"[# p]] & /@ {10^31, 10^-3},
    {1/(2 10^31), 500},
    TestID -> "QEC-Corrected-12-crossing-does-not-depend-on-the-scale-of-the-rate"
]

(* Four neighbouring points at two standard errors are four standard errors together: the
   larger code is worse at low noise, whatever happens later; the same evidence against the
   reversal counts too. *)
VerificationTest[
    First[ceScope["sampledCrossing"][ceSamples[#], {}]] & /@ {{2, 2, 2, 2, -9, -9, -9, 9, 9, 9}, {-9, -9, -9, 9, 9, 9, -2, -2, -2}},
    {Missing["Unresolved"], Missing["Unresolved"]},
    TestID -> "QEC-Corrected-12-neighbouring-points-against-count-together"
]

(* The crossing lies where all the points together put the change, here between the coarse
   points 0.01 and 0.02; a rate sampled in both sweeps is one point. *)
ceSamplesAt[grid_, z_] := MapThread[{#1, #2, #3} &, {grid, ceSamples[z][[All, 2]], ceSamples[z][[All, 3]]}];

VerificationTest[
    With[{c = First[ceScope["sampledCrossing"][ceSamplesAt[N[#1], #2], ceSamplesAt[N[#3], #4]]]}, NumericQ[c] && #5 < c < #6] & @@@ {
        {.04 2^(Range[0, 6]/2), {-1, 2, 2, 2, 2, 2, 2}, .005 2^Range[0, 6], {-9, -9, 9, 9, 9, 9, 9}, 0.01, 0.02},
        {{1/50, 1/40, 1/30}, {-5, 5, 6}, {1/100, 1/50, 1/25}, {-9, -4, 9}, 0.02, 0.025},
        {{1/50, 1/40, 1/30}, {-5, 1, 5}, {1/100, 1/40, 1/25}, {-9, 3, 9}, 0.02, 0.025}},
    {True, True, True},
    TestID -> "QEC-Corrected-12-crossing-lies-where-the-evidence-puts-it"
]

(* The two sweeps reach one rate by two roundings, and it is one point of the evidence, whose
   two samples cancel here; so the crossing is there.  The curves cross at 2/25. *)
VerificationTest[
    With[{c = First[ceScope["sampledCrossing"][
            ceSamplesAt[{0.05, 0.07745966692414832, 0.09, 0.12}, {-5, 1, 4, 6}], ceSamplesAt[{0.02, 0.07745966692414835, 0.3}, {-9, -1, 9}]]]},
        0.05 < c < 0.09],
    True,
    TestID -> "QEC-Corrected-12-one-rate-with-two-roundings-is-one-point"
]

VerificationTest[
    SeedRandom[2];
    With[{c = QECThreshold["Repetition"[{3, 5}], "BitFlip"[p/(p + 2/25)], All, "Shots" -> 5000, "Decoder" -> "MinimumWeight", "DecoderReach" -> 2]},
        {Abs[c["Value"] - 2/25] < 0.02, #1 < 2/25 < #2 & @@ First[c["Evidence"]]["Between"]}],
    {True, True},
    TestID -> "QEC-Corrected-12-sampled-threshold-lies-between-its-rates"
]

(* two roots closer than any fixed resolution *)
VerificationTest[
    ceScope["exactCrossingFrom"][-x (x - #1) (x - #1 - #2), x, 0, 1, {#1, #1 + #2}] & @@@ {{1/2, 10^-32}, {1/Sqrt[2], 10^-60}},
    {{1/2, 1/2}, {1/Sqrt[2], 1/Sqrt[2]}},
    TestID -> "QEC-Corrected-12-close-roots-separated"
]

(* The advantage seen in the coarse sweep counts when the fine sweep starts near the crossing. *)
VerificationTest[
    MissingQ[First[ceScope["sampledCrossing"][ceSamples[{-1, 4, 5, 6}], #]]] & /@ {{}, {{0.001, Around[0.1, 0.001], Around[0.09, 0.001]}}},
    {True, False},
    TestID -> "QEC-Corrected-12-coarse-sweep-evidence-kept"
]


(* ============================================================================
   13.  A T rectangle only where the construction performs T or its inverse and accepts its
        own magic state every time
   ============================================================================ *)

VerificationTest[
    QECCircuit[#, "ExtendedRectangle"["T"]]["LogicalGate"] & /@ {ceSteane, ceCode17, ceCode9},
    {SuperDagger["T"], "T", "T"},
    TestID -> "QEC-Corrected-13-rectangle-named-by-the-gate-it-performs"
]

VerificationTest[
    ceTag[QECCircuit[#, "ExtendedRectangle"["T"]]] & /@ {QECCode["ShorCode"], QECCode["Surface"[3]], ceGHZ},
    {"rectanglelocation", "rectanglelocation", "rectanglelocation"},
    {QECCircuit::rectanglelocation, QECCircuit::rectanglelocation, QECCircuit::rectanglelocation, General::stop},
    TestID -> "QEC-Corrected-13-codes-without-a-certain-test-refused"
]

(* The state vector of the package's own magic state, and the expectation of the operator the
   cat measures, T X T^dagger on every qubit: the run is accepted with probability
   (1 + <U>)/2.  For the last code, refused above, the state its transversal S asks for is
   never accepted. *)
ceMagicAcceptance[code_, gate_] := With[{n = code["Qubits"], prep = ceScope["magicStateInstructions"][First[code], 0, gate]},
    {psi = stateVector[prep, n],
     moved = stateVector[Join[prep, Catenate @ Table[{{"Tdg", q}, {"X", q}, {"T", q}}, {q, n}]], n]},
    Round[(1 + Re[Conjugate[psi] . moved]) / 2, 10^-9]
];

VerificationTest[
    {ceMagicAcceptance[ceSteane, "Tdg"], ceMagicAcceptance[ceCode9, "T"], ceMagicAcceptance[ceCode17, "T"], ceMagicAcceptance[ceCode17, "Tdg"], ceMagicAcceptance[ceGHZ, "Tdg"]},
    {1, 1, 1, 1/2, 0},
    TestID -> "QEC-Corrected-13-fault-free-magic-state-accepted-with-certainty"
]

(* The rectangle's own injection, run on a state vector: its magic preparation, its CNOTs,
   and for each word its data readout can give the correction it states, when the outcome at
   position `wrong` is reported wrongly (0 for none).  The result is the smallest overlap
   with the ideal output, on an unequal superposition, for each logical outcome. *)
ceInjection[code_, wrong_List] := Module[
    {n = code["Qubits"], a = First[code], r = QECCircuit[code, "ExtendedRectangle"["T"]], range, parts, fix, instr, before, magic, vector, zero, one, amps = {3/5., 4/5. Exp[I/3]}, joint, ideal, words},
    range = Range[0, 2^n - 1];
    parts = r["Parts"]; fix = r["InjectionCorrection"];
    instr = Replace[r["Instructions"], (g_ -> q_) :> Flatten[{g, q}], {1}];
    before = Total[Lookup[parts, {"LeadingEC", "MagicPreparation", "MagicEC", "MagicTest"}]];
    magic = Join[instr[[parts["LeadingEC"] + Range[parts["MagicPreparation"]]]] /. {"Reset" -> "R", SuperDagger["T"] -> "Tdg", SuperDagger["S"] -> "Sdg"},
        Cases[instr[[before + Range[parts["Injection"]]]], {"CNOT", __}]];
    vector = stateVector;
    zero = ceScope["cssZeroInstructions"][a, 0];
    one = Join[zero, {"X", #} & /@ (fix["LogicalX"] - n)];
    (* rows: the data word; columns: the magic block *)
    joint = amps . (ArrayReshape[vector[Join[#, magic], 2 n], {2^n, 2^n}] & /@ {zero, one});
    ideal = amps . {vector[zero, n], If[r["LogicalGate"] === "T", Exp[I Pi/4], Exp[-I Pi/4]] vector[one, n]};
    words = Select[range, Norm[joint[[# + 1]]] > 10^-8 &];
    KeySort @ GroupBy[
        Flatten[Table[
            With[{v = Normalize[joint[[w + 1]]], word = IntegerDigits[w, 2, n]},
                {true = Mod[Total[word[[fix["LogicalZ"]]]], 2], read = r["InjectionOutcome", If[k === 0, word, MapAt[1 - # &, word, k]]]},
                {out = If[read === 0, v,
                    Fold[#1 I^BitGet[range, 2 n - Last[#2]] &, v[[BitXor[range, Total[2^(2 n - fix["LogicalX"])]] + 1]], instr[[fix["PhaseGates"]]]]]},
                true -> Abs[Conjugate[ideal] . out]],
            {w, words}, {k, wrong}]],
        First -> Last, Round[Min[#], 10^-9] &]
];

VerificationTest[
    {ceInjection[ceCode9, {0}], ceInjection[ceSteane, {0}]},
    {<|0 -> 1, 1 -> 1|>, <|0 -> 1, 1 -> 1|>},
    TestID -> "QEC-Corrected-13-the-rectangle's-own-injection-performs-its-gate"
]

(* One wrong outcome of the data readout is not a logical error in a code of distance three. *)
VerificationTest[
    ceInjection[ceSteane, Range[7]],
    <|0 -> 1, 1 -> 1|>,
    TestID -> "QEC-Corrected-13-one-wrong-outcome-does-not-spoil-the-gate"
]

(* The phase gates act on the outcomes, so none is placed before the last of them; the waits
   this makes are locations. *)
VerificationTest[
    With[{d = First[QECCircuit[ceSteane, "ExtendedRectangle"["T"]]]},
        {instr = d["Instructions"], after = d["After"]},
        {layers = ceScope["circuitInstructionLayers"][instr, d["Qubits"], after], free = ceScope["circuitInstructionLayers"][instr, d["Qubits"]]},
        {Length[after], Min[layers[[Keys[after]]]] > Max[layers[[Flatten[Position[Take[instr, Min[Keys[after]] - 1], {"M", _}]]]]],
         Min[free[[Keys[after]]]] > Max[free[[Flatten[Position[Take[instr, Min[Keys[after]] - 1], {"M", _}]]]]],
         Length[d["LocationList"]] - Length[instr] - Length[ceScope["exRecLiveWaits"][instr, d["Qubits"]]] > 0}],
    {7, True, False, True},
    TestID -> "QEC-Corrected-13-phase-gates-wait-for-the-outcomes"
]

(* a list of gates cannot say that a gate waits for an outcome *)
VerificationTest[
    ceTag /@ {QECCircuit[ceSteane, "ExtendedRectangle"["T"]]["QuantumCircuitOperator"], QECCircuit[ceSteane, "ExtendedRectangle"["T"]]["Diagram"],
        QECCircuit[ceSteane, "ExtendedRectangle"["H"]]["InjectionCorrection"]},
    {"conditional", "conditional", Missing["NotApplicable"]},
    {QECCircuit::conditional, QECCircuit::conditional},
    TestID -> "QEC-Corrected-13-conditional-gates-are-not-drawn-as-certain-ones"
]

(* The same with the injection written out here, one step at a time. *)
VerificationTest[
    Module[{n = 9, a = First[ceCode9], zero, one, amps = {3/5., 4/5. Exp[I/3]}, magic, xs, zs, joint, branch, ideal, outcomes, fix},
        xs = Flatten @ Position[First[ceScope["codeLogicalVectors"][a]["X"]][[1 ;; n]], 1];
        zs = Flatten @ Position[First[ceScope["codeLogicalVectors"][a]["Z"]][[n + 1 ;; 2 n]], 1];
        zero = stateVector[ceScope["cssZeroInstructions"][a, 0], n];
        one = stateVector[Join[ceScope["cssZeroInstructions"][a, 0], {"X", #} & /@ xs], n];
        magic = stateVector[ceScope["magicStateInstructions"][a, 0, "T"], n];
        (* amplitude table over (data word, magic word); the CNOT adds the magic word to the data word *)
        joint = Transpose[Table[With[{d = amps . {zero, one}}, d[[BitXor[Range[0, 2^n - 1], m] + 1]] magic[[m + 1]]], {m, 0, 2^n - 1}]];
        ideal = amps . {zero, Exp[I Pi/4] one};
        outcomes = Select[Range[0, 2^n - 1], Norm[joint[[# + 1]]] > 10^-8 &];
        (* logical X, then S on every qubit *)
        fix[v_] := v[[BitXor[Range[0, 2^n - 1], Total[2^(n - xs)]] + 1]] I^(DigitCount[Range[0, 2^n - 1], 2, 1]);
        branch = GroupBy[outcomes, Mod[Total[IntegerDigits[#, 2, n][[zs]]], 2] &,
            Min[Function[m, Abs[Conjugate[ideal] . If[OddQ[Total[IntegerDigits[m, 2, n][[zs]]]], fix, Identity][Normalize[joint[[m + 1]]]]]] /@ #] &];
        Round[KeySort[branch], 10^-9]
    ],
    <|0 -> 1, 1 -> 1|>,
    TestID -> "QEC-Corrected-13-injection-performs-T-on-both-outcomes"
]

VerificationTest[
    With[{th = QECThreshold[ceSteane, All, "GateSet" -> "Universal"]}, th["ExtendedRectangles"]["T"]["LogicalGate"]],
    SuperDagger["T"],
    TestID -> "QEC-Corrected-13-universal-protocol-names-its-non-Clifford-gate"
]


(* ============================================================================
   14.  Counting sets of t + 1 faults bounds logical failure only when t faults cannot
        cause one
   ============================================================================ *)

VerificationTest[
    ceTag /@ {QECCircuit[ceCode17, "ExtendedRectangle"["Preparation"]]["ThresholdBound"], QECCircuit[ceCode17, "ExtendedRectangle"["T"]]["ThresholdBound"],
        QECThreshold[ceCode17, All], QECThreshold[ceCode17, All, "Counting" -> "BadSets"]},
    {"distance", "distance", "distance", "distance"},
    {QECCircuit::distance, QECCircuit::distance, QECThreshold::distance, QECThreshold::distance},
    TestID -> "QEC-Corrected-14-no-threshold-from-counting-three-faults"
]

(* The fault count itself stays: every set of three locations, over the acceptance of the
   three verified ancillas. *)
VerificationTest[
    With[{r = QECCircuit[ceCode17, "ExtendedRectangle"["Preparation"]]},
        {r["Correctable"], r["Verifications"], Simplify[r["BadProbabilityBound", p] - Binomial[r["Locations"], 3] p^3 / (1 - r["PreparationLocations"] p)^3]}],
    {2, 3, 0},
    TestID -> "QEC-Corrected-14-fault-count-bound-kept"
]

(* A probability is at most one: past the rate where the acceptance is not known to be
   positive the bound says nothing. *)
VerificationTest[
    With[{r = QECCircuit[ceCode17, "ExtendedRectangle"["Preparation"]]},
        {r["BadProbabilityBound", 1/100], r["BadProbabilityBound", 1/r["PreparationLocations"]], 0 < r["BadProbabilityBound", 10^-5] < 1,
         QECCircuit[ceSteane, "ExtendedRectangle"["Preparation"]]["MalignantProbabilityBound", 1/10]}],
    {1, 1, True, 1},
    TestID -> "QEC-Corrected-14-bound-is-never-outside-zero-and-one"
]

(* Why: the same error X on two qubits of both copies of the ancilla passes the comparison.
   Two X faults at chosen locations of the preparation are enough to leave, after the
   correction that follows, an error outside the stabilizer with no syndrome. *)
VerificationTest[
    With[{instr = ceScope["encodedZeroPreparation"][First[ceCode17], "Verified", 0, 17]},
        {run = ceScope["framePropagateBatch"][instr, 34, {{{61, 5, {1, 0}}, {101, 22, {1, 0}}}}]},
        {x = run["Frame"][[1, 1, ;; 17]], heralds = run["Heralds"][[1]]},
        (* the lightest X error with the same syndrome under the Z checks *)
        {fix = First @ Select[Total[UnitVector[17, #] & /@ #] + ConstantArray[0, 17] & /@ Subsets[Range[17], 2], Mod[ceRows17 . (# - x), 2] === ConstantArray[0, 8] &]},
        {(* accepted: the eight Z checks and the logical Z agree on the two copies *)
         Mod[Append[ceRows17, ConstantArray[1, 17]] . heralds, 2],
         (* what is left commutes with every check, and anticommutes with Z on all 17 qubits *)
         Mod[ceRows17 . (x + fix), 2], Mod[Total[x + fix], 2]}],
    {ConstantArray[0, 9], ConstantArray[0, 8], 1},
    TestID -> "QEC-Corrected-14-two-faults-can-make-a-logical-error"
]


(* ============================================================================
   15.  A rate equal to zero is zero, however it is written
   ============================================================================ *)

ceZeroRate[z_] := QECLogicalErrorRate[ceSteane, "Circuit"[<|"OneQubit" -> 1/100, "TwoQubit" -> z, "Measurement" -> 1/100|>], "Rounds" -> 1, "Basis" -> "Z"];

VerificationTest[
    With[{exact = ceZeroRate[0]}, {Abs[ceZeroRate[0.] / exact - 1] < 10^-12, Abs[ceZeroRate[0``20] / exact - 1] < 10^-12}],
    {True, True},
    TestID -> "QEC-Corrected-15-decimal-zero-is-zero"
]


(* An idle rate of zero is no rate: the locations share 2 p, and 4 p^2 never meets it below
   p = 1/2. *)
VerificationTest[
    Table[ceRep[3]["Pseudothreshold", "Circuit"[<|"Measurement" -> 2 p, "Idle" -> z|>], All, "Rounds" -> 1][#] & /@ {"Value", "PhysicalErrorRate"}, {z, {0, 0.}}] // SameQ @@ # &,
    True,
    TestID -> "QEC-Corrected-15-decimal-zero-does-not-change-the-reference"
]


(* ============================================================================
   16.  A decoder given as an object keeps its reach, and is refused when measurements are noisy
   ============================================================================ *)

(* Repetition code of five: up to one, or up to two, flips are corrected and nothing else is.
   With noisy measurements the same decoder does not say how to use several syndromes. *)
VerificationTest[
    With[{d = QECDecoder[ceRep[5], "DecoderReach" -> #]}, {
        QECLogicalErrorRate[ceRep[5], "BitFlip"[1/20], "Decoder" -> d],
        FailureQ[QECLogicalErrorRate[ceRep[5], {"BitFlip"[1/20], "MeasurementError" -> 1/30}, "Rounds" -> 2, "Decoder" -> d]]}] & /@ {1, 2},
    {1 - Total[Table[Binomial[5, j] (1/20)^j (19/20)^(5 - j), {j, 0, #}]], True} & /@ {1, 2},
    {QECDecoder::level, QECDecoder::level},
    TestID -> "QEC-Corrected-16-decoder-object-keeps-its-reach"
]


(* ============================================================================
   17.  The overlap of a state with the code space does not depend on the basis the state
        is written in
   ============================================================================ *)

(* |+++> is fixed by XXX, and has weight 1/4 on the span of |000> and |111> *)
VerificationTest[
    With[{s = QuantumState[{1, 0}, QuantumBasis["X"]]},
        {QECCode[{"XXX"}]["CodespaceProbability", s], QECCode[{"ZZI", "IZZ"}]["CodespaceProbability", s]}],
    {1, 1/4},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-12 &),
    TestID -> "QEC-Corrected-17-codespace-probability-independent-of-basis"
]


(* ============================================================================
   18.  Pauli rates read from a quantum channel, with no cutoff
   ============================================================================ *)

VerificationTest[
    {Abs[qecNoise[QuantumChannel["BitFlip"[1.*^-11]]]["Probabilities"][[2]] / 10^-11 - 1] < 10^-6,
     Abs[QECLogicalErrorRate[ceRep[3], QuantumChannel["BitFlip"[1.*^-11]]] / ceTail[3, 10^-11] - 1] < 10^-5},
    {True, True},
    TestID -> "QEC-Corrected-18-tiny-channel-rates-kept"
]

(* A strong Kraus operator does not hide a weak one, however weak, and next to a certain
   flip the small probability of no error keeps its digits. *)
VerificationTest[
    {Abs[qecNoise[QuantumChannel[#[1.*^-30]]]["Probabilities"] / 10^-30][[If[# === "BitFlip", 2, 4]]] & /@ {"BitFlip", "PhaseFlip"},
     Abs[QECLogicalErrorRate[ceRep[3], QuantumChannel["BitFlip"[1.*^-30]]] / (3 10^-60)],
     First[qecNoise[QuantumChannel["BitFlip"[1. - 2.^-53]]]["Probabilities"]] / 2^-53},
    {{1, 1}, 1, 1},
    SameTest -> (Max[Abs[Flatten[#1] - Flatten[#2]]] < 10^-6 &),
    TestID -> "QEC-Corrected-18-weak-Kraus-operator-kept"
]

VerificationTest[
    FailureQ[qecNoise[QuantumChannel["AmplitudeDamping"[#]]]] & /@ {1.*^-17, 1.*^-28},
    {True, True},
    {QECCode::notpauli, QECCode::notpauli},
    TestID -> "QEC-Corrected-18-damping-below-rounding-is-still-not-Pauli-noise"
]

(* a unitary mixture of the same Kraus operators is the same channel *)
VerificationTest[
    With[{q = 0.1, u = {{0.6, 0.8 I}, {0.8 I, 0.6}}, ks = {IdentityMatrix[2], PauliMatrix[1]}},
        qecNoise[QuantumChannel[u . ({Sqrt[1 - q], Sqrt[q]} ks)]]["Probabilities"]],
    {0.9, 0.1, 0, 0},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-12 &),
    TestID -> "QEC-Corrected-18-mixed-Kraus-operators-of-a-Pauli-channel"
]

(* The same weak phase flip written with other Kraus operators: any unitary mixture of them
   is the same channel. *)
VerificationTest[
    With[{z = 1.*^-30, u = {{0.6, 0.8 I}, {0.8 I, 0.6}}},
        qecNoise[QuantumChannel[u . ({Sqrt[1 - z], Sqrt[z]} {IdentityMatrix[2], PauliMatrix[#]})]]["Probabilities"][[1 + #]] / z & /@ {1, 2, 3}],
    {1, 1, 1},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-6 &),
    TestID -> "QEC-Corrected-18-weak-error-in-mixed-Kraus-operators-kept"
]

(* Channels with one entry or more known to n digits only, beside exact ones or ones known to
   forty.  Two are the same phase flip in two forms; the next has its probability of a phase
   flip fixed by the exact entries.  The others are not Pauli channels: a coherent rotation in
   two forms, a map that does not preserve the identity, and one that takes |0><0| to a state
   with a coherence. *)
ceMixedDigits[n_] := With[{u = {{1, 1}, {1, -1}}/Sqrt[2], one = IdentityMatrix[2], s = PauliMatrix[3], t = 1/1000, a = 2001/Sqrt[8000002], b = 1/8, r = 1/10000},
    {flip = {Sqrt[1 - 6 10^-5] one, Sqrt[5 10^-5] s}, turn = {7/10 one, 1/10 s}, c = N[1999/Sqrt[8000002], n], w = N[r, n], v = N[b, n]},
    <|
        "Pauli" -> {
            Append[N[flip, n], N[Sqrt[10^-5] s, 40]],
            Append[N[u . flip, n], N[Sqrt[10^-5] s, 40]],
            {{{a, 0}, {0, c}}, {{-c, 0}, {0, -a}}}},
        "NotPauli" -> {
            Prepend[N[turn, n], N[Sqrt[1/2 - t^2] one + I t s, 40]],
            Prepend[N[u . turn, n], N[Sqrt[1/2 - t^2] one + I t s, 40]],
            {Sqrt[1 - 2/100 - r^2] one, {{1/10, 0}, {0, w}}, {{0, 1/10}, {w, 0}}, {{0, 0}, {0, 1/10}}, {{0, 0}, {1/10, 0}}},
            {DiagonalMatrix[Sqrt[{1 - 4 b^2, 1 - 2 b^2}]], {{b, v}, {r, 0}}, {{b, -b}, {0, 0}}, {{0, 0}, {Sqrt[2 b^2 - r^2], 0}}}}
    |>
];

VerificationTest[
    qecNoise[QuantumChannel[#]]["Probabilities"][[4]] & /@ ceMixedDigits[#]["Pauli"] & /@ {15, 30, MachinePrecision},
    ConstantArray[{6 10^-5, 6 10^-5, 1/4000001}, 3],
    SameTest -> (Max[Abs[#1 - #2]] < 10^-13 &),
    TestID -> "QEC-Corrected-18-phase-flip-kept-beside-more-precise-operators"
]

VerificationTest[
    ceTag[qecNoise[QuantumChannel[#]]] & /@ ceMixedDigits[#]["NotPauli"] & /@ {15, 30, MachinePrecision},
    ConstantArray["notpauli", {3, 4}],
    {QECCode::notpauli, QECCode::notpauli, QECCode::notpauli, General::stop},
    TestID -> "QEC-Corrected-18-not-Pauli-seen-beside-more-precise-operators"
]

(* At a few digits the entries do not say which channel it is, and it is refused. *)
VerificationTest[
    ceTag[qecNoise[QuantumChannel[#]]] & /@ Join[Catenate[Values[ceMixedDigits[3]]], {N[{Sqrt[9/10] IdentityMatrix[2], Sqrt[1/10] PauliMatrix[1]}, 4]}],
    ConstantArray["digits", 8],
    {QECCode::digits, QECCode::digits, QECCode::digits, General::stop},
    TestID -> "QEC-Corrected-18-operators-known-to-few-digits-refused"
]

(* A symbolic rate beside them does not lift the limit. *)
VerificationTest[
    With[{a = 2001/Sqrt[8000002], c = 1999/Sqrt[8000002]},
        ceTag[qecNoise[QuantumChannel[{Sqrt[3/4 - y] IdentityMatrix[2], Sqrt[y] PauliMatrix[1], DiagonalMatrix[{a, #}]/2, -DiagonalMatrix[{#, a}]/2}]]] &[N[c, 3]]],
    "digits",
    {QECCode::digits},
    TestID -> "QEC-Corrected-18-few-digits-beside-a-symbolic-rate-refused"
]

(* Decimal coefficients in symbolic rates. *)
VerificationTest[
    qecNoise[QuantumChannel[#]]["Probabilities"] /. {q -> 1/10, r -> 1/20} & /@ {
        {Sqrt[1 - 0.5 q] IdentityMatrix[2], Sqrt[0.5 q] PauliMatrix[3]},
        {Sqrt[1 - 0.3 q - r] IdentityMatrix[2], Sqrt[0.3 q] PauliMatrix[3], Sqrt[r] PauliMatrix[1]},
        {Sqrt[0.9 - q] IdentityMatrix[2], Sqrt[q] PauliMatrix[3], Sqrt[0.1] PauliMatrix[1]}},
    {{0.95, 0, 0, 0.05}, {0.92, 0.05, 0, 0.03}, {0.8, 0.1, 0, 0.1}},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-14 &),
    TestID -> "QEC-Corrected-18-decimal-coefficients-in-symbolic-rates-accepted"
]

(* The probabilities of named channels are what they were called with, whatever expression the
   rate is; Sqrt[-q] is the operator I Sqrt[q], whose phase has no effect. *)
VerificationTest[
    Simplify[Join[
        qecNoise[QuantumChannel["BitFlip"[#]]]["Probabilities"] - {1 - #, #, 0, 0} & /@ {q, q + r, (q + r)/2, q (1 - r) + r (1 - q), q[1] + q[2], q^2, 0.3 q + r},
        qecNoise[QuantumChannel["PhaseFlip"[#]]]["Probabilities"] - {1 - #, 0, 0, #} & /@ {q + r, 1 - q},
        {qecNoise[QuantumChannel["BitPhaseFlip"[q + r]]]["Probabilities"] - {1 - q - r, 0, q + r, 0},
         qecNoise[QuantumChannel[{Sqrt[1 - q] IdentityMatrix[2], Sqrt[-q] PauliMatrix[3]}]]["Probabilities"] - {1 - q, 0, 0, q}}
    ]] // Chop,
    ConstantArray[0, {11, 4}],
    TestID -> "QEC-Corrected-18-symbolic-rates-of-named-channels"
]

VerificationTest[
    qecNoise[QuantumChannel["Depolarizing"[#]]]["Probabilities"] - qecNoise[QuantumChannel["Depolarizing"[t]]]["Probabilities"] /. t -> # & /@ {0.3 q, 0.9 q, 0.3 q + r} // Simplify // Chop,
    ConstantArray[0, {3, 4}],
    TestID -> "QEC-Corrected-18-decimal-coefficient-in-a-depolarizing-rate"
]

VerificationTest[
    ceTag[qecNoise[QuantumChannel[#]]] & /@ {{Sqrt[1 - q] IdentityMatrix[2] + Sqrt[-q] PauliMatrix[3]}, "AmplitudeDamping"[q]},
    {"notpauli", "notpauli"},
    {QECCode::notpauli, QECCode::notpauli},
    TestID -> "QEC-Corrected-18-symbolic-coherent-rotation-refused"
]

(* A small coefficient is not a small probability: this rate is one at q = 1. *)
VerificationTest[
    With[{rate = Exp[-60. (1 - q)]},
        {qecNoise[QuantumChannel["BitFlip"[rate]]]["Probabilities"][[2]] /. q -> 19/20,
         QECLogicalErrorRate[ceRep[3], QuantumChannel["BitFlip"[rate]]] /. q -> 19/20,
         ceTag[qecNoise[QuantumChannel["AmplitudeDamping"[rate]]]]}],
    {Exp[-3], 3 Exp[-6] - 2 Exp[-9], "notpauli"},
    {QECCode::notpauli},
    SameTest -> (Max[Abs[N[Most[#1] - Most[#2]]]] < 10^-12 && Last[#1] === Last[#2] &),
    TestID -> "QEC-Corrected-18-small-coefficient-of-a-large-rate-kept"
]

(* Phase damping by l is a phase flip with probability (1 - Sqrt[1 - l])/2. *)
VerificationTest[
    qecNoise[QuantumChannel["PhaseDamping"[0.3 q]]]["Probabilities"][[4]] /. q -> 0.7,
    (1 - Sqrt[1 - 0.21])/2,
    SameTest -> (Abs[#1 - #2] < 10^-14 &),
    TestID -> "QEC-Corrected-18-phase-damping-with-a-decimal-coefficient"
]

(* Rates with a time or a frequency in them: putting the numbers in after the channel is read
   gives what putting them in before does, at every time, for all five Pauli channels. *)
VerificationTest[
    Max @ Table[
        With[{m = qecNoise[QuantumChannel[name[First[rate]]]]["Probabilities"]},
            Max[Abs[(m /. t -> #) - qecNoise[QuantumChannel[name[First[rate] /. t -> #]]]["Probabilities"]]] & /@ (Last[rate] {0.013, 0.3, 0.7, 1.})],
        {name, {"BitFlip", "PhaseFlip", "BitPhaseFlip", "Depolarizing", "PhaseDamping"}},
        {rate, {
            {0.1 (1 - Exp[-t/0.001]) (1 - Exp[-t/0.0005]), 0.3},
            {0.1 Exp[-t/(10.*^-9)], 5.*^-8},
            {0.5 (1 - Cos[2 Pi (10^6/3) t]), 1},
            {0.5 (1 - Exp[-t/(50.*^-6)]), 10.^-4},
            {0.3 Sin[2 Pi 5.*^6 t]^2, 10.^-6}}}] < 10^-12,
    True,
    TestID -> "QEC-Corrected-18-rates-in-time-read-at-every-scale"
]

VerificationTest[
    QECLogicalErrorRate[ceRep[3], QuantumChannel["BitFlip"[0.1 Exp[-t/(10.*^-9)]]]] /. t -> 10.^-8,
    3 (0.1/E)^2 - 2 (0.1/E)^3,
    SameTest -> (Abs[#1 - #2] < 10^-14 &),
    TestID -> "QEC-Corrected-18-decay-in-nanoseconds-reaches-the-logical-rate"
]

(* Noise that is not Pauli stays refused when it lasts only nanoseconds. *)
VerificationTest[
    ceTag[qecNoise[QuantumChannel[#]]] & /@ {
        "AmplitudeDamping"[0.1 Exp[-t/(10.*^-9)]],
        {MatrixExp[I a PauliMatrix[3]] /. a -> 0.1 Exp[-t/(10.*^-9)]}},
    {"notpauli", "notpauli"},
    {QECCode::notpauli, QECCode::notpauli},
    TestID -> "QEC-Corrected-18-brief-damping-and-rotation-refused"
]

(* The squared modulus of Sqrt[x] is the modulus of x, whether x is positive or negative; a sign
   that changes along the range changes only the phase of the operator. *)
VerificationTest[
    {qecNoise[QuantumChannel[{Sqrt[0.8 - Abs[q - 0.5]] IdentityMatrix[2], Sqrt[0.2] PauliMatrix[1], Sqrt[q - 0.5] PauliMatrix[1]}]]["Probabilities"][[2]] /. {{q -> 0.4}, {q -> 0.9}},
     qecNoise[QuantumChannel[{Sqrt[1 - 0.3 q] IdentityMatrix[2], Sqrt[0.3 q] Exp[I t/2] PauliMatrix[1]}]]["Probabilities"][[2]] /. {{q -> 0.4, t -> 0.3}, {q -> 0.9, t -> 0.8}},
     qecNoise[QuantumChannel[{Sqrt[1 - 0.3 q] IdentityMatrix[2], Sqrt[-0.3 q] PauliMatrix[1]}]]["Probabilities"][[2]] /. {{q -> 0.4}, {q -> 0.9}}},
    {{0.3, 0.6}, {0.12, 0.27}, {0.12, 0.27}},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-14 &),
    TestID -> "QEC-Corrected-18-phase-of-a-Kraus-operator-has-no-effect"
]

(* A phase written with the square root of a negative quantity, and a rate that changes sign
   only during a pulse of a few nanoseconds: no value of the symbols has to be guessed. *)
VerificationTest[
    {qecNoise[QuantumChannel[{Sqrt[1 - q] IdentityMatrix[2], Sqrt[q] Exp[0.5 t Sqrt[-w^2]] PauliMatrix[1]}]]["Probabilities"][[2]] /. {q -> 0.4, t -> 0.3, w -> 0.5},
     With[{x = 0.1 - 0.2 Exp[-((t - 100 10^-9)/(5 10^-9))^2]},
        qecNoise[QuantumChannel[{Sqrt[0.8 - Abs[x]] IdentityMatrix[2], Sqrt[0.2] PauliMatrix[1], Sqrt[x] PauliMatrix[1]}]]["Probabilities"][[2]] /. {{t -> 100 10^-9}, {t -> 120 10^-9}}]},
    {0.4, {0.3, 0.3 - 0.2 Exp[-16]}},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-14 &),
    TestID -> "QEC-Corrected-18-hidden-phase-and-short-pulse"
]

(* Rates of many kinds come back as they were written, with no Abs and no complex number in
   them, and without a message. *)
VerificationTest[
    With[{rates = {0.2 Exp[-1/(0.03 t)], 0.1 t Log[1 + 0.5 t], 0.2/(1 + t/(3.*^-6)), 0.1 t^1.5, 0.3 Exp[-(t/0.2)^2],
            0.5 (1 - 0.99^n), 0.3 Sin[2. t]^4, 0.1 q/(q + 0.2 r + 0.1), 0.2 (1 - Sqrt[q])^2, 0.5 Subscript[p, 1], 0.4 q - 0.4 q r,
            0.2 (1 - Exp[-t/r]) 1., 0.1 Erfc[2. t], 0.1 Cosh[1. q]/2, 0.5 p[2], 0.1 BesselJ[0, 2. t]^2, 0.2 ArcTan[2. q]},
            values = {t -> 0.37, n -> 0.6, q -> 0.42, r -> 0.71, Subscript[p, 1] -> 0.23, p[2] -> 0.31}},
        With[{read = qecNoise[QuantumChannel["BitFlip"[#]]]["Probabilities"][[2]] & /@ rates},
            {FreeQ[read, Abs | _Complex], Max[Abs[(read - rates) /. values]] < 10^-15}]],
    {True, True},
    TestID -> "QEC-Corrected-18-rates-of-many-kinds-as-written"
]

(* One bit flip shared between two operators by an angle: the angle has no effect, and the
   thresholds do not see it. *)
VerificationTest[
    With[{m = qecNoise[QuantumChannel[{Sqrt[1 - q] IdentityMatrix[2], Sqrt[q] Cos[0.5 t] PauliMatrix[1], Sqrt[q] Sin[0.5 t] PauliMatrix[1]}]],
          w = qecNoise[QuantumChannel[{Sqrt[1 - 0.3 q] IdentityMatrix[2], Sqrt[0.3 q] Cos[2. t] PauliMatrix[3], Sqrt[0.3 q] Sin[2. t] PauliMatrix[3]}]]},
        {m["Probabilities"], ceRep[3]["Pseudothreshold", m], qecNoise[m /. {q -> 1, t -> 0.1}]["Probabilities"],
         FreeQ[w["Probabilities"], t], Abs[(w["Probabilities"][[4]] /. q -> 0.5) - 0.15] < 10^-15}],
    {{1 - q, q, 0, 0}, 1/2, {0, 1, 0, 0}, True, True},
    TestID -> "QEC-Corrected-18-angle-without-effect-drops-out"
]

(* A share that is a decimal and its complement: 0.5 and what Sqrt[0.5] squares back to. *)
VerificationTest[
    With[{m = qecNoise[QuantumChannel[{Sqrt[1 - q] IdentityMatrix[2], Sqrt[q (1 - # t)] PauliMatrix[1], Sqrt[# q t] PauliMatrix[1]}]]},
        {FreeQ[m["Probabilities"], t], Abs[(m["Probabilities"][[2]] /. q -> 0.4) - 0.4] < 10^-15, Abs[ceRep[3]["Pseudothreshold", m] - 1/2] < 10^-12}] & /@ {0.5, 0.3, 0.7},
    ConstantArray[True, {3, 3}],
    TestID -> "QEC-Corrected-18-decimal-share-drops-out"
]

(* Dropping a share leaves the frequency of the rate alone, far out in time too. *)
VerificationTest[
    With[{p = Sin[2 Pi 5.*^6 t]^2},
        {m = qecNoise[QuantumChannel[{Sqrt[1 - p] IdentityMatrix[2], Sqrt[p (1 - 0.5 q)] PauliMatrix[1], Sqrt[0.5 p q] PauliMatrix[1]}]]["Probabilities"]},
        {FreeQ[m, q], Abs[(m[[2]] - p) /. t -> 100.025*^-6] < 10^-15}],
    {True, True},
    TestID -> "QEC-Corrected-18-dropping-a-symbol-keeps-the-frequency"
]

(* A resonance a few nanoseconds wide, shared between two operators: the share drops out and
   the probability keeps its digits on the slope of the line. *)
VerificationTest[
    With[{n = 1 + (10^8 (t - 0.5))^2},
        {m = qecNoise[QuantumChannel[{10^8 (t - 0.5)/Sqrt[n] IdentityMatrix[2], Sqrt[1 - 0.5 q]/Sqrt[n] PauliMatrix[1], Sqrt[0.5 q]/Sqrt[n] PauliMatrix[1]}]]["Probabilities"]},
        {FreeQ[m, q], Max[Abs[(m[[2]] - 1/n) /. {{t -> 0.500000010}, {t -> 0.500000005}, {t -> 0.3}}]] < 10^-15}],
    {True, True},
    TestID -> "QEC-Corrected-18-narrow-resonance-keeps-its-digits"
]

(* Small constants, and constants next to one, inside a rate are left alone when a share drops
   out of it. *)
VerificationTest[
    MapThread[
        Function[{p, t0}, With[{m = qecNoise[QuantumChannel[{Sqrt[1 - p] IdentityMatrix[2], Sqrt[p] Sqrt[1 - q] PauliMatrix[1], Sqrt[p] Sqrt[q] PauliMatrix[1]}]]["Probabilities"]},
            FreeQ[m, q] && Abs[(m[[2]] - p) /. t -> t0] < 10^-15]],
        {{t^2/(t^2 + 1.*^-16), Sin[10^8 (t - 0.9999999999999998)]^2, 0.9999999999999998 t, 1.*^-16 t}, {1.*^-8, 0.99999999, 0.3, 0.3}}],
    {True, True, True, True},
    TestID -> "QEC-Corrected-18-constants-of-a-rate-left-alone"
]

(* A symbol whose effect is only near one end of its range has an effect. *)
VerificationTest[
    With[{p = (1 - t)/(1 - 0.99999999999999 t)},
        {m = qecNoise[QuantumChannel["BitFlip"[p]]]},
        {Max[Abs[(m["Probabilities"][[2]] - p) /. {{t -> 0.999999}, {t -> 0.999999999999}, {t -> 0.3}}]] < 10^-15,
         QECLogicalErrorRate[ceRep[3], m /. t -> 1]}],
    {True, 0},
    SameTest -> (First[#1] === First[#2] && Last[#1] == Last[#2] &),
    TestID -> "QEC-Corrected-18-effect-at-the-end-of-a-range-kept"
]

(* A dip a few nanoseconds wide is an effect, however large the numbers that describe it. *)
VerificationTest[
    With[{d = (2^26 (t - 0.5))^2},
        {m = qecNoise[QuantumChannel["BitFlip"[d/(1 + d)]]]["Probabilities"][[2]]},
        Max[Abs[(m - d/(1 + d)) /. {{t -> 0.25}, {t -> 0.5}, {t -> 0.5 + 2.^-26}}]] < 10^-15],
    True,
    TestID -> "QEC-Corrected-18-narrow-dip-kept"
]

(* A second symbol matters where the first is large, although near t = 0 it is dwarfed by the
   rise of the rate. *)
VerificationTest[
    With[{p = t^3/(2 (t^3 + 10^-18)) + q t^3/4},
        {m = qecNoise[QuantumChannel[{Sqrt[1 - p] N[IdentityMatrix[2]], Sqrt[p] PauliMatrix[1]}]]["Probabilities"][[2]]},
        Max[Abs[(m - p) /. {{t -> 0.5, q -> 0.5}, {t -> 0.8, q -> 0.8}, {t -> 1., q -> 1.}, {t -> 1.*^-6, q -> 0.3}}]] < 10^-15],
    True,
    TestID -> "QEC-Corrected-18-second-symbol-kept-behind-a-steep-rise"
]

(* The occupation of a level: the energies may be shifted together, which makes every
   exponential small and changes no probability. *)
VerificationTest[
    Function[shift, With[{p = 0.1 + 0.5 q Exp[-shift - t]/(Exp[-shift] + Exp[-shift - t])},
        {m = qecNoise[QuantumChannel["BitFlip"[p]]]["Probabilities"][[2]]},
        Max[Abs[(m /. #) - (0.1 + 0.5 q/(1 + Exp[t]) /. #)] & /@ {{t -> 0., q -> 1.}, {t -> 0.5, q -> 0.5}, {t -> 1., q -> 1.}}] < 10^-14]] /@ {0, 1, 115, 116, 120, 300, 600},
    ConstantArray[True, 7],
    TestID -> "QEC-Corrected-18-energies-shifted-together"
]

(* The size of a population difference that changes sign: the sign counts however small the
   two populations are, since they are divided by their sum. *)
VerificationTest[
    Function[a, With[{x = Exp[-(a + 10) t] - Exp[-a], d = Exp[-(a + 10) t] + Exp[-a]},
        {m = qecNoise[QuantumChannel[{Sqrt[0.75 - 0.1 Abs[x]/d] IdentityMatrix[2], Sqrt[0.25] PauliMatrix[1], Sqrt[0.1] Sqrt[x]/Sqrt[d] PauliMatrix[1]}]]["Probabilities"][[2]]},
        Max[Abs[(m /. t -> #) - (0.25 + 0.1 Abs[Tanh[(a - (a + 10) #)/2]])] & /@ {0.5, 0.9, 0.96, 0.98, 1.}] < 10^-13]] /@ {20, 190, 230, 400, 600},
    ConstantArray[True, 5],
    TestID -> "QEC-Corrected-18-sign-of-a-small-difference"
]

(* The response of a sharp resonance has size one here and only turns the phase, so the rate
   beside it keeps all its digits next to the resonance. *)
VerificationTest[
    Function[{w, p}, With[{d = w (t - 1/2)},
        {m = qecNoise[QuantumChannel[{Sqrt[1 - p] IdentityMatrix[2], Sqrt[p] Sqrt[1 + d^2]/(1 + I d) PauliMatrix[1]}]]["Probabilities"][[2]]},
        Max[Abs[(m /. t -> #) - (p /. t -> #)] & /@ {0.3, 0.499999995, 0.5, 0.500000005, 0.50000001, 1.}] < 10^-15]] @@@ {{10^8, 0.2 + 0.1 t}, {1.*^8, 0.2 + 0.1 t}, {10^12, 0.2 + 0.1 t}, {10^8, 1 - 0.1 Abs[t - 1/2]}, {10^12, 1 - 0.1 Abs[t - 1/2]}},
    {True, True, True, True, True},
    TestID -> "QEC-Corrected-18-phase-of-a-sharp-resonance"
]

(* Two paths that interfere, one with the phase of a sharp resonance under a square root, a
   cube root or a logarithm. *)
VerificationTest[
    Function[{w, phase, angle}, With[{d = w (t - 1/2)}, {u = phase[d]},
        {m = qecNoise[QuantumChannel[{0.5 (1 + u) IdentityMatrix[2], 0.5 (1 - u) PauliMatrix[1]}]]["Probabilities"][[2]]},
        Max[Abs[(m /. t -> #) - Sin[angle[d /. t -> #]/2]^2] & /@ {0.3, 0.499999995, 0.5, 0.50000001, 0.500000000001, 1.}] < 10^-15]] @@@ {
            {10^12, Sqrt[(1 + I #)/Sqrt[1 + #^2]] &, ArcTan[#]/2 &},
            {10^8, Sqrt[(1 + I #)/Sqrt[1 + #^2]] &, ArcTan[#]/2 &},
            {1.*^10, ((1 + I #)/Sqrt[1 + #^2])^(1/3) &, ArcTan[#]/3 &},
            {10^9, Exp[Log[(1 + I #)/Sqrt[1 + #^2]]/4] &, ArcTan[#]/4 &}},
    {True, True, True, True},
    TestID -> "QEC-Corrected-18-interference-near-a-resonance"
]

(* Two decaying amplitudes that interfere: both become very small, their ratio does not. *)
VerificationTest[
    With[{a = Exp[-200 t], b = Exp[-201 t]}, {u = (a + I b)/(a - I b)},
        {m = qecNoise[QuantumChannel[{0.5 (1 + u) IdentityMatrix[2], 0.5 (1 - u) PauliMatrix[1]}]]["Probabilities"][[2]],
         n = qecNoise[QuantumChannel[{Sqrt[0.7] IdentityMatrix[2], Sqrt[0.3] a/(a - I b) PauliMatrix[1], Sqrt[0.3] b/(a - I b) PauliMatrix[3]}]]["Probabilities"][[4]]},
        Max[Abs[{m - 1/(1 + Exp[2 t]), n - 0.3/(1 + Exp[2 t])} /. t -> #]] < 10^-14 & /@ {0., 0.5, 0.93, 0.94, 1.}],
    {True, True, True, True, True},
    TestID -> "QEC-Corrected-18-ratio-of-small-amplitudes"
]

(* The same with the phase squared or to the fourth power, for amplitudes of several sizes, one
   of them the constant that the other comes down to: a fall common to both has no effect, the
   ratio has.  The times are exact numbers, because Wolfram Language 14.3 cannot add a decimal
   number to E^1196. *)
VerificationTest[
    Function[{a, b, k}, With[{u = ((a + I b)/(a - I b))^k},
        {m = qecNoise[QuantumChannel[{0.5 (1 + u) IdentityMatrix[2], 0.5 (1 - u) PauliMatrix[1]}]]["Probabilities"][[2]]},
        Max[Function[v, Abs[(m /. v) - Sin[k ArcTan[N[SetPrecision[b/a, 60] /. SetPrecision[v, 60]]]]^2]] /@ {{t -> 4/5, q -> 37/100}, {t -> 9/10, q -> 1}, {t -> 99/100, q -> 1/2}, {t -> 1, q -> 4/5}}] < 10^-12]] @@@ {
            {Exp[-20 t], Exp[-20], 4}, {Exp[-598 t], Exp[-598], 1}, {q 10^-45, 7.76*^-46, 2}, {q Exp[-71], 9.44*^-32, 2}, {Exp[-216. - 0.5 t] q, 0.76 Exp[-216. - 0.5 t], 2}},
    {True, True, True, True, True},
    TestID -> "QEC-Corrected-18-ratio-kept-common-fall-dropped"
]

(* X with a/(a - I b) and Z with b/(a - I b), for amplitudes whose squares are below every
   machine number: only the ratio counts, a^2/(a^2 + b^2). *)
VerificationTest[
    Function[{a, b}, With[{m = qecNoise[QuantumChannel[{Sqrt[0.7] IdentityMatrix[2], Sqrt[0.3] a/(a - I b) PauliMatrix[1], Sqrt[0.3] b/(a - I b) PauliMatrix[3]}]]["Probabilities"][[2]]},
        Max[Function[v, Abs[(m /. v) - N[3/10 a^2/(a^2 + b^2) /. v, 20]]] /@ {{t -> 1/2, q -> 1/3}, {t -> 7/8, q -> 3/4}}] < 10^-12]] @@@ {
            {10^-200 q, 10^-200 t}, {Exp[-450 t], Exp[-450]}, {Exp[-450 - t/2] t, Exp[-450 - t/2] (1 - t)}, {q Exp[-200], Exp[-200] (1 - q)}, {Exp[-20 t], Exp[-20]}},
    {True, True, True, True, True},
    TestID -> "QEC-Corrected-18-ratio-of-amplitudes-without-machine-squares"
]

(* Two decays divided by the root of the sum of their squares, in X and Z: the probabilities are
   those of the ratio, and the model with numbers is a model. *)
VerificationTest[
    With[{a = Exp[-400 t], b = Exp[-401 t]}, {d = Sqrt[a^2 + b^2]},
        {m = qecNoise[QuantumChannel[{Sqrt[3]/2 IdentityMatrix[2], 0.5 a/d PauliMatrix[1], 0.5 b/d PauliMatrix[3]}]]},
        Function[v, With[{n = qecNoise[m /. t -> v]}, {AssociationQ[n],
            Max[Abs[n["Probabilities"] - {3/4, 1/(4 (1 + Exp[-2 v])), 0, 1/(4 (1 + Exp[2 v]))}]] < 10^-14}]] /@ {0.8984, 0.89858, N[1, 50]}],
    {{True, True}, {True, True}, {True, True}},
    TestID -> "QEC-Corrected-18-two-decays-normalized"
]

(* The same with a common fall that takes the squares out of the range of machine numbers, and
   with two falls of very different speed. *)
VerificationTest[
    Function[{a, b, p, truth, values}, With[{d = Sqrt[a^2 + b^2], o = IdentityMatrix[2], x = PauliMatrix[1], z = PauliMatrix[3]},
        {ks = {Sqrt[1 - p] o, Sqrt[p] a/d x, Sqrt[p] b/d z}},
        {m = qecNoise[QuantumChannel[ks]]},
        Function[v, With[{after = qecNoise[m /. t -> v], before = qecNoise[QuantumChannel[ks /. t -> v]]},
            AssociationQ[after] && AssociationQ[before] &&
                Max[Abs[after["Probabilities"] - {1 - p, truth[v], 0, p - truth[v]}]] < 10^-13 &&
                Max[Abs[before["Probabilities"] - {1 - p, truth[v], 0, p - truth[v]}]] < 10^-13]] /@ values]] @@@ {
            {t Exp[-400 t], (1 - t) Exp[-400 t], 0.36, 0.36 #^2/(#^2 + (1 - #)^2) &, {90149/100000, 9/10, 1}},
            {Exp[-400 t], Exp[-750 t], 0.25, 0.25/(1 + Exp[-700 #]) &, {N[47/50, 50], 0.3, 0}}},
    {{True, True, True}, {True, True, True}},
    TestID -> "QEC-Corrected-18-normalized-decays-with-a-common-fall"
]

(* A fraction in one of the amplitudes, and decays far faster than the range of machine numbers. *)
VerificationTest[
    With[{two = Function[{a, b}, {0.8 IdentityMatrix[2], 0.6 a / Sqrt[a^2 + b^2] PauliMatrix[1], 0.6 b / Sqrt[a^2 + b^2] PauliMatrix[3]}]},
        Function[{a, b, want, times}, With[{m = qecNoise[QuantumChannel[two[a, b]]]},
            Max[Abs[#["Probabilities"] - N[{16/25, 9/25 want, 0, 9/25 (1 - want)} /. t -> SetPrecision[t /. #2, 40]]]] < 10^-13 & @@@
                Table[{m /. t -> v, t -> v}, {v, times}]]] @@@ {
            {t Exp[-400 t], (1 - t) Exp[-400 t]/(1 + t), t^2 (1 + t)^2/(t^2 (1 + t)^2 + (1 - t)^2), {2253/2500, 9/10, 1}},
            {t Exp[-10^6 t], (1 - t) Exp[-10^6 t], t^2/(t^2 + (1 - t)^2), {1/2500, 1/2, 1}},
            {Exp[-10^12 t], Exp[-(10^12 + 1) t], 1/(1 + Exp[-2 t]), {10^-12, 3/4, 1}},
            {2 Exp[-400 t] + 3 Exp[-401 t], Exp[-400 t], (2 + 3 Exp[-t])^2/(1 + (2 + 3 Exp[-t])^2), {1/400, 9/10, 1}},
            {Exp[-10^12 t] + Exp[-(10^12 + 1) t], Exp[-10^12 t], (1 + Exp[-t])^2/(1 + (1 + Exp[-t])^2), {10^-12, 3/4, 1}},
            {(1 - t) Exp[-400 t]/(1 + t)^2, (1 - t) Exp[-400 t]/(1 + t)^2, 1/2, {9/10, 24/25, 1/2}},
            {Exp[700 t]/(2 - t), Exp[700 t] (1 - Exp[-t]), 1/(1 + (2 - t)^2 (1 - Exp[-t])^2), {1/2, 9/10, 1}},
            {t Exp[-10^17 t], Exp[-10^17 t]/(1 + t), t^2 (1 + t)^2/(1 + t^2 (1 + t)^2), {10^-17, 3/4, 1}}}],
    ConstantArray[True, {8, 3}],
    TestID -> "QEC-Corrected-18-fractions-and-very-fast-common-decays"
]

(* The same as a bit-flip rate: a sum of two decays, squared, beside a third. *)
VerificationTest[
    With[{m = qecNoise[QuantumChannel["BitFlip"[0.36 (2 Exp[-400 t] + 3 Exp[-401 t])^2 / ((2 Exp[-400 t] + 3 Exp[-401 t])^2 + Exp[-800 t])]]]},
        Max[Abs[qecNoise[m /. t -> #]["Probabilities"][[2]] - N[9/25 (2 + 3 Exp[-#])^2/(1 + (2 + 3 Exp[-#])^2)]] & /@ {1/400, 1/2, 9/10, 1}] < 10^-13],
    True,
    TestID -> "QEC-Corrected-18-sum-of-decays-squared"
]

(* Two small populations whose difference changes sign, in the operator for no error as |x|/d. *)
VerificationTest[
    With[{x = Exp[-597 t] - Exp[-242 - 485 t], d = Exp[-597 t] + Exp[-242 - 485 t]},
        With[{m = qecNoise[QuantumChannel[{Sqrt[0.75 - 0.1 Abs[x]/d] IdentityMatrix[2], Sqrt[0.25] PauliMatrix[1], Sqrt[0.1] Sqrt[x]/Sqrt[d] PauliMatrix[1]}]]},
            Function[at, With[{r = 0.25 + 0.1 Abs[Tanh[121 - 56 at]]}, Max[Abs[qecNoise[m /. t -> at]["Probabilities"] - {1 - r, r, 0, 0}]] < 10^-13]] /@ {0.5, 0.99999999, 1.}]],
    {True, True, True},
    TestID -> "QEC-Corrected-18-size-of-a-difference-of-fast-decays"
]

(* The quadrature of an underdamped oscillator: the root in its exponent is imaginary, so it is a
   phase and not a decay. *)
VerificationTest[
    With[{z = Exp[(-200 + Sqrt[200^2 - (300 + 200 q)^2]) t]},
        Function[{part, true}, With[{m = qecNoise[QuantumChannel["BitFlip"[0.36 part[z]^2/(Exp[-200 t] + Exp[-250 t])^2]]]},
            Function[{t0, q0}, Abs[qecNoise[m /. {q -> q0, t -> t0}]["Probabilities"][[2]] - N[0.36 true[t0 Sqrt[(300 + 200 q0)^2 - 200^2]]^2/(1 + Exp[-50 t0])^2]] < 10^-12] @@@ {{1/200, 1/2}, {1/50, 1/5}, {1/2, 1}}]] @@@ {{Im, Sin}, {Re, Cos}}],
    {{True, True, True}, {True, True, True}},
    TestID -> "QEC-Corrected-18-underdamped-oscillator"
]

(* The same with the phase written out, and a decay common to all: 2 Cos[n t] Exp[-n t]. *)
VerificationTest[
    Function[n, With[{a = Exp[(-n + I n) t] + Exp[(-n - I n) t], b = Exp[-n t]},
        With[{m = qecNoise[QuantumChannel[{0.8 IdentityMatrix[2], 0.6 a/Sqrt[a^2 + b^2] PauliMatrix[1], 0.6 b/Sqrt[a^2 + b^2] PauliMatrix[3]}]]},
            Function[x, Abs[qecNoise[m /. t -> x/n]["Probabilities"][[2]] - N[0.36 4 Cos[x]^2/(1 + 4 Cos[x]^2)]] < 10^-12] /@ {1/3, 1, 5}]]] /@ {1000, 10^12},
    {{True, True, True}, {True, True, True}},
    TestID -> "QEC-Corrected-18-decay-with-a-phase"
]

(* The probability of no error, 1 - p, for a rate p that is a ratio of fast decays. *)
VerificationTest[
    With[{m = qecNoise[QuantumChannel["BitFlip"[0.36 #1^2/(#1^2 + #2^2)]]]},
        Function[at, With[{r = 0.36 #3 /. t -> at}, Max[Abs[qecNoise[m /. t -> at]["Probabilities"] - {1 - r, r, 0, 0}]] < 10^-13]] /@ {0.31, 0.8, 1.}] & @@@ {
        {5 Exp[-471 t], 0.53 Exp[-479 t], 25/(25 + 0.53^2 Exp[-16 t])},
        {Exp[-8 10^12 t], 3 Exp[-(8 10^12 + 1) t], 1/(1 + 9 Exp[-2 t])}},
    {{True, True, True}, {True, True, True}},
    TestID -> "QEC-Corrected-18-no-error-beside-fast-decays"
]

(* A fast decay beside numbers of ordinary size takes no more digits than needed. *)
VerificationTest[
    With[{a = Exp[-400 t]/(1 + t + Exp[-10^12 t])^2, b = Exp[-400 t]},
        With[{m = MemoryConstrained[TimeConstrained[qecNoise[QuantumChannel[{0.8 IdentityMatrix[2], 0.6 a/Sqrt[a^2 + b^2] PauliMatrix[1], 0.6 b/Sqrt[a^2 + b^2] PauliMatrix[3]}]], 30], 10^9]},
            Abs[qecNoise[m /. t -> #]["Probabilities"][[2]] - 0.36/(1 + (1 + #)^4)] < 10^-13 & /@ {0.4, 0.95, 1.}]],
    {True, True, True},
    {General::munfl, General::munfl, General::munfl, General::stop},
    TestID -> "QEC-Corrected-18-very-fast-decay-beside-ordinary-numbers"
]

(* A steep switch is large in the denominator only, where the rate is zero. *)
VerificationTest[
    With[{p = 1/(1 + Exp[(0.4 - t)/(1.*^-5)])},
        qecNoise[QuantumChannel[{Sqrt[1 - p] IdentityMatrix[2], Sqrt[p] Sqrt[1 - Exp[-2. q]] PauliMatrix[1], Sqrt[p] Exp[-q] PauliMatrix[1]}]]["Probabilities"][[2]] // {FreeQ[#, q], Max[Abs[(# - p) /. {{t -> 0.}, {t -> 0.39998}, {t -> 0.4}, {t -> 0.40001}, {t -> 0.402}}]] < 10^-12} &],
    {True, True},
    TestID -> "QEC-Corrected-18-steep-switch"
]

(* The phase (a + I b)/(a - I b) to the third and fourth power, interfering, for small numbers
   whose eighth powers are still decimals. *)
VerificationTest[
    Function[{a, b, k}, With[{u = ((a + I b)/(a - I b))^k},
        {m = qecNoise[QuantumChannel[{0.5 (1 + u) IdentityMatrix[2], 0.5 (1 - u) PauliMatrix[1]}]]},
        AllTrue[{{t -> 0.9, q -> 0.37}, {t -> 0.99, q -> 1.}, {t -> 1., q -> 0.01}}, Function[v, With[{n = qecNoise[m /. v]},
            AssociationQ[n] && Abs[n["Probabilities"][[2]] - Sin[k ArcTan[N[SetPrecision[b/a, 60] /. SetPrecision[v, 60]]]]^2] < 10^-12]]]]] @@@ {
            {Exp[-86 t], Exp[-86], 3}, {q Exp[-60], 2.1*^-27, 4}, {10.^31 t, 10.^31 (1 - t), 4}},
    {True, True, True},
    TestID -> "QEC-Corrected-18-higher-powers-of-small-amplitudes"
]

(* A factor that cancels, 1 - t with an exact and with a decimal one, is cancelled, so that the
   rate has its value at t = 1; the term beside it stays as it is written. *)
VerificationTest[
    With[{m = qecNoise[QuantumChannel["BitFlip"[2.5*^-8 q/(0.0001 + (t - 0.18)^2) + 0.5 (1 - t)^4/(1 - 1. t)^4]]]},
        {FreeQ[m["Probabilities"], 0.0001 + (t - 0.18)^2],
         Function[v, With[{n = qecNoise[m /. v]}, AssociationQ[n] && Abs[n["Probabilities"][[2]] - (0.5 + 2.5*^-8 q/(0.0001 + (t - 0.18)^2) /. v)] < 10^-14]] /@ {{t -> 1., q -> 0.37}, {t -> 0.18, q -> 1.}, {t -> 0.5, q -> 0.}}}],
    {False, {True, True, True}},
    TestID -> "QEC-Corrected-18-common-factor-cancelled-at-its-zero"
]

(* An exact probability stays when a decimal one beside it is rounded. *)
VerificationTest[
    First[qecNoise[qecNoise[{3/4, t, 1/4 - t, 0}] /. t -> 0.2500000000001]["Probabilities"]],
    3/4,
    TestID -> "QEC-Corrected-18-exact-rate-stays-beside-a-rounded-one"
]

(* Four rates worked out one by one add up to one with the rounding of each; nothing more than
   that is made up for. *)
VerificationTest[
    {With[{u = (Exp[-62 t] + I Exp[-62])/(Exp[-62 t] - I Exp[-62])},
        {m = qecNoise[QuantumChannel[{0.5 (1 + u^4) IdentityMatrix[2], 0.5 (1 - u^4) PauliMatrix[1]}]]},
        AllTrue[{0.4, 0.5, 0.9, 0.99999999, 1.}, AssociationQ[qecNoise[m /. t -> #]] &]],
     ceTag[qecNoise[{0.9, 0.1 + 10.^-9, 0, 0}]]},
    {True, "InvalidArguments"},
    {QECCode::rates},
    TestID -> "QEC-Corrected-18-rounding-of-the-sum"
]

(* Exp[-10^12 t] is a number with 4 10^11 zeros after the point; the bound on what it adds is
   kept to a fixed number of digits, so the model is there at once and not out of memory. *)
VerificationTest[
    MemoryConstrained[
        With[{m = qecNoise[QuantumChannel["BitFlip"[0.5 Exp[-10.^12 t] + 0.25 q (1 - t)/(1 - 0.9999999999999 t)]]]["Probabilities"][[2]]},
            {Sort[Select[{t, q}, ! FreeQ[m, #] &]], Abs[(m /. {t -> 0, q -> 0.4}) - 0.6] < 10^-14, Abs[(m /. {t -> 10.^-10, q -> 0.4}) - 0.1] < 10^-12}],
        10^9, "out of memory"],
    {{q, t}, True, True},
    TestID -> "QEC-Corrected-18-very-steep-fall-in-fixed-memory"
]

(* A mixture of X and Z without the identity, or with very little of it, is still one after
   the angle gets its value. *)
VerificationTest[
    Function[e, With[{m = qecNoise[QuantumChannel[{Sqrt[e] IdentityMatrix[2], Sqrt[1 - e] Cos[0.5 t] PauliMatrix[1], Sqrt[1 - e] Sin[0.5 t] PauliMatrix[3]}]]},
        AllTrue[Range[0, 100]/100, Function[v, With[{n = qecNoise[m /. t -> v]}, AssociationQ[n] && Abs[First[n["Probabilities"]] - e] <= 10^-15 e]]]]] /@ {0, 10^-20, 10^-6},
    {True, True, True},
    TestID -> "QEC-Corrected-18-little-or-no-identity"
]

(* Dephasing at two rates whose sum may pass one: there is no channel beyond, and the answer
   up to there is that of the operators. *)
VerificationTest[
    With[{p = qecNoise[QuantumChannel["PhaseDamping"[0.3 q + r]]]["Probabilities"]},
        {p[[2 ;; 3]] == {0, 0}, Max[Abs[(p[[4]] - (1 - Sqrt[1 - 0.3 q - r])/2) /. {{q -> 0.2, r -> 0.1}, {q -> 1, r -> 0.7}, {q -> 0.5, r -> 0.}}]] < 10^-15}],
    {True, True},
    TestID -> "QEC-Corrected-18-dephasing-at-two-rates"
]

(* Rates that reach one, with the numbers put in afterwards: the rounding of the sum does not
   make an impossible channel of it, and what is really impossible stays refused. *)
VerificationTest[
    {With[{m = qecNoise[qecNoise[QuantumChannel["BitFlip"[#[[1]]]]] /. #[[2]]]}, {AssociationQ[m], Min[m["Probabilities"]] >= 0, Abs[m["Probabilities"][[2]] - 1] < 10^-14}] & /@ {
        {q (1 - t) + 0.9999999999 q t, {t -> 1.*^-9, q -> 1.}}, {0.5 (1 - Cos[Pi t]), {t -> 1}}, {0.63 q + 0.37 q, {q -> 1}}},
     qecNoise[QuantumChannel["BitFlip"[1.*^-30 q]]]["Probabilities"][[2]] /. q -> 1,
     ceTag[qecNoise[qecNoise[QuantumChannel["BitFlip"[0.5 q]]] /. q -> 2.00000001]], ceTag[qecNoise[qecNoise["BitFlip"[p]] /. p -> 1 + 10^-20]]},
    {{{True, True, True}, {True, True, True}, {True, True, True}}, 1.*^-30, "InvalidArguments", "InvalidArguments"},
    {QECCode::rates, QECCode::rates},
    TestID -> "QEC-Corrected-18-rates-that-reach-one"
]

(* The number just below one is not one. *)
VerificationTest[
    With[{p = 0.25 ((1 - t)/(1 - 0.9999999999999999 t))^2},
        {m = qecNoise[QuantumChannel["BitFlip"[p]]]["Probabilities"][[2]]},
        {m /. t -> 1, Abs[(m - p) /. t -> 0.5] < 10^-15}],
    {0, True},
    SameTest -> (First[#1] == First[#2] && Last[#1] === Last[#2] &),
    TestID -> "QEC-Corrected-18-number-next-to-one-kept"
]

(* A drift far smaller than the rate it belongs to is an effect too. *)
VerificationTest[
    Abs[((qecNoise[QuantumChannel["BitFlip"[0.3 + # t]]]["Probabilities"][[2]] - 0.3 /. t -> 1) / #) - 1] < 10^-1 & /@ {1.*^-6, 1.*^-10, 1.*^-12, 1.*^-13},
    {True, True, True, True},
    TestID -> "QEC-Corrected-18-small-drift-kept"
]

(* Two shares over a sum that nearly vanishes at one end still add up to one. *)
VerificationTest[
    With[{z = 1 - t + # t},
        {m = qecNoise[QuantumChannel[{Sqrt[1 - q] IdentityMatrix[2], Sqrt[q (1 - t)/z] PauliMatrix[1], Sqrt[q # t/z] PauliMatrix[1]}]]},
        FreeQ[m["Probabilities"], t] && ceRep[3]["Pseudothreshold", m] == 1/2] & /@ {0.00390625, 0.0078125, 0.003, 0.3},
    {True, True, True, True},
    TestID -> "QEC-Corrected-18-shares-over-a-small-sum-drop-out"
]

(* The share drops out of a rate given to at most 12 digits. *)
VerificationTest[
    Function[a, With[{p = a q}, {m = qecNoise[QuantumChannel[{Sqrt[1 - p] IdentityMatrix[2], Sqrt[p (1 - 0.5 t)] PauliMatrix[1], Sqrt[0.5 p t] PauliMatrix[1]}]]["Probabilities"]},
        FreeQ[m, t] && Abs[(m[[2]] /. q -> 0.6) - 0.6 a] < 10^-15]] /@ {0.70710678, 0.8660254, 0.57735027, 0.123456789012},
    {True, True, True, True},
    TestID -> "QEC-Corrected-18-share-of-a-rate-with-many-digits-drops-out"
]

VerificationTest[
    Abs[ceRep[3]["Pseudothreshold", QuantumChannel[
        {Sqrt[1 - 0.70710678 q] IdentityMatrix[2], Sqrt[0.70710678 q (1 - 0.5 t)] PauliMatrix[1], Sqrt[0.5 0.70710678 q t] PauliMatrix[1]}]] -
        ceRep[3]["Pseudothreshold", QuantumChannel["BitFlip"[0.70710678 q]]]] < 10^-12,
    True,
    TestID -> "QEC-Corrected-18-share-does-not-reach-the-pseudothreshold"
]

(* A decimal share of a very small rate drops out as that of a large one does. *)
VerificationTest[
    With[{m = qecNoise[QuantumChannel[{Sqrt[1 - # t] IdentityMatrix[2], Sqrt[# t] Sqrt[1 - 0.3 q] PauliMatrix[1], Sqrt[# t] Sqrt[0.3 q] PauliMatrix[1]}]]["Probabilities"]},
        FreeQ[m, q] && Abs[(m[[2]] /. t -> 0.3)/(0.3 #) - 1] < 10^-14] & /@ {0.7, 1.*^-6, 1.*^-16, 3.*^-25},
    {True, True, True, True},
    TestID -> "QEC-Corrected-18-share-of-a-small-rate-drops-out"
]

(* Two decimals of one channel that differ in the last place, 0.7 and what Sqrt[0.7]^2 is
   stored as, are two numbers. *)
VerificationTest[
    With[{r = 0.7/(1 + (1.*^6 (t - 0.25))^2)},
        {m = qecNoise[QuantumChannel[{Sqrt[1 - r] IdentityMatrix[2], Sqrt[r] Sqrt[1/(1 + 0.7 q)] PauliMatrix[1], Sqrt[r] Sqrt[0.7 q/(1 + 0.7 q)] PauliMatrix[1]}]]["Probabilities"]},
        {FreeQ[m, q], Max[Abs[(m[[2]] - r) /. {{t -> 0.250001}, {t -> 0.6}}]] < 10^-15}],
    {True, True},
    TestID -> "QEC-Corrected-18-decimals-differing-in-the-last-place"
]

(* Offsets whose complement has as many digits as a typed decimal can have. *)
VerificationTest[
    Function[a, Abs[(qecNoise[QuantumChannel["BitFlip"[a + 0.1 q]]]["Probabilities"][[2]] /. q -> 0.5) - a - 0.05] < 10^-15] /@
        Join[10.^-Range[3, 18], {0.12345677, 0.1234567, 0.33333333, 0.123456789}],
    ConstantArray[True, 20],
    TestID -> "QEC-Corrected-18-offsets-of-many-digits-read"
]

(* Every offset of two digits, whose complement may differ from the nearest short decimal in
   the last place only. *)
VerificationTest[
    Select[Range[0.01, 0.89, 0.01], Function[a, With[{m = qecNoise[QuantumChannel["BitFlip"[Round[a, 0.01] + 0.1 q]]]},
        FailureQ[m] || ! TrueQ[Abs[(m["Probabilities"][[2]] /. q -> 0.5) - a - 0.05] < 10^-15]]]],
    {},
    TestID -> "QEC-Corrected-18-every-two-digit-offset-read"
]

(* Damping next to fast dephasing, and damping written as one less a decay. *)
VerificationTest[
    ceTag[qecNoise[QuantumChannel[#]]] & /@ {
        With[{a = 1.*^9 t, g = t^2/10^8}, {Cos[a] DiagonalMatrix[{1, Sqrt[1 - g]}], Sin[a] DiagonalMatrix[{1, -Sqrt[1 - g]}], {{0, t/10000}, {0, 0}}}],
        "AmplitudeDamping"[1. - Exp[-10^-14 t]]},
    {"notpauli", "notpauli"},
    {QECCode::notpauli, QECCode::notpauli},
    TestID -> "QEC-Corrected-18-damping-is-not-hidden-by-fast-dephasing"
]

(* Weak damping is refused whatever else in the operators is a decimal, and a fast linear rate
   is read on its own scale. *)
VerificationTest[
    {ceTag[qecNoise[QuantumChannel["AmplitudeDamping"[#]]]] & /@ {1.*^-13 (1 - Exp[-1. t]), 1.*^-13 (1 - Exp[-t]), 1.*^-16 Sin[5.*^6 t]^2},
     qecNoise[QuantumChannel["BitFlip"[1.*^14 t]]]["Probabilities"][[2]] /. t -> 2.*^-15},
    {{"notpauli", "notpauli", "notpauli"}, 0.2},
    {QECCode::notpauli, QECCode::notpauli, QECCode::notpauli, General::stop},
    SameTest -> (First[#1] === First[#2] && Abs[Last[#1] - Last[#2]] < 10^-15 &),
    TestID -> "QEC-Corrected-18-tolerance-is-the-effect-of-the-roundings"
]

(* Amplitude damping too weak to be seen in any one entry of the chi matrix at a looser
   tolerance is still not Pauli noise. *)
VerificationTest[
    ceTag[qecNoise[QuantumChannel["AmplitudeDamping"[# q]]]] & /@ {3.*^-12, 1.*^-13},
    {"notpauli", "notpauli"},
    {QECCode::notpauli, QECCode::notpauli},
    TestID -> "QEC-Corrected-18-very-weak-symbolic-damping-refused"
]

(* A constant weight whose operator is written with the square root of a negative number,
   beside a symbolic one: read without a warning. *)
VerificationTest[
    qecNoise[QuantumChannel[{Sqrt[0.05 - 1] Sqrt[1 - q] IdentityMatrix[2], Sqrt[0.05 - 1] Sqrt[q] PauliMatrix[3], Sqrt[0.05] PauliMatrix[1]}]]["Probabilities"] /. q -> 0.3,
    {0.665, 0.05, 0., 0.285},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-14 &),
    TestID -> "QEC-Corrected-18-constant-and-symbolic-weights-together"
]

(* Two operators whose weights add up to a constant, in two spellings. *)
VerificationTest[
    qecNoise[QuantumChannel[{Sqrt[0.8] IdentityMatrix[2], Sqrt[0.2 q] PauliMatrix[1], Sqrt[#] PauliMatrix[1]}]]["Probabilities"] /. q -> 0.3 & /@ {0.2 - 0.2 q, 0.2 (1 - q)},
    {{0.8, 0.2, 0, 0}, {0.8, 0.2, 0, 0}},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-14 &),
    TestID -> "QEC-Corrected-18-weights-that-add-up-to-a-constant"
]

(* With them, damping, a total that is not one and a coherent rotation are still refused. *)
VerificationTest[
    ceTag[qecNoise[QuantumChannel[#]]] & /@ {
        {{{1, 0}, {0, Sqrt[1 - 0.5 q]}}, {{0, Sqrt[0.5 q]}, {0, 0}}},
        {Sqrt[1 - 0.5 q] IdentityMatrix[2], Sqrt[0.6 q] PauliMatrix[3]},
        {Sqrt[1 - 0.5 q] MatrixExp[I 0.001 PauliMatrix[3]], Sqrt[0.5 q] PauliMatrix[1]}},
    {"notpauli", "notpauli", "notpauli"},
    {QECCode::notpauli, QECCode::notpauli, QECCode::notpauli, General::stop},
    TestID -> "QEC-Corrected-18-decimal-coefficients-do-not-hide-other-noise"
]

(* Exact and decimal operators together, the weak one far below machine rounding too. *)
VerificationTest[
    {qecNoise[QuantumChannel[{Sqrt[99/100] IdentityMatrix[2], 0.1 PauliMatrix[3]}]]["Probabilities"][[4]] / 10^-2,
     qecNoise[QuantumChannel[{Sqrt[1 - 10^-20] IdentityMatrix[2], 1.*^-10 PauliMatrix[1]}]]["Probabilities"][[2]] / 10^-20},
    {1, 1},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-10 &),
    TestID -> "QEC-Corrected-18-exact-and-decimal-operators-together"
]

(* two symbolic rates and the weight left for no error *)
VerificationTest[
    qecNoise[QuantumChannel[{Sqrt[1 - u - w] IdentityMatrix[2], Sqrt[u] PauliMatrix[1], Sqrt[w] PauliMatrix[3]}]]["Probabilities"],
    {1 - u - w, u, 0, w},
    TestID -> "QEC-Corrected-18-symbolic-Pauli-channel-read-exactly"
]

(* amplitude damping has coherences between Paulis at any strength *)
VerificationTest[
    FailureQ[qecNoise[QuantumChannel["AmplitudeDamping"[#]]]] & /@ {1/10, 1.*^-11, g},
    {True, True, True},
    {QECCode::notpauli, QECCode::notpauli, QECCode::notpauli, General::stop},
    TestID -> "QEC-Corrected-18-weak-amplitude-damping-is-not-Pauli-noise"
]


(* ============================================================================
   19.  Detector, observable and herald rates keep their digits at tiny decimal rates
   ============================================================================ *)

VerificationTest[
    With[{model = QECDetectorModel[QECCode[{"XXXX", "ZZZZ"}], "Circuit"[#], 1, "Extraction" -> "Transversal"] &},
        {decimal = model[1.*^-20], exact = model[10^-20]},
        Function[prop, Max[Abs[decimal[prop] / exact[prop] - 1]] < 10^-12] /@ {"DetectorRates", "ObservableRates", "HeraldRates"}],
    {True, True, True},
    TestID -> "QEC-Corrected-19-tiny-rates-keep-their-digits"
]

(* away from zero, and in closed form, the numbers are those of 1/2 - Prod(1 - 2 s)/2 *)
VerificationTest[
    With[{sym = QECDetectorModel[ceRep[3], "Circuit"[p], 1]["DetectorRates"], num = QECDetectorModel[ceRep[3], "Circuit"[1/50], 1]["DetectorRates"]},
        Simplify[(sym /. p -> 1/50) - num]],
    {0, 0, 0, 0},
    TestID -> "QEC-Corrected-19-closed-form-and-numbers-agree"
]


(* ============================================================================
   20.  A measurement error of rate q flips a check result with probability q
   ============================================================================ *)

(* Each first and last detector sees one check result, the middle ones two. *)
VerificationTest[
    With[{m = QECDetectorModel[QECCode[{"XXXX", "ZZZZ"}], {"BitFlip"[0], "MeasurementError" -> q}, 2, "Extraction" -> #]},
        {Expand[m["DetectorRates"]], m["Faults"], Expand[m["Acceptance"]]}] & /@ {"Transversal", "BareAncilla"},
    ConstantArray[{{q, q, 2 q - 2 q^2, 2 q - 2 q^2, q, q}, 4, 1}, 2],
    TestID -> "QEC-Corrected-20-one-flip-per-check-and-round"
]

(* the measurements of a circuit-level model stay separate locations *)
VerificationTest[
    With[{m = QECDetectorModel[QECCode[{"XXXX", "ZZZZ"}], "Circuit"[<|"Measurement" -> q|>], 1, "Extraction" -> "Transversal"]},
        {m["Faults"], Expand[First[m["DetectorRates"]] - (1 - (1 - 2 q)^4)/2], Expand[m["Acceptance"] - (1 - q)^2]}],
    {10, 0, 0},
    TestID -> "QEC-Corrected-20-circuit-level-measurements-unchanged"
]


(* ============================================================================
   21.  The state of a code is logical zero: every logical Z has the value +1
   ============================================================================ *)

(* dense matrices: the vector the encoding circuit makes is fixed by every generator and
   every logical Z *)
VerificationTest[
    With[{v = Normal[#["State"]["StateVector"]]},
        AllTrue[Join[#["Generators"], #["LogicalZ"]], Function[g, Norm[N[cePauli[g] . v - v]] < 10^-10]]] & /@
        {QECCode[{"XIIX", "ZYYY"}], ceFive, QECCode[{"-IZII", "IZZY"}], QECCode["BitFlipCode"], ceBell},
    {True, True, True, True, True},
    TestID -> "QEC-Corrected-21-state-is-logical-zero"
]

VerificationTest[
    {QECCode[{"XIIX", "ZYYY"}]["EncodingCircuitValidQ"], Abs[Conjugate[Normal[ceFive["Codewords"][[1]]["StateVector"]]] . Normal[ceFive["State"]["StateVector"]]]},
    {True, 1},
    SameTest -> (First[#1] === First[#2] && Abs[Last[#1] - Last[#2]] < 10^-10 &),
    TestID -> "QEC-Corrected-21-encoder-of-two-logical-qubits-and-first-codeword"
]


(* ============================================================================
   22.  A cat code at small decimal amplitude is undecided, not failing
   ============================================================================ *)

VerificationTest[
    {QECBosonicCode["Cat"[8, 0.1]]["CorrectableQ", "Loss"[0]], QECBosonicCode["Cat"[8, 0.1]]["CorrectableQ", "Loss"[1]], QECBosonicCode["Cat"[8, 1/10]]["CorrectableQ", "Loss"[0]]} //
        Replace[#, Missing["Undecided", _] -> "Undecided", {1}] &,
    {"Undecided", False, True},
    {QECBosonicCode::inexact},
    TestID -> "QEC-Corrected-22-small-cat-amplitude-undecided-in-decimals-true-exactly"
]

VerificationTest[
    QECBosonicCode["Cat"[8, N[1/1000, #]]]["CorrectableQ", "Loss"[0]][[1]] & /@ {20, 40},
    {"Undecided", "Undecided"},
    {QECBosonicCode::norm, QECBosonicCode::inexact},
    TestID -> "QEC-Corrected-22-undecided-at-any-number-of-digits"
]

(* the norm of a codeword is below the rounding of its own sum *)
VerificationTest[
    QECBosonicCode["Cat"[8, 0.01]]["CorrectableQ", "Loss"[0]],
    Missing["Undecided", KeyValuePattern["Reason" -> "UnresolvedNorm"]],
    {QECBosonicCode::norm},
    SameTest -> MatchQ,
    TestID -> "QEC-Corrected-22-unresolved-norm-reported"
]


(* ============================================================================
   23.  One readout per measurement, in order
   ============================================================================ *)

VerificationTest[
    With[{ft = QECCircuit[ceSteane, "FaultTolerant"[{"Reset" -> 1, "Measurement" -> 1, "Reset" -> 1, "X" -> 1, "Measurement" -> 1}]]},
        {measured = Cases[ft["Instructions"], ("Measurement" -> q_) :> q]},
        {Keys[ft["Readouts"]], measured[[#]] & /@ Values[ft["Readouts"]], OrderedQ[Flatten[Values[ft["Readouts"]]]]}],
    {{1, 1}, {{2, 4, 6}, {2, 4, 6}}, True},
    TestID -> "QEC-Corrected-23-a-qubit-measured-twice-has-two-readouts"
]


(* ============================================================================
   24 to 29.  Input with no answer is refused
   ============================================================================ *)

VerificationTest[
    ceTag /@ {QECCode["QubitRemoved"[ceBell]], QECCode["QubitRemoved"[ceBell, 1]], QECCode["QubitRemoved"[ceBell, 2]]},
    {"nocheck", "nocheck", "nocheck"},
    {QECCode::nocheck, QECCode::nocheck, QECCode::nocheck, General::stop},
    TestID -> "QEC-Corrected-24-two-checks-leave-no-code"
]

VerificationTest[
    ceTag /@ {
        QECLogicalErrorRate[ceSteane, "BitFlip"[p], "DecoderReach" -> 0],
        QECLogicalErrorRate[ceSteane, "Circuit"[1/100], "DecoderReach" -> 1/2],
        QECDecoder[ceSteane, "DecoderReach" -> -1]},
    {"reach", "reach", "reach"},
    {QECLogicalErrorRate::reach, QECLogicalErrorRate::reach, QECLogicalErrorRate::reach, General::stop},
    TestID -> "QEC-Corrected-25-reach-must-be-a-positive-integer"
]

VerificationTest[
    ceTag /@ {
        ceSteane["LogicalChannel", "BitFlip"[p], "DecoderReach" -> 0],
        ceRep[3]["Pseudothreshold", "BitFlip"[p], All, "DecoderReach" -> 0],
        QECThreshold["Repetition"[{3, 5}], "BitFlip"[p], All, "DecoderReach" -> 0]},
    {"reach", "reach", "reach"},
    {QECLogicalErrorRate::reach, QECLogicalErrorRate::reach, QECLogicalErrorRate::reach, General::stop},
    TestID -> "QEC-Corrected-25-reach-refused-by-channel-pseudothreshold-and-threshold"
]

(* a Bell state has checks but no logical qubit: no rate, but still an acceptance *)
ceBellModel = QECDetectorModel[ceBell, "Circuit"[1/100], 1];

VerificationTest[
    ceTag /@ {ceBellModel["LogicalErrorRate"], ceBellModel["LogicalErrorRate", 100], ceBellModel["Failure"]},
    {"nological", "nological", "nological"},
    {QECDetectorModel::nological, QECDetectorModel::nological, QECDetectorModel::nological, General::stop},
    TestID -> "QEC-Corrected-26-no-logical-qubit-no-logical-rate"
]

VerificationTest[
    ceTag /@ {ceBellModel["LogicalErrorRate", All], ceBellModel["LogicalErrorRate", "MaximumLikelihood"], ceBellModel["LogicalErrorRate", "Matching", All]},
    {"nological", "nological", "nological"},
    {QECDetectorModel::nological, QECDetectorModel::nological, QECDetectorModel::nological, General::stop},
    TestID -> "QEC-Corrected-26-no-logical-rate-for-any-decoder"
]

(* The acceptance needs no decoder, so no reference rate either. *)
VerificationTest[
    QECDetectorModel[ceBell, {"BitFlip"[p], "MeasurementError" -> p - 1/100}, 1]["Acceptance"],
    1,
    TestID -> "QEC-Corrected-26-acceptance-needs-no-reference-rate"
]

(* With no observable or detector left in it, the acceptance is the one the full report gives. *)
VerificationTest[
    With[{m = QECDetectorModel[QECCode[{"XXXX", "ZZZZ"}], "Circuit"[#], 1, "Extraction" -> "Transversal"]},
        Simplify[m["Acceptance"] - m["LogicalErrorRate", All]["Acceptance"]]] & /@ {p, 1/100},
    {0, 0},
    TestID -> "QEC-Corrected-26-acceptance-agrees-with-the-full-report"
]

VerificationTest[
    {ceBellModel["Acceptance"], Expand[QECDetectorModel[QECCode[{"XXXX", "ZZZZ", "XXII", "ZZII"}], "Circuit"[<|"Measurement" -> q|>], 1, "Extraction" -> "Transversal"]["Acceptance"] - (1 - q)^2]},
    {1, 0},
    TestID -> "QEC-Corrected-26-acceptance-kept"
]

VerificationTest[
    ceTag /@ {ceBellModel["Stim"], QECCircuit[ceBell, "Circuit"[1/100], 1]["Stim"], ceBell["Stim"]},
    {"nological", "nological", "nological"},
    {QECCircuit::nological, QECCircuit::nological, QECCircuit::nological, General::stop},
    TestID -> "QEC-Corrected-27-no-Stim-memory-without-a-logical-qubit"
]

VerificationTest[
    ceTag /@ {QECDetectorModel[ceRep[3], "Circuit"[p], 1]["Stim"], QECCircuit[ceRep[3], "Circuit"[p], 1]["Stim"], ceRep[3]["Stim", "Circuit"[p], 1]},
    {"symbolic", "symbolic", "symbolic"},
    {QECCircuit::symbolic, QECCircuit::symbolic, QECCircuit::symbolic, General::stop},
    TestID -> "QEC-Corrected-28-no-Stim-text-with-a-symbolic-rate"
]

(* diag(1, 1, 1, -1) on two qubits is CZ, a Clifford gate; on one four-level system it is not
   a gate on qubits *)
VerificationTest[
    {hierarchyLevel[DiagonalMatrix[{1, 1, 1, -1}]], hierarchyLevel["CZ"], hierarchyLevel["T"], hierarchyLevel["Toffoli"],
     ceTag @ hierarchyLevel[QuantumOperator[DiagonalMatrix[{1, 1, 1, -1}], QuantumBasis[{4}, {4}]]]},
    {2, 2, 3, 3, "cliffordlevel"},
    {QuantumOperator::cliffordlevel, QuantumOperator::failprop},
    TestID -> "QEC-Corrected-29-four-level-system-is-not-two-qubits"
]


(* ============================================================================
   Fault-tolerant measurement of a Pauli
   ============================================================================ *)

cePauliMeasurement[code_, p_, more___] := QECCircuit[code, "PauliMeasurement"[p], "ErrorCorrection" -> "Steane", more]
ceSelfDual17 = QECCode["CSS"[ceRows17, ceRows17]];
ceLogical17 = "YZIIYIIXYYXIIIXIX";

(* Two faults in the preparation of one cat state, a spread error and a check that hides
   it, put three errors on a block that corrects two.  With every check done once the
   measurement of a distance-five code is therefore not correct; done twice, hiding takes
   more faults than the code has to survive. *)
VerificationTest[
    {ceSelfDual17["LogicalPauliQ", ceLogical17],
     With[{a = First[cePauliMeasurement[ceSelfDual17, ceLogical17]]},
        {run = ceScope["framePropagate"][a["Instructions"], a["Qubits"], {{16, 24, {1, 0}}, {37, 27, {1, 0}}}]},
        {Total[run["Heralds"]], Total[run["Frame"][[1, ;; 17]]]}],
     cePauliMeasurement[ceSelfDual17, ceLogical17, "CatRepetitions" -> #]["MeasurementCorrectQ"] & /@ {1, 2}},
    {True, {0, 3}, {False, True}},
    TestID -> "QEC-Corrected-measurement-two-faults-on-one-cat"
]

(* Z on one qubit anticommutes with an X check of the Steane code: the correction after
   it destroys the eigenvalue that was read.  The logical Z commutes with every check. *)
VerificationTest[
    cePauliMeasurement[ceSteane, #]["MeasurementCorrectQ"] & /@ {"ZIIIIII", "ZZZZZZZ"},
    {False, True},
    TestID -> "QEC-Corrected-measurement-outside-the-normalizer"
]

(* A code with no logical qubit corrects no fault, and one repetition is 2t + 1 for t = 0. *)
VerificationTest[
    QECCircuit[QECCode[{"XX", "ZZ"}], "PauliMeasurement"["XX", 1], "ErrorCorrection" -> "Steane"]["MeasurementCorrectQ"],
    True,
    TestID -> "QEC-Corrected-measurement-of-a-code-with-no-logical-qubit"
]

VerificationTest[
    Length[QECCircuit[ceSteane, "PauliMeasurement"["ZIIIIII", 1]]["OpenAssumptions"]],
    3,
    TestID -> "QEC-Corrected-measurement-open-assumptions-name-each-obstacle"
]

(* Each repetition records the seven bits of its cat and then the fourteen of its
   correction; an odd cat parity in each of the three is the outcome one. *)
VerificationTest[
    ceScope["pauliMeasureOutcome"][Flatten[ConstantArray[UnitVector[21, 1], 3]], 7, 3],
    1,
    TestID -> "QEC-Corrected-measurement-votes-are-cat-parities"
]

(* One X on the data after the first repetition turns the parity of both later cats over.
   The second correction finds it, so the third vote is read turned back, and the outcome
   stays 0; the plain majority would be 1. *)
VerificationTest[
    With[{a = First[cePauliMeasurement[ceSteane, "ZZZZZZZ"]]},
        {ends = Flatten[Position[a["Instructions"], {"M", _}]][[21 {1, 2, 3}]]},
        {record = ceScope["framePropagate"][a["Instructions"], a["Qubits"], {{First[ends], 1, {1, 0}}}]["Record"]},
        {ceScope["pauliMeasureOutcome"][record, 7, 3], ceScope["pauliMeasureOutcome"][a, record]}],
    {1, 0},
    TestID -> "QEC-Corrected-measurement-votes-follow-the-corrections"
]

(* A stabilizer of sign -1 reads 1 on the code itself, which is no error. *)
VerificationTest[
    With[{code = QECCode[Prepend[Rest[ceSteane["Generators"]], "-" <> First[ceSteane["Generators"]]]]},
        {a = First[code], n = 7},
        {read = Function[type, SelectFirst[Tuples[{0, 1}, n], First[ceScope["checkSyndromes"][ceScope["cssChecks"][a, type], {#}]] ===
            Pick[ceScope["referenceSyndrome"][a], ceScope["codeCheckTypes"][a], type] &]]},
        ceScope["halvesCorrection"][a, Join[read["Z"], read["X"]], "BitFlipFirst"]],
    ConstantArray[0, {2, 7}],
    TestID -> "QEC-Corrected-correction-reads-negative-checks"
]


(* ============================================================================
   Exact rates one part in 10^50 apart
   ============================================================================ *)

(* On the bit-flip code X1 and Y1 give the same syndrome and opposite logical classes, so
   the more probable of the two decides the correction. *)
ceCloseDecoder[excess_] := QECDecoder[QECCode["BitFlipCode"],
    {<|"X" -> 1/10, "Y" -> 1/10 + excess|>, "MeasurementError" -> 1/100}, "Rounds" -> 1]

VerificationTest[
    Table[ceCloseDecoder[excess]["Table"][{1, 0, 0, 0}] ===
        ceCloseDecoder[Sign[excess] / 100]["Table"][{1, 0, 0, 0}],
        {excess, {Sqrt[2] / 10^50, 1 / 10^50, -Sqrt[2] / 10^50}}],
    {True, True, True},
    TestID -> "QEC-Corrected-weights-irrational-close-rates"
]


(* ============================================================================
   Noise that is switched on for a short time
   ============================================================================ *)

ceSwitched[f_] := QuantumChannel[{DiagonalMatrix[{1, 1 + (I - 1) f}]}]
ceFlips[rate_] := QuantumChannel[{Sqrt[1 - rate] IdentityMatrix[2], Sqrt[rate] PauliMatrix[1]}]

(* In the pulse the channel is the gate S, which is no mixture of Paulis; outside it is
   the identity, which is. *)
VerificationTest[
    FailureQ[qecNoise[ceSwitched[Piecewise[{{1, 0.499 < t < 0.501}}]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse"
]

VerificationTest[
    FailureQ[qecNoise[ceSwitched[UnitStep[t - 0.499] - UnitStep[t - 0.501]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-step"
]

VerificationTest[
    FailureQ[qecNoise[QuantumChannel[{DiagonalMatrix[{1, Exp[I Exp[-(t - 0.50001)^2 / 10^-9]]}]}]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-smooth-pulse"
]

(* A bit-flip rate that switches, or peaks, is Pauli noise at every time. *)
VerificationTest[
    With[{rates = {Piecewise[{{0.2 t, t < 0.5}}, 0.1], 0.3 UnitStep[t - 0.4], 0.2 Exp[-(t - 0.5)^2]}},
        Max[Abs[Flatten[Table[(qecNoise[ceFlips[r]]["Probabilities"][[2]] - r) /. t -> u, {r, rates}, {u, {0.1, 0.45, 0.5, 0.9}}]]]] < 10^-12],
    True,
    TestID -> "QEC-Corrected-noise-switched-Pauli-rate"
]

(* The same for exact rates and for every way to write the switch, and what comes back has a
   value at every time. *)
VerificationTest[
    With[{rates = {Piecewise[{{t/5, t < 1/2}}, 1/10], UnitStep[t - 1/2]/10, If[t < 1/2, 1/10, 1/5], Which[t < 1/2, 1/10, True, t/5],
            0.1 If[t < 0.5, 1, 2], HeavisideTheta[t - 3/10]/5}},
        Max[Abs[Flatten[Table[(qecNoise[ceFlips[r]]["Probabilities"][[{1, 2}]] - {1 - r, r}) /. t -> u, {r, rates}, {u, {1/10, 9/20, 9/10}}]]]] < 10^-12],
    True,
    TestID -> "QEC-Corrected-noise-switched-exact-rate"
]

(* A rate with a hundred switches in it. *)
VerificationTest[
    With[{r = 0.01 + 0.02 Mod[50 t, 1]},
        Max[Abs[Table[qecNoise[ceFlips[r]]["Probabilities"][[2]] - r /. t -> u, {u, {1/7, 1/3, 0.77}}]]] < 10^-12],
    True,
    TestID -> "QEC-Corrected-noise-sawtooth-rate"
]

(* A rate given on an interval.  The code fails when two or three of its qubits flip, with
   probability 3 q^2 - 2 q^3, and q = 1/40 at t = 1/4. *)
VerificationTest[
    QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[Piecewise[{{t/10, 0 <= t < 1/2}}, 1/20]]] /. t -> 1/4,
    3/40^2 - 2/40^3,
    TestID -> "QEC-Corrected-noise-rate-on-an-interval"
]

cePhase[f_] := QuantumChannel[{DiagonalMatrix[{1, Exp[I f]}]}]

(* Coherent pulses of other forms: a step with no value at its edges. *)
VerificationTest[
    FailureQ[qecNoise[ceSwitched[HeavisideTheta[t - 0.3] HeavisideTheta[0.3001 - t]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-step"
]

VerificationTest[
    FailureQ[qecNoise[ceSwitched[HeavisidePi[(t - 0.3)/0.0001]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-box"
]

(* A single instant. *)
VerificationTest[
    FailureQ[qecNoise[ceSwitched[1. KroneckerDelta[t, 1/3]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-instant"
]

(* Straight sides, written with moduli. *)
VerificationTest[
    FailureQ[qecNoise[cePhase[0.35 (10.^6 Abs[t - 0.5] - 2. 10^6 Abs[t - 0.500001] + 10.^6 Abs[t - 0.500002])]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-trapezoid"
]

(* Two square waves that overlap for 10^-6. *)
VerificationTest[
    FailureQ[qecNoise[cePhase[0.175 (1 - SquareWave[t + 0.5]) (1 + SquareWave[t + 0.500001])]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-wave"
]

(* A Gaussian of width 10^-6, whose tail has an exponent of -10^11. *)
VerificationTest[
    FailureQ[qecNoise[cePhase[0.7 Exp[-(t - 0.5)^2/10.^-12]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-very-short-Gaussian"
]

VerificationTest[
    FailureQ[qecNoise[cePhase[Exp[-((t - 0.3712)/0.0001)^4]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-flat-top"
]

VerificationTest[
    FailureQ[qecNoise[cePhase[Exp[-(Log[t/0.3712]/0.00001)^2]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-in-the-logarithm"
]

VerificationTest[
    FailureQ[qecNoise[cePhase[Exp[-10.^6 Abs[t - 0.3712]]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-cusp"
]

VerificationTest[
    FailureQ[qecNoise[cePhase[Exp[-10.^10 (t - 0.37)^2 - 10.^10 (s - 0.41)^2]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-in-two-symbols"
]

(* A pulse in one symbol, inside a window in another. *)
VerificationTest[
    FailureQ[qecNoise[cePhase[0.7 Exp[-10.^6 (t - 0.3712)^2] Boole[0.7 < s < 0.701]]]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-Corrected-noise-coherent-pulse-inside-a-window"
]

(* A pulse between two smooth edges, with no exponent stationary anywhere. *)
VerificationTest[
    FailureQ[qecNoise[cePhase[0.7/((1 + Exp[-10.^7 (t - 0.3712)]) (1 + Exp[10.^7 (t - 0.37121)]))]]],
    True,
    {QECCode::notpauli},
    TimeConstraint -> 120,
    TestID -> "QEC-Corrected-noise-coherent-pulse-with-smooth-edges"
]

(* A short pulse in each of two symbols, written as two functions. *)
VerificationTest[
    FailureQ[qecNoise[cePhase[0.7 Sech[10.^7 (t - 0.3712)] Sech[10.^7 (s - 0.7123)]]]],
    True,
    {QECCode::notpauli},
    TimeConstraint -> 120,
    TestID -> "QEC-Corrected-noise-coherent-pulse-of-two-factors"
]

(* The middle in one symbol depends on the other. *)
VerificationTest[
    FailureQ[qecNoise[cePhase[0.7 Exp[-10.^10 (t - 0.37 s^2)^2] Sech[10.^7 (s - 0.7)]]]],
    True,
    {QECCode::notpauli},
    TimeConstraint -> 120,
    TestID -> "QEC-Corrected-noise-coherent-pulse-whose-centre-moves"
]

(* A high power of a cosine. *)
VerificationTest[
    FailureQ[qecNoise[cePhase[0.7 Cos[Pi (t - 0.3712)]^(10^6)]]],
    True,
    {QECCode::notpauli},
    TimeConstraint -> 120,
    TestID -> "QEC-Corrected-noise-coherent-pulse-high-power"
]

(* Exact numbers, and a tail of Exp[-10^11] with no end of digits. *)
VerificationTest[
    FailureQ[qecNoise[cePhase[7/10 Exp[-10^12 (t - 3712/10000)^2]]]],
    True,
    {QECCode::notpauli},
    TimeConstraint -> 120,
    TestID -> "QEC-Corrected-noise-coherent-pulse-exact"
]

(* The decoder is chosen at a rate far below the range of machine numbers, and at the peak the
   rate is 3 q^2 - 2 q^3 with q = 0.2. *)
VerificationTest[
    Abs[(QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[0.2 Exp[-10.^10 (t - 0.3712)^2] Sech[10.^7 (s - 0.7123)]]] /. {t -> 0.3712, s -> 0.7123}) - 0.104] < 10^-14,
    True,
    TimeConstraint -> 120,
    TestID -> "QEC-Corrected-rate-of-a-pulse-in-two-symbols"
]

VerificationTest[
    Abs[(QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[0.01 + 0.2 Exp[-10.^4 (t - 0.3712)^2]]] /. t -> 0.3712) - (3 0.21^2 - 2 0.21^3)] < 10^-14,
    True,
    TestID -> "QEC-Corrected-rate-of-a-pulse-has-no-underflow"
]

(* A rate that jumps over the crossing: encoding helps up to the jump and not after it.  A
   jump below the crossing, as in the last one, is not a crossing itself. *)
VerificationTest[
    {QECCode["5QubitCode"]["Pseudothreshold", "Depolarizing"[Piecewise[{{t/2, 0 <= t < 1/5}}, 3 t/2]]],
     QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[Piecewise[{{t, 0 <= t < 2/5}}, t + 1/5]]],
     QECThreshold["Repetition"[{3, 5}], "BitFlip"[Piecewise[{{t, 0 <= t < 2/5}}, t + 1/5]]],
     QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[Piecewise[{{t, 0 <= t < 1/5}}, t + 1/10]]]},
    (* a flip rate that jumps from 2/5 to 3/5 passes over 1/2, and is decided as well as 2/5 *)
    {1/5, Missing["NoCrossing"], Missing["NoCrossing"], 2/5},
    TestID -> "QEC-Corrected-crossing-at-a-jump"
]

VerificationTest[
    QECCode["5QubitCode"]["Pseudothreshold", "Depolarizing"[Piecewise[{{t, 0 <= t < 1/10}}, t/2]]],
    Missing["NonMonotoneNoise", 1/10],
    {QECCode::pseudononmonotone},
    TestID -> "QEC-Corrected-noise-that-falls-at-a-jump"
]

(* The name of a domain is not a symbol of the noise. *)
VerificationTest[
    QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[Piecewise[{{t, Element[t, Reals] && t < 1/4}}, 2 t]]],
    1/4,
    TestID -> "QEC-Corrected-noise-domain-is-not-a-symbol"
]


(* ============================================================================
   Gadgets on the qubits they are given
   ============================================================================ *)

(* The only measurement of the protocol is that of Z on one block. *)
VerificationTest[
    MissingQ[QECCircuit[ceSteane, "FaultTolerant"[{"Reset" -> 1, QuantumMeasurementOperator["X", {1}]}]]["Circuit"]],
    True,
    {QECCircuit::ftlocation},
    TestID -> "QEC-Corrected-gadget-X-measurement-refused"
]

VerificationTest[
    MissingQ[QECCircuit[ceSteane, "FaultTolerant"[{"Reset" -> 1, "Reset" -> 2, QuantumMeasurementOperator["ZZ", {1, 2}]}]]["Circuit"]],
    True,
    {QECCircuit::ftlocation},
    TestID -> "QEC-Corrected-gadget-ZZ-measurement-refused"
]

VerificationTest[
    QECCircuit[ceSteane, "FaultTolerant"[{"Reset" -> 1, QuantumMeasurementOperator["Z", {1}]}]]["Instructions"] ===
        QECCircuit[ceSteane, "FaultTolerant"[{"Reset" -> 1, "Measurement" -> 1}]]["Instructions"],
    True,
    TestID -> "QEC-Corrected-gadget-Z-measurement-operator"
]

VerificationTest[
    MissingQ[QECCircuit["CatState"[{1, 2, 3, 4}, 4]]["Qubits"]],
    True,
    {QECCircuit::catqubits},
    TestID -> "QEC-Corrected-gadget-check-qubit-in-the-cat"
]

VerificationTest[
    MissingQ[QECCircuit[ceSteane, "SteaneCorrection"[6]]["Qubits"]],
    True,
    {QECCircuit::offset},
    TestID -> "QEC-Corrected-gadget-ancilla-on-the-data"
]

VerificationTest[
    MissingQ[QECCircuit[ceSteane, "FaultTolerant"[{"Reset" -> 1, "CNOT" -> {1, 1}}]]["Instructions"]],
    True,
    {QECCircuit::blocks},
    TestID -> "QEC-Corrected-gadget-CNOT-of-a-block-with-itself"
]

(* |+_L> of a code with several logical qubits: with the wires that are found in |+>, the
   encoder prepares the state on which every logical X and every check is +1. *)
VerificationTest[
    Function[code, With[{n = code["Qubits"], wires = ceScope["codeLogicalWires"][First[code]]},
        {state = ceScope["applyGates"][PauliStabilizer[n], Join["H" -> # & /@ wires, ceScope["codeEncodingGates"][First[code]]]]},
        {SubsetQ[Range[n], wires], Union[state["Expectation", #] & /@ Join[code["LogicalX"], code["Generators"]]]}]] /@
        {ceSteane, QECCode["Hamming"[4]]},
    {{True, {1}}, {True, {1}}},
    TestID -> "QEC-Corrected-gadget-encoder-wires-of-several-logical-qubits"
]


(* ============================================================================
   The vacuum, rotations given to many digits, and maps that are not gates
   ============================================================================ *)

(* Kraus operators of no loss at all are the identity, which any two orthogonal states
   correct, the vacuum among them. *)
VerificationTest[
    With[{code = QECBosonicCode[{{{1, 0}}, {{1, alpha}, {-1, -alpha}}}, Assumptions -> alpha > 0]},
        {code["ApproximateCorrectionOrder", "Loss", alpha], code["CorrectableQ", "Loss"[0]]}],
    {0, True},
    TestID -> "QEC-Corrected-bosonic-vacuum-word"
]

(* A rotation by Pi/2^40 is far from the identity to fifty digits. *)
VerificationTest[
    With[{u = DiagonalMatrix[{1, Exp[I Pi / 2^40]}]}, hierarchyLevel /@ {u, N[u, 50]}],
    {Missing["AboveLevel", 4], Missing["AboveLevel", 4]},
    TestID -> "QEC-Corrected-hierarchy-digits-of-the-entries"
]

VerificationTest[
    FailureQ[hierarchyLevel[QuantumOperator[{{1, 0, 0, 0}, {0, 1, 0, 0}}, {{1}, {1, 2}}]]],
    True,
    {QuantumOperator::cliffordlevel, QuantumOperator::failprop},
    TestID -> "QEC-Corrected-hierarchy-two-qubits-to-one"
]


(* ============================================================================
   Thresholds
   ============================================================================ *)

(* The rule chosen at a small rate is majority vote, and beyond one half the opposite rule
   is better, so the threshold is that of the rule and not of the best decoder. *)
VerificationTest[
    With[{th = QECThreshold["Repetition"[{3, 5}], "BitFlip"[p], All, "Decoder" -> {"MaximumLikelihood", 1/1000}]},
        {best = QECLogicalErrorRate[ceRep[3], "BitFlip"[3/4], "Decoder" -> "MaximumLikelihood"]},
        {Together[th["Rates"][3] /. p -> 3/4], best, AnyTrue[th["Caveats"], StringContainsQ["the crossing for this rule"]]}],
    {27/32, 5/32, True},
    TestID -> "QEC-Corrected-threshold-decoder-fixed-at-reference"
]

(* Two sweeps that disagree at a rate they share leave no crossing, as they do when the
   rates differ slightly. *)
VerificationTest[
    With[{point = Function[{u, d}, Prepend[Around[#, Sqrt[# (1 - #) / 90000]] & /@ {0.1, 0.1 + d}, u]]},
        First[ceScope["sampledCrossing"][{point[0.01, -0.015], point[0.02, 0.01]}, {point[#, 0.005]}]] & /@ {0.01, 0.00999}],
    {Missing["Unresolved"], Missing["Unresolved"]},
    TestID -> "QEC-Corrected-threshold-sweeps-that-disagree"
]


(* ============================================================================
   Several cycles of correction with perfect checks
   ============================================================================ *)

(* A cycle of the bit-flip code flips the logical qubit with x = 3 p^2 - 2 p^3, and two
   cycles leave it flipped when exactly one of them did. *)
VerificationTest[
    With[{x = 3 p^2 - 2 p^3},
        Expand[QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[p], "Rounds" -> #, "Decoder" -> "MinimumWeight"] - (1 - (1 - 2 x)^#) / 2] & /@ {1, 2, 3}],
    {0, 0, 0},
    TestID -> "QEC-Corrected-rounds-perfect-checks-bitflip"
]

(* Against the experiment with a readout error, taken to zero. *)
VerificationTest[
    With[{code = QECCode["5QubitCode"]},
        QECLogicalErrorRate[code, "Depolarizing"[1/10], "Rounds" -> 2, "Decoder" -> "MinimumWeight"] ===
            (QECDetectorModel[code, {"Depolarizing"[1/10], "MeasurementError" -> q}, 2] /. q -> 0)["LogicalErrorRate", "MaximumLikelihood"]],
    True,
    TestID -> "QEC-Corrected-rounds-perfect-checks-five-qubit"
]

VerificationTest[
    SeedRandom[20261224];
    With[{shots = 40000, exact = N @ QECLogicalErrorRate[ceSteane, "Depolarizing"[1/10], "Rounds" -> 3]},
        Abs[QECLogicalErrorRate[ceSteane, "Depolarizing"[1/10], shots, "Rounds" -> 3] - exact] < 5 Sqrt[exact (1 - exact) / shots]],
    True,
    TestID -> "QEC-Corrected-rounds-perfect-checks-sampled"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[ceSteane, "Depolarizing"[1/10], "Rounds" -> 0]],
    True,
    {QECCircuit::rounds},
    TestID -> "QEC-Corrected-rounds-zero-refused"
]


(* A decoder of reach one on five repeated bits answers no pattern of two or three flips,
   and such a cycle fails the run.  With a the probability of a right answer and b that of
   the opposite one, the run is right when every cycle was answered and b happened an even
   number of times. *)
VerificationTest[
    With[{w = Function[k, Binomial[5, k] (1/10)^k (9/10)^(5 - k)]},
        {a = w[0] + w[1], b = w[4] + w[5]},
        (QECLogicalErrorRate[ceRep[5], "BitFlip"[1/10], "Rounds" -> #, "Decoder" -> "MinimumWeight", "DecoderReach" -> 1] & /@ {1, 2, 3}) -
            {1 - a, 1 - (a^2 + b^2), 1 - (a^3 + 3 a b^2)}],
    {0, 0, 0},
    TestID -> "QEC-Corrected-rounds-unanswered-syndromes"
]


(* ============================================================================
   A reference rate is a physical rate: the decoder is made where the noise has it
   ============================================================================ *)

(* Of the two corrections of a syndrome of the bit-flip code, the heavier error is the more
   probable one above rate 1/2.  A decoder made at 3/4 or 3/5 undoes it, and is right with
   the probability with which a majority vote is wrong. *)
ceMajority = 3 #^2 - 2 #^3 &;

VerificationTest[
    MapThread[
        Simplify[ceFresh[QECLogicalErrorRate[ceRep[3], "BitFlip"[#1], "Decoder" -> {"MaximumLikelihood", #2}]] - (1 - ceMajority[#1])] &,
        {{p, Sin[t]^2, Sin[t/2]^2, (1 - Cos[t])/2}, {3/4, 3/4, 3/5, 0.6}}],
    {0, 0, 0, 0},
    TestID -> "QEC-Corrected-reference-rate-of-periodic-noise"
]

(* below 1/2 the same noise gives the majority vote, and the report names the point *)
VerificationTest[
    With[{r = ceFresh[QECLogicalErrorRate[ceRep[3], "BitFlip"[Sin[t]^2], All, "Decoder" -> {"MaximumLikelihood", 1/4}]]},
        {Simplify[r["Rate"] - ceMajority[Sin[t]^2]], r["Decision"]["Rates"]}],
    {0, {t -> Pi/6}},
    TestID -> "QEC-Corrected-reference-point-of-periodic-noise"
]

(* (1 - Exp[-t])/2 stays below 1/2 *)
VerificationTest[
    ceTag /@ {QECLogicalErrorRate[ceRep[3], "BitFlip"[(1 - Exp[-t])/2], "Decoder" -> {"MaximumLikelihood", 3/4}],
        QECDetectorModel[ceRep[3], {"BitFlip"[(1 - Exp[-t])/2], "MeasurementError" -> 1/100}, 1]["LogicalErrorRate", {"MaximumLikelihood", 3/4}]},
    {"refrate", "refrate"},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-Corrected-reference-rate-that-is-never-reached"
]


(* ============================================================================
   A correction from one syndrome needs checks that are read without error
   ============================================================================ *)

VerificationTest[
    {ceTag[ceRep[3]["Decoder", {"BitFlip"[1/10], "MeasurementError" -> 1/100}]], ceRep[3]["Decoder", "BitFlip"[1/10]]},
    {"noisychecks", <|0 -> "III", 1 -> "IIX", 2 -> "XII", 3 -> "IXI"|>},
    {QECCode::noisychecks},
    TestID -> "QEC-Corrected-correction-from-noisy-checks-refused"
]

(* Bit flips with probability 1/10, a check read wrongly with 1/100, then a perfect round.  The
   record {1, 0, 0, 0} leaves XII or IXX; the decoder gives the class of the more probable one. *)
VerificationTest[
    QECDecoder[ceRep[3], {"BitFlip"[1/10], "MeasurementError" -> 1/100}, "Rounds" -> 1][{1, 0, 0, 0}],
    {0, 0},
    TestID -> "QEC-Corrected-decoder-of-noisy-checks"
]


(* ============================================================================
   Where no run is accepted there is no failure rate
   ============================================================================ *)

(* Two checks on four qubits, measured with a verified state: every measurement is wrong at
   p = 1, and a wrong verification rejects the run. *)
VerificationTest[
    With[{report = ceFresh[QECLogicalErrorRate[QECCode[{"XXXX", "ZZZZ"}], "Circuit"[<|"Measurement" -> p|>], All, "Rounds" -> 1, "Extraction" -> "Transversal"]]},
        {Expand[report["Acceptance"] - (1 - p)^2], report["Rate"] /. {{p -> 1/2}, {p -> 1}}}],
    {0, {0, Indeterminate}},
    TestID -> "QEC-Corrected-no-rate-where-nothing-is-accepted"
]


(* ============================================================================
   Two codewords that are the same state under the assumptions
   ============================================================================ *)

VerificationTest[
    {QECBosonicCode[{<|0 -> 1, 2 -> a|>, <|0 -> 1, 2 -> Conjugate[a]|>}, Assumptions -> a > 0],
     Head[QECBosonicCode[{<|0 -> 1, 2 -> a|>, <|0 -> 1, 2 -> Conjugate[a]|>}]]},
    {$Failed, QECBosonicCode},
    {QECBosonicCode::dependent},
    TestID -> "QEC-Corrected-equal-Fock-words-refused"
]


(* ============================================================================
   Two samples at one rate are one larger sample
   ============================================================================ *)

VerificationTest[
    With[{point = ceScope["sampledPoint"], pooled = ceScope["pooledPoint"]},
        MapThread[
            With[{both = pooled[MapThread[point[#1/#2, #2] &, {#1, #2}]], one = point[Total[#1]/Total[#2], Total[#2]]},
                Max[Abs[{both["Value"] - one["Value"], both["Uncertainty"] - one["Uncertainty"]}]] < 10^-12] &,
            {{{0., 4.}, {0., 0.}, {1950., 410.}, {1000., 200.}}, {{1000, 1000}, {1000, 5000}, {20000, 4000}, {1000, 200}}}]],
    {True, True, True, True},
    TestID -> "QEC-Corrected-two-samples-pooled"
]


(* ============================================================================
   What a report says about the calculation
   ============================================================================ *)

(* A sampled threshold makes the matching again at every rate. *)
VerificationTest[
    SeedRandom[1];
    QECThreshold["Repetition"[{3, 5}], "BitFlip"[p], All, "Range" -> {2/10, 7/10}, "Points" -> 3, "Shots" -> 100, "Decoder" -> "Matching"]["Decision"]["Rates"],
    "Physical",
    TestID -> "QEC-Corrected-rates-of-a-sampled-matching-threshold"
]

(* One check ZZ: a reset, two gates and a measurement, whatever number of errors each can have. *)
VerificationTest[
    KeySort[QECDetectorModel[QECCode[{"ZZ"}], "Circuit"[1/100], 1]["LocationCounts"]],
    <|"Measurement" -> 1, "Reset" -> 1, "TwoQubit" -> 2|>,
    TestID -> "QEC-Corrected-locations-counted-once"
]


(* ============================================================================
   Stored answers
   ============================================================================ *)

(* Whether the checks of a cat state suffice: refused under a small limit, and answered after
   the limit is raised and the stored answers are cleared. *)
VerificationTest[
    Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];
    With[{check := ceScope["catFaultTolerantQ"][4, {{2, 3}}, 1, 1]},
        {Block[{$QECLimits = <|"Results" -> 1|>}, check], Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[]; check}],
    {Missing["TooLarge"], True},
    TestID -> "QEC-Corrected-cat-state-check-is-cleared"
]

(* Every function that stores its answers does so through the common store, and Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache knows it. *)
VerificationTest[
    With[{storing = Select[Names["Wolfram`QuantumFramework`QEC`*"] ~Join~ Names["Wolfram`QuantumFramework`QEC`*`*"],
            ToExpression[#, InputForm, Function[s, ! FreeQ[DownValues[s], ceScope["qecMemoKey"]] || ! FreeQ[DownValues[s], HoldPattern[s[___] = _]], HoldAll]] &]},
        {Length[storing] > 50, Complement[ToExpression[storing, InputForm, HoldForm], HoldForm /@ ceScope["$QECMemoisedFunctions"]]}],
    {True, {}},
    TestID -> "QEC-Corrected-every-stored-answer-is-cleared"
]
