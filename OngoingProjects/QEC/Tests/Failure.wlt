(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Failure.wlt

   The failure rate of a decision, against sums made in this file.

   A run gives results r and leaves a logical class c.  With w(r, c) the probability of a
   run that is kept, a decision d fails with

       F = sum of w(r, c) over c != d(r) and over all c where d gives no answer,
       A = sum of w(r, c),        rate = F / A ,

   and it leaves the logical error e with q(e) = sum_r w(r, d(r) + e).  Here w is found by
   listing everything that can happen: one outcome for every location, all combinations.
   Only public functions of the package are called.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

(* ---- the sums ---- *)

(* Each location is a list of {effect bits, probability}, the outcomes excluding each other;
   what is left of the probability is no effect.  The result is w, records by classes, of the
   runs in which the last nh bits are zero. *)
flWeights[locations_, {nd_, no_, nh_}] := With[
    {runs = Tuples[Prepend[#, {ConstantArray[0, nd + no + nh], 1 - Total[#[[All, 2]]]}] & /@ locations]},
    Partition[Lookup[
        GroupBy[Transpose[{Mod[Total[runs[[All, All, 1]], {2}], 2], Times @@@ runs[[All, All, 2]]}], First -> Last, Total],
        Join[#, ConstantArray[0, nh]] & /@ Tuples[{0, 1}, nd + no], 0], 2^no]];

(* d as a list over the records, -1 for no answer *)
flFailure[w_, d_] := Total[MapThread[If[#2 < 0, Total[#1], Total[Delete[#1, #2 + 1]]] &, {w, d}]];
flLeft[w_, d_] := Append[
    Table[Sum[If[d[[r]] < 0, 0, w[[r, BitXor[d[[r]], e] + 1]]], {r, Length[d]}], {e, 0, Length[First[w]] - 1}],
    Total[Pick[w, Negative[d]], 2]];
(* cycles that are corrected one by one: every combination of what each of them leaves *)
flCycles[w_, d_, cycles_] := With[{q = Most[flLeft[w, d]], none = Last[flLeft[w, d]]},
    With[{ends = Tuples[Range[0, Length[q] - 1], cycles]},
        Total[If[BitXor @@ # === 0, 0, Times @@ q[[# + 1]]] & /@ ends] + Total[Table[none Total[q]^(j - 1) Total[w, 2]^(cycles - j), {j, cycles}]]]];

(* ---- perfect checks ---- *)

flBits[s_] := With[{c = Characters[StringDelete[s, "-"]]}, Join[Boole[MemberQ[{"X", "Y"}, #]] & /@ c, Boole[MemberQ[{"Y", "Z"}, #]] & /@ c]];
flProduct[a_, b_] := Mod[a . RotateLeft[b, Length[b] / 2], 2];
(* the checks a Pauli string violates, and the logical operators it anticommutes with, X first *)
flLabel[c_, s_] := flProduct[flBits[s], flBits[#]] & /@ Join[c["Generators"], c["LogicalX"], c["LogicalZ"]];
flSingle[n_, q_, letter_] := StringJoin[ReplacePart[ConstantArray["I", n], q -> letter]];
flScored[k_, basis_] := Switch[basis, All, Range[2 k], "X", Range[k], "Z", Range[k + 1, 2 k]];
(* cycles with their own results, whose effects on the readout add up *)
flQubits[c_, ps_, basis_, cycles_ : 1] := With[{m = Length[c["Generators"]], n = c["Qubits"], k = c["LogicalQubits"]},
    {Catenate @ Table[
        With[{l = flLabel[c, flSingle[n, q, #1]]},
            {Join[Flatten[ReplacePart[ConstantArray[0, {cycles, m}], j -> l[[;; m]]]], l[[m + flScored[k, basis]]]], #2}] & @@@ Transpose[{{"X", "Y", "Z"}, ps}],
        {j, cycles}, {q, n}],
     {cycles m, Length[flScored[k, basis]], 0}}];
flPerfect[args__] := flWeights @@ flQubits[args];
(* a table of corrections as the readout each of them flips *)
flDecision[c_, table_, basis_] := With[{m = Length[c["Generators"]], k = c["LogicalQubits"]},
    Function[r, If[KeyExistsQ[table, r], FromDigits[flLabel[c, table[r]][[m + flScored[k, basis]]], 2], -1]] /@ Tuples[{0, 1}, m]];

flSameQ[x_, y_] := AllTrue[Flatten[{Together[x - y]}], # === 0 &];
flNear[digits_][x_, y_] := VectorQ[Flatten[{x, y}], NumericQ] && AllTrue[Abs[Flatten[{x}] - Flatten[{y}]] - 10^-digits Abs[Flatten[{y}]], NonPositive];

flCodes = QECCode /@ {"BitFlipCode", {"YZY", "XIX"}, {"XYI", "ZXY"}, {"XXXX", "ZZZZ"}, "5QubitCode"};
flBitFlip = First[flCodes];
flBiased = {2/27, 1/3, 7/27};
flNoise[ps_] := AssociationThread[{"X", "Y", "Z"}, ps];


(* ============================================================================
   Perfect checks: every readout, one to three cycles
   ============================================================================ *)

VerificationTest[
    Table[With[{d = QECDecoder[c]["Table"]},
        QECLogicalErrorRate[c, flNoise[flBiased], "Decoder" -> "MinimumWeight", "Basis" -> basis, "Rounds" -> cycles] ===
            With[{w = flPerfect[c, flBiased, basis]}, flCycles[w, flDecision[c, d, basis], cycles]]],
        {c, flCodes}, {basis, {All, "X", "Z"}}, {cycles, If[c["LogicalQubits"] > 1, 2, 3]}],
    Table[True, {c, flCodes}, {3}, {If[c["LogicalQubits"] > 1, 2, 3]}],
    TestID -> "QEC-Failure-lightest-error-is-the-sum-over-all-errors"
]

(* the most probable readout, found from the sum *)
VerificationTest[
    Table[With[{w = flPerfect[c, flBiased, basis]},
        QECLogicalErrorRate[c, flNoise[flBiased], "Basis" -> basis] === flFailure[w, First[Ordering[-#, 1]] - 1 & /@ w]],
        {c, flCodes}, {basis, {All, "X", "Z"}}],
    ConstantArray[True, {5, 3}],
    TestID -> "QEC-Failure-default-is-the-most-probable-readout"
]

(* The same at exact ties, at differences below machine arithmetic and at irrational rates.
   Two sums that agree to forty digits are equal, and the first class is taken. *)
flFirstBest[row_] := With[{v = N[row, 60]}, First[FirstPosition[v, x_ /; x > Max[v] (1 - 10^-40), {1}, {1}, Heads -> False]] - 1];

VerificationTest[
    Table[With[{w = flPerfect[c, ps, basis]}, {exact = flFailure[w, flFirstBest /@ w], found = QECLogicalErrorRate[c, Prepend[ps, 1 - Total[ps]], "Basis" -> basis]},
        If[FreeQ[ps, Power[_, _Rational]], found === exact, flNear[30][N[found, 50], N[exact, 50]]]],
        {ps, {{1/100, 1/500, 1/20}, {1/4, 1/4, 1/4}, {1/2, 0, 0}, {1/2 + 10^-20, 0, 0}, {1/(3 Sqrt[2]), 0, 0}}},
        {c, {flBitFlip, QECCode["5QubitCode"], QECCode[{"XIIX", "ZYYY"}]}}, {basis, {All, "X", "Z"}}],
    ConstantArray[True, {5, 3, 3}],
    TestID -> "QEC-Failure-default-at-ties-and-near-ties"
]

(* Seven and nine qubits, a symbolic rate: the errors are counted by record, class and number
   of qubits they touch, and the table is that of p = 1/1000. *)
flCounted[c_] := With[
    {n = c["Qubits"], errors = Tuples[{0, 1}, 2 c["Qubits"]]},
    {labels = Mod[errors . Transpose[RotateLeft[flBits[#], n] & /@ Join[c["Generators"], c["LogicalX"], c["LogicalZ"]]], 2],
     touched = Total[Unitize[errors[[All, ;; n]] + errors[[All, n + 1 ;;]]], {2}]},
    {counts = Counts[Transpose[{labels . (2^Reverse[Range[0, Length[First[labels]] - 1]]), touched}]]},
    Partition[Table[Table[Lookup[counts, Key[{key, j}], 0], {j, 0, n}], {key, 0, 2^Length[First[labels]] - 1}], 4^c["LogicalQubits"]] .
        Table[(p/3)^j (1 - p)^(n - j), {j, 0, n}]];

VerificationTest[
    With[{c = QECCode[#]}, {w = flCounted[c]}, {at = w /. p -> 1/1000},
        flSameQ[QECLogicalErrorRate[c, "Depolarizing"[p], "Decoder" -> {"MaximumLikelihood", 1/1000}], flFailure[w, First[Ordering[-#, 1]] - 1 & /@ at]]] & /@
        {"SteaneCode", "Surface"[3], "ShorCode"},
    {True, True, True},
    TestID -> "QEC-Failure-larger-codes-with-a-symbol"
]

(* the default looks at the results of both cycles together *)
VerificationTest[
    Table[With[{w = flPerfect[flBitFlip, flBiased, basis, 2]},
        QECLogicalErrorRate[flBitFlip, flNoise[flBiased], "Basis" -> basis, "Rounds" -> 2] === Total[w, 2] - Total[Max /@ w]],
        {basis, {All, "X", "Z"}}],
    {True, True, True},
    TestID -> "QEC-Failure-default-over-two-cycles"
]

VerificationTest[
    Table[flSameQ[
        QECLogicalErrorRate[c, flNoise[{p/9, p/2, p/3}], "Decoder" -> {"MaximumLikelihood", 1/10}, "Basis" -> basis, "Rounds" -> cycles],
        With[{w = flPerfect[c, {p/9, p/2, p/3}, basis]}, {at = w /. First[Solve[17 p/18 == 1/10, p]]},
            flCycles[w, First[Ordering[-#, 1]] - 1 & /@ at, cycles]]],
        {c, Take[flCodes, 3]}, {basis, {All, "X", "Z"}}, {cycles, 2}],
    ConstantArray[True, {3, 3, 2}],
    TestID -> "QEC-Failure-table-of-one-rate-kept-for-a-symbol"
]


(* ============================================================================
   Rare failures
   ============================================================================ *)

(* A majority vote among three bits fails with f = 3 p^2 - 2 p^3, and three cycles when an odd
   number of them fails. *)
VerificationTest[
    Table[flNear[If[Precision[x] === MachinePrecision, 14, 25]][
        QECLogicalErrorRate[flBitFlip, "BitFlip"[x], "Decoder" -> "MinimumWeight", "Rounds" -> cycles],
        With[{f = 3 #^2 - 2 #^3 &[10^-10]}, Expand[(1 - (1 - 2 f)^cycles) / 2]]],
        {x, {1.*^-10, 1.`30*^-10}}, {cycles, 3}],
    ConstantArray[True, {2, 3}],
    TestID -> "QEC-Failure-rare-failures-over-several-cycles"
]


(* ============================================================================
   Results without an answer
   ============================================================================ *)

(* a rule that corrects the first qubit, does nothing when no check fires, and does not know
   what to do otherwise *)
flPartial = QECDecoder[flBitFlip, Replace[{{0, 0} -> "III", {1, 0} -> "XII", _ -> Missing["NoAnswer"]}]];
flPartialTable = <|{0, 0} -> "III", {1, 0} -> "XII"|>;

VerificationTest[
    Table[QECLogicalErrorRate[flBitFlip, flNoise[flBiased], "Decoder" -> flPartial, "Basis" -> basis, "Rounds" -> cycles] ===
        flCycles[flPerfect[flBitFlip, flBiased, basis], flDecision[flBitFlip, flPartialTable, basis], cycles],
        {basis, {All, "X", "Z"}}, {cycles, 3}],
    ConstantArray[True, {3, 3}],
    TestID -> "QEC-Failure-no-answer-is-a-failure-for-good"
]


(* ============================================================================
   The logical error that is left
   ============================================================================ *)

(* the logical Pauli operators in the order of the classes they belong to *)
flPauliOrder[c_] := With[{k = c["LogicalQubits"]},
    StringJoin[Extract[{{"I", "X"}, {"Z", "Y"}}, # + 1] & /@ Transpose[Partition[#, k]]] & /@ Tuples[{0, 1}, 2 k]];

VerificationTest[
    Table[With[
        {got = c["LogicalPauliProbabilities", flNoise[ps], "Decoder" -> decoder],
         w = flPerfect[c, ps, All],
         d = If[decoder === flPartial, flPartialTable, QECDecoder[c]["Table"]]},
        flSameQ[Lookup[got, Append[flPauliOrder[c], "Undecoded"], 0], flLeft[w, flDecision[c, d, All]]] &&
            flSameQ[1 - got[StringRepeat["I", c["LogicalQubits"]]], QECLogicalErrorRate[c, flNoise[ps], "Decoder" -> decoder]]],
        {ps, {flBiased, {p/9, p/2, p/3}}}, {c, flCodes}, {decoder, If[c === flBitFlip, {"MinimumWeight", flPartial}, {"MinimumWeight"}]}],
    ConstantArray[Prepend[ConstantArray[{True}, 4], {True, True}], 2],
    TestID -> "QEC-Failure-probability-of-each-logical-error-left"
]

(* A SYMBOL IN THE RATES.  The probabilities of what is left are those of the most probable class at
   every value of the symbol, so a number may be put in before or after.  The values are inside
   the ranges and at every point where a range ends, where two classes are equally probable
   and the lowest one is taken. *)
flLeftBest[w_] := Most[flLeft[w, flFirstBest /@ w]];
flGot[c_, ps_] := Lookup[c["LogicalPauliProbabilities", flNoise[ps]], flPauliOrder[c]];
flEnds[f_] := DeleteDuplicates[Cases[f, (LessEqual | Less | Equal)[p, end_] :> end, {0, Infinity}]];
flEqual[x_, y_] := AllTrue[Flatten[{x - y}], RootReduce[#] === 0 &];

VerificationTest[
    Table[With[{got = flGot[c, ps], w = flPerfect[c, ps, All]},
        {values = Select[Join[{0, 1/1000, 1/7, 2/5, 13/25, 7/10, 9/10, 1}, flEnds[got]], With[{v = #}, AllTrue[Append[ps, 1 - Total[ps]] /. p -> v, NonNegative]] &]},
        {Length[values] > 1, AllTrue[values, flEqual[got /. p -> #, flLeftBest[w /. p -> #]] &]}],
        {ps, {{p, 0, 0}, {p/3, p/3, p/3}, {p/9, p/2, p/3}, {1/10, p, p/5}, {p^2, p/2, 1/20}}}, {c, flCodes}],
    ConstantArray[{True, True}, {5, 5}],
    TestID -> "QEC-Failure-logical-error-left-at-every-value-of-a-symbol"
]

(* three symbols, also where two or all of the classes are equally probable *)
VerificationTest[
    Table[With[{got = flGot[c, {x, y, z}], w = flPerfect[c, {x, y, z}, All]},
        AllTrue[Thread[{x, y, z} -> #] & /@ {{1/3000, 1/3000, 1/3000}, {1/50, 1/90, 1/40}, {1/2, 1/5, 1/9}, {1/4, 1/4, 1/4}, {1/2, 0, 0}, {0, 1/3, 1/3}, {1/10, 1/10, 7/10}},
            flEqual[got /. #, flLeftBest[w /. #]] &]],
        {c, {flBitFlip, flCodes[[2]], QECCode["5QubitCode"], QECCode[{"XIIX", "ZYYY"}]}}],
    {True, True, True, True},
    TestID -> "QEC-Failure-logical-error-left-with-three-symbols"
]

(* The probabilities add up to one, and what is not the identity is the default failure rate. *)
VerificationTest[
    Table[With[{q = c["LogicalPauliProbabilities", noise], rate = QECLogicalErrorRate[c, noise]},
        AllTrue[{1/1000, 1/3, 3/5, 9/10}, {Total[q], 1 - First[q]} == {1, rate} /. p -> # &]],
        {c, QECCode /@ {"5QubitCode", "SteaneCode", "Surface"[3]}}, {noise, {"Depolarizing"[p], <|"X" -> p/10, "Y" -> p/10, "Z" -> 4 p/5|>}}],
    ConstantArray[True, {3, 2}],
    TestID -> "QEC-Failure-logical-errors-and-the-default-rate"
]

(* Beyond p = 1/2 it is more probable that all three bits flipped than none, and the most
   probable class says so.  The channel is that of these probabilities. *)
VerificationTest[
    With[{q = flBitFlip["LogicalPauliProbabilities", "BitFlip"[p]], channel = flBitFlip["LogicalChannel", "BitFlip"[p]],
          state = Wolfram`QuantumFramework`QuantumState["0"]},
        {Expand[Simplify[q["X"], 0 < p < 1/2]], Expand[Simplify[q["X"], 1/2 < p < 1]], q["X"] /. p -> 1/2,
         Table[Simplify[Normal[channel[state]["DensityMatrix"]] /. p -> v] === Normal[flBitFlip["LogicalChannel", "BitFlip"[v]][state]["DensityMatrix"]], {v, {1/10, 1/2, 4/5}}]}],
    {3 p^2 - 2 p^3, 1 - 3 p^2 + 2 p^3, 1/2, {True, True, True}},
    TestID -> "QEC-Failure-majority-turns-over-at-one-half"
]

(* seven qubits with mostly Z errors: a number put in before gives the same as one put in after, also
   at p = 10/11, where two classes are equally probable *)
VerificationTest[
    With[{c = QECCode["SteaneCode"], noise = flNoise[{p/10, p/10, 4 p/5}]}, {q = c["LogicalPauliProbabilities", noise]},
        flSameQ[Values[q /. p -> #], Values[c["LogicalPauliProbabilities", noise /. p -> #]]] & /@ {1/1000, 1/2, 3/4, 9/10, 10/11, 19/20, 1}],
    ConstantArray[True, 7],
    TestID -> "QEC-Failure-logical-error-left-number-before-or-after"
]

(* Z errors with a probability that is negative above p = 1/4, except at one value of p where it
   touches zero: that value, a fraction or an irrational number, describes noise as well *)
VerificationTest[
    Table[With[{ps = {p, 0, (1/4 - p) f^2}, value = p -> Last[SolveValues[f == 0, p]]}, {w = flPerfect[flBitFlip, ps, All] /. value},
        {flEqual[QECLogicalErrorRate[flBitFlip, flNoise[ps]] /. value, flFailure[w, flFirstBest /@ w]],
         flEqual[flGot[flBitFlip, ps] /. value, flLeftBest[w]],
         flEqual[QECLogicalErrorRate[flBitFlip, flNoise[ps]] /. p -> 1/5, QECLogicalErrorRate[flBitFlip, flNoise[ps /. p -> 1/5]]]}],
        {f, {p - 3/4, p^2 - 1/2}}],
    ConstantArray[True, {2, 3}],
    TestID -> "QEC-Failure-a-value-of-the-symbol-by-itself"
]

(* one table, made at a named rate and kept, is one polynomial *)
VerificationTest[
    With[{q = flBitFlip["LogicalPauliProbabilities", "BitFlip"[p], "Decoder" -> {"MaximumLikelihood", 1/1000}]}, Expand[q["X"]]],
    3 p^2 - 2 p^3,
    TestID -> "QEC-Failure-logical-error-left-by-one-kept-table"
]


(* ============================================================================
   Wrong readings, and rejected runs
   ============================================================================ *)

(* Three bits that flip with probability x, two parities read once with a wrong reading of
   probability y, and a last readout without error.  The results are each reading, and its
   difference from the parity of the last readout; the readout scored is the third bit's. *)
flReading[x_, y_] := flWeights[Join[
    {{{1, 0, 0, 0, 0}, x}}, {{{1, 1, 0, 0, 0}, x}}, {{{0, 1, 0, 0, 1}, x}},
    {{{1, 0, 1, 0, 0}, y}}, {{{0, 1, 0, 1, 0}, y}}] // Map[List], {4, 1, 0}];

VerificationTest[
    {QECLogicalErrorRate[flBitFlip, {"BitFlip"[1/10], "MeasurementError" -> 1/7}, "Rounds" -> 1, "Basis" -> "Z"],
     Expand[QECLogicalErrorRate[flBitFlip, {"BitFlip"[p], "MeasurementError" -> 1/7}, "Rounds" -> 1, "Basis" -> "Z"] /. p -> 1/3]},
    1 - Total[Max /@ #] & /@ {flReading[1/10, 1/7], flReading[1/3, 1/7]},
    TestID -> "QEC-Failure-wrong-readings"
]

(* Two detectors, two readouts, one bit that rejects the run; the first location has three
   outcomes that exclude each other. *)
flLocations[x_] := {
    {{{1, 0, 0, 1, 0}, x/2}, {{0, 1, 1, 0, 1}, x/3}, {{1, 1, 0, 0, 0}, x/7}},
    {{{0, 1, 0, 1, 1}, x}}, {{{1, 0, 1, 0, 0}, x/4}}, {{{0, 0, 1, 1, 1}, x/5}}, {{{1, 1, 1, 0, 0}, 2 x/3}}};
flModel[locations_, {nd_, no_, nh_}] := With[{rows = Catenate[locations]},
    QECDetectorModel[<|
        "DetectorMatrix" -> rows[[All, 1, ;; nd]], "ObservableMatrix" -> rows[[All, 1, nd + 1 ;; nd + no]], "HeraldMatrix" -> rows[[All, 1, nd + no + 1 ;;]],
        "Probabilities" -> rows[[All, 2]], "Locations" -> Catenate[MapIndexed[ConstantArray[{"Fault", First[#2]}, Length[#1]] &, locations]],
        "Detectors" -> nd, "Observables" -> no, "Heralds" -> nh, "Rounds" -> 1, "Checks" -> nd|>]];
flTable[d_] := Association[MapIndexed[If[#1 < 0, Nothing, First[#2] - 1 -> #1] &, d]];

VerificationTest[
    With[{w = flWeights[flLocations[#], {2, 2, 1}], model = flModel[flLocations[#], {2, 2, 1}]},
        Table[flSameQ[Lookup[model["LogicalErrorRate", flTable[d], All], {"Failure", "Acceptance", "Rate"}],
            {flFailure[w, d], Total[w, 2], flFailure[w, d] / Total[w, 2]}], {d, {{0, 1, 2, 3}, {0, -1, 2, 1}, {-1, -1, -1, -1}}}]] & /@ {3/10, p},
    ConstantArray[True, {2, 3}],
    TestID -> "QEC-Failure-rejected-runs"
]

(* decimal rates are rounded once, at the end *)
VerificationTest[
    With[{w = flWeights[flLocations[10^-10], {2, 2, 1}], r = flModel[flLocations[1.*^-10], {2, 2, 1}]["LogicalErrorRate", flTable[{0, 1, 2, 3}], All]},
        flNear[14][Lookup[r, {"Failure", "Acceptance", "Rate"}], {flFailure[w, {0, 1, 2, 3}], Total[w, 2], flFailure[w, {0, 1, 2, 3}] / Total[w, 2]}]],
    True,
    TestID -> "QEC-Failure-rejected-runs-with-rare-faults"
]

(* where every run is rejected there is no rate *)
VerificationTest[
    Lookup[flModel[{{{{1, 0, 1}, 1}}, {{{0, 1, 0}, 1/3}}}, {1, 1, 1}]["LogicalErrorRate", <|0 -> 0, 1 -> 0|>, All], {"Rate", "Acceptance", "Failure"}],
    {Indeterminate, 0, 0},
    {QECLogicalErrorRate::noacceptance},
    TestID -> "QEC-Failure-no-run-is-kept"
]


(* ============================================================================
   No decision does better than the default
   ============================================================================ *)

(* every table for four results and four classes, with and without an answer *)
VerificationTest[
    With[{all = Tuples[Range[-1, 3], 4]}, Table[With[{failures = flFailure[#1, #2] & @@@ Thread[{w, all}, List, {2}]},
        {Length[failures], Min[failures] === model["LogicalErrorRate", All]["Failure"]}],
        {pair, {{flPerfect[flBitFlip, flBiased, All], flModel @@ flQubits[flBitFlip, flBiased, All]},
            {flWeights[flLocations[3/10], {2, 2, 1}], flModel[flLocations[3/10], {2, 2, 1}]}}},
        {w, {First[pair]}}, {model, {Last[pair]}}]],
    ConstantArray[{625, True}, {2, 1, 1}],
    TestID -> "QEC-Failure-no-table-fails-less-often-than-the-default"
]

(* the same at several values of a symbol *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[flBitFlip, flNoise[{p/9, p/2, p/3}]]}, Table[(rate /. p -> x) === 1 - Total[Max /@ (flPerfect[flBitFlip, {p/9, p/2, p/3}, All] /. p -> x)],
        {x, {1/1000, 1/10, 1/2, 9/10}}]],
    {True, True, True, True},
    TestID -> "QEC-Failure-default-is-best-at-every-value-of-a-symbol"
]


(* ============================================================================
   Seventy faults with seventy different rates
   ============================================================================ *)

(* Fault i flips the readout, every third one also rejects the run.  The number of faults of
   either kind that happen is even or odd with the probability that their parity gives. *)
flParity[ps_] := (1 - Times @@ (1 - 2 ps)) / 2;
flMany[rates_, nh_] := flModel[MapIndexed[{{If[nh === 0, {0, 1}, {0, 1, Boole[Divisible[First[#2], 3]]}], #1}} &, rates], {1, 1, nh}];

VerificationTest[
    With[{rates = 1/(2 Range[70] + 1)},
        {rejecting = rates[[3 ;; ;; 3]], others = Delete[rates, List /@ Range[3, 70, 3]]},
        {flMany[rates, 0]["LogicalErrorRate", <|0 -> 0, 1 -> 0|>] === flParity[rates],
         Lookup[flMany[rates, 1]["LogicalErrorRate", <|0 -> 0, 1 -> 0|>, All], {"Failure", "Acceptance"}] ===
            {(1 - flParity[rejecting]) flParity[others], 1 - flParity[rejecting]},
         flNear[14][flMany[N[rates], 0]["LogicalErrorRate", <|0 -> 0, 1 -> 0|>], flParity[rates]]}],
    {True, True, True},
    TestID -> "QEC-Failure-seventy-different-rates"
]


(* ============================================================================
   Drawn runs
   ============================================================================ *)

(* within five standard deviations of the exact rate *)
flWithin[found_, rate_, shots_] := Abs[found - rate] < 5 Sqrt[rate (1 - rate) / shots];

VerificationTest[
    BlockRandom[SeedRandom[20261227]; Table[flWithin[
        QECLogicalErrorRate[flBitFlip, flNoise[flBiased], 20000, "Decoder" -> decoder, "Basis" -> basis, "Rounds" -> cycles],
        flCycles[flPerfect[flBitFlip, flBiased, basis], flDecision[flBitFlip, If[decoder === flPartial, flPartialTable, QECDecoder[flBitFlip]["Table"]], basis], cycles], 20000],
        {decoder, {"MinimumWeight", flPartial}}, {basis, {All, "X", "Z"}}, {cycles, 2}]],
    ConstantArray[True, {2, 3, 2}],
    TestID -> "QEC-Failure-drawn-runs-with-perfect-checks"
]

VerificationTest[
    BlockRandom[SeedRandom[20261227];
        With[{w = flWeights[flLocations[3/10], {2, 2, 1}], r = flModel[flLocations[3/10], {2, 2, 1}]["LogicalErrorRate", 20000, All]},
            {flWithin[r["Acceptance"], Total[w, 2], 20000], flWithin[r["Rate"], 1 - Total[Max /@ w] / Total[w, 2], r["Accepted"]]}]],
    {True, True},
    TestID -> "QEC-Failure-drawn-runs-that-may-be-rejected"
]

(* The rate p + p^2 is a probability also for p from -(1 + Sqrt[5])/2 to -1, where p = -6/5 is the noise of
   p = 1/5: the formula for small p is not used there. *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[QECCode["SteaneCode"], "Circuit"[p + p^2], "Rounds" -> 1, "Basis" -> "Z"]},
        (rate /. p -> #) === QECLogicalErrorRate[QECCode["SteaneCode"], "Circuit"[# + #^2], "Rounds" -> 1, "Basis" -> "Z"] & /@ {-6/5, 1/5, 1/1000}],
    {True, True, True},
    TimeConstraint -> 100,
    TestID -> "QEC-Failure-negative-values-of-the-symbol"
]

(* The weights of the logical errors with three symbols, each record with its own conditions. *)
VerificationTest[
    With[{c = QECCode["Surface"[3]], noise = <|"X" -> #1, "Y" -> #2, "Z" -> #3|> &, v = {1/10, 1/50, 1/7}},
        {q = Values[c["LogicalPauliProbabilities", noise[x, y, z]]] /. Thread[{x, y, z} -> v]},
        {q === Values[c["LogicalPauliProbabilities", noise @@ v]], Total[q]}],
    {True, 1},
    TimeConstraint -> 60,
    TestID -> "QEC-Failure-logical-errors-with-three-symbols"
]
