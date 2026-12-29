(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECThreshold]

PackageScope[concatenationResources]
PackageScope[exactCrossingFrom]
PackageScope[midpoint]
PackageScope[sampledCrossing]


(* ============================================================================ *)
(* The threshold of a code family, as the crossing of its curves                *)
(* (Got26 sec. 17.3.5; Dennis, Kitaev, Landahl, Preskill 2002).                  *)
(*                                                                              *)
(* A threshold is a property of a FAMILY, not of a code: the noise rate below   *)
(* which a larger member of the family fails less often than a smaller one,     *)
(* so that growing the code drives the logical rate to zero.  Its signature is  *)
(* that the curves p_L(p) for d = 3, 5, 7, ... cross: below the crossing the    *)
(* largest code is lowest, above it highest.  QECPseudothreshold compares one   *)
(* code against no code; this compares the codes against each other.            *)
(*                                                                              *)
(* TWO ROUTES, chosen by what can be computed.                                  *)
(*  - Exact.  At code capacity, when every member is small enough for the exact *)
(*    rate, each curve is a polynomial and each crossing a root, found by Solve *)
(*    as in QECPseudothreshold.  The repetition code under bit flips crosses at  *)
(*    exactly 1/2, for every pair.                                              *)
(*  - Sampled.  Otherwise each curve is sampled on a grid of p.  The default    *)
(*    decision is the best one on both routes; codes too large for it need a    *)
(*    decision that is named, such as matching.  Each adjacent pair             *)
(*    gives a crossing where the larger code stops being better, provided the   *)
(*    samples support both sides of it: the two grid points around the change   *)
(*    are joined by a line in log p, and the root carries the binomial error of *)
(*    the four rates it came from, propagated by AroundReplace.  With the       *)
(*    default range the grid is first laid coarsely over a range typical of the *)
(*    noise level, then again, finely and with all the shots, around the change *)
(*    the largest pair showed.                                                  *)
(*                                                                              *)
(* On both routes the larger code has to be the better one at low noise.  On     *)
(* the exact route that is read immediately above zero noise; samples can only   *)
(* show it down to the lowest rate they reach.                                   *)
(*                                                                              *)
(* WHICH CROSSING IS "THE" THRESHOLD.  Pairwise crossings drift with size --     *)
(* the finite-size effect -- and approach the threshold as the sizes grow.  The *)
(* value reported is the crossing of the two largest members, which is the best *)
(* estimate the data holds; the others are kept in "Crossings" so the drift can *)
(* be seen rather than averaged away.  The error bar is statistical only.       *)
(*                                                                              *)
(* As with the pseudothreshold, All gives the report: a threshold belongs to     *)
(* a family, a noise model, a decoder and (below code capacity) an extraction    *)
(* and a number of rounds, and it carries all of them.                          *)
(*                                                                              *)
(* References: Got26 sec. 17.2.3, 17.3.5; Dennis, Kitaev, Landahl, Preskill,     *)
(* J. Math. Phys. 43, 4452 (2002); Wang, Harrington, Preskill, Ann. Phys. 303,   *)
(* 31 (2003).                                                                   *)
(* ============================================================================ *)

QECThreshold::usage = "QECThreshold[{code1, code2, ...}, noise] estimates the threshold of a family of codes under a noise model with one symbolic rate p: the rate at which the logical error curves of successive members cross.\nQECThreshold[\"Surface\"[{3, 5, 7}], noise] takes the family by name and sizes; \"Repetition\" and \"Toric\" work the same way.\nAt code capacity, when every member is small enough, the crossings are exact roots; otherwise each curve is sampled and the crossings carry error bars.\nThe result is the end of the range of rates, starting at zero, in which the larger of the two largest members fails less often: where their curves cross, or touch. It is Missing with the reason where there is no such range.\nThe decision is that of QECLogicalErrorRate, the most probable class unless \"Decoder\" names another; codes too large for it are refused until one is named, such as \"Decoder\" -> \"Matching\".\nQECThreshold[code, \"Method\" -> \"Concatenation\"] gives instead a rigorous lower bound on the threshold of concatenating the code's fault-tolerant protocol, from its extended rectangles (Got26 sec. 14.5, 14.7.4).\nQECThreshold[family, noise, All] and QECThreshold[code, All] give the report th: th[\"Value\"] is the threshold and th[\"Properties\"] lists the rest, among them the crossing of every pair, the curves, the caveats that apply and a plot; for a concatenation bound th[\"Resources\", p, eps] is what it costs to reach the failure probability eps at the rate p.";

QECThreshold::params = "The noise must carry exactly one symbolic rate; it depends on `1`.";
QECThreshold::codes = "A threshold needs at least two codes of one family; `1` were given.";
QECThreshold::oldform = "A family's sizes go inside its name: `1`, not `2`.";
QECThreshold::family = "`1` is not a family QECThreshold can size; use one of `2`, or give the codes themselves.";
QECThreshold::range = "\"Range\" must be Automatic or {pmin, pmax} with 0 < pmin < pmax < 1; got `1`.";
QECThreshold::domain = "The physical range `1` of `2` has no low end that can be found in closed form; write the rate so that the range is an interval starting where the noise vanishes.";
QECThreshold::nochannel = "The noise model is a physical channel at no value of `1`.";
QECThreshold::nonmonotone = "The noise stops growing at `1` = `2` and it cannot be shown that it stays below its value there further up the range; write the rate so that it grows from zero, or falls back without rising past that value.";
QECThreshold::ranges = "The failure rate of the best decision could not be written as one formula for each range of `1`, so the place where the curves meet is not known. Name the rate at which one table is made and kept, as in \"Decoder\" -> {\"MaximumLikelihood\", 1/1000}, or give a number of \"Shots\".";
QECThreshold::roots = "The points where the logical rates of sizes `1` cross between `2` = `3` and `4` cannot be found in closed form.";
QECThreshold::zeronoise = "The noise does not vanish at the low end p = `1` of its physical range; a threshold follows the noise up from zero, so write the rate so that it grows from zero as `2` increases.";
QECThreshold::grid = "The noise model is not a physical channel at `1` = `2` of the sweep; choose a range on which every rate is a probability.";

QECThreshold::counting = "\"Counting\" must be \"Malignant\" or \"BadSets\"; got `1`.";
QECThreshold::method = "Without a noise model QECThreshold computes the concatenation bound; \"Method\" must be \"Concatenation\", got `1`.";

Options[QECThreshold] = {
    "Method" -> "Concatenation", "Ancilla" -> "Verified", "Counting" -> "Malignant", "GateSet" -> "Clifford",
    "Shots" -> Automatic, "Range" -> Automatic, "Points" -> 7,
    "Decoder" -> Automatic, "DecoderReach" -> Automatic, "Rounds" -> Automatic, "Extraction" -> "BareAncilla"
};

$thresholdFamilies = {"Repetition", "Surface", "Toric"};

(* The default sample size, and the range a sampled scan starts from at each level:
   the thresholds known for these families sit well inside them. *)
$thresholdShots = 20000;
thresholdDefaultRange["CodeCapacity"] = {1/50, 3/10};
thresholdDefaultRange["Phenomenological"] = {1/200, 1/5};
thresholdDefaultRange["Circuit"] = {1/2000, 1/50};


(* ---- the members ---- *)

(* The family form knows each member's size, and that size is also the memory
   experiment's default number of rounds: the topological-memory convention, and
   it spares the distance search a d = 7 code cannot afford. *)
thresholdMembers[family_String[sizes : {__Integer}]] := If[
    MemberQ[$thresholdFamilies, family],
    With[{sorted = Sort[DeleteDuplicates[sizes]]},
        <|"Codes" -> (QECCode[family[#]] & /@ sorted), "Sizes" -> sorted, "Rounds" -> sorted,
          "Family" -> family|>
    ],
    qecMessageFailure[QECThreshold::family, family, $thresholdFamilies]
]

(* The old form, {family, sizes}, says where the sizes go now. *)
thresholdMembers[{family_String, sizes : {__Integer}}] := (
    qecMessageFailure[QECThreshold::oldform, ToString[family[sizes], InputForm], ToString[{family, sizes}, InputForm]]
)

(* Codes given directly are sized by their qubit count. *)
thresholdMembers[codes : {__QECCode}] := With[{order = Ordering[#["Qubits"] & /@ codes]},
    <|"Codes" -> codes[[order]], "Sizes" -> (#["Qubits"] & /@ codes[[order]]),
      "Rounds" -> ConstantArray[Automatic, Length[codes]], "Family" -> None|>
]

thresholdMembers[other_] := (qecMessageFailure[QECThreshold::codes, Length[Flatten[{other}]]])

noiseAt[n_Association, p_, value_] := noiseRecord[n /. p -> value]


(* ---- construction ---- *)

(* ---- concatenation: a rigorous lower bound ---- *)

(* THE OTHER MEANING OF THRESHOLD (Def 14.10): the rate below which concatenating
   a fault-tolerant protocol drives the failure to zero.  Level by level a bad
   exRec at level 1 behaves like a single fault at level 2 (level reduction,
   sec. 14.6), so if every exRec fails with probability at most eps(p) < p, each
   level squares the ratio.  The threshold of the protocol is therefore at least
   the fixed point of the worst exRec's bound, eps(p) = p -- eq. 14.63, which
   finds 3.6 x 10^-6 for the book's 7-qubit protocol from its CNOT exRec.

   This is a lower bound three ways over: the union bound counts every set of
   t + 1 locations as fatal, the adversary picks the worst error at each, and the
   protocol is one particular circuit.  It is reported as a bound, not as "the"
   threshold of the code. *)
$concatenationLocations = {"Preparation", "Measurement", "Wait", "H", "S", "CNOT"};

(* the universal set adds the pi/8 gate, done by magic-state injection *)
concatenationLocations["Clifford"] := $concatenationLocations
concatenationLocations["Universal"] := Append[$concatenationLocations, "T"]

QECThreshold::gateset = "\"GateSet\" must be \"Clifford\" or \"Universal\"; got `1`.";
QECThreshold::nocorrect = "The code `1` corrects no errors (t = 0): one fault already makes an extended rectangle bad, so concatenating it has no threshold.";

QECThreshold::distance = "The code `1` corrects `2` errors, but two faults can defeat this protocol's ancilla preparation, which is compared with at most one other copy, so an extended rectangle can fail at order p^2. Counting sets of `3` faults does not bound its failure, and no concatenation threshold follows.";

QECThreshold[code_QECCode, opts : OptionsPattern[]] := reportedValue[QECThreshold[code, All, opts]]

QECThreshold[code_QECCode, All, opts : OptionsPattern[]] := If[
    OptionValue["Method"] === "Concatenation",
    concatenationThresholdObject[code, opts],
    qecMessageFailure[QECThreshold::method, OptionValue["Method"]]
]

concatenationThresholdObject[code_QECCode, opts : OptionsPattern[QECThreshold]] := With[
    {mode = OptionValue[QECThreshold, {opts}, "Ancilla"], counting = OptionValue[QECThreshold, {opts}, "Counting"],
     gates = OptionValue[QECThreshold, {opts}, "GateSet"]},
    Which[
        ! choiceQ[{"Clifford", "Universal"}, gates], qecMessageFailure[QECThreshold::gateset, gates],
        ! choiceQ[{"Malignant", "BadSets"}, counting], qecMessageFailure[QECThreshold::counting, counting],
        True, With[
            {built = AssociationMap[Quiet[QECCircuit[code, "ExtendedRectangle"[#], "Ancilla" -> mode]] &, concatenationLocations[gates]]},
            {rects = DeleteCases[built, _ ? FailureQ]},
            Which[
                (* no location could be built: build the first again, unquieted, to say why *)
                rects === <||>, QECCircuit[code, "ExtendedRectangle"[First[concatenationLocations[gates]]], "Ancilla" -> mode],
                (* t = 0: eps(p) = p has no root in (0, 1) for any exRec *)
                First[rects]["Correctable"] === 0, qecMessageFailure[QECThreshold::nocorrect, code["Parameters"]],
                (* a gate set is a promise about which gates the protocol performs: a
                   location without a gadget leaves the protocol without that gate *)
                Length[rects] < Length[built], incompleteGateSet[gates, built],
                First[rects]["Correctable"] > 1,
                    qecMessageFailure[QECThreshold::distance, code["Parameters"], First[rects]["Correctable"], First[rects]["Correctable"] + 1],
                True, Replace[faultToleranceFailure[mode, rects], None :> concatenationObject[code, mode, counting, gates, rects]]
            ]
        ]
    ]
]

QECThreshold::incomplete = "The `1` gate set needs extended rectangles for `2`, but `3` could not be built for this code, so the protocol does not perform the gate set and has no threshold.";
QECThreshold::notft = "The protocol with \"Ancilla\" -> \"`1`\" is not fault tolerant: one fault can make the `2` extended rectangle fail (`3` malignant single location(s), the first at location `4`, `5`), so its failure probability is of order p and no concatenation threshold follows.";

(* A refusal that also carries its evidence, beside the message's own parameters. *)
SetAttributes[thresholdFailure, HoldFirst];
thresholdFailure[msg : MessageName[_, tag_String], params_List, data_Association] := (
    Message[msg, Sequence @@ params];
    Failure[tag, Join[<|"MessageTemplate" :> msg, "MessageParameters" -> params|>, data]]
)

incompleteGateSet[gates_String, built_Association] := With[{failed = Select[built, FailureQ]},
    thresholdFailure[QECThreshold::incomplete, {gates, Keys[built], Keys[failed]}, <|
        "GateSet" -> gates, "Required" -> Keys[built], "Built" -> Keys[Select[built, ! FailureQ[#] &]],
        "Missing" -> Keys[failed], "Diagnostics" -> failed|>]
]

(* The first Clifford exRec in which a single fault is malignant, as a failure that
   names it; None when there is none.  Checked before the counting is chosen, so the
   fall-back from malignant to bad-set counting cannot pass over it. *)
faultToleranceFailure[mode_, rects_Association] := With[
    {violated = Select[(#["FaultToleranceCheck"] &) /@ rects, #["Status"] === "Violated" &]},
    If[ violated === <||>,
        None,
        With[{ft = First[violated]},
            thresholdFailure[QECThreshold::notft,
                {mode, First[Keys[violated]], ft["MalignantSingles"], ft["Witness"]["Index"], ft["Witness"]["Type"]},
                <|"Ancilla" -> mode, "Violations" -> violated|>]
        ]
    ]
]

concatenationObject[code_QECCode, mode_, requested_String, gates_String, rects_Association] := With[
    (* the malignant count is only available for t = 1; otherwise the crude bound *)
    {counting = If[requested === "Malignant" && MissingQ[First[rects]["MalignantThresholdBound"]], "BadSets", requested]},
    (* an exRec the frame cannot search -- the pi/8 one -- falls back to bad sets,
       which is also how the book treats it *)
    {countedBy = Function[r, If[counting === "Malignant" && ! MissingQ[r["MalignantThresholdBound"]], "Malignant", "BadSets"]] /@ rects},
    {rows = AssociationThread[Keys[rects],
        MapThread[If[#2 === "Malignant", #1["MalignantThresholdBound"], #1["ThresholdBound"]] &, {Values[rects], Values[countedBy]}]]},
    {worst = First[Keys[TakeSmallestBy[rows, N, 1]]]},
    QECThreshold[<|
        "Value" -> rows[worst],
        "Method" -> "Concatenation",
        "Counting" -> counting,
        "GateSet" -> gates,
        "Worst" -> worst,
        "ExtendedRectangles" -> (Function[r, <|
            "LogicalGate" -> r["LogicalGate"],
            "Locations" -> r["Locations"], "PostSelections" -> r["Verifications"],
            "PreparationLocations" -> r["PreparationLocations"],
            "MalignantPairs" -> If[countedBy[r["Location"]] === "Malignant", r["MalignantPairs"], Missing["NotCounted"]],
            "Counting" -> countedBy[r["Location"]],
            "RectangleLocations" -> r["RectangleLocations"],
            "Bound" -> If[countedBy[r["Location"]] === "Malignant", r["MalignantProbabilityBound", \[FormalP]], r["BadProbabilityBound", \[FormalP]]],
            "FixedPoint" -> rows[r["Location"]]|>] /@ rects),
        "FaultTolerance" -> (#["FaultToleranceCheck"] &) /@ rects,
        "OpenAssumptions" -> Join[
            DeleteDuplicates @ Catenate[(#["FaultToleranceCheck"]["Obligations"] &) /@ Values[rects]],
            {If[ AllTrue[Values[rects], MatchQ[#["FaultToleranceCheck"], KeyValuePattern["Status" -> "NoMalignantSingles"] | KeyValuePattern["MalignantSingles" -> Missing["NonClifford"]]] &],
                "No single fault is malignant in any Clifford exRec of this circuit (checked), which is necessary for the concatenation theorem but not all of it: level reduction (Got26 sec. 14.6) is assumed for this circuit, not checked.",
                "Level reduction (Got26 sec. 14.6) is assumed for this circuit, not checked."]}],
        "Codes" -> {First[code]},
        "Sizes" -> None,
        "Family" -> "Concatenated",
        "Noise" -> None,
        "Parameter" -> \[FormalP],
        "Level" -> "Circuit",
        "Decoder" -> "Steane EC",
        "Ancilla" -> mode,
        "Shots" -> None, "Range" -> None, "Rounds" -> None, "Extraction" -> None,
        "Crossings" -> <||>, "Rates" -> <||>
    |>]
]

QECThreshold[_, f_ ? FailureQ, ___] := f

(* the value alone; with All, the report it comes from *)
QECThreshold[members_, spec_ ? noiseQ, opts : OptionsPattern[]] := reportedValue[QECThreshold[members, spec, All, opts]]

QECThreshold[members_, spec_ ? noiseQ, All, opts : OptionsPattern[]] := withNoise[spec, Function[n, With[
    {reach = OptionValue[QECThreshold, {opts}, "DecoderReach"], symbols = noiseVariables[n]},
    If[ ! reachValidQ[reach],
        reachFailure[reach],
        Replace[thresholdMembers[members], m_Association :> Which[
            Length[m["Codes"]] < 2, qecMessageFailure[QECThreshold::codes, Length[m["Codes"]]],
            Length[symbols] =!= 1, qecMessageFailure[QECThreshold::params, symbols],
            True, thresholdRoute[m, n, First[symbols], opts]
        ]]
    ]
]]]

(* The exact route when it can be taken, the sampled one otherwise. *)
thresholdRoute[m_Association, n_Association, p_, opts : OptionsPattern[QECThreshold]] := Module[
    {level = noiseLevel[n], shots = OptionValue[QECThreshold, {opts}, "Shots"], exactQ},

    exactQ = shots === Automatic && level === "CodeCapacity" && AllTrue[m["Codes"], codeCapacityTransformQ[First[#]] &];

    (* the decoder is the rate's own default on both routes: another one is taken only when
       it is named *)
    With[{decoder = OptionValue[QECThreshold, {opts}, "Decoder"]},
        If[ exactQ,
            exactThreshold[m, n, p, decoder, opts],
            sampledThreshold[m, n, p, level, Replace[shots, Automatic -> $thresholdShots], decoder, opts]
        ]
    ]
]


(* ---- the exact route ---- *)

(* Decimal rates are read as fractions, so that a point where the curves only touch is found
   as such, and the results are made decimal at the end. *)
exactThreshold[m_Association, n_Association, p_, decoder_, opts : OptionsPattern[QECThreshold]] /; decimalQ[n] := Replace[
    exactThreshold[m, exactNoise[n], p, decoder, opts],
    QECThreshold[d_Association] :> QECThreshold[Join[withDecimals[n, d, {"Value", "Crossings", "Rates"}],
        <|"Noise" -> n, "Decision" -> decisionOf[n, decoder, All, OptionValue[QECThreshold, {opts}, "Rounds"]]|>]]
]

exactThreshold[m_Association, n_Association, p_, decoder_, opts : OptionsPattern[QECThreshold]] := Module[
    {rates, lower},
    (* the crossings are sought upward from the rate at which the noise vanishes *)
    lower = zeroNoiseLowEnd[physicalDomain[n, 1, p], harmfulProbability[n["Probabilities"], All], p];
    Replace[lower, {
        Missing["NoPhysicalRange"] :> Message[QECThreshold::nochannel, p],
        Missing["UnsupportedDomain", lo_] :> Message[QECThreshold::zeronoise, lo, p],
        Missing["UnresolvedDomain", d_] :> Message[QECThreshold::domain, d, p]}];
    (* the first member whose rate is refused refuses the threshold *)
    rates = Catch[
        Replace[
            QECLogicalErrorRate[#, n, All, "Decoder" -> decoder,
                "DecoderReach" -> OptionValue[QECThreshold, {opts}, "DecoderReach"], "Rounds" -> OptionValue[QECThreshold, {opts}, "Rounds"]],
            {f_ ? FailureQ :> Throw[f, exactThreshold], report_ :> Together[report["Rate"]]}
        ] & /@ m["Codes"],
        exactThreshold
    ];
    Which[
        FailureQ[rates], rates,
        ! FreeQ[rates, Min], qecMessageFailure[QECThreshold::ranges, p],
        True, thresholdObject[m, n, p, <|
        "Method" -> "Exact",
        "Rates" -> AssociationThread[m["Sizes"], rates],
        Sequence @@ With[{found = MapThread[exactCrossing[#1[[1]], #1[[2]], n, p, lower, #2] &, {Partition[rates, 2, 1], Partition[m["Sizes"], 2, 1]}]},
            {"Crossings" -> AssociationThread[Partition[m["Sizes"], 2, 1], First /@ found], "Value" -> found[[-1, 2]]}],
        "Decision" -> decisionOf[n, decoder, All, OptionValue[QECThreshold, {opts}, "Rounds"]],
        "Decoder" -> Replace[decoder, Automatic -> "MaximumLikelihood"],
        "DecoderCalibration" -> decoderCalibration[decoder, "FixedAtReference"],
        "DecoderReference" -> If[decoderCalibration[decoder, "FixedAtReference"] === "FixedAtReference",
            decoderReferenceRules[n, decoder], None],
        "Shots" -> None,
        "Range" -> None,
        "Rounds" -> perfectCycles[m, OptionValue[QECThreshold, {opts}, "Rounds"]],
        "Extraction" -> None
    |>]]
]

(* The cycles of perfect checks of each member, when a number of them was asked for. *)
perfectCycles[_, Automatic] := None
perfectCycles[m_Association, rounds_] := ConstantArray[rounds, Length[m["Codes"]]]

(* HOW THE DECODER WAS FIXED.  Maximum likelihood with no rate named is the best table at
   every p.  Any other decoder that depends on the rates is built once on the exact route,
   at its reference point, and that one rule is scored at every p; the sampled route builds
   it again at every point of the sweep.  The two are different rules where the decoder's
   choice depends on p, so the result names which it used.  Minimum weight reads no rates. *)
decoderCalibration["MinimumWeight", _] := "NotApplicable"
decoderCalibration[spec_, _] /; decoderChoice[spec] === {"MaximumLikelihood", Automatic} := "Pointwise"
decoderCalibration[_, policy_String] := policy

(* The rates at which a decoder fixed at a reference point was built. *)
decoderReferenceRules[n_Association, {"MaximumLikelihood", ref_}] := referenceRules[n, ref]
decoderReferenceRules[n_Association, _] := noiseProbeRules[n]

(* {crossing, end of the range} of a pair.  Take the larger code's rate minus the smaller
   one's.  It has to be negative immediately above zero noise.  The larger code is then the
   better one from zero noise up to the first point where the difference is not negative:
   that point ends the range.  The crossing is the first change from negative to positive.
   The two are the same unless the curves touch before they cross, as they do at p = 1/2 for
   repetition codes under bit flips with the best decision.  A crossing without the
   advantage at low noise is not a threshold: there the larger code is already the worse one.

   Roots are sought on the piece of the physical domain that starts at its low end, which
   for "BitFlip"[p/Pi] reaches p = Pi, each root once.  Between neighbouring roots the
   difference keeps its sign, unless the rate jumps, so with the jumps counted among the
   places one point in each gap gives it, and the first gap gives
   the sign of the first nonzero term at low noise.  The piece also ends where the noise
   stops growing, as for "BitFlip"[Sin[p]^2] past p = Pi/2. *)
exactCrossing[_, _, _, _, lower_Missing, _] := {lower, lower}

exactCrossing[small_, large_, n_Association, p_, lower_, sizes_] := With[
    {diff = Together[large - small], domain = physicalDomain[n, 1, p]},
    {upper = If[TrueQ[Simplify[diff] == 0], Missing["IdenticalCurves"], risingEnd[harmfulProbability[n["Probabilities"], All], p, lower, componentUpperBound[domain, p, lower]]]},
    {roots = If[MissingQ[upper], upper, closedFormRoots[diff == 0 && domain && lower < p && If[upper === Infinity, True, p < upper], p, upper]]},
    Which[
        MatchQ[upper, Missing["NonMonotoneNoise", _]],
        Message[QECThreshold::nonmonotone, p, Last[upper]]; {upper, upper},
        upper === Missing["IdenticalCurves"],
        {upper, upper},
        MissingQ[roots],
        Message[QECThreshold::roots, sizes, p, lower, upper]; ConstantArray[Missing["UnresolvedCrossings"], 2],
        True,
        exactCrossingFrom[diff, p, lower, upper, orderedPoints[Join[roots, jumpPoints[diff, p, lower, upper]]]]
    ]
]

exactCrossingFrom[diff_, p_, lower_, upper_, sorted_List] := With[
    {marks = Join[{lower}, sorted, {If[upper === Infinity, 2 Max[N[Append[sorted, 1]]] + 1, upper]}]},
    {signs = differenceSign[diff, p, midpoint[##]] & @@@ Partition[marks, 2, 1]},
    {rise = FirstPosition[signs, 1, {None}, {1}, Heads -> False][[1]]},
    Which[
        MemberQ[If[rise === None, signs, Take[signs, rise]], None], ConstantArray[Missing["UnresolvedSigns"], 2],
        First[signs] === 1, ConstantArray[Missing["NoLowNoiseAdvantage"], 2],
        True, {
            If[rise === None, Missing["NoCrossing"], sorted[[rise - 1]]],
            (* the first place where the curves meet or change places *)
            FirstCase[Transpose[{sorted, Rest[signs]}], {v_, s_} /; s === 1 || PossibleZeroQ[diff /. p -> v] :> v, Missing["NoCrossing"]]}
    ]
]

(* 1 or -1, or None when the value is not larger than the rounding of its own terms, which
   can happen only when the noise was given with decimal coefficients. *)
differenceSign[diff_, p_, v_] := With[
    {num = Numerator[diff], den = Denominator[diff] /. p -> v},
    {terms = ((If[Head[#] === Plus, List @@ #, {#}] &[Expand[num]]) /. p -> v) / den},
    {value = Total[terms]},
    Which[
        Precision[num] === Infinity && Precision[den] === Infinity, Block[{$MaxExtraPrecision = 10^4}, Replace[Sign[value], Except[1 | -1] -> None]],
        Abs[value] > 10^-12 Total[Abs[terms]], Sign[value],
        True, None
    ]
]

(* The middle of two rational numbers, or a rational point within a thousandth of the gap
   from the middle of any other two. *)
midpoint[x : (_Integer | _Rational), y : (_Integer | _Rational)] := (x + y) / 2
midpoint[x_, y_] := With[{m = (x + y) / 2, tolerance = Abs[N[y - x, 20]] / 1000},
    If[ tolerance == 0,
        Rationalize[N[m, 40], 0],
        Rationalize[N[m, 20 + Max[0, Ceiling[Log10[Abs[N[m, 20]] / tolerance]]]], tolerance]
    ]
]


(* ---- the sampled route ---- *)

sampledThreshold[m_Association, n_Association, p_, level_String, shots_Integer, decoder_,
    opts : OptionsPattern[QECThreshold]] := With[
    {range = OptionValue[QECThreshold, {opts}, "Range"], points = OptionValue[QECThreshold, {opts}, "Points"]},
    Which[
        ! (range === Automatic || MatchQ[range, {lo_ ? NumericQ, hi_ ? NumericQ} /; 0 < lo < hi < 1]),
            qecMessageFailure[QECThreshold::range, range],
        (* every point of the sweep is checked before any shot is drawn; the automatic
           range's coarse pass and its fine pass both lie on this grid's span *)
        unphysicalGridPoint[n, p, thresholdGrid[Replace[range, Automatic :> thresholdDefaultRange[level]], points]] =!= None,
            qecMessageFailure[QECThreshold::grid, p,
                unphysicalGridPoint[n, p, thresholdGrid[Replace[range, Automatic :> thresholdDefaultRange[level]], points]]],
        True,
            Replace[sampledRange[m, n, p, level, range, points, shots, decoder, opts], {
                f_ ? FailureQ :> f,
                {r_, coarse_} :> sampledOver[m, n, p, level, r, coarse, points, shots, decoder, opts]}]
    ]
]

(* The first point of a sweep at which the model is not a physical channel, or None. *)
unphysicalGridPoint[n_Association, p_, grid_List] := SelectFirst[grid, ! TrueQ[physicalDomain[n, 1, p] /. p -> #] &, None]

(* The range of the fine pass, and the coarse pass as {grid, curves} or None.  With the
   default range, a coarse pass with a fifth of the shots finds where the largest pair
   changes order, and the fine pass is laid over it.  The coarse curves are kept: they
   reach further down, where the larger code's advantage has to show. *)
sampledRange[m_, n_, p_, level_, Automatic, points_, shots_, decoder_, opts___] := With[
    {grid = thresholdGrid[thresholdDefaultRange[level], points]},
    Replace[sampleCurves[m, n, p, grid, Max[1000, Quotient[shots, 5]], decoder, opts], {
        f_ ? FailureQ :> f,
        coarse_ :> {
            With[{k = changePoint[curveDifference[coarse[[-2]], coarse[[-1]]]]},
                If[0 < k < Length[grid], {grid[[Max[1, k - 1]]], grid[[Min[Length[grid], k + 2]]]}, thresholdDefaultRange[level]]],
            {grid, coarse}}}]
]
sampledRange[_, _, _, _, range_, ___] := {range, None}

(* The fine pass over the range, and the object. *)
sampledOver[m_, n_, p_, level_, range_, coarse_, points_, shots_, decoder_, opts___] := With[
    {grid = thresholdGrid[range, points], pairs = Partition[m["Sizes"], 2, 1]},
    Replace[sampleCurves[m, n, p, grid, shots, decoder, opts], {
        f_ ? FailureQ :> f,
        rates_ :> thresholdObject[m, n, p, <|
            "Method" -> "Sampled",
            "Rates" -> AssociationThread[m["Sizes"], Function[curve, Transpose[{grid, curve}]] /@ rates],
            "CoarseRates" -> If[coarse === None, None,
                AssociationThread[m["Sizes"], Function[curve, Transpose[{First[coarse], curve}]] /@ Last[coarse]]],
            Sequence @@ With[{found = MapThread[sampledCrossing, {pairSamples[grid, rates], If[coarse === None, ConstantArray[{}, Length[pairs]], pairSamples @@ coarse]}]},
                {"Crossings" -> AssociationThread[pairs, found[[All, 1]]], "Evidence" -> AssociationThread[pairs, found[[All, 2]]]}],
            "Decision" -> decisionOf[n, decoder, All, OptionValue[QECThreshold, {opts}, "Rounds"]],
            "Decoder" -> Replace[decoder, Automatic -> "MaximumLikelihood"],
            "DecoderCalibration" -> decoderCalibration[decoder, "Pointwise"],
            "DecoderReference" -> None,
            "Shots" -> shots,
            "Range" -> range,
            "Rounds" -> memberRounds[m, level, OptionValue[QECThreshold, {opts}, "Rounds"]],
            "Extraction" -> If[level === "CodeCapacity", None, OptionValue[QECThreshold, {opts}, "Extraction"]]
        |>]}]
]

(* Evenly spaced in log p: a threshold is a crossing of curves that are straight on
   log axes near it. *)
thresholdGrid[{lo_, hi_}, points_Integer] := N @ Exp[Subdivide[Log[lo], Log[hi], points - 1]]

(* One curve per member, each point an Around: the rate and its binomial standard
   error over the accepted shots.  A rate of 0 or 1 still gets the error of one
   event, not none. *)
sampleCurves[m_Association, n_Association, p_, grid_List, shots_Integer, decoder_, opts : OptionsPattern[QECThreshold]] :=
    Catch @ MapThread[
        Function[{code, rounds},
            With[{sampler = pointSampler[First[code], n, p, rounds, shots, decoder, opts]},
                curvePoint[sampler[#]] & /@ grid
            ]
        ],
        {m["Codes"], Replace[memberRounds[m, noiseLevel[n], OptionValue[QECThreshold, {opts}, "Rounds"]], None -> ConstantArray[None, Length[m["Codes"]]]]}
    ]

(* The rounds of each member: those asked for, or its size, or for a code given directly the
   larger of its distances against X and against Z errors, so that a repetition code of size d
   has d rounds either way.  A code that is not CSS has the rounds of its distance. *)
memberRounds[m_Association, "CodeCapacity", given_] := perfectCycles[m, given]
memberRounds[m_Association, _, Automatic] := MapThread[Replace[#1, Automatic :> thresholdRounds[First[#2]]] &, {m["Rounds"], m["Codes"]}]
memberRounds[m_Association, _, given_] := ConstantArray[given, Length[m["Codes"]]]
thresholdRounds[a_Association] := If[codeCSSQ[a] && codeLogicalQubits[a] > 0, Max[codeTypeDistances[a]], defaultRounds[a]]

curvePoint[report_Association /; NumericQ[report["Rate"]]] := With[{r = report["Rate"], k = report["Accepted"]},
    Around[r, Sqrt[Max[r (1 - r), 1 / k] / k]]
]
curvePoint[f_ ? FailureQ] := Throw[f]
curvePoint[_] := Throw[$Failed]

(* What one point of a curve costs.  At code capacity the rate is sampled directly.
   Below it, the detector model is built ONCE with p symbolic and each value is
   substituted into it: the faults and detectors do not depend on p, and building
   the model is nearly all of a point's time (13 of 15 seconds for the d = 5 surface
   code over five rounds). *)
pointSampler[a_Association, n_Association, p_, rounds_, shots_Integer, decoder_, opts : OptionsPattern[QECThreshold]] /;
        noiseLevel[n] === "CodeCapacity" :=
    Function[v, QECLogicalErrorRate[QECCode[a], noiseAt[n, p, v], shots, All,
        "Decoder" -> decoder, "DecoderReach" -> OptionValue[QECThreshold, {opts}, "DecoderReach"], "Rounds" -> OptionValue[QECThreshold, {opts}, "Rounds"]]]

pointSampler[a_Association, n_Association, p_, rounds_, shots_Integer, decoder_, opts : OptionsPattern[QECThreshold]] := With[
    {mode = OptionValue[QECThreshold, {opts}, "Extraction"]},
    Replace[memoryRefusal[a, n, rounds, mode, All], {
        f_ ? FailureQ :> Throw[f],
        None :> With[{dem = codeDetectorModel[a, n, rounds, mode]},
            Function[v, demSampledReport[dem /. p -> v, shots, decoder, OptionValue[QECThreshold, {opts}, "DecoderReach"]]]
        ]
    }]
]

(* A pair's curves as {p, rate of the smaller code, rate of the larger}, one per point. *)
pairSamples[grid_List, curves_List] := Transpose[{grid, ##}] & @@@ Partition[curves, 2, 1]

(* The points of both sweeps in order of p; a value of p that both sampled, up to the rounding
   of the two grids, is one point, its rates averaged with the weights of their errors. *)
mergedSamples[points_List] := Prepend[weightedMean /@ Transpose[#[[All, 2 ;; 3]]], #[[1, 1]]] & /@
    Split[SortBy[points, First], Abs[#2[[1]] - #1[[1]]] <= 10^-9 Abs[#1[[1]]] &]
weightedMean[{x_}] := x
weightedMean[xs_List] := With[{w = 1 / #["Uncertainty"]^2 & /@ xs},
    Around[w . (#["Value"] & /@ xs) / Total[w], 1 / Sqrt[Total[w]]]]

(* The larger code's rate minus the smaller one's, in standard errors, point by point. *)
curveDifference[small_List, large_List] := MapThread[
    (#2["Value"] - #1["Value"]) / Sqrt[#1["Uncertainty"]^2 + #2["Uncertainty"]^2] &, {small, large}]

(* The number k of points before the larger code stops being better: the split of the sweep
   that best separates negative differences, before it, from positive ones, after it.  All
   the points vote, so one that has the wrong sign by chance does not move it.  The
   difference is negative at point k and not at point k + 1. *)
changePoint[z_List] := First[Ordering[Table[Total[Take[z, k]] - Total[Drop[z, k]], {k, 0, Length[z]}], 1]] - 1

(* How many standard errors support a sign, from several independent points. *)
supportOfSign[{}] := 0
supportOfSign[z_List] := Total[z] / Sqrt[Length[z]]

(* The strongest support for a positive sign that any run of neighbouring points gives. *)
strongestRun[z_List] := Max[0, Table[supportOfSign[Take[z, {i, j}]], {i, Length[z]}, {j, i, Length[z]}]]

(* The strongest support that points give against the larger code being better up to the k-th
   point of all and worse after it.  A rate within the rounding of the grids is the same rate. *)
runsAgainst[_, _, {}] := 0
runsAgainst[all_List, k_Integer, unsorted_List] := With[
    {points = SortBy[unsorted, First]},
    {z = curveDifference[points[[All, 2]], points[[All, 3]]],
     before = If[k === 0, 0, Count[points[[All, 1]], u_ /; u <= all[[k, 1]] (1 + 2 10^-9)]]},
    Max[strongestRun[Take[z, before]], strongestRun[- Drop[z, before]]]
]

(* The support asked of each side of a crossing, in standard errors. *)
$thresholdSupport = 3;

(* {crossing, evidence} of one pair, from the points of both sweeps in order of p.  A
   crossing needs the larger code to be better before the change point and worse after it,
   each by the support above, with no point and no run of neighbouring points as strongly
   against, neither in the two sweeps together nor in one of them by itself: where both
   sampled the same rate, averaging them would hide that they disagree.  When the whole
   sweep is on one side, only that is reported: samples say nothing about the rates they
   did not reach.  Anything else is unresolved. *)
sampledCrossing[fine_List, coarse_List] := With[
    {all = mergedSamples[Join[coarse, fine]]},
    {z = curveDifference[all[[All, 2]], all[[All, 3]]]},
    {k = changePoint[z]},
    {before = - supportOfSign[Take[z, k]], after = supportOfSign[Drop[z, k]],
     against = Max[runsAgainst[all, k, all], runsAgainst[all, k, coarse], runsAgainst[all, k, fine]]},
    {
        Which[
            against >= $thresholdSupport, Missing["Unresolved"],
            k === Length[z] && before >= $thresholdSupport, Missing["AboveRange"],
            k === 0 && after >= $thresholdSupport, Missing["BelowRange"],
            before >= $thresholdSupport && after >= $thresholdSupport, interpolatedCrossing[all[[k]], all[[k + 1]]],
            True, Missing["Unresolved"]
        ],
        <|"Advantage" -> before, "Reversal" -> after, "Against" -> against|>
    }
]

(* Linear interpolation of the difference in log p between the two points around the change,
   with the four rates' errors propagated to the root. *)
interpolatedCrossing[lo_List, hi_List] := With[
    {x = AroundReplace[
        Log[lo[[1]]] + (Log[hi[[1]]] - Log[lo[[1]]]) dLo / (dLo - dHi),
        {dLo -> lo[[3]] - lo[[2]], dHi -> hi[[3]] - hi[[2]]}]},
    Around[Exp[x["Value"]], Exp[x["Value"]] x["Uncertainty"]]
]


(* ---- the object ---- *)

thresholdObject[m_Association, n_Association, p_, route_Association] := With[
    {crossings = route["Crossings"]},
    QECThreshold[Join[route, <|
        "Value" -> Lookup[route, "Value", Last[Values[crossings]]],
        "Sizes" -> m["Sizes"],
        "Family" -> m["Family"],
        "Codes" -> (First /@ m["Codes"]),
        "Noise" -> n,
        "Parameter" -> p,
        "Level" -> noiseLevel[n]
    |>]]
]

thresholdCaveats[d_Association] /; d["Method"] === "Concatenation" := {
    "This is a lower bound on the threshold of concatenating this one fault-tolerant protocol (Got26 Def 14.10), not an estimate of it, under adversarial noise at one rate p for every kind of location.",
    If[ d["Counting"] === "Malignant",
        "Pairs of locations are counted as fatal only if some Pauli errors on them make the exRec incorrect in an accepted run (Def 14.7); every triple is still counted as fatal (eq. 14.32).",
        "Every set of t + 1 locations of an exRec is counted as fatal (eq. 14.29); counting only the malignant ones raises the bound (the book: from 3.6 x 10^-6 to 2.7 x 10^-5 for its 7-qubit protocol)."
    ],
    "It comes from the worst extended rectangle, the " <> ToString[d["Worst"]] <> " one, through eps(p) = p (eq. 14.63).",
    "The protocol is this layer's circuit -- Steane EC with verified ancillas, transversal Clifford gates -- laid out by an ASAP schedule; the book's hand-laid circuit has fewer waits, and a different circuit has a different bound.",
    If[ d["GateSet"] === "Universal",
        "The pi/8 gate is done by magic-state injection (figs. 13.7, 14.8b, 14.9); its exRec contains non-Clifford gates, so the Pauli frame cannot search it for malignant sets and it is bounded by bad sets, as in the book. That bound assumes no single fault in it is malignant, which is not checked: see th[\"OpenAssumptions\"].",
        "Clifford gates only: \"GateSet\" -> \"Universal\" adds the pi/8 exRec, which makes the protocol universal and lowers the bound."
    ]
}

thresholdCaveats[d_Association] := {
    levelThresholdCaveat[d["Level"]],
    decoderThresholdCaveat[d["Decoder"], d["DecoderCalibration"]],
    methodThresholdCaveat[d["Method"]],
    valueThresholdCaveat[d["Value"]],
    touchingCaveat[d["Value"], Last[Values[d["Crossings"]]]],
    pairsThresholdCaveat[d["Crossings"]]
}

levelThresholdCaveat["CodeCapacity"] := "At code capacity the checks are measured perfectly, so this is the threshold of the code family and the decoder, not a fault-tolerance threshold; a circuit-level threshold is typically an order of magnitude lower."
levelThresholdCaveat[level_] := "It belongs to this extraction circuit and these numbers of rounds; at the " <> level <> " level both enter the rate."

decoderThresholdCaveat["MaximumLikelihood" | {"MaximumLikelihood", _}, "FixedAtReference"] := "The decoder is the maximum-likelihood one at the reference rates, th[\"DecoderReference\"], and that same rule is used at every rate. It is the best any decoder can do at the reference; at other rates another rule may do better, so the value is the crossing for this rule."
decoderThresholdCaveat["MaximumLikelihood", _] := "The decision at every rate is the most probable class given all the results, the best any decoder can do on this noise."
decoderThresholdCaveat[decoder_, _] := "It belongs to this decoder (" <> ToString[decoder] <> "); a better decoder has a higher threshold, maximum likelihood the highest."

methodThresholdCaveat["Sampled"] := "The crossings drift with size and approach the threshold from finite sizes; the value is the crossing of the two largest members, and its error bar is statistical only, not this finite-size bias."
methodThresholdCaveat[_] := "Any crossings are exact roots of exact rates; with sizes this small they can still differ from the large-size threshold."

valueThresholdCaveat[Missing["AboveRange"]] := "Over the rates sampled the larger code of the largest pair is the better one, and it was not seen to become worse. A crossing, if there is one, lies above the range. Samples do not show a rate where the two curves only touch, as those of the repetition code do at 1/2 with the best decision."
valueThresholdCaveat[Missing["BelowRange"]] := "Over the rates sampled the larger code of the largest pair is the worse one, and it was not seen to be better. Either the crossing lies below the range or the family has none; samples cannot tell which."
valueThresholdCaveat[Missing["Unresolved"]] := "The samples do not establish both that the larger code of the largest pair is better at low noise and that it becomes worse: see th[\"Evidence\"], in standard errors. Use more shots or another range."
valueThresholdCaveat[Missing["NoLowNoiseAdvantage"]] := "The larger code of the largest pair fails more often immediately above zero noise, so these sizes show no threshold, whatever crossings the curves have at higher noise."
valueThresholdCaveat[Missing["NoCrossing"]] := "The larger code of the largest pair is never worse in the physical range, so its curves have no crossing."
valueThresholdCaveat[Missing["IdenticalCurves"]] := "The two largest members have the same logical rate at every noise rate, so there is no crossing."
valueThresholdCaveat[Missing["UnresolvedSigns"]] := "The sign of the difference between the two largest members could not be read from decimal coefficients; write the noise with exact numbers."
valueThresholdCaveat[_] := Nothing

(* Said when the range ends where the two curves only touch. *)
touchingCaveat[value_ ? NumericQ, crossing_] /; crossing =!= value := "At the value the curves of the two largest members touch without crossing: the larger code is the better one below it, and is not worse just above it."
touchingCaveat[_, _] := Nothing

(* Said when some pairs of sizes cross and others do not. *)
pairsThresholdCaveat[crossings_Association] := With[{absent = Keys[Select[crossings, MissingQ]]},
    If[ 0 < Length[absent] < Length[crossings],
        "No crossing was found for the sizes " <> StringRiffle[ToString /@ absent, ", "] <> ", while the other pairs cross: see th[\"Crossings\"].",
        Nothing]
]


(* ---- properties ---- *)

$thresholdProperties = {
    "Value", "Crossings", "Decision", "Evidence", "Rates", "CoarseRates", "Sizes", "Family", "Codes", "Noise", "Parameter", "Level", "Method",
    "Decoder", "DecoderCalibration", "DecoderReference", "Shots", "Range", "Rounds", "Extraction", "Worst", "ExtendedRectangles", "Counting", "GateSet", "Resources",
    "FaultTolerance", "OpenAssumptions",
    "Caveats", "Plot", "Properties"
};

QECThreshold[_Association]["Properties"] := $thresholdProperties

QECThreshold[d_Association][prop : "Value" | "Crossings" | "Decision" | "Evidence" | "Rates" | "CoarseRates" | "Sizes" | "Family" | "Parameter" | "Level" |
    "Method" | "Decoder" | "DecoderCalibration" | "DecoderReference" | "Shots" | "Range" | "Rounds" | "Extraction" | "Worst" | "ExtendedRectangles" | "Counting" | "GateSet" |
    "FaultTolerance" | "OpenAssumptions"] :=
    Lookup[d, prop, Missing["NotApplicable"]]
QECThreshold[d_Association]["Codes"] := QECCode /@ d["Codes"]
QECThreshold[d_Association]["Noise"] := If[AssociationQ[d["Noise"]], noiseDescription[d["Noise"]], Missing["NotApplicable"]]
QECThreshold[d_Association]["Caveats"] := thresholdCaveats[d]

(* The curves on log axes, the threshold marked by a dashed line. *)
(* WHAT IT COSTS (sec. 14.7.5).  At rate p below the threshold, l levels of
   concatenation fail per location with probability at most p_T (p / p_T)^(2^l), so a
   circuit of up to eps / that many locations fails with probability at most eps;
   and every level multiplies the size by the largest rectangle B -- the
   rectangle, not the exRec, because FT(C) is cut into rectangles without overlap.
   Table 14.1 is this with the book's B = 492 and p_T = 2.7 x 10^-5. *)
concatenationResources[pT_, B_Integer, p_, eps_, levels_Integer] := Table[
    <|"Levels" -> l, "MaxLocations" -> eps / (pT (p / pT)^(2^l)), "Overhead" -> B^l|>,
    {l, 0, levels}
]

QECThreshold[d_Association]["Resources", p_ ? NumericQ, eps_ ? NumericQ, levels_Integer : 5] /; d["Method"] === "Concatenation" :=
    Dataset @ concatenationResources[N[d["Value"]],
        Max[#["RectangleLocations"] & /@ Values[d["ExtendedRectangles"]]], p, eps, levels]

(* The concatenation bound: each exRec's eps(p) against p, the fixed point of the
   worst marked. *)
QECThreshold[d_Association]["Plot", opts___] /; d["Method"] === "Concatenation" := With[
    {bounds = #["Bound"] & /@ d["ExtendedRectangles"], v = N[d["Value"]]},
    LogLogPlot[Evaluate[Append[Values[bounds], \[FormalP]]], {\[FormalP], v / 100, 3 v}, opts,
        PlotLegends -> Append[Keys[bounds], "p"],
        PlotStyle -> Append[Table[Automatic, Length[bounds]], Directive[Dashed, Gray]],
        AxesLabel -> {"p", "exRec failure bound"},
        Epilog -> {PointSize[Medium], Point[Log[{v, v}]]}, ImageSize -> 380]
]

QECThreshold[d_Association]["Plot", opts___] := With[
    {label = If[d["Family"] === None, "n = ", "d = "]},
    thresholdPlot[d["Method"], d, label <> ToString[#] & /@ d["Sizes"], thresholdMark[d["Value"]], opts]
]

thresholdPlot["Exact", d_, legends_, mark_, opts___] :=
    LogLogPlot[Evaluate[Values[d["Rates"]] /. d["Parameter"] -> \[FormalP]], {\[FormalP], 1/100, 1/2}, opts,
        PlotLegends -> legends,
        AxesLabel -> {"p", "logical error rate"}, Epilog -> mark, ImageSize -> 380]
thresholdPlot[_, d_, legends_, mark_, opts___] :=
    ListLogLogPlot[Values[d["Rates"]], opts,
        Joined -> True, PlotMarkers -> Automatic,
        PlotLegends -> legends,
        AxesLabel -> {"p", "logical error rate"}, Epilog -> mark, ImageSize -> 380]

(* the threshold as a dashed vertical line, or nothing when there is none *)
thresholdMark[_Missing] := {}
thresholdMark[v_Around] := thresholdMark[v["Value"]]
thresholdMark[v_] := {Dashed, Gray, InfiniteLine[{{Log[N[v]], 0}, {Log[N[v]], 1}}]}



(* ---- formatting ---- *)

QECThreshold /: MakeBoxes[obj : QECThreshold[d_Association] /; KeyExistsQ[d, "Value"], form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECThreshold,
        obj,
        None,
        {
            BoxForm`SummaryItem[{"Threshold: ", Replace[d["Value"], r : Except[_Around | _Missing] :> N[r]]}],
            BoxForm`SummaryItem[{If[d["Family"] === None, "Sizes (qubits): ", d["Family"] <> ": "], d["Sizes"]}],
            BoxForm`SummaryItem[{"Level: ", d["Level"]}]
        },
        {
            BoxForm`SummaryItem[{"Method: ", d["Method"]}],
            BoxForm`SummaryItem[{"Decoder: ", d["Decoder"]}],
            BoxForm`SummaryItem[{"Shots per point: ", d["Shots"]}]
        },
        form,
        "Interpretable" -> False
    ]
