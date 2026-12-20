(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECPseudothreshold]

PackageScope[crossingDirections]
PackageScope[pseudothresholdValue]
PackageScope[lowNoiseRatio]
PackageScope[physicalDomain]


(* ============================================================================ *)
(* The pseudothreshold, honestly (Got26 sec. 14.7.6).                           *)
(*                                                                              *)
(* The rate machinery returns an exact expression in the noise parameter, so    *)
(* the point where one level of encoding stops helping -- the logical rate      *)
(* rising through the unencoded error probability -- is a root of a polynomial. *)
(* At code capacity that probability is 1 - p_I^k, not the parameter p.  It is   *)
(* found by Solve, exactly, as a Root object: no sampling, no fit, the same     *)
(* number on every run, to any precision N is asked for.                        *)
(*                                                                              *)
(* WHAT THE NUMBER IS NOT is the reason this is an object and not a number.     *)
(* Sec. 14.7.6 is emphatic, and its own example is the warning: the 7-qubit     *)
(* code's CNOT pseudothreshold, 2.88 x 10^-5, lies OUTSIDE the true threshold   *)
(* surface, because one rate goes down from level 0 to level 1 while another    *)
(* goes up.  A pseudothreshold compares one level of encoding against none, at  *)
(* one point of noise space, for one decoder, one gadget set and one experiment *)
(* length.  So the result carries every one of those -- the code, the noise     *)
(* model, the decoder, the rounds and the extraction -- together with the       *)
(* polynomial it came from and the caveats that apply to this particular case.  *)
(* There is no path that hands back a bare number.                              *)
(*                                                                              *)
(* A THRESHOLD SURFACE, in this layer's terms, is the same question asked along *)
(* rays: give the noise as a direction with one free parameter                  *)
(* (QECNoiseModel["Circuit"[<|"TwoQubit" -> p, "OneQubit" -> c p|>]]) and map    *)
(* over c.  Each ray is one root.  It is a pseudothreshold surface -- one level *)
(* against none -- and is reported as one.                                      *)
(*                                                                              *)
(* References: Got26 sec. 14.7.6 (threshold surfaces, eqs. 14.64-14.68).         *)
(* ============================================================================ *)

QECPseudothreshold::usage = "QECPseudothreshold[code, noise] gives the pseudothreshold of the code under a noise model with one symbolic rate p: the rate below which one level of encoding beats no encoding, found exactly as the first value of p at which the logical rate rises through the unencoded error probability (1 - p_I^k at code capacity, the parameter p itself at circuit level), on the values of p where the noise is a physical channel.\nThe result is an object carrying the value together with the code, noise, decoder, rounds, extraction, the logical-error polynomial and the caveats that apply; ps[\"Value\"] is the exact crossing and ps[\"Properties\"] lists the rest.\nThe options are those of QECLogicalErrorRate.";

QECPseudothreshold::params = "The noise must carry exactly one symbolic rate; the logical error rate depends on `1`.";
QECPseudothreshold::rate = "The logical error rate could not be computed exactly for this code and noise.";

Options[QECPseudothreshold] = Options[QECLogicalErrorRate];


(* ---- construction ---- *)

QECPseudothreshold[code_QECCode, qc_Wolfram`QuantumFramework`QuantumChannel, opts : OptionsPattern[]] :=
    Replace[QECNoiseModel[qc], {noise_QECNoiseModel :> QECPseudothreshold[code, noise, opts], f_ ? FailureQ :> f, _ -> $Failed}]

QECPseudothreshold[code : QECCode[a_Association], noise : QECNoiseModel[n_Association], opts : OptionsPattern[]] := Replace[
    QECLogicalErrorRate[code, noise, All, opts],
    {report_Association :> pseudothresholdFrom[a, n, report, opts], _ :> qecMessageFailure[QECPseudothreshold::rate]}
]

(* The rate must depend on exactly one symbolic rate, the p it is compared against. *)
pseudothresholdFrom[a_Association, n_Association, report_Association, opts___] := With[
    {rate = Together[report["Rate"]]},
    {params = freeSymbols[rate]},
    If[ Length[params] =!= 1,
        qecMessageFailure[QECPseudothreshold::params, params],
        pseudothresholdOf[a, n, report, rate, First[params], opts]
    ]
]

pseudothresholdOf[a_Association, n_Association, report_Association, rate_, p_, opts___] := With[
    {ref = referenceRate[a, n], level = noiseLevel[n]},
    {domain = physicalDomain[n, report["Acceptance"], p]},
    {upper = domainUpperBound[domain, p]},
    {roots = crossings[rate, ref, p, domain, upper]},
    {directions = crossingDirections[rate - ref, p, roots, upper],
     slope = lowNoiseRatio[rate, ref, p]},
    {value = pseudothresholdValue[slope, roots, directions]},
    QECPseudothreshold[<|
        "Value" -> value,
        "Crossings" -> roots,
        "CrossingDirections" -> directions,
        "LowNoiseRatio" -> slope,
        "Parameter" -> p,
        "Reference" -> ref,
        "ReferenceKind" -> referenceKind[level],
        "PhysicalErrorRate" -> If[MissingQ[value], value, ref /. p -> value],
        "Domain" -> domain,
        "LogicalErrorRate" -> rate,
        "Acceptance" -> report["Acceptance"],
        "Code" -> a,
        "Noise" -> n,
        "Level" -> level,
        "Decoder" -> OptionValue[QECLogicalErrorRate, {opts}, "Decoder"],
        "Rounds" -> If[level === "CodeCapacity", None, Replace[OptionValue[QECLogicalErrorRate, {opts}, "Rounds"], Automatic :> defaultRounds[a]]],
        "Extraction" -> If[level === "CodeCapacity", None, OptionValue[QECLogicalErrorRate, {opts}, "Extraction"]],
        "PostSelectedQ" -> ! TrueQ[report["Acceptance"] === 1]
    |>]
]

(* What the encoded rate is compared against.  At code capacity the rate counts every
   nontrivial logical class, so its unencoded counterpart is the probability that at
   least one of k bare qubits suffers a non-identity Pauli, 1 - p_I^k; for k = 1 this
   is the total error probability of the single-qubit channel, which equals the
   parameter only for channels such as "Depolarizing"[p] or "BitFlip"[p].  With
   readout noise there is no single unencoded error probability, so the comparison
   is with the data qubits' error probability, 1 - p_I, and labelled as such: the
   rate of a named channel, p/E for <|"X" -> p/E|>, 2 p for <|"X" -> p, "Z" -> p|>.
   A circuit is compared with the rate its locations share,
   2 p for "Circuit"[2 p], and is labelled as such; locations set to different rates
   share none, and the comparison falls back to the first free symbol. *)
referenceRate[a_Association, n_Association] /; noiseLevel[n] === "CodeCapacity" :=
    Together[1 - First[n["Probabilities"]] ^ codeLogicalQubits[a]]
referenceRate[_Association, n_Association] /; noiseLevel[n] === "Circuit" :=
    Replace[DeleteDuplicates[DeleteCases[Values[n["Rates"]], 0]], {{r_} :> r, _ :> First[n["Parameters"]]}]
referenceRate[_Association, n_Association] := Together[1 - First[n["Probabilities"]]]

referenceKind["CodeCapacity"] := "UnencodedErrorProbability"
referenceKind["Phenomenological"] := "DataErrorProbability"
referenceKind[_] := "Parameter"

(* The values of p at which the model is a physical channel: every probability and
   rate it carries lies in [0, 1], p > 0, and a post-selected experiment still
   accepts something. *)
physicalDomain[n_Association, acceptance_, p_] := With[
    {probs = Select[Flatten[{Lookup[n, "Probabilities", {}], Lookup[n, "MeasurementError", 0], Values[Lookup[n, "Rates", <||>]]}], ! FreeQ[#, p] &]},
    Simplify[p > 0 && And @@ (0 <= # <= 1 & /@ probs) && If[FreeQ[acceptance, p], True, acceptance > 0]]
]

domainUpperBound[domain_, p_] := Replace[Quiet[MaxValue[{p, domain}, p]], Except[_ ? NumericQ] -> Infinity]

(* Where the logical rate meets the reference inside the physical domain, in
   increasing order.  A meeting at the end of the domain has no far side, so the
   advantage cannot change there and it is not a crossing. *)
crossings[rate_, ref_, p_, domain_, upper_] := With[{roots = p /. Solve[rate == ref && domain, p, Reals]},
    If[! FreeQ[roots, p], {}, SortBy[Select[roots, ! PossibleZeroQ[# - upper] &], N]]
]

(* The sign of rate - ref on each side of each root decides what the root is: from
   below to above is where encoding stops helping, the reverse is where it starts,
   and a root with the same sign on both sides is a tangency that changes nothing.
   The sign is read at exact rational points strictly between neighbouring roots. *)
crossingDirections[_, _, {}, _] := {}
crossingDirections[diff_, p_, roots_List, upper_] := With[
    {marks = Join[{0}, roots, {If[upper === Infinity, 2 Max[N[roots]] + 1, upper]}]},
    {signs = Sign[diff /. p -> between[#1, #2]] & @@@ Partition[marks, 2, 1]},
    MapThread[directionOf, {Most[signs], Rest[signs]}]
]

between[x_, y_] := Rationalize[N[(x + y) / 2, 40], 10^-30]

directionOf[-1, 1] := "LossOfAdvantage"
directionOf[1, -1] := "GainOfAdvantage"
directionOf[_, _] := "Tangency"

(* The ratio of the logical rate to the reference as p -> 0.  A reference that is
   identically zero, or a ratio with no limit, is reported rather than compared. *)
lowNoiseRatio[rate_, ref_, p_] := Which[
    PossibleZeroQ[ref], Missing["ReferenceVanishes"],
    (* a ratio that diverges means the encoded rate is of lower order than the
       reference: encoding hurts, and the ratio is reported as Infinity *)
    True, Replace[Quiet @ Limit[rate / ref, p -> 0, Direction -> "FromAbove"], {
        _DirectedInfinity -> Infinity,
        r : Except[_ ? NumericQ] :> Missing["LowNoiseRatioUndefined", r]}]
]

(* A pseudothreshold is where encoding STOPS helping, so it only exists if encoding
   helps at low noise: rate / reference -> slope < 1 as p -> 0.  A code whose rate
   starts above the reference -- the bare-ancilla hook error does this -- may still
   cross it further up, but that crossing is where encoding starts to help, the
   opposite statement, and it is reported under "Crossings", not as the value. *)
pseudothresholdValue[slope_Missing, _, _] := slope
pseudothresholdValue[slope_, roots_List, directions_List] := Which[
    ! TrueQ[slope < 1], Missing["EncodingDoesNotHelp"],
    True, Replace[FirstPosition[directions, "LossOfAdvantage"], {{i_} :> roots[[i]], _ -> Missing["NoCrossing"]}]
]


(* ---- what the number does and does not mean ---- *)

pseudothresholdCaveats[d_Association] := {
    "A pseudothreshold is not a threshold: it compares one level of encoding against none, at one point of the noise space, and can lie outside the true threshold surface (Got26 sec. 14.7.6).",
    "It belongs to " <> caveatScope[d["Level"]] <> "; change any of them and the number changes.",
    levelCaveat[d["Level"], d["Rounds"]],
    postSelectionCaveat[d["PostSelectedQ"]],
    referenceCaveat[d["ReferenceKind"], d["Reference"]],
    valueCaveat[d["Value"], d["LowNoiseRatio"]]
}

caveatScope["CodeCapacity"] := "this code, this noise model and this decoder"
caveatScope[_] := "this code, this noise model, this decoder, this extraction and this number of rounds"

levelCaveat["CodeCapacity", _] := Nothing
levelCaveat[level_String, rounds_] := "At the " <> level <> " level the comparison sets the logical failure of a whole memory experiment of " <>
    ToString[rounds] <> " round(s) against one physical rate p."

postSelectionCaveat[True] := "The logical rate is conditional on the heralds accepting; the acceptance is in ps[\"Acceptance\"] and is part of the cost."
postSelectionCaveat[_] := Nothing

referenceCaveat["UnencodedErrorProbability", ref_] := "The encoded rate is compared with the probability that an unencoded qubit suffers any error, " <>
    ToString[ref, InputForm] <> ", on the values of the parameter where the noise is a physical channel; ps[\"PhysicalErrorRate\"] is that probability at the crossing."
referenceCaveat["DataErrorProbability", ref_] := "The encoded rate is compared with the probability that a data qubit suffers any error, " <>
    ToString[ref, InputForm] <> ", by convention: with readout noise there is no single unencoded error probability to compare with."
referenceCaveat[_, ref_] := "The encoded rate is compared with the noise parameter " <> ToString[ref, InputForm] <>
    " itself, by convention: a circuit has no single unencoded error probability to compare with."

valueCaveat[Missing["EncodingDoesNotHelp"], Infinity] := "As p -> 0 the logical rate is of lower order in p than the reference, so the encoding does not help at low noise and there is no pseudothreshold; any crossing in ps[\"Crossings\"] is where it starts to help, not where it stops."
valueCaveat[Missing["EncodingDoesNotHelp"], slope_] := "As p -> 0 the logical rate is " <> ToString[slope, InputForm] <>
    " times the reference to leading order, so the encoding does not help at low noise and there is no pseudothreshold; any crossing in ps[\"Crossings\"] is where it starts to help, not where it stops."
valueCaveat[Missing["NoCrossing"], _] := "The encoded rate stays below the reference wherever the noise is a physical channel."
valueCaveat[_, Missing["ReferenceVanishes"]] := "The reference error probability is identically zero, so there is nothing to compare with."
valueCaveat[_, Missing["LowNoiseRatioUndefined", r_]] := "The ratio of the logical rate to the reference has no limit as p -> 0 (" <> ToString[r, InputForm] <> ")."
valueCaveat[_, _] := Nothing


(* ---- properties ---- *)

$pseudothresholdProperties = {
    "Value", "Crossings", "CrossingDirections", "LowNoiseRatio", "Parameter", "Reference", "ReferenceKind", "PhysicalErrorRate", "Domain", "LogicalErrorRate", "Acceptance", "Code", "Noise", "Level", "Decoder",
    "Rounds", "Extraction", "PostSelectedQ", "Caveats", "Plot", "Properties"
};

QECPseudothreshold[_Association]["Properties"] := $pseudothresholdProperties

QECPseudothreshold[d_Association][prop : "Value" | "Crossings" | "CrossingDirections" | "LowNoiseRatio" | "Parameter" | "Reference" | "ReferenceKind" |
    "PhysicalErrorRate" | "Domain" | "LogicalErrorRate" | "Acceptance" |
    "Level" | "Decoder" | "Rounds" | "Extraction" | "PostSelectedQ"] := d[prop]
QECPseudothreshold[d_Association]["Code"] := QECCode[d["Code"]]
QECPseudothreshold[d_Association]["Noise"] := QECNoiseModel[d["Noise"]]
QECPseudothreshold[d_Association]["Caveats"] := pseudothresholdCaveats[d]

(* The logical rate and its reference on log axes, over the physical domain, with the
   crossing marked: below it the encoded rate is the lower curve, above it the higher. *)
QECPseudothreshold[d_Association]["Plot", opts___] := With[
    {p = d["Parameter"], v = d["Value"], upper = domainUpperBound[d["Domain"], d["Parameter"]]},
    LogLogPlot[{d["LogicalErrorRate"], d["Reference"]}, Evaluate[Prepend[plotRange[v, upper], p]], opts,
        PlotLegends -> {"logical", referenceLegend[d["ReferenceKind"]]},
        AxesLabel -> {p, "error rate"},
        Epilog -> crossingMark[v, d["PhysicalErrorRate"]],
        ImageSize -> 360
    ]
]

referenceLegend["UnencodedErrorProbability"] := "unencoded"
referenceLegend["DataErrorProbability"] := "data qubit"
referenceLegend[_] := "parameter"

(* two decades either side of the crossing, or a fixed window when there is none,
   never past the end of the physical domain *)
plotRange[_Missing, upper_] := {10^-4, Min[1/2, N[upper]]}
plotRange[v_, upper_] := {N[v] / 100, Min[1, N[upper], 10 N[v]]}

crossingMark[_Missing, _] := {}
crossingMark[v_, ref_] := {PointSize[Medium], Point[Log[{N[v], N[ref]}]]}



(* ---- formatting ---- *)

QECPseudothreshold /: MakeBoxes[obj : QECPseudothreshold[d_Association] /; KeyExistsQ[d, "Value"], form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECPseudothreshold,
        obj,
        None,
        {
            BoxForm`SummaryItem[{"Pseudothreshold: ", If[MissingQ[d["Value"]], d["Value"], N[d["Value"]]]}],
            BoxForm`SummaryItem[{"Code: ", {d["Code"]["Qubits"], codeLogicalQubits[d["Code"]]}}],
            BoxForm`SummaryItem[{"Level: ", d["Level"]}]
        },
        {
            BoxForm`SummaryItem[{"Decoder: ", d["Decoder"]}],
            BoxForm`SummaryItem[{"Rounds: ", d["Rounds"]}],
            BoxForm`SummaryItem[{"Not a threshold: ", "see \"Caveats\""}]
        },
        form,
        "Interpretable" -> False
    ]
