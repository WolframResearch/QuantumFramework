(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECPseudothreshold]

PackageScope[crossingDirections]
PackageScope[jumpPoints]
PackageScope[orderedPoints]
PackageScope[pseudothresholdValue]
PackageScope[reportedValue]
PackageScope[lowNoiseRatio]
PackageScope[physicalDomain]
PackageScope[zeroNoiseLowEnd]
PackageScope[crossings]
PackageScope[componentUpperBound]
PackageScope[risingEnd]
PackageScope[closedFormRoots]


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
(* WHAT THE NUMBER IS NOT is the reason the report with All exists.             *)
(* Sec. 14.7.6 is emphatic, and its own example is the warning: the 7-qubit     *)
(* code's CNOT pseudothreshold, 2.88 x 10^-5, lies OUTSIDE the true threshold   *)
(* surface, because one rate goes down from level 0 to level 1 while another    *)
(* goes up.  A pseudothreshold compares one level of encoding against none, at  *)
(* one point of noise space, for one decoder, one gadget set and one experiment *)
(* length.  So the report carries every one of those -- the code, the noise     *)
(* model, the decoder, the rounds and the extraction -- together with the       *)
(* polynomial it came from and the caveats that apply to this particular case.  *)
(*                                                                              *)
(* A THRESHOLD SURFACE, in this layer's terms, is the same question asked along *)
(* rays: give the noise as a direction with one free parameter                  *)
(* ("Circuit"[<|"TwoQubit" -> p, "OneQubit" -> c p|>]) and map                  *)
(* over c.  Each ray is one root.  It is a pseudothreshold surface -- one level *)
(* against none -- and is reported as one.                                      *)
(*                                                                              *)
(* References: Got26 sec. 14.7.6 (threshold surfaces, eqs. 14.64-14.68).         *)
(* ============================================================================ *)

QECPseudothreshold::usage = "QECPseudothreshold[code, noise] gives the pseudothreshold of the code under a noise model with one symbolic rate p: the rate below which one level of encoding beats no encoding, found exactly as the first value of p at which the logical rate reaches the unencoded error probability (1 - p_I^k at code capacity, the parameter p itself at circuit level; with \"Basis\" -> \"Z\" or \"X\", the probability that the same readout of unencoded qubits is wrong), on the values of p where the noise is a physical channel.\nWhere there is no pseudothreshold the result is Missing with the reason.\nQECPseudothreshold[code, noise, All] gives the report ps: ps[\"Value\"] is the pseudothreshold and ps[\"Properties\"] lists the rest, among them every crossing, the code, noise, decoder, rounds and extraction it belongs to, the logical-error polynomial, the caveats that apply and a plot.\nThe options are those of QECLogicalErrorRate.";

QECPseudothreshold::params = "The noise must carry exactly one symbolic rate; the logical error rate depends on `1`.";
QECPseudothreshold::ranges = "The failure rate of the best decision could not be written as one formula for each range of `1`, so the place where it meets the reference is not known. Name the rate at which one table is made and kept, as in \"Decoder\" -> {\"MaximumLikelihood\", 1/1000}.";
QECPseudothreshold::rate = "The logical error rate could not be computed exactly for this code and noise.";

Options[QECPseudothreshold] = Options[QECLogicalErrorRate];


(* ---- construction ---- *)

(* the value alone; with All, the report it comes from *)
QECPseudothreshold[code : QECCode[_Association], spec_ ? noiseQ, opts : OptionsPattern[]] := reportedValue[QECPseudothreshold[code, spec, All, opts]]

QECPseudothreshold[code : QECCode[a_Association], spec_ ? noiseQ, All, opts : OptionsPattern[]] := withNoise[spec, pseudothresholdReport[code, #, opts] &]

(* Decimal rates are read as fractions, so that a point where the two rates only touch is
   found as such, and the results are made decimal at the end. *)
pseudothresholdReport[code : QECCode[a_Association], n_Association, opts___] /; decimalQ[n] := Replace[
    pseudothresholdReport[code, exactNoise[n], opts],
    QECPseudothreshold[d_Association] :> QECPseudothreshold[Join[
        withDecimals[n, d, {"Value", "Crossings", "LowNoiseRatio", "PhysicalErrorRate", "LogicalErrorRate", "Acceptance"}],
        <|"Noise" -> n, "Reference" -> referenceRate[a, n, d["Basis"]]|>,
        If[MissingQ[d["Acceptance"]], <||>, <|"Domain" -> physicalDomain[n, d["Acceptance"], d["Parameter"]]|>]]]
]
pseudothresholdReport[code : QECCode[a_Association], n_Association, opts___] := Which[
    ! reachValidQ[OptionValue[QECPseudothreshold, {opts}, "DecoderReach"]],
        reachFailure[OptionValue[QECPseudothreshold, {opts}, "DecoderReach"]],
    noChannelQ[n],
        noChannelReport[a, n, opts],
    True,
        Replace[QECLogicalErrorRate[code, n, All, opts],
            {report_Association /; FailureQ[report["Rate"]] :> report["Rate"],
             report_Association :> pseudothresholdFrom[a, n, report, opts],
             refusal_ ? FailureQ :> refusal, _ :> qecMessageFailure[QECPseudothreshold::rate]}]
]

(* The value a report carries; a refusal stays a refusal. *)
reportedValue[(QECPseudothreshold | QECThreshold)[d_Association]] := d["Value"]
reportedValue[failure_] := failure

(* A noise model that is a channel at no positive value of its symbol has no rate to
   compare and no reference point for a decoder. *)
noChannelReport[a_Association, n_Association, opts___] := With[
    {p = First[noiseVariables[n]], none = Missing["NoPhysicalRange"], basis = OptionValue[QECPseudothreshold, {opts}, "Basis"]},
    Message[QECPseudothreshold::nochannel, p];
    QECPseudothreshold[<|
        AssociationThread[{"Value", "Crossings", "CrossingDirections", "LowNoiseRatio", "PhysicalErrorRate", "LogicalErrorRate", "Acceptance"}, none],
        "Parameter" -> p, "Reference" -> referenceRate[a, n, basis], "ReferenceKind" -> referenceKind[noiseLevel[n]],
        "Domain" -> False, "Code" -> a, "Noise" -> n, "Level" -> noiseLevel[n], "Decoder" -> OptionValue[QECPseudothreshold, {opts}, "Decoder"],
        "Rounds" -> None, "Extraction" -> None, "Basis" -> basis, "PostSelectedQ" -> False
    |>]
]

noChannelQ[n_Association] := With[{symbols = noiseVariables[n]}, Length[symbols] === 1 && physicalDomain[n, 1, First[symbols]] === False]

(* The rate must depend on exactly one symbolic rate, the p it is compared against. *)
pseudothresholdFrom[a_Association, n_Association, report_Association, opts___] := With[
    {rate = If[FreeQ[report["Rate"], Min], Together[report["Rate"]], report["Rate"]]},
    (* a rate that is zero at every value of the symbol still has a reference to be compared with *)
    {params = Replace[freeSymbols[rate], {} :> noiseVariables[n]]},
    Which[
        Length[params] =!= 1, qecMessageFailure[QECPseudothreshold::params, params],
        ! FreeQ[rate, Min], qecMessageFailure[QECPseudothreshold::ranges, First[params]],
        True, pseudothresholdOf[a, n, report, rate, First[params], opts]
    ]
]

pseudothresholdOf[a_Association, n_Association, report_Association, rate_, p_, opts___] := With[
    {basis = OptionValue[QECLogicalErrorRate, {opts}, "Basis"], level = noiseLevel[n]},
    {ref = referenceRate[a, n, basis]},
    {domain = physicalDomain[n, report["Acceptance"], p]},
    {lower = zeroNoisePoint[domain, ref, p]},
    {upper = risingEnd[ref, p, lower, componentUpperBound[domain, p, lower]]},
    {roots = withJumps[crossings[rate, ref, p, domain, lower, upper], rate - ref, p, lower, upper]},
    {directions = crossingDirections[rate - ref, p, roots, lower, upper],
     slope = lowNoiseRatio[rate, ref, p, lower]},
    {value = pseudothresholdValue[slope, roots, directions, lowNoiseAdvantageQ[slope, rate - ref, p, roots, lower, upper]]},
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
        "Decision" -> report["Decision"],
        "Acceptance" -> report["Acceptance"],
        "Code" -> a,
        "Noise" -> n,
        "Level" -> level,
        "Decoder" -> OptionValue[QECLogicalErrorRate, {opts}, "Decoder"],
        "Rounds" -> Replace[OptionValue[QECLogicalErrorRate, {opts}, "Rounds"], Automatic :> If[level === "CodeCapacity", None, defaultRounds[a]]],
        "Extraction" -> If[level === "CodeCapacity", None, OptionValue[QECLogicalErrorRate, {opts}, "Extraction"]],
        "Basis" -> basis,
        "PostSelectedQ" -> ! TrueQ[report["Acceptance"] === 1]
    |>]
]

(* What the encoded rate is compared against: the same failure without the code.  With
   "Basis" -> "Z" the rate counts only a wrong Z readout, which on a bare qubit is an X
   or a Y, so p_X + p_Y takes the place of 1 - p_I below; with "X" it is p_Y + p_Z.
   With "Basis" -> All the rate at code capacity counts every nontrivial logical class, so its unencoded counterpart is the probability that at
   least one of k bare qubits suffers a non-identity Pauli, 1 - p_I^k; for k = 1 this
   is the total error probability of the single-qubit channel, which equals the
   parameter only for channels such as "Depolarizing"[p] or "BitFlip"[p].  With
   readout noise there is no single unencoded error probability, so the comparison
   is with the data qubits' error probability, 1 - p_I, and labelled as such: the
   rate of a named channel, p/E for <|"X" -> p/E|>, 2 p for <|"X" -> p, "Z" -> p|>.
   A circuit is compared with the rate its locations share,
   2 p for "Circuit"[2 p], and is labelled as such; locations set to different rates
   share none, and the comparison falls back to the first free symbol. *)
(* at least one of k unencoded qubits fails with probability r + r (1 - r) + ... + r (1 - r)^(k - 1) *)
referenceRate[a_Association, n_Association, basis_] /; noiseLevel[n] === "CodeCapacity" :=
    With[{r = harmfulProbability[n["Probabilities"], basis]}, Together[r Sum[(1 - r)^j, {j, 0, codeLogicalQubits[a] - 1}]]]
referenceRate[_Association, n_Association, _] /; noiseLevel[n] === "Circuit" :=
    Replace[DeleteDuplicates[DeleteCases[Values[n["Rates"]], _ ? zeroRateQ]], {{r_} :> r, _ :> First[n["Parameters"]]}]
referenceRate[_Association, n_Association, basis_] := Together[harmfulProbability[n["Probabilities"], basis]]

referenceKind["CodeCapacity"] := "UnencodedErrorProbability"
referenceKind["Phenomenological"] := "DataErrorProbability"
referenceKind[_] := "Parameter"

(* The values of p at which the model is a physical channel: every probability and
   rate it carries lies in [0, 1], p > 0, and a post-selected experiment still
   accepts something. *)
physicalDomain[n_Association, acceptance_, p_] := With[
    {probs = Select[Flatten[{Lookup[n, "Probabilities", {}], Lookup[n, "MeasurementError", 0], Values[Lookup[n, "Rates", <||>]]}], ! FreeQ[#, p] &]},
    Simplify[p > 0 && And @@ (0 <= # <= 1 & /@ probs) && If[FreeQ[acceptance, p], True, acceptance > 0], Element[p, Reals]]
]

(* THE PATH FROM ZERO NOISE.  A pseudothreshold follows the noise up from where it
   vanishes, so the low end of the physical domain must be a point where the
   reference rate is zero; increasing p then increases the noise.  A model whose
   noise vanishes elsewhere -- "BitFlip"[(p - 2)^2] vanishes at p = 2, inside its
   domain [1, 3] -- has no single direction of increasing noise, and is reported as
   unsupported rather than read from the wrong end.  Only the connected piece of the
   domain that starts at the zero-noise point is searched. *)
QECPseudothreshold::domain = "The physical range `1` of `2` has no low end that can be found in closed form; write the rate so that the range is an interval starting where the noise vanishes.";
QECPseudothreshold::nochannel = "The noise model is a physical channel at no value of `1`.";
QECPseudothreshold::nonmonotone = "The noise stops growing at `1` = `2` and it cannot be shown that it stays below its value there further up the range; write the rate so that it grows from zero, or falls back without rising past that value.";
QECPseudothreshold::roots = "The points where the logical rate meets the reference between `1` = `2` and `3` cannot be found in closed form.";
QECPseudothreshold::zeronoise = "The noise does not vanish at the low end p = `1` of its physical range; a pseudothreshold follows the noise up from zero, so write the rate so that it grows from zero as `2` increases.";

(* The low end of the physical range, where the noise must vanish.  A range whose
   low end MinValue cannot find, as for a periodic rate such as "BitFlip"[Sin[p]],
   is reported as unresolved rather than guessed, and a model that is a channel at
   no value of p is reported as having no physical range. *)
zeroNoiseLowEnd[False, _, _] := Missing["NoPhysicalRange"]
zeroNoiseLowEnd[domain_, ref_, p_] := With[{lo = MinValue[{p, domain}, p]},
    Which[
        ! NumericQ[lo], Missing["UnresolvedDomain", domain],
        TrueQ[PossibleZeroQ[Limit[ref, p -> lo, Direction -> "FromAbove"]]], lo,
        True, Missing["UnsupportedDomain", lo]
    ]
]

zeroNoisePoint[domain_, ref_, p_] := Replace[zeroNoiseLowEnd[domain, ref, p], {
    m : Missing["NoPhysicalRange"] :> (Message[QECPseudothreshold::nochannel, p]; m),
    m : Missing["UnsupportedDomain", lo_] :> (Message[QECPseudothreshold::zeronoise, lo, p]; m),
    m : Missing["UnresolvedDomain", d_] :> (Message[QECPseudothreshold::domain, d, p]; m)}]

(* The end of the piece of the domain that starts at the zero-noise point: the first
   value above it where the model stops being a channel, or Infinity. *)
componentUpperBound[_, _, _Missing] := Missing["UnsupportedDomain"]
componentUpperBound[domain_, p_, lo_] := With[{outside = Reduce[! domain && p > lo, p, Reals]},
    If[outside === False, Infinity, Replace[MinValue[{p, outside}, p], Except[_ ? NumericQ] -> Infinity]]
]

(* THE NOISE MUST KEEP GROWING.  Past a maximum of the reference rate, increasing p
   lowers the noise again -- "BitFlip"[Sin[p]^2] peaks at p = Pi/2 -- so a crossing
   there is not met on the way up from zero noise.  The searched piece ends at the
   first stationary point after which the reference falls; a periodic reference has
   one within a period of the low end.  The piece ends there only when the reference
   never rises above that maximum later in the range, so every noise level the model
   reaches is reached on the way up; noise that dips and rises again, as
   2 p^3 - 9/5 p^2 + 12/25 p does past p = 1/5, is reported as Missing["NonMonotoneNoise"].
   A jump down counts as such a maximum.
   When the stationary points cannot be found in closed form the piece keeps its
   end, and the crossings themselves are checked for closed form. *)
risingEnd[_, _, _Missing, upper_] := upper
risingEnd[ref_, p_, lo_, upper_] := With[{end = smoothRisingEnd[ref, p, lo, upper]},
    {drop = SelectFirst[jumpPoints[ref, p, lo, Replace[end, Missing[_, peak_] :> peak]],
        TrueQ[Limit[ref, p -> #, Direction -> "FromBelow"] > Limit[ref, p -> #, Direction -> "FromAbove"]] &]},
    Which[
        MissingQ[drop], end,
        TrueQ[MaxValue[{ref, drop < p && If[upper === Infinity, True, p < upper]}, p] <= Limit[ref, p -> drop, Direction -> "FromBelow"]], drop,
        True, Missing["NonMonotoneNoise", drop]]
]

smoothRisingEnd[ref_, p_, lo_, upper_] := With[
    {period = FunctionPeriod[ref, p], slope = D[ref, p]},
    {bound = If[NumericQ[period] && period > 0, Min[upper, lo + period], upper]},
    {stationary = closedFormRoots[slope == 0 && lo < p && If[bound === Infinity, True, p < bound], p, bound]},
    If[ MissingQ[stationary] || stationary === {},
        upper,
        Replace[
            SelectFirst[
                Transpose[{stationary, Append[Rest[stationary], If[bound === Infinity, 2 Max[N[stationary]] + 1, bound]]}],
                TrueQ[(slope /. p -> midpoint[#[[1]], #[[2]]]) < 0] &,
                {upper}
            ][[1]],
            peak : Except[upper] :> If[
                TrueQ[MaxValue[{ref, peak < p && If[bound === Infinity, True, p < bound]}, p] <= (ref /. p -> peak)],
                peak,
                Missing["NonMonotoneNoise", peak]
            ]
        ]
    ]
]

(* The real solutions of a condition in p below hi, each once and in increasing
   order, or Missing["Unresolved"] when they are not a finite list of closed-form
   numbers: a condition that holds on a whole interval, or on a family indexed by an
   integer, is unresolved.  Reduce isolates the roots of an analytic condition on a
   bounded range; on a range without end it is asked only for conditions it can
   solve there, those with no trigonometric function of p and those that are
   periodic in p.  Any other condition on an endless range, such as
   Sin[p]^2 Exp[-p] == 1/2, is unresolved without asking. *)
closedFormRoots[cond_, p_, hi_] /; hi === Infinity && ! endlessRangeSolvableQ[cond, p] := Missing["Unresolved"]
closedFormRoots[cond_, p_, _] := With[{roots = reducedRoots[Reduce[cond, p, Reals], p]},
    If[ MissingQ[roots], roots, Block[{$MaxExtraPrecision = 10^4}, NumericalSort[DeleteDuplicates[roots, PossibleZeroQ[#1 - #2] &]]]]
]

endlessRangeSolvableQ[cond_, p_] :=
    FreeQ[cond, (Sin | Cos | Tan | Cot | Sec | Csc)[x_] /; ! FreeQ[x, p]] ||
    AllTrue[Cases[cond, Equal[l_, r_] :> l - r, {0, Infinity}], With[{t = FunctionPeriod[#, p]}, NumericQ[t] && t > 0] &]

reducedRoots[False, _] := {}
reducedRoots[Equal[p_, x_ ? NumericQ], p_] := {x}
reducedRoots[eqs_Or, p_] := With[{roots = reducedRoots[#, p] & /@ List @@ eqs},
    If[AnyTrue[roots, MissingQ], Missing["Unresolved"], Join @@ roots]
]
reducedRoots[_, _] := Missing["Unresolved"]

(* Where the logical rate meets the reference inside that piece of the domain, each
   root once, in increasing order.  Its two ends have no far side inside the domain,
   so the advantage cannot change there, and neither is a crossing. *)
crossings[_, _, _, _, _Missing, _] := {}
crossings[_, _, p_, _, _, m : Missing["NonMonotoneNoise", peak_]] := (Message[QECPseudothreshold::nonmonotone, p, peak]; m)
crossings[rate_, ref_, p_, domain_, lower_, upper_] := Replace[
    closedFormRoots[rate == ref && domain && lower < p && If[upper === Infinity, True, p < upper], p, upper],
    _Missing :> (Message[QECPseudothreshold::roots, p, lower, upper]; Missing["UnresolvedCrossings"])
]

(* The places strictly between two values where an expression in p goes over to another of its
   pieces, in increasing order: it may jump there. *)
jumpPoints[expr_, p_ ? indexedVariableQ, lower_, upper_] := Module[{x}, jumpPoints[expr /. p -> x, x, lower, upper]]
jumpPoints[expr_, p_, lower_, upper_] /; decimalQ[expr] := N[jumpPoints[exactDecimals[expr], p, exactDecimals[lower], exactDecimals[upper]]]
jumpPoints[expr_, p_, lower_, upper_] := With[{pieces = PiecewiseExpand[expr, lower < p < upper]},
    orderedPoints @ Select[
        Flatten[Cases[Reduce[# && lower < p < upper, p, Reals] & /@ DeleteDuplicates[Flatten[Cases[{pieces}, HoldPattern[Piecewise[c_, _ : 0]] :> c[[All, 2]], {0, Infinity}]]],
            (Less | LessEqual | Greater | GreaterEqual | Equal | Inequality)[args__] :> Cases[{args}, _ ? NumericQ], {0, Infinity}]],
        TrueQ[lower < # < upper] &]
]

orderedPoints[points_List] := Block[{$MaxExtraPrecision = 10^4}, NumericalSort[DeleteDuplicates[points, PossibleZeroQ[#1 - #2] &]]]

(* The crossings with the jumps at which the difference changes sign: the two rates change
   places there without being equal anywhere. *)
withJumps[roots_, _, _, _Missing, _] := roots
withJumps[roots_List, diff_, p_, lower_, upper_] := With[{jumps = jumpPoints[diff, p, lower, upper]},
    {marks = orderedPoints[Join[roots, jumps]]},
    If[ jumps === {}, roots,
        Pick[marks, MapThread[#2 =!= "Tangency" || AnyTrue[roots, Function[r, PossibleZeroQ[r - #1]]] &, {marks, crossingDirections[diff, p, marks, lower, upper]}]]]
]
withJumps[roots_, __] := roots

(* The sign of rate - ref on each side of each root decides what the root is: from
   below to above is where encoding stops helping, the reverse is where it starts,
   and a root with the same sign on both sides is a tangency that changes nothing.
   The sign is read at exact rational points strictly between neighbouring roots. *)
crossingDirections[_, _, {}, _, _] := {}
crossingDirections[_, _, roots_Missing, _, _] := roots
crossingDirections[diff_, p_, roots_List, lower_, upper_] := With[
    {marks = Join[{lower}, roots, {If[upper === Infinity, 2 Max[N[roots]] + 1, upper]}]},
    {signs = Sign[diff /. p -> midpoint[#1, #2]] & @@@ Partition[marks, 2, 1]},
    MapThread[directionOf, {Most[signs], Rest[signs]}]
]

directionOf[-1, 1] := "LossOfAdvantage"
directionOf[1, -1] := "GainOfAdvantage"
directionOf[_, _] := "Tangency"

(* The ratio of the logical rate to the reference as the noise goes to zero, at the
   zero-noise point.  A reference that is identically zero, or a ratio with no
   limit, is reported rather than compared. *)
lowNoiseRatio[_, _, _, lower_Missing] := lower
lowNoiseRatio[rate_, ref_, p_, lower_] := Which[
    PossibleZeroQ[ref], Missing["ReferenceVanishes"],
    (* a ratio that diverges means the encoded rate is of lower order than the
       reference: encoding hurts, and the ratio is reported as Infinity *)
    True, Replace[Limit[rate / ref, p -> lower, Direction -> "FromAbove"], {
        _DirectedInfinity -> Infinity,
        r : Except[_ ? NumericQ] :> Missing["LowNoiseRatioUndefined", r]}]
]

(* A pseudothreshold is where encoding STOPS helping, so it only exists if encoding
   helps at low noise.  A code whose rate starts above the reference -- the
   bare-ancilla hook error does this -- may still cross it further up, but that
   crossing is where encoding starts to help, the opposite statement, and it is
   reported under "Crossings", not as the value.  Where the two rates only touch, as at
   p = 1/2 for bit flips on a repetition code with the best decision, encoding stops
   being better at that point, and the range that starts at zero noise ends there. *)
pseudothresholdValue[slope_, roots_, directions_] := pseudothresholdValue[slope, roots, directions, TrueQ[slope < 1]]
pseudothresholdValue[slope_Missing, _, _, _] := slope
pseudothresholdValue[_, roots_, directions_, helpsQ_] := Which[
    ! helpsQ, Missing["EncodingDoesNotHelp"],
    MissingQ[roots], roots,
    True, Replace[FirstPosition[directions, "LossOfAdvantage" | "Tangency"], {{i_} :> roots[[i]], _ -> Missing["NoCrossing"]}]
]

(* Encoding helps at low noise when rate / reference starts below 1.  A ratio that starts
   at 1 decides nothing: the two agree at lowest order, and the sign of their difference
   between zero noise and the first place they meet says which is smaller. *)
lowNoiseAdvantageQ[slope_, _, _, _, _, _] /; ! TrueQ[slope == 1] := TrueQ[slope < 1]
lowNoiseAdvantageQ[_, _, _, _Missing, _, _] := False
lowNoiseAdvantageQ[_, diff_, p_, roots_List, lower_, upper_] :=
    TrueQ[(diff /. p -> midpoint[lower, First[Append[roots, If[upper === Infinity, lower + 1, upper]]]]) < 0]


(* ---- what the number does and does not mean ---- *)

pseudothresholdCaveats[d_Association] := {
    "A pseudothreshold is not a threshold: it compares one level of encoding against none, at one point of the noise space, and can lie outside the true threshold surface (Got26 sec. 14.7.6).",
    "It belongs to " <> caveatScope[d["Level"]] <> "; change any of them and the number changes.",
    levelCaveat[d["Level"], d["Rounds"]],
    postSelectionCaveat[d["PostSelectedQ"]],
    referenceCaveat[d["ReferenceKind"], d["Reference"], Lookup[d, "Basis", All]],
    valueCaveat[d["Value"], d["LowNoiseRatio"]],
    tangencyCaveat[d["Value"], d["Crossings"], d["CrossingDirections"]]
}

tangencyCaveat[value_ ? NumericQ, roots_List, directions_List] /; MemberQ[Pick[directions, roots, value], "Tangency"] :=
    "At the value the two rates touch without crossing: the encoded rate is the smaller one below it, and is not the larger one just above it."
tangencyCaveat[_, _, _] := Nothing

caveatScope["CodeCapacity"] := "this code, this noise model and this decoder"
caveatScope[_] := "this code, this noise model, this decoder, this extraction and this number of rounds"

levelCaveat["CodeCapacity", None | 1] := Nothing
levelCaveat[level_String, rounds_] := "At the " <> level <> " level the comparison sets the logical failure of a whole memory experiment of " <>
    ToString[rounds] <> " round(s) against a single use of the unencoded qubit."

postSelectionCaveat[True] := "The logical rate is conditional on the heralds accepting; the acceptance is in ps[\"Acceptance\"] and is part of the cost."
postSelectionCaveat[_] := Nothing

referenceCaveat["UnencodedErrorProbability", ref_, basis_] := "The encoded rate is compared with the probability that an unencoded qubit " <> suffers[basis] <> ", " <>
    ToString[ref, InputForm] <> ", on the values of the parameter where the noise is a physical channel; ps[\"PhysicalErrorRate\"] is that probability at the crossing."
referenceCaveat["DataErrorProbability", ref_, basis_] := "The encoded rate is compared with the probability that a data qubit " <> suffers[basis] <> ", " <>
    ToString[ref, InputForm] <> ", by convention: with readout noise there is no single unencoded error probability to compare with."
referenceCaveat[_, ref_, _] := "The encoded rate is compared with the noise parameter " <> ToString[ref, InputForm] <>
    " itself, by convention: a circuit has no single unencoded error probability to compare with."

suffers[All] := "suffers any error"
suffers[basis_String] := "suffers an error that flips its " <> basis <> " readout"

valueCaveat[Missing["EncodingDoesNotHelp"], Infinity] := "As p -> 0 the logical rate is of lower order in p than the reference, so the encoding does not help at low noise and there is no pseudothreshold; any crossing in ps[\"Crossings\"] is where it starts to help, not where it stops."
valueCaveat[Missing["EncodingDoesNotHelp"], slope_ ? (TrueQ[# == 1] &)] := "As p -> 0 the logical rate equals the reference to leading order and is not found to be smaller beyond it, so the encoding is not shown to help at low noise and there is no pseudothreshold."
valueCaveat[Missing["EncodingDoesNotHelp"], slope_] := "As p -> 0 the logical rate is " <> ToString[slope, InputForm] <>
    " times the reference to leading order, so the encoding does not help at low noise and there is no pseudothreshold; any crossing in ps[\"Crossings\"] is where it starts to help, not where it stops."
valueCaveat[Missing["NoCrossing"], _] := "The encoded rate stays below the reference wherever the noise is a physical channel."
valueCaveat[_, Missing["ReferenceVanishes"]] := "The reference error probability is identically zero, so there is nothing to compare with."
valueCaveat[_, Missing["LowNoiseRatioUndefined", r_]] := "The ratio of the logical rate to the reference has no limit as p -> 0 (" <> ToString[r, InputForm] <> ")."
valueCaveat[_, _] := Nothing


(* ---- properties ---- *)

$pseudothresholdProperties = {
    "Value", "Crossings", "CrossingDirections", "LowNoiseRatio", "Parameter", "Reference", "ReferenceKind", "PhysicalErrorRate", "Domain", "LogicalErrorRate", "Decision", "Acceptance", "Code", "Noise", "Level", "Decoder",
    "Rounds", "Extraction", "Basis", "PostSelectedQ", "Caveats", "Plot", "Properties"
};

QECPseudothreshold[_Association]["Properties"] := $pseudothresholdProperties

QECPseudothreshold[d_Association][prop : "Value" | "Crossings" | "CrossingDirections" | "LowNoiseRatio" | "Parameter" | "Reference" | "ReferenceKind" |
    "PhysicalErrorRate" | "Domain" | "LogicalErrorRate" | "Decision" | "Acceptance" |
    "Level" | "Decoder" | "Rounds" | "Extraction" | "Basis" | "PostSelectedQ"] := d[prop]
QECPseudothreshold[d_Association]["Code"] := QECCode[d["Code"]]
QECPseudothreshold[d_Association]["Noise"] := noiseDescription[d["Noise"]]
QECPseudothreshold[d_Association]["Caveats"] := pseudothresholdCaveats[d]

(* The logical rate and its reference on log axes, over the physical domain, with the
   crossing marked: below it the encoded rate is the lower curve, above it the higher. *)
QECPseudothreshold[d_Association]["Plot", opts___] := With[
    {p = d["Parameter"], v = d["Value"], range = plotRange[d["Value"], d["Domain"], d["Parameter"]]},
    If[ MissingQ[range],
        range,
        LogLogPlot[{d["LogicalErrorRate"], d["Reference"]}, Evaluate[Prepend[range, p]], opts,
            PlotLegends -> {"logical", referenceLegend[d["ReferenceKind"]]},
            AxesLabel -> {p, "error rate"},
            Epilog -> crossingMark[v, d["PhysicalErrorRate"]],
            ImageSize -> 360
        ]
    ]
]

referenceLegend["UnencodedErrorProbability"] := "unencoded"
referenceLegend["DataErrorProbability"] := "data qubit"
referenceLegend[_] := "parameter"

(* From two decades below the crossing to one above it, or the four decades below the end of
   the physical domain when there is no crossing.  Distances are measured from the low end
   of the domain, and the range never passes its high end; a domain without end is shown
   up to one unit above its low end. *)
plotRange[_, False, _] := Missing["NoPhysicalRange"]
plotRange[v_, domain_, p_] := With[{lower = MinValue[{p, domain}, p]},
    If[ NumericQ[lower],
        plotWindow[v, lower, componentUpperBound[domain, p, lower]],
        Missing["UnresolvedDomain", domain]
    ]
]

plotWindow[_Missing, lower_, upper_] := With[{width = If[upper === Infinity, 1, upper - lower]},
    N[{lower + width/10^4, lower + width}]
]
plotWindow[v_, lower_, upper_] := N[{lower + (v - lower)/100, Min[upper, lower + 10 (v - lower)]}]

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
