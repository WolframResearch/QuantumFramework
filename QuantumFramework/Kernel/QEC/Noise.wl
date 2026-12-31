(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[$QECNoiseNames]

PackageScope[noiseSymbolicQ]
PackageScope[noiseVariables]
PackageScope[indexedVariableQ]
PackageScope[noiseProbeRules]
PackageScope[rateProbeRules]
PackageScope[freeSymbols]
PackageScope[noiseErrorProbability]
PackageScope[noiseProfileProbability]
PackageScope[noiseSampleRows]
PackageScope[noiseLevel]
PackageScope[probabilityQ]
PackageScope[zeroRateQ]
PackageScope[noiseValidQ]
PackageScope[possibleForSomeValueQ]
PackageScope[possibleRateQ]
PackageScope[$notARate]
PackageScope[solvableRatesQ]
PackageScope[noiseQ]
PackageScope[noiseRecord]
PackageScope[noiseDescription]
PackageScope[harmfulProbability]
PackageScope[atPoint]
PackageScope[onCoefficients]
PackageScope[decimalQ]
PackageScope[numberRounding]
PackageScope[plainRates]
PackageScope[plainRate]
PackageScope[decimalConstants]
PackageScope[summands]
PackageScope[withNoise]
PackageScope[notNoiseQ]
PackageScope[noNoise]
PackageScope[elementNoiseQ]
PackageScope[elementwiseRefusal]
PackageScope[depolarizingWeight]
PackageScope[noiseNumbers]
PackageScope[noiseMeasurementError]
PackageScope[noiseCircuitRates]
PackageScope[$QECCircuitLocations]
PackageScope[krausChannel]
PackageScope[$channelPaulis]
PackageScope[realForRealsQ]


(* NOISE.  In the simplest model every qubit suffers I, X, Y or Z independently with fixed
   probabilities, and the checks are perfect.  The probabilities can be symbols, and then the
   results are exact expressions in them.  The probability of an error depends only on its
   numbers of X, Y and Z,

       P(E) = pI^(n - nx - ny - nz) pX^nx pY^ny pZ^nz . *)

QECCode::symbolicnoise = "Random errors need numbers, and the noise depends on `1`; give those a value first.";
QECCode::noisychecks = "With checks that are read with errors, a correction is chosen from the results of all rounds and not from one syndrome: use QECDecoder[code, noise].";
QECCode::datanoise = "Noise at the places of a circuit gives no probability for an error of the data by itself; `1` needs noise on the data qubits.";

QECCode::rates = "Pauli error probabilities must each lie between 0 and 1 and sum to 1; got `1`.";
QECCode::readout = "The readout error `1` is not a probability between 0 and 1.";
QECCode::noiserecord = "`1` contradicts itself or is not complete. Write the noise by its name or its probabilities, as {\"BitFlip\"[p], \"MeasurementError\" -> q}.";
QECCode::impossible = "No values of the symbols make all of `1` probabilities.";
QECCode::circuitprob = "Circuit-level rates must lie between 0 and 1; got `1`.";
QECCode::noisename = "`1` is not a kind of noise. The names are `2`.";
QECCode::noiseargs = "The noise `1` takes one argument, its rate.";
QECCode::circuitrates = "Circuit-level rates must be given as a number or an Association over `1`; got `2`.";

QECCode::notrate = "`1` is not a rate. A rate is a number between 0 and 1 or an expression in symbols, and the kind of error is fixed by the name it is given to.";
QECCode::elementqubits = "`1` does not say which qubits a channel acts on; give one qubit or a list of different qubits, as positive integers.";
QECCode::elementletters = "The errors `1` need one letter I, X, Y or Z for each of the qubits `2`.";
QECCode::elementnoise = "`1` cannot act on chosen data qubits. Give a one-qubit channel, as \"BitFlip\"[p] -> 1, or errors on several qubits together, as <|\"XX\" -> p|> -> {1, 2}. Readout errors are given once for all checks, as {{channel -> qubits, ...}, \"MeasurementError\" -> q}.";
QECCode::elementrange = "The noise acts on qubit `1`, and the code has `2` qubits.";
QECCode::elementwise = "`1` needs the same noise on every qubit, and this noise is stated qubit by qubit.";

$QECNoiseNames = {"Depolarizing", "BitFlip", "PhaseFlip", "BitPhaseFlip", "Circuit"};

(* The rate a bare name takes. *)
$QECNoiseDefaultRate = 1/100;

(* THE THREE LEVELS OF NOISE.

     CodeCapacity       errors on the data, perfect checks
     Phenomenological   the same, and each check outcome is wrong with probability q, so that the
                        experiment has to be repeated (Got26 sec. 10.4)
     Circuit            every gate, reset, wait and measurement of the extraction circuit can fail, with
                        one rate for each kind of location (sec. 10.1.1, Defs 10.1-10.3)

   Their thresholds cannot be compared (sec. 10.4): p is a rate for each qubit and round in the
   second and for each location in the third, and the second ignores how many gates a check
   needs. *)

(* WHERE A FAULT CAN HAPPEN, and what it does.
     OneQubit     after H, S, V, Vdg: X, Y or Z, each with rate/3
     TwoQubit     after CNOT: one of the 15 two-qubit Paulis, each with rate/15
     Measurement  X on the ancilla just before its measurement; it is reset afterwards, so only the
                  record is flipped
     Reset        X just after "R"
     Idle         X, Y or Z, each with rate/3, on a qubit that no instruction of a time step touches
                  (circuitSchedule).  Zero unless given, which is optimistic *)
$QECCircuitLocations = {"OneQubit", "TwoQubit", "Measurement", "Reset", "Idle"};


(* ---- construction ---- *)

(* WHAT A NOISE DESCRIPTION IS.  Noise on the data: a named channel with its rate, as
   "Depolarizing"[p]; the probabilities <|"X" -> px, "Y" -> py, "Z" -> pz|>, or {pI, pX, pY, pZ};
   or a one-qubit Pauli QuantumChannel.  The same with wrong check results: {that,
   "MeasurementError" -> q}.  Noise at every place of the circuit: "Circuit"[p], or
   "Circuit"[<|"TwoQubit" -> p, ...|>].  A bare name takes the default rate.  Noise on the data
   stated qubit by qubit: {channel -> qubits, ...}, with the channels above, or with errors on
   several qubits together as <|"XX" -> p, ...|>. *)
noiseQ[elements : {(_Rule | _RuleDelayed) ..}] := AnyTrue[First /@ elements, elementChannelQ]
(* one of them can stand without the list; no option has the name of a channel *)
noiseQ[(Rule | RuleDelayed)[channel_, _]] := channel =!= "MeasurementError" && elementChannelQ[channel]
noiseQ[_Wolfram`QuantumFramework`QuantumChannel | _String | _String[___]] := True
noiseQ[a_Association] := KeyExistsQ[a, "Level"] || AllTrue[Keys[a], pauliLettersQ]
noiseQ[probabilities : {_, _, _, _}] := NoneTrue[probabilities, MatchQ[_Rule | _RuleDelayed | _List]]
noiseQ[{spec_, (Rule | RuleDelayed)["MeasurementError", _]}] := noiseQ[spec]
noiseQ[f_] := FailureQ[f]

(* What stands in the place of the noise and is none, and its refusal.  Options are not in that place. *)
notNoiseQ[spec : _Rule | _RuleDelayed] := First[spec] === "MeasurementError"
notNoiseQ[spec_] := ! noiseQ[spec]
noNoise[spec_] := Replace[noiseRecord[spec], Except[_ ? FailureQ] :> qecMessageFailure[QECCode::noisespec, spec]]

(* What stands before the arrow in noise, right or wrong.  Options have a name there, a string or a
   symbol, that is not the name of a channel. *)
elementChannelQ[name_String] := MemberQ[Append[$QECNoiseNames, "MeasurementError"], name]
elementChannelQ[_Symbol] := False
elementChannelQ[_] := True
pauliLettersQ[letters_] := StringQ[letters] && StringMatchQ[letters, ("I" | "X" | "Y" | "Z") ..]

(* THE ONE READING of a description: the record every calculation takes, or the failure that
   says what is wrong with it.  A failure given in place of a description is passed on, and a
   record is checked again, since a value may have been put in for one of its symbols. *)
noiseRecord[f_ ? FailureQ] := f
noiseRecord[a_Association] /; KeyExistsQ[a, "Level"] := checkedNoise @ trueNames @ With[{n = plainRates[a]},
    Which[
        KeyExistsQ[n, "Probabilities"], MapAt[roundedRates, n, "Probabilities"],
        elementNoiseQ[n], MapAt[roundedRates, n, {"Elements", All, "Probabilities"}],
        True, n]]
noiseRecord[{spec : Except[_Rule | _RuleDelayed], (Rule | RuleDelayed)["MeasurementError", q_]}] := describedNoise[spec, q]
noiseRecord[spec_] := describedNoise[spec, $noReadout]

(* The description of a record, which reads back as the same noise: what the objects that
   carry noise answer when asked for it.  A description without readout errors is of perfect
   checks, so a repeated experiment whose readout error was set to zero gives its record. *)
noiseDescription[a_Association] := Which[
    noiseLevel[a] =!= "Phenomenological", describedAs[a],
    zeroRateQ[noiseMeasurementError[a]], a,
    True, {describedAs[a], "MeasurementError" -> noiseMeasurementError[a]}
]

describedAs[a_Association] /; noiseLevel[a] === "Circuit" := With[{rates = noiseCircuitRates[a]},
    "Circuit"[If[AllTrue[Expand[Values[rates - uniformRates[rates["OneQubit"]]]], TrueQ[# == 0] &], rates["OneQubit"], rates]]]
describedAs[a_Association] /; elementNoiseQ[a] := describedAs[#] -> Replace[#["Qubits"], {q_} :> q] & /@ a["Elements"]
describedAs[a_Association] /; KeyExistsQ[a, "Paulis"] := AssociationThread[Prepend[a["Paulis"], StringRepeat["I", Length[a["Qubits"]]]], a["Probabilities"]]
describedAs[a_Association] /; nameHoldsQ[a] := a["Name"][First[a["Parameters"]]]
describedAs[a_Association] := AssociationThread[{"I", "X", "Y", "Z"}, a["Probabilities"]]
(* whether the name of a channel gives its probabilities *)
nameHoldsQ[a_Association] := KeyExistsQ[$namedNoiseRates, Lookup[a, "Name"]] && MatchQ[Lookup[a, "Parameters"], {_}] &&
    sameRatesQ[$namedNoiseRates[a["Name"]][First[a["Parameters"]]], a["Probabilities"]]

(* a channel whose name does not give its probabilities is a Pauli channel with these probabilities *)
trueNames[a_Association] := If[elementNoiseQ[a] && ListQ[a["Elements"]], MapAt[Map[trueName], a, "Elements"], trueName[a]]
trueName[a_Association] /; KeyExistsQ[$namedNoiseRates, Lookup[a, "Name"]] && MatchQ[Lookup[a, "Probabilities"], {_, _, _, _}] && ! nameHoldsQ[a] :=
    Join[a, <|"Name" -> "Pauli", "Parameters" -> freeSymbols[a["Probabilities"]]|>]
trueName[a_] := a

(* one rate at every place of the circuit, except waiting *)
uniformRates[p_] := <|"OneQubit" -> p, "TwoQubit" -> p, "Measurement" -> p, "Reset" -> p, "Idle" -> 0|>

(* A number given as a probability lies in [0, 1].  A symbolic one cannot be checked
   here and is taken on trust, which is the whole point of allowing it.  Infinity and
   Indeterminate are not numbers to NumericQ and are not probabilities either. *)
probabilityQ[x_] := FreeQ[x, _DirectedInfinity | Indeterminate] && (! NumericQ[x] || plainRate[x] === x && TrueQ[Im[x] == 0 && 0 <= Re[x] <= 1])

(* A number that differs from a probability only by the rounding of its own digits is that probability: 0.2 + 0. I is
   0.2, and the -2.8 10^-17 that 1 - x - q gives at 0.1 and 0.9 is 0.  An exact number keeps its value: a real one that
   is written with I, as Exp[I/2] + Exp[-I/2], is written without it. *)
plainRate[x_Complex] /; Precision[x] < Infinity && Abs[Im[x]] <= rateRounding[x] := plainRate[Re[x]]
plainRate[x_Real] /; - rateRounding[x] <= x < 0 := 0.
plainRate[x_Real] /; 1 < x <= 1 + rateRounding[x] := 1.
plainRate[x_] /; Precision[x] === Infinity && NumericQ[x] && ! FreeQ[x, $withI] := With[{re = ComplexExpand[Re[x]]}, If[FreeQ[re, $withI] && Abs[atPoint[x - re, {}]] < 10^-80, re, x]]
plainRate[x_] := x
(* numbers written with I, or with a root of a negative number, as (-1)^(1/3) *)
$withI = _Complex | Power[_ ? Negative, _Rational];
rateRounding[x_] := If[Precision[x] === MachinePrecision, numberRounding[1.], 2 N[10^-Round[Accuracy[x], 1/100], 20]]
(* the same for all rates of a record, a table or a circuit *)
plainRates[a_Association] := Association[KeyValueMap[#1 -> plainEntry[#1, #2] &, a]]
plainEntry["Probabilities" | "Parameters", rates_List] := plainRate /@ rates
plainEntry["Rates", rates_Association] := plainRate /@ rates
plainEntry["MeasurementError" | "Rate", rate_] := plainRate[rate]
plainEntry["Elements", elements : {___Association}] := plainRates /@ elements
plainEntry["WithoutEffect" | "Noise", record_Association] := plainRates[record]
plainEntry[_, x_] := x

(* A rate that is the number zero, exact or decimal: what it belongs to never happens.  A
   symbolic rate is never taken as zero. *)
zeroRateQ[x_] := NumericQ[x] && x == 0

(* Each numeric weight is a probability and they sum to one.  A symbolic total is refused
   when it is not one at some point with every symbol between 0 and 1, as 1 + p is; otherwise
   the weights are the probabilities they are said to be. *)
validRatesQ[rates_List] := AllTrue[rates, probabilityQ] &&
    (TrueQ[Total[rates] == 1] || ! NumericQ[Total[rates]] &&
        ! differsAtPointQ[{exactRates[Total[rates]] - 1}, Select[exactPoints[freeSymbols[rates]], AllTrue[Values[#], 0 < # < 1 &] &], If[FreeQ[rates, _Real], 0, $channelRounding]])

(* An exact expression at a point, to 100 digits, with room for 100 more on the way and no
   further: one plus Exp[-10^16] would otherwise be given all its digits.  The constants are made
   decimal one by one and first, so that Cos[Pi/8]^2 + Sin[Pi/8]^2 - 1 is zero to all these digits
   and not a number whose first digit is looked for. *)
atPoint[x_, point_] := Block[{$MaxPrecision = 200},
    N[If[AllTrue[Keys[point], MatchQ[_Symbol]], decimalConstants, onCoefficients[decimalConstants, #] &][
        Replace[x, {Power[E, y_] :> boundedExp[y], (f : $smoothAtZero)[y_] :> valueNearZero[f, y]}, {0, Infinity}]] /. point, 100]]

decimalConstants[x_] := x /. n : (_[__Integer] | Power[_Integer, _Rational] | Except[E | _Integer | _List, _ ? AtomQ]) ? NumericQ :> With[{d = N[n, 150]}, d /; True]

(* Close to zero these functions are the first term of their series.  It is taken below 10^-1000,
   where the function itself would be worked out with as many digits as there are zeros after
   the decimal point: 10^10 of them for Cos[10^-10^10]. *)
$smoothAtZero = Cos | Sec | Cosh | Sech | Sinc | ArcCos | ArcCot | Erfc | LogisticSigmoid | Sin | Tan | Sinh | Tanh | ArcSin | ArcTan | ArcSinh | ArcTanh | Erf;
valueNearZero[f_, y_ ? NumericQ] := Which[! TrueQ[Abs[y] < 10^-1000], f[y], f[0] === 0, f'[0] y, True, f[0]]
tinyAsZero[y_ ? NumericQ] := If[TrueQ[Abs[y] < 10^-1000], 0, y]

(* An exponential, zero where it is below the smallest number there is, and one where its
   argument is below 10^-1000. *)
boundedExp[y_ ? NumericQ] := If[Re[y] < -10^12, 0, Exp[N[tinyAsZero[y], 100]]]

(* A readout error of zero, exact or a machine number, is the code-capacity level;
   anything else, symbolic included, is phenomenological. *)
measurementLevel[_ ? zeroRateQ] := "CodeCapacity"
measurementLevel[_] := "Phenomenological"

(* A rate stands for a number: not a channel, a list or a name, which would otherwise pass for
   symbols.  Only what stands in its sums, products and powers is looked at: the argument of a
   function can be anything, as the ranges of Piecewise or the index in p["a"]. *)
$notARate = True | False | Null | None | $Failed | $Aborted | _Missing | _Failure;
rateQ[_ ? NumericQ] := True
rateQ[x_] := FreeQ[x, $notARate | _Wolfram`QuantumFramework`QuantumChannel | _Wolfram`QuantumFramework`QuantumOperator | _String[___]] &&
    FreeQ[x /. h_[___] /; ! MemberQ[{Plus, Times, Power, List, Association, Rule, RuleDelayed}, h] -> \[FormalX], _Association | _List | _String | _Rule | _RuleDelayed]

(* what f makes of the record of a description, or the failure of the description; for a code,
   the qubits the noise names have to be among its own *)
withNoise[spec_, f_] := ofRecord[f, noiseRecord[spec]]
withNoise[a_Association, spec_, f_] := withNoise[spec, Function[noise, With[{last = Max[0, Lookup[Lookup[noise, "Elements", {}], "Qubits", {}]]},
    If[last > a["Qubits"], qecMessageFailure[QECCode::elementrange, last, a["Qubits"]], f[noise]]]]]
ofRecord[f_, a_Association] := f[a]
ofRecord[_, failure_] := failure

(* The record of independent Pauli noise on each data qubit, with its readout error;
   $noReadout stands for a readout error that was not given. *)
dataNoise[rates_List, name_, params_, $noReadout, more___] := dataNoise[rates, name, params, 0, more]
dataNoise[rates_List, name_, params_, measurementError_, more_ : <||>] := checkedNoise[<|
    "Probabilities" -> roundedRates[plainRate /@ rates, numberRounding[1.]],
    "Name" -> name,
    "Parameters" -> params,
    "Level" -> measurementLevel[measurementError],
    "MeasurementError" -> measurementError,
    more
|>]

(* NOISE STATED QUBIT BY QUBIT.  "Elements" lists independent choices, each the record of its
   channel with the "Qubits" it acts on.  A choice on several qubits has its errors in "Paulis", and
   the first of its "Probabilities" is that of no error. *)
elementNoiseQ[a_Association] := KeyExistsQ[a, "Elements"]

(* The refusal of a calculation that has a formula only for the same noise on every qubit. *)
elementwiseRefusal[what_, noise_Association] := If[elementNoiseQ[noise], qecMessageFailure[QECCode::elementwise, what], None]

elementNoise[elements_List, q_] := Replace[SelectFirst[elements, FailureQ], _Missing :> checkedNoise[<|
    "Elements" -> Catenate[elements],
    "Name" -> "Elements",
    "Parameters" -> freeSymbols[Lookup[Catenate[elements], "Probabilities"]],
    "Level" -> measurementLevel[q /. $noReadout -> 0],
    "MeasurementError" -> (q /. $noReadout -> 0)
|>]]

(* The choices behind channel -> qubits, or the failure that says what is wrong with it.  A
   one-qubit channel on several qubits is one choice for each of them, as for QuantumChannel. *)
noiseChoices["MeasurementError", _] := qecMessageFailure[QECCode::elementnoise, "MeasurementError"]
noiseChoices[channel_, on_] := With[{qubits = Flatten[{on}]}, Which[
    ! MatchQ[qubits, {__Integer ? Positive}] || ! DuplicateFreeQ[qubits], qecMessageFailure[QECCode::elementqubits, on],
    jointErrorsQ[channel], Replace[jointChoice[channel, qubits], a_Association :> {a}],
    True, Replace[If[ListQ[channel] && ! MatchQ[channel, {Repeated[Except[_Rule | _RuleDelayed | _List], {4}]}], None, describedNoise[channel, $noReadout]], {
        a_Association /; KeyExistsQ[a, "Probabilities"] :> (Append[a, "Qubits" -> {#}] & /@ qubits),
        failure_ ? FailureQ :> failure,
        _ :> qecMessageFailure[QECCode::elementnoise, channel]}]
]]

(* errors on several qubits together, written with one letter for each of them *)
jointErrorsQ[errors_] := AssociationQ[errors] && AnyTrue[Keys[errors], StringQ[#] && StringLength[#] > 1 &]
jointChoice[errors_Association, qubits_List] := With[{none = StringRepeat["I", Length[qubits]]}, {paulis = DeleteCases[Keys[errors], none]},
    {rates = Lookup[errors, paulis]},
    If[ ! AllTrue[paulis, pauliLettersQ[#] && StringLength[#] === Length[qubits] &],
        qecMessageFailure[QECCode::elementletters, Keys[errors], qubits],
        dataNoise[Prepend[rates, Lookup[errors, none, oneMinus[rates]]], "Pauli", freeSymbols[rates], $noReadout, <|"Paulis" -> paulis, "Qubits" -> qubits|>]
    ]
]

(* THE ONE CHECK of a record: the first of its numbers that no physical channel can have, or
   None.  The objects that hold a record ask it too, so that a rate made impossible by
   substitution is refused in them as in the description itself. *)
noiseFault[a_Association] := If[wholeRecordQ[a], ratesFault[a], "record" -> a]
(* a record says how strong each error is; only checks read with errors, or a circuit, have a readout error *)
wholeRecordQ[a_Association] := Switch[noiseLevel[a],
    "Circuit", AssociationQ[a["Rates"]] && SubsetQ[Keys[a["Rates"]], Keys[uniformRates[0]]],
    "CodeCapacity" | "Phenomenological", (noiseLevel[a] === "Phenomenological" || zeroRateQ[noiseMeasurementError[a]]) && If[elementNoiseQ[a],
        MatchQ[a["Elements"], {KeyValuePattern[{"Qubits" -> {__Integer}, "Probabilities" -> {_, __}}] ...}],
        MatchQ[a["Probabilities"], {_, _, _, _}] || KeyExistsQ[a, "Paulis"]],
    _, False]
ratesFault[a_Association] := Replace[rateFault[a], None :> With[{places = noisePlaces[a]},
    If[possibleForSomeValueQ[places], None, "impossible" -> DeleteDuplicates[Select[Flatten[places], ! NumericQ[#] || # != 0 &]]]]]
rateFault[a_Association] /; elementNoiseQ[a] := FirstCase[
    Append[rateFault /@ a["Elements"], rateFault[KeyDrop[a, "Elements"]]], Except[None], None, {1}]
rateFault[a_Association] := Which[
    ! probabilityQ[noiseMeasurementError[a]], "readout" -> noiseMeasurementError[a],
    KeyExistsQ[a, "Probabilities"] && ! validRatesQ[a["Probabilities"]], "rates" -> a["Probabilities"],
    ! AllTrue[Values[noiseCircuitRates[a]], probabilityQ], "circuitprob" -> a["Rates"],
    ! AllTrue[noiseNumbers[a], rateQ], "notrate" -> First[MinimalBy[Select[noiseNumbers[a], ! rateQ[#] &], LeafCount]],
    True, None
]
noiseValidQ[a_Association] := noiseFault[a] === None
(* the lists of errors that exclude each other *)
noisePlaces[a_Association] := Join[
    Rest[#["Probabilities"]] & /@ Select[Lookup[a, "Elements", {a}], KeyExistsQ[#, "Probabilities"] &],
    List /@ Append[Values[noiseCircuitRates[a]], noiseMeasurementError[a]]]

(* WHETHER PROBABILITIES WITH SYMBOLS ARE POSSIBLE AT ALL: some real values of the symbols make every one of them at
   least zero and no list of outcomes that exclude each other add up to more than one, as 3/4, 3/4 and p always do.
   This is decided exactly for rates that are linear in the symbols, and for polynomials in a single one.  Any other
   term, as p q or Exp[-t], counts as an unknown of its own.  So what is refused is impossible, but among such rates
   some that are impossible are seen only when the symbols get values. *)
possibleRateQ[x_] := rateQ[x] && probabilityQ[x] && possibleForSomeValueQ[{{x}}]
possibleForSomeValueQ[places_List] := With[{open = DeleteDuplicates[Select[places, ! VectorQ[#, NumericQ] &]]}, open === {} || solvableRatesQ[open]]
solvableRatesQ[places_List] := qecMemoKey[solvableRatesQ[places]] = With[{conditions = DeleteDuplicates[Catenate[placeConditions /@ places]]},
    {terms = DeleteCases[DeleteDuplicates[Catenate[Keys[First[#]] & /@ conditions]], 1]},
    {unknowns = Array[\[FormalX], Length[terms]],
     single = GroupBy[Select[conditions, AllTrue[Keys[First[#]], MatchQ[powerTerm[#], _ ? indexedVariableQ | _Symbol | 1] &] &], freeSymbols[Keys[First[#]]] &]},
    solvableQ[conditions, AssociationThread[terms, unknowns], unknowns, Pick[unknowns, evenPowersQ /@ terms]] &&
        And @@ KeyValueMap[Length[#1] =!= 1 || FreeQ[Keys[First /@ #2], _Power] || solvableQ[#2, <||>, #1, {}] &, single]]
powerTerm[t_] := Replace[t, Power[x_, _Integer ? Positive] :> x]
evenPowersQ[t_] := AllTrue[If[Head[t] === Times, List @@ t, {t}], MatchQ[#, Power[_ ? indexedVariableQ | _Symbol, _Integer ? (Positive[#] && EvenQ[#] &)]] &]
(* what has to be at least zero: every outcome, and the probability that none happens.  Each as {the numbers before
   its terms, how far off it can be} *)
placeConditions[rates_List] := With[{all = {Expand[exactRates[#]], Rationalize[Total[numberRounding[#] / Max[1, Abs[#]] & /@ Cases[#, _Real, {0, Infinity}]], 0]} & /@ rates},
    Catenate[realConditions[GroupBy[numberTimesRest /@ summands[First[#]], First -> Last, Total], Last[#]] & /@ Append[all, {1 - Total[First /@ all], Total[Last /@ all]}]]]
(* The symbols are real numbers.  So if all terms are products of powers of them, the imaginary part has to vanish by
   itself.  About other terms with complex numbers before them, as Exp[I t], nothing is concluded. *)
realConditions[numbers_Association, off_] := Which[
    AllTrue[numbers, TrueQ[Im[#] == 0] &], {{numbers, off}},
    AllTrue[Keys[numbers], realTermQ], {{Re /@ numbers, off}, {Im /@ numbers, off}, {- Im[#] & /@ numbers, off}},
    True, {}]
realTermQ[t_] := AllTrue[If[Head[t] === Times, List @@ t, {t}], MatchQ[powerTerm[#], _ ? indexedVariableQ | _Symbol | 1] &]
solvableQ[conditions_List, unknowns_Association, variables_List, positive_List] := FindInstance[
    And @@ (Total[KeyValueMap[asFraction[#2] Lookup[unknowns, Key[#1], #1] &, First[#]]] >= - Last[#] - If[AllTrue[First[#], fractionQ], 0, 10^-80] & /@ conditions) &&
        And @@ Thread[positive >= 0],
    variables, Reals] =!= {}
fractionQ[c_] := MatchQ[c, _Integer | _Rational]
asFraction[c_ ? fractionQ] := c
asFraction[c_] := With[{d = atPoint[c, {}]}, Rationalize[d, 10^-90 Abs[d]]]

checkedNoise[given_Association] := With[{a = plainRates[given]}, Replace[noiseFault[a], {
    None :> a,
    ("record" -> x_) :> qecMessageFailure[QECCode::noiserecord, KeyTake[x, {"Name", "Level", "MeasurementError", "Probabilities", "Rates"}]],
    ("notrate" -> x_) :> qecMessageFailure[QECCode::notrate, x],
    ("readout" -> x_) :> qecFailure["InvalidArguments", QECCode::readout, x],
    ("impossible" -> x_) :> qecFailure["InvalidArguments", QECCode::impossible, x],
    ("rates" -> x_) :> qecFailure["InvalidArguments", QECCode::rates, x],
    ("circuitprob" -> x_) :> qecFailure["InvalidArguments", QECCode::circuitprob, x]
}]]

(* Decimal rates beyond 0 or 1 by the rounding of the terms they come from, such as the
   -2.8 10^-17 that 1 - 0.63 q - 0.37 q may give at q = 1, are 0 or 1: a probability can be
   nothing else there.  And when the probabilities of a channel, each worked out by itself, add up to one only to
   their rounding, the largest of the decimal ones is one minus the others.  A small rate,
   which is positive, stays what it is, and exact rates are never touched.  A decimal given
   to a stated number of digits is off by no more than those say.  A machine number does not
   tell what it was worked out from: the rounding allowed it is that of a sum of terms up to
   one, or, in a record, $channelRounding, since it may come from a channel. *)
roundedRates[rates_] := roundedRates[rates, $channelRounding]
roundedRates[rates_, machineRounding_] := If[
    MatchQ[rates, {__ ? NumericQ}] && ! FreeQ[rates, _Real] && ! validRatesQ[rates],
    With[{roundings = If[MachineNumberQ[#], machineRounding, numberRounding[#]] & /@ rates},
        If[ AllTrue[Transpose[{rates, roundings}], Im[First[#]] == 0 && - Last[#] <= First[#] <= 1 + Last[#] &] &&
                Abs[Total[rates] - 1] <= Total[roundings],
            clippedRates[rates],
            rates
        ]
    ],
    rates
]

clippedRates[rates_] := With[{clipped = Replace[rates, {r_ /; r < 0 -> 0., r_ /; r > 1 -> 1.}, {1}]},
    {k = First[MaximalBy[Flatten[Position[clipped, _Real, {1}, Heads -> False]], clipped[[#]] &, 1]]},
    {summed = ReplacePart[clipped, k -> 1 - Total[Delete[clipped, k]]]},
    If[validRatesQ[summed], summed, rates]
]

(* DEPOLARIZING NOISE of strength p on n qubits: each of the 4^n - 1 Paulis other than the
   identity with the same probability, p/3 on one qubit and p/15 on two. *)
depolarizingWeight[p_, n_Integer] := p / (4^n - 1)

(* The named single-qubit channels: name -> its {pI, pX, pY, pZ} as a function of p. *)
$namedNoiseRates = <|
    "Depolarizing" -> (Prepend[ConstantArray[depolarizingWeight[#, 1], 3], 1 - #] &),
    "BitFlip" -> ({1 - #, #, 0, 0} &),
    "PhaseFlip" -> ({1 - #, 0, 0, #} &),
    "BitPhaseFlip" -> ({1 - #, 0, #, 0} &)
|>;

(* Before the four probabilities of one channel, which are also a list. *)
describedNoise[elements : {(_Rule | _RuleDelayed) ..}, q_] := elementNoise[noiseChoices @@@ elements, q]
describedNoise[element : _Rule | _RuleDelayed, q_] := describedNoise[{element}, q]

(* A bare name is its default member. *)
describedNoise[name_String, q_] /; MemberQ[$QECNoiseNames, name] := describedNoise[name[$QECNoiseDefaultRate], q]
describedNoise[name_String[], q_] /; MemberQ[$QECNoiseNames, name] := describedNoise[name[$QECNoiseDefaultRate], q]

describedNoise[name_String[p_], q_] /; KeyExistsQ[$namedNoiseRates, name] := dataNoise[$namedNoiseRates[name][p], name, {p}, q]

(* Circuit level.  A single number spreads the same rate over every location
   except idling, which stays at zero until it is set; an Association sets them one by one.
   Missing keys are zero, so "Circuit"[<|"Measurement" -> q|>] is a clean way to ask what
   readout noise alone does.  The rate of a wrong reading is one of the locations, so a
   circuit takes no separate readout error. *)
describedNoise["Circuit"[p_], $noReadout] /; ! AssociationQ[p] && (NumericQ[p] || ! FreeQ[p, _Symbol]) :=
    describedNoise["Circuit"[uniformRates[p]], $noReadout]
describedNoise["Circuit"[rates_Association], $noReadout] /; ContainsOnly[Keys[rates], $QECCircuitLocations] := checkedNoise[<|
    "Name" -> "Circuit",
    "Level" -> "Circuit",
    "Rates" -> AssociationMap[Lookup[rates, #, 0] &, $QECCircuitLocations],
    "Parameters" -> freeSymbols[Values[rates]]
|>]
describedNoise["Circuit"[spec___], _] := qecFailure["InvalidArguments", QECCode::circuitrates, $QECCircuitLocations, {spec}]

describedNoise[name_String[args___], _] := If[MemberQ[$QECNoiseNames, name],
    qecFailure["InvalidArguments", QECCode::noiseargs, Defer[name[args]]],
    qecFailure["InvalidName", QECCode::noisename, Defer[name[args]], StringRiffle[$QECNoiseNames, ", "]]
]
describedNoise[name_String, _] := qecFailure["InvalidName", QECCode::noisename, name, StringRiffle[$QECNoiseNames, ", "]]

describedNoise[rates_Association, q_] /; ContainsOnly[Keys[rates], {"I", "X", "Y", "Z"}] :=
    With[{px = Lookup[rates, "X", 0], py = Lookup[rates, "Y", 0], pz = Lookup[rates, "Z", 0]},
        dataNoise[{Lookup[rates, "I", oneMinus[{px, py, pz}]], px, py, pz}, "Pauli", freeSymbols[{px, py, pz}], q]
    ]

describedNoise[rates : {_, _, _, _}, q_] := dataNoise[rates, "Pauli", freeSymbols[rates], q]

describedNoise[qc_Wolfram`QuantumFramework`QuantumChannel, q_] := If[roughKrausQ[channelKraus[qc]],
    qecMessageFailure[QECCode::digits, qc],
    Replace[channelPauliProbabilities[qc], {rates_List :> describedNoise[rates, q], _ :> qecMessageFailure[QECCode::notpauli, qc]}]
]
describedNoise[spec_, _] := qecMessageFailure[QECCode::noisespec, spec]

(* One minus the rates.  Machine numbers are subtracted as the fractions they stand for: with 0.01 and
   49/50 nothing happens with probability 0.01, as often as the first error, and not 9*10^-18 more often,
   and beside a symbol 0.7 leaves 0.3 - p.  The fractions that are left are made decimal again. *)
oneMinus[ps_List] /; FreeQ[ps, _Real ? MachineNumberQ] := 1 - Total[ps]
oneMinus[ps_List] := With[{left = Expand[1 - Total[exactRates[ps]]]},
    If[NumericQ[left], N[left], Replace[left, {c_Rational :> N[c], (c_Rational) rest__ :> N[c] rest}, If[Head[left] === Plus, {1}, {0}]]]]


(* ---- a Pauli channel read from its operators ---- *)

(* FROM A QUANTUM CHANNEL.  A one-qubit channel is Pauli noise exactly when its chi matrix in the
   Pauli basis is diagonal; the diagonal is q_s = Sum_k |Tr(s K_k)|^2/4.  That the other entries
   vanish and the diagonal adds up to one is checked.  Any other channel, such as amplitude
   damping, is refused: its Pauli twirl is another channel, and taking it is the user's choice.
   q_I is written as 1 - q_X - q_Y - q_Z, which stays a polynomial where the trace of a symbolic
   Kraus operator gives an Abs. *)
QECCode::digits = "An entry of the Kraus operators of `1` is known to fewer than about 12 decimal places, too few to tell a weak error or a coherence from rounding. Give the entries exactly or with more digits.";

QECCode::notpauli = "`1` is not a one-qubit Pauli channel; only Pauli noise has a description on a stabilizer code. Twirl it first if its Pauli approximation is what you want. An error on several qubits together is written <|\"XX\" -> p|> -> {1, 2}.";

$channelPaulis = {PauliMatrix[0], PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};

channelKraus[qc_] /; qc["TraceQudits"] === 0 := {Normal[qc["QuantumOperator"]["MatrixRepresentation"]]}

channelKraus[qc_] := Normal[#["MatrixRepresentation"]] & /@ qc["UnstackOutput", 1]

(* The variables an expression depends on: its symbols that are not numbers, so not
   Pi or E but K or C, which are built-in names with no value, and its indexed
   variables such as Subscript[r, 1] or r[1], each taken whole.  An indexed variable is cut out before the symbols are read, so its head
   and index are not counted as variables of their own. *)
indexedVariableQ[x_] := MatchQ[x, Subscript[_Symbol, ___] | (h_Symbol[___] /; Context[h] =!= "System`")]

freeSymbols[expr_] := Module[{z, rest, indexed},
    {rest, indexed} = Reap[expr /. x_ ? indexedVariableQ :> (Sow[x]; z)];
    DeleteDuplicates @ Join[
        Flatten[indexed],
        DeleteCases[Cases[rest, s_Symbol /; ! NumericQ[s], {0, Infinity}], z | Indeterminate | Undefined | True | False | Null | None | All | Automatic |
            Less | LessEqual | Greater | GreaterEqual | Equal | Unequal |
            Reals | Integers | Rationals | Algebraics | Complexes | Primes | Booleans]
    ]
]

decimalQ[expr_] := With[{decimal = _Real | _Complex ? InexactNumberQ}, ! FreeQ[expr, decimal] && ! FreeQ[expr /. x_ ? indexedVariableQ -> 0, decimal]]

(* f of an expression with its variables set aside, so that an index such as the 1 of p[1]
   is not taken for one of its numbers. *)
onCoefficients[f_, expr_] := settingAside[Select[freeSymbols[Normal[expr, Association]], indexedVariableQ], f, expr]
settingAside[{}, f_, expr_] := f[expr]
settingAside[parts_List, f_, expr_] := With[{names = Table[Unique["v"], Length[parts]]}, f[expr /. Thread[parts -> names]] /. Thread[names -> parts]]

channelPauliProbabilities[qc_] := krausPauliRates[channelKraus[qc]]

(* One-qubit Kraus operators only; anything else has no Pauli rates.  Operators of numbers that
   are partly decimal are judged within the rounding of their entries, all others by a proof. *)
krausPauliRates[given_List /; MatchQ[Dimensions[given], {_, 2, 2}]] := Which[
    decimalKrausQ[given], decimalPauliRates[given],
    decimalQ[given], Fold[If[ListQ[#1], #1, symbolicDecimalRates[#2]] &, $Failed,
        If[FreeQ[given, _Complex ? InexactNumberQ], Identity, Reverse][DeleteDuplicates[{given, multipliedOut /@ given}]]],
    True, provenRates[given, 0]]
krausPauliRates[_] := $Failed

symbolicDecimalRates[ks_List] := Replace[provenRates[exponentsWithoutRounding[exactAmplitudes[ks]], $sumRounding],
    rates_List :> decimalAnswer[Cases[ks, _Rational | Power[_Integer | _Rational, _Rational], {0, Infinity}]] /@ rates]

(* An operator whose decimals stand in products of sums, as those of a matrix exponential do:
   multiplied out, without a term that is the rounding of the largest one of the same form. *)
multipliedOut[k_] := With[
    {terms = Map[Replace[summands[#], {Times[n_ ? NumericQ, rest__] :> {n, Times[rest]}, n_ ? NumericQ :> {n, 1}, rest_ :> {1, rest}}, {1}] &, k, {2}]},
    {rounding = GroupBy[Flatten[terms, 2], Last -> First, 10^-15 Max[Abs[#]] &]},
    {kept = Function[{n, rest}, With[{parts = If[Abs[#] <= rounding[rest], 0, #] & /@ {Re[n], Im[n]}}, (parts . {1, I}) rest]]},
    Map[Total[kept @@@ #] &, terms, {2}]]

(* An exponent without the numbers that are the rounding of the largest one that stands with the
   same function in an angle or an exponent, as in Exp[-10^-17 Sqrt[t]] Cos[0.5 Sqrt[t]]. *)
exponentsWithoutRounding[ks_] := With[{largest = Max[Abs[N[#, 30]]] & /@ numbersByForm[DeleteDuplicates[Cases[ks, Power[E, u_] | (Cos | Sin | Cosh | Sinh)[u_] :> u, {0, Infinity}]]]},
    ks /. e : Power[E, u_] :> With[{numbers = numbersByForm[{u}]}, {kept = Association[KeyValueMap[#1 -> withoutRounding[#2, 10^-15, largest[#1]] &, numbers]]},
        If[kept === Total /@ numbers, e, E^Total[KeyValueMap[Times, kept]]]]]

(* The rates that are proved for the operators as they are or else with the functions that have to
   be real, as the angle Log[t] of a rotation, taken for symbols of their own. *)
provenRates[given_, rounding_] := With[{prove = Catch[provenPauliRates[#, rounding], provenPauliRates] &},
    Replace[prove[given], $Failed :> With[{parts = realInChannels[channelParts[given], rounding]}, If[parts === {}, $Failed, settingAside[parts, prove, given]]]]]

(* The functions that may leave the real numbers, if the operators are then no channel at any
   of the points, and none if they still are one at some point. *)
realInChannels[c_, rounding_] := With[{parts = DeleteDuplicates[Flatten[Last[Reap[c /. f_ ? leavesRealsQ :> (Sow[f]; 0)]]]]},
    {outside = If[parts === {}, {}, Select[pointsInRange[c, exactPoints[freeSymbols[c]]], Function[at, AnyTrue[atPoint[parts, at], TrueQ[Im[#] != 0] &]]]]},
    If[outside === {} || ! AllTrue[outside, TrueQ[Abs[atPoint[Total[Abs[c]^2, 2] - 1, #]] > Max[rounding, 10^-30]] &], {}, parts]]

(* THE PROOF.  The amplitudes c[k, s] of the four Paulis s in each operator k give the matrix
   chi = Transpose[c].Conjugate[c].  Its diagonal holds the probabilities, which add up to one, and
   its other entries, the coherences, vanish.  Both are shown for real values of the symbols; what
   is not shown is refused, and one exact point with a coherence is enough to refuse.

   What stands under a square root may be negative, as in the frequency of an underdamped
   oscillator, and the root is then imaginary.  So the proof is made for every choice of the signs
   of these quantities.  A choice for which the total is not one belongs to no channel. *)
provenPauliRates[given_List, rounding_] := With[
    {c = channelParts[given /. {x : (If | Which)[___] :> PiecewiseExpand[x], HeavisideTheta -> UnitStep, HeavisidePi -> UnitBox, HeavisideLambda -> UnitTriangle,
        Power[Power[E, u_], n_Rational] /; FreeQ[u, _Complex] :> E^(n u)}]},
    {vars = freeSymbols[c], points = exactPoints[freeSymbols[c]],
     roots = DeleteDuplicates[Cases[c, Power[x_, _Rational] /; ! NumericQ[x] && FreeQ[x, _Complex] :> x, {0, Infinity}]]},
    (* within the last digit of the decimals only when no choice gives one exactly *)
    {channels = possibleSigns[vars] @ Fold[
        Function[{found, allowed}, If[found === {}, Select[Thread[roots -> #] & /@ Tuples[{1, -1}, Length[roots]], channelSignsQ[c, #, points, vars, allowed] &], found]],
        {}, DeleteDuplicates[{0, rounding}]]},
    If[ channels === {} || ! AllTrue[channels, incoherentQ[c /. moduli[#], conjugated[c, #] /. moduli[#], #, points, vars, rounding] || ! signsPossibleQ[vars, 2][#] &],
        $Failed,
        With[{signs = If[Length[channels] === 1, First[channels], None]}, simplestRate[vars, Replace[signs, None -> {}]][rateOf[#, signs, rounding]] & /@ Transpose[c]]]
]

channelParts[ks_List] := Outer[Tr[#2 . #1] / 2 &, ks, $channelPaulis, 1, 1]

(* Points spread by the fractional parts of multiples of square roots of primes: positive ones on
   every scale, and others with each two symbols of equal and of opposite sign. *)
exactPoints[{}] = {};
exactPoints[vars_List] := With[{n = Length[vars]},
    {spread = Table[N[FractionalPart[k Sqrt[Prime[Range[n]]]], 150], {k, 3}],
     signs = Rest[Outer[(-1)^DigitCount[BitAnd[##], 2, 1] &, Range[0, 2^BitLength[n] - 1], Range[n]]]},
    Thread[vars -> #] & /@ Join[Catenate[Outer[Times, {1, 4, 40, 10^-6, 10^-12, 10^-18}, spread, 1, 1]], - spread, Catenate[{# First[spread], 3 # Last[spread]} & /@ signs]]]

(* The points where no exponential leaves the range of numbers; an exponent inside another is
   looked at first. *)
pointsInRange[x_, points_] := With[{exponents = DeleteDuplicates[Cases[{x}, Power[E, y_] :> y, {0, Infinity}]]},
    Select[points, Function[at, AllTrue[exponents, TrueQ[Abs[atPoint[#, at]] < 10^12] &]]]]

(* The points where the quantities under roots have the given signs, as far as they are real. *)
pointsWith[signs_, points_] := Select[pointsInRange[Keys[signs], points], Function[at, AllTrue[signs,
    With[{v = atPoint[First[#], at]}, If[TrueQ[Im[v] == 0], TrueQ[Last[#] v > 0], True]] &]]]

(* Whether the total is one for a choice of signs.  A quantity under a root that is not real for
   this choice, as t^(3/2) for a negative t, is looked at where the signs are such.  Operators that
   are one Pauli each have no coherences, so there only a root can make it so. *)
channelSignsQ[c_, signs_, points_, vars_, rounding_] := With[
    {parts = Append[Flatten[c conjugated[c, signs]], -1] /. moduli[signs], single = AllTrue[c, Count[#, Except[0]] <= 1 &], all = {ConstantArray[1, Length[c]]}},
    If[ AllTrue[Select[Keys[signs], If[single, ! FreeQ[#, Power[_, _Rational]], conjugated[#, signs] =!= #] &], With[{d = # - conjugated[#, signs]}, ! differsAtPointQ[{d}, points] && shownZeroQ[d, True]] &],
        With[{at = If[SubsetQ[{-1/2, 1/2}, Cases[c, Power[x_ /; KeyExistsQ[signs, x], n_Rational] :> n, {0, Infinity}]], points, pointsWith[signs, points]]},
            ! beyondRoundingQ[{Total[parts]}, all, c, at, rounding] && (AnyTrue[totalAssumptions[signs, vars, pointsWith[signs, points] =!= {}], shownZeroQ[parts, #, rounding] &] || ! single && undecided[signs, vars])],
        beyondRoundingQ[{Total[Abs[c]^2, 2] - 1}, all, c, pointsWith[signs, points], rounding] || single || undecided[signs, vars]; False]
]
(* symbols between 0 and 1, or the signs themselves when one is negative and a point has them *)
totalAssumptions[signs_, vars_, witnessed_] := Join[{And @@ (0 <= # <= 1 & /@ vars)}, If[MemberQ[Values[signs], -1] && witnessed, {Element[vars, Reals] && And @@ (Last[#] First[#] > 0 & /@ signs)}, {}]]
(* A choice that is not decided ends the proof, unless no real symbols allow it. *)
undecided[signs_, vars_] := If[signsPossibleQ[vars, 2][signs], Throw[$Failed, provenPauliRates], False]

(* The choices of signs that real symbols allow, asked only when there is more than one. *)
possibleSigns[_][channels : {_} | {}] := channels
possibleSigns[vars_][channels_] := Select[channels, signsPossibleQ[vars, 1/4]]
signsPossibleQ[vars_, seconds_][signs_] := With[{conditions = Last[#] First[#] > 0 & /@ signs, real = Element[vars, Reals]},
    {simple = Select[conditions, polynomialConditionsQ[#, vars] &]},
    (* polynomials are decided exactly; the others one by one, then together *)
    TimeConstrained[Reduce[And @@ simple, vars, Reals], 5, True] =!= False && (Length[simple] === Length[conditions] ||
        With[{others = TimeConstrained[Simplify[#, real], seconds, #] & /@ Complement[conditions, simple]},
            FreeQ[others, False, {1}] && With[{e = TimeConstrained[Simplify[And @@ Join[simple, others], real], seconds, True]},
                e =!= False && (! polynomialConditionsQ[e, vars] || TimeConstrained[Reduce[e, vars, Reals], 5, True] =!= False)]])]
polynomialConditionsQ[e_, vars_] := AllTrue[If[Head[e] === And, List @@ e, {e}], MatchQ[#, (Less | LessEqual | Greater | GreaterEqual)[__]] && PolynomialQ[Total[List @@ #], vars] &]

(* The complex conjugate for real symbols; the root of a quantity with the sign -1 is imaginary,
   and a function that may leave the real numbers, as ArcSin[t] does beyond t = 1, keeps its
   conjugate. *)
conjugated[x_, signs_] := x /. {
    e : (Abs | Re | Im | Arg)[_] :> e, Conjugate[y_] :> y, z_ ? NumericQ :> Conjugate[z],
    Power[r_, n_Rational] /; KeyExistsQ[signs, r] :> Lookup[signs, Key[r]]^(-2 n) Power[r, n],
    f_ ? leavesRealsQ :> Conjugate[f]}
leavesRealsQ[Power[r_, n_]] := ! MatchQ[n, _Integer | _Rational] && ! TrueQ[r > 0]
leavesRealsQ[f : h_Symbol[___]] := ! MemberQ[{Plus, Times}, h] && MemberQ[Attributes[h], NumericFunction] &&
    ! realForRealsQ[MapIndexed[If[NumericQ[#1], #1, Indexed[\[FormalX], #2]] &, f]]
leavesRealsQ[_] := False
realForRealsQ[f_] := qecMemoKey[realForRealsQ[f]] = TrueQ[Simplify[Element[f, Reals], Element[Indexed[\[FormalX], _], Reals]]]
moduli[signs_] := Flatten[{Abs[First[#]] -> Times @@ #, Abs[Expand[-First[#]]] -> Times @@ #} & /@ signs]

(* A coherence of decimals may differ from zero by the rounding of the numbers in each operator. *)
incoherentQ[c_, conjugate_, signs_, points_, vars_, rounding_] := With[
    {pairs = Select[Subsets[Range[4], {2}], Function[pair, AnyTrue[c[[All, pair]], FreeQ[#, 0, {1}] &]]]},
    {entries = c[[All, #[[1]]]] conjugate[[All, #[[2]]]] & /@ pairs, both = Function[pair, Boole[FreeQ[#, 0, {1}]] & /@ c[[All, pair]]] /@ pairs},
    ! beyondRoundingQ[Total /@ entries, both, c, pointsWith[signs, points], rounding] && AllTrue[entries, shownZeroQ[#, Element[vars, Reals], rounding, Flatten[c conjugate]] &]]

(* Whether one of the sums differs from zero at a point by more than the rounding of the operators
   it is made of, which are marked with 1. *)
beyondRoundingQ[{}, __] := False
beyondRoundingQ[sums_, marked_, c_, points_, rounding_] := AnyTrue[pointsInRange[{sums, c}, points], Function[at,
    AnyTrue[Transpose[{atPoint[sums, at], If[rounding === 0, 0 sums, rounding marked . Total[Abs[atPoint[c, at]]^2, {2}]]}],
        TrueQ[Abs[First[#]] > Last[#]] && Precision[First[#]] > 5 &]]]

(* |c|^2, factor by factor.  A quantity under a root keeps its sign when only one is possible. *)
squaredSize[signs_][c_Times] := squaredSize[signs] /@ c
squaredSize[None][Power[r_, n_Rational]] /; FreeQ[r, _Complex | Power[_, _Rational]] := Abs[r]^(2 n)
squaredSize[None][c_] := If[FreeQ[c, _Complex | Power[_, _Rational]] && conjugated[c, {}] === c, c^2, Abs[c]^2]
squaredSize[signs_][c_] := With[{square = c conjugated[c, signs]}, If[FreeQ[square, _Complex | _Conjugate], square, Abs[c]^2]]

(* The probability of one Pauli.  With decimals the imaginary parts of |c|^2 cancel only within
   their rounding, and the sum is then written with real numbers where that is possible. *)
rateOf[c_, signs_, rounding_] := With[{rate = Total[squaredSize[signs] /@ c]},
    If[ rounding === 0 || signs === None || FreeQ[rate, _Complex], rate,
        With[{sum = Total[KeyValueMap[#1 withoutRounding[#2, rounding] &, numbersByForm[c conjugated[c, signs] /. moduli[signs]]]]}, If[FreeQ[sum, _Complex | _Conjugate], sum, rate]]]]
withoutRounding[numbers_, rounding_] := withoutRounding[numbers, rounding, Total[Abs[N[numbers, 30]]]]
withoutRounding[numbers_, rounding_, size_] := With[{limit = rounding size, z = Total[numbers]}, (If[Abs[N[#, 30]] < limit, 0, #] & /@ {Re[z], Im[z]}) . {1, I}]

(* A symbol that drops out of a rate when it is simplified has no effect on it, and is given a
   value, so that the rate stays as it was written, without the modulus of a quantity whose sign is
   known.  The simplified form itself is taken for a
   rate that divides by an exponential, which may be too small for a decimal. *)
simplestRate[{}, _][x_] := TimeConstrained[Simplify[x], 1, x]
simplestRate[vars_, signs_][given_] := With[{x = given /. moduli[signs], complex = Abs | Conjugate | _Complex},
    {y = TimeConstrained[Simplify[If[FreeQ[x, _Complex], x, ComplexExpand[x, TargetFunctions -> {Re, Im}]], Element[vars, Reals] && If[FreeQ[x, complex], True, And @@ (Last[#] First[#] > 0 & /@ signs)]], 1, x]},
    {idle = Complement[freeSymbols[x], freeSymbols[y]]},
    {z = x /. Map[# -> If[FreeQ[x, Power[b_, _ ? Negative] /; ! FreeQ[b, #]], 0, 1/2] &, idle]},
    If[! FreeQ[z, complex] && FreeQ[y, complex] || ! FreeQ[z, Power[d_ /; ! FreeQ[d, Power[E, _]], _ ? Negative]] && LeafCount[y] < LeafCount[z], y, z]]

(* Zero for all values of the symbols that are assumed.  With decimals a sum, given by its parts,
   counts as zero when what is left of it is a rounding of the numbers that were added, or of the
   probabilities of the same operators. *)
shownZeroQ[parts_List, assume_, rounding_ : 0, probabilities_ : {}] := With[
    {sizes = If[rounding === 0, <||>, TimeConstrained[Total[Abs[#]] & /@ numbersByForm[Join[parts, probabilities]], 1, <||>]]},
    AnyTrue[
        {Expand, Simplify[#, TimeConstraint -> Infinity] &, Simplify[#, assume, TimeConstraint -> Infinity] &,
         FullSimplify[PiecewiseExpand[#, assume], assume, TimeConstraint -> Infinity] &},
        With[{e = TimeConstrained[#[Total[parts]], 1, 1]}, e === 0 || rounding > 0 && TrueQ[TimeConstrained[roundingOnlyQ[e, sizes, rounding], 1]]] &]]
shownZeroQ[x_, rest__] := shownZeroQ[{x}, rest]

(* Whether each number in x is a rounding of the numbers that stood with the same function, or,
   for a function that is at most one, of the operators themselves; or whether it is one of the
   number that stands with this function in the denominator.  Two numbers that are both too small
   to be told from zero are no rounding of each other. *)
roundingOnlyQ[x_, sizes_, rounding_] := smallNextToQ[numbersByForm[{x}], sizes, rounding, atMostOneQ] ||
    With[{e = Together[x]}, {bottom = numbersByForm[{Denominator[e]}]}, Keys[bottom] =!= {1} && smallNextToQ[numbersByForm[{Numerator[e]}], Abs[Total[#]] & /@ bottom, rounding, False &]]
smallNextToQ[numbers_, sizes_, rounding_, one_] := And @@ KeyValueMap[Total[#2] === 0 || Abs[N[Total[#2], 30]] < rounding N[Max[Lookup[sizes, Key[#1], 0], Boole[one[#1]]], 30] &, numbers]
atMostOneQ[1] := True
atMostOneQ[x_Times] := AllTrue[List @@ x, atMostOneQ]
atMostOneQ[Power[x_, _Integer ? Positive]] := atMostOneQ[x]
atMostOneQ[(Cos | Sin)[u_]] := conjugated[u, {}] === u
atMostOneQ[Power[E, u_]] := conjugated[u, {}] === - u
atMostOneQ[_] := False

(* The terms of a sum: each function of the symbols with the numbers that stand with it. *)
numbersByForm[parts_List] := GroupBy[numberTimesRest /@ Catenate[summands /@ parts], First -> Last]
summands[x_] := Replace[Expand[x], {0 -> {}, s_Plus :> List @@ s, t_ :> {t}}]
numberTimesRest[t_] := With[
    {pairs = Replace[Replace[t, {p_Times :> List @@ p, f_ :> {f}}], {
        n_ ? NumericQ :> {n, 1},
        Power[E, u_] :> With[{parts = GroupBy[summands[u], NumericQ, Total]}, {Exp[Lookup[parts, True, 0]], Exp[Lookup[parts, False, 0]]}],
        f_ :> {1, f}}, {1}]},
    Times @@ pairs[[All, 2]] -> Times @@ pairs[[All, 1]]]

(* Not zero: a number that is not shown to be, or a value at a point to all the digits left. *)
differsAtPointQ[given_, points_, rounding_ : 0] := With[{numbers = Select[given, freeSymbols[#] === {} &]},
    {entries = Complement[given, numbers]},
    AnyTrue[numbers, ! shownZeroQ[#, True, rounding] &] ||
        AnyTrue[pointsInRange[entries, points], Function[at, AnyTrue[atPoint[entries, at], TrueQ[Abs[#] > rounding] && Precision[#] > 5 &]]]]

(* An amplitude is the square root of a probability, so of the decimal and its square the one
   that is the simpler fraction is read: 0.5477225575051661 is the root of 3/10. *)
exactAmplitudes[ks_] := onCoefficients[ReplaceAll[{
    x_Real :> With[{a = exactAmplitude[x]}, a /; True],
    z_Complex ? InexactNumberQ :> With[{a = exactAmplitude[Re[z]] + I exactAmplitude[Im[z]]}, a /; True]}], ks]
exactAmplitude[x_] := With[{a = exactRates[x], square = If[Abs[x] < 10^-150, 0, exactRates[x^2]]}, Which[
    x == 0 || square === 0 || shortDecimalQ[a], a,
    shortDecimalQ[square] || Denominator[square] < Denominator[a], Sign[x] Sqrt[square],
    True, a]]
(* a fraction that is a decimal of at most 12 digits *)
shortDecimalQ[r_] := IntegerQ[r 10^(12 - Last[MantissaExponent[N[r, 20]]])]

(* The fractions that decimals were read as, decimal again.  Those that were given stay, and so
   does one that is out of the range of decimals. *)
decimalAnswer[given_][x_] := x /. {
    Power[r : _Integer | _Rational, e_Rational] /; ! MemberQ[given, Power[r, e]] :> inRangeDecimal[Power[r, e]],
    Power[b_, e_Rational] :> Power[decimalAnswer[given][b], e], r_Rational /; ! MemberQ[given, r] :> inRangeDecimal[r]}
inRangeDecimal[r_] := If[10^-300 < Abs[r] < 10^300, N[r], r]

(* The largest probability is one minus the others, so that a small one next to it keeps its
   digits. *)
largestAsComplement[q_List] := With[{k = First[Ordering[N[q], -1]]}, ReplacePart[q, k -> 1 - Total[Delete[q, k]]]]

(* DECIMAL OPERATORS, some of whose entries may be exact, each entry with its own rounding.  An
   amplitude within its rounding is zero.  A probability is a sum of squares and is zero only
   when every amplitude in it is.  A coherence, and the total less one, can have either sign and
   are absent when they are within the change that the roundings can make in them.  The stored
   numbers are continued to many more digits first, so the arithmetic adds no rounding.  What is
   taken as zero can be as large as the rounding of the entries, so entries rougher than
   $channelRounding are refused, also inside symbolic entries. *)
$channelRounding = 10^-12;

(* The rounding of a sum of machine numbers, relative to the numbers that were added. *)
$sumRounding = 32 2^-52;

roughKrausQ[ks_List] := AnyTrue[
    Flatten[{Re[#], Im[#]} & /@ Cases[ks, _Real | _Complex, {0, Infinity}]],
    numberRounding[#] > $channelRounding Max[1, Abs[#]] &]

decimalKrausQ[ks_List] := MatrixQ[Flatten[ks, 1], NumericQ] && Precision[ks] =!= Infinity

decimalPauliRates[ks_List] := With[{entries = decimalEntries[ks]},
    {vectors = Join[Re[#], Im[#]] & /@ (Flatten /@ entries),
     sizes = Sqrt[Total[Abs[N[channelParts[entries]]]^2]]},
    {limits = If[Precision[ks] === MachinePrecision, Min[$sumRounding, Times @@ sizes[[#]] / 1000] & /@ Subsets[Range[4], {2}], ConstantArray[0, 6]]},
    (* no coherence between two Paulis, and a total of one *)
    If[ AllTrue[Transpose[{$coherenceForms, Catenate[{#, #} & /@ limits]}], vanishingFormQ[First[#], 0, vectors, Last[#]] &] && vanishingFormQ[IdentityMatrix[8] / 2, 1, vectors],
        largestAsComplement[Total /@ Transpose[Outer[Total[resolvedAmplitude[krausTerms[#1, #2]]^2] &, entries, $channelPaulis, 1, 1]]],
        $Failed
    ]
]

(* The real and the imaginary part of chi_st, s before t, as quadratic forms in the eight real
   numbers of a Kraus operator: the real parts of its four entries, then the imaginary ones. *)
$coherenceForms = Catenate @ Map[
    Function[pair, With[{h = Outer[Times, Flatten[Transpose[First[pair]]], Conjugate[Flatten[Transpose[Last[pair]]]]] / 4},
        {w = ArrayFlatten[{{h, -I h}, {I h, h}}]},
        (# + Transpose[#]) / 2 & /@ {Re[w], Im[w]}]],
    Subsets[$channelPaulis, {2}]
];

(* Whether Sum_x x.form.x equals a value within rounding, or within a limit.  Entries off by at
   most d change x.form.x by at most 2 |form.x|.d + d.|form|.d; an entry that enters twice is moved
   once.  The limit is for operators that were computed together, as the eigenvectors of a Choi
   matrix, where each has the rounding of the largest.  A coherence of that size is a rounding if it
   is also a small part of what the two probabilities allow, Sqrt[p_s p_t]; amplitude damping,
   however weak, reaches all of it. *)
vanishingFormQ[form_, value_, vectors_List, limit_ : 0] := With[
    {stored = Map[storedNumber, vectors, {2}]},
    {total = Total[# . form . # & /@ stored] - value,
     change = Total @ MapThread[Function[{x, d}, 2 Abs[form . x] . d + d . Abs[form] . d], {stored, operatorRoundings /@ vectors}]},
    Abs[total] <= Max[change, limit]
]

(* Exact irrational entries are read to more digits than any decimal one has. *)
decimalEntries[ks_List] := With[{digits = 20 + Max[Cases[Precision /@ Flatten[ks] /. MachinePrecision -> $MachinePrecision, _ ? NumericQ]]},
    Map[If[Precision[#] === Infinity && ! MatchQ[#, _Integer | _Rational | _Complex], N[#, digits], #] &, ks, {3}]]

(* The number as it is stored, continued to many digits; an exact one stays exact.  The
   digits are given and not infinite, since SetPrecision[x, Infinity] can drop some of those
   that x has. *)
storedNumber[x_] := If[Precision[x] === Infinity, x, SetPrecision[x, 100 + 2 Ceiling[Max[Precision[x] /. MachinePrecision -> $MachinePrecision, 0]]]]

(* The rounding a real number can carry: none when it is exact, a few units in the last place
   of a machine number, twice the stated uncertainty of any other decimal. *)
numberRounding[x_] := Switch[Precision[x],
    Infinity, 0,
    MachinePrecision, $sumRounding Abs[x],
    _, 2 N[10^-Round[Accuracy[x], 1/100], 20]
]

(* The roundings of the entries of one operator.  Its machine numbers come from sums of numbers as
   large as its largest entry. *)
operatorRoundings[entries_] := With[{machine = numberRounding[N[Max[Abs[entries]]]]}, If[MachineNumberQ[#], machine, numberRounding[#]] & /@ entries]

(* The terms that add up to the amplitude of a Pauli matrix in an operator. *)
krausTerms[k_, s_] := Flatten[Transpose[s] k] / 2

(* The real and the imaginary part of the sum of some terms, each zero when within its
   rounding. *)
resolvedAmplitude[terms_List] := Function[part, With[{c = Total[part]},
    If[Abs[Total[storedNumber /@ part]] <= Total[numberRounding /@ part], 0, c]]] /@ {Re[terms], Im[terms]}


(* ---- accessors ---- *)

(* The numbers that define a model: its rates, per location at the circuit level and
   per Pauli below it, then the readout error (0 when the model has none). *)
noiseRateValues[a_Association] /; a["Level"] === "Circuit" := Values[a["Rates"]]
noiseRateValues[a_Association] /; elementNoiseQ[a] := Catenate[Lookup[a["Elements"], "Probabilities"]]
noiseRateValues[a_Association] := Lookup[a, "Probabilities", {}]

noiseNumbers[a_Association] := Append[noiseRateValues[a], noiseMeasurementError[a]]

(* The readout error counts: numeric data noise with a symbolic readout is symbolic. *)
noiseSymbolicQ[a_Association] := ! AllTrue[noiseNumbers[a], NumericQ]

(* The free symbols the rates depend on.  "Parameters" holds the rate as given, which
   for "Depolarizing"[2 p] is 2 p, not p. *)
noiseVariables[a_Association] := freeSymbols[noiseNumbers[a]]

(* The physical error rates of the model: the probability that a qubit suffers any
   Pauli error and the readout error, or the rate of each circuit location. *)
(* The probability that one qubit has an error, or one that spoils the readout of a basis: Z is
   spoiled by X and Y, X by Y and Z. *)
harmfulProbability[{_, pX_, pY_, pZ_}, All] := pX + pY + pZ
harmfulProbability[{_, pX_, pY_, _}, "Z"] := pX + pY
harmfulProbability[{_, _, pY_, pZ_}, "X"] := pY + pZ

noisePhysicalRates[a_Association] /; a["Level"] === "Circuit" := Values[a["Rates"]]
(* one rate for each choice, the probability that any of its errors happens *)
noisePhysicalRates[a_Association] /; elementNoiseQ[a] := Append[Total[Rest[#["Probabilities"]]] & /@ exactNoise[a]["Elements"], noiseMeasurementError[a]]
noisePhysicalRates[a_Association] := {harmfulProbability[exactNoise[a]["Probabilities"], All], noiseMeasurementError[a]}

(* Where a symbolic model is read when a decoder has to be fixed: every free symbol
   set to one value t, the smallest t > 0 at which the largest of the physical error rates
   that depend on a symbol equals the target r, $QECDecoderProbeRate unless given, and at
   which every probability lies between 0 and 1.  The target is a point on the physical
   rate, not on the symbol, so "Depolarizing"[2 p], "Depolarizing"[p^2] and
   "Depolarizing"[1000 p] are all read where a qubit fails with probability r, as
   "Depolarizing"[p] is.  If no such t is found, a rate r that was named has no point,
   Missing["NotReached"], and the automatic one falls back to t = $QECDecoderProbeRate. *)
noiseProbeRules[a_Association, r_ : Automatic] := rateProbeRules[noisePhysicalRates[a], noiseVariables[a], r, noiseNumbers[a]]

(* The same for any list of physical rates in the given symbols, made of the given probabilities. *)
rateProbeRules[rates_List, vars_List, r_] := rateProbeRules[rates, vars, r, rates]
rateProbeRules[_List, {}, _, _List] := {}
rateProbeRules[rates_List, vars_List, Automatic, numbers_List] := Replace[rateProbeRules[rates, vars, $QECDecoderProbeRate, numbers], _Missing :> Thread[vars -> $QECDecoderProbeRate]]
rateProbeRules[rates_List, vars_List, r_, numbers_List] /; decimalQ[{rates, r, numbers}] := rateProbeRules[exactRates[rates], vars, exactRates[r], exactRates[numbers]]
rateProbeRules[rates_List, vars_List, r_, numbers_List] := Module[{t}, With[
    {open = Select[rates, ! FreeQ[#, Alternatives @@ vars] &] /. Thread[vars -> t],
     probabilities = Select[numbers, ! FreeQ[#, Alternatives @@ vars] &] /. Thread[vars -> t]},
    Replace[firstRoots[Or @@ Thread[open == r], t, FunctionPeriod[open, t],
            (* where another rate is larger than r, the largest one is not r; and all probabilities are ones there *)
            Function[root, Block[{$MaxExtraPrecision = 10^4},
                AllTrue[open /. t -> root, atMostQ[#, r] &] && AllTrue[probabilities /. t -> root, atMostQ[0, #] && atMostQ[#, 1] &]]]],
        {{} | _Missing -> Missing["NotReached"], roots_List :> Thread[vars -> First[roots]]}]
]]

(* a <= b for exact real numbers.  Two that agree to 20 digits are compared exactly. *)
atMostQ[a_, b_] := With[{x = N[a, 30], y = N[b, 30]}, TrueQ[Which[
    Max[Abs[Im[{x, y}]]] > 10^-20, False,
    Abs[x - y] > 10^-20, Re[x] < Re[y],
    True, PossibleZeroQ[b - a, Method -> "ExactAlgebraics"] || Re[N[b - a, 10]] > 0]]]

(* The positive roots: those in the first period if there is one, and only those up to 1 when an
   exponential has some there.  For a product of short pulses the two ranges are each settled in
   seconds, and the whole range is not. *)
firstRoots[cond_, t_, period_, test_] /; TrueQ[period > 0] := rootsWith[test, closedFormRoots[cond && 0 < t <= period, t, period]]
firstRoots[cond_, t_, _, test_] := If[FreeQ[cond, Power[E, _] | Sech | Csch | Tanh | Coth | Cosh | Sinh] || ! FreeQ[cond, Sin | Cos | Tan | Cot | Sec | Csc],
    rootsWith[test, closedFormRoots[cond && t > 0, t, Infinity]],
    Replace[rootsWith[test, closedFormRoots[cond && 0 < t <= 1, t, 1]], {} :> rootsWith[test, closedFormRoots[cond && t > 1, t, Infinity]]]
]
rootsWith[test_, roots_List] := Select[roots, test]
rootsWith[_, unresolved_] := unresolved

noiseLevel[a_Association] := Lookup[a, "Level", "CodeCapacity"]

noiseMeasurementError[a_Association] := Lookup[a, "MeasurementError", 0]

noiseCircuitRates[a_Association] := Lookup[a, "Rates", <||>]

(* P(E) from the multiplicities alone.

   The exponents are counts, so a factor with multiplicity zero is an empty product
   and contributes 1 -- including when its probability is also zero, which is exactly
   the case for the channels that switch a Pauli off (bit flip has P(Y) = P(Z) = 0).
   Writing this as a plain power would hand those models an Indeterminate from 0^0. *)
factor[_, 0] := 1
factor[q_, e_] := q^e

noiseProfileProbability[a_Association, n_Integer, profile : {_, _, _}] :=
    Times @@ MapThread[factor, {a["Probabilities"], Prepend[profile, n - Total[profile]]}]

noiseErrorProbability[a_Association, pauli_] := With[{v = pauliVector[pauli]},
    noiseProfileProbability[a, pauliQubits[v], rowProfile[v]]
]


(* ---- sampling ---- *)

(* count independent n-qubit errors, as Pauli rows.  Drawn per qubit in one
   RandomChoice call rather than qubit by qubit: the sampled route exists for the
   codes too big to enumerate, so it has to be cheap. *)
noiseSampleRows[a_Association, n_Integer, count_Integer] := With[
    {draws = RandomChoice[a["Probabilities"] -> Values[$pauliLetterXZ], {count, n}]},
    Join[draws[[All, All, 1]], draws[[All, All, 2]], ConstantArray[0, {count, 1}], 2]
]


(* ---- what a code says about noise on its qubits ---- *)

(* f of the record of noise that acts on the data qubits; noise at the places of a circuit
   has no probability of a data error to give. *)
withDataNoise[prop_String, spec_, f_] := withNoise[spec, Function[n,
    If[noiseLevel[n] === "Circuit", qecMessageFailure[QECCode::datanoise, prop], Replace[elementwiseRefusal[prop, n], None :> f[n]]]]]

(* the probability of one error, signs apart *)
QECCode[a_Association]["ErrorProbability", spec_, pauli_] := withDataNoise["ErrorProbability", spec, Function[n,
    Replace[codeErrorVector[a, pauli], v_List :> noiseErrorProbability[n, v]]]]

(* the expected number of errors on a qubit, p_X + p_Y + p_Z *)
QECCode[_Association]["MeanWeight", spec_] := withDataNoise["MeanWeight", spec, harmfulProbability[#["Probabilities"], All] &]

QECCode[a_Association]["RandomError", spec_] := Replace[QECCode[a]["RandomErrors", spec, 1], {error_} :> error]
QECCode[a_Association]["RandomErrors", spec_, count_Integer ? NonNegative] := withDataNoise["RandomErrors", spec,
    If[noiseSymbolicQ[#], qecMessageFailure[QECCode::symbolicnoise, noiseVariables[#]], pauliString /@ noiseSampleRows[#, a["Qubits"], count]] &]

(* The engine's own channel, for the qubits given: this is how the model reaches
   PauliStabilizer states, where qc[ps] returns the {probability, state} mixture.

   Mind the depolarizing convention.  The engine's QuantumChannel["Depolarizing"[q]]
   has Kraus coefficients Sqrt[1 - 3q/4] and Sqrt[q]/2, i.e. it leaves the qubit alone
   with probability 1 - 3q/4 and applies each of X, Y, Z with probability q/4.  Here each
   of them has its own probability, so the engine's parameter is four times that. *)
noiseChannelName["Depolarizing", p_] := "Depolarizing"[4 p[[2]]]
noiseChannelName["BitFlip", p_] := "BitFlip"[p[[2]]]
noiseChannelName["PhaseFlip", p_] := "PhaseFlip"[p[[4]]]
noiseChannelName["BitPhaseFlip", p_] := "BitPhaseFlip"[p[[3]]]
noiseChannelName[_, _] := Missing["NotAvailable", "no engine name"]

(* A Pauli channel with no engine name is still a channel: one Kraus operator
   Sqrt[p_s] s per Pauli with nonzero weight, and on several qubits the independent
   product of one such channel per qubit, which is what this model says the noise is. *)
(* A channel from its Kraus matrices on the given qubits.  One operator is a unitary
   (or isometric) channel and goes in as that operator, which states the intent
   directly; a one-element Kraus list with an order is equivalent on the current
   engine. *)
krausChannel[{k_}, qubits_List] :=
    Wolfram`QuantumFramework`QuantumChannel[Wolfram`QuantumFramework`QuantumOperator[k, qubits]]
krausChannel[ks_List, qubits_List] := Wolfram`QuantumFramework`QuantumChannel[ks, qubits]

noiseGeneralChannel[p_List, qubits_List] := With[
    {one = Pick[MapThread[Sqrt[#1] #2 &, {p, $channelPaulis}], PossibleZeroQ /@ p, False]},
    krausChannel[Fold[KroneckerProduct, #] & /@ Tuples[one, Length[qubits]], qubits]
]

(* the noise of one qubit, or of the qubits given *)
QECCode[_Association]["QuantumChannel", spec_, qubits_ : {1}] := withDataNoise["QuantumChannel", spec, Function[n, Replace[
    noiseChannelName[n["Name"], n["Probabilities"]], {
        _Missing :> noiseGeneralChannel[n["Probabilities"], Flatten[{qubits}]],
        named_ :> Wolfram`QuantumFramework`QuantumChannel[named, qubits]
    }
]]]
