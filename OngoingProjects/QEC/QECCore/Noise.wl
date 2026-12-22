(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECNoiseModel]
PackageExport[$QECNoiseNames]

PackageScope[noiseProbabilities]
PackageScope[noiseSymbolicQ]
PackageScope[noiseVariables]
PackageScope[noiseProbeRules]
PackageScope[rateProbeRules]
PackageScope[freeSymbols]
PackageScope[noiseErrorProbability]
PackageScope[noiseProfileProbability]
PackageScope[noiseSampleRows]
PackageScope[noiseLevel]
PackageScope[probabilityQ]
PackageScope[noiseValidQ]
PackageScope[noiseNumbers]
PackageScope[noiseMeasurementError]
PackageScope[noiseCircuitRates]
PackageScope[$QECNoiseLevels]
PackageScope[$QECCircuitLocations]
PackageScope[krausChannel]
PackageScope[$channelPaulis]


(* ============================================================================ *)
(* The noise model.                                                             *)
(*                                                                              *)
(* A code means nothing until you say what it is protecting against.  This is    *)
(* the simplest honest answer, the one the roadmap calls code-capacity noise:    *)
(* each qubit independently suffers I, X, Y or Z with fixed probabilities,       *)
(* between rounds, with perfect check measurements.  Circuit-level noise (noisy  *)
(* syndrome extraction) is the next object, not this one.                        *)
(*                                                                              *)
(* Two things make this more than a random-number generator.                     *)
(*                                                                              *)
(* First, the probabilities may be **symbolic**.  Everything downstream then      *)
(* returns an exact expression in p rather than an estimate: a logical error     *)
(* rate is a polynomial, and a threshold is where two polynomials cross.  That   *)
(* is the one move a sampling simulator structurally cannot make, and it is why  *)
(* the model is built around exact enumeration first and sampling second.        *)
(*                                                                              *)
(* Second, because the errors are independent and identically distributed, the   *)
(* probability of a specific error depends only on how many X, Y and Z it        *)
(* carries -- not on where they sit:                                             *)
(*                                                                              *)
(*     P(E) = pI^(n - nx - ny - nz) pX^nx pY^ny pZ^nz                            *)
(*                                                                              *)
(* so an exact sum over 4^n errors collapses to a sum over the far smaller set   *)
(* of weight profiles.  Both the decoder and the error rate lean on this.        *)
(* ============================================================================ *)

QECNoiseModel::usage = "QECNoiseModel[name[p]] represents independent identically distributed Pauli noise on each qubit: \"Depolarizing\"[p], \"BitFlip\"[p], \"PhaseFlip\"[p] or \"BitPhaseFlip\"[p], with perfect checks (code-capacity level). The bare name takes p = 1/100.\nQECNoiseModel[<|\"X\" -> px, \"Y\" -> py, \"Z\" -> pz|>] gives a general Pauli channel.\nQECNoiseModel[name[p], \"MeasurementError\" -> q] adds check outcomes that are misreported with probability q (phenomenological level).\nQECNoiseModel[\"Circuit\"[p]] puts depolarizing noise on every gate, measurement and reset of the syndrome-extraction circuit at rate p; QECNoiseModel[\"Circuit\"[<|\"OneQubit\" -> p1, ...|>]] sets the locations separately (circuit level).\nThe rates may be symbolic, in which case downstream quantities come back as exact expressions in them.\nnoise[prop] gives a property; noise[\"Properties\"] lists them; $QECNoiseNames lists the names.";

QECNoiseModel::rates = "Pauli error probabilities must each lie between 0 and 1 and sum to 1; got `1`.";
QECNoiseModel::readout = "The readout error `1` is not a probability between 0 and 1.";
QECNoiseModel::circuitprob = "Circuit-level rates must lie between 0 and 1; got `1`.";
QECNoiseModel::invalidName = "`1` is not a recognized QECNoiseModel constructor. The names are `2`.";
QECNoiseModel::invalidArgs = "QECNoiseModel constructor `1` did not match any rule.";
QECNoiseModel::oldform = "The rate goes inside the name: `1`, not `2`.";

QECNoiseModel::level = "`1` is not a noise level. Available: `2`.";
QECNoiseModel::circuitrates = "Circuit-level rates must be given as a number or an Association over `1`; got `2`.";
QECNoiseModel::wronglevel = "This is a `1` noise model; `2` is only defined at the `3` level.";

$QECNoiseNames = {"Depolarizing", "BitFlip", "PhaseFlip", "BitPhaseFlip", "Circuit"};

(* The rate a bare name takes. *)
$QECNoiseDefaultRate = 1/100;

(* The three levels, in the order the roadmap builds them.  Each drops an
   assumption the one before it made, but they are NOT three estimates of the same
   number -- see the warning at the end.

   CodeCapacity     errors on the data, checks read out perfectly.  Exact and
                    symbolic; this is where a logical error rate is a polynomial.
                    Not a term from Gottesman's book; it is what part I of the book
                    assumes throughout, "the errors only had one shot at the
                    quantum state".
   Phenomenological the same data errors, plus check outcomes that lie with
                    probability q.  One round is then not enough to tell a data
                    error from a misread check, which is why the experiment has to
                    be repeated -- this level is what makes rounds mean anything.
                    The book names it, and names it as the standard example of an
                    *optimistic* assumption (sec. 10.4): "an error rate per
                    physical qubit per time step (regardless of gates) and an error
                    rate on each bit of the error syndrome".
   Circuit          no more "checks": the extraction subcircuit is written out and
                    every gate, reset and readout in it can fail.  A Pauli
                    specialisation of the book's basic model (sec. 10.1.1,
                    Definitions 10.1-10.3): faults attach to circuit locations, one
                    rate per location type.  The level a hardware person would
                    accept, and the one where the number almost always has to be
                    sampled.

   The levels are not separate objects: a code-capacity model is a phenomenological
   one with q = 0, and both are consumed by the same detector machinery.

   The warning, and it is the book's, sec. 10.4: "A threshold in a phenomenological
   model should not be confused with the threshold derived from a full circuit
   model; they are not at all comparable."  The reason is that the p of a
   phenomenological model is a rate per qubit per round while the p of a circuit
   model is a rate per location, and the phenomenological model "completely ignores"
   how many gates a protocol needs to extract a syndrome bit.  Plotting the three
   against a shared p, as the tech note does, shows one code losing ground as
   assumptions are dropped; it does not compare thresholds, and must not be read
   as doing so. *)
$QECNoiseLevels = {"CodeCapacity", "Phenomenological", "Circuit"};

(* Where a fault can happen in the extraction circuit, and what it does.

   OneQubit    depolarizing after H, S, V, Vdg: X, Y or Z each with rate/3
   TwoQubit    depolarizing after CNOT: one of the 15 non-identity two-qubit
               Paulis, each with rate/15
   Measurement the readout lies.  Modelled as an X on the ancilla just before its
               measurement: the ancilla is reset immediately after, so this flips
               the record and nothing else, which is what a classical readout
               error is.
   Reset       the ancilla is prepared in the wrong state: an X just after "R"
   Idle        a qubit decohering while it waits.  Modelled: circuitSchedule groups
               the instructions into parallel time steps and a qubit no instruction
               of a step touches gets one location per step, three Paulis each.
               Still ZERO BY DEFAULT, and that default is optimistic rather than
               neutral -- serial extraction is the arrangement with the most idling.
               Set it and it is charged. *)
$QECCircuitLocations = {"OneQubit", "TwoQubit", "Measurement", "Reset", "Idle"};


(* ---- construction ---- *)

Options[QECNoiseModel] = {"MeasurementError" -> 0};

(* A number given as a probability lies in [0, 1].  A symbolic one cannot be checked
   here and is taken on trust, which is the whole point of allowing it.  Infinity and
   Indeterminate are not numbers to NumericQ and are not probabilities either. *)
probabilityQ[x_] := FreeQ[x, _DirectedInfinity | Indeterminate] && (! NumericQ[x] || TrueQ[Im[x] == 0 && 0 <= Re[x] <= 1])

(* Each numeric weight is a probability and the four sum to one.  A symbolic total
   is refused only when it is provably not one, as 1 + p is; a total that merely
   cannot be simplified to one is taken on trust. *)
validRatesQ[rates : {_, _, _, _}] := AllTrue[rates, probabilityQ] &&
    (TrueQ[Total[rates] == 1] || ! NumericQ[Total[rates]] && PossibleZeroQ[Total[rates] - 1])

(* A readout error of zero, exact or a machine number, is the code-capacity level;
   anything else, symbolic included, is phenomenological. *)
measurementLevel[x_ /; NumericQ[x] && x == 0] := "CodeCapacity"
measurementLevel[_] := "Phenomenological"

fromRates[_List, _, _, measurementError_ /; ! probabilityQ[measurementError]] :=
    qecFailure["InvalidArguments", QECNoiseModel::readout, measurementError]

fromRates[rates_List ? validRatesQ, name_, params_, measurementError_ : 0] := QECNoiseModel[<|
    "Probabilities" -> rates,
    "Name" -> name,
    "Parameters" -> params,
    "Level" -> measurementLevel[measurementError],
    "MeasurementError" -> measurementError
|>]

fromRates[rates_List, __] := qecFailure["InvalidArguments", QECNoiseModel::rates, rates]

(* Whether every rate a noise record carries is one a physical channel can have.  The
   objects that hold a noise record ask it, so that a rate made impossible by
   substitution is refused in them as it is in the noise model itself. *)
noiseValidQ[a_Association] :=
    (! KeyExistsQ[a, "Probabilities"] || validRatesQ[a["Probabilities"]]) &&
    probabilityQ[Lookup[a, "MeasurementError", 0]] &&
    AllTrue[Values[Lookup[a, "Rates", <||>]], probabilityQ]

(* A model is checked again whenever it is evaluated, so one whose rates were made
   invalid by substitution, as "BitFlip"[p] /. p -> 2, is refused before it is used. *)
QECNoiseModel[a_Association] /; KeyExistsQ[a, "Probabilities"] && ! validRatesQ[a["Probabilities"]] :=
    qecFailure["InvalidArguments", QECNoiseModel::rates, a["Probabilities"]]
QECNoiseModel[a_Association] /; KeyExistsQ[a, "MeasurementError"] && ! probabilityQ[a["MeasurementError"]] :=
    qecFailure["InvalidArguments", QECNoiseModel::readout, a["MeasurementError"]]
QECNoiseModel[a_Association] /; KeyExistsQ[a, "Rates"] && AssociationQ[a["Rates"]] && ! AllTrue[Values[a["Rates"]], probabilityQ] :=
    qecFailure["InvalidArguments", QECNoiseModel::circuitprob, a["Rates"]]

(* The named single-qubit channels: name -> its {pI, pX, pY, pZ} as a function of p.
   One rule per name is generated from the table, each with the literal name as its
   head, so they are the same four rules as if written out. *)
$namedNoiseRates = <|
    "Depolarizing" -> ({1 - #, #/3, #/3, #/3} &),
    "BitFlip" -> ({1 - #, #, 0, 0} &),
    "PhaseFlip" -> ({1 - #, 0, 0, #} &),
    "BitPhaseFlip" -> ({1 - #, 0, #, 0} &)
|>;

KeyValueMap[
    Function[{name, rates},
        QECNoiseModel[name[p_ : $QECNoiseDefaultRate], opts : OptionsPattern[]] :=
            fromRates[rates[p], name, {p}, OptionValue[QECNoiseModel, {opts}, "MeasurementError"]]
    ],
    $namedNoiseRates
];

(* Circuit level.  A single number spreads the same rate over every location
   except idling, which stays at zero until the emitter produces parallel layers
   to idle in; an Association sets them one by one.  Missing keys are zero, so
   QECNoiseModel["Circuit"[<|"Measurement" -> q|>]] is a clean way to ask what
   readout noise alone does. *)
QECNoiseModel["Circuit"[p : _ ? (! AssociationQ[#] && (NumericQ[#] || ! FreeQ[#, _Symbol]) &) : $QECNoiseDefaultRate]] :=
    QECNoiseModel["Circuit"[<|"OneQubit" -> p, "TwoQubit" -> p, "Measurement" -> p, "Reset" -> p, "Idle" -> 0|>]]

QECNoiseModel["Circuit"[]] := QECNoiseModel["Circuit"[$QECNoiseDefaultRate]]

QECNoiseModel["Circuit"[rates_Association]] /; ContainsOnly[Keys[rates], $QECCircuitLocations] &&
    ! AllTrue[Values[rates], probabilityQ] :=
    qecFailure["InvalidArguments", QECNoiseModel::circuitprob, rates]

QECNoiseModel["Circuit"[rates_Association]] /; ContainsOnly[Keys[rates], $QECCircuitLocations] := QECNoiseModel[<|
    "Name" -> "Circuit",
    "Level" -> "Circuit",
    "Rates" -> AssociationMap[Lookup[rates, #, 0] &, $QECCircuitLocations],
    "Parameters" -> freeSymbols[Values[rates]]
|>]

QECNoiseModel["Circuit"[rates_Association]] :=
    qecFailure["InvalidArguments", QECNoiseModel::circuitrates, $QECCircuitLocations, rates]

(* A bare name is its default member; options pass through. *)
QECNoiseModel[name_String, opts : OptionsPattern[]] /; MemberQ[$QECNoiseNames, name] := QECNoiseModel[name[], opts]

(* The old form, the rate after the name, says where it goes now. *)
QECNoiseModel[name_String, rate : Except[_Rule | _RuleDelayed], rest___] /; MemberQ[$QECNoiseNames, name] := qecFailure[
    "InvalidArguments", QECNoiseModel::oldform,
    "QECNoiseModel[" <> StringRiffle[Prepend[ToString[#, InputForm] & /@ {rest}, ToString[name[rate], InputForm]], ", "] <> "]",
    "QECNoiseModel[" <> StringRiffle[ToString[#, InputForm] & /@ {name, rate, rest}, ", "] <> "]"
]

QECNoiseModel["Circuit"[spec___], ___] :=
    qecFailure["InvalidArguments", QECNoiseModel::circuitrates, $QECCircuitLocations, {spec}]

QECNoiseModel[name_String[args___], ___] /; MemberQ[$QECNoiseNames, name] :=
    qecFailure["InvalidArguments", QECNoiseModel::invalidArgs, Defer[name[args]]]

QECNoiseModel[name_String[args___], ___] :=
    qecFailure["InvalidName", QECNoiseModel::invalidName, Defer[name[args]], StringRiffle[$QECNoiseNames, ", "]]

QECNoiseModel[name_String, ___] /; ! MemberQ[{"Properties"}, name] :=
    qecFailure["InvalidName", QECNoiseModel::invalidName, name, StringRiffle[$QECNoiseNames, ", "]]

QECNoiseModel[rates_Association, opts : OptionsPattern[]] /; ContainsOnly[Keys[rates], {"I", "X", "Y", "Z"}] :=
    With[{px = Lookup[rates, "X", 0], py = Lookup[rates, "Y", 0], pz = Lookup[rates, "Z", 0]},
        fromRates[
            {Lookup[rates, "I", 1 - px - py - pz], px, py, pz},
            "Pauli",
            freeSymbols[{px, py, pz}],
            OptionValue[QECNoiseModel, {opts}, "MeasurementError"]
        ]
    ]

QECNoiseModel[rates : {_, _, _, _}, opts : OptionsPattern[]] := fromRates[
    rates, "Pauli",
    freeSymbols[rates],
    OptionValue[QECNoiseModel, {opts}, "MeasurementError"]
]

(* From a QuantumChannel.  A one-qubit channel is Pauli noise exactly when its chi
   matrix in the Pauli basis is diagonal; the diagonal is then q_s = Sum_k |Tr(s K_k)|^2/4,
   and the check that the Pauli mixture with those weights has the same superoperator
   as the channel is what makes the conversion a statement rather than a projection.
   A non-Pauli channel (amplitude damping is the usual one) is refused: its effect on a
   stabilizer code is not a distribution over Paulis, and forcing it into one -- the
   Pauli twirl -- is a modelling choice the caller should make on purpose.

   q_I is taken as 1 - q_X - q_Y - q_Z rather than read off the same way.  For a
   trace-preserving channel the two agree, and the difference is only in how they
   look: the trace of a symbolic Kraus operator comes back as Abs[1 - u - w] where the
   complement stays a polynomial. *)
QECNoiseModel::notpauli = "`1` is not a one-qubit Pauli channel; only Pauli noise has a description on a stabilizer code. Twirl it first if its Pauli approximation is what you want.";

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
        DeleteCases[Cases[rest, s_Symbol /; ! NumericQ[s], {0, Infinity}], z | Indeterminate | Undefined | True | False | Null | None | All | Automatic]
    ]
]

channelSuperoperator[ks_List] := Total[KroneckerProduct[#, Conjugate[#]] & /@ ks]

channelPauliProbabilities[qc_] := krausPauliRates[channelKraus[qc]]

(* One-qubit Kraus operators only; anything else has no Pauli rates. *)
krausPauliRates[ks_List /; MatchQ[Dimensions[ks], {_, 2, 2}]] := With[
    {assume = And @@ (0 <= # <= 1 & /@ freeSymbols[ks])},
    {q = Function[s, Chop @ Simplify[ComplexExpand[Total[Abs[Tr[s . #]]^2 & /@ ks] / 4], assume]] /@ Rest[$channelPaulis]},
    {rates = Prepend[q, Simplify[1 - Total[q], assume]]},
    If[pauliMixtureQ[ks, rates, assume], rates, $Failed]
]

krausPauliRates[_] := $Failed

(* The Pauli mixture with these weights has the channel's superoperator. *)
pauliMixtureQ[ks_List, rates_List, assume_] := AllTrue[
    Flatten @ ComplexExpand[channelSuperoperator[ks] - channelSuperoperator[MapThread[Sqrt[#1] #2 &, {rates, $channelPaulis}]]],
    PossibleZeroQ[Chop[Simplify[#, assume]]] &
]

QECNoiseModel[qc_Wolfram`QuantumFramework`QuantumChannel, opts : OptionsPattern[]] := Replace[
    channelPauliProbabilities[qc], {
        rates_List :> QECNoiseModel[rates, opts],
        _ :> qecMessageFailure[QECNoiseModel::notpauli, qc]
    }
]


(* ---- equality ---- *)

(* Two noise models are equal when they put the same probabilities on the same
   locations, whatever they are called: a depolarizing model and the Pauli rates it
   stands for are the same noise. *)
(* The numbers that define a model: its rates, per location at the circuit level and
   per Pauli below it, then the readout error (0 when the model has none). *)
noiseRateValues[a_Association] /; a["Level"] === "Circuit" := Values[a["Rates"]]
noiseRateValues[a_Association] := a["Probabilities"]

noiseNumbers[a_Association] := Append[noiseRateValues[a], noiseMeasurementError[a]]

noiseEqualQ[n1_Association, n2_Association] := n1 === n2 ||
    (n1["Level"] === n2["Level"] && AllTrue[noiseNumbers[n1] - noiseNumbers[n2], PossibleZeroQ])

QECNoiseModel /: Equal[n1_QECNoiseModel, n2_QECNoiseModel] := noiseEqualQ[First[n1], First[n2]]
QECNoiseModel /: Unequal[n1_QECNoiseModel, n2_QECNoiseModel] := ! Equal[n1, n2]


(* ---- accessors ---- *)

noiseProbabilities[QECNoiseModel[a_Association]] := noiseProbabilities[a]
noiseProbabilities[a_Association] := a["Probabilities"]

(* The readout error counts: numeric data noise with a symbolic readout is symbolic. *)
noiseSymbolicQ[a_Association] := ! AllTrue[noiseNumbers[a], NumericQ]

(* The free symbols the rates depend on.  "Parameters" holds the rate as given, which
   for "Depolarizing"[2 p] is 2 p, not p. *)
noiseVariables[a_Association] := freeSymbols[noiseNumbers[a]]

(* The physical error rates of the model: the probability that a qubit suffers any
   Pauli error and the readout error, or the rate of each circuit location. *)
noisePhysicalRates[a_Association] /; a["Level"] === "Circuit" := Values[a["Rates"]]
noisePhysicalRates[a_Association] := {1 - First[a["Probabilities"]], noiseMeasurementError[a]}

(* Where a symbolic model is read when a decoder has to be fixed: every free symbol
   set to one value t, the smallest t > 0 at which some physical error rate equals
   the target r, $QECDecoderProbeRate unless given; for rates that grow from 0 this
   is where the largest of them reaches r.  The target is a point on the physical
   rate, not on the symbol, so "Depolarizing"[2 p], "Depolarizing"[p^2] and
   "Depolarizing"[1000 p] are all read where a qubit fails with probability r, as
   "Depolarizing"[p] is.  A rate that never equals r, or that cannot be inverted in closed form,
   falls back to t = r, as does a rate whose solutions are a family indexed by an
   integer. *)
noiseProbeRules[a_Association, _ : None] /; noiseVariables[a] === {} := {}
noiseProbeRules[a_Association, r_ : $QECDecoderProbeRate] := rateProbeRules[noisePhysicalRates[a], noiseVariables[a], r]

(* The same for any list of physical rates in the given symbols. *)
rateProbeRules[_List, {}, _] := {}
rateProbeRules[rates_List, vars_List, r_] := Module[{t},
    Thread[vars -> Replace[
        closedFormRoots[Or @@ Thread[(Select[rates, ! FreeQ[#, Alternatives @@ vars] &] /. Thread[vars -> t]) == r] && t > 0, t, Infinity],
        {{} | _Missing -> r, roots_List :> First[roots]}
    ]]
]

noiseLevel[QECNoiseModel[a_Association]] := noiseLevel[a]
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
    noiseProfileProbability[a, pauliQubits[v], pauliProfile[v]]
]

(* {number of X, number of Y, number of Z} of a Pauli row. *)
(* {#X, #Y, #Z} *)
pauliProfile[v_List] := With[{pairs = Transpose[xzParts[v]]},
    Count[pairs, #] & /@ {{1, 0}, {1, 1}, {0, 1}}
]


(* ---- sampling ---- *)

(* count independent n-qubit errors, as Pauli rows.  Drawn per qubit in one
   RandomChoice call rather than qubit by qubit: the sampled route exists for the
   codes too big to enumerate, so it has to be cheap. *)
noiseSampleRows[a_Association, n_Integer, count_Integer] := With[
    {draws = RandomChoice[a["Probabilities"] -> {{0, 0}, {1, 0}, {1, 1}, {0, 1}}, {count, n}]},
    Join[draws[[All, All, 1]], draws[[All, All, 2]], ConstantArray[0, {count, 1}], 2]
]


(* ---- properties ---- *)

$noiseProperties = {
    "Probabilities", "Name", "Parameters", "Level", "MeasurementError", "Rates",
    "SymbolicQ", "MeanWeight", "ErrorProbability", "RandomError", "RandomErrors",
    "QuantumChannel", "Properties"
};

QECNoiseModel[_Association]["Properties"] := $noiseProperties

QECNoiseModel[a_Association]["Probabilities"] := Lookup[a, "Probabilities",
    Message[QECNoiseModel::wronglevel, "Circuit", "Probabilities", "code-capacity or phenomenological"];
    Missing["NotAvailable", "Probabilities"]
]
QECNoiseModel[a_Association]["Name"] := a["Name"]
QECNoiseModel[a_Association]["Parameters"] := a["Parameters"]
QECNoiseModel[a_Association]["SymbolicQ"] := noiseSymbolicQ[a]
QECNoiseModel[a_Association]["Level"] := noiseLevel[a]
QECNoiseModel[a_Association]["MeasurementError"] := noiseMeasurementError[a]
QECNoiseModel[a_Association]["Rates"] := noiseCircuitRates[a]

(* Expected number of qubits hit, per qubit. *)
QECNoiseModel[a_Association]["MeanWeight"] := Total[Rest[a["Probabilities"]]]

QECNoiseModel[a_Association]["ErrorProbability", pauli_] := noiseErrorProbability[a, pauli]

QECNoiseModel[a_Association]["RandomError", n_Integer] :=
    pauliString[First[noiseSampleRows[a, n, 1]]]

QECNoiseModel[a_Association]["RandomErrors", n_Integer, count_Integer] :=
    pauliString /@ noiseSampleRows[a, n, count]

(* The engine's own channel, for the qubits given: this is how the model reaches
   PauliStabilizer states, where qc[ps] returns the {probability, state} mixture.

   Mind the depolarizing convention.  The engine's QuantumChannel["Depolarizing"[q]]
   has Kraus coefficients Sqrt[1 - 3q/4] and Sqrt[q]/2, i.e. it leaves the qubit alone
   with probability 1 - 3q/4 and applies each of X, Y, Z with probability q/4.  This
   model says "something happens with probability p, and it is X, Y or Z with equal
   odds", so p = 3q/4 and the engine's parameter is q = 4p/3.  Passing p straight
   through would quietly simulate a weaker channel than the one asked for. *)
noiseChannelName["Depolarizing", p_] := "Depolarizing"[4 (1 - p[[1]]) / 3]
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

QECNoiseModel[a_Association]["QuantumChannel", qubits_ : {1}] := Replace[
    noiseChannelName[a["Name"], a["Probabilities"]], {
        _Missing :> noiseGeneralChannel[a["Probabilities"], Flatten[{qubits}]],
        spec_ :> Wolfram`QuantumFramework`QuantumChannel[spec, qubits]
    }
]



(* ---- formatting ---- *)

QECNoiseModel /: MakeBoxes[obj : QECNoiseModel[a_Association] /; KeyExistsQ[a, "Probabilities"], form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECNoiseModel,
        obj,
        BarChart[Replace[Rest[a["Probabilities"]], _Symbol -> 0.3, {1}], ChartLabels -> {"X", "Y", "Z"},
            ImageSize -> {Automatic, 34}, Axes -> False, ChartStyle -> RGBColor[0.15, 0.5, 0.65]],
        {
            BoxForm`SummaryItem[{"Model: ", a["Name"]}],
            BoxForm`SummaryItem[{"Level: ", noiseLevel[a]}],
            BoxForm`SummaryItem[{"Symbolic: ", noiseSymbolicQ[a]}]
        },
        {
            BoxForm`SummaryItem[{"P(I): ", a["Probabilities"][[1]]}],
            BoxForm`SummaryItem[{"P(X): ", a["Probabilities"][[2]]}],
            BoxForm`SummaryItem[{"P(Y): ", a["Probabilities"][[3]]}],
            BoxForm`SummaryItem[{"P(Z): ", a["Probabilities"][[4]]}],
            If[noiseLevel[a] === "CodeCapacity", Nothing,
                BoxForm`SummaryItem[{"Readout error: ", noiseMeasurementError[a]}]]
        },
        form,
        "Interpretable" -> False
    ]

(* Replace at level 1, not ReplaceAll.  A symbolic rate has to be swapped for a number
   before BarChart sees it, but ReplaceAll rewrites heads too and List is itself a
   Symbol, so {p, 0, 0} /. _Symbol -> 0.3 gives 0.3[0.3, 0, 0] and the chart fails to
   render.  The numbers listed under the chart are always the real ones. *)

QECNoiseModel /: MakeBoxes[obj : QECNoiseModel[a_Association] /; KeyExistsQ[a, "Rates"], form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECNoiseModel,
        obj,
        BarChart[Replace[Values[a["Rates"]], _Symbol -> 0.3, {1}], ChartLabels -> Keys[a["Rates"]],
            ImageSize -> {Automatic, 34}, Axes -> False, ChartStyle -> RGBColor[0.15, 0.5, 0.65]],
        {
            BoxForm`SummaryItem[{"Model: ", a["Name"]}],
            BoxForm`SummaryItem[{"Level: ", "Circuit"}],
            BoxForm`SummaryItem[{"Symbolic: ", noiseSymbolicQ[a]}]
        },
        KeyValueMap[BoxForm`SummaryItem[{# <> ": ", #2}] &, a["Rates"]],
        form,
        "Interpretable" -> False
    ]
