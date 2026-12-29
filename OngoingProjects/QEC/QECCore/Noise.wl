(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[$QECNoiseNames]

PackageScope[noiseSymbolicQ]
PackageScope[noiseVariables]
PackageScope[indexedVariableQ]
PackageScope[exactDecimals]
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
PackageScope[noiseQ]
PackageScope[noiseRecord]
PackageScope[noiseDescription]
PackageScope[harmfulProbability]
PackageScope[atPoint]
PackageScope[onCoefficients]
PackageScope[decimalQ]
PackageScope[withNoise]
PackageScope[depolarizingWeight]
PackageScope[noiseNumbers]
PackageScope[noiseMeasurementError]
PackageScope[noiseCircuitRates]
PackageScope[$QECNoiseLevels]
PackageScope[$QECCircuitLocations]
PackageScope[krausChannel]
PackageScope[$channelPaulis]


(* ============================================================================ *)
(* Noise.                                                                       *)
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

QECCode::datanoise = "Noise at the places of a circuit gives no probability for an error of the data by itself; `1` needs noise on the data qubits.";
$QECNoiseNames::usage = "$QECNoiseNames lists the names of noise.\nThe noise of a calculation is given by its description. \"Depolarizing\"[p], \"BitFlip\"[p], \"PhaseFlip\"[p] and \"BitPhaseFlip\"[p] are independent identical Pauli errors on the data qubits, with perfect checks (code-capacity level); a bare name takes p = 1/100.\n<|\"X\" -> px, \"Y\" -> py, \"Z\" -> pz|> gives the three probabilities, and a one-qubit Pauli QuantumChannel gives its own.\n{noise, \"MeasurementError\" -> q} adds check outcomes that are misreported with probability q (phenomenological level).\n\"Circuit\"[p] puts depolarizing noise on every gate, measurement and reset of the syndrome-extraction circuit at rate p; \"Circuit\"[<|\"OneQubit\" -> p1, ...|>] sets the locations separately (circuit level).\nThe rates may be symbolic, in which case the results are exact expressions in them.";

QECCode::rates = "Pauli error probabilities must each lie between 0 and 1 and sum to 1; got `1`.";
QECCode::readout = "The readout error `1` is not a probability between 0 and 1.";
QECCode::circuitprob = "Circuit-level rates must lie between 0 and 1; got `1`.";
QECCode::noisename = "`1` is not a kind of noise. The names are `2`.";
QECCode::noiseargs = "The noise `1` takes one argument, its rate.";
QECCode::circuitrates = "Circuit-level rates must be given as a number or an Association over `1`; got `2`.";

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

(* WHAT A NOISE DESCRIPTION IS.  Noise on the data: a named channel with its rate, as
   "Depolarizing"[p]; the probabilities <|"X" -> px, "Y" -> py, "Z" -> pz|>, or {pI, pX, pY, pZ};
   or a one-qubit Pauli QuantumChannel.  The same with wrong check results: {that,
   "MeasurementError" -> q}.  Noise at every place of the circuit: "Circuit"[p], or
   "Circuit"[<|"TwoQubit" -> p, ...|>].  A bare name takes the default rate. *)
noiseQ[_Wolfram`QuantumFramework`QuantumChannel | _String | _String[___]] := True
noiseQ[a_Association] := KeyExistsQ[a, "Level"] || ContainsOnly[Keys[a], {"I", "X", "Y", "Z"}]
noiseQ[probabilities : {_, _, _, _}] := NoneTrue[probabilities, MatchQ[_Rule | _RuleDelayed | _List]]
noiseQ[{spec_, (Rule | RuleDelayed)["MeasurementError", _]}] := noiseQ[spec]
noiseQ[f_] := FailureQ[f]

(* THE ONE READING of a description: the record every calculation takes, or the failure that
   says what is wrong with it.  A failure given in place of a description is passed on, and a
   record is checked again, since a value may have been put in for one of its symbols. *)
noiseRecord[f_ ? FailureQ] := f
noiseRecord[a_Association] /; KeyExistsQ[a, "Level"] := checkedNoise @
    If[KeyExistsQ[a, "Probabilities"], MapAt[roundedRates, a, "Probabilities"], a]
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
describedAs[KeyValuePattern[{"Name" -> name_, "Parameters" -> {p_}}]] /; KeyExistsQ[$namedNoiseRates, name] := name[p]
describedAs[a_Association] := AssociationThread[{"I", "X", "Y", "Z"}, a["Probabilities"]]

(* one rate at every place of the circuit, except waiting *)
uniformRates[p_] := <|"OneQubit" -> p, "TwoQubit" -> p, "Measurement" -> p, "Reset" -> p, "Idle" -> 0|>

(* A number given as a probability lies in [0, 1].  A symbolic one cannot be checked
   here and is taken on trust, which is the whole point of allowing it.  Infinity and
   Indeterminate are not numbers to NumericQ and are not probabilities either. *)
probabilityQ[x_] := FreeQ[x, _DirectedInfinity | Indeterminate] && (! NumericQ[x] || TrueQ[Im[x] == 0 && 0 <= Re[x] <= 1])

(* A rate that is the number zero, exact or decimal: what it belongs to never happens.  A
   symbolic rate is never taken as zero. *)
zeroRateQ[x_] := NumericQ[x] && x == 0

(* Each numeric weight is a probability and the four sum to one.  A symbolic total
   is refused only when it is provably not one, as 1 + p is; a total that merely
   cannot be simplified to one is taken on trust. *)
validRatesQ[rates : {_, _, _, _}] := AllTrue[rates, probabilityQ] &&
    (TrueQ[Total[rates] == 1] || ! NumericQ[Total[rates]] && negligibleQ[Total[rates] - 1, If[FreeQ[rates, _Real], 0, $channelRounding]])

(* Zero for all values of the symbols, or no larger than a rounding wherever it is looked at
   with every symbol between 0 and 1, on every scale from the ends of the range.  The size of a
   coefficient does not tell, since 10^-26 Exp[60 q] is not small. *)
negligibleQ[x_, rounding_] := PossibleZeroQ[x] || ! FreeQ[x, $switchingHeads] && zeroOnPiecesQ[x] || rounding > 0 && With[
    {values = Select[atPoint[exactDecimals[x], #] & /@ rangePoints[freeSymbols[x]], NumericQ]},
    values =!= {} && AllTrue[values, Abs[#] <= rounding &]
]

(* Whether an expression that switches is zero on each of its pieces: 1 - Piecewise[...] and the
   complement written as one Piecewise may differ in the form of their conditions. *)
zeroOnPiecesQ[x_] := With[{inside = And @@ (0 <= # <= 1 & /@ freeSymbols[x])},
    PossibleZeroQ[Simplify[PiecewiseExpand[exactDecimals[x], inside], inside]]]

(* An exact expression at a point, to 100 digits, with room for 100 more on the way and no
   further: one plus Exp[-10^16] would otherwise be given all its digits. *)
atPoint[x_, point_] := Block[{$MaxPrecision = 200},
    N[Replace[x, {Power[E, y_] :> boundedExp[y], (f : $smoothAtZero)[y_] :> valueNearZero[f, y]}, {0, Infinity}] /. point, 100]]

(* Close to zero these functions are the first term of their series.  It is taken below 10^-1000,
   where the function itself would be worked out with as many digits as there are zeros after
   the decimal point: 10^10 of them for Cos[10^-10^10]. *)
$smoothAtZero = Cos | Sec | Cosh | Sech | Sinc | ArcCos | ArcCot | Erfc | LogisticSigmoid | Sin | Tan | Sinh | Tanh | ArcSin | ArcTan | ArcSinh | ArcTanh | Erf;
valueNearZero[f_, y_ ? NumericQ] := Which[! TrueQ[Abs[y] < 10^-1000], f[y], f[0] === 0, f'[0] y, True, f[0]]
tinyAsZero[y_ ? NumericQ] := If[TrueQ[Abs[y] < 10^-1000], 0, y]

(* An exponential, zero where it is below the smallest number there is, and one where its
   argument is below 10^-1000. *)
boundedExp[y_ ? NumericQ] := If[Re[y] < -10^12, 0, Exp[N[tinyAsZero[y], 100]]]
boundedExp[y_Interval] := Interval @@ (Replace[List @@ y, {low_, high_} :> {boundedLimit[low, 0], boundedLimit[high, Exp[-N[10^12, 100]]]}, {1}])

(* An end of the range of an exponential.  Below the smallest number there is, the lower end is
   zero and the upper end is that number, so that the range still holds every value. *)
boundedLimit[y : Infinity | -Infinity, _] := Exp[y]
boundedLimit[y_, below_] := If[y < -10^12, below, Exp[N[y, 100]]]

(* Points next to the corners of the unit cube, for up to six symbols, 60 points inside it,
   spread by the fractional parts of multiples of square roots of primes, and such points
   drawn towards either end by each power of ten down to 10^-19, for a time in seconds that
   matters in nanoseconds.  To 100 digits, so that large terms that cancel leave the small
   difference. *)
rangePoints[vars_List] := With[{inside = Table[N[FractionalPart[k Sqrt[Prime[i]]], 100], {k, 60}, {i, Length[vars]}]},
    Thread[vars -> #] & /@ Join[
        If[Length[vars] <= 6, N[Tuples[{10^-6, 1 - 10^-6}, Length[vars]], 100], {}],
        inside,
        Catenate @ Table[With[{x = 10^-e inside[[3 e + {0, 1, 2}]]}, Join[x, 1 - x]], {e, 19}]
    ]
]

(* A readout error of zero, exact or a machine number, is the code-capacity level;
   anything else, symbolic included, is phenomenological. *)
measurementLevel[_ ? zeroRateQ] := "CodeCapacity"
measurementLevel[_] := "Phenomenological"

(* what f makes of the record of a description, or the failure of the description *)
withNoise[spec_, f_] := ofRecord[f, noiseRecord[spec]]
ofRecord[f_, a_Association] := f[a]
ofRecord[_, failure_] := failure

(* The record of independent Pauli noise on each data qubit, with its readout error;
   $noReadout stands for a readout error that was not given. *)
dataNoise[rates_List, name_, params_, $noReadout] := dataNoise[rates, name, params, 0]
dataNoise[rates_List, name_, params_, measurementError_] := checkedNoise[<|
    "Probabilities" -> roundedRates[rates, numberRounding[1.]],
    "Name" -> name,
    "Parameters" -> params,
    "Level" -> measurementLevel[measurementError],
    "MeasurementError" -> measurementError
|>]

(* THE ONE CHECK of a record: the first of its numbers that no physical channel can have, or
   None.  The objects that hold a record ask it too, so that a rate made impossible by
   substitution is refused in them as in the description itself. *)
noiseFault[a_Association] := Which[
    ! probabilityQ[noiseMeasurementError[a]], "readout" -> noiseMeasurementError[a],
    KeyExistsQ[a, "Probabilities"] && ! validRatesQ[a["Probabilities"]], "rates" -> a["Probabilities"],
    ! AllTrue[Values[noiseCircuitRates[a]], probabilityQ], "circuitprob" -> a["Rates"],
    True, None
]
noiseValidQ[a_Association] := noiseFault[a] === None

checkedNoise[a_Association] := Replace[noiseFault[a], {
    None :> a,
    ("readout" -> x_) :> qecFailure["InvalidArguments", QECCode::readout, x],
    ("rates" -> x_) :> qecFailure["InvalidArguments", QECCode::rates, x],
    ("circuitprob" -> x_) :> qecFailure["InvalidArguments", QECCode::circuitprob, x]
}]

(* Decimal rates beyond 0 or 1 by the rounding of the terms they come from, such as the
   -2.8 10^-17 that 1 - 0.63 q - 0.37 q may give at q = 1, are 0 or 1: a probability can be
   nothing else there.  And when the four, each worked out by itself, add up to one only to
   their rounding, the largest of the decimal ones is one minus the others.  A small rate,
   which is positive, stays what it is, and exact rates are never touched.  A decimal given
   to a stated number of digits is off by no more than those say.  A machine number does not
   tell what it was worked out from: the rounding allowed it is that of a sum of terms up to
   one, or, in a record, $channelRounding, since it may come from a channel. *)
roundedRates[rates_] := roundedRates[rates, $channelRounding]
roundedRates[rates_, machineRounding_] := If[
    MatchQ[rates, {Repeated[_ ? NumericQ, {4}]}] && ! FreeQ[rates, _Real] && ! validRatesQ[rates],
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

(* From a QuantumChannel.  A one-qubit channel is Pauli noise exactly when its chi
   matrix in the Pauli basis is diagonal; the diagonal is then q_s = Sum_k |Tr(s K_k)|^2/4,
   and the check that every other entry of the matrix vanishes and that the diagonal adds up
   to one is what makes the conversion a statement rather than a projection.
   A non-Pauli channel (amplitude damping is the usual one) is refused: its effect on a
   stabilizer code is not a distribution over Paulis, and forcing it into one -- the
   Pauli twirl -- is a modelling choice the caller should make on purpose.

   q_I is taken as 1 - q_X - q_Y - q_Z rather than read off the same way.  For a
   trace-preserving channel the two agree, and the difference is only in how they
   look: the trace of a symbolic Kraus operator comes back as Abs[1 - u - w] where the
   complement stays a polynomial. *)
QECCode::digits = "An entry of the Kraus operators of `1` is known to fewer than about 12 decimal places, too few to tell a weak error or a coherence from rounding. Give the entries exactly or with more digits.";

QECCode::notpauli = "`1` is not a one-qubit Pauli channel; only Pauli noise has a description on a stabilizer code. Twirl it first if its Pauli approximation is what you want.";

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

decimalQ[expr_] := ! FreeQ[expr, _Real] && ! FreeQ[expr /. x_ ? indexedVariableQ -> 0, _Real]

(* f of an expression with its variables set aside, so that an index such as the 1 of p[1]
   is not taken for one of its numbers. *)
onCoefficients[f_, expr_] := With[{vars = Select[freeSymbols[Normal[expr, Association]], indexedVariableQ]},
    If[vars === {}, f[expr], With[{names = Table[Unique["v"], Length[vars]]},
        f[expr /. Thread[vars -> names]] /. Thread[names -> vars]]]]

channelPauliProbabilities[qc_] := krausPauliRates[channelKraus[qc]]

(* One-qubit Kraus operators only; anything else has no Pauli rates.  Operators that switch,
   as a pulse does, have to be Pauli noise between every two switches: a point or a proof
   for the whole range may pass over a short pulse. *)
krausPauliRates[given_List /; MatchQ[Dimensions[given], {_, 2, 2}]] := With[{ks = given /. x : (If | Which)[___] :> PiecewiseExpand[x]},
    {switched = switchBranches[ks]},
    If[Length[switched] > 1 && ! AllTrue[switched, writtenPauliRates @@ # =!= $Failed &], $Failed, writtenPauliRates[ks, True]]]
krausPauliRates[_] := $Failed

writtenPauliRates[ks_List, region_] := Which[
    decimalKrausQ[ks], decimalPauliRates[ks],
    FreeQ[ks, _Real | _Complex ? InexactNumberQ], exactPauliRates[ks, region],
    True, mixedPauliRates[ks, region]
]

(* The forms that operators take, each with the region where they take it: one for every way
   to choose a piece of each switch by symbols between 0 and 1.  Only a region
   that is shown to be empty is left out.  A step whose value at the jump is not defined is
   read as the one that has a value there. *)
$switchingHeads = Piecewise | UnitStep | HeavisideTheta | HeavisidePi | UnitBox | UnitTriangle | HeavisideLambda | Ramp | Boole | If | Which | Sign | Max | Min | Clip | Floor | Ceiling | Round | FractionalPart | IntegerPart | Mod | KroneckerDelta | DiscreteDelta | Abs | RealAbs | SquareWave | SawtoothWave | TriangleWave;

switchBranches[ks_List] /; FreeQ[ks, $switchingHeads] := {{ks, True}}
switchBranches[ks_List] := With[
    {vars = freeSymbols[ks]},
    {inside = And @@ (0 <= # <= 1 & /@ vars)},
    {pieces = ks /. {HeavisideTheta -> UnitStep, HeavisidePi -> UnitBox, HeavisideLambda -> UnitTriangle} /.
        x : ($switchingHeads)[___] :> piecesOf[x, inside]},
    choosePieces[vars][pieces, inside]
]

(* A modulus keeps its argument as it is written: a short pulse expanded into powers of the time
   is a product of numbers beyond the range there is. *)
piecesOf[x_, inside_] := With[{expanded = PiecewiseExpand[x, inside]},
    Replace[x, {(Abs | RealAbs)[u_] /; FreeQ[u, $switchingHeads] && Head[expanded] === Piecewise :> Piecewise[{{- u, u < 0}}, u], _ -> expanded}]]

(* The innermost switch is settled first, so that no condition has a switch in it.  A piece holds
   where its condition does and none before it did, and the last one in what is left. *)
choosePieces[vars_][ks_, region_] := Replace[FirstCase[ks, _Piecewise, None, {0, Infinity}], {
    None :> {{ks, region}},
    switch : HoldPattern[Piecewise[choices_, other_ : 0]] :> With[
        {split = FoldPairList[
            {reducedRegion[vars][#1 && #2], outsideRegion[vars][#1, #2]} &,
            region, Append[choices[[All, 2]], True]]},
        Catenate[MapThread[
            If[#2 === False, {}, choosePieces[vars][ks /. switch -> #1, #2]] &,
            {Append[choices[[All, 1]], other], split}]]]
}]

(* What is left of a region outside a condition, one alternative of the condition at a time:
   the negation of twenty intervals at once would be written out in 3^20 cases. *)
outsideRegion[_][_, True] := False
outsideRegion[vars_][region_, condition_] := Fold[reducedRegion[vars][#1 && ! #2] &, region, If[Head[condition] === Or, List @@ condition, {condition}]]

(* A region written with as few conditions as can be found soon, or as it is. *)
reducedRegion[vars_][region_] := With[{exact = exactDecimals[region]},
    Replace[TimeConstrained[Reduce[exact, vars, Reals], 3, exact], _Reduce -> exact]]

(* Exact operators, the symbols being rates between 0 and 1: the channel is Pauli noise when
   the Pauli mixture with the weights q_s has its superoperator.  A coherence that is seen at one
   point settles that it is not, with no proof to look for. *)
exactPauliRates[ks_List, region_] := If[coherentSomewhereQ[ks, region], $Failed, provenPauliRates[ks, region]]

coherentSomewhereQ[ks_List, region_] := freeSymbols[ks] =!= {} && With[{parts = channelParts[ks]},
    AnyTrue[regionPoints[region, freeSymbols[ks], ks], AnyTrue[Rest[channelNumbers[atPoint[parts, #]]], TrueQ[Abs[#] > 10^-20] &] &]]

provenPauliRates[ks_List, region_] := With[
    {assume = region && And @@ (0 <= # <= 1 & /@ freeSymbols[ks])},
    {q = Function[s, Simplify[ComplexExpand[Total[Abs[Tr[s . #]]^2 & /@ ks] / 4], assume]] /@ Rest[$channelPaulis]},
    {rates = Prepend[q, Simplify[1 - Total[q], assume]]},
    If[pauliMixtureQ[ks, rates, assume], rates, $Failed]
]

(* Points at smooth pulses, which may lie between the others.  In each symbol a pulse is looked
   for where an exponent such as -(t - 0.5)^2/10^-8, or the base of a high power, is stationary;
   where an exponent or the argument of a modulus or a hyperbolic function is zero, which is
   the edge of a pulse; and half way between two such places.  The others are at a few inner
   values to begin with, and then at the pulses found, one more symbol at each step.  Added to
   them are the places where an exponent is stationary in all the symbols together. *)
pulsePoints[ks_List] := pulsePoints[ks, {}]
pulsePoints[ks_List, starts_List] := With[
    {vars = freeSymbols[ks], exact = exactDecimals[ks]},
    {exponents = Cases[exact, Power[_ ? NumericQ, u_] :> u, {0, Infinity}],
     bases = Cases[exact, Power[b_, n_ ? NumericQ] /; Abs[n] >= 50 :> b, {0, Infinity}],
     arguments = Cases[exact, (Abs | RealAbs | Sech | Tanh | Cosh | Sinh | Coth | Csch | Erf | Erfc | ArcTan | LogisticSigmoid)[u_] :> u, {0, Infinity}]},
    If[ vars === {} || Join[exponents, bases, arguments] === {}, {},
        With[{equations = AssociationMap[Function[s, DeleteCases[DeleteDuplicates[Join[D[Join[exponents, bases], s], exponents, arguments]], e_ /; FreeQ[e, s]]], vars],
              inner = Join[starts, Thread[vars -> N[#, 100]] & /@ {1/3, 1/2, 2/3}]},
            {found = Module[{places},
                places[s_, others_] := places[s, others] = pulsePlaces[equations[s] /. others, s];
                Rest[FoldList[
                    Function[{points, step}, Take[DeleteDuplicates[Catenate[Function[point, Catenate[
                        Function[s, movedPoint[point, s -> #] & /@ places[s, KeySort[<|DeleteCases[point, s -> _]|>]]] /@ vars]] /@ points]], UpTo[400]]],
                    inner, Range[Length[vars]]]]]},
            DeleteDuplicates[Join[Catenate[found],
                Function[point, Join[point, Thread[Complement[vars, Keys[point]] -> N[1/2, 100]]]] /@ Catenate[jointPulsePoints /@ DeleteDuplicates[exponents]]]]]]
]

(* The roots of the equations in one symbol, between 0 and 1, and the middle of each two that
   are next to each other. *)
pulsePlaces[equations_List, s_] := With[{roots = Union[Select[N[Catenate[pulseRoots[#, s] & /@ equations], 100], 0 <= # <= 1 &]]},
    If[roots === {}, {}, Join[roots, (Most[roots] + Rest[roots])/2]]] /; equations =!= {}
pulsePlaces[{}, _] := {}

(* None where the exponent is stationary along a whole curve, which the search in one symbol
   at a time meets. *)
jointPulsePoints[u_] := With[{vars = freeSymbols[u]},
    {f = Rationalize[D[u, {vars}], 0]},
    {found = If[Length[vars] > 1 && VectorQ[f, PolynomialQ[#, vars] &] && FreeQ[PolynomialGCD @@ f, Alternatives @@ vars], TimeConstrained[NSolve[f == 0 && And @@ (0 < # < 1 & /@ vars), vars, Reals, WorkingPrecision -> 60], 2, {}], {}]},
    Select[Replace[found, Except[_List] -> {}], ContainsExactly[Keys[#], vars] && VectorQ[Values[#], NumericQ] &] /. x_Real :> N[x, 100]
]

(* The roots of an equation in one symbol.  A pulse inside another function is left out, since
   its own places are looked for, and so is a factor i. *)
pulseRoots[equation_, _] /; ! FreeQ[equation, Power[_, n_ ? NumericQ] /; Abs[n] >= 50] ||
    ! FreeQ[equation, Power[E, _] | Derivative | Abs | RealAbs | Sech | Tanh | Cosh | Sinh | Coth | Csch | Erf | Erfc | ArcTan | LogisticSigmoid] := {}
pulseRoots[equation_, s_] := With[{f = Numerator[Together[Rationalize[equation, 0] /. Complex[0, y_] :> y]]},
    {found = Which[
        PolynomialQ[f, s] && Exponent[f, s] > 0, NSolve[f == 0, s, Reals, WorkingPrecision -> 60],
        (* a pulse in Log[t] or Sin[t] has its middle at a root of another kind *)
        ! PolynomialQ[f, s],
            TimeConstrained[NSolve[f == 0 && 0 < s < 1, s, Reals, WorkingPrecision -> 60], 2, {}],
        True, {}]},
    If[MatchQ[found, {{___Rule} ...}], Cases[s /. found, _ ? NumericQ], {}]]

(* The points in a region, and some of its own, since it may lie between all the others: as they
   are, and with one symbol at the middle of a pulse, since a window in one symbol may hold a
   pulse in another.  The points as they are when none of its own can be found. *)
regionPoints[True, _, ks_List] := Join[rangePoints[freeSymbols[ks]], pulsePoints[ks]]
regionPoints[region_, vars_List, ks_List] := With[
    {own = TimeConstrained[FindInstance[region, freeSymbols[{vars, region}], Reals, 5], 2, {}]},
    If[ MatchQ[own, {{__Rule} ..}],
        With[{inside = Map[N[#, 100] &, own, {3}]},
            Join[inside, Select[Join[rangePoints[freeSymbols[ks]], pulsePoints[ks, inside]], TrueQ[region /. #] &]]],
        regionPoints[True, vars, ks]]
]

(* A point with one of its symbols given another value. *)
movedPoint[point_List, s_ -> value_] := Append[DeleteCases[point, s -> _], s -> value]

channelSuperoperator[ks_List] := Total[KroneckerProduct[#, Conjugate[#]] & /@ ks]

pauliMixtureQ[ks_List, rates_List, assume_] := AllTrue[
    Flatten @ ComplexExpand[channelSuperoperator[ks] - channelSuperoperator[MapThread[Sqrt[#1] #2 &, {rates, $channelPaulis}]]],
    PossibleZeroQ[Simplify[#, assume]] &
]

(* Symbolic operators with decimal numbers in them, such as Sqrt[0.5 q].  The weights are read
   off the amplitudes as they are written, with no other algebra unless it removes a symbol
   that has no effect, and none is dropped: one that is small here may be large for other
   values.  Whether the channel is Pauli is decided at many values of the symbols: at each,
   the coherences between two Paulis, and the total less one, are no larger than the
   roundings of the decimals can make them there.  A point is passed over only when it
   belongs to no channel: the argument of a square root, positive elsewhere, is negative
   there, as 0.9 - q is beyond 0.9, and the total is not one.  Decays so fast that they are
   zero at most of these values are first given relative to a common one. *)
mixedPauliRates[given_List, region_] := With[
    {ks = If[AnyTrue[Cases[given, Power[E, u_] :> u, {0, Infinity}], Function[u, AnyTrue[regularGrid[u], TrueQ[Abs[N[exactDecimals[u] /. #, 30]] > 10^11] &]]],
        Replace[given, x : Except[_List] :> withoutCommonFall[x], {3}], given]},
    {points = regionPoints[region, freeSymbols[given], ks], assume = And @@ (0 <= # <= 1 & /@ freeSymbols[ks]),
     defect = channelDefect[ks],
     roots = DeleteDuplicates[Cases[exactDecimals[ks], Power[x_, _Rational] /; ! NumericQ[x] :> x, {0, Infinity}]]},
    {changing = Select[roots, Function[x, With[{v = atPoint[x, #] & /@ points}, AnyTrue[v, positiveQ] && AnyTrue[v, positiveQ[-#] &]]]]},
    {inside = Select[points, Function[v, NoneTrue[atPoint[changing, v], positiveQ[-#] &] || defect[v, 1 ;; 1]]]},
    If[ inside =!= {} && AllTrue[inside, defect[#, All] &],
        With[{amplitudes = Transpose[withoutZeros[channelParts[ks]]]},
            {others = outcomeRate[assume] /@ Rest[amplitudes]},
            Prepend[others, identityRate[assume][First[amplitudes], others]]],
        $Failed
    ]
]

(* The weight of one Pauli from its amplitudes in the operators: the sum of their squared
   moduli.  Algebra on the real and imaginary parts finds the symbols that drop out.  The
   answer is that algebraic form too, except for an amplitude in which it divides by
   something that may be extremely small or large, where squares would run out of the range of
   the numbers: that one stays |c|^2 with c as it is written, or, if that has squares out of
   the range too, it is simplified, as to 0.3/(1 + Exp[242 t]). *)
outcomeRate[assume_][given_List] := With[{amplitudes = withoutCommonFall /@ given},
    {algebraic = algebraicSquare[assume] /@ amplitudes},
    withoutIdleSymbols[assume][writtenRate[assume][algebraic, amplitudes], Total[algebraic]]
]

(* For each amplitude the first of these that keeps to the range of the numbers: the algebraic
   square, simplified in the terms that divide by the square of a root that may be extremely
   small or zero, as Exp[-400 t]/Sqrt[Exp[-800 t] + Exp[-802 t]] and (1 - t)^4/(1 - 1. t)^4 do; |c|^2; the same two for the simplified amplitude, where a small factor common to
   what is divided and what it is divided by is gone; the simplified square; and |c|^2. *)
writtenRate[assume_][algebraic_, amplitudes_] := Total[MapThread[
    Function[{square, c}, Which[
        extremeRatioQ[c] || dividedInRangeQ[square], square,
        steadyQ[square, c], If[Head[square] === Plus, Map[termInRange[assume], square], termInRange[assume][square]],
        inRangeQ[Abs[c]^2], Abs[c]^2,
        True, With[{short = shortDecimals[shortened[exactDecimals[c], assume]]}, {shortSquare = squaredModulus[assume][short]}, Which[
            steadyQ[shortSquare, short] && inRangeQ[shortSquare], shortSquare,
            inRangeQ[Abs[short]^2], Abs[short]^2,
            True, With[{last = shortDecimals[shortened[exactDecimals[square], assume]]},
                If[steadyQ[last, c] && inRangeQ[last], last,
                    SelectFirst[{Abs[c]^2, Abs[short]^2, shortSquare, last}, ! lostSomewhereQ[#] &, Abs[c]^2]]]]]
    ]],
    {algebraic, amplitudes}
]]

(* Fractions that stand for worked-out decimals as decimals again. *)
shortDecimals[x_] := x /. r_Rational /; Denominator[r] > 10^6 :> N[r]

(* Whether every exponential, every number and everything divided by in |c|^2 stays in the range
   of machine numbers.  Where a factor is taken out of the modulus it is squared by itself, and
   Exp[-368 t]^2 is zero at t = 1. *)
inRangeQ[x_] := AllTrue[
    Cases[x /. Re[y_] :> y, e : Power[E, _] | (_Real | _Rational | _Integer) | Power[_, _ ? Negative] :> e, {0, Infinity}],
    With[{e = If[MatchQ[#, Power[Except[E], _]], First[#]^-Last[#], #]},
        MatchQ[e, 0 | 0.] || machineRangeQ[e]] &
]

(* Whether everything divided by in a squared modulus, with its power, is shown to lie between
   10^-280 and 10^280, or is divided by in the amplitude just so, as in an exponent, or stood
   there under a square root, and so is not squared. *)
steadyQ[square_, amplitude_] := With[
    {divided = Cases[{square}, Power[b_, e_ ? Negative] /; ! NumericQ[b] :> {b, e}, {0, Infinity}],
     rooted = Join @@ Cases[{amplitude}, Power[b_, e_ ? Negative] :> {{b, e}, If[e >= -1/2, {b, 2 e}, Nothing]}, {0, Infinity}]},
    AllTrue[Complement[divided, rooted], machineRangeQ[First[#]^-Last[#]] &]
]

(* Only a term that needs it is simplified, so that the others stay as they are written. *)
termInRange[assume_][x_] := If[dividedInRangeQ[x], x,
    With[{short = shortDecimals[shortened[exactDecimals[x], assume]]}, If[dividedInRangeQ[short], short, x]]]

(* An amplitude in which a sum that is divided by leaves the range of machine numbers, as
   a^2 + b^2 does for a = t Exp[-400 t] and b = (1 - t) Exp[-400 t], with every sum given
   relative to a common exponential, so that those above and below a fraction cancel.  Nothing
   else is rewritten, so that no digits are lost near a zero of t or 1 - t. *)
withoutCommonFall[c_] := With[
    (* 1/(1 + Exp[u]) for a large u is zero, as it should be; Exp[u]/(1 + Exp[u]) has to be one *)
    {most = If[AnyTrue[Cases[{c /. Power[_Plus, _ ? Negative] -> 1}, Power[E, _], {0, Infinity}], MatchQ[realRange[#], {_, high_} /; high > 10^140] &], 10^280, Infinity],
     divided = Cases[{c}, Power[d : _Plus | _Times | Power[E, _], e_ ? Negative] /; ! FreeQ[d, Power[E, _]] :> {d, -2 e}, {0, Infinity}]},
    If[ AnyTrue[divided, outOfRangeSomewhereQ[#[[1]], #[[2]], most] &],
        With[{split = splitFall[most, 2][c]}, E^shorter[First[split]] Last[split]],
        c]
]

(* An exponent multiplied out only where something cancels, so that 10^5 (t - 0.4) stays. *)
shorter[u_] := With[{x = Expand[u]}, If[LeafCount[x] < LeafCount[u], x, u]]

(* An expression as {u, r}, equal to E^u r, where u is real.  It is built up from the parts:
   exponents add up in a product, are multiplied by a power, and go through a modulus.  The terms of a sum are given
   relative to one of them when each has an exponential, or when the sum, to the power e that
   it has in a squared modulus, leaves the range. *)
splitFall[_, _][x_] /; FreeQ[x, Power[E, _]] := {0, x}
splitFall[_, _][Power[E, u_]] := If[realQ[u], {u, 1},
    With[{terms = Replace[Expand[u], {p_Plus :> List @@ p, x_ :> {x}}]}, {real = Total[decayPart /@ terms]}, {real, E^(Total[terms] - real)}]]
splitFall[most_, e_][x_Times] := With[{parts = splitFall[most, e] /@ List @@ x}, {Total[parts[[All, 1]]], Times @@ parts[[All, 2]]}]
splitFall[most_, e_][(size : Abs | Re | Im | Conjugate)[b_]] := With[{part = splitFall[most, e][b]}, {First[part], size[Last[part]]}]
splitFall[most_, e_][Power[b_, n_ ? NumericQ]] := With[{part = splitFall[most, e Abs[n]][b]}, {n First[part], Last[part]^n}] /; FreeQ[n, _Complex]
splitFall[most_, e_][x_Plus] := With[{parts = splitFall[most, e] /@ List @@ x}, {sum = Total[Last[#] E^shorter[First[#]] & /@ parts]},
    If[ FreeQ[shorter /@ parts[[All, 1]], 0] || outOfRangeSomewhereQ[sum, e, most],
        With[{fall = commonFall[parts, e, regularGrid[x]]}, {fall, Total[Last[#] E^shorter[First[#] - fall] & /@ parts]}],
        {0, sum}]
]
splitFall[_, _][x_] := {0, x}

(* The part of a term that is real for certain; the rest of an exponent is left as a phase. *)
decayPart[term_] := Which[
    realQ[term], term,
    MatchQ[term, _Complex | Times[_Complex, __]] && realQ[term / First[Cases[{term}, _Complex, 2]]], Re[First[Cases[{term}, _Complex, 2]]] term / First[Cases[{term}, _Complex, 2]],
    True, 0
]

(* Whether an expression is real for all values of the symbols between 0 and 1.  A root counts
   only if what stands under it is shown not to be negative: in the exponent of an underdamped
   oscillator, (-g + Sqrt[g^2 - w^2]) t, it is imaginary. *)
realQ[x_ ? NumericQ] := FreeQ[x, _Complex] && TrueQ[Im[N[x, 30]] == 0]
realQ[_Symbol] := True
realQ[x : _Plus | _Times] := AllTrue[List @@ x, realQ]
realQ[Power[E, u_]] := realQ[u]
realQ[Power[b_, _Integer]] := realQ[b]
realQ[Power[b_, n_]] := realQ[b] && realQ[n] && MatchQ[realRange[b], {low_, _} /; low >= 0]
realQ[(Sin | Cos | Tanh | Sinh | Cosh | ArcTan)[y_]] := realQ[y]
realQ[(Abs | Re | Im)[_]] := True
realQ[x_] := MemberQ[freeSymbols[x], x]

(* The exponent that is lowest on the average, preferably one that is below all others on the
   grid and whose factor has no zero there.  When the terms differ so much that relative to it
   the others would leave the range, it is the highest, beside which the others may as well be
   zero, or, if the highest is not the same one everywhere or can be zero itself, half way
   between the lowest and the highest, which leaves both sides the same room. *)
commonFall[parts_, e_, grid_] := With[{falls = parts[[All, 1]]},
    {values = Function[u, N[exactDecimals[u] /. grid, 30]] /@ falls,
     zeros = Function[factor, Boole[AnyTrue[grid, logSize[factor, #] === -Infinity &]]] /@ parts[[All, 2]]},
    {lowest = MapThread[Min, values], highest = MapThread[Max, values]},
    {top = First[Ordering[Mean /@ values, -1]]},
    If[ e Max[highest - lowest] > 300,
        If[zeros[[top]] == 0 && TrueQ[And @@ Thread[values[[top]] >= highest]], falls[[top]], (falls[[First[Ordering[Mean /@ values, 1]]]] + falls[[top]]) / 2],
        falls[[First[Ordering[Table[{Boole[! TrueQ[And @@ Thread[values[[k]] <= lowest]]], zeros[[k]], Mean[values[[k]]]}, {k, Length[falls]}], 1]]]]]
]

gridOf[symbols_] := If[Length[symbols] <= 3, Tuples[{0, 1/9, 1/2, 8/9, 1}, Length[symbols]], ConstantArray[#, Length[symbols]] & /@ {0, 1/9, 1/2, 8/9, 1}]

(* The logarithm of the size of an expression at a point, a sum with exponentials too
   small or too large to be worked out counting as its largest term. *)
logSize[x_Plus, at_] := With[{sizes = DeleteCases[logSize[#, at] & /@ List @@ x, -Infinity]},
    If[AllTrue[sizes, Abs[#] < 10^4 &], logNumber[x, at, 100 + Ceiling[Max[0, Abs[sizes]]]], Max[sizes]]]
logSize[x_Times, at_] := Total[logSize[#, at] & /@ List @@ x]
logSize[Power[E, u_], at_] := Re[N[exactDecimals[u] /. at, 30]]
logSize[Power[b_, n_ ? NumericQ], at_] := Re[n] logSize[b, at]
logSize[x_, at_] := logNumber[x, at, 100]

(* To so many digits that a small term beside others that cancel is still there. *)
logNumber[x_, at_, digits_] := With[
    {size = Block[{$MaxPrecision = 2 digits}, Abs[exactDecimals[x] /. Append[Thread[at[[All, 1]] -> N[at[[All, 2]], digits]], E -> N[E, digits]]]]},
    If[TrueQ[size == 0], -Infinity, N[Log[size], 30]]]

(* The points of the grid at which nothing is divided by zero. *)
regularGrid[x_] := With[{symbols = freeSymbols[x], bases = Cases[{x}, Power[b_, _ ? Negative] :> b, {0, Infinity}]},
    Select[Thread[symbols -> #] & /@ gridOf[symbols], Function[at, NoneTrue[bases, logSize[#, at] === -Infinity &]]]]

(* Whether d^e leaves the range of machine numbers somewhere on the grid without being zero. *)
outOfRangeSomewhereQ[d_, e_, most_ : 10^280] := AnyTrue[regularGrid[d],
    With[{size = logSize[d, #]}, TrueQ[-Infinity < size < Infinity && (e size < -280 Log[10] || e size > Log[most])]] &]

lostSomewhereQ[x_] := AnyTrue[Cases[{x}, Power[b_, e_ ? Negative] /; ! NumericQ[b] :> {b, -e}, {0, Infinity}], outOfRangeSomewhereQ @@ # &]

dividedInRangeQ[x_] := AllTrue[Cases[{x}, Power[b_, e_ ? Negative] /; ! NumericQ[b] :> b^-e, {0, Infinity}], machineRangeQ]

(* A ratio of extremely small or extremely large numbers, as 10^-196 q/(10^-196 q - I 10^-196 t),
   has squares outside the range of machine numbers.  It is squared and simplified in exact
   numbers, and only then are what is divided and what it is divided by given in units of the
   largest number divided by.  Under a square root the numbers are not squared, and nothing of
   this is needed. *)
algebraicSquare[assume_][c_] := If[ extremeRatioQ[c],
    inUnits[shortened[squaredModulus[assume][exactDecimals[c]], assume]],
    squaredModulus[assume][c]
]

extremeRatioQ[c_] := With[
    {squared = c /. Power[_, _Rational] -> 1,
     numbers = Cases[{#}, Power[E, _] | (_Real | _Rational | _Integer), {0, Infinity}] &},
    {divided = Cases[{squared}, Power[b_, e_] /; TrueQ[e <= -1] && ! NumericQ[b] :> {b, -e}, {0, Infinity}]},
    (* a number in something divided by counts with the power it is divided by *)
    divided =!= {} && AnyTrue[
        Join[numbers[squared], Join @@ (numbers[First[#]]^Last[#] & /@ divided)],
        MatchQ[realRange[#], {low_, high_} /; 0 < Max[Abs[{low, high}]] < 10^-140 || low > 10^140 || high < -10^140] &]
]

inUnits[x_] := With[{above = termList[Numerator[x]], below = termList[Denominator[x]]},
    (* a term with an exponential of a symbol takes its number into the exponent *)
    {plain = Select[below, FreeQ[# / numberIn[#], Power[E, _]] &]},
    {unit = Max[N[Abs[numberIn[#]], 30] & /@ If[plain === {}, below, plain]]},
    Total[numberMerged[# / unit] & /@ above] / Total[numberMerged[# / unit] & /@ below]
]

termList[x_] := With[{y = Expand[x]}, If[Head[y] === Plus, List @@ y, {y}]]

numberIn[t_] := Which[NumericQ[t], t, Head[t] === Times, Times @@ Select[List @@ t, NumericQ], True, 1]

(* The number in a term as one decimal, or, when that is extremely small or large, added to the
   exponent beside it: Exp[-450] Exp[450 t] is Exp[-450. + 450 t]. *)
numberMerged[t_] := With[{n = numberIn[t]}, {rest = t / n},
    If[ 10^-100 < Abs[n] < 10^100 || FreeQ[rest, Power[E, _]],
        N[n] rest,
        N[n / Abs[n]] With[{shift = SetPrecision[N[Log[Abs[n]]], Infinity]},
            Replace[rest, {Power[E, u_] :> E^(u + shift), Times[a___, Power[E, u_], b___] :> a b E^(u + shift)}]]]
]

(* Shown to be of one sign and of a size between 10^-280 and 10^280. *)
machineRangeQ[x_] := MatchQ[realRange[x], {low_, high_} /; (low > 0 || high < 0) && Max[Abs[{low, high}]] <= 10^280 && Min[Abs[{low, high}]] >= 10^-280]

(* The weight of the identity is one minus the others where that is shown to stay away from
   zero.  Otherwise it is read from the operators, since the difference of nearly equal numbers
   can come out below zero.  A symbol that is in none of the others has no effect on it.  For
   an operator Sqrt[0.9 - q] I it is 0.9 - q and not its modulus: beyond q = 0.9 there is no
   channel.  What is read has to make the four add up to one for all values of the symbols, and
   otherwise it is one minus the others after all. *)
identityRate[assume_][given_, others_] := With[{rest = 1 - Total[others], amplitudes = withoutCommonFall /@ given},
    If[ MatchQ[realRange[rest], {low_, _} /; low >= 10^-3], rest,
        With[{direct = writtenRate[assume][algebraicSquare[assume] /@ amplitudes, amplitudes]}, {read = Fold[#1 /. #2 -> quietValue[#1, #2] &, direct, Complement[freeSymbols[direct], freeSymbols[rest]]]},
            {signed = read /. Abs[y_] /; FreeQ[y, _Complex] :> y},
            SelectFirst[{signed, read}, negligibleQ[# - rest, $channelRounding] &, rest]]]
]

(* Whether the total less one (part 1) and the coherences (the other parts) vanish at a point,
   each within what the roundings of the decimals can do to that one.  A decimal is moved up
   and down by its rounding, in all its places together, and the changes are added up.  A
   decimal of up to eight digits, such as 0.3 or 1., is the number that was typed, or the
   nearest there is to one, as 1. is to 1 - 10^-17: a few units in the last place.  One with
   more was worked out, as 0.547722557505166 was from Sqrt[0.3]. *)
channelDefect[ks_List] := Module[{d},
    With[{numbers = DeleteDuplicatesBy[Cases[ks, _Real | _Complex ? InexactNumberQ, {0, Infinity}], allDigits]},
        {stored = Flatten[{Re[#], Im[#]} & /@ numbers], names = Array[d, 2 Length[numbers]]},
        {values = exactDecimal /@ stored, roundings = Rationalize[If[typedDecimalQ[#], 2 $MachineEpsilon Abs[#], numberRounding[#]], 0] & /@ stored,
         parts = With[{place = PositionIndex[allDigits /@ numbers]}, channelParts[ks /. {
            r_Real :> d[2 First[place[allDigits[r]]] - 1],
            z_Complex ? InexactNumberQ :> With[{k = First[place[allDigits[z]]]}, d[2 k - 1] + I d[2 k]]}]]},
        {moving = Flatten[Position[roundings, Except[0], {1}, Heads -> False]],
         at = Function[{v, x}, channelNumbers[atPoint[parts, Join[v, Thread[names -> x]]]]]},
        Function[{v, which},
            With[{here = at[v, values]},
                {left = Abs[here[[which]]],
                 change = Function[k, MapThread[Max, Abs[(at[v, ReplacePart[values, k -> values[[k]] + # roundings[[k]]]] - here)[[which]]] & /@ {1, -1}]]},
                {within = Function[sum, AllTrue[Transpose[{left, sum}], TrueQ[#[[1]] == 0] || TrueQ[#[[1]] <= #[[2]]] &]]},
                within @ First @ NestWhile[
                    {First[#] + change[moving[[Last[#]]]], Last[#] + 1} &,
                    {0 left, 1},
                    ! within[First[#]] && Last[#] <= Length[moving] &]]]
    ]
]

(* A number with every digit it is stored with: two decimals that differ in the last place are
   the same to SameQ. *)
allDigits[x_] := If[Precision[x] === MachinePrecision, SetPrecision[x, 60], {x, Precision[x]}]

(* Compared by subtraction, since SameQ passes over the last digit. *)
typedDecimalQ[x_] := Precision[x] === MachinePrecision && (x == 0 || N[eightDigits[x]] - x == 0)

eightDigits[x_] := Round[SetPrecision[x, 60], 10^(Floor[Log10[Abs[x]]] - 7)]

(* The number a decimal stands for: the one that was typed, or else the stored one, to its
   last binary digit.  Rationalize[x, 0] would give 1 for 1 - 2^-53. *)
exactDecimal[x_] := Which[x == 0, 0, typedDecimalQ[x], eightDigits[x], Precision[x] === MachinePrecision, SetPrecision[x, Infinity], True, Rationalize[storedNumber[x], 0]]

(* The amplitudes of the four Paulis in each operator; from their values, the total less one
   and the six coherences. *)
channelParts[ks_List] := Outer[Tr[#2 . #1] / 2 &, ks, $channelPaulis, 1, 1]

channelNumbers[c_] := With[{chi = Transpose[c] . Conjugate[c]}, Prepend[Extract[chi, Subsets[Range[4], {2}]], Tr[chi] - 1]]

(* A weight without the symbols that algebra shows to have no effect on it, as the angle in
   q Cos[0.5 t]^2 + q Sin[0.5 t]^2.  The algebra, on a form of the weight that suits it, only
   finds them.  The weight stays as it is
   written, with all of them given a value at once, since a rewritten one, expanded near a
   resonance say, can lose the digits that the written one keeps. *)
withoutIdleSymbols[assume_][x_, algebraic_] := With[{idle = idleSymbols[algebraic, assume]},
    {values = Thread[idle -> (quietValue[algebraic, #] & /@ idle)]},
    {exact = exactDecimals[x] /. values},
    Which[
        idle === {}, x,
        (* a number such as Exp[-432]^2, common to what is divided and what it is divided by,
           goes before it is a decimal *)
        AllTrue[Cases[{exact}, n_ ? NumericQ /; FreeQ[n, _Complex] && n =!= 0, {0, Infinity}], machineRangeQ],
            wholeShares[allDigits /@ Cases[x, _Real, {0, Infinity}]][withoutZeros[x /. values]],
        True, shortDecimals[shortened[exact, assume]]
    ]
]

(* A decimal zero adds nothing, but would keep a sum from being read as a product. *)
withoutZeros[x_] := x /. r_Real /; r == 0 -> 0

(* The shares of a whole add up to one, up to their rounding.  Only a factor or a term of the
   weight that came out of giving the symbol its value is read so: a number that was already
   there, or that stands inside a function or a power, is a number of the channel. *)
wholeShares[written_][x : _Plus | _Times] := wholeShares[written] /@ x
wholeShares[written_][r_Real] /; Round[r] != 0 && Abs[r - Round[r]] <= 4 $MachineEpsilon && ! MemberQ[written, allDigits[r]] := Round[r]
wholeShares[_][x_] := x

(* Zero, or one half for a symbol inside something divided by, or inside a logarithm. *)
quietValue[x_, s_] := If[MemberQ[x, (Power[b_, e_] /; ! FreeQ[b, s] && ! MatchQ[e, _Integer ? Positive | _Rational ? Positive]) | (Log[b_] /; ! FreeQ[b, s]), {0, Infinity}], 1/2, 0]

(* The symbols that have no effect on a weight: by exact algebra, each decimal standing as a
   letter or as the number it is, or because the effect is shown to be no more than
   rounding. *)
idleSymbols[x_, assume_] := Module[{c, letters = <||>, letter, short},
    letter[r_] := With[{key = {allDigits[r], Sign[r]}}, Lookup[letters, Key[key], letters[key] = c[Length[letters] + 1]]];
    short = {
        With[{e = x /. r_Real :> letter[r]},
            shortened[e, assume && And @@ KeyValueMap[If[Last[#1] > 0, #2 > 0, #2 <= 0] &, letters]]],
        shortened[exactDecimals[x], assume]};
    Select[freeSymbols[x], Function[s, AnyTrue[short, FreeQ[#, s] &] || constantQ[exactDecimals[x], s, True] || constantQ[exactDecimals[x], s, False]]]
]

$weightRounding = 10^-14;

(* Whether a weight changes with a symbol by no more than $weightRounding, for all symbols
   between 0 and 1: at every point next to the weight there, or everywhere next to the largest
   value it has.  The weight less its value at one value of the symbol is put over a common
   denominator, which leaves a polynomial in the symbols and in the functions of them that
   occur, and the sizes of its terms, at the largest values of what is in them, are added up.
   For the first comparison a factor that all terms of the change and of the weight share is
   set aside in both, and the change is held against the least size of what remains of the
   weight; for the second nothing is set aside, and the change is divided by the least value
   of the denominator.  Both are bounds, not estimates: where neither can be shown to be small
   the symbol stays.  With whole, a sum without the symbol that multiplies other factors is
   kept in one piece. *)
constantQ[x_, s_, whole_] := Module[{f, b, functions = <||>, bases = <||>, polynomial, factor, atom, at, weight, difference, power, variables, rules, shared, largest, least},
    atom[e_] := Lookup[functions, Key[e], functions[e] = f[Length[functions] + 1]];
    factor[e_Plus] /; whole && FreeQ[e, s] := atom[e];
    factor[e_] := polynomial[e];
    polynomial[e_ ? NumericQ] := e;
    polynomial[e_Symbol] := e;
    polynomial[e_Plus] := polynomial /@ e;
    polynomial[e_Times] := factor /@ e;
    polynomial[Power[Sin[y_], n_Integer ? EvenQ]] /; n > 0 := (1 - polynomial[Cos[y]]^2)^(n/2);
    polynomial[Power[e_, n_Integer ? Positive]] := factor[e]^n;
    polynomial[Power[e_, n_Integer ? Negative]] /; ! FreeQ[e, s] := Lookup[bases, Key[e], bases[e] = b[Length[bases] + 1]]^n;
    polynomial[e_] := atom[e];
    at = s -> quietValue[x, s];
    weight = Expand[polynomial[x]];
    difference = Expand[weight - (weight /. Join[
        KeyValueMap[#2 -> polynomial[#1 /. at] &, bases], KeyValueMap[#2 -> polynomial[#1 /. at] &, Select[functions, Function[v, ! FreeQ[First[Keys[Select[functions, # === v &]]], s]]]], {at}])];
    (* what is divided by is multiplied out, one after the other, since a fraction may stand in it *)
    power = NestWhile[
        With[{k = Length[#] + 1}, {base = Keys[bases][[k]], name = Values[bases][[k]]}, {n = Max[0, -Exponent[difference, name, Min]], sum = polynomial[base]},
            {weight, difference} = Expand[Expand[# name^n] /. name -> sum] & /@ {weight, difference};
            Append[#, n]] &,
        {}, Length[#] < Length[bases] &];
    If[difference === 0, Return[True, Module]];
    variables = Join[freeSymbols[x], Values[functions]];
    If[! PolynomialQ[difference, variables] || ! PolynomialQ[weight, variables], Return[False, Module]];
    rules = CoefficientRules[difference, variables];
    shared = Min /@ Transpose[Join[rules, CoefficientRules[weight, variables]][[All, 1]]];
    With[{values = Join[freeSymbols[x], Keys[functions]], whole = CoefficientRules[weight, variables]},
        largest = If[# === $Failed, Infinity, Max[Abs[#]]] & /@ (realRange /@ values);
        least = If[# === $Failed || Times @@ Sign[#] <= 0, 0, Min[Abs[#]]] & /@ (realRange /@ Keys[bases]);
        If[MemberQ[least, 0], Return[False, Module]];
        With[{sizes = Function[out, Total[Function[r, largestSize[atPoint[Last[r], {}]] Times @@ MapThread[If[#2 == 0, 1, #1^#2] &, {largest, First[r] - out}]] /@ rules]]},
            (* at every point, next to the weight there: the denominator is the same for both *)
            With[{rest = realRange[Total[Function[r, Last[r] Times @@ (values^(First[r] - shared))] /@ whole]]},
                rest =!= $Failed && Times @@ Sign[rest] > 0 && TrueQ[sizes[shared] <= $weightRounding Min[Abs[rest]]]] ||
            (* everywhere, next to a value that the weight has somewhere *)
            TrueQ[sizes[0 shared] / Times @@ (least^power) <= $weightRounding Max[0, Abs[atPoint[x, #]] & /@ Take[rangePoints[freeSymbols[x]], UpTo[64]]]]
        ]
    ]
]

(* The size of a number with what its digits leave open added: a sum whose terms cancel to all
   the digits kept is not zero but somewhere below the last of them. *)
largestSize[x_] := Abs[x] + If[Precision[x] === Infinity, 0, 10`100^(1 - Floor[Accuracy[x]])]

positiveQ[x_] := TrueQ[Im[x] == 0 && Re[x] > 0]

(* |c|^2 and |c| of an expression, factor by factor: the modulus of a power is the power of the
   modulus, and a phase drops out.  That a factor is real, or never negative, is used only
   when it is proved for symbols between 0 and 1, by the bounds of interval arithmetic or by
   algebra.  Otherwise the real and imaginary parts, or
   Abs, stay in the answer, which is right for every value of the symbols. *)
squaredModulus[assume_][c_] := Which[
    NumericQ[c], Abs[c]^2,
    MatchQ[c, _Times], squaredModulus[assume] /@ c,
    MatchQ[c, _Power], modulus[assume][c]^2,
    realRange[c] =!= $Failed || provedQ[Element[c, Reals], assume], c^2,
    True, Total[complexParts[assume][c]^2]
]

modulus[assume_][x_] := Which[
    NumericQ[x], Abs[x],
    MatchQ[x, _Times], modulus[assume] /@ x,
    MatchQ[x, Power[E, _]], Exp[realPart[assume][Last[x]]],
    MatchQ[x, Power[_, _ ? EvenQ]] && realRange[First[x]] =!= $Failed, x,
    MatchQ[x, Power[_, e_ /; NumericQ[e] && Im[e] == 0]], modulus[assume][First[x]]^Last[x],
    MatchQ[realRange[x], {_ ? NonNegative, _}] || provedQ[x >= 0, assume], x,
    MatchQ[realRange[x], {_, _ ? NonPositive}] || provedQ[x <= 0, assume], -x,
    provedQ[Element[x, Reals], assume], Abs[x],
    True, Sqrt[Total[complexParts[assume][x]^2]]
]

realPart[assume_][y_] := Which[
    realRange[y] =!= $Failed || provedQ[Element[y, Reals], assume], y,
    provedQ[ComplexExpand[Re[y]] == 0, assume], 0,
    True, First[complexParts[assume][y]]
]

(* The real and imaginary parts, term by term and factor by factor, with every real piece left
   as it is written: 1 + I d with d = 10^8 (t - 1/2) gives 1 and d.  Multiplied out, d^2 would
   be a small difference of large terms. *)
complexParts[assume_][x_] := Which[
    NumericQ[x], {Re[x], Im[x]},
    realRange[x] =!= $Failed, {x, 0},
    MatchQ[x, _Plus], Total[complexParts[assume] /@ List @@ x],
    MatchQ[x, _Times], Fold[{#1[[1]] #2[[1]] - #1[[2]] #2[[2]], #1[[1]] #2[[2]] + #1[[2]] #2[[1]]} &, complexParts[assume] /@ List @@ x],
    MatchQ[x, Power[E, _]], With[{p = complexParts[assume][Last[x]]}, Exp[p[[1]]] {Cos[p[[2]]], Sin[p[[2]]]}],
    MatchQ[x, Power[_, _Integer ? Negative]], With[{p = complexParts[assume][First[x]^-Last[x]]}, {p[[1]], -p[[2]]} / Total[p^2]],
    MatchQ[x, Power[_, _Integer]], complexParts[assume][First[x]^Quotient[Last[x], 2]] // Function[p,
        With[{square = {p[[1]]^2 - p[[2]]^2, 2 p[[1]] p[[2]]}},
            If[EvenQ[Last[x]], square, With[{one = complexParts[assume][First[x]]},
                {square[[1]] one[[1]] - square[[2]] one[[2]], square[[1]] one[[2]] + square[[2]] one[[1]]}]]]],
    provedQ[Element[x, Reals], assume], {x, 0},
    True, functionParts[assume][x]
]

(* The same for a function or a fractional power of complex arguments, as Sqrt[1 + I d]: its
   parts are worked out for arguments u + I v, and the parts of the arguments, as they are
   written, are put in for u and v afterwards. *)
functionParts[assume_][x_] := Module[{u, v},
    With[{places = Select[Range[Length[x]], ! NumericQ[x[[#]]] &]},
        {parts = complexParts[assume][x[[#]]] & /@ places},
        ComplexExpand[{Re[#], Im[#]}] & [
            ReplacePart[x, MapThread[#1 -> If[Last[#2] === 0, u[#1], u[#1] + I v[#1]] &, {places, parts}]]] /.
            Flatten[MapThread[{u[#1] -> First[#2], v[#1] -> Last[#2]} &, {places, parts}]]
    ]
] /; Length[x] > 0
functionParts[_][x_] := ComplexExpand[{Re[x], Im[x]}]

(* Bounds on an expression for all symbols between 0 and 1, by interval arithmetic to 100
   digits: they enclose its values and may be wider.  No bound is taken as zero for being
   small, since what multiplies it may be large, as in Exp[-120 - t]/(Exp[-120] +
   Exp[-120 - t]): where the digits do not settle a sign it is left open.  $Failed where the
   expression is not shown to be real. *)
realRange[x_] := Block[{$MaxPrecision = 200},
    With[{r = Replace[exactDecimals[x], {Power[E, y_] :> boundedExp[y], (wave : Sin | Cos)[y_] :> waveRange[wave, y], n_Rational :> N[n, 100]}, {0, Infinity}] /.
            Thread[freeSymbols[x] -> Interval[{0, 1}]]},
        If[ NumericQ[r] && Im[r] == 0 || MatchQ[r, Interval[{_, _} ..]] && AllTrue[Flatten[List @@ r], MatchQ[#, Infinity | -Infinity] || NumericQ[#] && Im[#] == 0 &],
            N[MinMax[Flatten[If[NumericQ[r], {r}, List @@ r]]], 100],
            $Failed
        ]
    ]
]

(* The range of a sine or a cosine: from -1 to 1 over a whole period or more, whose place among
   the periods would need as many digits as the argument has. *)
waveRange[wave_, y_Interval] /; TrueQ[Max[y] - Min[y] >= 2 Pi] := Interval[{-1, 1}]
waveRange[wave_, y : _Interval | _ ? NumericQ] := wave[y]

provedQ[statement_, assume_] := TrueQ[shortened[exactDecimals[statement], assume]]

(* Simplify for a few seconds at most, and then the expression as it is: what is not shown is
   not used. *)
shortened[x_, assume_] := TimeConstrained[Simplify[x, assume, TimeConstraint -> Infinity], 3, x]

exactDecimals[x_] := x /. {r_Real :> exactDecimal[r], c_Complex ? InexactNumberQ :> exactDecimal[Re[c]] + I exactDecimal[Im[c]]}

(* The largest probability is one minus the others, so that a small one next to it keeps its
   digits. *)
largestAsComplement[q_List] := With[{k = First[Ordering[N[q], -1]]}, ReplacePart[q, k -> 1 - Total[Delete[q, k]]]]

(* Decimal operators, some of whose entries may be exact, each entry with its own rounding.
   An amplitude within its rounding is zero, operator by operator.  A probability is a sum
   of squares, which cannot cancel, so it is zero only when every amplitude in it is.  A
   coherence, and the total less one, are of either sign and are absent when they are within
   the change that the roundings of the entries can make in them.  All this is decided on
   the stored numbers continued to many more digits, so that the arithmetic adds no rounding
   to that of the entries.

   Each part is judged on its own, so roundings that would have to conspire are not caught:
   what is taken as zero can be as large as the rounding of the entries, and no larger.
   Entries rougher than $channelRounding are therefore refused, which keeps an unnoticed
   coherence near that size and a probability lost near its square, for each operator.  The
   limit holds for the decimals inside symbolic entries too. *)
$channelRounding = 10^-12;

roughKrausQ[ks_List] := AnyTrue[
    Flatten[{Re[#], Im[#]} & /@ Cases[ks, _Real | _Complex, {0, Infinity}]],
    numberRounding[#] > $channelRounding Max[1, Abs[#]] &]

decimalKrausQ[ks_List] := MatrixQ[Flatten[ks, 1], NumericQ] && Precision[ks] =!= Infinity

decimalPauliRates[ks_List] := With[{entries = decimalEntries[ks]},
    {vectors = Join[Re[#], Im[#]] & /@ (Flatten /@ entries)},
    (* no coherence between two Paulis, and a total of one *)
    If[ AllTrue[$coherenceForms, vanishingFormQ[#, 0, vectors] &] && vanishingFormQ[IdentityMatrix[8] / 2, 1, vectors],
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

(* Whether Sum_x x.form.x equals a value within rounding.  Entries off by at most d change
   x.form.x by at most 2 |form.x|.d + d.|form|.d; an entry that enters twice is moved once. *)
vanishingFormQ[form_, value_, vectors_List] := With[
    {stored = Map[storedNumber, vectors, {2}]},
    {total = Total[# . form . # & /@ stored] - value,
     change = Total @ MapThread[Function[{x, d}, 2 Abs[form . x] . d + d . Abs[form] . d], {stored, Map[numberRounding, vectors, {2}]}]},
    Abs[total] <= change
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
    MachinePrecision, 32 $MachineEpsilon Abs[x],
    _, 2 N[10^-Round[Accuracy[x], 1/100], 20]
]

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
noiseRateValues[a_Association] := a["Probabilities"]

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
noisePhysicalRates[a_Association] := {harmfulProbability[exactNoise[a]["Probabilities"], All], noiseMeasurementError[a]}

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
rateProbeRules[rates_List, vars_List, r_] /; decimalQ[{rates, r}] := rateProbeRules[exactRates[rates], vars, exactRates[r]]
rateProbeRules[rates_List, vars_List, r_] := Module[{t},
    Thread[vars -> Replace[
        firstRoots[Or @@ Thread[(Select[rates, ! FreeQ[#, Alternatives @@ vars] &] /. Thread[vars -> t]) == r], t],
        {{} | _Missing -> r, roots_List :> First[roots]}
    ]]
]

(* The positive roots, or only those up to 1 when an exponential has some there.  For a product
   of short pulses the two ranges are each settled in seconds, and the whole range is not. *)
firstRoots[cond_, t_] := If[FreeQ[cond, Power[E, _] | Sech | Csch | Tanh | Coth | Cosh | Sinh] || ! FreeQ[cond, Sin | Cos | Tan | Cot | Sec | Csc],
    closedFormRoots[cond && t > 0, t, Infinity],
    Replace[closedFormRoots[cond && 0 < t <= 1, t, 1], {} :> closedFormRoots[cond && t > 1, t, Infinity]]
]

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
    If[noiseLevel[n] === "Circuit", qecMessageFailure[QECCode::datanoise, prop], f[n]]]]

(* the probability of one error, signs apart *)
QECCode[a_Association]["ErrorProbability", spec_, pauli_] := withDataNoise["ErrorProbability", spec, Function[n,
    Replace[codeErrorVector[a, pauli], v_List :> noiseErrorProbability[n, v]]]]

(* the expected number of errors on a qubit, p_X + p_Y + p_Z *)
QECCode[_Association]["MeanWeight", spec_] := withDataNoise["MeanWeight", spec, harmfulProbability[#["Probabilities"], All] &]

QECCode[a_Association]["RandomError", spec_] := Replace[QECCode[a]["RandomErrors", spec, 1], {error_} :> error]
QECCode[a_Association]["RandomErrors", spec_, count_Integer ? NonNegative] := withDataNoise["RandomErrors", spec,
    pauliString /@ noiseSampleRows[#, a["Qubits"], count] &]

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
