(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[stimEncodingGates]

PackageScope[stimGateName]
PackageScope[memoryStimText]


(* THE EXPERIMENT IN STIM'S FORMAT (Gidney, arXiv:2103.02202), for comparison and for the
   decoders that read it:

   1. the encoder without noise, since a memory has to start in the code space; 2. r rounds of
   syndrome extraction with noise on every location; 3. one round without noise, the perfect
   final readout; 4. one measurement of a logical operator without noise, declared as the
   observable.

   The logical error rate of this package counts every wrong class, X and Z together.  A Stim
   memory reads one basis, so the circuit declares one observable and "Observable" says which. *)

(* ---- gate names ---- *)

(* V is the engine's sqrt(X).  Stim's SQRT_X is the same Clifford up to a Pauli,
   and a Pauli difference is invisible to detectors, which are defined relative to
   the circuit's own noiseless run. *)
$stimGates = <|
    "H" -> "H", "S" -> "S", "V" -> "SQRT_X", "Vdg" -> "SQRT_X_DAG",
    "X" -> "X", "Y" -> "Y", "Z" -> "Z",
    "CNOT" -> "CX", "CZ" -> "CZ", "SWAP" -> "SWAP"
|>;

stimGateName[op_String] := Lookup[$stimGates, op, Missing["NotAvailable", op]]

(* Stim counts qubits from zero. *)
qb[q_Integer] := ToString[q - 1]

qbs[qs_List] := StringRiffle[qb /@ qs, " "]

(* A rate as a decimal Stim parses: the shortest digits that give back the same
   machine number, with an exponent written e-8 rather than *^-8. *)
num[x_] := StringReplace[ToString[N[x], InputForm, NumberMarks -> False], "*^" -> "e"]

(* A noise channel on its targets, or None when its rate is zero. *)
noiseLine[_String, _ ? zeroRateQ, _] := None
noiseLine[channel_String, rate_, targets_String] := channel <> "(" <> num[rate] <> ") " <> targets


(* ---- pieces ---- *)

(* The preparation of a memory experiment in a basis: the +1 eigenstate of every
   check and of that basis's logical operators, so that with no noise every detector
   and the logical readout are deterministic.  The Z memory starts in logical |0>,
   which the code's encoder prepares; the X memory starts in logical |+>, the state
   the encoder of the checks with the logical X operators added prepares. *)
stimEncodingGates[a_Association, "Z"] := codeEncodingGates[a]
stimEncodingGates[a_Association, "X"] := With[{xs = codeLogicalVectors[a]["X"]},
    codeEncodingGates[<|
        "CheckMatrix" -> Join[a["CheckMatrix"], Most /@ xs],
        "Phases" -> Join[a["Phases"], Last /@ xs],
        "Qubits" -> a["Qubits"]
    |>]
]

(* The encoder as Stim lines.  These are arrows name -> order, the same shape
   "ApplyCircuit" takes. *)
encoderLines[gates_List] := Replace[
    gates,
    {
        (op_String -> q_Integer) :> stimGateName[op] <> " " <> qb[q],
        (op_String -> qs_List) :> stimGateName[op] <> " " <> qbs[qs]
    },
    {1}
]

(* THE LINES OF A CIRCUIT WITH ITS NOISE IN PLACE, one for each instruction and each noise
   element, in the order of the list.  Several waits at one place are several lines on the same
   qubit, which Stim reads as independent channels.  No TICK is written: the lines are in the
   order of the list, not of the time steps, and another order would change the rec[-k] numbers of
   the detectors.

   A measurement carries its own flip probability in Stim, M(p), which is the wrong reading that
   stands just before it, so that element has no line of its own. *)
circuitLines[circuit_List] := First[partLines[{circuit}]]

(* The same for a circuit in several parts, with the lines of each.  The same line comes again in
   every round and is written out once. *)
partLines[parts_List] := DeleteCases[TakeList[listLines[Catenate[parts]], Length /@ parts], None, {2}]
listLines[{}] := {}
listLines[circuit_List] := With[{items = MapThread[lineItem, {Prepend[Most[circuit], None], circuit}]}, {keys = exactDigits /@ items},
    Lookup[Map[circuitLine, AssociationThread[keys, items]], keys]]

(* what a line depends on: an instruction, with the rate of the wrong reading before it, or a
   channel and its qubits *)
lineItem[_, {"Noise", {"Measurement", _}, __}] := None
lineItem[_, {"Noise", _, qubits_, channel_}] := {channel, qubits}
lineItem[{"Noise", {"Measurement", _}, _, "BitFlip"[rate_]}, {"M", q_, ___}] := {"M", q, "Wrong"[rate]}
lineItem[_, instruction_] := instruction

circuitLine[None] := None
circuitLine[{"Depolarizing"[rate_], qubits_}] := noiseLine["DEPOLARIZE" <> ToString[Length[qubits]], rate, qbs[qubits]]
circuitLine[{"BitFlip"[rate_], qubits_}] := noiseLine["X_ERROR", rate, qbs[qubits]]
circuitLine[{"M", q_, "Wrong"[rate_ ? (! zeroRateQ[#] &)]}] := "M(" <> num[rate] <> ") " <> qb[q]
circuitLine[{op : "R" | "M", q_, ___}] := op <> " " <> qb[q]
circuitLine[{gate_, qs__Integer}] := stimGateName[gate] <> " " <> qbs[{qs}]

(* The noise that hits the data before a round: one line for all qubits with the same channel, and
   the errors on several qubits together. *)
dataLines[noise_List] := With[{one = Head[Last[#]] === "Pauli" & /@ noise}, Join[
    Map[
        Function[same, "PAULI_CHANNEL_1(" <> StringRiffle[num /@ List @@ same[[1, 4]], ", "] <> ") " <> qbs[same[[All, 3, 1]]]],
        Values[GroupBy[Pick[noise, one], exactDigits[Last[#]] &]]],
    Catenate[jointLines @@@ Drop[Pick[noise, one, False], None, 2]]]]

(* Errors that exclude each other are a chain in Stim: each line has the probability of its error
   given that none of the lines before it happened. *)
jointLines[_List, {_List, rates_List}] /; AllTrue[rates, zeroRateQ] := {}
jointLines[qubits_List, {outcomes_List, rates_List}] := With[{possible = Pick[Range[Length[rates]], zeroRateQ /@ rates, False]},
    {ps = rates[[possible]]},
    MapThread[
        #1 <> "CORRELATED_ERROR(" <> num[#2] <> ") " <> StringRiffle[pauliTargets[qubits, #3], " "] &,
        {Prepend[ConstantArray["ELSE_", Max[0, Length[ps] - 1]], ""][[;; Length[ps]]],
         MapThread[If[#2 <= #1, 1, #1 / #2] &, {ps, 1 - Prepend[Most[Accumulate[ps]], 0]}],
         outcomes[[possible]]}]]
pauliTargets[qubits_List, pauli_List] := MapThread[
    If[#2 === {0, 0}, Nothing, First[Keys[Select[$pauliLetterXZ, Function[xz, xz === #2]]]] <> qb[#1]] &, {qubits, pauli}]

(* The list cut into its rounds, each {noise on the data before it, the rest}.  Each round has
   the same number of instructions.  What stands after the last one of a round belongs to it,
   except a wrong reading, which goes with the measurement after it, and noise on the data, whose
   label says its round. *)
circuitRounds[circuit_List, rounds_Integer] := With[
    {done = Accumulate[Boole[First[#] =!= "Noise"] & /@ circuit] + Boole[MatchQ[{"Noise", {"Measurement", _}, __}] /@ circuit],
     data = Boole[MatchQ[{"Noise", {"Data", __}, __}] /@ circuit]},
    {round = MapThread[If[#2 === 1, #1[[2, 2]], #3] &, {circuit, data, Clip[Ceiling[done rounds / Max[1, done]], {1, rounds}]}]},
    {parts = GroupBy[Transpose[{2 round - data, circuit}], First -> Last]},
    Table[Lookup[parts, 2 r - k, {}], {r, rounds}, {k, {1, 0}}]
]

(* Detectors for the round just emitted.  The record grows by m entries per round,
   so generator j of the last round is rec[-(m - j + 1)] and its predecessor is
   another m further back. *)
detectorLines[m_Integer, True] := Table["DETECTOR rec[" <> ToString[-(m - j + 1)] <> "]", {j, m}]
detectorLines[m_Integer, _ : False] :=
    Table["DETECTOR rec[" <> ToString[-(m - j + 1)] <> "] rec[" <> ToString[-(2 m - j + 1)] <> "]", {j, m}]


(* ---- the circuit ---- *)

codeStimCircuit[a_Association, noise_Association, rounds_Integer, basis_String] := With[
    {n = a["Qubits"], m = codeStabilizerCount[a], logical = First[codeLogicalVectors[a][basis]],
     each = circuitRounds[noisyCircuit[a, noise, rounds], rounds]},
    {lines = partLines[each[[All, 2]]]},

    StringRiffle[
        Join[
            {"# " <> ToString[n] <> " data qubits, " <> ToString[m] <> " check ancillas, " <>
                ToString[rounds] <> " noisy rounds, " <> basis <> "-basis memory",
             "# emitted by QECCircuit"},
            {"# --- encode ---"},
            encoderLines[stimEncodingGates[a, basis]],
            Catenate @ Map[
                Function[r, Join[
                    {"# --- round " <> ToString[r] <> " ---"},
                    dataLines[each[[r, 1]]],
                    lines[[r]],
                    detectorLines[m, r === 1]
                ]],
                Range[rounds]
            ],

            (* the perfect final readout *)
            {"# --- final noiseless round ---"},
            circuitLines[codeCircuitInstructions[a, 1]],
            detectorLines[m, rounds === 0],

            (* the logical operator, measured noiselessly through one more ancilla *)
            {"# --- logical " <> basis <> " ---"},
            circuitLines[generatorInstructions[symplecticPart[logical], n, n + m + 1]],
            {"OBSERVABLE_INCLUDE(0) rec[-1]"}
        ],
        "\n"
    ] <> "\n"
]

(* ---- the text of a memory circuit ---- *)

Options[memoryStimText] = {"Observable" -> "Z"};

QECCircuit::observable = "\"Observable\" must be \"X\" or \"Z\"; got `1`.";
QECCircuit::nological = "The code has no logical qubit, so a memory experiment has no logical operator to read out.";
QECCircuit::symbolic = "Stim reads numbers, and the noise depends on `1`; give those a value first.";
QECCircuit::stim = "The Stim writer emits the bare-ancilla memory in both bases; this circuit uses `1`.";

(* QECCircuit[code, noise, r]["Stim"]: the circuit of its record, or the reason it has no
   Stim text.  Stim cannot discard a run, so an extraction with verification checks is
   refused. *)
memoryStimText[a_Association, opts : OptionsPattern[]] := With[
    {basis = OptionValue["Observable"]},
    Which[
        ! choiceQ[{"X", "Z"}, basis],
            qecMessageFailure[QECCircuit::observable, basis],
        a["Extraction"] =!= "BareAncilla",
            qecMessageFailure[QECCircuit::stim, "\"Extraction\" -> \"" <> a["Extraction"] <> "\""],
        a["Basis"] =!= All,
            qecMessageFailure[QECCircuit::stim, "\"Basis\" -> \"" <> a["Basis"] <> "\""],
        codeLogicalQubits[a["Code"]] === 0,
            qecMessageFailure[QECCircuit::nological],
        noiseSymbolicQ[a["Noise"]],
            qecMessageFailure[QECCircuit::symbolic, noiseVariables[a["Noise"]]],
        True,
            codeStimCircuit[a["Code"], a["Noise"], a["Rounds"], basis]
    ]
]

(* The code's memory circuit, noiseless with one round, or with the given noise and
   rounds. *)
QECCode[a_Association]["Stim"] := QECCode[a]["SyndromeCircuit"]["Stim"]
QECCode[a_Association]["Stim", opts : OptionsPattern[]] /; ! MatchQ[{opts}, {_ ? noiseQ, ___}] := QECCode[a]["SyndromeCircuit"]["Stim", opts]
QECCode[a_Association]["Stim", noise_ ? noiseQ, rounds : Repeated[Except[_ ? OptionQ], {0, 1}], opts : OptionsPattern[]] :=
    Replace[QECCircuit[QECCode[a], noise, rounds, "Extraction" -> "BareAncilla", "Basis" -> All], circ_QECCircuit :> circ["Stim", opts]]

(* A detector model is that of the memory with its code, noise and rounds, whose text it
   gives.  A model read from a circuit does not keep the text, and one with other rates than its noise has none. *)
QECDetectorModel[a_Association]["Stim", opts : OptionsPattern[]] := If[! KeyExistsQ[a, "Noise"],
    Missing["NotApplicable"],
    QECCircuit[QECCode[a["Code"]], a["Noise"], a["Rounds"],
        "Extraction" -> Lookup[a, "Extraction", "BareAncilla"], "Basis" -> Lookup[a, "Basis", All]]["Stim", opts]
]
