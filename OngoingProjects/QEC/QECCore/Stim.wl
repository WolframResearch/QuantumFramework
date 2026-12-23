(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[stimEncodingGates]

PackageExport[QECStim]

PackageScope[stimGateName]
PackageScope[codeStimCircuit]


(* ============================================================================ *)
(* The Stim bridge.                                                             *)
(*                                                                              *)
(* Stim (Gidney, "Stim: a fast stabilizer circuit simulator", arXiv:2103.02202) is *)
(* the community's reference stabilizer simulator, and the roadmap is             *)
(* explicit that we connect to it rather than compete with it: it samples fast   *)
(* and large, we derive exactly and symbolically.  Writing the memory experiment *)
(* out in its syntax buys two things at once -- an independent check on           *)
(* everything above (its detector error model has to agree with ours mechanism   *)
(* for mechanism), and a path to the decoders built on top of it, since           *)
(* PyMatching consumes exactly that model.                                       *)
(*                                                                              *)
(* Structure of the emitted circuit:                                             *)
(*                                                                              *)
(*   1. the encoder, noiseless -- Stim starts in |0...0>, which is not a codeword *)
(*      for a general code, and a memory experiment has to start inside the code  *)
(*      space or its first round of detectors means nothing;                     *)
(*   2. r rounds of syndrome extraction with noise on every location;            *)
(*   3. one noiseless round, which is the perfect final readout;                 *)
(*   4. one noiseless measurement of the logical operator, declared as the        *)
(*      observable.                                                              *)
(*                                                                              *)
(* One honest asymmetry with the rest of the package.  Our own logical error rate *)
(* asks whether the decoder got the residual's *class* right, which covers both   *)
(* logical X and logical Z damage at once, because that is the right question for *)
(* an unknown logical state.  A Stim memory experiment is single-basis by          *)
(* construction: prepare |0_L>, keep it, measure Z-bar.  So the emitted circuit    *)
(* declares one observable and "Observable" chooses which.  The detector part is   *)
(* basis-independent and is where the two models are compared.                    *)
(* ============================================================================ *)

QECStim::usage = "QECStim[code, noise] gives, as a string, the Stim source of a memory experiment: the encoder, rounds of noisy syndrome extraction, a noiseless final round, and a logical observable.\nQECStim[code, noise, r] uses r noisy rounds.\nQECStim[code] emits the noiseless circuit.\nThe option \"Observable\" -> \"Z\" or \"X\" chooses which logical operator is kept.";

QECStim::observable = "\"Observable\" must be \"X\" or \"Z\"; got `1`.";
QECStim::herald = "This circuit contains `1` herald measurement(s) (\"MH\"). Stim has no post-selection primitive, and emitting them as ordinary measurements would shift every rec[-k] index the detectors are built from. Export a circuit without heralds, or declare them as detectors and post-select outside Stim.";
QECStim::level = "Stim has no notion of a code-capacity noise model, whose checks are perfect by assumption. Use a phenomenological or circuit-level model.";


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

(* A noise channel on its targets, or nothing when its rate is zero. *)
noiseLine[_String, _ ? zeroRateQ, _] := Nothing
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

(* One instruction, with its noise attached.  A measurement carries its own flip
   probability in Stim (M(p)), which is exactly the readout error, so it needs no
   separate line. *)
stepLines[{"R", q_, ___}, rates_Association] :=
    {"R " <> qb[q], noiseLine["X_ERROR", rates["Reset"], qb[q]]}
stepLines[{"M", q_, ___}, rates_Association] :=
    {measureLine[rates["Measurement"], q]}
stepLines[{gate : "CNOT" | "CZ", c_, t_, ___}, rates_Association] :=
    {stimGateName[gate] <> " " <> qbs[{c, t}], noiseLine["DEPOLARIZE2", rates["TwoQubit"], qbs[{c, t}]]}
stepLines[{gate_, q_, ___}, rates_Association] :=
    {stimGateName[gate] <> " " <> qb[q], noiseLine["DEPOLARIZE1", rates["OneQubit"], qb[q]]}

measureLine[_ ? zeroRateQ, q_] := "M " <> qb[q]
measureLine[rate_, q_] := "M(" <> num[rate] <> ") " <> qb[q]

(* Idling.  One DEPOLARIZE1 per idle slot, at the slot's anchor -- the same anchor
   circuitIdleSlots hands the detector model, so the exported circuit's error model
   and ours have the same locations by construction.

   A qubit idle across several layers with one anchor gets several lines on the same
   qubit, and that is right: they are independent chances to decohere during one gap,
   and Stim reads consecutive DEPOLARIZE1 as independent channels exactly as the
   detector model reads them as separate locations.  One line per slot rather than
   repeated targets on one line, since a repeated target is not a documented way to
   ask Stim for a repeated channel.

   No TICK is emitted.  TICK would claim a time step, and the lines here are in
   *emission* order, not layer order -- the two disagree, and reordering to fix that
   would move measurements relative to each other and silently invalidate every
   rec[-k] index the detectors are built from. *)
idleLines[rates_Association, qs_List] := noiseLine["DEPOLARIZE1", rates["Idle"], qb[#]] & /@ qs

instructionLines[instr_List, rates_Association] := instructionLines[instr, rates, <||>, 0]

(* offset is where this block starts in the whole circuit's instruction list, so a
   per-round block can look up anchors computed over all rounds at once. *)
instructionLines[instr_List, rates_Association, idleAt_Association, offset_Integer] := Join[
    If[offset === 0, idleLines[rates, Lookup[idleAt, 0, {}]], {}],
    Catenate @ MapIndexed[
        Join[stepLines[#1, rates], idleLines[rates, Lookup[idleAt, offset + First[#2], {}]]] &,
        instr
    ]
]

acceptEitherSpelling[instructionLines];

$noRates = <|"OneQubit" -> 0, "TwoQubit" -> 0, "Measurement" -> 0, "Reset" -> 0, "Idle" -> 0|>;

(* Detectors for the round just emitted.  The record grows by m entries per round,
   so generator j of the last round is rec[-(m - j + 1)] and its predecessor is
   another m further back. *)
detectorLines[m_Integer, True] := Table["DETECTOR rec[" <> ToString[-(m - j + 1)] <> "]", {j, m}]
detectorLines[m_Integer, _ : False] :=
    Table["DETECTOR rec[" <> ToString[-(m - j + 1)] <> "] rec[" <> ToString[-(2 m - j + 1)] <> "]", {j, m}]


(* ---- the circuit ---- *)

codeStimCircuit[a_Association, noise_Association, rounds_Integer, basis_String] := With[
    {n = a["Qubits"], m = codeStabilizerCount[a], logical = First[codeLogicalVectors[a][basis]],
     instr = codeCircuitInstructions[a, 1], rates = stimRates[noiseLevel[noise], noise]},

    (* Idle anchors are computed over the *whole* multi-round circuit, because the
       rounds pipeline: an ancilla's reset for round 2 schedules while the other
       ancilla of round 1 is still being measured, so r rounds are not r copies of
       one round's schedule.  The per-round blocks below index into it by offset. *)
    {idleAt = If[
        zeroRateQ[rates["Idle"]],
        <||>,
        GroupBy[circuitIdleSlots[codeCircuitInstructions[a, rounds], n + m], First -> Last]
     ],
     dataNoise = stimDataNoise[noiseLevel[noise], noise, n]},

    StringRiffle[
        Join[
            {"# " <> ToString[n] <> " data qubits, " <> ToString[m] <> " check ancillas, " <>
                ToString[rounds] <> " noisy rounds, " <> basis <> "-basis memory",
             "# emitted by QECStim"},
            {"# --- encode ---"},
            encoderLines[stimEncodingGates[a, basis]],
            Catenate @ Map[
                Function[r, Join[
                    {"# --- round " <> ToString[r] <> " ---"},
                    dataNoise,
                    instructionLines[instr, rates, idleAt, (r - 1) Length[instr]],
                    detectorLines[m, r === 1]
                ]],
                Range[rounds]
            ],

            (* the perfect final readout *)
            {"# --- final noiseless round ---"},
            instructionLines[instr, $noRates],
            detectorLines[m, rounds === 0],

            (* the logical operator, measured noiselessly through one more ancilla *)
            {"# --- logical " <> basis <> " ---"},
            instructionLines[generatorInstructions[symplecticPart[logical], n, n + m + 1], $noRates],
            {"OBSERVABLE_INCLUDE(0) rec[-1]"}
        ],
        "\n"
    ] <> "\n"
]

(* The rates the circuit's lines carry.  Phenomenological noise keeps only the
   readout error on them; its data noise is a separate channel per round. *)
stimRates["Circuit", noise_Association] := noiseCircuitRates[noise]
stimRates["Phenomenological", noise_Association] := <|$noRates, "Measurement" -> noiseMeasurementError[noise]|>
stimRates[_, _] := $noRates

(* Phenomenological data noise: one Pauli channel across the data qubits at the
   start of each round.  Circuit-level noise has none, because there the data is
   hit by the gates themselves. *)
stimDataNoise["Phenomenological", noise_Association, n_Integer] :=
    {"PAULI_CHANNEL_1(" <> StringRiffle[num /@ noise["Probabilities"][[2 ;; 4]], ", "] <> ") " <> qbs[Range[n]]}
stimDataNoise[_, _, _] := {}


(* ---- construction ---- *)

Options[QECStim] = {"Observable" -> "Z"};

QECStim::nological = "The code has no logical qubit, so a memory experiment has no logical operator to read out.";
QECStim::symbolic = "Stim reads numbers, and the noise depends on `1`; give those a value first.";

(* A noise model that failed has said why; the failure is passed on. *)
QECStim[_QECCode, f_ ? FailureQ, ___] := f

QECStim[code_QECCode, opts : OptionsPattern[]] :=
    QECStim[code, QECNoiseModel["Circuit"[<||>]], 1, opts]

QECStim[code_QECCode, noise_QECNoiseModel, opts : OptionsPattern[]] :=
    QECStim[code, noise, defaultRounds[First[code]], opts]

QECStim[code_QECCode, noise_QECNoiseModel, rounds_, opts : OptionsPattern[]] := With[
    {basis = OptionValue[QECStim, {opts}, "Observable"]},
    Which[
        ! MemberQ[{"X", "Z"}, basis],
            qecMessageFailure[QECStim::observable, basis],
        ! (IntegerQ[rounds] && rounds > 0),
            qecMessageFailure[QECSyndromeCircuit::rounds, rounds],
        noiseLevel[First[noise]] === "CodeCapacity",
            qecMessageFailure[QECStim::level],
        codeLogicalQubits[First[code]] === 0,
            qecMessageFailure[QECStim::nological],
        noiseSymbolicQ[First[noise]],
            qecMessageFailure[QECStim::symbolic, noiseVariables[First[noise]]],
        Count[codeCircuitInstructions[First[code], 1], {"MH", ___}] > 0,
            qecMessageFailure[QECStim::herald,
                Count[codeCircuitInstructions[First[code], 1], {"MH", ___}]],
        True,
            codeStimCircuit[First[code], First[noise], rounds, basis]
    ]
]

(* The no-argument forms are spelled out: with rest___ alone, code["Stim"] would tie
   with the catch-all code[prop_String] and lose to it. *)
QECCode[a_Association]["Stim"] := QECStim[QECCode[a]]
QECCode[a_Association]["Stim", rest__] := QECStim[QECCode[a], rest]


(* The detector model's own circuit, in Stim's language: the same code, noise and
   rounds, so a Stim run of this string samples the model this object describes.
   The writer emits the bare-ancilla extraction only; a model built from another
   extraction says so rather than handing back a different circuit. *)
QECDetectorModel::stimextraction = "The Stim writer emits the bare-ancilla extraction; this model was built with \"`1`\".";

(* "Stim", as a circuit's "Qiskit" and "QASM" are properties in the framework. *)
QECDetectorModel[a_Association]["Stim"] := detectorStimString[a]
QECDetectorModel[a_Association]["Stim", opts__] := detectorStimString[a, opts]

detectorStimString[a_Association, opts___] := With[
    {mode = Lookup[a, "Extraction", "BareAncilla"]},
    Which[
        Lookup[a, "Basis", All] =!= All,
            Message[QECDetectorModel::stimbasis, a["Basis"]]; Missing["NotAvailable", a["Basis"]],
        mode === "BareAncilla",
        QECStim[QECCode[a["Code"]], QECNoiseModel[a["Noise"]], a["Rounds"], opts],
        True,
        Message[QECDetectorModel::stimextraction, mode]; Missing["NotAvailable", mode]
    ]
]
