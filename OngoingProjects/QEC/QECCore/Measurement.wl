(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[buildPauliMeasurement]

PackageScope[catMeasureInstructions]
PackageScope[pauliMeasureInstructions]
PackageScope[pauliMeasureRepetitions]
PackageScope[pauliMeasureOutcome]
PackageScope[pauliMeasureDataWeights]
PackageScope[pauliMeasureSkipIndices]
PackageScope[codeExtraction]
PackageScope[recordSyndromes]
PackageScope[referenceSyndrome]


(* FAULT-TOLERANT MEASUREMENT OF A PAULI WITH CAT STATES (Got26 sec. 12.1.2-12.1.5, figs. 12.2
   and 12.5, Theorem 12.1).

   ONE ATTEMPT.  Each qubit of the cat state of Cat.wl acts on one data qubit, so a fault on it
   becomes at most one data error.  The eigenvalue is read by
       H^(tensor m) (|0...0> + (-1)^b |1...1>) = sum over wt(x) = b (mod 2),
   so b is the parity of the m outcomes (eqs. 12.1-12.3).  A controlled letter L is U, CZ, U^-1
   with U L U^-1 = Z, the same rotations as in generatorInstructions of Circuit.wl.

   REPETITION.  A bit flip just before a readout, or a phase error earlier, flips the reported b.
   So 2t + 1 attempts are made, each with a new cat state, and the majority is taken.

   ERRORS OF THE DATA.  An error E of the data with E P = -P E flips every attempt alike, and
   repetition does not help (sec. 12.1.4).  An error correction between the attempts does:
   "ErrorCorrection" -> "Steane".  The default is None, and then the measurement is correct
   against faults of the ancilla only and "MeasurementCorrectQ" is False.

   P is used as given.  Two representatives of one logical operator can behave differently, since
   a single error can anticommute with one and commute with the other. *)

QECCircuit::pauli = "`1` is not a Pauli on `2` qubits.";
QECCircuit::identity = "The identity has no eigenvalue to measure.";
QECCircuit::repetitions = "The number of repetitions must be a positive integer; got `1`.";
QECCircuit::correction = "\"ErrorCorrection\" -> `1` is not a known sub-gadget; use None or \"Steane\".";
QECCircuit::correctioncss = "Steane error correction needs a CSS code, and this one is not. Use \"ErrorCorrection\" -> None, or a CSS code; Shor error correction, which has no such restriction, is not built.";


(* ---- one attempt ---- *)

(* The transversal controlled-P, then the Hadamard transform and the readout.  The
   cat qubits are handed in already prepared and verified; this is only the part
   that spends them.  cat[[j]] pairs with the j-th qubit of P's support, which is
   the transversality the whole construction exists for. *)
catMeasureInstructions[v_List, n_Integer, cat_List] := With[
    {support = rowSupport[v]},
    Join[
        rotation[basisGate, v, n, support],
        Thread[{"CZ", Take[cat, Length[support]], support}],
        rotation[unbasisGate, v, n, support],
        {"H", #} & /@ cat,
        {"M", #} & /@ cat
    ]
]


(* ---- the whole gadget ---- *)

(* A code correcting t errors needs 2t+1 repetitions (Theorem 12.1).  t is taken
   from the distance as usual, and a distance-one code gets one repetition, which
   is the honest answer: there is nothing to be fault tolerant about. *)
pauliMeasureRepetitions[d_Integer] := 2 correctableWeight[d] + 1

(* A code with no logical qubit has no finite distance, so nothing sets the number. *)
pauliMeasureRepetitions[Infinity] := Infinity

(* Figure 12.5: repetitions of (fresh verified cat, transversal measurement,
   readout), with an error-correction sub-gadget between them.  The cat qubits are
   reset by each preparation, so the repetitions reuse them rather than needing
   2t+1 separate cats worth of hardware. *)
pauliMeasureInstructions[
    v_List, n_Integer, cat_List, check_Integer, pairs_List,
    catReps_Integer, reps_Integer, ec_
] := Catenate @ ConstantArray[
    Join[
        catInstructions[cat, check, pairs, catReps],
        catMeasureInstructions[v, n, cat],
        Replace[ec, None -> {}]
    ],
    reps
]


(* ---- reading the answer ---- *)

(* One repetition contributes m record bits whose parity is its reported eigenvalue
   (eqs. 12.1-12.3); the gadget's answer is the majority over repetitions.  With an
   odd number of repetitions there is always a majority -- which is exactly why
   Got26 can use 2t+1 here while sec. 12.2.2 rejects majority voting for a whole
   syndrome, where the 2^(n-k) possible values may have no majority at all.  A repetition
   may record more than its cat: the m bits of the cat come first in it. *)
pauliMeasureOutcome[record_List, m_Integer, reps_Integer] := majorityVote[catVotes[record, m, reps]]

(* The outcome of a gadget from everything it measured.  The corrections are not applied to
   the data but carried along (sec. 12.5.2), so an error that a correction has found is
   still there in the later repetitions, and turns their votes over when it anticommutes
   with P.  Each vote is therefore read with the correction found just before it. *)
pauliMeasureOutcome[a_Association, record_List] := With[
    {reps = a["Repetitions"], m = Length[a["Support"]], n = a["DataQubits"]},
    {votes = catVotes[record, m, reps]},
    If[ a["ErrorCorrection"] === None,
        majorityVote[votes],
        With[{found = Function[part,
                symplecticProduct[Append[Join @@ halvesCorrection[a["Code"], Take[part, -2 n], OptionValue[buildErrorCorrection, "Order"]], 0], Append[a["Pauli"], 0]]] /@
                Partition[record, Length[record] / reps]},
            majorityVote[BitXor[votes, Prepend[Most[found], 0]]]
        ]
    ]
]

catVotes[record_List, m_Integer, reps_Integer] := Mod[Total[Take[#, m]], 2] & /@ Partition[record, Length[record] / reps]
majorityVote[bits_List] := Boole[Total[bits] > Length[bits] / 2]


(* ---- the proof obligation ---- *)

(* THE DATA ERROR LEFT BY EACH SINGLE FAULT, read in three ways:
   - Modulo P.  X on all cat qubits stabilizes the cat state, so an X pattern and its complement
     are one error, and on the data the two differ by P.
   - Only over runs that are kept.  A fault early in the preparation of the cat state would reach
     several data qubits, but a check fires and the run is rejected.  Theorem 12.1 needs this
     conditional statement.
   - Without the preparation of the ancillas of an error correction between the attempts.  Its
     encoder is not fault tolerant, and its effect is given by "PreparationDataWeights" of that
     gadget.
   Then a single fault leaves at most one data error. *)
pauliMeasureDataWeights[instr_List, nq_Integer, n_Integer, v_List] :=
    pauliMeasureDataWeights[instr, nq, n, v, {}]

pauliMeasureDataWeights[instr_List, nq_Integer, n_Integer, v_List, skip_List] := With[
    (* every single fault outside the skipped indices, carried through in one batch *)
    {run = framePropagateBatch[instr, nq,
        List /@ Tuples[{Complement[Range[0, Length[instr]], skip], Range[nq], $oneQubitPaulis}]]},
    (* the data part of the frame of every accepted run: no herald fired *)
    {accepted = Pick[
        Join[run["Frame"][[1, All, ;; n]], run["Frame"][[2, All, ;; n]], 2],
        Total[run["Heralds"], {2}],
        0
    ]},
    DeleteDuplicates[Min[rowWeight[#], rowWeight[BitXor[#, Take[v, 2 n]]]] & /@ accepted]
]

acceptEitherSpelling[pauliMeasureDataWeights];


(* ---- construction ---- *)

Options[buildPauliMeasurement] = {
    "Pairs" -> Automatic,
    "CatRepetitions" -> 1,
    "ErrorCorrection" -> None
};

(* The record of QECCircuit[code, "PauliMeasurement"[...]], or the refusal. *)
buildPauliMeasurement[code_QECCode, p_, opts : OptionsPattern[buildPauliMeasurement]] :=
    buildPauliMeasurement[code, p, pauliMeasureRepetitions[code["Distance"]], opts]

buildPauliMeasurement[code_QECCode, p_, reps_, opts : OptionsPattern[buildPauliMeasurement]] := With[
    {n = code["Qubits"], ec = OptionValue["ErrorCorrection"],
     (* pauliQ is the message-free guard the Pauli layer provides for exactly this
        question, so asking it is what the house rule wants instead of silencing
        pauliVector's complaint.  The size and phase conditions are separate because
        they are different refusals: a Pauli on the wrong number of qubits, and a Pauli
        carrying a phase, whose Hermitian representative is what this gadget measures. *)
     v = If[pauliQ[p], pauliVector[p], $Failed]},
    Which[
        ! codePauliQ[First[code], v] || Last[v] =!= 0,
            qecMessageFailure[QECCircuit::pauli, p, n],
        ! (IntegerQ[reps] && reps > 0),
            qecMessageFailure[QECCircuit::repetitions, reps],
        ! choiceQ[{None, "Steane"}, ec],
            qecMessageFailure[QECCircuit::correction, ec],
        ec === "Steane" && ! codeCSSQ[First[code]],
            qecMessageFailure[QECCircuit::correctioncss],
        rowSupport[v] === {},
            qecMessageFailure[QECCircuit::identity],
        True,
            pauliMeasurementGadget[code, v, reps, ec, OptionValue["Pairs"], OptionValue["CatRepetitions"]]
    ]
]


pauliMeasurementGadget[code_QECCode, v_List, reps_Integer, ec_, pairSpec_, catReps_] := With[
    {n = code["Qubits"], support = rowSupport[v]},
    {cat = Range[n + 1, n + Length[support]], check = n + Length[support] + 1,
     pairs = Replace[pairSpec, Automatic :> catCheckPairs[Length[support]]]},
    (* The EC sub-gadget brings its own block of n ancillas, placed past the cat's
       check qubit.  It is spliced AFTER each repetition and not before the first:
       Got26 sec. 12.1.4 notes that one at the start would be redundant, since the
       standard FT simulation (Def 10.6) already puts an EC between every adjacent
       pair of gadgets. *)
    {ecGadget = If[ec === "Steane", buildErrorCorrection[code, check], None]},
    Replace[catRefusal[Length[support], pairs, catReps], None :> <|
        "Code" -> If[ec === "Steane", ecGadget["Code"], First[code]],
        "Pauli" -> Take[v, 2 n],
        "Support" -> support,
        "DataQubits" -> n,
        "CatQubits" -> cat,
        "CheckQubit" -> check,
        "Pairs" -> pairs,
        "CatRepetitions" -> catReps,
        "Repetitions" -> reps,
        "ErrorCorrection" -> ec,
        "Qubits" -> If[ecGadget === None, check, ecGadget["Qubits"]],
        "Instructions" -> pauliMeasureInstructions[
            v, n, cat, check, pairs, catReps, reps,
            If[ecGadget === None, None, ecGadget["Instructions"]]
        ]
    |>]
]


(* ---- properties ---- *)

gadgetPropertyNames["PauliMeasurement"] = {
    "Pauli", "Support", "Weight", "Repetitions", "CatRepetitions", "DataQubits", "CatQubits",
    "CheckQubit", "Pairs", "Cat", "ErrorCorrection", "TransversalQ", "DataWeights", "MaxDataWeight",
    "MeasurementCorrectQ", "OpenAssumptions"
};


gadgetProperty["PauliMeasurement", a_Association, prop : ("Support" | "Repetitions" |
    "CatRepetitions" | "DataQubits" | "CatQubits" | "CheckQubit" | "Pairs" |
    "ErrorCorrection")] := a[prop]

gadgetProperty["PauliMeasurement", a_Association, "Pauli"] := pauliString[Append[a["Pauli"], 0]]
gadgetProperty["PauliMeasurement", a_Association, "Weight"] := Length[a["Support"]]

gadgetProperty["PauliMeasurement", a_Association, "Cat"] :=
    QECCircuit[Prepend[catGadget[a["CatQubits"], a["CheckQubit"], a["Pairs"], a["CatRepetitions"]], "Kind" -> "CatState"]]

(* Transversality is a structural claim and is checked structurally: no cat qubit
   shares a two-qubit gate with more than one data qubit. *)
gadgetProperty["PauliMeasurement", a_Association, "TransversalQ"] := With[
    {n = a["DataQubits"]},
    AllTrue[
        a["CatQubits"],
        Function[c,
            Length @ DeleteDuplicates @ Cases[
                a["Instructions"],
                {op_ /; MemberQ[$circuitTwoQubitOps, op], x_, y_} /;
                    (x === c && y <= n) || (y === c && x <= n) :> If[x === c, y, x]
            ] <= 1
        ]
    ]
]

(* The number this gadget exists to make small: one over every single fault, against
   three for the bare-ancilla extraction of the same weight. *)
(* The instruction indices belonging to a spliced EC gadget's ancilla preparation,
   one copy per repetition.  Each repetition is (cat, cat measurement, EC), so the
   EC block of repetition r starts at a fixed stride, and the EC gadget names which
   of its own indices are preparation. *)
pauliMeasureSkipIndices[a_Association] /; a["ErrorCorrection"] === None := {}

pauliMeasureSkipIndices[a_Association] := With[
    {ec = buildErrorCorrection[QECCode[a["Code"]], a["CheckQubit"]]},
    {prep = ec["RegionIndices"]["Preparation"],
     stride = Length[a["Instructions"]] / a["Repetitions"]},
    Catenate @ Table[(r - 1) stride + (stride - Length[ec["Instructions"]]) + prep, {r, a["Repetitions"]}]
]

measurementDataWeights[a_Association] := pauliMeasureDataWeights[
    a["Instructions"], a["Qubits"], a["DataQubits"], a["Pauli"], pauliMeasureSkipIndices[a]]

gadgetProperty["PauliMeasurement", a_Association, "DataWeights"] := Sort[measurementDataWeights[a]]
gadgetProperty["PauliMeasurement", a_Association, "MaxDataWeight"] := Max[measurementDataWeights[a]]

(* WHAT THEOREM 12.1 ASKS FOR, given clean ancillas for the error correction:

     - error correction between the repetitions, and enough of them for the distance;
     - a Pauli that commutes with every stabilizer.  Measuring any other one takes the
       state out of the code, and the correction that puts it back destroys the
       eigenvalue that was read;
     - a cat state on which s <= t faults leave at most s errors.  After the cat is made
       each location touches one data qubit, so it adds at most one more.

   The conditions that do not hold, each in a sentence.  Missing["TooLarge"] stands for the
   last one when it has more combinations of faults than can be gone through. *)
measurementObstacles[a_Association] := With[
    {code = a["Code"], m = Length[a["Support"]]},
    {t = codeCorrectableWeight[code]},
    {
        If[a["ErrorCorrection"] === None,
            "No error correction is spliced between repetitions, so a data error anticommuting with the measured Pauli defeats every repetition alike (Got26 sec. 12.1.4). The gadget handles ancilla faults only.", Nothing],
        If[a["Repetitions"] < 2 codeCorrectableWeight[code] + 1,
            "There are fewer repetitions than the 2t + 1 that the distance of the code asks for, so t faults can give a wrong majority.", Nothing],
        If[MemberQ[codeSyndromeVector[code, Append[a["Pauli"], 0]], 1],
            "The measured Pauli anticommutes with a stabilizer of the code, so measuring it takes the state out of the code.", Nothing],
        Replace[catFaultTolerantQ[m, a["Pairs"], a["CatRepetitions"], t], {
            True -> Nothing,
            False -> "The checks of the cat state let s faults leave more than s errors on it, for some s up to the number of errors the code corrects. More \"CatRepetitions\" or other \"Pairs\" may prevent it."}]
    }
]

gadgetProperty["PauliMeasurement", a_Association, "MeasurementCorrectQ"] := Replace[measurementObstacles[a], {
    {} -> True,
    {only_Missing} :> only,
    _ -> False
}]

(* What the structure still rests on.  The EC sub-gadget carries its own, and the
   measurement gadget inherits them rather than hiding them behind a True above. *)
gadgetProperty["PauliMeasurement", a_Association, "OpenAssumptions"] := Join[
    Replace[measurementObstacles[a], _Missing ->
        "Whether the checks of the cat state suffice for as many faults as the code corrects is not decided: there are too many combinations of faults.", {1}],
    If[ a["ErrorCorrection"] === None, {},
        gadgetProperty["SteaneCorrection", buildErrorCorrection[QECCode[a["Code"]], a["CheckQubit"]], "OpenAssumptions"]]
]


(* ---- the extraction a detector model can actually consume ---- *)

(* CAT STATES IN A MEMORY.  In a detector model the effect of a set of faults is the XOR of their
   effects.  The majority of 2t + 1 attempts is not linear, so the gadget of Theorem 12.1 cannot
   be part of one.  The parity of the m outcomes of one cat state is linear (eqs. 12.1-12.3).  So
   "Transversal" extraction uses one cat qubit for each letter, which keeps one fault from
   reaching several data qubits, and leaves the repetition to the rounds and their detectors, as
   is usual for surface codes (Got26 sec. 12.5.1). *)

$codeExtractions = {"BareAncilla", "Transversal"};

(* Instructions, qubit count, and how many record bits each generator contributes
   per round.  The block sizes are what lets recordSyndromes reduce a record to a
   syndrome without knowing which extraction produced it. *)
codeExtraction[a_Association, rounds_Integer, "BareAncilla"] := <|
    "Instructions" -> codeCircuitInstructions[a, rounds],
    "Qubits" -> a["Qubits"] + codeStabilizerCount[a],
    "BlockSizes" -> ConstantArray[1, codeStabilizerCount[a]]
|>

codeExtraction[a_Association, rounds_Integer, "Transversal"] :=
    qecMemoKey[codeExtraction[a, rounds, "Transversal"]] = With[
    {n = a["Qubits"], mat = a["CheckMatrix"]},
    {supports = rowSupport /@ mat},
    (* One cat block and one check qubit, reset and reused by every generator of every
       round, exactly as the bare ancillas are.  A generator of weight w takes the
       first w of them. *)
    {cat = Range[n + 1, n + Max[Length /@ supports]], check = n + Max[Length /@ supports] + 1},
    <|
        "Instructions" -> Catenate @ ConstantArray[
            Catenate @ MapThread[transversalCheck[#1, n, Take[cat, Length[#2]], check] &, {mat, supports}],
            rounds
        ],
        "Qubits" -> check,
        "BlockSizes" -> Length /@ supports
    |>
]

(* One generator measured through its own verified cat. *)
transversalCheck[v_List, n_Integer, sub_List, check_Integer] := Join[
    catInstructions[sub, check, catCheckPairs[Length[sub]], 1],
    catMeasureInstructions[v, n, sub]
]

(* THE REFERENCE VALUE OF A CHECK is the bit its measurement gives on the code space when
   nothing goes wrong: 0 for a check of sign +1, and 1 for one of sign -1. *)
referenceSyndrome[a_Association] := Quotient[a["Phases"], 2]

(* A measurement record, reduced to one syndrome bit per generator per round: the parity of
   the generator's block of bits, which is the eigenvalue the Hadamard transform encodes and
   is linear, with the generator's reference value taken out.  A Pauli frame records only
   what the faults have flipped, so there the reference value is out already and is left at
   0.  With one bit per block the parity is the bit itself. *)
recordSyndromes[record_List, blocks_List, rounds_Integer, reference_List] :=
    BitXor[recordSyndromes[record, blocks, rounds], Catenate[ConstantArray[reference, rounds]]]
recordSyndromes[record_List, blocks : {1 ...}, rounds_Integer] := Take[record, rounds Length[blocks]]

recordSyndromes[record_List, blocks_List, rounds_Integer] := Catenate[
    Mod[Total /@ TakeList[#, blocks], 2] & /@ Partition[Take[record, rounds Total[blocks]], Total[blocks]]
]
