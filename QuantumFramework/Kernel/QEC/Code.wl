(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECCode]

PackageScope[qecFailure]
PackageScope[qecMessageFailure]
PackageScope[acceptEitherSpelling]
PackageScope[$eitherSpellingFunctions]

PackageScope[codeData]
PackageScope[codeBasis]
PackageScope[codeStabilizerCount]
PackageScope[codeLogicalQubits]
PackageScope[codeCheckOrder]
PackageScope[codeVectors]
PackageScope[fromVectors]

(* Declared here, defined in the files that follow, so that every file resolves
   them to the same symbol regardless of load order. *)
PackageScope[codeStandardForm]        (* Structure.wl *)
PackageScope[codeLogicalOperators]
PackageScope[codeDistance]
PackageScope[codeMinimumWeightLogical]
PackageScope[codeLogicalPauliQ]
PackageScope[codeStabilizerMemberQ]
PackageScope[codePauliQ]
PackageScope[codeCompletedGenerators]
PackageScope[codeCSSQ]
PackageScope[rowsCode]

PackageScope[codeSyndrome]            (* Syndrome.wl *)
PackageScope[codeSyndromeVector]
PackageScope[codeErrorVector]
PackageScope[codeSyndromeTable]
PackageScope[codeDecoder]
PackageScope[codeDecode]
PackageScope[codeCorrectionCycle]
PackageScope[codePhysicalCorrectionCycle]
PackageScope[codePerfectQ]

PackageScope[codeEncodingGates]       (* Encoder.wl *)
PackageScope[codeEncodingValidQ]
PackageScope[applyPauliVector]
PackageScope[applyGates]

PackageScope[codeDetectorModel]       (* DetectorModel.wl *)
PackageScope[defaultRounds]
PackageScope[nearTieCount]

PackageScope[demRate]                 (* Memory.wl *)
PackageScope[demGroups]
PackageScope[choiceQ]
PackageScope[oddEvenStep]
PackageScope[convolutionStep]
PackageScope[demRowKeys]

PackageScope[codeStimCircuit]         (* Stim.wl *)
PackageScope[recordDetectors]

PackageScope[noiseLevel]              (* Noise.wl *)
PackageScope[noiseQ]
PackageScope[noiseRecord]
PackageScope[exactNoise]
PackageScope[exactModel]
PackageScope[exactRates]
PackageScope[withNoise]
PackageScope[noiseMeasurementError]
PackageScope[noiseCircuitRates]
PackageScope[$QECCircuitLocations]

PackageScope[transversalScan]         (* Transversal.wl *)

PackageScope[codeCircuitInstructions] (* Circuit.wl *)
PackageScope[generatorInstructions]
PackageScope[framePropagate]
PackageScope[$circuitOneQubitOps]
PackageScope[instructionEngineGates]

PackageScope[$QECNamedCodes]          (* Families.wl *)

PackageScope[codeCosetRepresentatives]
PackageScope[logicalErrorRate]
PackageScope[exactEnumerableQ]
PackageScope[likelihoodRefusal]
PackageScope[withinResults]
PackageScope[decoderChoice]
PackageScope[decoderRefusal]
PackageScope[$decoderNames]

PackageScope[correctableWeight]              (* Syndrome.wl *)

PackageScope[gadgetLocationFaults]           (* ErrorCorrection.wl *)
PackageScope[halvesCorrection]

PackageScope[memoryRefusal]           (* QECCircuit.wl *)
PackageScope[basisRefusal]


(* THE CODE OBJECT.  A stabilizer code is a check matrix with a list of phases:

     "CheckMatrix"   m x 2n integer matrix, row i = {x1..xn, z1..zn}
     "Phases"        length-m list in Z4; Hermitian generators have 0 or 2
     "Qubits"        n

   Everything else is derived from these and computed once for each code. *)

QECCode::usage = "QECCode[{gen1, gen2, ...}] represents a stabilizer code with the given Pauli string generators.\nQECCode[name] builds a named code, \"BitFlipCode\", \"PhaseFlipCode\", \"5QubitCode\", \"SteaneCode\" (also \"7QubitCode\") or \"ShorCode\" (also \"9QubitCode\"), or a code family at its default size: \"Repetition\", \"PhaseRepetition\", \"DistanceTwo\", \"Hamming\", \"Surface\" or \"Toric\". The families \"CSS\", \"Concatenated\", \"Pasted\" and \"QubitRemoved\" need their parameters.\nQECCode[name[params]] builds a member of a code family, such as QECCode[\"Surface\"[3]], QECCode[\"Repetition\"[5]] or QECCode[\"CSS\"[hx, hz]].\nQECCode[\"Concatenated\"[outer, inner]] encodes every qubit of the outer code again with the inner code, which has one logical qubit.\nQECCode[\"Pasted\"[code1, code2, s1, s2]] puts two codes side by side: the first s1 generators of code1 and the first s2 of code2 act alone, and the rest are multiplied in pairs.\nQECCode[\"QubitRemoved\"[code, q]] removes qubit q, which uses up two generators; without q, the last qubit that can be removed.\nQECCode[ps] takes the generators of a Wolfram`QuantumFramework`PauliStabilizer as the checks of a code. PauliStabilizer[\"SteaneCode\"], like the other codes it names, is an encoded state, whose generators include a logical operator, so the code made from it has no logical qubit; QECCode[\"SteaneCode\"] has one.\ncode[\"TransversalGate\", g] gives the circuit that applies the gate g to every qubit of a block, and code[\"LogicalAction\", g] what it does to the logical qubits; with All in place of g, every one-qubit Clifford gate that keeps the code space.\ncode[\"ErrorProbability\", noise, pauli], code[\"MeanWeight\", noise], code[\"RandomErrors\", noise, count] and code[\"QuantumChannel\", noise, qubits] describe noise on its qubits; the usage of QECCircuit says how noise is written.\ncode[\"Pseudothreshold\", noise] gives the pseudothreshold for noise with one symbolic rate p: the rate below which one level of encoding fails less often than no encoding. It is found exactly, as the first value of p at which the logical rate reaches or passes the rate without encoding, on the values of p where the noise is a physical channel. The rate without encoding is that of k unprotected qubits, 1 - p_I^k, for perfect checks, and 1 - p_I for checks with wrong results, where p_I is the probability that a qubit has no error and k is the number of logical qubits; with \"Basis\" -> \"Z\" or \"X\" only the errors that change this readout count. For noise at every place of a circuit it is the rate that all its noisy places share, 2 p for \"Circuit\"[2 p], or the first symbol if they share none. Where there is no pseudothreshold the result is Missing with the reason. The options are those of QECLogicalErrorRate; \"Decoder\" names the decision.\ncode[\"Pseudothreshold\", noise, All] gives the report ps: ps[\"Value\"] is the pseudothreshold, ps[\"Reference\"] and ps[\"ReferenceKind\"] say with what the logical rate is compared, and ps[\"Properties\"] lists the rest, among them every crossing, the code, noise, decision, rounds and extraction it belongs to, the logical rate, the caveats that apply and a plot.\ncode[prop] gives a property; code[\"Properties\"] lists them.";


(* ---- equality ---- *)

(* Two codes are equal when they are the same code: the same number of qubits and the
   same stabilizer group, signs included, whatever generators were chosen for it --
   QuantumState and QuantumOperator compare what they represent the same way. *)
codeEqualQ[a1_Association, a2_Association] := a1 === a2 || (
    a1["Qubits"] === a2["Qubits"] &&
    Length[a1["CheckMatrix"]] === Length[a2["CheckMatrix"]] &&
    AllTrue[codeVectors[a2], codeStabilizerMemberQ[a1, #] &]
)

QECCode /: Equal[cs__QECCode] := AllTrue[Partition[First /@ {cs}, 2, 1], Apply[codeEqualQ]]
QECCode /: Unequal[cs__QECCode] := ! Equal[cs]


(* ---- failures, the framework's way ---- *)

(* A constructor that cannot build what it was asked for says why and returns a
   Failure carrying the same message, as QuantumState and QuantumChannel do:
   "InvalidName" for a name it does not know, "InvalidArguments" for a name it knows
   with parameters it cannot use. *)
SetAttributes[qecFailure, HoldRest]
qecFailure[tag_String, msg_MessageName, params___] := With[{ps = {params}},
    Message[msg, Sequence @@ ps];
    Failure[tag, <|"MessageTemplate" :> msg, "MessageParameters" -> ps|>]
]

(* The same for every other refusal: the message's own tag names the failure, so
   QECCode[{"XX", "XZ"}] gives Failure["noncomm", ...] and says why. *)
SetAttributes[qecMessageFailure, HoldAll]
(* Whether what was given is one of the choices, compared literally: a pattern such as
   "Matching" | "MinimumWeight" is not a choice, though it matches one. *)
choiceQ[choices_List, given_] := AnyTrue[choices, # === given &]

qecMessageFailure[msg : MessageName[_, tag_String], params___] := qecFailure[tag, msg, params]


(* Every internal function that walks an instruction list also accepts the public
   spelling: a list holding a rule or a measurement operator goes through
   instructionTuples (Gadget.wl) first.  Each file calls this for the functions
   it defines; qecOrderRules (Objects.wl) moves these rules in front of each function's
   own, which would otherwise take a list in the public spelling for a list of tuples. *)
$eitherSpellingFunctions = {};

acceptEitherSpelling[fs__Symbol] := (
    $eitherSpellingFunctions = Join[$eitherSpellingFunctions, {fs}];
    Scan[
        Function[f,
            f[instr : {___, _Rule | _Wolfram`QuantumFramework`QuantumMeasurementOperator, ___}, rest___] :=
                f[instructionTuples[instr], rest]
        ],
        {fs}
    ]
)


(* ---- accessors on the data association ---- *)

codeData[QECCode[a_Association]] := a
codeStabilizerCount[a_Association] := Length[a["CheckMatrix"]]
codeLogicalQubits[a_Association] := a["Qubits"] - Length[a["CheckMatrix"]]

(* The order in which the bare-ancilla circuit touches each generator's qubits.  It
   is not part of the code -- any order gives the same stabilizer group -- but it
   decides which pairs of data errors one ancilla fault leaves behind (the hook error
   of Got26 sec. 12.1.1), so a family whose geometry fixes a good order carries it as
   "CheckOrder"; any other code gets its supports in qubit order. *)
codeCheckOrder[a_Association] := Lookup[a, "CheckOrder", rowSupport /@ a["CheckMatrix"]]

(* Generator rows in full Pauli-row form {x|z|e}. *)
codeVectors[a_Association] := MapThread[Append, {a["CheckMatrix"], a["Phases"]}]

(* Echelon basis of the check matrix, memoised: every stabilizer-membership
   question reduces against this instead of re-running elimination. *)
codeBasis[a_Association] := qecMemoKey[codeBasis[a]] = gf2Basis[a["CheckMatrix"]]


(* The data of the code with these generators, taken as they are.  A phase is a power of i,
   so it is stored mod 4. *)
rowsCode[rows : {__List}] := <|"CheckMatrix" -> symplecticPart /@ rows, "Phases" -> Mod[phasePart /@ rows, 4], "Qubits" -> pauliQubits[First[rows]]|>


(* ---- construction ---- *)

QECCode::gens = "Generators must be valid Pauli strings or Pauli rows, all acting on the same number of qubits.";
QECCode::phase = "Generator `1` carries the phase `2`, so it is not Hermitian and has no +1 eigenspace; stabilizer generators need phase 1 or -1.";
QECCode::noncomm = "Generators `1` and `2` do not commute.";
QECCode::dep = "Generators are not independent: the check matrix has rank `1` but `2` generators were given.";
QECCode::overcomplete = "`1` generators were given on `2` qubits; a stabilizer code needs at most n.";

(* The first pair of rows that anticommute: the symplectic Gram matrix (entry (i,j) is 0
   exactly when generators i and j commute). *)
anticommutingPair[mat_] := FirstPosition[
    rowProducts[mat, swapHalves[mat]], 1, Missing["None"], {2}
]

fromVectors[vecs : {__List}] /; ! (AllTrue[vecs, pauliQ] && SameQ @@ (Length /@ vecs)) :=
    qecMessageFailure[QECCode::gens]

(* A generator with odd phase e has eigenvalues +-i, so its +1 eigenspace is empty and
   the code space it defines is {0}.  Commutation and rank read only the symplectic
   part, so the phase is checked here, before either. *)
fromVectors[vecs : {__List}] /; ! AllTrue[vecs, EvenQ[Last[#]] &] :=
    With[{bad = SelectFirst[vecs, OddQ[Last[#]] &]},
        qecMessageFailure[QECCode::phase, pauliString[bad], I ^ Last[bad]]
    ]

fromVectors[vecs : {__List}] /; Length[vecs] > pauliQubits[First[vecs]] :=
    qecMessageFailure[QECCode::overcomplete, Length[vecs], pauliQubits[First[vecs]]]

fromVectors[vecs : {__List}] := With[{mat = symplecticPart /@ vecs},
    Replace[anticommutingPair[mat], {
        {i_, j_} :> qecMessageFailure[QECCode::noncomm, pauliString[vecs[[i]]], pauliString[vecs[[j]]]],
        _Missing :> With[{rank = gf2Rank[mat]},
            If[ rank === Length[vecs],
                QECCode[rowsCode[vecs]],
                qecMessageFailure[QECCode::dep, rank, Length[vecs]]
            ]
        ]
    }]
]

QECCode[gens : {__String ? pauliQ}] := fromVectors[pauliVector /@ gens]

QECCode[gens : {__String}] := qecMessageFailure[QECCode::gens]

QECCode[vecs : {{__Integer} ..}] := fromVectors[vecs]

QECCode[ps_Wolfram`QuantumFramework`PauliStabilizer] := QECCode[ps["Stabilizers"]]


(* ---- properties ---- *)

$codeDirectProperties = {
    "CheckMatrix", "Phases", "Qubits", "Generators", "GeneratorVectors", "Signs",
    "StabilizerCount", "LogicalQubits"
};

$codeDerivedProperties = {
    "Parameters", "Distance", "MinimumWeightLogical", "LogicalOperators", "LogicalX", "LogicalZ",
    "StandardForm", "CompletedGenerators", "SyndromeTable", "Decoder", "PerfectQ", "CSSQ", "SyndromeCircuit", "CheckOrder",
    "EncodingGates", "EncodingCircuit", "EncodingCircuitValidQ", "PauliStabilizer", "State",
    "Encoder", "Codewords", "Codespace", "SyndromeMeasurement",
    "WeightEnumerator", "SignedWeightEnumerator", "DualWeightEnumerator"
};

$codeParametrizedProperties = {
    "Syndrome", "Decode", "Decoder", "LogicalErrorRate", "CorrectionCycle", "PhysicalCorrectionCycle",
    "LogicalPauliQ", "StabilizerMemberQ",
    "Recovery", "LogicalChannel", "LogicalPauliProbabilities", "KnillLaflammeMatrix", "CorrectableQ",
    "Stim", "CodespaceProbability", "TransversalGate", "LogicalAction",
    "ErrorProbability", "MeanWeight", "RandomError", "RandomErrors", "QuantumChannel", "Pseudothreshold"
};


(* "Decoder" belongs to two of the three lists, because code["Decoder"] (the lookup
   table) and code["Decoder", noise] (the coset map) are two call shapes of one name.
   Both dispatches stay; the listing names it once. *)
QECCode[_Association]["Properties"] :=
    DeleteDuplicates @ Join[$codeDirectProperties, $codeDerivedProperties, $codeParametrizedProperties]

QECCode[a_Association]["CheckMatrix"] := a["CheckMatrix"]
QECCode[a_Association]["Phases"] := a["Phases"]
QECCode[a_Association]["Qubits"] := a["Qubits"]
QECCode[a_Association]["StabilizerCount"] := codeStabilizerCount[a]
QECCode[a_Association]["LogicalQubits"] := codeLogicalQubits[a]
QECCode[a_Association]["GeneratorVectors"] := codeVectors[a]
QECCode[a_Association]["Generators"] := pauliString /@ codeVectors[a]
QECCode[a_Association]["Signs"] := I ^ a["Phases"]

QECCode[a_Association]["Parameters"] := {a["Qubits"], codeLogicalQubits[a], codeDistance[a]}
QECCode[a_Association]["Distance"] := codeDistance[a]
QECCode[a_Association]["MinimumWeightLogical"] := codeMinimumWeightLogical[a]
QECCode[a_Association]["LogicalOperators"] := codeLogicalOperators[a]
QECCode[a_Association]["LogicalX"] := codeLogicalOperators[a]["X"]
QECCode[a_Association]["LogicalZ"] := codeLogicalOperators[a]["Z"]
QECCode[a_Association]["StandardForm"] := codeStandardForm[a]
QECCode[a_Association]["CompletedGenerators"] := codeCompletedGenerators[a]

QECCode[a_Association]["SyndromeTable"] := codeSyndromeTable[a]
QECCode[a_Association]["Decoder"] := withinResults[codeDecoder[a]]
(* a table with more entries than the limit allows is not given out *)
withinResults[table_Association] /; Length[table] > qecLimit["Results"] := Missing["TooLarge", Length[table]]
withinResults[table_] := table

(* Given a noise model, the decoder stops being a minimum-weight table and becomes
   an inference: for each syndrome, the coset carrying the most probability.

   Weighing cosets means enumerating them, so this refuses rather than grinding on a
   code that cannot be enumerated; code["Decoder", w] is the cheap table for those. *)
QECCode[a_Association]["Decoder", spec_ ? noiseQ] := withNoise[a, spec,
    Function[noise, Replace[likelihoodRefusal[a, noise], None :> Replace[codeCosetRepresentatives[a, noise],
        table_Association :> withinResults[onPieces[pauliString, #] & /@ table]]]]]

QECCode[a_Association]["LogicalErrorRate", spec_ ? noiseQ, rest___] := QECLogicalErrorRate[QECCode[a], spec, rest]
QECCode[a_Association]["Decoder", maxWeight_Integer] := withinResults[codeDecoderToWeight[a, maxWeight]]
QECCode[a_Association]["PerfectQ"] := codePerfectQ[a]
QECCode[a_Association]["CSSQ"] := codeCSSQ[a]

QECCode[a_Association]["CheckOrder"] := codeCheckOrder[a]
(* the memory circuit of the code with no noise, one ancilla for each check and one round
   unless told otherwise *)
QECCode[a_Association]["SyndromeCircuit"] := QECCode[a]["SyndromeCircuit", 1]
QECCode[a_Association]["SyndromeCircuit", rounds_Integer ? Positive] :=
    QECCircuit[QECCode[a], "Circuit"[0], rounds, "Extraction" -> "BareAncilla", "Basis" -> All]
QECCode[_Association]["SyndromeCircuit", rounds_] := qecMessageFailure[QECCircuit::rounds, rounds]

QECCode[a_Association]["EncodingGates"] := codeEncodingGates[a]
QECCode[a_Association]["EncodingCircuit"] := Wolfram`QuantumFramework`QuantumCircuitOperator[codeEncodingGates[a]]
QECCode[a_Association]["EncodingCircuitValidQ"] := codeEncodingValidQ[a]

(* The engine holds states, and m < n generators do not fix one: they fix a
   2^(n-m)-dimensional space.  So the code is handed over completed to n generators
   (codeCompletedGenerators): with every logical Z at +1, they pin logical zero.  The engine
   refuses the bare generators, whose rank is below n. *)
QECCode[a_Association]["PauliStabilizer"] :=
    Wolfram`QuantumFramework`PauliStabilizer[pauliString /@ codeCompletedGenerators[a]]
QECCode[a_Association]["State"] := QECCode[a]["PauliStabilizer"]["State"]

QECCode[a_Association]["Syndrome", err_] := codeSyndrome[a, err]

QECCode[a_Association]["Decode", syn_] := codeDecode[a, syn]
QECCode[a_Association]["CorrectionCycle", err_] := codeCorrectionCycle[a, err]
QECCode[a_Association]["PhysicalCorrectionCycle", err_] := codePhysicalCorrectionCycle[a, err]
QECCode[a_Association]["LogicalPauliQ", p_] := codeLogicalPauliQ[a, p]
QECCode[a_Association]["StabilizerMemberQ", p_] := codeStabilizerMemberQ[a, p]

(* A gate applied qubit by qubit, as a circuit; with All, the one-qubit Clifford gates that
   keep the code space, each with its action on the logical qubits. *)
QECCode[a_Association]["TransversalGate" | "LogicalAction", All] := transversalScan[a]
QECCode[a_Association]["TransversalGate", gate_, opts : OptionsPattern[]] := QECCircuit[QECCode[a], "TransversalGate"[gate], opts]
QECCode[a_Association]["LogicalAction", gate_, opts : OptionsPattern[]] :=
    Replace[QECCode[a]["TransversalGate", gate, opts], circ_QECCircuit :> circ["LogicalAction"]]



(* ---- formatting ---- *)

(* Collapsed rows are cheap data only; the expensive properties (distance, logical
   operators) sit behind Dynamic so opening the box is what pays for them. *)
QECCode /: MakeBoxes[obj : QECCode[a_Association] /; KeyExistsQ[a, "CheckMatrix"], form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECCode,
        obj,
        ArrayPlot[a["CheckMatrix"], Mesh -> All, MeshStyle -> GrayLevel[0.8],
            ColorRules -> {0 -> White, 1 -> RGBColor[0.15, 0.5, 0.65]},
            ImageSize -> {Automatic, 34}, Frame -> False],
        {
            BoxForm`SummaryItem[{"Qubits: ", a["Qubits"]}],
            BoxForm`SummaryItem[{"Logical qubits: ", codeLogicalQubits[a]}],
            BoxForm`SummaryItem[{"Generators: ", codeStabilizerCount[a]}]
        },
        {
            BoxForm`SummaryItem[{"Stabilizers: ", Row[pauliString /@ codeVectors[a], ", "]}],
            BoxForm`SummaryItem[{"Parameters: ", Dynamic[Row[{"[[", Row[obj["Parameters"], ","], "]]"}]]}],
            BoxForm`SummaryItem[{"Logical X: ", Dynamic[obj["LogicalX"]]}],
            BoxForm`SummaryItem[{"Logical Z: ", Dynamic[obj["LogicalZ"]]}],
            BoxForm`SummaryItem[{"CSS: ", Dynamic[obj["CSSQ"]]}]
        },
        form,
        "Interpretable" -> False
    ]
