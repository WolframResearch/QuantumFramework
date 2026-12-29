(* ::Package:: *)

(* ============================================================================
   Tests/StimImport.wlt

   QECCircuit[stim, marker -> p]: a circuit in Stim's text format read into a detector
   model, with the circuit's own detectors and observable.

   The circuit below is Stim's generated distance-3 rotated surface-code Z memory
   over one round (stim.Circuit.generated("surface_code:rotated_memory_z",
   distance=3, rounds=1, ...) with every noise rate 0.003), written by Stim 1.15.0
   and frozen here so that the file needs no Python.  The expected values were
   checked against Stim by StimCrossCheck/import/check.py: every one of the 453
   single-fault outcomes, the whole joint law of detectors and observable exactly
   (as polynomials in p, and as rationals at p = 1/1000 and 3/1000), and the
   optimal failure probability.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

stimScope[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];

stimMemory1 = "QUBIT_COORDS(1, 1) 1
QUBIT_COORDS(2, 0) 2
QUBIT_COORDS(3, 1) 3
QUBIT_COORDS(5, 1) 5
QUBIT_COORDS(1, 3) 8
QUBIT_COORDS(2, 2) 9
QUBIT_COORDS(3, 3) 10
QUBIT_COORDS(4, 2) 11
QUBIT_COORDS(5, 3) 12
QUBIT_COORDS(6, 2) 13
QUBIT_COORDS(0, 4) 14
QUBIT_COORDS(1, 5) 15
QUBIT_COORDS(2, 4) 16
QUBIT_COORDS(3, 5) 17
QUBIT_COORDS(4, 4) 18
QUBIT_COORDS(5, 5) 19
QUBIT_COORDS(4, 6) 25
R 1 3 5 8 10 12 15 17 19
X_ERROR(0.003) 1 3 5 8 10 12 15 17 19
R 2 9 11 13 14 16 18 25
X_ERROR(0.003) 2 9 11 13 14 16 18 25
TICK
DEPOLARIZE1(0.003) 1 3 5 8 10 12 15 17 19
H 2 11 16 25
DEPOLARIZE1(0.003) 2 11 16 25
TICK
CX 2 3 16 17 11 12 15 14 10 9 19 18
DEPOLARIZE2(0.003) 2 3 16 17 11 12 15 14 10 9 19 18
TICK
CX 2 1 16 15 11 10 8 14 3 9 12 18
DEPOLARIZE2(0.003) 2 1 16 15 11 10 8 14 3 9 12 18
TICK
CX 16 10 11 5 25 19 8 9 17 18 12 13
DEPOLARIZE2(0.003) 16 10 11 5 25 19 8 9 17 18 12 13
TICK
CX 16 8 11 3 25 17 1 9 10 18 5 13
DEPOLARIZE2(0.003) 16 8 11 3 25 17 1 9 10 18 5 13
TICK
H 2 11 16 25
DEPOLARIZE1(0.003) 2 11 16 25
TICK
X_ERROR(0.003) 2 9 11 13 14 16 18 25
MR 2 9 11 13 14 16 18 25
X_ERROR(0.003) 2 9 11 13 14 16 18 25
DETECTOR(0, 4, 0) rec[-4]
DETECTOR(2, 2, 0) rec[-7]
DETECTOR(4, 4, 0) rec[-2]
DETECTOR(6, 2, 0) rec[-5]
X_ERROR(0.003) 1 3 5 8 10 12 15 17 19
M 1 3 5 8 10 12 15 17 19
DETECTOR(0, 4, 1) rec[-3] rec[-6] rec[-13]
DETECTOR(2, 2, 1) rec[-5] rec[-6] rec[-8] rec[-9] rec[-16]
DETECTOR(4, 4, 1) rec[-1] rec[-2] rec[-4] rec[-5] rec[-11]
DETECTOR(6, 2, 1) rec[-4] rec[-7] rec[-14]
OBSERVABLE_INCLUDE(0) rec[-7] rec[-8] rec[-9]";

(* the detector model of a circuit, or the refusal of the circuit *)
stimDetectorModel[source_, rule_] := Replace[QECCircuit[source, rule], circ_QECCircuit :> circ["DetectorModel"]]

stimModel1 = First[stimDetectorModel[stimMemory1, 3/1000 -> stimP]];

stimResponses[text_String, loc_Integer] := With[
    {parsed = stimScope["stimParse"][text]},
    {mech = stimScope["stimMechanisms"][parsed, 3/1000 -> stimP]},
    {eff = stimScope["stimEffects"][parsed, mech], rows = Flatten[Position[Lookup[mech, "Location"], {_, loc}]]},
    Association[(StringJoin[stimScope["$xzPauliLetter"] /@ mech[[#, "Faults", All, 3]]] -> {Flatten[Position[eff[[1, #]], 1]] - 1, First[eff[[2, #]]]}) & /@ rows]
];


(* ============================================================================
   Reading the circuit
   ============================================================================ *)

VerificationTest[
    With[{parsed = stimScope["stimParse"][stimMemory1]},
        {Length[parsed["Instructions"]], Length[parsed["Noise"]], parsed["Records"], Length[parsed["Detectors"]], parsed["Observables"]}
    ],
    {74, 83, 17, 8, {{11, 10, 9}}},
    TestID -> "QEC-StimImport-read-counts"
]

(* MR is a measurement followed by a reset; Stim qubit q is qubit q + 1.  Stim qubit 2
   is an X-check qubit: reset at the start, then measured and reset at the end. *)
VerificationTest[
    With[{instr = stimScope["stimParse"][stimMemory1]["Instructions"]},
        {instr[[1]], Count[instr, {"CNOT", _, _}], Cases[instr, {"M", 3} | {"R", 3}]}
    ],
    {{"R", 2}, 24, {{"R", 3}, {"M", 3}, {"R", 3}}},
    TestID -> "QEC-StimImport-instructions"
]

VerificationTest[
    {stimDetectorModel[stimMemory1, 3/1000 -> stimP]["Faults"], stimModel1["Detectors"], stimModel1["Observables"]},
    {300, 8, 1},
    TestID -> "QEC-StimImport-model-shape"
]

(* A machine-number marker is read as the decimal it prints as. *)
VerificationTest[
    stimDetectorModel[stimMemory1, 0.003 -> stimP] === stimDetectorModel[stimMemory1, 3/1000 -> stimP],
    True,
    TestID -> "QEC-StimImport-machine-marker"
]

(* A REPEAT block is the same circuit as its body written out. *)
VerificationTest[
    stimDetectorModel["R 0\nREPEAT 2 {\n  X_ERROR(0.1) 0\n  M 0\n  DETECTOR rec[-1]\n}\nDEPOLARIZE1(0.1) 0\nM 0\nOBSERVABLE_INCLUDE(0) rec[-1]", 1/10 -> stimP] ===
    stimDetectorModel["R 0\nX_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]\nX_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]\nDEPOLARIZE1(0.1) 0\nM 0\nOBSERVABLE_INCLUDE(0) rec[-1]", 1/10 -> stimP],
    True,
    TestID -> "QEC-StimImport-repeat-unrolled"
]


(* ============================================================================
   One fault at a time (each value as Stim gives it)
   ============================================================================ *)

(* Depolarizing on data qubit 1 before the round: with no X-check detectors in the
   first round, a Y looks exactly like an X, and a Z is invisible. *)
VerificationTest[
    stimResponses[stimMemory1, 18],
    <|"X" -> {{1}, 1}, "Y" -> {{1}, 1}, "Z" -> {{}, 0}|>,
    TestID -> "QEC-StimImport-one-fault-data-Y-like-X"
]

(* Two-qubit depolarizing after CX 5 13: outcomes that put an X on data qubit 13
   fire two Z checks at once. *)
VerificationTest[
    Lookup[stimResponses[stimMemory1, 54], {"IX", "IY", "IZ", "ZX", "ZY"}],
    {{{3, 7}, 0}, {{3, 7}, 0}, {{}, 0}, {{3, 7}, 0}, {{3, 7}, 0}},
    TestID -> "QEC-StimImport-one-fault-two-qubit"
]


(* ============================================================================
   The exact joint law
   ============================================================================ *)

VerificationTest[
    Expand[Total[stimScope["demJointLaw"][stimModel1, {}]]],
    1,
    TestID -> "QEC-StimImport-law-normalised-identically"
]

(* All 512 entries at p = 1/1000, as exact reduced fractions; the hash is the one
   Stim's side of check.py gives. *)
VerificationTest[
    With[{law = stimScope["demJointLaw"][stimModel1, {stimP -> 1/1000}]},
        {Total[law], Hash[StringJoin[(ToString[Numerator[#]] <> "/" <> ToString[Denominator[#]] <> "\n") & /@ law], "SHA256", "HexString"]}
    ],
    {1, "fc62fee292099aaa5078ab9312a8214604d82abd2d6f11dc9ac1a57d494cd0f2"},
    TestID -> "QEC-StimImport-law-exact-at-one-per-mille"
]

VerificationTest[
    Hash[StringJoin[(ToString[Numerator[#]] <> "/" <> ToString[Denominator[#]] <> "\n") & /@
        stimScope["demJointLaw"][stimModel1, {stimP -> 3/1000}]], "SHA256", "HexString"],
    "e815299b98013f7a434e118eff7054d9753e1fac054ac86d548dbbbcce6ee5fd",
    TestID -> "QEC-StimImport-law-exact-at-three-per-mille"
]

(* The symbolic law at a rate is the exact law at that rate. *)
VerificationTest[
    (stimScope["demJointLaw"][stimModel1, {}] /. stimP -> 3/1000) === stimScope["demJointLaw"][stimModel1, {stimP -> 3/1000}],
    True,
    TestID -> "QEC-StimImport-law-symbolic-matches-exact"
]


(* ============================================================================
   Logical failure: the frozen decoder and the pointwise optimum
   ============================================================================ *)

(* The maximum-likelihood table frozen at 3/1000, scored by the exact routine, is a
   polynomial; at its own rate it equals the optimum read straight from the law. *)
VerificationTest[
    With[{table = stimScope["demMaximumLikelihoodTable"][stimModel1, 3/1000],
          law = stimScope["demJointLaw"][stimModel1, {stimP -> 3/1000}]},
        {poly = stimScope["demExactFailure"][stimModel1, table]},
        {(poly /. stimP -> 3/1000) === Total[Min /@ Partition[law, 2]], Round[10^15 Total[Min /@ Partition[law, 2]]]}
    ],
    {True, 2464834274092},
    TestID -> "QEC-StimImport-optimum-one-round"
]

VerificationTest[
    With[{poly = stimScope["demExactFailure"][stimModel1, stimScope["demMaximumLikelihoodTable"][stimModel1, 1/1000]]},
        {Exponent[poly, stimP, Min], Coefficient[poly, stimP, 2]}
    ],
    {2, 65836/225},
    TestID -> "QEC-StimImport-leading-order"
]


(* ============================================================================
   Refusals
   ============================================================================ *)

VerificationTest[
    With[{f = stimDetectorModel["R 0\nCZ 0 1\nM 0", 1/10 -> stimP]}, {Head[f], f["MessageParameters"]}],
    {Failure, {"CZ", 2}},
    {QECCircuit::unsupported},
    TestID -> "QEC-StimImport-unsupported-instruction"
]

VerificationTest[
    With[{f = stimDetectorModel["R 0\nX_ERROR(0.002) 0\nM 0", 1/1000 -> stimP]}, {Head[f], f["MessageParameters"]}],
    {Failure, {"0.002", "X_ERROR", 2, 1/1000}},
    {QECCircuit::othermarker},
    TestID -> "QEC-StimImport-noise-not-marker"
]

VerificationTest[
    Head[stimDetectorModel["R 0\nM !0", 1/10 -> stimP]],
    Failure,
    {QECCircuit::form},
    TestID -> "QEC-StimImport-inverted-target"
]

VerificationTest[
    Head[stimDetectorModel["R 0\nM(0.01) 0", 1/10 -> stimP]],
    Failure,
    {QECCircuit::form},
    TestID -> "QEC-StimImport-measurement-with-rate"
]

VerificationTest[
    Head[stimDetectorModel["R 0\nM 0\nDETECTOR rec[-2]", 1/10 -> stimP]],
    Failure,
    {QECCircuit::record},
    TestID -> "QEC-StimImport-record-before-first"
]

VerificationTest[
    With[{f = stimDetectorModel["R 0\n123 abc\nM 0", 1/10 -> stimP]}, {Head[f], f["MessageParameters"]}],
    {Failure, {2, "123 abc"}},
    {QECCircuit::syntax},
    TestID -> "QEC-StimImport-unreadable-line"
]

VerificationTest[
    Head[stimDetectorModel["R 0\nREPEAT 0 {\n  M 0\n}", 1/10 -> stimP]],
    Failure,
    {QECCircuit::form},
    TestID -> "QEC-StimImport-repeat-zero"
]


VerificationTest[
    With[{f = stimDetectorModel["R 0\nREPEAT 2\nX_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]", 1/10 -> stimP]}, {Head[f], First[f["MessageParameters"]]}],
    {Failure, 2},
    {QECCircuit::syntax},
    TestID -> "QEC-StimImport-repeat-without-brace"
]

(* Instruction names are read in either case, REPEAT included. *)
VerificationTest[
    stimDetectorModel["r 0\nrepeat 2 {\n  x_error(0.1) 0\n  m 0\n  detector rec[-1]\n}", 1/10 -> stimP] ===
    stimDetectorModel["R 0\nREPEAT 2 {\n  X_ERROR(0.1) 0\n  M 0\n  DETECTOR rec[-1]\n}", 1/10 -> stimP],
    True,
    TestID -> "QEC-StimImport-lowercase"
]

VerificationTest[
    With[{f = stimDetectorModel["R 0 1\nCX 0 0\nM 0", 1/10 -> stimP]}, {Head[f], f["MessageParameters"]}],
    {Failure, {"CX", 2, "a pair with the same qubit twice"}},
    {QECCircuit::form},
    TestID -> "QEC-StimImport-pair-same-qubit"
]

VerificationTest[
    With[{f = stimDetectorModel["R 0\nM 0\nDETECTOR rec[-0]", 1/10 -> stimP]}, {Head[f], f["MessageParameters"]}],
    {Failure, {"DETECTOR", 3, "target rec[-0]"}},
    {QECCircuit::form},
    TestID -> "QEC-StimImport-record-offset-zero"
]

(* One test per input: a fourth identical message in one test would be cut off by General::stop. *)
VerificationTest[Head[stimDetectorModel["H() 0", 1/10 -> stimP]], Failure, {QECCircuit::form},
    TestID -> "QEC-StimImport-empty-parentheses"]

VerificationTest[Head[stimDetectorModel["TICK 5", 1/10 -> stimP]], Failure, {QECCircuit::form},
    TestID -> "QEC-StimImport-tick-with-target"]

VerificationTest[Head[stimDetectorModel["SHIFT_COORDS(1) 0", 1/10 -> stimP]], Failure, {QECCircuit::form},
    TestID -> "QEC-StimImport-shift-with-target"]

VerificationTest[Head[stimDetectorModel["QUBIT_COORDS(1, 2) !0", 1/10 -> stimP]], Failure, {QECCircuit::form},
    TestID -> "QEC-StimImport-coords-bad-target"]

VerificationTest[Head[stimDetectorModel["M 0\nDETECTOR(1e) rec[-1]", 1/10 -> stimP]], Failure, {QECCircuit::form},
    TestID -> "QEC-StimImport-coordinate-not-a-number"]

VerificationTest[
    With[{f = stimDetectorModel["REPEATX 2 {\nM 0\n}", 1/10 -> stimP]}, {Head[f], First[f["MessageParameters"]]}],
    {Failure, 1},
    {QECCircuit::syntax},
    TestID -> "QEC-StimImport-block-not-repeat"
]

VerificationTest[
    Head[stimDetectorModel["R 0\nX_ERROR(1.5) 0\nM 0", 3/2 -> stimP]],
    Failure,
    {QECCircuit::spec},
    TestID -> "QEC-StimImport-marker-not-probability"
]

VerificationTest[
    Head[stimDetectorModel[File[FileNameJoin[{$TemporaryDirectory, "no-such-circuit-qec.stim"}]], 1/10 -> stimP]],
    Failure,
    {QECCircuit::file},
    TestID -> "QEC-StimImport-missing-file"
]

(* ============================================================================
   Circuits with nothing to report
   ============================================================================ *)

(* No noise at all: a model with no rows, and a law that is certain. *)
VerificationTest[
    With[{m = First[stimDetectorModel["R 0\nM 0\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]", 1/10 -> stimP]]},
        {Length[m["Probabilities"]], stimScope["demJointLaw"][m, {}]}
    ],
    {0, {1, 0, 0, 0}},
    TestID -> "QEC-StimImport-no-noise"
]

(* No observable: the detector law alone. *)
VerificationTest[
    With[{m = First[stimDetectorModel["R 0\nX_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]", 1/10 -> stimP]]},
        {m["Observables"], stimScope["demJointLaw"][m, {}]}
    ],
    {0, {1 - stimP, stimP}},
    TestID -> "QEC-StimImport-no-observable"
]

(* Noise on a qubit no instruction touches does nothing. *)
VerificationTest[
    With[{m = First[stimDetectorModel["R 0\nX_ERROR(0.1) 5\nM 0\nDETECTOR rec[-1]", 1/10 -> stimP]]},
        {Length[m["Probabilities"]], stimScope["demJointLaw"][m, {}]}
    ],
    {0, {1, 0}},
    TestID -> "QEC-StimImport-noise-on-untouched-qubit"
]


(* ============================================================================
   The model's own rate property
   ============================================================================ *)

(* With no code to set a minimum-weight reach, the model's own decoder is maximum
   likelihood chosen at $QECDecoderProbeRate = 1/1000. *)
VerificationTest[
    With[{r = QECDetectorModel[stimModel1]["LogicalErrorRate", {"MaximumLikelihood", 1/1000}]},
        {r === stimScope["demExactFailure"][stimModel1, stimScope["demMaximumLikelihoodTable"][stimModel1, 1/1000]],
         Exponent[r, stimP, Min], Coefficient[r, stimP, 2]}
    ],
    {True, 2, 65836/225},
    TestID -> "QEC-StimImport-rate-default-maximum-likelihood"
]

(* Frozen at 3/1000 and read at 3/1000 it is the optimum there. *)
VerificationTest[
    Round[10^15 (QECDetectorModel[stimModel1]["LogicalErrorRate", {"MaximumLikelihood", 3/1000}] /. stimP -> 3/1000)],
    2464834274092,
    TestID -> "QEC-StimImport-rate-frozen-at-three-per-mille"
]

VerificationTest[
    KeyDrop[QECDetectorModel[stimModel1]["LogicalErrorRate", "MaximumLikelihood", All], {"Rate", "Failure", "Decision"}],
    <|"Acceptance" -> 1, "NearTies" -> 0|>,
    TestID -> "QEC-StimImport-rate-report"
]

(* Each outcome's X part and Z part have responses that add to its own. *)
VerificationTest[
    With[{x = stimModel1["PauliParts"]["X"], z = stimModel1["PauliParts"]["Z"]},
        {Mod[x[[1]] + z[[1]], 2] === stimModel1["DetectorMatrix"], Mod[x[[2]] + z[[2]], 2] === stimModel1["ObservableMatrix"]}
    ],
    {True, True},
    TestID -> "QEC-StimImport-pauli-parts-add"
]

(* The graph has Stim's 23 edges, every part of every fault fitting on it. *)
VerificationTest[
    Lookup[stimScope["demMatching"][stimModel1], {"DroppedMechanisms", "AmbiguousEdges"}],
    {0, 0},
    TestID -> "QEC-StimImport-matching-graph"
]

VerificationTest[
    Length[stimScope["demMatching"][stimModel1]["Edges"]],
    23,
    TestID -> "QEC-StimImport-matching-edges"
]

(* Matching fails at second order like the optimum, with a larger coefficient. *)
VerificationTest[
    With[{r = QECDetectorModel[stimModel1]["LogicalErrorRate", "Matching"]},
        {Exponent[r, stimP, Min], Coefficient[r, stimP, 2], Round[10^15 (r /. stimP -> 3/1000)]}
    ],
    {2, 66898/225, 2505877869098},
    TestID -> "QEC-StimImport-matching-rate"
]

(* Here every fault fires at most two detectors, so nothing has to be split.  With neither a
   code nor the responses of the parts nothing can be, which the approximation needs. *)
VerificationTest[
    With[{bare = QECDetectorModel[KeyDrop[stimModel1, "PauliParts"]]},
        {bare["LogicalErrorRate", "Matching"] === QECDetectorModel[stimModel1]["LogicalErrorRate", "Matching"],
         Head[bare["LogicalErrorRate", {"Matching", "Approximate" -> True}]]}],
    {True, Failure},
    {QECDecoder::matchcircuit},
    TestID -> "QEC-StimImport-rate-matching-refused"
]

VerificationTest[
    Head[QECDetectorModel[stimModel1]["LogicalErrorRate", 1000]],
    Failure,
    {QECLogicalErrorRate::symbolicshots},
    TestID -> "QEC-StimImport-rate-sampled-symbolic"
]

(* Sampled with numeric rates, within five standard errors of the exact optimum. *)
VerificationTest[
    BlockRandom[
        With[{x = stimDetectorModel[stimMemory1, 3/1000 -> 3/1000]["LogicalErrorRate", 10^5], exact = 0.002464834274092},
            Abs[x - exact] < 5 Sqrt[exact (1 - exact) / 10^5]
        ],
        RandomSeeding -> 7
    ],
    True,
    TestID -> "QEC-StimImport-rate-sampled-numeric"
]


(* ============================================================================
   Rates that are probabilities, and detectors with a definite value
   ============================================================================ *)

simReadout = "R 0\nX_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]";

(* A replacement rate outside [0, 1] is refused when the circuit is read. *)
VerificationTest[
    FailureQ /@ {stimDetectorModel[simReadout, 1/10 -> 2], QECCircuit[simReadout, 1/10 -> -1/5]},
    {True, True},
    {QECCircuit::rate, QECCircuit::rate},
    TestID -> "QEC-StimImport-rate-is-a-probability"
]

(* The ends of the range are physical. *)
VerificationTest[
    stimDetectorModel[simReadout, 1/10 -> #]["DetectorRates"] & /@ {0, 1, 3/4},
    {{0}, {1}, {3/4}},
    TestID -> "QEC-StimImport-rate-range-ends"
]

(* A depolarizing rate of 6/5 leaves each outcome's 2/5 a legal number, and the two that
   flip the readout add to 4/5; the location is impossible all the same. *)
VerificationTest[
    FailureQ[stimDetectorModel[StringReplace[simReadout, "X_ERROR" -> "DEPOLARIZE1"], 1/10 -> simP] /. simP -> 6/5],
    True,
    {QECCircuit::rate},
    TestID -> "QEC-StimImport-whole-location-is-checked"
]

(* |+> measured in Z is a coin toss: no detector can be read off it.  Stim refuses to
   write a detector error model for the same circuits. *)
VerificationTest[
    FailureQ /@ {
        stimDetectorModel[StringReplace[simReadout, "R 0" -> "R 0\nH 0"], 1/10 -> simP],
        stimDetectorModel["H 0\nM 0\nDETECTOR\nOBSERVABLE_INCLUDE(1) rec[-1]", 1/10 -> simP]
    },
    {True, True},
    {QECCircuit::random, QECCircuit::random},
    TestID -> "QEC-StimImport-random-detector-refused"
]

(* Random outcomes compared with each other are definite: the two halves of a Bell pair
   agree, and so do two readings of the same coin toss. *)
VerificationTest[
    stimDetectorModel[#, 1/10 -> simP]["DetectorRates"] & /@ {
        "R 0 1\nH 0\nCX 0 1\nX_ERROR(0.1) 1\nM 0 1\nDETECTOR rec[-1] rec[-2]",
        "R 0\nH 0\nM 0\nX_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1] rec[-2]"
    },
    {{simP}, {simP}},
    TestID -> "QEC-StimImport-random-records-definite-parity"
]


(* ============================================================================
   A decoder belongs to the experiment it was built for
   ============================================================================ *)

simTwo[a_, b_] := stimDetectorModel[
    "R 0 1\nX_ERROR(0.1) 0 1\nM 0 1\nDETECTOR rec[" <> a <> "]\nDETECTOR rec[" <> b <> "]\nOBSERVABLE_INCLUDE(0) rec[-2]", 1/10 -> 1/10];
simDecoder = QECDecoder[simTwo["-2", "-1"], "Method" -> "MaximumLikelihood"];

(* The same two detectors in the other order read as other bits.  Applied blindly the
   decoder would answer from the wrong qubit. *)
VerificationTest[
    {simTwo["-2", "-1"]["LogicalErrorRate", simDecoder], FailureQ[simTwo["-1", "-2"]["LogicalErrorRate", simDecoder]]},
    {0, True},
    {QECDetectorModel::othermodel},
    TestID -> "QEC-StimImport-decoder-refuses-reordered-detectors"
]

(* A decoder keeps its rule on the same circuit at another rate, exact in that rate. *)
VerificationTest[
    With[{at = stimDetectorModel[simReadout, 1/10 -> 1/100]},
        stimDetectorModel[simReadout, 1/10 -> simP]["LogicalErrorRate", QECDecoder[at]]],
    0,
    TestID -> "QEC-StimImport-decoder-kept-at-another-rate"
]

(* With no method named the decoder is the one the model's own rate scores; every
   method can be built from a circuit that came without a code. *)
VerificationTest[
    With[{m = simTwo["-2", "-1"]},
        Table[With[{d = QECDecoder[m, "Method" -> method]}, {d["Method"], d["Code"], d[{1, 0}], m["LogicalErrorRate", d]}],
            {method, {Automatic, "MaximumLikelihood", "Matching"}}]
    ],
    {
        {"MaximumLikelihood", Missing["NotApplicable"], {1}, 0},
        {"MaximumLikelihood", Missing["NotApplicable"], {1}, 0},
        {"Matching", Missing["NotApplicable"], {1}, 0}
    },
    TestID -> "QEC-StimImport-decoder-methods"
]

(* The decoder of a circuit is chosen at a physical error rate, not at a value of the
   symbol: written in p, 3 p or p^2, the same circuit gets the same decoder.  Two rounds
   of the distance-3 memory have a detector history whose best guess is different at the
   rates 1/1000 and 3/1000, so a decoder chosen at the wrong one gives another rate. *)
simMemory2 = File[FileNameJoin[{DirectoryName[FindFile["Wolfram`QuantumFramework`"], 3],
    "OngoingProjects", "QEC", "StimCrossCheck", "import", "memory-d3-r2.stim"}]];
simChosenAt[rate_, reference_, value_] :=
    stimDetectorModel[simMemory2, 3/1000 -> rate]["LogicalErrorRate", {"MaximumLikelihood", reference}] /. simP -> value;

VerificationTest[
    {simChosenAt[3 simP, 1/1000, 1/1000] === simChosenAt[simP, 1/1000, 3/1000],
     simChosenAt[simP, 1/1000, 3/1000] === simChosenAt[simP, 3/1000, 3/1000]},
    {True, False},
    TestID -> "QEC-StimImport-decoder-reference-is-a-physical-rate"
]

(* The same for a named reference and for matching, whose weights are read there:
   the physical rate is 1/400 in all three spellings. *)
simScores[rate_, value_] := With[{m = stimDetectorModel[simMemory2, 3/1000 -> rate]},
    (m["LogicalErrorRate", #] /. simP -> value) & /@ {{"MaximumLikelihood", 1/1000}, {"Matching", "Approximate" -> True}}];

VerificationTest[
    {simScores[3 simP, 1/1200] === simScores[simP, 1/400], simScores[simP^2, 1/20] === simScores[simP, 1/400]},
    {True, True},
    TestID -> "QEC-StimImport-default-decoder-independent-of-how-the-rate-is-written"
]

(* Naming the default decoder, Automatic, gives the default decoder.  Here the observable
   is the parity of two independently flipped bits, both of which are read, so the best
   decoder never fails; a table of single flips leaves the double flip out. *)
simParity[rate_] := QECCircuit["R 0 1\nX_ERROR(0.1) 0 1\nM 0 1\nDETECTOR rec[-2]\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-2] rec[-1]", 1/10 -> rate];

VerificationTest[
    With[{c = simParity[simP]}, {
        QECLogicalErrorRate[c], QECLogicalErrorRate[c, Automatic], c["LogicalErrorRate", <|0 -> 0, {0, 1} -> {1}, {1, 0} -> {1}|>],
        c["LogicalErrorRate", Automatic, All] === c["LogicalErrorRate", All],
        c["LogicalErrorRate", QECDecoder[c["DetectorModel"]]]}],
    {0, 0, simP^2, True, 0},
    TestID -> "QEC-StimImport-Automatic-is-the-default-decoder"
]

(* A reference rate no channel can have is refused, as a number or through rules; so is
   one that leaves no error to weigh, or that leaves a rate unset. *)
VerificationTest[
    FailureQ[simParity[simP]["LogicalErrorRate", {"MaximumLikelihood", #}]] & /@ {2, -1/10},
    {True, True},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-StimImport-impossible-reference-rate-refused"
]

VerificationTest[
    FailureQ[simParity[simP]["LogicalErrorRate", {"MaximumLikelihood", #}]] & /@ {{simP -> 2}, {}},
    {True, True},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-StimImport-impossible-reference-rules-refused"
]

VerificationTest[
    simParity[simP]["LogicalErrorRate", {"MaximumLikelihood", #}] & /@ {4/5, 1/1000, {simP -> 1/50}},
    {0, 0, 0},
    TestID -> "QEC-StimImport-possible-reference-rates-kept"
]

(* Infinity is not a rate, given at once or by substitution. *)
VerificationTest[
    {FailureQ[simParity[Infinity]], FailureQ[simParity[simP] /. simP -> Indeterminate]},
    {True, True},
    {QECCircuit::rate, QECCircuit::rate},
    TestID -> "QEC-StimImport-infinite-rate-refused"
]

(* The best decoder of one bit flipped with probability q fails with probability
   min(q, 1 - q), however close q is to 1/2. *)
simOneBit[channel_, rate_] := QECCircuit["R 0 1\n" <> channel <> "(0.1) 0\nM 0 1\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-2]", 1/10 -> rate]["DetectorModel"];

VerificationTest[
    simOneBit["X_ERROR", #]["LogicalErrorRate", "MaximumLikelihood"] & /@ {1/2 + 10^-20, 1/2 - 10^-20, 1/2},
    {1/2 - 10^-20, 1/2 - 10^-20, 1/2},
    TestID -> "QEC-StimImport-near-tie-goes-to-the-likelier-class"
]

(* Depolarizing noise at p > 1 is no channel, though X and Y, the outcomes this circuit
   sees, each have a rate below 1 there, and at p = 6/5 even their sum is. *)
VerificationTest[
    FailureQ[simOneBit["DEPOLARIZE1", simP]["LogicalErrorRate", {"MaximumLikelihood", simP -> #}]] & /@ {2, 6/5},
    {True, True},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-StimImport-impossible-depolarizing-reference-refused"
]

VerificationTest[
    simOneBit["DEPOLARIZE1", simP]["LogicalErrorRate", {"MaximumLikelihood", simP -> #}] & /@ {1, 1/1000},
    {1 - 2 simP / 3, 2 simP / 3},
    SameTest -> (AllTrue[Expand[#1 - #2], # === 0 &] &),
    TestID -> "QEC-StimImport-physical-depolarizing-reference-accepted"
]
