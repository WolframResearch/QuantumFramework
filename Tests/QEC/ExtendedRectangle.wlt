(* ::Package:: *)

(* ============================================================================
   Tests/QEC/ExtendedRectangle.wlt

   Phase G: fault-tolerant ancilla preparation (Got26 sec. 13.1.2, fig. 13.3),
   extended rectangles (sec. 14.2), malignant sets (sec. 14.3.3) and the
   concatenation bound on the threshold (sec. 14.5, 14.7.4).

   What each value is checked against.
   - The verified ancilla: every single fault, in a run the comparison
     accepts, leaves at most one error on the data once the gadget's own
     correction is applied -- the property the bare encoder lacks (it leaves up
     to three, a logical error).
   - The exRec counts: the 7-qubit CNOT exRec has exactly the book's 263 CNOT,
     112 preparation and 112 measurement locations and its 8 post-selections
     (sec. 14.5.3); the one-qubit gates are 8 fewer because corrections stay in
     the Pauli frame, and the waits differ because the layout is an ASAP
     schedule rather than the book's hand-laid one.
   - The bound: with the book's own counts the fixed point is the book's
     3.6 x 10^-6 (eq. 14.63).
   - Malignant sets: Theorem 14.1 -- no single location of a verified exRec is
     malignant; and the fast count agrees, pair by pair, with a direct
     simulation written here independently of it.

   Everything runs on bare Wolfram.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];
Get[FileNameJoin[{DirectoryName[FindFile["Wolfram`QuantumFramework`"], 3], "Tests", "QEC", "StateVector.wl"}]];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";
qecSym[name_String] := Symbol[qecScope <> name];

steane = QECCode["SteaneCode"];
shor = QECCode["ShorCode"];
ecVerified = QECCircuit[steane, "SteaneCorrection", "Ancilla" -> "Verified"];
ecEncoder = QECCircuit[steane, "SteaneCorrection"];
cnotRect = QECCircuit[steane, "ExtendedRectangle"["CNOT"]];
measRect = QECCircuit[steane, "ExtendedRectangle"["Measurement"]];


(* ============================================================================
   The verified ancilla
   ============================================================================ *)

(* The CSS encoder of fig. 14.8a: three Hadamards and nine CNOTs, and it prepares
   the state the code's generators and logical Z fix. *)
VerificationTest[
    With[{instr = qecSym["cssZeroInstructions"][First[steane], 0]},
        {Counts[First /@ instr],
         qecSym["applyGates"][PauliStabilizer[7],
            Replace[instr, {{"H", q_} :> "H" -> q, {"CNOT", c_, t_} :> "CNOT" -> {c, t}}, {1}]]["Expectation", #] & /@
            Join[steane["Generators"], steane["LogicalZ"]]}
    ],
    {<|"H" -> 3, "CNOT" -> 9|>, ConstantArray[1, 7]},
    TestID -> "QEC-ExRec-css-encoder-prepares-the-codeword"
]

VerificationTest[
    {ecVerified["Ancilla"], ecVerified["Verifications"], Length /@ ecVerified["HeraldChecks"][[All, 2]], ecVerified["TransversalQ"]},
    {"Verified", 2, {4, 4}, True},
    TestID -> "QEC-ExRec-verified-ec-has-two-post-selected-ancillas"
]

VerificationTest[
    {Max[ecVerified["ResidualWeights"]["Preparation"]], ecVerified["MaxResidualWeight"]},
    {1, 1},
    TestID -> "QEC-ExRec-verified-preparation-leaves-one-error"
]

VerificationTest[
    Max[ecEncoder["ResidualWeights"]["Preparation"]] > 1,
    True,
    TestID -> "QEC-ExRec-bare-encoder-leaves-more"
]


(* ============================================================================
   Extended rectangles and the bad-set bound
   ============================================================================ *)

VerificationTest[
    {cnotRect["LocationCounts"], cnotRect["Verifications"], cnotRect["PreparationLocations"], cnotRect["Parts"]},
    {<|"Measurement" -> 112, "OneQubitGate" -> 104, "Preparation" -> 112, "TwoQubitGate" -> 263, "Wait" -> 188|>,
     8, 58, <|"LeadingEC" -> 292, "Gate" -> 7, "TrailingEC" -> 292|>},
    TestID -> "QEC-ExRec-CNOT-exRec-counts"
]

VerificationTest[
    {cnotRect["BadProbabilityBound", qecP], N[cnotRect["ThresholdBound"]]},
    {Binomial[779, 2] qecP^2 / (1 - 58 qecP)^8, 3.2949505666*^-6},
    SameTest -> (Simplify[#1[[1]] - #2[[1]]] === 0 && Abs[#1[[2]] - #2[[2]]] < 10^-15 &),
    TestID -> "QEC-ExRec-CNOT-bad-bound-and-fixed-point"
]

(* The book's counts give the book's number. *)
VerificationTest[
    3.6 10^-6 < N[qecSym["concatenationThreshold"][{735, 63, 8}, 1]] < 3.71 10^-6,
    True,
    TestID -> "QEC-ExRec-book-counts-give-the-book-bound"
]


(* ============================================================================
   Malignant sets
   ============================================================================ *)

VerificationTest[
    Table[QECCircuit[steane, "ExtendedRectangle"[loc], "Ancilla" -> "Verified"]["MalignantSingles"], {loc, {"Preparation", "Measurement", "Wait", "H", "S", "CNOT"}}],
    {0, 0, 0, 0, 0, 0},
    TestID -> "QEC-ExRec-no-single-location-is-malignant"
]

VerificationTest[
    QECCircuit[steane, "ExtendedRectangle"["H"], "Ancilla" -> "Encoder"]["MalignantSingles"] > 0,
    True,
    TestID -> "QEC-ExRec-bare-encoder-has-malignant-single-faults"
]

(* QEC-01.  With the bare encoder one fault can make the H exRec fail, so its failure
   probability has a term linear in p that no bound starting at p^2 covers.  The raw
   counts stay readable; every bound on failure, and every threshold built from one,
   is refused with the gate, the ancilla mode, the count and a witness location. *)
qecBareH = QECCircuit[steane, "ExtendedRectangle"["H"], "Ancilla" -> "Encoder"];

VerificationTest[
    With[{ft = qecBareH["FaultToleranceCheck"]},
        {qecBareH["MalignantSingles"], ft["Status"], ft["MalignantSingles"], ft["Witness"]}
    ],
    {42, "Violated", 42, <|"Index" -> 114, "Type" -> "Preparation"|>},
    TestID -> "QEC-ExRec-bare-encoder-fault-tolerance-check-names-a-witness"
]

VerificationTest[
    qecBareH["MalignantThresholdBound"]["MessageParameters"],
    {"H", "Encoder", 42, 114, "Preparation"},
    {QECCircuit::malignantsingle},
    TestID -> "QEC-ExRec-bare-encoder-malignant-bound-refused"
]

VerificationTest[
    {FailureQ[qecBareH["ThresholdBound"]], FailureQ[qecBareH["MalignantProbabilityBound", qecP]]},
    {True, True},
    {QECCircuit::malignantsingle, QECCircuit::malignantsingle},
    TestID -> "QEC-ExRec-bare-encoder-bad-set-and-probability-bounds-refused"
]

(* the probability that two or more locations fault is still a correct combinatorial
   quantity; it is only its use as a failure bound that is refused *)
VerificationTest[
    Head[qecBareH["BadProbabilityBound", qecP]] =!= Failure && ! FreeQ[qecBareH["BadProbabilityBound", qecP], qecP^2],
    True,
    TestID -> "QEC-ExRec-bare-encoder-keeps-the-combinatorial-bad-set-quantity"
]

(* the protocol refuses in both counting modes: falling back from malignant to bad-set
   counting does not pass over a malignant single *)
VerificationTest[
    {FailureQ[QECThreshold[steane, "Ancilla" -> "Encoder"]], FailureQ[QECThreshold[steane, "Ancilla" -> "Encoder", "Counting" -> "BadSets"]]},
    {True, True},
    {QECThreshold::notft, QECThreshold::notft},
    TestID -> "QEC-ExRec-bare-encoder-protocol-has-no-threshold"
]

(* the verified protocol passes the necessary check at every Clifford location, S
   included, and keeps its value; what the check does not establish is recorded *)
VerificationTest[
    With[{th = QECThreshold[steane, All, "Method" -> "Concatenation"]},
        {#["Status"] & /@ Values[th["FaultTolerance"]], 1.2425288 10^-5 < N[th["Value"]] < 1.2425289 10^-5,
         AnyTrue[th["OpenAssumptions"], StringContainsQ[#, "level reduction"] &]}
    ],
    {ConstantArray["NoMalignantSingles", 6], True, True},
    TestID -> "QEC-ExRec-verified-protocol-passes-the-single-fault-check"
]

VerificationTest[
    {measRect["MalignantPairs"], cnotRect["MalignantPairs"], cnotRect["MalignantPairs"] < Binomial[779, 2] / 4},
    {583, 79043, False},
    TestID -> "QEC-ExRec-malignant-pairs-counted"
]

(* An independent oracle: simulate the exRec with the faults of the given
   locations, apply each EC's correction as a Pauli at the right place, and decode
   ideally.  The correction is the lightest error with the syndrome, found here by
   search over all errors with the checks read from the check matrix.  A fault
   belongs to the rectangle, and stays out of the seam frame, when its location is
   an instruction after the seam or a data wait after that qubit's last
   leading-EC instruction; this rule is the search's own, so agreement here does
   not test it. *)
oracleSyndrome[{}, _] := {}
oracleSyndrome[h_, v_] := Mod[h . v, 2]
oracleCorrection[h_, n_] := GroupBy[
    ReplacePart[ConstantArray[0, n], Thread[# -> 1]] & /@ Subsets[Range[n]],
    oracleSyndrome[h, #] &, First]
bruteMalignantQ[rect_, i_Integer, j_Integer] := bruteMalignantQ[rect, {i, j}]
bruteMalignantQ[rect_, idx_List] := Module[
    {d = First[rect], a, n, instr, nq, seam, lead, meas, cm, hz, hx, corrX, corrZ, zbar, locs, lastLead, flag, verdict},
    a = d["Code"]; n = a["Qubits"]; instr = d["Instructions"]; nq = d["Qubits"]; locs = d["LocationList"];
    seam = Length[d["Parts"]["LeadingEC"]];
    lead = Count[d["Parts"]["LeadingEC"], {"M", _}]; meas = Count[d["Parts"]["Measurement"], {"M", _}];
    cm = a["CheckMatrix"];
    hz = Select[cm, Total[#[[1 ;; n]]] == 0 &][[All, n + 1 ;; 2 n]];
    hx = Select[cm, Total[#[[n + 1 ;; 2 n]]] == 0 &][[All, 1 ;; n]];
    corrX = oracleCorrection[hz, n]; corrZ = oracleCorrection[hx, n];
    zbar = First[qecSym["codeLogicalVectors"][a]["Z"]][[n + 1 ;; 2 n]];
    lastLead[q_] := Max[0, Max @ Flatten @ Position[Take[instr, seam], {_, ___, q, ___}, {1}, Heads -> False]];
    flag[loc_, f_] := If[loc["Type"] === "Wait", f[[2]] <= n && f[[1]] === lastLead[f[[2]]], loc["Index"] > seam];
    verdict[faults_, inRect_] := Module[{run, r, bit, ph, cx, cz, c1, decodedBit, emid},
        run = qecSym["framePropagate"][instr, nq, faults];
        If[! qecSym["acceptedQ"][run["Heralds"], d["HeraldChecks"]], Return[0]];
        r = run["Record"];
        bit = r[[1 ;; n]]; ph = r[[n + 1 ;; 2 n]];
        cx = corrX[oracleSyndrome[hz, bit]];
        cz = corrZ[oracleSyndrome[hx, ph]];
        c1 = DeleteCases[Table[If[cx[[q]] == 1 || cz[[q]] == 1, {seam, q, {cx[[q]], cz[[q]]}}, Nothing], {q, n}], Nothing];
        (* the decoded readout, with the leading correction applied before it *)
        decodedBit[x_] := Mod[zbar . BitXor[x, corrX[oracleSyndrome[hz, x]]], 2];
        emid = qecSym["framePropagate"][Take[instr, seam], nq, Join[Pick[faults, inRect, False], c1]]["Frame"][[1, 1 ;; n]];
        Boole[decodedBit[BitXor[r[[lead + 1 ;; lead + meas]], cx]] =!= decodedBit[emid]]
    ];
    Max @ Map[
        verdict[Join @@ #, Join @@ MapThread[Function[{k, c}, flag[locs[[k]], #] & /@ c], {idx, #}]] &,
        Tuples[locs[[#]]["Faults"] & /@ idx]
    ]
]

VerificationTest[
    BlockRandom[SeedRandom[1];
        Module[{counts = qecSym["exRecMalignantCounts"][measRect], pl, nl, sample},
            pl = counts["PairList"]; nl = counts["Locations"];
            sample = Join[RandomSample[pl, 25],
                Take[Select[Table[Sort[RandomSample[Range[nl], 2]], {200}], ! MemberQ[pl, #] &], 25]];
            Count[Table[Boole[MemberQ[pl, s]] === bruteMalignantQ[measRect, s[[1]], s[[2]]], {s, sample}], True]
        ]
    ],
    50,
    TestID -> "QEC-ExRec-malignant-count-agrees-with-direct-simulation"
]

(* The same oracle for a gate: with the faults and both corrections applied as Paulis,
   decoding the output of every block has to give the logical gate applied to the decoded
   input of every block.  The input is decoded at the seam, before the gate, and the
   logical gate is its action on the decoded classes {x, z} of the blocks, written out by
   hand.  A logical operator of this code is all ones, so a class is a parity. *)
oracleLogicalGate["CNOT", {{xc_, zc_}, {xt_, zt_}}] := {{xc, Mod[zc + zt, 2]}, {Mod[xc + xt, 2], zt}}
oracleLogicalGate["S", {{x_, z_}}] := {{x, Mod[x + z, 2]}}
oracleLogicalGate["H", {{x_, z_}}] := {{z, x}}

oracleGateMalignantQ[rect_, op_String, idx_List] := Module[
    {d = First[rect], n = 7, blocks, instr, nq, seam, locs, lead, h, fix, class, lastLead, inRect, correction, paulis, choices, run, c1, before, out, in, c2},
    instr = d["Instructions"]; nq = d["Qubits"]; locs = d["LocationList"]; blocks = d["Blocks"];
    seam = Length[d["Parts"]["LeadingEC"]];
    lead = Count[d["Parts"]["LeadingEC"], {"M", _}];
    h = Select[d["Code"]["CheckMatrix"], Total[#[[1 ;; n]]] == 0 &][[All, n + 1 ;; 2 n]];   (* self-dual: X and Z alike *)
    fix = oracleCorrection[h, n];
    class[v_] := Mod[Total[v + fix[oracleSyndrome[h, v]]], 2];
    lastLead[q_] := Max[0, Max @ Flatten @ Position[Take[instr, seam], {_, ___, q, ___}, {1}, Heads -> False]];
    inRect[loc_, f_] := If[loc["Type"] === "Wait", f[[2]] <= n blocks && f[[1]] === lastLead[f[[2]]], loc["Index"] > seam];
    (* the corrections {x, z} of every block, from the 2 n outcomes of its gadget *)
    correction[rec_] := Map[fix[oracleSyndrome[h, #]] &, Partition[Partition[rec, n], 2], {2}];
    paulis[c_] := Catenate @ Table[
        If[c[[b, 1, q]] + c[[b, 2, q]] > 0, {seam, n (b - 1) + q, c[[b, All, q]]}, Nothing], {b, blocks}, {q, n}];
    choices = Tuples[locs[[#]]["Faults"] & /@ idx];
    AnyTrue[choices, Function[ch,
        run = qecSym["framePropagate"][instr, nq, Join @@ ch];
        qecSym["acceptedQ"][run["Heralds"], d["HeraldChecks"]] && (
            c1 = paulis[correction[Take[run["Record"], lead]]];
            run = qecSym["framePropagate"][instr, nq, Join[Join @@ ch, c1]];
            c2 = correction[Drop[run["Record"], lead]];
            before = Join @@ MapThread[Function[{k, f}, Select[f, ! inRect[locs[[k]], #] &]], {idx, ch}];
            in = qecSym["framePropagate"][Take[instr, seam], nq, Join[before, c1]]["Frame"];
            out = Table[class[Mod[run["Frame"][[p, n (b - 1) + 1 ;; n b]] + c2[[b, p]], 2]], {b, blocks}, {p, 2}];
            in = Table[class[in[[p, n (b - 1) + 1 ;; n b]]], {b, blocks}, {p, 2}];
            out =!= oracleLogicalGate[op, in])
    ]]
]

(* Pairs drawn from both sides of the count.  For the CNOT and for S the order matters:
   one correctable error on each of two blocks, or one that S turns from X into Y, is
   removed by decoding before the gate and may not be by decoding after it. *)
VerificationTest[
    BlockRandom[SeedRandom[14];
        Table[
            With[{rect = QECCircuit[steane, "ExtendedRectangle"[op]]},
                With[{pl = qecSym["exRecMalignantCounts"][First[rect]]["PairList"], nl = rect["Locations"]},
                    {AllTrue[RandomSample[pl, 12], oracleGateMalignantQ[rect, op, #] &],
                     NoneTrue[Take[Complement[Sort /@ Table[RandomSample[Range[nl], 2], 60], pl], 12], oracleGateMalignantQ[rect, op, #] &]}]],
            {op, {"CNOT", "S", "H"}}]
    ],
    ConstantArray[{True, True}, 3],
    TestID -> "QEC-ExRec-gate-counts-agree-with-direct-simulation"
]

(* With the bare encoder single faults are malignant, and more of them for S than for H:
   every location of the S rectangle, one at a time. *)
VerificationTest[
    With[{rect = QECCircuit[steane, "ExtendedRectangle"["S"], "Ancilla" -> "Encoder"]},
        {qecSym["exRecMalignantSingles"][First[rect]]["SingleList"] ===
            Select[Range[rect["Locations"]], oracleGateMalignantQ[rect, "S", {#}] &],
         rect["MalignantSingles"]}],
    {True, 59},
    TestID -> "QEC-ExRec-bare-encoder-S-singles-agree-with-direct-simulation"
]

(* The bit-flip code has no X-type checks and the phase-flip code no Z-type
   checks: every error of the uncorrected type has the empty syndrome and the
   empty correction. *)
VerificationTest[
    {Normal[qecSym["cssCorrectionTable"][First[QECCode["BitFlipCode"]], "Z"]],
     Normal[qecSym["cssCorrectionTable"][First[QECCode["PhaseFlipCode"]], "X"]]},
    {{{} -> {0, 0, 0}}, {{} -> {0, 0, 0}}},
    TestID -> "QEC-ExRec-one-type-code-has-the-empty-correction"
]

(* The measurement exRecs of the two repetition codes, counted from an empty
   cache.  Neither code corrects anything as a quantum code.  The bit-flip code
   reads out in Z, where a single flip is outvoted, so no single fault is
   malignant; the phase-flip code's logical readout is the parity of all three
   bits, so the flip before each of the three measurements is. *)
VerificationTest[
    Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];
    Table[
        With[{r = QECCircuit[QECCode[c], "ExtendedRectangle"["Measurement"], "Ancilla" -> mode]},
            {r["MalignantSingles"], r["MalignantPairs"], r["FaultToleranceCheck"]["Status"]}],
        {c, {"BitFlipCode", "PhaseFlipCode"}}, {mode, {"Verified", "Encoder"}}],
    {{{0, 73, "NoCorrection"}, {0, 97, "NoCorrection"}}, {{3, 138, "NoCorrection"}, {3, 141, "NoCorrection"}}},
    TestID -> "QEC-ExRec-repetition-code-exrecs-are-counted"
]

(* Every single fault and every pair, against the direct simulation. *)
VerificationTest[
    Table[
        With[{rect = QECCircuit[QECCode[c], "ExtendedRectangle"["Measurement"], "Ancilla" -> mode]},
            With[{counts = qecSym["exRecMalignantCounts"][First[rect]]},
                {counts["SingleList"] === Select[Range[counts["Locations"]], bruteMalignantQ[rect, {#}] === 1 &],
                 counts["PairList"] === Select[Subsets[Range[counts["Locations"]], {2}], bruteMalignantQ[rect, #] === 1 &]}]],
        {c, {"BitFlipCode", "PhaseFlipCode"}}, {mode, {"Verified", "Encoder"}}],
    ConstantArray[{True, True}, {2, 2}],
    TestID -> "QEC-ExRec-repetition-code-counts-agree-with-direct-simulation"
]

(* The single and pair counts of every Steane exRec, in both ancilla modes. *)
VerificationTest[
    Table[
        With[{c = qecSym["exRecMalignantCounts"][First[QECCircuit[steane, "ExtendedRectangle"[op], "Ancilla" -> mode]]]},
            {c["Singles"], c["Pairs"]}],
        {mode, {"Verified", "Encoder"}}, {op, {"Preparation", "Measurement", "Wait", "H", "S", "CNOT"}}],
    {{{0, 3215}, {0, 583}, {0, 22314}, {0, 26006}, {0, 36858}, {0, 79043}},
     {{36, 20785}, {0, 1119}, {42, 80977}, {42, 97498}, {59, 110860}, {84, 273429}}},
    TestID -> "QEC-ExRec-pair-counts-of-every-steane-exrec"
]

(* No faults, no effects: one empty list per field. *)
VerificationTest[
    With[{d = First[QECCircuit[steane, "ExtendedRectangle"["H"]]]},
        {qecSym["exRecAtomEffects"][d, {}], Normal[qecSym["exRecAtomFields"][d, {}]]}],
    {{}, Thread[{"H", "S1x", "S1z", "S2x", "S2z", "Wx", "Wz", "Fx", "Fz", "R"} -> Table[{}, 10]]},
    TestID -> "QEC-ExRec-no-faults-have-no-effects"
]

(* The single-fault search behind every bound is cached like the full count, and
   Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[] releases it. *)
VerificationTest[
    With[{cached := Count[DownValues[Evaluate[qecSym["exRecMalignantSingles"]]], r_ /; FreeQ[First[r], Pattern]]},
        QECCircuit[steane, "ExtendedRectangle"["H"]]["FaultToleranceCheck"];
        {cached >= 1, Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[]; cached}
    ],
    {True, 0},
    TestID -> "QEC-ExRec-single-fault-cache-is-cleared"
]


(* ============================================================================
   The concatenation threshold
   ============================================================================ *)

VerificationTest[
    With[{th = QECThreshold[steane, All, "Method" -> "Concatenation"]},
        {th["Method"], th["Counting"], th["Worst"], 1.23 10^-5 < N[th["Value"]] < 1.25 10^-5,
         StringContainsQ[First[th["Caveats"]], "lower bound"]}
    ],
    {"Concatenation", "Malignant", "CNOT", True, True},
    TestID -> "QEC-ExRec-concatenation-threshold-from-malignant-pairs"
]

VerificationTest[
    N[QECThreshold[steane, "Method" -> "Concatenation", "Counting" -> "BadSets"]],
    3.2949505666*^-6,
    SameTest -> (Abs[#1 - #2] < 10^-15 &),
    TestID -> "QEC-ExRec-concatenation-threshold-from-bad-sets"
]

(* A code that corrects nothing has no concatenation threshold: with t = 0 no exRec's
   eps(p) = p has a root, and the refusal says so instead of failing inside the search
   for the worst one. *)
VerificationTest[
    FailureQ[QECThreshold[QECCode["Repetition"[5]], "Method" -> "Concatenation"]],
    True,
    {QECThreshold::nocorrect},
    TestID -> "QEC-ExRec-concatenation-refuses-a-code-that-corrects-nothing"
]


(* ============================================================================
   FT(C) with verified ancillas, and refusals
   ============================================================================ *)

VerificationTest[
    With[{ft = QECCircuit[steane, "FaultTolerant"[{"Reset" -> 1, "H" -> 1, "Measurement" -> 1}], "Ancilla" -> "Verified"]},
        {ft["Ancilla"], Length[ft["HeraldChecks"]], Count[ft["Instructions"], _QuantumMeasurementOperator], ft["Qubits"],
         StringContainsQ[First[ft["OpenAssumptions"]], "verified"]}
    ],
    {"Verified", 5, 35, 35, True},
    TestID -> "QEC-ExRec-fault-tolerant-circuit-with-verified-ancillas"
]

VerificationTest[
    FailureQ[QECCircuit[QECCode["5QubitCode"], "ExtendedRectangle"["H"]]],
    True,
    {QECCircuit::rectanglecss},
    TestID -> "QEC-ExRec-refuses-a-non-CSS-code"
]

VerificationTest[
    FailureQ[QECCircuit[steane, "ExtendedRectangle"["Toffoli"]]],
    True,
    {QECCircuit::rectanglelocation},
    TestID -> "QEC-ExRec-refuses-a-location-without-a-gadget"
]

(* QEC-02.  A gate set is the set of gates the protocol performs.  Shor's code has no
   transversal H or S here, and without a transversal S the injection of a T gate has no
   correction, so its Clifford and universal protocols are both incomplete. *)
VerificationTest[
    With[{th = QECThreshold[shor, All, "GateSet" -> "Universal", "Counting" -> "BadSets"]},
        {FailureQ[th], th["Missing"], th["Built"], th["GateSet"]}
    ],
    {True, {"H", "S", "T"}, {"Preparation", "Measurement", "Wait", "CNOT"}, "Universal"},
    {QECCircuit::rectanglelocation, QECCircuit::rectanglelocation, QECCircuit::rectanglelocation, General::stop, QECThreshold::incomplete},
    TestID -> "QEC-ExRec-incomplete-universal-gate-set-refused"
]

VerificationTest[
    {QECThreshold[shor, All, "GateSet" -> "Clifford"]["Missing"], QECThreshold[shor, All, "GateSet" -> "Clifford", "Counting" -> "BadSets"]["Missing"]},
    {{"H", "S"}, {"H", "S"}},
    {QECCircuit::rectanglelocation, QECCircuit::rectanglelocation, QECThreshold::incomplete, QECCircuit::rectanglelocation, General::stop, QECThreshold::incomplete},
    TestID -> "QEC-ExRec-incomplete-clifford-gate-set-refused-in-both-countings"
]

(* the failure carries each missing location's own diagnostic *)
VerificationTest[
    Keys[QECThreshold[shor, All, "GateSet" -> "Clifford"]["Diagnostics"]],
    {"H", "S"},
    {QECCircuit::rectanglelocation, QECCircuit::rectanglelocation, QECThreshold::incomplete},
    TestID -> "QEC-ExRec-incomplete-gate-set-keeps-diagnostics"
]


(* ============================================================================
   The pi/8 gate: magic state, test, injection
   ============================================================================ *)

qecVector = stateVector;
qecMagic = qecSym["magicStateInstructions"];
qecZero = qecSym["cssZeroInstructions"];
qecPlus = qecSym["cssPlusInstructions"];
steaneRow = First[steane];
steaneXbar = Flatten @ Position[First[qecSym["codeLogicalVectors"][steaneRow]["X"]][[1 ;; 7]], 1];
zeroL = qecVector[qecZero[steaneRow, 0], 7];
oneL = qecVector[Join[qecZero[steaneRow, 0], {"X", #} & /@ steaneXbar], 7];
shiftBy[ins_, k_] := Replace[ins, {{op_String, q_Integer} :> {op, q + k}, {op_String, c_Integer, t_Integer} :> {op, c + k, t + k}}, {1}];

(* fig. 14.8b: 4 Hadamards, one T, 11 CNOTs, and the state is exactly T_L |+_L>. *)
VerificationTest[
    With[{ins = qecMagic[steaneRow, 0, "T"]},
        {Counts[First /@ ins], Chop[Abs[Conjugate[(zeroL + Exp[I Pi / 4.] oneL) / Sqrt[2.]] . qecVector[ins, 7]] - 1, 10^-10]}
    ],
    {<|"H" -> 4, "T" -> 1, "CNOT" -> 11|>, 0},
    TestID -> "QEC-ExRec-magic-encoder-makes-the-magic-state"
]

(* The transversal test operator (T X T^dagger)^(tensor 7) has the state made with T^dagger
   as its +1 eigenstate, so that is the state the test certifies -- the transversal
   map conjugates, as transversal S is logical S^dagger on this code. *)
VerificationTest[
    Table[
        With[{psi = qecVector[qecMagic[steaneRow, 0, g], 7]},
            Chop[Conjugate[psi] . qecVector[Join[qecMagic[steaneRow, 0, g], Catenate @ Table[{{"Tdg", q}, {"X", q}, {"T", q}}, {q, 7}]], 7], 10^-10]
        ],
        {g, {"T", "Tdg"}}
    ],
    {0, 1.},
    SameTest -> (Chop[#1 - #2, 10^-10] === {0, 0} &),
    TestID -> "QEC-ExRec-magic-test-certifies-the-T-dagger-state"
]

(* Fig. 13.7 on the encoded states: the outcome-0 branch is T^dagger_L applied to the
   input, and on outcome 1 the transversal X then S completes it. *)
applyOne[v_, {g_String, q_Integer}, nq_Integer] := With[
    {bit = 2^(nq - q), m = Lookup[<|"X" -> {{0, 1}, {1, 0}}, "S" -> {{1, 0}, {0, I}}|>, g]},
    With[{i0 = Select[Range[0, 2^nq - 1], BitAnd[#, bit] === 0 &] + 1},
        ReplacePart[v, Join[
            Thread[i0 -> m[[1, 1]] v[[i0]] + m[[1, 2]] v[[i0 + bit]]],
            Thread[(i0 + bit) -> m[[2, 1]] v[[i0]] + m[[2, 2]] v[[i0 + bit]]]]]
    ]
]

VerificationTest[
    Module[{dataPrep, psi, zb, proj, input, ideal, branch},
        dataPrep = Join[qecPlus[steaneRow, 0], Table[{"Sdg", q}, {q, 7}]];   (* S_L |+_L> *)
        psi = qecVector[Join[dataPrep, shiftBy[qecMagic[steaneRow, 0, "Tdg"], 7], Table[{"CNOT", 7 + q, q}, {q, 7}]], 14];
        zb = Flatten @ Position[First[qecSym["codeLogicalVectors"][steaneRow]["Z"]][[8 ;; 14]], 1];
        proj[m_] := Normalize[psi[[Select[Range[0, 2^14 - 1], BitShiftRight[#, 7] === FromDigits[m, 2] &] + 1]]];
        input = qecVector[dataPrep, 7];
        ideal = (Conjugate[zeroL] . input) zeroL + Exp[-I Pi / 4.] (Conjugate[oneL] . input) oneL;
        branch = GroupBy[Select[Tuples[{0, 1}, 7], Norm[proj[#]] > 0.5 &], Mod[Total[#[[zb]]], 2] &, First];
        {Abs[Conjugate[ideal] . proj[branch[0]]],
         Abs[Conjugate[ideal] . Fold[applyOne[#1, #2, 7] &, proj[branch[1]], Join[Table[{"X", q}, {q, 7}], Table[{"S", q}, {q, 7}]]]]}
    ],
    {1., 1.},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-10 &),
    TestID -> "QEC-ExRec-magic-injection-performs-T-dagger"
]

(* QEC-02.  The same check over every measurement string the injection can produce,
   not one per branch, and on three inputs, |0_L>, |+_L> and S_L |+_L>, which fix a
   linear map up to phase: each outcome of either parity leaves T^dagger_L |psi>
   after its correction. *)
VerificationTest[
    Module[{zb = Flatten @ Position[First[qecSym["codeLogicalVectors"][steaneRow]["Z"]][[8 ;; 14]], 1], run},
        run[dataPrep_] := Module[{psi, proj, input, ideal, outcomes, fixed},
            psi = qecVector[Join[dataPrep, shiftBy[qecMagic[steaneRow, 0, "Tdg"], 7], Table[{"CNOT", 7 + q, q}, {q, 7}]], 14];
            proj[m_] := Normalize[psi[[Select[Range[0, 2^14 - 1], BitShiftRight[#, 7] === FromDigits[m, 2] &] + 1]]];
            input = qecVector[dataPrep, 7];
            ideal = (Conjugate[zeroL] . input) zeroL + Exp[-I Pi / 4.] (Conjugate[oneL] . input) oneL;
            outcomes = Select[Tuples[{0, 1}, 7], Norm[proj[#]] > 0.5 &];
            fixed[m_] := If[EvenQ[Total[m[[zb]]]], proj[m],
                Fold[applyOne[#1, #2, 7] &, proj[m], Join[Table[{"X", q}, {q, 7}], Table[{"S", q}, {q, 7}]]]];
            {KeySort @ Counts[Mod[Total[#[[zb]]], 2] & /@ outcomes], Min[Abs[Conjugate[ideal] . fixed[#]] & /@ outcomes]}
        ];
        run /@ {qecZero[steaneRow, 0], qecPlus[steaneRow, 0], Join[qecPlus[steaneRow, 0], Table[{"Sdg", q}, {q, 7}]]}
    ],
    ConstantArray[{<|0 -> 8, 1 -> 8|>, 1.}, 3],
    SameTest -> (#1[[All, 1]] === #2[[All, 1]] && Max[Abs[#1[[All, 2]] - #2[[All, 2]]]] < 10^-10 &),
    TestID -> "QEC-ExRec-magic-injection-every-outcome-both-branches"
]

VerificationTest[
    With[{r = QECCircuit[steane, "ExtendedRectangle"["T"]]},
        {r["LocationCounts"]["PiOver8Gate"], r["Verifications"], r["MagicPreparationLocations"], r["RectangleLocations"],
         MissingQ[r["MalignantPairs"]], N[r["ThresholdBound"]] < 3 10^-6}
    ],
    {15, 4, 357, 852, True, True},
    TestID -> "QEC-ExRec-pi-over-8-exRec"
]

VerificationTest[
    FailureQ[qecSym["framePropagate"][{{"H", 1}, {"T", 1}}, 1, {}]],
    True,
    {QECDetectorModel::nonclifford},
    TestID -> "QEC-ExRec-the-frame-refuses-T"
]

VerificationTest[
    With[{th = QECThreshold[steane, All, "Method" -> "Concatenation", "GateSet" -> "Universal"]},
        {th["Worst"], th["ExtendedRectangles"]["T"]["Counting"], N[th["Value"]] < N[QECThreshold[steane]]}
    ],
    {"T", "BadSets", True},
    TestID -> "QEC-ExRec-universal-protocol-bound-is-set-by-the-pi-over-8-exRec"
]

(* All seven universal operations are present for Steane; T alone is bounded by bad
   sets, and its unchecked single faults are an open assumption, not a zero. *)
VerificationTest[
    With[{th = QECThreshold[steane, All, "Method" -> "Concatenation", "GateSet" -> "Universal"]},
        {Keys[th["ExtendedRectangles"]], Lookup[th["ExtendedRectangles"], "T"]["Counting"],
         Values[#["Counting"] & /@ KeyDrop[th["ExtendedRectangles"], "T"]],
         th["FaultTolerance"]["T"]["Status"], MissingQ[th["FaultTolerance"]["T"]["MalignantSingles"]],
         AnyTrue[th["OpenAssumptions"], StringContainsQ[#, "pi/8"] &]}
    ],
    {{"Preparation", "Measurement", "Wait", "H", "S", "CNOT", "T"}, "BadSets", ConstantArray["Malignant", 6],
     "Unchecked", True, True},
    TestID -> "QEC-ExRec-universal-steane-has-all-seven-operations"
]

(* Table 14.1, from its own inputs: p_T = 2.7 x 10^-5, p = p_T / 10, eps = 0.01, B = 492. *)
VerificationTest[
    With[{rows = qecSym["concatenationResources"][2.7*^-5, 492, 2.7*^-6, 0.01, 5]},
        {Round[Log10[#["MaxLocations"]], 0.01] & /@ rows, #["Overhead"] & /@ rows}
    ],
    {{3.57, 4.57, 6.57, 10.57, 18.57, 34.57}, {1, 492, 242064, 119095488, 58594980096, 28828730207232}},
    TestID -> "QEC-ExRec-resources-reproduce-table-14-1"
]

(* The injection of a T gate uses the CNOT between two blocks, which takes a code with a
   generator of sign -1 out of its code space, so such a code has no T rectangle. *)
VerificationTest[
    FailureQ[QECCircuit[QECCode[MapAt["-" <> # &, steane["Generators"], 1]], "ExtendedRectangle"["T"]]],
    True,
    {QECCircuit::rectanglelocation},
    TestID -> "QEC-ExRec-no-T-rectangle-when-the-CNOT-is-not-logical"
]


(* The threshold is the point where the bound on a failing rectangle equals the rate itself,
   for the count of all pairs and for the count of the malignant ones. *)
VerificationTest[
    With[{e = QECCircuit[QECCode["SteaneCode"], "ExtendedRectangle"["Measurement"]]},
        {t = e["ThresholdBound"], m = e["MalignantThresholdBound"]},
        {Simplify[(e["BadProbabilityBound", qecP] /. qecP -> t) - t] === 0, Simplify[(e["MalignantProbabilityBound", qecP] /. qecP -> m) - m] === 0, m > t > 0}],
    {True, True, True},
    TestID -> "QEC-ExRec-threshold-is-the-fixed-point-of-the-bound"
]


(* The bound and the threshold of the measurement rectangle against the count by hand: any two
   of its 179 locations, and two verified ancillas of 58 locations, each accepted with
   probability at least 1 - 58 p. *)
VerificationTest[
    With[{e = QECCircuit[QECCode["SteaneCode"], "ExtendedRectangle"["Measurement"]]},
        {Simplify[e["BadProbabilityBound", qecP] - Binomial[179, 2] qecP^2 / (1 - 58 qecP)^2],
         RootReduce[e["ThresholdBound"] - Min[x /. Solve[Binomial[179, 2] x == (1 - 58 x)^2, x]]]}],
    {0, 0},
    TestID -> "QEC-ExRec-the-bound-divides-by-the-acceptance"
]
