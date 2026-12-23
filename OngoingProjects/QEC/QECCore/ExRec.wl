(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECExtendedRectangle]

PackageScope[buildExtendedRectangle]

PackageScope[exRecLiveWaits]
PackageScope[exRecLayout]
PackageScope[exRecLocations]
PackageScope[concatenationThreshold]
PackageScope[preparationAttemptLocations]
PackageScope[preparationGadget]


(* ============================================================================ *)
(* Extended rectangles, and the bound they give (Got26 sec. 14.2, 14.5, 14.7).  *)
(*                                                                              *)
(* The threshold theorem is proved one piece of FT(C) at a time.  An EXTENDED   *)
(* RECTANGLE is a gadget together with the error-correction gadgets right       *)
(* before and right after it (Def 14.2): a gate or wait gadget with its leading *)
(* and trailing EC, a preparation with the EC after it, a measurement with the  *)
(* EC before it.  It is GOOD if it holds at most t faults and BAD otherwise     *)
(* (Def 14.4), and a good exRec is CORRECT (Theorem 14.1): it does to the       *)
(* encoded state what the ideal location does.  So a computation can only go    *)
(* wrong where an exRec is bad, and the probability of that is bounded by a     *)
(* union over the sets of t + 1 locations it contains (eq. 14.29):              *)
(*                                                                              *)
(*     Prob(bad) <= Binomial[A, t + 1] p^(t + 1),   A = the locations it has,   *)
(*                                                                              *)
(* divided by (1 - Q)^k when k of its ancillas are post-selected, Q the chance  *)
(* of at least one fault in one preparation attempt (eq. 14.33).                *)
(*                                                                              *)
(* WHAT THIS FILE COUNTS IS THIS LAYER'S OWN CIRCUIT.  The exRec is built from  *)
(* the same gadgets FT(C) uses -- the Steane EC with verified ancillas of       *)
(* ErrorCorrection.wl, the transversal gate words of FaultTolerant.wl -- and A  *)
(* is read off it, location by location: every instruction, and every WAIT.    *)
(*                                                                              *)
(* A wait is a qubit that holds a state through a time step in which nothing     *)
(* touches it: after its first use and before its last, and not between a       *)
(* measurement and the next reset, when it holds nothing, nor between a reset   *)
(* and the first gate, since a reset can be done just in time.  The book's      *)
(* convention -- its EC gadget waits 34 times, not once per idle qubit per step  *)
(* -- and it is stricter than circuitIdleSlots, which charges every untouched   *)
(* qubit every step because the detector model wants an idling channel          *)
(* everywhere.  The two are different questions and are kept apart.            *)
(*                                                                              *)
(* To keep the data from waiting on ancillas, each EC gadget of the exRec has a *)
(* workspace of its own, so the trailing EC's ancillas are prepared while the    *)
(* leading EC runs, which is the arrangement the book's counts assume ("the     *)
(* data block doesn't have to wait").                                           *)
(*                                                                              *)
(* THE BOOK'S NUMBERS ARE FOR THE BOOK'S CIRCUIT.  Sec. 14.5.3 finds A = 371    *)
(* for a one-qubit gate exRec of the 7-qubit code and 735 for CNOT, Q = 63 p, *)
(* and p_T > 3.6 x 10^-6 from the CNOT exRec.  This layer's circuit is the same  *)
(* protocol laid out by an ASAP schedule rather than by hand, so its counts     *)
(* differ, and the comparison is made explicitly rather than by tuning.          *)
(*                                                                              *)
(* References: Got26 Def 14.2-14.4, Theorem 14.1, sec. 14.5.1-14.5.3 (eqs.       *)
(* 14.28-14.41), sec. 14.7.4 (eqs. 14.62-14.63, Def 14.10); fig. 13.3, 14.8a.    *)
(* ============================================================================ *)

QECExtendedRectangle::usage = "QECExtendedRectangle[code, location] gives the extended rectangle of a fault-tolerant protocol for a CSS code: the gadget for the location together with the error-correction gadgets around it.\nThe location is \"Preparation\", \"Measurement\", \"Wait\", a one-qubit Clifford such as \"H\", \"CNOT\", or \"T\", the pi/8 gate by magic-state injection; rect[\"LogicalGate\"] says whether the code performs it as T or as its inverse.\nThe options \"Ancilla\" (\"Verified\" or \"Encoder\") and \"Order\" are those of QECErrorCorrection.\nrect[\"BadProbabilityBound\", p] is the bound of Got26 eq. 14.29 with the post-selection correction of eq. 14.33 on the probability that t + 1 or more locations fault; it bounds the failure probability only when no t faults can make the exRec fail. For a symbolic p it is a formula that holds while p times \"PreparationLocations\", and times \"MagicPreparationLocations\", is below 1; for a number beyond that it is 1.\nrect[\"FaultToleranceCheck\"] reports that prerequisite; \"ThresholdBound\", \"MalignantProbabilityBound\" and \"MalignantThresholdBound\" give a failure instead of a number when a single fault is malignant.";

QECExtendedRectangle::css = "Extended rectangles are built here from Steane error correction, which needs a CSS code with one logical qubit.";
QECExtendedRectangle::malignantsingle = "The `1` extended rectangle with \"Ancilla\" -> \"`2`\" has `3` malignant single location(s), the first at location `4` (`5`): one fault can make it fail, so its failure probability is of order p and no bound starting at order p^2 bounds it, and no threshold follows from it.";
QECExtendedRectangle::location = "`1` is not a location with a gadget for this code; use \"Preparation\", \"Measurement\", \"Wait\", a transversal one-qubit Clifford, \"CNOT\", or \"T\" for a code whose transversal S and CNOT are logical and whose magic state passes its verification with certainty.";
QECExtendedRectangle::conditional = "The phase correction of a pi/8 rectangle acts only on one outcome of the injection, which a list of gates does not say, so there is no single circuit operator or drawing for it. \"Instructions\" lists every location; \"InjectionCorrection\" says which of them are conditional and on what.";
QECExtendedRectangle::distance = "The code corrects `1` errors, but two faults can defeat this protocol's ancilla preparation, which is compared with at most one other copy, so an extended rectangle can fail at order p^2. The bound on `2` or more faults is not a bound on logical failure, and no threshold follows from it. \"BadProbabilityBound\" gives that fault-count bound.";

Options[QECExtendedRectangle] = {"Ancilla" -> "Verified", "Order" -> "BitFlipFirst"};


(* ---- waits that hold a state ---- *)

(* Every (anchor, layer, qubit) at which a qubit holding a state is left alone for
   a layer: between two of its instructions, the first not a measurement.  The
   anchor is the instruction before, which is where a fault in that wait acts.

   Nor a reset: a fresh |0> can always be prepared just before it is first used,
   so the gap after a reset is not a wait -- the ASAP schedule puts every reset in
   the first layer only because it schedules everything as early as it can.  This
   is "designed to minimize waiting times", the book's fig. 14.8a, done by the
   counting rather than by redrawing the circuit. *)
exRecLiveWaits[instr_List, nq_Integer, after_Association : <||>] := With[
    {touches = GroupBy[
        Catenate @ MapThread[
            Function[{g, layer, i}, {#, layer, i, First[g]} & /@ Rest[g]],
            {instr, circuitInstructionLayers[instr, nq, after], Range[Length[instr]]}],
        First -> Rest]},
    Catenate @ KeyValueMap[qubitWaits, SortBy[#, First] & /@ touches]
]

acceptEitherSpelling[exRecLiveWaits];

(* The waits of one qubit, from its touches {layer, instruction, op} in time order:
   every layer strictly between two touches, unless the first one left nothing to hold. *)
qubitWaits[q_, touches_List] := Catenate[gapWaits[q, ##] & @@@ Partition[touches, 2, 1]]

gapWaits[q_, {layer_, anchor_, op_}, {next_, __}] := If[op === "R" || MemberQ[$circuitMeasureOps, op],
    {},
    Table[{anchor, L, q}, {L, layer + 1, next - 1}]]


(* ---- the layout ---- *)

(* Blocks first, then two workspaces per block, leading EC in the first and
   trailing EC in the second.  Each part of the exRec is kept with its name, so
   the leading EC, the gadget and the trailing EC can be told apart without
   reading the instructions. *)
exRecLayout[a_Association, location_, mode_String, order_String] := With[
    {n = a["Qubits"], w = ancillaWidth[a, mode], ecInstructions = Catenate[steanePieces[a, a["Qubits"], order, mode][[All, 2]]]},
    {blocks = If[MemberQ[$circuitTwoQubitOps, location] || location === "T", 2, 1],
     (* an EC gadget on the block at base, in the workspace at ws *)
     ec = Function[{base, ws}, ftRelocate[ecInstructions, n, n, base, ws]]},
    (* the EC gadget of block b, leading (j = 1) or trailing (j = 2), in its own workspace *)
    {blockEC = Function[{b, j}, ec[(b - 1) n, blocks n + (2 (b - 1) + (j - 1)) w]]},
    Replace[exRecParts[location, a, mode, n, w, ec, blockEC], parts_List :> <|
        "Parts" -> Association[parts],
        "Instructions" -> Catenate[Values[parts]],
        "After" -> exRecOutcomeDependencies[Association[parts]],
        "Qubits" -> If[location === "T", blocks n + 3 w + n + 2, blocks n + 2 blocks w],
        "Blocks" -> blocks,
        (* the wait gadget emits nothing; its n waits are located on the data at the
           seam between the two ECs *)
        "GadgetWaits" -> If[location === "Wait", Range[n], {}],
        "HeraldChecks" -> exRecHeraldChecks[a, Association[parts], If[location === "T", 1, blocks], mode, order],
        (* post-selected ancillas: those of every EC gadget, and the preparation
           gadget's own when it is verified *)
        "Verifications" -> Length[piecesHeraldChecks[steanePieces[a, n, order, mode]]] If[location === "T", 1, blocks] Count[Keys[parts], "LeadingEC" | "TrailingEC"] +
            If[location === "Preparation" && mode === "Verified", 1, 0]
    |>]
]

(* instruction -> the measurements it has to wait for.  The phase correction of a pi/8 gate
   acts on the outcome of the data readout, which the records of the EC gadgets before it
   can change, so it waits for all of them. *)
exRecOutcomeDependencies[parts_Association] /; KeyExistsQ[parts, "Injection"] := With[
    {before = Catenate[Values[KeyDrop[parts, {"Injection", "TrailingEC"}]]]},
    {outcomes = Flatten[Position[Join[before, parts["Injection"]], {"M", _}, {1}, Heads -> False]]},
    AssociationThread[(Length[before] + Flatten[Position[parts["Injection"], {"S", _}, {1}, Heads -> False]]) -> ConstantArray[outcomes, Count[parts["Injection"], {"S", _}]]]
]
exRecOutcomeDependencies[_Association] := <||>

(* The parts of each exRec, in emission order, or a failure when the location has no gadget. *)
(* The pi/8 gate, performed as T or T^dagger, whichever this construction gives on the
   code; a code on which it does not work has no gadget. *)
exRecParts["T", a_, _, n_, w_, ec_, _] /; ! MissingQ[magicGate[a]] := With[
    (* data block 1..n, magic block n+1..2n; then the leading EC's workspace,
       the magic block's EC workspace, the cat and its check, the trailing
       EC's workspace *)
    {wl = 2 n, wm = 2 n + w, cat = 2 n + 2 w, chk = 2 n + 2 w + n + 1},
    {"LeadingEC" -> ec[0, wl],
     "MagicPreparation" -> Join[Thread[{"R", n + Range[n]}], magicStateInstructions[a, n, magicGate[a]]],
     "MagicEC" -> ec[n, wm],
     "MagicTest" -> magicTestInstructions[a, n, cat, chk],
     (* fig. 13.7: CNOT from the magic block into the data, the data read in
        Z, and on outcome 1 the correction -- logical X, kept in the frame,
        then a transversal S, which acts as logical S when the gate is T and
        as logical S^dagger when it is T^dagger.  The S gates are listed always,
        because they count as locations always, as in the book; "InjectionCorrection"
        says when they act. *)
     "Injection" -> Join[Thread[{"CNOT", n + Range[n], Range[n]}], Thread[{"M", Range[n]}], Thread[{"S", n + Range[n]}]],
     "TrailingEC" -> ec[n, chk + 1]}
]
exRecParts["Preparation", a_, mode_, n_, _, _, blockEC_] :=
    {"Preparation" -> preparationGadget[mode, a], "TrailingEC" -> blockEC[1, 2]}
exRecParts["Measurement", a_, _, _, _, _, blockEC_] :=
    {"LeadingEC" -> blockEC[1, 1], "Measurement" -> ftMeasurement[a, 1]}
exRecParts["Wait", _, _, _, _, _, blockEC_] :=
    {"LeadingEC" -> blockEC[1, 1], "Wait" -> {}, "TrailingEC" -> blockEC[1, 2]}
exRecParts["T", ___] := $Failed
exRecParts[gate_String, a_, _, _, _, _, blockEC_] := If[MemberQ[$circuitTwoQubitOps, gate],
    Replace[ftTwoQubitInstructions[a, gate, 1, 2], gadget : Except[_?FailureQ] :>
        {"LeadingEC" -> Join[blockEC[1, 1], blockEC[2, 1]], "Gate" -> gadget, "TrailingEC" -> Join[blockEC[1, 2], blockEC[2, 2]]}],
    Replace[ftGateInstructions[a, gate, 1], gadget : Except[_?FailureQ] :>
        {"LeadingEC" -> blockEC[1, 1], "Gate" -> gadget, "TrailingEC" -> blockEC[1, 2]}]]
exRecParts[___] := $Failed

(* the |0_L> the preparation exRec starts from: verified, in the workspace right after
   the block, or the bare encoder *)
preparationGadget["Verified", a_] := verifiedPreparation[a, 0, a["Qubits"]]
preparationGadget[_, a_] := Join[Thread[{"R", Range[a["Qubits"]]}], codeEncodedZeroInstructions[a, 0]]

(* The herald checks of the whole exRec, as {positions among its heralds, rows}, part by
   part in emission order: a verified preparation's own, each EC gadget's, and the test of
   a magic state.  The leading and trailing ECs act on ecBlocks blocks; the magic block has
   one EC of its own. *)
exRecHeraldChecks[a_Association, parts_Association, ecBlocks_Integer, mode_String, order_String] := With[
    {n = a["Qubits"], pieces = steanePieces[a, a["Qubits"], order, mode]},
    (* each part as {its checks, counted from its own first herald; its herald count} *)
    {ec = {piecesHeraldChecks[pieces], Count[Catenate[pieces[[All, 2]]], {"MH", _}]}},
    First @ Fold[appendHeraldChecks, {{}, 0}, Catenate @ Replace[Keys[parts], {
        "Preparation" :> If[mode === "Verified", {{{{Range[n], verificationChecks[a, "Z"]}}, n}}, {}],
        "LeadingEC" | "TrailingEC" :> ConstantArray[ec, ecBlocks],
        "MagicEC" -> {ec},
        "MagicTest" :> {{magicTestHeraldChecks[a], Count[parts["MagicTest"], {"MH", _}]}},
        _ -> {}}, {1}]]
]

appendHeraldChecks[{out_, h_}, {checks_, heralds_}] := {Join[out, {h + #[[1]], #[[2]]} & /@ checks], h + heralds}

(* The locations of the exRec, each with the faults it can carry: the detector
   model's enumeration for the instructions, a single-qubit Pauli for each wait. *)
exRecLocations[layout_Association] := With[
    {instr = layout["Instructions"]},
    {seam = Length[Lookup[layout["Parts"], "LeadingEC", {}]]},
    Join[
        KeyValueMap[<|"Type" -> #1[[1]], "Index" -> #1[[2]], "Faults" -> #2|> &,
            GroupBy[circuitMechanisms[instr, $exRecUnitRates], #["Location"] &, #[[All, "Faults"]] &]],
        (* the pi/8 gates, which the detector model has no mechanism for: a location each *)
        Function[i, <|"Type" -> "NonClifford", "Index" -> i, "Faults" -> oneQubitFaults[i, instr[[i, 2]]]|>] /@
            Flatten[Position[instr, {g_ /; MemberQ[$nonCliffordOps, g], _}, {1}, Heads -> False]],
        Function[slot, <|"Type" -> "Wait", "Index" -> slot[[1]], "Faults" -> oneQubitFaults[slot[[1]], slot[[3]]]|>] /@
            exRecLiveWaits[instr, layout["Qubits"], layout["After"]],
        Function[q, <|"Type" -> "Wait", "Index" -> seam, "Gadget" -> True, "Faults" -> oneQubitFaults[seam, q]|>] /@
            layout["GadgetWaits"]
    ]
]

$exRecUnitRates = <|"OneQubit" -> 1, "TwoQubit" -> 1, "Measurement" -> 1, "Reset" -> 1, "Idle" -> 1|>;

(* the three Paulis a fault at instruction i can leave on qubit q *)
oneQubitFaults[i_, q_] := Table[{{i, q, p}}, {p, $oneQubitPaulis}]

$exRecTypeNames = <|"Reset" -> "Preparation", "Measurement" -> "Measurement", "OneQubit" -> "OneQubitGate",
    "TwoQubit" -> "TwoQubitGate", "Wait" -> "Wait", "NonClifford" -> "PiOver8Gate"|>;

(* The magic state's whole preparation -- encoder, its EC, the test -- is one
   post-selected attempt (eq. 14.41 divides by 1 - 282 p for it), counted on its
   own circuit the same way. *)
magicAttemptLocations[layout_Association] := With[
    {instr = Catenate[Lookup[layout["Parts"], {"MagicPreparation", "MagicEC", "MagicTest"}, {}]]},
    If[instr === {}, 0, locationCount[instr, layout["Qubits"]]]
]

(* the locations of a circuit: every instruction, and every wait *)
locationCount[instr_List, nq_Integer] := Length[instr] + Length[exRecLiveWaits[instr, nq]]

(* B in Q = B p: the locations of ONE attempt at a post-selected ancilla, counted
   the same way, on that attempt's circuit alone. *)
preparationAttemptLocations[a_Association, "Verified"] := With[{n = a["Qubits"]},
    Max[locationCount[Catenate[#[[All, 2]]], 2 n] & /@ {verifiedZeroPieces[a, 0, n],
        If[hadamardIsLogicalQ[a], verifiedZeroPieces[a, 0, n], verifiedPlusPieces[a, 0, n]]}]
]
preparationAttemptLocations[_Association, "Encoder"] := 0


(* ---- construction ---- *)

(* buildExtendedRectangle makes the exRec; QECCircuit[code, "ExtendedRectangle"[location]]
   and the deprecated QECExtendedRectangle both call it. *)
buildExtendedRectangle[code_QECCode, location_, opts : OptionsPattern[QECExtendedRectangle]] /; ! FreeQ[location, _SuperDagger] :=
    buildExtendedRectangle[code, location /. SuperDagger[g_String] :> internalOp[SuperDagger[g]], opts]

buildExtendedRectangle[code_QECCode, location_, opts : OptionsPattern[QECExtendedRectangle]] := With[
    {a = First[code], mode = OptionValue["Ancilla"], order = OptionValue["Order"]},
    Which[
        ! codeCSSQ[a] || codeLogicalQubits[a] =!= 1, qecMessageFailure[QECExtendedRectangle::css],
        ! MemberQ[$ancillaModes, mode], qecMessageFailure[QECErrorCorrection::ancilla, mode, $ancillaModes],
        ! MemberQ[{"BitFlipFirst", "PhaseFirst"}, order], qecMessageFailure[QECErrorCorrection::order, order],
        True, Replace[Quiet[exRecLayout[a, location, mode, order]], {
            _?FailureQ :> qecMessageFailure[QECExtendedRectangle::location, location],
            layout_ :> QECExtendedRectangle[Join[layout, <|
                "Code" -> a,
                "Location" -> location,
                "LogicalGate" -> exRecLogicalGate[a, location],
                "Ancilla" -> mode,
                "Order" -> order,
                "LocationList" -> exRecLocations[layout],
                "PreparationLocations" -> preparationAttemptLocations[a, mode],
                "MagicPreparationLocations" -> magicAttemptLocations[layout],
                "Correctable" -> Quotient[codeDistance[a] - 1, 2]
            |>]]}]
    ]
]

(* The logical gate the rectangle performs; the other locations perform none. *)
exRecLogicalGate[a_Association, "T"] := magicGate[a]
exRecLogicalGate[_, location : "Preparation" | "Measurement" | "Wait"] := Missing["NotApplicable"]
exRecLogicalGate[_, gate_] := gate

QECExtendedRectangle[code_QECCode, location_, opts : OptionsPattern[]] :=
    (deprecated[QECExtendedRectangle, "QECCircuit[code, \"ExtendedRectangle\"[location]]"]; buildExtendedRectangle[code, location, opts])


(* ---- the fault-tolerance prerequisite ---- *)

(* Every bound below starts at order p^(t+1), which bounds the failure probability
   only if no set of t or fewer faults makes the exRec fail.  For a Clifford exRec of
   a t = 1 code the malignant-set search checks this exactly for single faults.  For
   t >= 2 only singles would be checked, which is necessary but not sufficient, so the
   check reports the remaining obligation instead of certifying.  A pi/8 exRec cannot
   be searched by the Pauli frame, so its single faults are unavailable: unchecked,
   not zero. *)
exRecFaultTolerance[d_Association] /; nonCliffordQ[d] := <|
    "Status" -> "Unchecked", "MalignantSingles" -> Missing["NonClifford"],
    "Obligations" -> {"No single fault in the pi/8 exRec is malignant: the Pauli frame cannot follow a fault through the pi/8 gate, so this is assumed, not checked."}
|>

exRecFaultTolerance[d_Association] /; d["Correctable"] < 1 := <|
    "Status" -> "NoCorrection", "MalignantSingles" -> Missing["NotCounted"],
    "Obligations" -> {"The code corrects no errors, so every single fault can be fatal."}
|>

exRecFaultTolerance[d_Association] /; d["Correctable"] > 1 := <|
    "Status" -> "Unchecked", "MalignantSingles" -> Missing["NotCounted"],
    "Obligations" -> {"No set of up to " <> ToString[d["Correctable"]] <> " faults is malignant: malignant sets are searched for t = 1 only."}
|>

exRecFaultTolerance[d_Association] := With[{c = exRecMalignantSingles[d]},
    If[ c["Singles"] > 0,
        <|"Status" -> "Violated", "MalignantSingles" -> c["Singles"],
          "Witness" -> exRecWitness[d, First[c["SingleList"]]], "Obligations" -> {}|>,
        <|"Status" -> "NoMalignantSingles", "MalignantSingles" -> 0, "Obligations" -> {}|>
    ]
]

exRecWitness[d_Association, i_Integer] := <|"Index" -> i, "Type" -> $exRecTypeNames[d["LocationList"][[i, "Type"]]]|>

(* The failure a bound gives instead of a number when one fault suffices. *)
exRecFaultToleranceFailure[d_Association] := With[{ft = exRecFaultTolerance[d]},
    If[ ft["Status"] === "Violated",
        qecMessageFailure[QECExtendedRectangle::malignantsingle, d["Location"], d["Ancilla"], ft["MalignantSingles"],
            ft["Witness"]["Index"], ft["Witness"]["Type"]],
        None
    ]
]

(* The failure given in place of a threshold for a code that corrects two or more errors.
   Counting sets of t + 1 faults bounds logical failure only when no t faults can cause it,
   and nothing here establishes that for t >= 2: the ancilla is compared with one other
   copy, so the same error in both passes. *)
exRecDistanceFailure[d_Association] := If[ d["Correctable"] > 1,
    qecMessageFailure[QECExtendedRectangle::distance, d["Correctable"], d["Correctable"] + 1],
    None
]

(* the bound, or the failure that says why there is none *)
SetAttributes[withFaultTolerance, HoldRest];
withFaultTolerance[d_Association, bound_] := Replace[exRecFaultToleranceFailure[d], None :> bound]


(* ---- the bound ---- *)

(* Eq. 14.29 with eq. 14.33: every set of t + 1 locations, each at rate p, over
   the acceptance of each post-selected ancilla, at least 1 - Q. *)
exRecBadBound[d_Association, p_] := With[{A = Length[d["LocationList"]], t = d["Correctable"]},
    probabilityBound[Binomial[A, t + 1] p^(t + 1), {{1 - d["PreparationLocations"] p, d["Verifications"]}, {magicFactor[d, p], 1}}]
]

(* A bound on a probability from a bound on the failures and, for each kind of post-selected
   ancilla, {least acceptance, how many}.  It is never above 1, and where an acceptance
   is not known to be positive it says nothing, so it is 1.  With a symbolic rate it is
   the formula, which holds while every acceptance is positive. *)
probabilityBound[_ ? NumericQ, acceptances_List] /; ! AllTrue[acceptances[[All, 1]], # > 0 &] := 1
probabilityBound[failures_ ? NumericQ, acceptances_List] := Min[1, failures / Times @@ Power @@@ acceptances]
probabilityBound[failures_, acceptances_List] := failures / Times @@ Power @@@ acceptances

magicFactor[d_Association, p_] := With[{qm = Lookup[d, "MagicPreparationLocations", 0]}, If[qm > 0, 1 - qm p, 1]]

(* The fixed point of a level of concatenation: a level-1 exRec fails with
   probability at most eps(p), and the threshold is where eps(p) = p.  With
   eps = C p^(t+1) / (1 - Q p)^k that is the smallest root of C p^t = (1 - Q p)^k
   in (0, 1/Q); eq. 14.63 takes the CNOT exRec's and finds 3.6 x 10^-6. *)
concatenationThreshold[{A_Integer, Q_Integer, k_Integer}, t_Integer] := concatenationThreshold[{A, Q, k, 0}, t]

concatenationThreshold[{A_Integer, Q_Integer, k_Integer, Qm_Integer}, t_Integer] := smallestFixedPoint[
    Binomial[A, t + 1] #^t == (1 - Q #)^k If[Qm > 0, 1 - Qm #, 1] &,
    If[Max[Q, Qm] > 0, 1 / Max[Q, Qm], 1]]

(* The smallest p in (0, upper) at which the equation eq[p] holds. *)
smallestFixedPoint[eq_, upper_] := With[{roots = \[FormalP] /. Solve[eq[\[FormalP]] && 0 < \[FormalP] < upper, \[FormalP], Reals]},
    If[! FreeQ[roots, \[FormalP]] || roots === {}, Missing["NoFixedPoint"], First[SortBy[roots, N]]]]


(* With the malignant pairs counted (t = 1): eq. 14.32, every triple still
   counted as fatal, over the same acceptance.  Only pairs are counted, so for a
   code that corrects more than one error there is nothing to replace. *)
nonCliffordQ[d_Association] := MemberQ[First /@ d["Instructions"], Alternatives @@ $nonCliffordOps]

exRecMalignantBound[d_Association, p_] /; nonCliffordQ[d] := Missing["NonClifford", "A Pauli frame cannot follow a fault through a pi/8 gate."]
malignantThreshold[d_Association] /; nonCliffordQ[d] := Missing["NonClifford", "A Pauli frame cannot follow a fault through a pi/8 gate."]

exRecMalignantBound[d_Association, p_] := If[ d["Correctable"] =!= 1,
    Missing["NotCounted", "Malignant sets are counted for t = 1 only."],
    With[{A = Length[d["LocationList"]], m = exRecMalignantCounts[d]["Pairs"]},
        probabilityBound[m p^2 + Binomial[A, 3] p^3, {{1 - d["PreparationLocations"] p, d["Verifications"]}}]
    ]
]

malignantThreshold[d_Association] := If[ d["Correctable"] =!= 1,
    Missing["NotCounted", "Malignant sets are counted for t = 1 only."],
    With[{A = Length[d["LocationList"]], m = exRecMalignantCounts[d]["Pairs"], Q = d["PreparationLocations"], k = d["Verifications"]},
        smallestFixedPoint[m # + Binomial[A, 3] #^2 == (1 - Q #)^k &, If[Q > 0, 1 / Q, 1]]
    ]
]


(* ---- properties ---- *)

$exRecProperties = {
    "Location", "LogicalGate", "InjectionCorrection", "InjectionOutcome", "Code", "Ancilla", "Order", "Instructions", "Qubits", "Blocks", "Parts",
    "Locations", "LocationCounts", "Verifications", "PreparationLocations", "Correctable",
    "BadProbabilityBound", "ThresholdBound", "RectangleLocations", "MagicPreparationLocations",
    "MalignantSingles", "MalignantPairs", "MalignantPairsByType", "MalignantProbabilityBound", "MalignantThresholdBound",
    "FaultToleranceCheck", "Properties"
};

QECExtendedRectangle[_Association]["Properties"] := $exRecProperties

QECExtendedRectangle[d_Association]["Instructions"] := instructionRules[d["Instructions"]]
QECExtendedRectangle[d_Association][prop : "Location" | "Ancilla" | "Order" | "Qubits" |
    "Blocks" | "Verifications" | "PreparationLocations" | "Correctable" | "MagicPreparationLocations"] := d[prop]
QECExtendedRectangle[d_Association]["Code"] := QECCode[d["Code"]]
QECExtendedRectangle[d_Association]["Parts"] := Length /@ d["Parts"]
QECExtendedRectangle[d_Association]["Locations"] := Length[d["LocationList"]]
QECExtendedRectangle[d_Association]["LocationCounts"] :=
    KeySort @ Counts[$exRecTypeNames[#["Type"]] & /@ d["LocationList"]]
QECExtendedRectangle[d_Association]["BadProbabilityBound", p_] := exRecBadBound[d, p]
QECExtendedRectangle[d_Association]["ThresholdBound"] :=
    Replace[exRecDistanceFailure[d], None :> withFaultTolerance[d, exRecThresholdBound[d]]]
QECExtendedRectangle[d_Association]["LogicalGate"] := d["LogicalGate"] /. "Tdg" -> SuperDagger["T"]

(* What the measurement of the data in a pi/8 gate decides.  "Readout" gives the positions of
   the n data outcomes among the rectangle's measurements.  The word they form is first
   corrected by the lightest flip that its "Checks" ask for, so that one wrong outcome is
   not a logical error, and its parity on "LogicalZ" is then the outcome of the logical Z;
   "InjectionOutcome" does this for a word.  When it is one, a logical X on the qubits
   "LogicalX" is kept in the frame and the instructions "PhaseGates" act; when it is zero
   neither does.  The word is read after the Pauli frame of the EC gadgets before it. *)
QECExtendedRectangle[d_Association]["InjectionCorrection"] /; d["Location"] =!= "T" := Missing["NotApplicable"]
QECExtendedRectangle[d_Association]["InjectionCorrection"] := With[
    {a = d["Code"], n = d["Code"]["Qubits"], v = codeLogicalVectors[d["Code"]], parts = d["Parts"]},
    {before = Catenate[Values[KeyDrop[parts, {"Injection", "TrailingEC"}]]]},
    <|
        "Readout" -> Count[before, {"M", _}] + Range[n],
        "Checks" -> cssChecks[a, "Z"],
        "LogicalZ" -> Flatten[Position[First[v["Z"]][[n + 1 ;; 2 n]], 1]],
        "LogicalX" -> n + Flatten[Position[First[v["X"]][[1 ;; n]], 1]],
        "PhaseGates" -> Length[before] + Flatten[Position[parts["Injection"], {"S", _}, {1}, Heads -> False]]
    |>
]
QECExtendedRectangle[d_Association]["InjectionOutcome", word_] /; d["Location"] =!= "T" := Missing["NotApplicable"]
QECExtendedRectangle[d_Association]["InjectionOutcome", word : {(0 | 1) ..}] /; Length[word] === d["Code"]["Qubits"] := With[
    {a = d["Code"], fix = QECExtendedRectangle[d]["InjectionCorrection"]},
    Mod[Total[BitXor[word, cssCorrection[a, "X", Mod[fix["Checks"] . word, 2]]][[fix["LogicalZ"]]]], 2]
]
QECExtendedRectangle[d_Association]["FaultToleranceCheck"] := exRecFaultTolerance[d]

exRecThresholdBound[d_Association] := concatenationThreshold[
    {Length[d["LocationList"]], d["PreparationLocations"], d["Verifications"], Lookup[d, "MagicPreparationLocations", 0]}, d["Correctable"]]

(* A rectangle is the exRec without its leading EC gadgets: the unit FT(C) is cut
   into, and so the unit of overhead (sec. 14.7.5). *)
QECExtendedRectangle[d_Association]["RectangleLocations"] := With[
    {a = d["Code"], n = d["Code"]["Qubits"], leading = If[KeyExistsQ[d["Parts"], "LeadingEC"], If[MemberQ[$circuitTwoQubitOps, d["Location"]], 2, 1], 0]},
    Length[d["LocationList"]] - leading ecGadgetLocations[a, d["Ancilla"], d["Order"]]
]

(* one EC gadget on its own, counted the same way *)
ecGadgetLocations[a_Association, mode_String, order_String] :=
    locationCount[Catenate[steanePieces[a, a["Qubits"], order, mode][[All, 2]]], a["Qubits"] + ancillaWidth[a, mode]]

(* Theorem 14.1 in this circuit: no single location is malignant.  Zero is the
   check that the protocol really is fault tolerant; with the bare encoder it is
   not, and the preparation faults show up here. *)
QECExtendedRectangle[d_Association][prop : "MalignantSingles" | "MalignantPairs" | "MalignantPairsByType"] /; nonCliffordQ[d] :=
    Missing["NonClifford", "A Pauli frame cannot follow a fault through a pi/8 gate."]
QECExtendedRectangle[d_Association]["MalignantSingles"] := exRecMalignantCounts[d]["Singles"]
QECExtendedRectangle[d_Association]["MalignantPairs"] := exRecMalignantCounts[d]["Pairs"]
QECExtendedRectangle[d_Association]["MalignantPairsByType"] :=
    KeyMap[Map[$exRecTypeNames], exRecMalignantCounts[d]["PairsByType"]]
QECExtendedRectangle[d_Association]["MalignantProbabilityBound", p_] := withFaultTolerance[d, exRecMalignantBound[d, p]]
QECExtendedRectangle[d_Association]["MalignantThresholdBound"] := withFaultTolerance[d, malignantThreshold[d]]



(* ---- formatting ---- *)

QECExtendedRectangle /: MakeBoxes[obj : QECExtendedRectangle[d_Association] /; KeyExistsQ[d, "LocationList"],
    form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECExtendedRectangle,
        obj,
        None,
        {
            BoxForm`SummaryItem[{"Location: ", d["Location"]}],
            BoxForm`SummaryItem[{"Locations: ", Length[d["LocationList"]]}],
            BoxForm`SummaryItem[{"Code: ", QECCode[d["Code"]]["Parameters"]}]
        },
        {
            BoxForm`SummaryItem[{"Ancilla: ", d["Ancilla"]}],
            BoxForm`SummaryItem[{"Post-selections: ", d["Verifications"]}],
            BoxForm`SummaryItem[{"Parts: ", Length /@ d["Parts"]}]
        },
        form,
        "Interpretable" -> False
    ]
