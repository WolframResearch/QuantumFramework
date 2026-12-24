(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[buildExtendedRectangle]

PackageScope[exRecLiveWaits]
PackageScope[exRecLayout]
PackageScope[exRecLocations]
PackageScope[concatenationThreshold]
PackageScope[preparationAttemptLocations]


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

QECCircuit::rectanglecss = "Extended rectangles are built here from Steane error correction, which needs a CSS code with one logical qubit.";
QECCircuit::malignantsingle = "The `1` extended rectangle with \"Ancilla\" -> \"`2`\" has `3` malignant single location(s), the first at location `4` (`5`): one fault can make it fail, so its failure probability is of order p and no bound starting at order p^2 bounds it, and no threshold follows from it.";
QECCircuit::rectanglelocation = "`1` is not a location with a gadget for this code; use \"Preparation\", \"Measurement\", \"Wait\", a transversal one-qubit Clifford, \"CNOT\", or \"T\" for a code whose transversal S and CNOT are logical and whose magic state passes its verification with certainty.";
QECCircuit::conditional = "The phase correction of a pi/8 rectangle acts only on one outcome of the injection, which a list of gates does not say, so there is no single circuit operator or drawing for it. \"Instructions\" lists every location; \"InjectionCorrection\" says which of them are conditional and on what.";
QECCircuit::distance = "The code corrects `1` errors, but two faults can defeat this protocol's ancilla preparation, which is compared with at most one other copy, so an extended rectangle can fail at order p^2. The bound on `2` or more faults is not a bound on logical failure, and no threshold follows from it. \"BadProbabilityBound\" gives that fault-count bound.";

Options[buildExtendedRectangle] = {"Ancilla" -> "Verified", "Order" -> "BitFlipFirst"};


(* ---- waits that hold a state ---- *)

(* Every (anchor, layer, qubit) at which a qubit holding a state is left alone for
   a layer: between two of its instructions, the first not a measurement.  The
   anchor is the instruction before, which is where a fault in that wait acts.

   Nor a reset: a fresh |0> can always be prepared just before it is first used,
   so the gap after a reset is not a wait -- the ASAP schedule puts every reset in
   the first layer only because it schedules everything as early as it can.  This
   is "designed to minimize waiting times", the book's fig. 14.8a, done by the
   counting rather than by redrawing the circuit. *)
exRecLiveWaits[instr_List, nq_Integer, after_Association : <||>] :=
    Catenate[gapWaits @@@ Select[circuitGaps[instr, nq, after], heldGapQ[instr, #] &]]

(* A gap in which the qubit holds a state: between two instructions, the first neither a
   reset nor a measurement. *)
heldGapQ[instr_List, {_, {_, i_}, {_, j_}}] := i > 0 && j > 0 && ! MemberQ[Prepend[$circuitMeasureOps, "R"], instr[[i, 1]]]

acceptEitherSpelling[exRecLiveWaits];


(* ---- the layout ---- *)

(* Blocks first, then two workspaces per block, leading EC in the first and
   trailing EC in the second.  Each part of the exRec is kept with its name, so
   the leading EC, the gadget and the trailing EC can be told apart without
   reading the instructions. *)
exRecLayout[a_Association, location_, mode_String, order_String] := With[
    {n = a["Qubits"], w = ancillaWidth[a, mode]},
    {blocks = If[MemberQ[$circuitTwoQubitOps, location] || location === "T", 2, 1],
     (* an EC gadget on the block at base, in the workspace at ws *)
     ec = Function[{base, ws}, Catenate[steanePieces[a, ws, order, mode, base][[All, 2]]]]},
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
    {"Preparation" -> encodedZeroPreparation[a, mode, 0, n], "TrailingEC" -> blockEC[1, 2]}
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

(* The herald checks of the whole exRec, as {positions among its heralds, rows}, part by
   part in emission order: a verified preparation's own, each EC gadget's, and the test of
   a magic state.  The leading and trailing ECs act on ecBlocks blocks; the magic block has
   one EC of its own. *)
exRecHeraldChecks[a_Association, parts_Association, ecBlocks_Integer, mode_String, order_String] := With[
    {pieces = steanePieces[a, a["Qubits"], order, mode]},
    (* each part as {its instructions; its checks, counted from its own first herald} *)
    {ec = {Catenate[pieces[[All, 2]]], piecesHeraldChecks[pieces]}},
    joinHeraldChecks[Catenate @ Replace[Keys[parts], {
        "Preparation" :> {{parts["Preparation"], preparationChecks[a, mode]}},
        "LeadingEC" | "TrailingEC" :> ConstantArray[ec, ecBlocks],
        "MagicEC" -> {ec},
        "MagicTest" :> {{parts["MagicTest"], magicTestHeraldChecks[a]}},
        _ -> {}}, {1}]]
]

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

(* The record of QECCircuit[code, "ExtendedRectangle"[location]], or the refusal. *)
buildExtendedRectangle[code_QECCode, location_, opts : OptionsPattern[buildExtendedRectangle]] /; ! FreeQ[location, _SuperDagger] :=
    buildExtendedRectangle[code, location /. SuperDagger[g_String] :> internalOp[SuperDagger[g]], opts]

buildExtendedRectangle[code_QECCode, location_, opts : OptionsPattern[buildExtendedRectangle]] := With[
    {a = First[code], mode = OptionValue["Ancilla"], order = OptionValue["Order"]},
    Which[
        ! codeCSSQ[a] || codeLogicalQubits[a] =!= 1, qecMessageFailure[QECCircuit::rectanglecss],
        ! choiceQ[$ancillaModes, mode], qecMessageFailure[QECCircuit::ancilla, mode, $ancillaModes],
        ! choiceQ[{"BitFlipFirst", "PhaseFirst"}, order], qecMessageFailure[QECCircuit::order, order],
        True, Replace[exRecLayout[a, location, mode, order], {
            _?FailureQ :> qecMessageFailure[QECCircuit::rectanglelocation, location],
            layout_ :> Join[layout, <|
                "Code" -> a,
                "Location" -> location,
                "LogicalGate" -> exRecLogicalGate[a, location],
                "Ancilla" -> mode,
                "Order" -> order,
                "LocationList" -> exRecLocations[layout],
                "PreparationLocations" -> preparationAttemptLocations[a, mode],
                "MagicPreparationLocations" -> magicAttemptLocations[layout],
                "Correctable" -> Quotient[codeDistance[a] - 1, 2]
            |>]}]
    ]
]

(* The logical gate the rectangle performs; the other locations perform none. *)
exRecLogicalGate[a_Association, "T"] := magicGate[a]
exRecLogicalGate[_, location : "Preparation" | "Measurement" | "Wait"] := Missing["NotApplicable"]
exRecLogicalGate[_, gate_] := gate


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
        qecMessageFailure[QECCircuit::malignantsingle, d["Location"], d["Ancilla"], ft["MalignantSingles"],
            ft["Witness"]["Index"], ft["Witness"]["Type"]],
        None
    ]
]

(* The failure given in place of a threshold for a code that corrects two or more errors.
   Counting sets of t + 1 faults bounds logical failure only when no t faults can cause it,
   and nothing here establishes that for t >= 2: the ancilla is compared with one other
   copy, so the same error in both passes. *)
exRecDistanceFailure[d_Association] := If[ d["Correctable"] > 1,
    qecMessageFailure[QECCircuit::distance, d["Correctable"], d["Correctable"] + 1],
    None
]

(* the bound, or the failure that says why there is none *)
SetAttributes[withFaultTolerance, HoldRest];
withFaultTolerance[d_Association, bound_] := Replace[exRecFaultToleranceFailure[d], None :> bound]


(* ---- the bound ---- *)

(* THE BOUND ON A FAILING RECTANGLE.  Sets of w faults that count as fatal, c_w of them,
   each at rate p in each of its locations, and each post-selected ancilla of Q locations
   accepted with probability at least 1 - Q p:

       eps(p) <= sum_w c_w p^w / prod_ancillas (1 - Q p)

   (Got26 eq. 14.29 with 14.33, and 14.32 when the malignant sets are counted).  sets is
   <|w -> c_w|> and ancillas is <|Q -> how many|>.  Everything below is this expression: the
   bound at a rate, and the fixed point eps(p) = p of concatenation. *)
failureBound[sets_Association, ancillas_Association, p_] := probabilityBound @@ boundParts[sets, ancillas, p]
boundParts[sets_Association, ancillas_Association, p_] := {Total[KeyValueMap[#2 p^#1 &, sets]], KeyValueMap[{1 - #1 p, #2} &, ancillas]}

(* A level-1 rectangle fails with probability at most eps(p), and the threshold is where
   eps(p) = p: the smallest root between zero and the rate at which an acceptance may vanish.
   Eq. 14.63 takes the CNOT rectangle's and finds 3.6 x 10^-6. *)
boundFixedPoint[sets_Association, ancillas_Association] := smallestFixedPoint[
    Function[p, With[{parts = boundParts[sets, ancillas, p]}, Cancel[First[parts] / p] == Times @@ Power @@@ Last[parts]]],
    If[Max[0, Keys[ancillas]] > 0, 1 / Max[Keys[ancillas]], 1]]

(* The post-selected ancillas of a rectangle: the encoded ones and the magic state.  One
   without locations is always accepted. *)
postSelected[d_Association] := KeyDrop[
    Merge[{d["PreparationLocations"] -> d["Verifications"], Lookup[d, "MagicPreparationLocations", 0] -> 1}, Total], 0]

(* Every set of t + 1 locations counted as fatal. *)
badSets[d_Association] := With[{t = d["Correctable"]}, <|t + 1 -> Binomial[Length[d["LocationList"]], t + 1]|>]

exRecBadBound[d_Association, p_] := failureBound[badSets[d], postSelected[d], p]

(* A bound on a probability from a bound on the failures and, for each kind of post-selected
   ancilla, {least acceptance, how many}.  It is never above 1, and where an acceptance
   is not known to be positive it says nothing, so it is 1.  With a symbolic rate it is
   the formula, which holds while every acceptance is positive. *)
probabilityBound[_ ? NumericQ, acceptances_List] /; ! AllTrue[acceptances[[All, 1]], # > 0 &] := 1
probabilityBound[failures_ ? NumericQ, acceptances_List] := Min[1, failures / Times @@ Power @@@ acceptances]
probabilityBound[failures_, acceptances_List] := failures / Times @@ Power @@@ acceptances

(* The same fixed point from the numbers of a rectangle: A locations, k ancillas of Q locations
   each, and t errors corrected. *)
concatenationThreshold[{A_Integer, Q_Integer, k_Integer}, t_Integer] :=
    boundFixedPoint[<|t + 1 -> Binomial[A, t + 1]|>, KeyDrop[<|Q -> k|>, 0]]

(* The smallest p in (0, upper) at which the equation eq[p] holds. *)
smallestFixedPoint[eq_, upper_] := With[{roots = \[FormalP] /. Solve[eq[\[FormalP]] && 0 < \[FormalP] < upper, \[FormalP], Reals]},
    If[! FreeQ[roots, \[FormalP]] || roots === {}, Missing["NoFixedPoint"], First[SortBy[roots, N]]]]


(* With the malignant pairs counted (t = 1): eq. 14.32, every triple still
   counted as fatal, over the same acceptance.  Only pairs are counted, so for a
   code that corrects more than one error there is nothing to replace. *)
nonCliffordQ[d_Association] := MemberQ[First /@ d["Instructions"], Alternatives @@ $nonCliffordOps]

exRecMalignantBound[d_Association, p_] /; nonCliffordQ[d] := Missing["NonClifford", "A Pauli frame cannot follow a fault through a pi/8 gate."]
malignantThreshold[d_Association] /; nonCliffordQ[d] := Missing["NonClifford", "A Pauli frame cannot follow a fault through a pi/8 gate."]

(* The malignant pairs counted, and every triple still taken as fatal. *)
malignantSets[d_Association] := <|2 -> exRecMalignantCounts[d]["Pairs"], 3 -> Binomial[Length[d["LocationList"]], 3]|>
$notCounted = Missing["NotCounted", "Malignant sets are counted for t = 1 only."];

exRecMalignantBound[d_Association, p_] := If[d["Correctable"] =!= 1, $notCounted, failureBound[malignantSets[d], postSelected[d], p]]
malignantThreshold[d_Association] := If[d["Correctable"] =!= 1, $notCounted, boundFixedPoint[malignantSets[d], postSelected[d]]]


(* ---- properties ---- *)

gadgetPropertyNames["ExtendedRectangle"] = {
    "Location", "LogicalGate", "InjectionCorrection", "InjectionOutcome", "Ancilla", "Order", "Blocks",
    "Parts", "Locations", "LocationCounts", "Verifications", "PreparationLocations", "Correctable",
    "BadProbabilityBound", "ThresholdBound", "RectangleLocations", "MagicPreparationLocations",
    "MalignantSingles", "MalignantPairs", "MalignantPairsByType", "MalignantProbabilityBound",
    "MalignantThresholdBound", "FaultToleranceCheck"
};


gadgetProperty["ExtendedRectangle", d_Association, prop : "Location" | "Ancilla" | "Order" |
    "Blocks" | "Verifications" | "PreparationLocations" | "Correctable" | "MagicPreparationLocations"] := d[prop]
gadgetProperty["ExtendedRectangle", d_Association, "Parts"] := Length /@ d["Parts"]
gadgetProperty["ExtendedRectangle", d_Association, "Locations"] := Length[d["LocationList"]]
gadgetProperty["ExtendedRectangle", d_Association, "LocationCounts"] :=
    KeySort @ Counts[$exRecTypeNames[#["Type"]] & /@ d["LocationList"]]
gadgetProperty["ExtendedRectangle", d_Association, "BadProbabilityBound", p_] := exRecBadBound[d, p]
gadgetProperty["ExtendedRectangle", d_Association, "ThresholdBound"] :=
    Replace[exRecDistanceFailure[d], None :> withFaultTolerance[d, exRecThresholdBound[d]]]
gadgetProperty["ExtendedRectangle", d_Association, "LogicalGate"] := d["LogicalGate"] /. "Tdg" -> SuperDagger["T"]

(* What the measurement of the data in a pi/8 gate decides.  "Readout" gives the positions of
   the n data outcomes among the rectangle's measurements.  The word they form is first
   corrected by the lightest flip that its "Checks" ask for, so that one wrong outcome is
   not a logical error, and its parity on "LogicalZ" is then the outcome of the logical Z;
   "InjectionOutcome" does this for a word.  When it is one, a logical X on the qubits
   "LogicalX" is kept in the frame and the instructions "PhaseGates" act; when it is zero
   neither does.  The word is read after the Pauli frame of the EC gadgets before it. *)
gadgetProperty["ExtendedRectangle", d_Association, "InjectionCorrection"] /; d["Location"] =!= "T" := Missing["NotApplicable"]
gadgetProperty["ExtendedRectangle", d_Association, "InjectionCorrection"] := With[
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
gadgetProperty["ExtendedRectangle", d_Association, "InjectionOutcome", word_] /; d["Location"] =!= "T" := Missing["NotApplicable"]
gadgetProperty["ExtendedRectangle", d_Association, "InjectionOutcome", word : {(0 | 1) ..}] /; Length[word] === d["Code"]["Qubits"] := With[
    {a = d["Code"], fix = gadgetProperty["ExtendedRectangle", d, "InjectionCorrection"]},
    Mod[Total[BitXor[word, cssCorrection[a, "X", Mod[fix["Checks"] . word, 2]]][[fix["LogicalZ"]]]], 2]
]
gadgetProperty["ExtendedRectangle", d_Association, "FaultToleranceCheck"] := exRecFaultTolerance[d]

exRecThresholdBound[d_Association] := boundFixedPoint[badSets[d], postSelected[d]]

(* A rectangle is the exRec without its leading EC gadgets: the unit FT(C) is cut
   into, and so the unit of overhead (sec. 14.7.5). *)
gadgetProperty["ExtendedRectangle", d_Association, "RectangleLocations"] := With[
    {a = d["Code"], n = d["Code"]["Qubits"], leading = If[KeyExistsQ[d["Parts"], "LeadingEC"], If[MemberQ[$circuitTwoQubitOps, d["Location"]], 2, 1], 0]},
    Length[d["LocationList"]] - leading ecGadgetLocations[a, d["Ancilla"], d["Order"]]
]

(* one EC gadget on its own, counted the same way *)
ecGadgetLocations[a_Association, mode_String, order_String] :=
    locationCount[Catenate[steanePieces[a, a["Qubits"], order, mode][[All, 2]]], a["Qubits"] + ancillaWidth[a, mode]]

(* Theorem 14.1 in this circuit: no single location is malignant.  Zero is the
   check that the protocol really is fault tolerant; with the bare encoder it is
   not, and the preparation faults show up here. *)
gadgetProperty["ExtendedRectangle", d_Association, prop : "MalignantSingles" | "MalignantPairs" | "MalignantPairsByType"] /; nonCliffordQ[d] :=
    Missing["NonClifford", "A Pauli frame cannot follow a fault through a pi/8 gate."]
gadgetProperty["ExtendedRectangle", d_Association, "MalignantSingles"] := exRecMalignantCounts[d]["Singles"]
gadgetProperty["ExtendedRectangle", d_Association, "MalignantPairs"] := exRecMalignantCounts[d]["Pairs"]
gadgetProperty["ExtendedRectangle", d_Association, "MalignantPairsByType"] :=
    KeyMap[Map[$exRecTypeNames], exRecMalignantCounts[d]["PairsByType"]]
gadgetProperty["ExtendedRectangle", d_Association, "MalignantProbabilityBound", p_] := withFaultTolerance[d, exRecMalignantBound[d, p]]
gadgetProperty["ExtendedRectangle", d_Association, "MalignantThresholdBound"] := withFaultTolerance[d, malignantThreshold[d]]
