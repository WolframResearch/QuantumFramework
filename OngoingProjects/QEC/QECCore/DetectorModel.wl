(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECDetectorModel]

PackageScope[detectorData]
PackageScope[demExactReport]
PackageScope[codeDetectorModel]
PackageScope[demReach]
PackageScope[ratesValidQ]
PackageScope[ratesFailure]
PackageScope[demCodeFreeQ]
PackageScope[demRestrictBasis]
PackageScope[circuitFaultMechanisms]
PackageScope[idleMechanisms]
PackageScope[circuitMechanisms]
PackageScope[faultEffect]
PackageScope[recordDetectors]
PackageScope[codeExtraction]   (* Measurement.wl *)
PackageScope[$codeExtractions] (* Measurement.wl *)
PackageScope[recordSyndromes]  (* Measurement.wl *)
PackageScope[roundLength]
PackageScope[defaultRounds]
PackageScope[$oneQubitPaulis]
PackageScope[$twoQubitPaulis]


(* ============================================================================ *)
(* The detector error model.                                                    *)
(*                                                                              *)
(* Once the checks are measured by a circuit rather than by fiat, a syndrome bit *)
(* is no longer trustworthy on its own: it can be wrong because the data was hit *)
(* or because the readout lied, and one round cannot tell those apart.  Repeating *)
(* the extraction is the old fix (Gottesman, QECC book sec. 12.2.2); decoding the *)
(* *differences* rather than the syndromes is a newer one, and the two are not     *)
(* the same idea -- see WHOSE FIX THIS IS below before citing the book for it.    *)
(*                                                                              *)
(*     D_1     = S_1                                                             *)
(*     D_r     = S_r xor S_(r-1)          2 <= r <= R                            *)
(*     D_(R+1) = S_final xor S_R                                                 *)
(*                                                                              *)
(* A detector is a parity that is deterministically 0 when nothing goes wrong,   *)
(* so a fired detector is unambiguous evidence of a fault, and a readout error   *)
(* fires two detectors in a row rather than looking like a data error.  The last  *)
(* one closes the experiment against a noiseless final readout: S_final is the    *)
(* syndrome of whatever Pauli is left on the data.                               *)
(*                                                                              *)
(* "Deterministically 0" carries an assumption worth naming: that the data enters *)
(* inside the code space.  D_1 = S_1 is a detector only because a memory          *)
(* experiment prepares a codeword first, and at circuit level no input-error       *)
(* mechanism is emitted at all.  So this models a memory experiment, not an error- *)
(* correction gadget handed a block that already carries errors -- which is the     *)
(* case the book's ECRP and ECCP (sec. 10.2.4) are written for.  Feeding an        *)
(* incoming error would need a mechanism at instruction index 0 and would make     *)
(* the round-1 detectors ambiguous by construction.                               *)
(*                                                                              *)
(* The object built here is the map from individual faults to what they do.      *)
(* Two facts make it small and exact:                                            *)
(*                                                                              *)
(*   - the circuit is Clifford and the noise is Pauli, so a fault is a frame that *)
(*     propagates by conjugation (see Circuit.wl) -- no state simulation;         *)
(*   - that propagation is GF(2)-*linear*, so the effect of a set of faults is    *)
(*     the XOR of their individual effects.                                      *)
(*                                                                              *)
(* So one pass over the elementary faults produces a matrix: rows are faults,     *)
(* columns are detectors followed by logical observables, and every noisy run of  *)
(* the experiment is a GF(2) sum of rows.  That matrix is exactly Stim's detector *)
(* error model, and it is also what a matching decoder consumes, which is why it  *)
(* is the right boundary to stop at: everything downstream -- sampling, decoding,  *)
(* exporting to Stim, handing a graph to PyMatching -- reads this and nothing      *)
(* else.                                                                          *)
(*                                                                              *)
(* WHOSE FIX THIS IS.  The book's answer to an untrustworthy syndrome is repeat   *)
(* and *agree*: measure the whole syndrome, repeat, and trust a run of t+1         *)
(* consecutive identical syndromes, since at least one of them was taken with no    *)
(* faults (sec. 12.2.2, sec. 12.2.3).  Everything outside the winning run is        *)
(* discarded and a single (n-k)-bit syndrome is then looked up.  Differencing        *)
(* consecutive syndromes and decoding the whole spacetime history is a different    *)
(* procedure, from the topological-code literature -- Dennis, Kitaev, Landahl and   *)
(* Preskill, "Topological quantum memory", arXiv:quant-ph/0110143, where repeated   *)
(* noisy measurement becomes a lattice in one more dimension -- and as an explicit  *)
(* object with an error model attached it is Gidney, "Stim: a fast stabilizer       *)
(* circuit simulator", arXiv:2103.02202.                                           *)
(*                                                                              *)
(* The book knows about the strategy and declines to analyse it, sec. 12.2.2: "we  *)
(* might even hope to track changes to the syndrome as new faults occur ...         *)
(* However, it is difficult to analyze such strategies in the completely general    *)
(* case, so I'll stick with the simple rule given above."  So this file computes,   *)
(* exactly, the thing the standard reference sets aside as intractable in general.  *)
(* It also means the ECRP and ECCP proofs of sec. 12.2.3 do not transfer to it:     *)
(* what is exact here is the error rate of a stated protocol, not a fault-tolerance *)
(* guarantee.                                                                      *)
(*                                                                              *)
(* THE FAULT MODEL is a Pauli specialisation of the book's basic model, sec.       *)
(* 10.1.1: faults attach to circuit *locations* (Definition 10.1 -- preparation,    *)
(* gate, wait, measurement), and each faulty location performs the correct action   *)
(* followed by an error (Definition 10.2), with one rate per location type          *)
(* (Definition 10.3 gives p_P, p_G, p_S, p_M; sec. 10.1.1 explicitly anticipates    *)
(* splitting p_G by arity, which is the OneQubit/TwoQubit split here).  Two honest  *)
(* differences from the book.  It "makes no prescription for what happens at        *)
(* faulty locations", so depolarizing is a choice, not the definition -- proofs in  *)
(* that tradition use an adversarial model instead.  And the book counts the        *)
(* identity as an admissible outcome at a faulty location, whereas rate/3 and       *)
(* rate/15 here exclude it, which makes this marginally *less* conservative.        *)
(*                                                                              *)
(* One approximation, and it is the same one Stim makes: the three outcomes of a  *)
(* depolarizing channel are listed as three independent mechanisms rather than    *)
(* one three-way choice.  Sampling draws the true channel, so the simulated       *)
(* numbers are exact; only the probabilities attached to the rows are the         *)
(* independent-mechanism approximation, and the minimum-weight decoder does not   *)
(* read them.                                                                     *)
(* ============================================================================ *)

QECDetectorModel::usage = "QECDetectorModel[code, noise] gives the detector error model of a code under a phenomenological or circuit-level noise model, over the default number of rounds.\nQECDetectorModel[code, noise, r] uses r rounds of syndrome extraction followed by one noiseless readout.\nEach row is an elementary fault, with the detectors it fires and the logical observables it flips.\ndem[\"LogicalErrorRate\"] gives the exact rate of the model's own decoder; dem[\"LogicalErrorRate\", dec] gives that of dec, a QECDecoder, a decoder name, or a table from detector patterns to observable flips.\ndem[prop] gives a property; dem[\"Properties\"] lists them.";

QECDetectorModel::level = "A detector model needs a phenomenological or circuit-level noise model; this one is `1`. Use QECNoiseModel[name[p], \"MeasurementError\" -> q] or QECNoiseModel[\"Circuit\"[p]].";
QECDetectorModel::rounds = "The number of rounds must be a positive integer; got `1`.";
QECDetectorModel::basis = "\"Basis\" -> `1` is not a memory basis; the choices are All, \"X\" and \"Z\".";
QECDetectorModel::basiscss = "A memory in one basis keeps the checks of one Pauli type, which needs a CSS code; this one is not.";
QECDetectorModel::stimbasis = "The Stim writer emits the circuit with both bases; this model keeps only the \"`1`\" basis.";
QECDetectorModel::table = "A decoder table maps detector patterns (0/1 lists of length `1`, or their integers) to observable flips (0/1 lists of length `2`, or their integers).";
QECDetectorModel::othermodel = "The decoder was built for a different detector model.";
QECDetectorModel::extraction = "\"Extraction\" -> `1` is not a known syndrome extraction; the choices are `2`. \"BareAncilla\" is the non-fault-tolerant circuit of Got26 sec. 12.1.1; \"Transversal\" measures each check through a verified cat state instead.";


(* ---- elementary faults ---- *)

$oneQubitPaulis = {{1, 0}, {1, 1}, {0, 1}};

$twoQubitPaulis = DeleteCases[Tuples[{{0, 0}, {1, 0}, {1, 1}, {0, 1}}, 2], {{0, 0}, {0, 0}}];

roundLength[a_Association, rounds_Integer] := Length[codeCircuitInstructions[a, rounds]] / rounds

(* A mechanism is <|"Faults" -> {{index, qubit, {x, z}}, ...}, "Probability" -> p,
   "Location" -> label|>.  Faults are placed *after* the instruction at the given
   index; index 0 is before the circuit starts. *)

circuitMechanisms[instr_List, rates_Association] :=
    Catenate @ MapIndexed[instructionMechanisms[#1, First[#2], rates] &, instr]

(* The ways one instruction, the i-th, can fail, by its kind. *)
instructionMechanisms[{op_, q_, ___}, i_Integer, rates_Association] /; MemberQ[$circuitOneQubitOps, op] := Table[
    <|"Faults" -> {{i, q, p}}, "Probability" -> rates["OneQubit"] / 3, "Location" -> {"OneQubit", i}|>,
    {p, $oneQubitPaulis}
]

instructionMechanisms[{op_, c_, t_, ___}, i_Integer, rates_Association] /; MemberQ[$circuitTwoQubitOps, op] := Table[
    <|"Faults" -> {{i, c, pp[[1]]}, {i, t, pp[[2]]}}, "Probability" -> rates["TwoQubit"] / 15, "Location" -> {"TwoQubit", i}|>,
    {pp, $twoQubitPaulis}
]

(* Placed before the measurement, so it flips the record and is then wiped by the
   next reset: a classical readout error. *)
instructionMechanisms[{op_, q_, ___}, i_Integer, rates_Association] /; MemberQ[$circuitMeasureOps, op] :=
    {<|"Faults" -> {{i - 1, q, {1, 0}}}, "Probability" -> rates["Measurement"], "Location" -> {"Measurement", i}|>}

instructionMechanisms[{"R", q_, ___}, i_Integer, rates_Association] :=
    {<|"Faults" -> {{i, q, {1, 0}}}, "Probability" -> rates["Reset"], "Location" -> {"Reset", i}|>}

instructionMechanisms[_, _Integer, _Association] := {}

(* Phenomenological: the data is hit between rounds and a check result can be wrong,
   but the extraction itself is treated as a black box.  The data faults sit at the
   instruction index just before each round begins.

   The rate q is that of one wrong check result, one independent flip per check and
   round.  A check read through a cat state is the parity of several measurements, and
   flipping one of them flips it; the measurements that verify the cat are part of the
   black box and are never wrong at this level.  The blocks give the number of
   measurements behind each check of a round. *)
phenomenologicalMechanisms[instr_List, a_Association, noise_Association, rounds_Integer] :=
    phenomenologicalMechanisms[instr, a, noise, rounds, ConstantArray[1, Count[instr, {"M", ___}] / rounds]]

phenomenologicalMechanisms[instr_List, a_Association, noise_Association, rounds_Integer, blocks_List] := With[
    {len = Length[instr] / rounds, probs = noise["Probabilities"],
     (* the first measurement of every check, in every round *)
     reads = First /@ TakeList[Flatten[Position[instr, {"M", ___}, {1}, Heads -> False]], Join @@ ConstantArray[blocks, rounds]]},
    Join[
        Flatten[Table[
            <|
                "Faults" -> {{(r - 1) len, qubit, $oneQubitPaulis[[k]]}},
                "Probability" -> probs[[k + 1]],
                "Location" -> {"Data", r, qubit}
            |>,
            {r, rounds}, {qubit, a["Qubits"]}, {k, 3}
        ], 2],
        Table[
            <|
                "Faults" -> {{i - 1, instr[[i, 2]], {1, 0}}},
                "Probability" -> noiseMeasurementError[noise],
                "Location" -> {"Measurement", i}
            |>,
            {i, reads}
        ]
    ]
]

(* Idle: a qubit that no instruction of a time step touches is waiting, and a
   waiting qubit decoheres.  One location per (layer, qubit), the three Paulis as its
   mutually exclusive outcomes, and the fault anchored by circuitIdleAnchor -- after
   the last instruction touching that qubit in an earlier layer, or at index 0 when
   none has run yet.  See the note there for why "the end of the layer" is the wrong
   anchor: the instruction list is not ordered by layer.

   Emitted only when the idle rate is not zero.  With Idle -> 0 (the
   default) this returns {} rather than a list of zero-probability rows, so the
   mechanism list, the detector model and every number downstream are bit-for-bit
   what they were before this existed.  A symbolic rate is never zero structurally,
   so it is always emitted.

   Ancilla idles are emitted too and mostly disappear in codeDetectorModel's filter,
   since a reset wipes them; the ones that survive fall between an ancilla's R and
   its M, act as readout errors, and belong in the model. *)
idleMechanisms[_List, _Integer, rates_Association] /; zeroRateQ[rates["Idle"]] := {}

idleMechanisms[instr_List, nq_Integer, rates_Association] := Catenate[
    Function[slot,
        Table[
            <|
                "Faults" -> {{slot[[1]], slot[[3]], pauli}},
                "Probability" -> rates["Idle"] / 3,
                "Location" -> {"Idle", slot[[2]], slot[[3]]}
            |>,
            {pauli, $oneQubitPaulis}
        ]
    ] /@ circuitIdleSlots[instr, nq]
]

acceptEitherSpelling[circuitMechanisms, phenomenologicalMechanisms, idleMechanisms];

(* The three-argument form is the bare-ancilla circuit, which is what every caller
   meant before an extraction could be chosen. *)
circuitFaultMechanisms[a_Association, noise_Association, rounds_Integer] :=
    circuitFaultMechanisms[a, noise, rounds, codeExtraction[a, rounds, "BareAncilla"]]

circuitFaultMechanisms[a_Association, noise_Association, rounds_Integer, ex_Association] /; noiseLevel[noise] === "Circuit" :=
    With[{instr = ex["Instructions"], rates = noiseCircuitRates[noise]},
        Join[circuitMechanisms[instr, rates], idleMechanisms[instr, ex["Qubits"], rates]]
    ]

circuitFaultMechanisms[a_Association, noise_Association, rounds_Integer, ex_Association] :=
    phenomenologicalMechanisms[ex["Instructions"], a, noise, rounds, ex["BlockSizes"]]


(* ---- what a fault does ---- *)

(* Detector vector of a measurement record: first round bare, later rounds
   differenced, and a final difference against the noiseless readout of whatever
   Pauli survives on the data. *)
recordDetectors[record_List, finalSyndrome_List, m_Integer, rounds_Integer] := With[
    {blocks = Partition[record[[;; rounds m]], m]},
    Join[First[blocks], Flatten[BitXor[Rest[blocks], Most[blocks]]], BitXor[finalSyndrome, Last[blocks]]]
]

(* The residual data Pauli, read through the code's label matrix: the first m bits
   are the syndrome a perfect final round would see, the rest are the logical class,
   i.e. which logical operators the survivor anticommutes with. *)
faultEffect[a_Association, instr_List, nq_Integer, m_Integer, rounds_Integer, faults_List] :=
    faultEffect[a, instr, nq, m, rounds, faults, ConstantArray[1, m]]

(* The block sizes say how many record bits each generator contributes, so that an
   extraction whose readout is several bits per check reduces to a syndrome before
   the detectors are taken.  One bit per block is the identity, which is the
   bare-ancilla case. *)
faultEffect[a_Association, instr_List, nq_Integer, m_Integer, rounds_Integer, faults_List, blocks_List] := With[
    {run = framePropagate[instr, nq, faults]},
    {labels = Mod[Flatten[run["Frame"][[All, ;; a["Qubits"]]]] . Transpose[codeLabelMatrix[a]], 2]},
    {
        recordDetectors[recordSyndromes[run["Record"], blocks, rounds], labels[[;; m]], m, rounds],
        labels[[m + 1 ;;]],
        (* heralds need no differencing: a verification check reads 0 when nothing goes
           wrong, so the raw outcome already is the "something is wrong" bit *)
        run["Heralds"]
    }
]


(* Every mechanism's effect at once: framePropagateBatch carries them all through
   the circuit as the bits of wide integers, and the per-mechanism arithmetic after it
   is the same as faultEffect's.  Same answer, one pass over the circuit instead of
   one per mechanism -- the difference between two minutes and a few seconds for the
   d = 7 surface code over seven rounds. *)
faultEffectsBatch[_Association, _List, _Integer, _Integer, _Integer, {}, _List] := {}

faultEffectsBatch[a_Association, instr_List, nq_Integer, m_Integer, rounds_Integer, faultSets_List, blocks_List] := Replace[
    framePropagateBatch[instr, nq, faultSets],
    run_Association :> With[
        {frame = run["Frame"]},
        {labels = Mod[Join[frame[[1, All, ;; a["Qubits"]]], frame[[2, All, ;; a["Qubits"]]], 2] . Transpose[codeLabelMatrix[a]], 2]},
        MapThread[
            {recordDetectors[recordSyndromes[#1, blocks, rounds], #2[[;; m]], m, rounds], #2[[m + 1 ;;]], #3} &,
            {run["Record"], labels, run["Heralds"]}
        ]
    ]
]


(* ---- assembling the model ---- *)

(* Two kinds of row are dropped.

   Faults that fire no detector and flip no observable: the ones a reset wipes
   before they reach anything.  Keeping them only inflates the subset search a
   decoder has to do.  A fault that fires nothing but *does* flip an observable is
   kept and is the interesting one -- it is an undetectable logical fault, and its
   lowest weight is the circuit-level distance.

   And faults the channel cannot actually produce, i.e. probability zero, exact or decimal:
   bit-flip noise never makes a Y or a Z.  These matter more than they look, because
   the minimum-weight decoder does not read probabilities -- a zero-probability row
   left in the table can claim a detector pattern that a real fault should have had,
   and quietly make the decoder worse than the noise deserves.  A symbolic rate is
   never dropped, since nothing can be concluded about it. *)
codeDetectorModel[a_Association, noise_Association, rounds_Integer] :=
    codeDetectorModel[a, noise, rounds, "BareAncilla"]

codeDetectorModel[a_Association, noise_Association, rounds_Integer, mode_String] :=
    qecMemoKey[codeDetectorModel[a, noise, rounds, mode]] = With[
    {ex = codeExtraction[a, rounds, mode], m = codeStabilizerCount[a]},
    {mechanisms = circuitFaultMechanisms[a, noise, rounds, ex]},
    Replace[
        faultEffectsBatch[a, ex["Instructions"], ex["Qubits"], m, rounds, Lookup[mechanisms, "Faults", {}], ex["BlockSizes"]],
        effects_List :> With[
            {keep = Pick[Range[Length[mechanisms]], MapThread[effectfulQ, {Lookup[mechanisms, "Probability", {}], effects}]]},
            <|
                "DetectorMatrix" -> effects[[keep, 1]],
                "ObservableMatrix" -> effects[[keep, 2]],
                "HeraldMatrix" -> effects[[keep, 3]],
                "Heralds" -> Count[ex["Instructions"], {"MH", ___}],
                (* the default matters when nothing is kept: Lookup reads an empty list
                   as an empty association, not as a list of none *)
                "Probabilities" -> Lookup[mechanisms[[keep]], "Probability", {}],
                "Locations" -> Lookup[mechanisms[[keep]], "Location", {}],
                "Detectors" -> (rounds + 1) m,
                "Observables" -> 2 codeLogicalQubits[a],
                "Rounds" -> rounds,
                "Checks" -> m,
                "Code" -> a,
                "Noise" -> noise,
                "Extraction" -> mode
            |>
        ]
    ]
]

(* A row that only trips a herald is NOT effectless: it discards the shot, which is
   an outcome the rate has to account for.  So the filter looks at all three. *)
effectfulQ[p_, effect_List] := ! zeroRateQ[p] && ! AllTrue[Flatten[effect], # === 0 &]


(* ---- construction ---- *)

(* Default rounds: the code distance.  This is the topological-memory convention
   (Dennis-Kitaev-Landahl-Preskill, arXiv:quant-ph/0110143): with repeated noisy
   measurement the history is a lattice in one more dimension, and taking fewer
   rounds than the distance protects the time direction less than the space ones,
   which quietly caps the whole thing.

   It is deliberately NOT the book's fault-tolerant-error-correction criterion, and
   the two should not be conflated.  Gottesman, QECC book sec. 12.2.2 asks instead
   for a run of t+1 *consecutive agreeing* syndrome measurements, proves (t+1)^2
   repetitions sufficient to find one, and explicitly rejects the count d = 2t+1
   with a majority vote -- "since there are 2^(n-k) possible values of the syndrome,
   it is not enough to repeat 2t+1 times and take the majority ... There might not
   be a majority."  That criterion buys the ECRP and ECCP; this default buys a
   memory experiment whose time and space directions are equally protected.  Two
   different questions, and "Rounds" is there to ask either. *)
defaultRounds[a_Association] := Replace[codeDistance[a], {d_Integer ? Positive :> d, _ -> 1}]

Options[QECDetectorModel] = {"Extraction" -> "BareAncilla", "Basis" -> All};

(* A model is checked again whenever it is evaluated, so one whose rates were made
   impossible by substitution, as dem /. p -> 2, is refused with the reason its noise
   gives.  The noise record is what is checked, not the rows: outcomes that do nothing
   are not among the rows, yet they count towards what a location can add up to. *)
QECDetectorModel[a_Association] /; ! ratesValidQ[a] := ratesFailure[a]

(* The rates of any record that carries a noise model ("Noise") or the one rate of a
   circuit read from Stim ("Rate"): whether they are possible, and the refusal when
   they are not. *)
ratesValidQ[a_Association] :=
    (! AssociationQ[Lookup[a, "Noise"]] || noiseValidQ[a["Noise"]]) && probabilityQ[Lookup[a, "Rate", 0]]

ratesFailure[a_Association] := If[probabilityQ[Lookup[a, "Rate", 0]],
    QECNoiseModel[a["Noise"]],
    qecMessageFailure[QECStimDetectorModel::rate, a["Rate"]]
]

(* A noise model that failed, as one made invalid by substitution, has said why;
   the failure is passed on. *)
QECDetectorModel[_QECCode, f_ ? FailureQ, ___] := f

QECDetectorModel[QECCode[a_Association], noise_QECNoiseModel, opts : OptionsPattern[]] :=
    QECDetectorModel[QECCode[a], noise, defaultRounds[a], opts]

QECDetectorModel[QECCode[a_Association], QECNoiseModel[noise_Association], rounds_,
    opts : OptionsPattern[]] := With[{mode = OptionValue["Extraction"], basis = OptionValue["Basis"]},
    Which[
        ! (IntegerQ[rounds] && rounds > 0),
            qecMessageFailure[QECDetectorModel::rounds, rounds],
        noiseLevel[noise] === "CodeCapacity",
            qecMessageFailure[QECDetectorModel::level, "code-capacity"],
        ! MemberQ[$codeExtractions, mode],
            qecMessageFailure[QECDetectorModel::extraction, mode, $codeExtractions],
        ! MemberQ[{All, "X", "Z"}, basis],
            qecMessageFailure[QECDetectorModel::basis, basis],
        True,
            Replace[demRestrictBasis[codeDetectorModel[a, noise, rounds, mode], basis],
                m_Association :> QECDetectorModel[m]]
    ]
]


(* ---- a memory in one basis ---- *)

(* A memory experiment is usually run in one basis: prepare |0_L>, measure Zbar at the
   end, and decode the Z checks only (or the same with X).  On a CSS code that is a
   marginal of the full model, and an exact one: keep the Zbar observables and the
   detectors of the Z checks, project every row onto them, drop the rows left empty.
   The rate it gives is that of a decoder that reads one basis -- a Y fault's X part is
   decoded without the hint its Z part leaves on the other checks, which is also what
   matching on a split graph does.

   It halves the bits the exact route has to cover, and that is what puts the exact
   rate of d = 5 within reach: 2 x 24 + 2 = 50 bits for one round in both bases, but
   24 + 1 = 25 in one. *)
demRestrictBasis[a_Association, All] := a

demRestrictBasis[a_Association, basis : "X" | "Z"] := qecMemoKey[demRestrictBasis[a, basis]] = If[
    codeCSSQ[a["Code"]],
    restrictedModel[a, basis],
    qecMessageFailure[QECDetectorModel::basiscss]
]

restrictedModel[a_Association, basis_String] := With[
    {n = a["Code"]["Qubits"], m = a["Checks"], k = a["Observables"] / 2},
    (* the checks of the kept type: an X-type check has no Z part *)
    {keep = Flatten[Position[Total[#[[n + 1 ;; 2 n]]] === 0 & /@ a["Code"]["CheckMatrix"], basis === "X"]],
     obs = If[basis === "X", Range[k], Range[k + 1, 2 k]]},
    {dets = Flatten[Table[b m + keep, {b, 0, a["Rounds"]}]]},
    {dm = matrixColumns[a["DetectorMatrix"], dets], om = matrixColumns[a["ObservableMatrix"], obs], hm = a["HeraldMatrix"]},
    {rows = Select[Range[Length[dm]], MemberQ[dm[[#]], 1] || MemberQ[om[[#]], 1] || MemberQ[hm[[#]], 1] &]},
    Join[a, <|
        "DetectorMatrix" -> dm[[rows]],
        "ObservableMatrix" -> om[[rows]],
        "HeraldMatrix" -> hm[[rows]],
        "Probabilities" -> a["Probabilities"][[rows]],
        "Locations" -> a["Locations"][[rows]],
        "Detectors" -> Length[dets],
        "Observables" -> k,
        "Basis" -> basis
    |>]
]

matrixColumns[{}, _] := {}
matrixColumns[mat_List, cols_List] := mat[[All, cols]]


(* ---- properties ---- *)

$detectorProperties = {
    "DetectorMatrix", "ObservableMatrix", "HeraldMatrix", "Probabilities", "Locations",
    "Detectors", "Observables", "Heralds", "Rounds", "Checks", "Faults", "Code", "Noise",
    "LocationCounts", "UndetectableFaults", "DetectorRates", "ObservableRates",
    "HeraldRates", "PostSelectedQ", "Extraction", "Basis",
    "LogicalErrorRate", "Acceptance", "Failure", "Stim", "Properties"
};

(* How often each detector fires, exactly.  A detector fires when an odd number of
   the mechanisms touching it fire.  In closed form, one factor per independent location:

       P(odd) = (1 - prod_locations (1 - 2 sum_(i in location, i touches d) p_i)) / 2

   the inner sum being over the mutually exclusive outcomes of that one location.
   Exact, symbolic if the rates are, and the natural quantity to check an external
   simulator against: it is basis-free and every detector is a separate test.

   For numbers the even and odd probabilities are carried from location to location
   instead, by sums of products of probabilities.  Nothing is subtracted from one at the
   end, so a very small rate keeps all its digits. *)
oddParityRate[a_Association, column_List] := With[
    {rates = Function[rows, Total[a["Probabilities"][[Select[rows, column[[#]] === 1 &]]]]] /@ demGroups[a]},
    If[ VectorQ[rates, NumericQ],
        Last @ Fold[Function[{parity, s}, {First[parity] (1 - s) + Last[parity] s, First[parity] s + Last[parity] (1 - s)}], {1, 0}, rates],
        (1 - Times @@ (1 - 2 rates)) / 2
    ]
]

(* One parity rate per column; a model with no rows has every rate zero. *)
parityRates[_Association, {}, count_Integer] := ConstantArray[0, count]
parityRates[a_Association, mat_List, count_Integer] := Table[oddParityRate[a, mat[[All, k]]], {k, count}]

detectorFiringRates[a_Association] := parityRates[a, a["DetectorMatrix"], a["Detectors"]]
heraldFiringRates[a_Association] := parityRates[a, a["HeraldMatrix"], a["Heralds"]]
observableFlipRates[a_Association] := parityRates[a, a["ObservableMatrix"], a["Observables"]]


detectorData[QECDetectorModel[a_Association]] := a

QECDetectorModel[_Association]["Properties"] := $detectorProperties

QECDetectorModel[a_Association][prop : ("DetectorMatrix" | "ObservableMatrix" |
    "HeraldMatrix" | "Probabilities" | "Locations" | "Detectors" | "Observables" |
    "Heralds" | "Rounds" | "Checks")] := a[prop]

(* Whether any of the circuit's measurements is a herald, i.e. whether a rate computed
   from this model is conditional on acceptance. *)
QECDetectorModel[a_Association]["PostSelectedQ"] := a["Heralds"] > 0
QECDetectorModel[a_Association]["Extraction"] := Lookup[a, "Extraction", "BareAncilla"]
QECDetectorModel[a_Association]["Basis"] := Lookup[a, "Basis", All]

QECDetectorModel[a_Association]["Faults"] := Length[a["Probabilities"]]
(* a model read from a circuit has no code and no noise model of its own *)
QECDetectorModel[a_Association]["Code"] := Replace[Lookup[a, "Code", Missing["NotApplicable"]], c_Association :> QECCode[c]]
QECDetectorModel[a_Association]["Noise"] := Replace[Lookup[a, "Noise", Missing["NotApplicable"]], n_Association :> QECNoiseModel[n]]
QECDetectorModel[a_Association]["LocationCounts"] := Counts[First /@ a["Locations"]]
QECDetectorModel[a_Association]["DetectorRates"] := detectorFiringRates[a]
QECDetectorModel[a_Association]["ObservableRates"] := observableFlipRates[a]
QECDetectorModel[a_Association]["HeraldRates"] := heraldFiringRates[a]

(* The rate this model implies, with its decoder at the code's default reach -- the
   same number QECLogicalErrorRate[code, noise] gives at this level, and here the
   natural home of the post-selected report: the acceptance is a property of the
   heralds, which are a property of the model.  Exact; a sample count estimates it. *)
demReach[a_Association] := demReach[a, Automatic]
demReach[a_Association, Automatic] /; ! KeyExistsQ[a, "Code"] := 1
demReach[a_Association, spec_] := decoderReachFor[Lookup[a, "Code", <||>], spec]

(* A model read from a circuit (QECStimDetectorModel) has no code, so there is no
   guaranteed weight to stop a minimum-weight table at.  Its own decoder is maximum
   likelihood instead, chosen where the largest physical error rate is
   $QECDecoderProbeRate when the rates are symbolic and at the rates themselves when
   they are numbers. *)
demCodeFreeQ[a_Association] := ! KeyExistsQ[a, "Code"]

demExactReport[a_Association ? demCodeFreeQ] := demDecoderReport[a, "MaximumLikelihood"]

(* Remembered only when the table reaches the full default weight: a rate computed
   from a table the subset limit cut short must not outlive the limit. *)
demExactReport[a_Association] := If[
    demAffordableWeight[a, demReach[a]] === demReach[a],
    qecMemoKey[demExactReport[a]] = rateReport[demExactFailure[a, demReach[a]], None],
    rateReport[demExactFailure[a, demReach[a]], None]
]

demSampledReport[a_Association ? demCodeFreeQ, _Integer] /; ! VectorQ[a["Probabilities"], NumericQ] :=
    qecMessageFailure[QECLogicalErrorRate::symbolicshots]

demSampledReport[a_Association ? demCodeFreeQ, count_Integer] := Replace[
    demMaximumLikelihoodTable[a, Automatic],
    table : Except[_ ? FailureQ] :> rateReport[demSampledFailure[a, count, 1, table], count]
]

demSampledReport[a_Association, _Integer] /; noiseSymbolicQ[a["Noise"]] :=
    qecMessageFailure[QECLogicalErrorRate::symbolicshots]

demSampledReport[a_Association, count_Integer] := rateReport[demSampledFailure[a, count, demReach[a]], count]

(* For the maximum-likelihood decoder the report also counts the syndromes whose two
   best classes differ by less than machine arithmetic can resolve ("NearTies"). *)
demDecoderReport[a_Association ? demCodeFreeQ, Automatic] := demExactReport[a]
demDecoderReport[a_Association, dec_] := With[{table = demTableFor[a, dec]},
    If[ FailureQ[table],
        table,
        With[{r = rateReport[demExactFailure[a, demReach[a], table], None]}, If[! AssociationQ[r], r, Join[r,
            Replace[dec, {
                "MaximumLikelihood" :> <|"NearTies" -> demMaximumLikelihoodData[a, Automatic]["NearTies"]|>,
                {"MaximumLikelihood", ref_} :> <|"NearTies" -> demMaximumLikelihoodData[a, ref]["NearTies"]|>,
                _ -> <||>
            }]
        ]]]
    ]
]

demReportPart[r_Association, key_String] := r[key]
demReportPart[r_, _] := r

(* A model with no observable has no logical readout to get wrong; its acceptance is still
   the probability that every herald is quiet. *)
demAcceptance[a_Association] /; Lookup[a, "Heralds", 0] === 0 := 1
demAcceptance[a_Association] := With[{none = ConstantArray[{}, Length[a["Probabilities"]]]},
    demReportPart[
        demExactFailure[Join[a, <|"DetectorMatrix" -> none, "Detectors" -> 0, "ObservableMatrix" -> none, "Observables" -> 0|>], 1, <|0 -> 0|>],
        "Acceptance"]
]
QECDetectorModel::nological = "The detector model has no logical observable, so it has no logical error rate. \"Acceptance\" is still defined.";

QECDetectorModel[a_Association]["LogicalErrorRate" | "Failure", ___] /; a["Observables"] === 0 :=
    qecMessageFailure[QECDetectorModel::nological]

QECDetectorModel[a_Association]["LogicalErrorRate"] := demReportPart[demExactReport[a], "Rate"]
QECDetectorModel[a_Association]["LogicalErrorRate", All] := demExactReport[a]
QECDetectorModel[a_Association]["LogicalErrorRate", count_Integer ? Positive] :=
    demReportPart[demSampledReport[a, count], "Rate"]
QECDetectorModel[a_Association]["LogicalErrorRate", count_Integer ? Positive, All] := demSampledReport[a, count]
(* The rate of any decoder on this model: a QECDecoder, a decoder name as the rate's
   "Decoder" option takes it, or a table from detector patterns to observable flips.
   A pattern the table leaves out is undecodable and counts as a failure. *)
QECDetectorModel[a_Association]["LogicalErrorRate", dec : Except[_Integer | All]] :=
    demReportPart[demDecoderReport[a, dec], "Rate"]
QECDetectorModel[a_Association]["LogicalErrorRate", dec : Except[_Integer | All], All] := demDecoderReport[a, dec]
QECDetectorModel[a_Association]["Acceptance"] := demAcceptance[a]
QECDetectorModel[a_Association]["Failure"] := demReportPart[demExactReport[a], "Failure"]

(* Faults that no detector can see.  Their existence is not a bug: they are the
   circuit-level analogue of a logical operator, and how many faults it takes to
   build one is the circuit-level distance. *)
QECDetectorModel[a_Association]["UndetectableFaults"] :=
    Pick[a["Locations"], AllTrue[#, # === 0 &] & /@ a["DetectorMatrix"]]



(* ---- formatting ---- *)

QECDetectorModel /: MakeBoxes[obj : QECDetectorModel[a_Association] /; KeyExistsQ[a, "DetectorMatrix"], form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECDetectorModel,
        obj,
        ArrayPlot[If[a["DetectorMatrix"] === {}, {{0}}, a["DetectorMatrix"]],
            ColorRules -> {0 -> White, 1 -> RGBColor[0.15, 0.5, 0.65]},
            ImageSize -> {Automatic, 34}, Frame -> False],
        {
            BoxForm`SummaryItem[{"Faults: ", Length[a["Probabilities"]]}],
            BoxForm`SummaryItem[{"Detectors: ", a["Detectors"]}],
            BoxForm`SummaryItem[{"Rounds: ", Lookup[a, "Rounds", "-"]}]
        },
        {
            BoxForm`SummaryItem[{"Level: ", noiseLevel[Lookup[a, "Noise", <|"Level" -> "Circuit"|>]]}],
            BoxForm`SummaryItem[{"Observables: ", a["Observables"]}],
            BoxForm`SummaryItem[{"Locations: ", Counts[First /@ a["Locations"]]}]
        },
        form,
        "Interpretable" -> False
    ]
