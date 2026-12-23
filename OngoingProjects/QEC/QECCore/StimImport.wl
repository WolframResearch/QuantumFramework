(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECStimDetectorModel]

PackageScope[stimParse]
PackageScope[stimMechanisms]
PackageScope[stimEffects]
PackageScope[stimModel]
PackageScope[demJointLaw]
PackageScope[stimExactMarker]


(* ============================================================================ *)
(* Reading a Stim circuit.                                                      *)
(*                                                                              *)
(* The circuits this package builds itself are not the ones experiments run.   *)
(* This reads a circuit written in Stim's text format, as Stim's own generators *)
(* produce it, and builds the detector model of that circuit exactly.           *)
(*                                                                              *)
(* The detectors and the observables are the circuit's own: each DETECTOR and   *)
(* OBSERVABLE_INCLUDE names a parity of measurement records, and those parities *)
(* are taken as they stand, in the order the circuit declares them.  Nothing is  *)
(* rebuilt from a code.                                                          *)
(*                                                                              *)
(* Faults are propagated by the same backward sensitivity table as every other  *)
(* circuit of the package (frameSensitivities in Circuit.wl): every record bit  *)
(* is a linear function of a Pauli frame, so a fault flips a fixed set of        *)
(* records, and a detector or observable is the parity of its records.           *)
(*                                                                              *)
(* Noise.  Every noise argument in the file has to equal one marker rate, which  *)
(* is replaced by a symbol (or any value), so that every result is a function of *)
(* that one rate.  Each channel on each target (or target pair) is one location, *)
(* and its outcomes are mutually exclusive:                                      *)
(*                                                                              *)
(*     DEPOLARIZE1(p) q      X, Y, Z on q, each p/3                               *)
(*     DEPOLARIZE2(p) a b    the 15 non-identity Paulis on a, b, each p/15        *)
(*     X_ERROR(p) q          X on q, p                                            *)
(*                                                                              *)
(* which is exactly the channel Stim's documentation defines for each.  A fault  *)
(* sits after the last instruction before the noise line.                       *)
(*                                                                              *)
(* Only the instructions of Stim's generated surface-code memories are read:     *)
(* QUBIT_COORDS, SHIFT_COORDS, TICK, R, H, CX, M, MR, REPEAT, DETECTOR,          *)
(* OBSERVABLE_INCLUDE, DEPOLARIZE1, DEPOLARIZE2, X_ERROR.  Anything else, and any *)
(* form of these the reader does not take (an inverted target, a measurement    *)
(* with its own flip rate, a classically controlled gate), is refused with a     *)
(* message naming the instruction and its line.  Stim counts qubits from 0, the  *)
(* package from 1, so Stim qubit q is qubit q + 1 here.                          *)
(* ============================================================================ *)

QECStimDetectorModel::usage = "QECStimDetectorModel[stim, marker -> p] reads a circuit in Stim's text format and gives the detector error model of that circuit, with every noise argument equal to marker replaced by p.\nQECStimDetectorModel[File[path], marker -> p] reads the circuit from a file.\nThe detectors and observables are the circuit's own DETECTOR and OBSERVABLE_INCLUDE parities, in the order the circuit declares them.\nThe model has no code, so its own decoder, the one dem[\"LogicalErrorRate\"] scores, is maximum likelihood chosen at $QECDecoderProbeRate. For matching, each outcome is split into its X part and its Z part, whose responses the model keeps.";

QECStimDetectorModel::unsupported = "`1` on line `2` is not supported. This reader takes QUBIT_COORDS, SHIFT_COORDS, TICK, R, H, CX, M, MR, REPEAT, DETECTOR, OBSERVABLE_INCLUDE, DEPOLARIZE1, DEPOLARIZE2 and X_ERROR.";
QECStimDetectorModel::form = "`1` on line `2` is written in a form this reader does not take: `3`.";
QECStimDetectorModel::marker = "The noise argument `1` of `2` on line `3` is not the marker rate `4`. Every noise argument has to equal the marker.";
QECStimDetectorModel::syntax = "Line `1` cannot be read: `2`.";
QECStimDetectorModel::record = "`1` on line `2` refers to a measurement before the first one.";
QECStimDetectorModel::spec = "The second argument must be a rule marker -> rate, with marker a probability between 0 and 1; got `1`.";
QECStimDetectorModel::rate = "The noise rate `1` is not a probability between 0 and 1.";
QECStimDetectorModel::random = "`1` is random even without noise: it compares measurement records whose parity the circuit does not fix, so there is no value for a fault to flip.";
QECStimDetectorModel::file = "There is no file `1`.";


(* ---- the text, line by line ---- *)

(* One line as {line, name, argument strings, target strings}, or a REPEAT opening
   {line, "REPEAT", count}, or a closing brace {line, "}"}.  Comments and blank lines
   give Nothing. *)
stimLine[{n_Integer, raw_String}] := With[{s = StringTrim[StringReplace[raw, "#" ~~ ___ -> ""]]},
    Which[
        s === "", Nothing,
        s === "}", {n, "}"},
        StringMatchQ[s, RegularExpression["(?i)REPEAT\\s+\\d+\\s*\\{"]],
            {n, "REPEAT", FromDigits[First[StringCases[s, RegularExpression["\\d+"]]]]},
        StringMatchQ[s, RegularExpression["(?i)REPEAT(\\W.*)?"]],
            Throw[qecMessageFailure[QECStimDetectorModel::syntax, n, "a REPEAT needs a count and an opening brace"], stimTag],
        StringEndsQ[s, "{"],
            Throw[qecMessageFailure[QECStimDetectorModel::syntax, n, "a block opened by something other than REPEAT count"], stimTag],
        StringMatchQ[s, RegularExpression["[A-Za-z_][A-Za-z0-9_]*(\\([^)]*\\))?(\\s+.*)?"]],
            First @ StringCases[s,
                RegularExpression["^([A-Za-z_][A-Za-z0-9_]*)(\\(([^)]*)\\))?\\s*(.*)$"] :>
                    {n, ToUpperCase["$1"], If["$2" === "", {}, StringTrim /@ StringSplit["$3", ",", All]], StringSplit["$4"]}
            ],
        True, Throw[qecMessageFailure[QECStimDetectorModel::syntax, n, s], stimTag]
    ]
]

(* Lines into a tree: a REPEAT block becomes {line, "BLOCK", count, body}. *)
stimTree[lines_List] := Module[{stack = {{}}, opens = {}},
    Scan[
        Function[l, Switch[l[[2]],
            "REPEAT", If[ l[[3]] < 1,
                Throw[qecMessageFailure[QECStimDetectorModel::form, "REPEAT", l[[1]], "a repeat count below 1"], stimTag],
                AppendTo[stack, {}]; AppendTo[opens, l]
            ],
            "}", If[ opens === {},
                Throw[qecMessageFailure[QECStimDetectorModel::syntax, l[[1]], "a closing brace with no REPEAT"], stimTag],
                With[{body = Last[stack], open = Last[opens]},
                    stack = Most[stack]; opens = Most[opens];
                    stack[[-1]] = Append[stack[[-1]], {open[[1]], "BLOCK", open[[3]], body}]
                ]
            ],
            _, stack[[-1]] = Append[stack[[-1]], l]
        ]],
        lines
    ];
    If[ opens =!= {},
        Throw[qecMessageFailure[QECStimDetectorModel::syntax, opens[[-1, 1]], "a REPEAT block that is never closed"], stimTag]
    ];
    First[stack]
]

(* The tree with every REPEAT body written out as many times as it runs. *)
stimUnroll[tree_List] := Catenate @ Replace[tree, {
    {_, "BLOCK", k_, body_} :> Catenate[ConstantArray[stimUnroll[body], k]],
    l_ :> {l}
}, {1}]


(* ---- exact numbers from the text ---- *)

(* A decimal as Stim writes it (0.003, 1e-05, 3) as the exact rational it denotes. *)
stimNumber[s_String] := Replace[
    StringCases[s, RegularExpression["^([-+]?)(\\d*)(?:\\.(\\d*))?(?:[eE]([-+]?\\d+))?$"] :> {"$1", "$2", "$3", "$4"}],
    {
        {{sign_, int_, frac_, ex_}} /; int <> frac =!= "" :>
            If[sign === "-", -1, 1] FromDigits[int <> frac] 10^(If[ex === "", 0, ToExpression[ex]] - StringLength[frac]),
        _ -> $Failed
    }
]

stimTarget[s_String] /; StringMatchQ[s, DigitCharacter ..] := FromDigits[s] + 1
stimTarget[_String] := $Failed

stimRecord[s_String] := Replace[
    StringCases[s, RegularExpression["^rec\\[-([1-9]\\d*)\\]$"] :> FromDigits["$1"]],
    {{k_} :> k, _ -> $Failed}
]


(* ---- the whole circuit ---- *)

(* <|"Instructions" -> the package's instruction list,
     "Noise" -> {{anchor, channel, qubits, line}, ...},
     "Detectors" -> record numbers of each detector, "Observables" -> likewise,
     "DetectorCoordinates", "Qubits", "Records"|>
   or a Failure that names the line at fault. *)
stimParse[File[path_]] /; ! FileExistsQ[path] := qecMessageFailure[QECStimDetectorModel::file, path]
stimParse[File[path_]] := stimParse[ReadString[path]]

stimParse[text_String] := Catch[
    stimParseLines[stimUnroll[stimTree[stimLine /@ MapIndexed[{First[#2], #1} &, StringSplit[text, "\n", All]]]]],
    stimTag
]

stimParseLines[lines_List] := Module[
    {instr = {}, noise = {}, dets = {}, detectorLines = {}, coords = {}, obs = <||>, shift = {}, records = 0,
     targets, need, coordinates, bare},
    (* the targets of a line as package qubits, refused if any is not a plain qubit *)
    targets[{n_, name_, _, ts_}] := With[{q = stimTarget /@ ts},
        If[ MemberQ[q, $Failed],
            Throw[qecMessageFailure[QECStimDetectorModel::form, name, n, "target " <> First[Pick[ts, q, $Failed]]], stimTag],
            q
        ]
    ];
    (* a gate or measurement carries no argument *)
    (* coordinates are numbers *)
    coordinates[{n_, name_, args_, _}] := With[{c = stimNumber /@ args},
        If[ MemberQ[c, $Failed],
            Throw[qecMessageFailure[QECStimDetectorModel::form, name, n, "an argument that is not a number: " <> First[Pick[args, c, $Failed]]], stimTag],
            c
        ]
    ];
    (* TICK and SHIFT_COORDS take no targets *)
    bare[{n_, name_, _, ts_}] := If[ ts =!= {},
        Throw[qecMessageFailure[QECStimDetectorModel::form, name, n, "targets"], stimTag]
    ];
    need[{n_, name_, args_, _}] := If[ args =!= {},
        Throw[qecMessageFailure[QECStimDetectorModel::form, name, n, "an argument (" <> StringRiffle[args, ", "] <> ")"], stimTag]
    ];
    Scan[
        Function[l, With[{n = l[[1]], name = l[[2]]}, Switch[name,
            "QUBIT_COORDS", (coordinates[l]; targets[l]),
            "TICK", (need[l]; bare[l]),
            "SHIFT_COORDS", (bare[l]; With[{c = coordinates[l], k = Max[Length[shift], Length[l[[3]]]]},
                shift = PadRight[shift, k] + PadRight[c, k]
            ]),
            "R", (need[l]; instr = Join[instr, {"R", #} & /@ targets[l]]),
            "H", (need[l]; instr = Join[instr, {"H", #} & /@ targets[l]]),
            "CX", (need[l]; With[{q = targets[l]},
                If[ OddQ[Length[q]],
                    Throw[qecMessageFailure[QECStimDetectorModel::form, name, n, "an odd number of targets"], stimTag]
                ];
                stimDistinctPairs[q, name, n];
                instr = Join[instr, {"CNOT", #[[1]], #[[2]]} & /@ Partition[q, 2]]
            ]),
            "M", (need[l]; With[{q = targets[l]}, instr = Join[instr, {"M", #} & /@ q]; records += Length[q]]),
            "MR", (need[l]; With[{q = targets[l]}, instr = Join[instr, Catenate[{{"M", #}, {"R", #}} & /@ q]]; records += Length[q]]),
            "DEPOLARIZE1" | "X_ERROR", noise = Join[noise, {Length[instr], name, {#}, n, l[[3]]} & /@ targets[l]],
            "DEPOLARIZE2", With[{q = targets[l]},
                If[ OddQ[Length[q]],
                    Throw[qecMessageFailure[QECStimDetectorModel::form, name, n, "an odd number of targets"], stimTag]
                ];
                stimDistinctPairs[q, name, n];
                noise = Join[noise, {Length[instr], name, #, n, l[[3]]} & /@ Partition[q, 2]]
            ],
            "DETECTOR", (
                AppendTo[dets, stimRecords[l, records]];
                AppendTo[detectorLines, n];
                AppendTo[coords, With[{c = coordinates[l]}, c + PadRight[shift, Length[c]]]]
            ),
            "OBSERVABLE_INCLUDE", With[{k = Replace[l[[3]], {{a_} :> stimNumber[a], _ -> $Failed}]},
                If[ ! (IntegerQ[k] && k >= 0),
                    Throw[qecMessageFailure[QECStimDetectorModel::form, name, n, "an observable index that is not one non-negative integer"], stimTag]
                ];
                obs[k] = Join[Lookup[obs, k, {}], stimRecords[l, records]]
            ],
            _, Throw[qecMessageFailure[QECStimDetectorModel::unsupported, name, n], stimTag]
        ]]],
        lines
    ];
    stimFixedParities[<|
        "Instructions" -> instr,
        "Noise" -> noise,
        "Detectors" -> dets,
        "Observables" -> Table[Lookup[obs, k, {}], {k, 0, Max[-1, Keys[obs]]}],
        "DetectorCoordinates" -> coords,
        "Qubits" -> Max[1, Cases[instr, _Integer, {2}], Flatten[noise[[All, 3]]]],
        "Records" -> records
    |>, detectorLines]
]

(* A detector or observable has to have one definite value when nothing goes wrong;
   only then does "this fault flips it" describe the circuit.  A qubit that starts in,
   is reset to, or has just been measured in a Z eigenstate is unchanged by a Z there.
   Reading the parity as a Pauli carried backwards through the circuit, it has a
   definite value exactly when it commutes with every one of those Zs, that is when
   none of them flips it.  A Z that does flip it shows the parity is a coin toss. *)
stimFixedParities[parsed_Association, detectorLines_List] := With[
    {eff = stimEffects[parsed, <|"Faults" -> {#}|> & /@ Join[
        {0, #, {0, 1}} & /@ Range[parsed["Qubits"]],
        MapIndexed[If[MatchQ[#1, {"R" | "M", _}], {First[#2], #1[[2]], {0, 1}}, Nothing] &, parsed["Instructions"]]
    ]]},
    {random = Function[m, Flatten[Position[Total[m], _ ? Positive, {1}, Heads -> False]]] /@ eff},
    Which[
        random[[1]] =!= {},
            Throw[qecMessageFailure[QECStimDetectorModel::random, "The detector on line " <> ToString[detectorLines[[random[[1, 1]]]]]], stimTag],
        random[[2]] =!= {},
            Throw[qecMessageFailure[QECStimDetectorModel::random, "Observable " <> ToString[random[[2, 1]] - 1]], stimTag],
        True, parsed
    ]
]

(* A two-qubit instruction acts on pairs of different qubits. *)
stimDistinctPairs[q_List, name_String, n_Integer] := If[ MemberQ[Partition[q, 2], {a_, a_}],
    Throw[qecMessageFailure[QECStimDetectorModel::form, name, n, "a pair with the same qubit twice"], stimTag]
]

(* The record numbers (1 = first measurement) a DETECTOR or OBSERVABLE_INCLUDE names. *)
stimRecords[{n_, name_, _, ts_}, records_Integer] := With[{k = stimRecord /@ ts},
    Which[
        MemberQ[k, $Failed],
            Throw[qecMessageFailure[QECStimDetectorModel::form, name, n, "target " <> First[Pick[ts, k, $Failed]]], stimTag],
        k =!= {} && Max[k] > records,
            Throw[qecMessageFailure[QECStimDetectorModel::record, name, n], stimTag],
        True, records + 1 - k
    ]
]


(* ---- noise ---- *)

$stimPauliLetters = <|{0, 0} -> "I", {1, 0} -> "X", {1, 1} -> "Y", {0, 1} -> "Z"|>;

(* Every mutually exclusive outcome of every location, with the marker replaced:
   <|"Faults", "Probability", "Location" -> {channel, location number}, "Pauli", "Line"|>.
   A noise argument other than the marker is refused, and so is a rate that is a
   number but not a probability. *)
stimMechanisms[_Association, _ -> rate_] /; ! probabilityQ[rate] := qecMessageFailure[QECStimDetectorModel::rate, rate]
stimMechanisms[parsed_Association, marker_ -> rate_] := Catch[
    Catenate @ MapIndexed[stimLocation[#1, First[#2], marker, rate] &, parsed["Noise"]],
    stimTag
]

stimLocation[{anchor_, channel_, qs_, n_, args_}, k_Integer, marker_, rate_] := (
    If[ Length[args] =!= 1 || stimNumber[First[args]] =!= marker,
        Throw[qecMessageFailure[QECStimDetectorModel::marker, StringRiffle[args, ", "], channel, n, marker], stimTag]
    ];
    Function[{pauli, pr},
        <|
            "Faults" -> MapThread[{anchor, #1, #2} &, {qs, pauli}],
            "Probability" -> pr,
            "Location" -> {channel, k},
            "Pauli" -> StringJoin[$stimPauliLetters /@ pauli],
            "Qubits" -> qs - 1,
            "Line" -> n
        |>
    ] @@@ Switch[channel,
        "X_ERROR", {{{{1, 0}}, rate}},
        "DEPOLARIZE1", {{#}, rate / 3} & /@ $oneQubitPaulis,
        "DEPOLARIZE2", {#, rate / 15} & /@ $twoQubitPaulis
    ]
)


(* ---- what each outcome does ---- *)

(* {detector rows, observable rows}: the records every outcome flips, read through the
   circuit's own detector and observable parities. *)
stimEffects[parsed_Association, mechanisms_List] := With[
    {run = framePropagateBatch[parsed["Instructions"], parsed["Qubits"], Lookup[mechanisms, "Faults", {}]],
     parities = Function[{record, sets}, Table[Mod[Total[row[[s]]], 2], {row, record}, {s, sets}]]},
    (* a record named twice in one parity cancels, which Total then Mod keeps *)
    {
        parities[run["Record"], parsed["Detectors"]],
        parities[run["Record"], parsed["Observables"]]
    }
]


(* ---- the model ---- *)

(* The detector model, with the same keys as codeDetectorModel's, so that the exact
   routines of Memory.wl and Transform.wl take it as they take any other.  Outcomes
   that fire nothing and flip nothing are dropped, as there: they are part of the
   "nothing happened" weight of their location. *)
stimModel[parsed_Association, spec_Rule] := Replace[
    stimMechanisms[parsed, spec],
    mechanisms_List :> With[
        {eff = stimEffects[parsed, mechanisms],
         (* the responses of each outcome's X part alone and of its Z part alone *)
         parts = stimEffects[parsed, MapAt[{#[[1]], #[[2]], #[[3]] {1, 0}} &, #, {"Faults", All}] & /@ mechanisms],
         zparts = stimEffects[parsed, MapAt[{#[[1]], #[[2]], #[[3]] {0, 1}} &, #, {"Faults", All}] & /@ mechanisms]},
        {keep = Pick[Range[Length[mechanisms]], MapThread[
            ! zeroRateQ[#1] && (MemberQ[#2, 1] || MemberQ[#3, 1]) &,
            {Lookup[mechanisms, "Probability", {}], eff[[1]], eff[[2]]}
        ]]},
        <|
            "DetectorMatrix" -> eff[[1, keep]],
            "ObservableMatrix" -> eff[[2, keep]],
            "HeraldMatrix" -> ConstantArray[{}, Length[keep]],
            "Heralds" -> 0,
            "Probabilities" -> Lookup[mechanisms[[keep]], "Probability", {}],
            "Locations" -> Lookup[mechanisms[[keep]], "Location", {}],
            "Detectors" -> Length[parsed["Detectors"]],
            "Observables" -> Length[parsed["Observables"]],
            "DetectorCoordinates" -> parsed["DetectorCoordinates"],
            "PauliParts" -> <|
                "X" -> {parts[[1, keep]], parts[[2, keep]]},
                "Z" -> {zparts[[1, keep]], zparts[[2, keep]]}
            |>,
            "Source" -> "Stim",
            "Rate" -> Last[spec],
            "Experiment" -> stimExperiment[parsed]
        |>
    ]
]

(* What a detector pattern of this circuit means: the operations, and the records each
   detector and observable compares, in order.  A decoder built from one model reads
   another only when these agree.  A record named twice in one parity cancels, and the
   order records are named in does not matter. *)
stimExperiment[parsed_Association] := <|
    "Instructions" -> parsed["Instructions"],
    "Detectors" -> parityRecords /@ parsed["Detectors"],
    "Observables" -> parityRecords /@ parsed["Observables"]
|>

parityRecords[records_List] := Sort[Keys[Select[Counts[records], OddQ]]]

QECStimDetectorModel[source : (_String | File[_String]), spec : (marker_ ? (NumericQ[#] && Im[#] === 0 &) -> _)] /; 0 <= marker <= 1 := Replace[
    stimParse[source],
    parsed_Association :> Replace[
        stimModel[parsed, stimExactMarker[marker] -> Last[spec]],
        m_Association :> QECDetectorModel[m]
    ]
]

QECStimDetectorModel[_String | File[_String], spec_] := qecMessageFailure[QECStimDetectorModel::spec, spec]

(* The marker as the exact number it stands for: a machine number such as 0.003 is
   read as the decimal it prints as, which is what the file holds. *)
stimExactMarker[x : (_Integer | _Rational)] := x
stimExactMarker[x_Real] := stimNumber[StringReplace[ToString[x, InputForm, NumberMarks -> False], "*^" -> "e"]]
stimExactMarker[x_] := x


(* ---- the joint law ---- *)

(* The probability of every pattern of detectors and observables, detectors first
   and most significant, observables last, the same order as the exact routines'
   state index.  rules give the rates: exact numbers give exact rationals, a symbol
   left free gives polynomials.  One location at a time, its outcomes exclusive:

       P'[x] = P[x] (1 - sum_r p_r) + sum_r p_r P[x xor s_r]

   With exact numeric rates each location is scaled to integer weights over its own
   denominator, so the whole fold is integer arithmetic and one division at the end. *)
demJointLaw[a_Association, rules_] := With[
    {n = a["Detectors"] + a["Observables"],
     sigs = BitShiftLeft[bitRowsToIntegers[a["DetectorMatrix"]], a["Observables"]] + bitRowsToIntegers[a["ObservableMatrix"]],
     pr = a["Probabilities"] /. rules},
    {locs = Function[r, Normal[GroupBy[Transpose[{sigs[[r]], pr[[r]]}], First -> Last, Total]]] /@ demGroups[a]},
    If[ VectorQ[pr, MatchQ[#, _Integer | _Rational] &],
        jointLawExact[locs, n],
        jointLawSymbolic[locs, n]
    ]
]

jointLawExact[locs_List, n_Integer] := Module[{idx = Range[0, 2^n - 1], v = UnitVector[2^n, 1], den = 1},
    Scan[
        Function[loc, With[{d = LCM @@ Denominator[Values[loc]]},
            v = (d - d Total[Values[loc]]) v + Total[(d #[[2]]) v[[BitXor[idx, #[[1]]] + 1]] & /@ loc];
            den = den d
        ]],
        locs
    ];
    v / den
]

jointLawSymbolic[locs_List, n_Integer] := Module[{idx = Range[0, 2^n - 1], v = UnitVector[2^n, 1]},
    Scan[
        Function[loc,
            v = Expand[(1 - Total[Values[loc]]) v + Total[#[[2]] v[[BitXor[idx, #[[1]]] + 1]] & /@ loc]]
        ],
        locs
    ];
    v
]
