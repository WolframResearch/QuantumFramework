(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[stimParse]
PackageScope[stimMechanisms]
PackageScope[stimNoisyCircuit]
PackageScope[stimEffects]
PackageScope[stimModel]
PackageScope[stimExactMarker]


(* READING A STIM CIRCUIT and building its detector model exactly.  The detectors and observables
   are the parities of measurement records that the circuit declares, in its order.  Faults are
   carried by the same table as in every other circuit (frameSensitivities in Circuit.wl).

   Every noise argument in the file has to equal one marker rate p, which is replaced by a symbol
   or a value.  Each channel on each target, or pair of targets, is one location after the last
   instruction before it, and its outcomes exclude each other:

       DEPOLARIZE1(p) q      X, Y, Z on q, each p/3
       DEPOLARIZE2(p) a b    the 15 non-identity Paulis on a, b, each p/15
       X_ERROR(p) q          X on q, p

   The instructions of Stim's generated surface-code memories are read: QUBIT_COORDS,
   SHIFT_COORDS, TICK, R, H, CX, M, MR, REPEAT, DETECTOR, OBSERVABLE_INCLUDE, DEPOLARIZE1,
   DEPOLARIZE2, X_ERROR.  Anything else, and any other form of these (an inverted target, a
   measurement with a flip rate, a classically controlled gate), is refused with its name and
   line.  Stim's qubit q is qubit q + 1 here. *)

QECCircuit::unsupported = "`1` on line `2` is not supported. This reader takes QUBIT_COORDS, SHIFT_COORDS, TICK, R, H, CX, M, MR, REPEAT, DETECTOR, OBSERVABLE_INCLUDE, DEPOLARIZE1, DEPOLARIZE2 and X_ERROR.";
QECCircuit::form = "`1` on line `2` is written in a form this reader does not take: `3`.";
QECCircuit::othermarker = "The noise argument `1` of `2` on line `3` is not the marker rate `4`. Every noise argument has to equal the marker.";
QECCircuit::syntax = "Line `1` cannot be read: `2`.";
QECCircuit::record = "`1` on line `2` refers to a measurement before the first one.";
QECCircuit::spec = "The second argument must be a rule marker -> rate, with marker a probability between 0 and 1; got `1`.";
QECCircuit::rate = "The noise rate `1` is not a probability between 0 and 1.";
QECCircuit::random = "`1` is random even without noise: it compares measurement records whose parity the circuit does not fix, so there is no value for a fault to flip.";
QECCircuit::file = "There is no file `1`.";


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
            Throw[qecMessageFailure[QECCircuit::syntax, n, "a REPEAT needs a count and an opening brace"], stimTag],
        StringEndsQ[s, "{"],
            Throw[qecMessageFailure[QECCircuit::syntax, n, "a block opened by something other than REPEAT count"], stimTag],
        StringMatchQ[s, RegularExpression["[A-Za-z_][A-Za-z0-9_]*(\\([^)]*\\))?(\\s+.*)?"]],
            First @ StringCases[s,
                RegularExpression["^([A-Za-z_][A-Za-z0-9_]*)(\\(([^)]*)\\))?\\s*(.*)$"] :>
                    {n, ToUpperCase["$1"], If["$2" === "", {}, StringTrim /@ StringSplit["$3", ",", All]], StringSplit["$4"]}
            ],
        True, Throw[qecMessageFailure[QECCircuit::syntax, n, s], stimTag]
    ]
]

(* Lines into a tree: a REPEAT block becomes {line, "BLOCK", count, body}. *)
stimTree[lines_List] := With[{end = Fold[stimNest, {{{}}, {}}, lines]},
    If[Last[end] =!= {}, Throw[qecMessageFailure[QECCircuit::syntax, end[[2, -1, 1]], "a REPEAT block that is never closed"], stimTag]];
    end[[1, 1]]
]

(* {the lines read so far in each open block, the lines that opened them} with one more line *)
stimNest[{blocks_, opens_}, l_] := Switch[l[[2]],
    "REPEAT", If[ l[[3]] < 1,
        Throw[qecMessageFailure[QECCircuit::form, "REPEAT", l[[1]], "a repeat count below 1"], stimTag],
        {Append[blocks, {}], Append[opens, l]}
    ],
    "}", If[ opens === {},
        Throw[qecMessageFailure[QECCircuit::syntax, l[[1]], "a closing brace with no REPEAT"], stimTag],
        With[{open = Last[opens]}, {MapAt[Append[{open[[1]], "BLOCK", open[[3]], Last[blocks]}], Most[blocks], -1], Most[opens]}]
    ],
    _, {MapAt[Append[l], blocks, -1], opens}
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

(* <|"Circuit" -> the package's list with the noise in place, where an element still has the
        text of its rate, {"Noise", {channel, number}, qubits, {line, arguments}},
     "Instructions" -> the same without the noise,
     "Detectors" -> record numbers of each detector, "Observables" -> likewise,
     "DetectorCoordinates", "Qubits", "Records"|>
   or a Failure that names the line at fault. *)
stimParse[File[path_]] /; ! FileExistsQ[path] := qecMessageFailure[QECCircuit::file, path]
stimParse[File[path_]] := stimParse[ReadString[path]]

stimParse[text_String] := Catch[
    stimParseLines[stimUnroll[stimTree[stimLine /@ MapIndexed[{First[#2], #1} &, StringSplit[text, "\n", All]]]]],
    stimTag
]

stimParseLines[lines_List] := With[{read = FoldPairList[stimStep, {0, 0, {}}, lines]},
    {all = Function[kind, Catenate[Cases[read, (kind -> entries_) :> entries]]]},
    {circuit = all["Circuit"], detectors = all["Detectors"],
     observables = GroupBy[all["Observables"], First -> Last, Catenate]},
    stimFixedParities[<|
        "Circuit" -> circuit,
        "Instructions" -> noiselessCircuit[circuit],
        "Detectors" -> detectors[[All, 1]],
        "Observables" -> Table[Lookup[observables, k, {}], {k, 0, Max[-1, Keys[observables]]}],
        "DetectorCoordinates" -> detectors[[All, 2]],
        "Qubits" -> Max[1, Flatten[Replace[circuit, {{"Noise", _, on_, _} :> on, {_, on__} :> {on}}, {1}]]],
        "Records" -> Count[circuit, {"M", _}]
    |>, detectors[[All, 3]]]
]

(* What one line adds, as kind -> entries, and the state after it: the numbers of noise elements
   and of measurement records so far, and the shift of the coordinates. *)
stimStep[state : {choices_, records_, shift_}, l : {n_, name_, args_, _}] := With[
    {gates = Function[list, {"Circuit" -> list, {choices, records + Count[list, {"M", _}], shift}}],
     noise = Function[targets, {
        "Circuit" -> MapIndexed[{"Noise", {name, choices + First[#2]}, #1, {n, args}} &, targets],
        {choices + Length[targets], records, shift}}]},
    Switch[name,
        "QUBIT_COORDS", stimCoordinates[l]; stimTargets[l]; {"None" -> {}, state},
        "TICK", stimBare[l]; stimNoTargets[l]; {"None" -> {}, state},
        "SHIFT_COORDS", stimNoTargets[l]; With[{c = stimCoordinates[l]}, {k = Max[Length[shift], Length[c]]},
            {"None" -> {}, {choices, records, PadRight[shift, k] + PadRight[c, k]}}],
        "R" | "H" | "M", stimBare[l]; gates[{name, #} & /@ stimTargets[l]],
        "MR", stimBare[l]; gates[Catenate[{{"M", #}, {"R", #}} & /@ stimTargets[l]]],
        "CX", stimBare[l]; gates[{"CNOT", Splice[#]} & /@ stimPairs[l]],
        "DEPOLARIZE1" | "X_ERROR", noise[List /@ stimTargets[l]],
        "DEPOLARIZE2", noise[stimPairs[l]],
        "DETECTOR", With[{r = stimRecords[l, records], c = stimCoordinates[l]},
            {"Detectors" -> {{r, c + PadRight[shift, Length[c]], n}}, state}],
        "OBSERVABLE_INCLUDE", With[{k = Replace[args, {{x_} :> stimNumber[x], _ -> $Failed}]},
            If[ ! (IntegerQ[k] && k >= 0),
                Throw[qecMessageFailure[QECCircuit::form, name, n, "an observable index that is not one non-negative integer"], stimTag]];
            {"Observables" -> {{k, stimRecords[l, records]}}, state}],
        _, Throw[qecMessageFailure[QECCircuit::unsupported, name, n], stimTag]
    ]
]

(* the targets of a line as package qubits, refused if any is not a plain qubit *)
stimTargets[{n_, name_, _, ts_}] := With[{q = stimTarget /@ ts},
    If[MemberQ[q, $Failed], Throw[qecMessageFailure[QECCircuit::form, name, n, "target " <> First[Pick[ts, q, $Failed]]], stimTag], q]
]
(* and as pairs of different qubits *)
stimPairs[l : {n_, name_, __}] := With[{q = stimTargets[l]},
    If[OddQ[Length[q]], Throw[qecMessageFailure[QECCircuit::form, name, n, "an odd number of targets"], stimTag]];
    stimDistinctPairs[q, name, n];
    Partition[q, 2]
]
(* coordinates are numbers *)
stimCoordinates[{n_, name_, args_, _}] := With[{c = stimNumber /@ args},
    If[MemberQ[c, $Failed], Throw[qecMessageFailure[QECCircuit::form, name, n, "an argument that is not a number: " <> First[Pick[args, c, $Failed]]], stimTag], c]
]
(* a gate or measurement carries no argument *)
stimBare[{n_, name_, args_, _}] := If[args =!= {},
    Throw[qecMessageFailure[QECCircuit::form, name, n, "an argument (" <> StringRiffle[args, ", "] <> ")"], stimTag]]
stimNoTargets[{n_, name_, _, ts_}] := If[ts =!= {}, Throw[qecMessageFailure[QECCircuit::form, name, n, "targets"], stimTag]]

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
            Throw[qecMessageFailure[QECCircuit::random, "The detector on line " <> ToString[detectorLines[[random[[1, 1]]]]]], stimTag],
        random[[2]] =!= {},
            Throw[qecMessageFailure[QECCircuit::random, "Observable " <> ToString[random[[2, 1]] - 1]], stimTag],
        True, parsed
    ]
]

(* A two-qubit instruction acts on pairs of different qubits. *)
stimDistinctPairs[q_List, name_String, n_Integer] := If[ MemberQ[Partition[q, 2], {a_, a_}],
    Throw[qecMessageFailure[QECCircuit::form, name, n, "a pair with the same qubit twice"], stimTag]
]

(* The record numbers (1 = first measurement) a DETECTOR or OBSERVABLE_INCLUDE names. *)
stimRecords[{n_, name_, _, ts_}, records_Integer] := With[{k = stimRecord /@ ts},
    Which[
        MemberQ[k, $Failed],
            Throw[qecMessageFailure[QECCircuit::form, name, n, "target " <> First[Pick[ts, k, $Failed]]], stimTag],
        k =!= {} && Max[k] > records,
            Throw[qecMessageFailure[QECCircuit::record, name, n], stimTag],
        True, records + 1 - k
    ]
]


(* ---- noise ---- *)

(* Every outcome of every choice, the rows of noiseLocations, with the marker replaced and
   {channel, number} as the location.  A noise argument other than the marker is refused, and so
   is a rate that is a number but not a probability. *)
stimMechanisms[_Association, _ -> rate_] /; ! possibleRateQ[rate] := qecMessageFailure[QECCircuit::rate, rate]
stimMechanisms[parsed_Association, spec_Rule] := Replace[stimNoisyCircuit[parsed, spec], circuit_List :> noiseLocations[circuit]]
stimNoisyCircuit[parsed_Association, marker_ -> rate_] := Catch[stimNoise[#, marker, rate] & /@ parsed["Circuit"], stimTag]

stimNoise[{"Noise", label : {channel_, _}, qs_, {n_, args_}}, marker_, rate_] := (
    If[ Length[args] =!= 1 || stimNumber[First[args]] =!= marker,
        Throw[qecMessageFailure[QECCircuit::othermarker, StringRiffle[args, ", "], channel, n, marker], stimTag]
    ];
    {"Noise", label, qs, If[channel === "X_ERROR", "BitFlip", "Depolarizing"][rate]}
)
stimNoise[instruction_, _, _] := instruction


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
        faultTable[mechanisms, Transpose[Append[eff, ConstantArray[{}, Length[mechanisms]]]], Function[keep, <|
            "Heralds" -> 0,
            "Detectors" -> Length[parsed["Detectors"]],
            "Observables" -> Length[parsed["Observables"]],
            "DetectorCoordinates" -> parsed["DetectorCoordinates"],
            "PauliParts" -> <|
                "X" -> {parts[[1, keep]], parts[[2, keep]]},
                "Z" -> {zparts[[1, keep]], zparts[[2, keep]]}
            |>,
            "Source" -> "Stim",
            "Marker" -> First[spec],
            "Rate" -> Last[spec],
            "Experiment" -> stimExperiment[parsed]
        |>]]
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

(* The marker as the exact number it stands for: a machine number such as 0.003 is
   read as the decimal it prints as, which is what the file holds. *)
stimExactMarker[x : (_Integer | _Rational)] := x
stimExactMarker[x_Real] := stimNumber[StringReplace[ToString[x, InputForm, NumberMarks -> False], "*^" -> "e"]]
stimExactMarker[x_] := x
