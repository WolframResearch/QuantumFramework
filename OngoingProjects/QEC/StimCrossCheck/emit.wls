#!/usr/bin/env wolframscript
(* Emits the memory-experiment circuits in Stim syntax, together with this
   package's own EXACT detector firing rates and observable flip rates, so that
   check.py can compare the two.

   Usage:  wolframscript -file emit.wls [outputDirectory]
   Default output directory is ./out beside this script. *)

$root = ParentDirectory[DirectoryName[$InputFileName], 3];
PacletDirectoryLoad[FileNameJoin[{$root, "QuantumFramework"}]];
Needs["Wolfram`QuantumFramework`"];
Get[FileNameJoin[{$root, "OngoingProjects", "QEC", "QECCore", "QECCore.wl"}]];
Needs["Wolfram`QuantumFramework`QEC`"];
QECClearCache[];

out = Replace[$ScriptCommandLine[[2 ;;]], {{d_String, ___} :> d, _ -> FileNameJoin[{DirectoryName[$InputFileName], "out"}]}];
If[! DirectoryQ[out], CreateDirectory[out, CreateIntermediateDirectories -> True]];

(* PyMatching joins the changed results in pairs, so an X or a Z on one qubit may change at most
   two checks.  Unless every check is made of X only or of Z only, the same must hold for a Y. *)
pairableQ[code_] := With[
    {x = code["CheckMatrix"][[All, ;; code["Qubits"]]], z = code["CheckMatrix"][[All, code["Qubits"] + 1 ;;]]},
    Max[Total[x], Total[z], If[Max[Total[x, {2}] Total[z, {2}]] == 0, 0, Total[BitXor[x, z]]]] <= 2
]

cases = {
    {"bf-circ",     QECCode["BitFlipCode"], "Circuit"[1/200], 2},
    {"bf-phen",     QECCode["BitFlipCode"], {"Depolarizing"[1/100], "MeasurementError" -> 1/50}, 2},
    {"steane-circ", QECCode["SteaneCode"],  "Circuit"[1/500], 2},
    {"shor-phen",   QECCode["ShorCode"],    {"Depolarizing"[1/50], "MeasurementError" -> 1/100}, 1},
    {"5q-circ",     QECCode["5QubitCode"],  "Circuit"[1/500], 2},
    (* the five-qubit code with X and Y exchanged: its checks hold Y *)
    {"5q-y-circ",   QECCode[{"YZZYI", "IYZZY", "YIYZZ", "ZYIYZ"}], "Circuit"[1/500], 2},
    {"surface3-circ", QECCode["Surface"[3]], "Circuit"[1/500], 3},
    {"toric3-phen",   QECCode["Toric"[3]],   {"Depolarizing"[1/100], "MeasurementError" -> 1/100}, 2},
    (* the X-basis memory, a rate small enough to need an exponent, and no noise *)
    {"surface3-circ-x", QECCode["Surface"[3]], "Circuit"[1/500], 2, "X"},
    {"steane-circ-x",   QECCode["SteaneCode"], "Circuit"[1/500], 2, "X"},
    {"surface3-tiny",   QECCode["Surface"[3]], "Circuit"[1/10^8], 2},
    {"surface3-zero",   QECCode["Surface"[3]], "Circuit"[0], 2}
};

Do[
    Module[{name = c[[1]], code = c[[2]], noise = c[[3]], r = c[[4]], basis = If[Length[c] > 4, c[[5]], "Z"], dem},
        Export[FileNameJoin[{out, name <> ".stim"}], QECCircuit[code, noise, r]["Stim", "Observable" -> basis], "Text"];
        dem = QECDetectorModel[code, noise, r];
        Export[FileNameJoin[{out, name <> ".json"}], <|
            "name" -> name, "rounds" -> r, "basis" -> basis,
            "decode" -> If[pairableQ[code], "Required", "Unsupported"],
            "detectors" -> dem["Detectors"], "faults" -> dem["Faults"],
            "detectorRates" -> N[dem["DetectorRates"]],
            "observableRates" -> N[dem["ObservableRates"]]
        |>, "JSON"];
        Print[name, ": ", dem["Faults"], " faults, ", dem["Detectors"], " detectors"];
    ],
    {c, cases}];

(* the cases check.py must find *)
Export[FileNameJoin[{out, "manifest.json"}], First /@ cases, "JSON"];
