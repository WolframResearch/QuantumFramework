#!/usr/bin/env wolframscript
(* Run lake build in this directory first. An optional output path writes
   the environment for the QuantumFramework tutorial after checking it. *)
Needs["Wolfram`LeanLink`"]
Needs["WolframInstitute`TypeTheory`"]

args = Rest[$ScriptCommandLine];
If[Length[args] > 1, Exit[2]];
lean = LeanImport["SIC", "ProjectDir" -> DirectoryName[ExpandFileName[$InputFileName]]];
If[! MatchQ[lean, _LeanEnvironment], Print[lean]; Exit[1]];
names = "PureMathProofs.SIC." <> # & /@ {"hesse_gram", "orbit_criterion", "norm_vanishes"};
env = LeanToTypeTheory[lean, names];
If[! MatchQ[env, _TypeTheoryEnvironment], Print[env]; Exit[1]];

audit[e_] := Module[{axioms, theorems},
    theorems = Cases[Normal[e], TypeTheoryTheorem[name_String, ___] :> name];
    If[! ContainsAll[theorems, names] || Information[e, "Holes"] =!= <||>, Return[False]];
    axioms = TypeTheoryAxiomClosure[TypeTheoryTerm[#, e]] & /@ names;
    If[! AllTrue[axioms, AssociationQ], Return[False]];
    Print[Length[e], " declarations, no holes. Axioms by theorem ", Thread[names -> (Keys /@ axioms)]];
    (Keys /@ axioms) === {{}, {}, {"propext"}}
];

If[! TrueQ[audit[env]], Print["Failed TypeTheory audit"]; Exit[1]];
If[args =!= {},
    saved = Export[First[args], env];
    If[! MatchQ[saved, File[_String]], Exit[1]];
    replay = TypeTheoryEnvironment[saved, "Check" -> True];
    If[! MatchQ[replay, _TypeTheoryEnvironment] || ! TrueQ[audit[replay]], Exit[1]]
];
Print["PASS SIC proofs"];
Exit[0]
