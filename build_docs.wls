#!/usr/bin/env wolframscript
(* Build the Wolfram/QuantumFramework documentation notebooks from the literate
   markdown under QuantumFramework/Documentation/English/ using
   WolframInstitute/PacletPage's BuildPacletDocumentation.

   Notebook-only pages, the main guide and ResourceDefinition.nb are left
   untouched ("Prune" -> False, "Definition" -> None). Pages whose committed
   .nb is authoritative are skipped by default unless named explicitly.

   Run with:

       wolframscript -f build_docs.wls
       wolframscript -f build_docs.wls --tutorials
       wolframscript -f build_docs.wls GettingStarted Tutorial
       wolframscript -f build_docs.wls --no-cache GettingStarted
*)

$ProgressReporting = False

$minPacletPageVersion = "0.3.111"

(* Notebooks whose committed .nb is currently authoritative and must not be
   overwritten by a default build (pass a base name explicitly to override). *)
$excludedPages = {
    "BosonicAlgebra",
    "SecondQuantization",
    "QuantumObjectComposition",
    "QuantumOptimization"
}

pacletPage = First[PacletFind["WolframInstitute/PacletPage"], Missing["NotInstalled"]]

If[ ! PacletObjectQ[pacletPage],
    Print["FATAL: WolframInstitute/PacletPage ", $minPacletPageVersion, "+ is required. Install it first."];
    Exit[1]
]

With[{
    v1 = PadRight[ToExpression /@ StringSplit[pacletPage["Version"], "."], 4, 0],
    v2 = PadRight[ToExpression /@ StringSplit[$minPacletPageVersion, "."], 4, 0]
},
    If[ Order[v1, v2] > 0,
        Print["FATAL: WolframInstitute/PacletPage ", $minPacletPageVersion, "+ is required (installed: ", pacletPage["Version"], ")."];
        Exit[1]
    ]
]

Needs["WolframInstitute`PacletPage`"]

repoDir = DirectoryName[ExpandFileName[$InputFileName]]
pacletDir = FileNameJoin[{repoDir, "QuantumFramework"}]
srcDir = FileNameJoin[{pacletDir, "Documentation", "English"}]

args = Rest[$ScriptCommandLine]
useCache = ! MemberQ[args, "--no-cache"]
tutorialsOnly = MemberQ[args, "--tutorials"]
wanted = Select[args, ! StringStartsQ[#, "--"] &]

searchRoot = If[tutorialsOnly, FileNameJoin[{srcDir, "Tutorials"}], srcDir]
allPages = Sort @ Select[
    FileNames["*.md", searchRoot, Infinity],
    StringStartsQ[StringTrim @ Import[#, "Text"], "---"] &
]

pages = If[ wanted =!= {},
    Select[allPages, MemberQ[wanted, FileBaseName[#]] &],
    Select[allPages, ! MemberQ[$excludedPages, FileBaseName[#]] &]
]

If[ pages === {},
    Print["FATAL: no matching markdown documentation pages found."];
    Exit[1]
]

Print["PacletPage ", pacletPage["Version"], ": building ", Length[pages], " page(s)"]

result = Block[{$AllowInternet = True},
    BuildPacletDocumentation[
        pacletDir,
        "Source" -> srcDir,
        "Files" -> pages,
        "Prune" -> False,
        "Definition" -> None,
        "Parallel" -> False,
        "UseCache" -> useCache,
        "Monitor" -> True
    ]
]

If[ ! AssociationQ[result],
    Print["FATAL: BuildPacletDocumentation did not return an Association: ", ToString[result, InputForm]];
    Exit[1]
]

Print[
    "documentation: ", Length[result["Notebooks"]], " page(s), ",
    Length[result["Converted"]], " converted, ", Length[result["Cached"]], " cached"
]

If[ result["Unevaluated"] =!= <||>,
    Print["unevaluated sections: ", ToString[result["Unevaluated"], InputForm]]
]

If[ result["Flagged"] =!= <||>,
    Print["flagged pages: ", ToString[result["Flagged"], InputForm]]
]

If[ result["Failed"] =!= {},
    Print["FATAL: pages that did not convert: ", ToString[result["Failed"], InputForm]];
    Exit[1]
]

If[ result["Unevaluated"] =!= <||>,
    Exit[1]
]

Print["done"]
