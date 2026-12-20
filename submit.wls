#!/usr/bin/env wolframscript
(* Submit Wolfram/QuantumFramework to the Wolfram Paclet Repository using
   WolframInstitute/PacletPage's SubmitPacletResource.

   Rebuild the markdown documentation pages with build_docs.wls first.

   Run with:

       wolframscript -f submit.wls --dry-run
       wolframscript -f submit.wls
*)

$ProgressReporting = False
$minPacletPageVersion = "0.4.0"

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
dryRun = MemberQ[Rest[$ScriptCommandLine], "--dry-run"]

(* The account to submit from is WOLFRAM_CLOUD_USER and WOLFRAM_CLOUD_PASSWORD
   in the .env beside this script, which git ignores. Without them, an already
   connected cloud session is used (or an offline dry run if --dry-run). *)
envFile = FileNameJoin[{repoDir, ".env"}]
env = If[ FileExistsQ[envFile],
    Association @ Cases[
        StringSplit[Select[ReadList[envFile, String], ! StringStartsQ[StringTrim[#], "#"] &], "=", 2],
        {key_, value_} /; StringMatchQ[StringTrim[key], RegularExpression["[A-Za-z_][A-Za-z0-9_]*"]] :>
            StringTrim[key] -> StringTrim[StringTrim[value], "\"" | "'"]
    ],
    <||>
]

cloudAccountFile = FileNameJoin[{$HomeDirectory, ".claude", "skills", "wolfram-cloud-account", "CloudAccount.wl"}]
If[ FileExistsQ[cloudAccountFile], Get[cloudAccountFile] ]

targetAccount = Replace[
    env["WOLFRAM_CLOUD_USER"],
    Except[_String?(StringLength[#] > 0 &)] -> Automatic
]

result = Block[{$AllowInternet = True},
    If[ ! dryRun && StringQ[targetAccount],
        Which[
            FileExistsQ[cloudAccountFile],
                If[ ! StringQ[CloudAccount`CloudAccountConnect[targetAccount]],
                    Print["FATAL: could not connect to Wolfram Cloud as ", targetAccount];
                    Exit[1]
                ],
            StringQ[env["WOLFRAM_CLOUD_PASSWORD"]],
                If[TrueQ[$CloudConnected] && $WolframID =!= targetAccount, CloudDisconnect[]];
                If[! TrueQ[$CloudConnected], CloudConnect[targetAccount, env["WOLFRAM_CLOUD_PASSWORD"]]]
        ]
    ];
    Print[
        "PacletPage ", pacletPage["Version"], ": ",
        If[dryRun, "dry run", "submission"], ", ",
        If[TrueQ[$CloudConnected], "connected as " <> ToString[$WolframID], "offline"]
    ];
    SubmitPacletResource[pacletDir,
        "Account" -> targetAccount, "DryRun" -> dryRun,
        "Exclude" -> {"*.code-workspace"},
        "Incremental" -> True, "Parallel" -> False
    ]
]

If[ ! AssociationQ[result],
    Print["FATAL: nothing was ", If[dryRun, "built", "submitted"], ": ", ToString[result, InputForm]];
    Exit[1]
]

Print[result["Name"], " ", result["Version"], ": ", If[TrueQ[result["Submitted"]], "submitted", "not submitted (dry run)"]]
Print["archive: ", result["Archive"], ", ", result["Pages"], " documentation pages"]
If[ KeyExistsQ[result, "Result"], Print["result: ", ToString[result["Result"], InputForm]]]

If[ ! dryRun && ! TrueQ[result["Submitted"]], Exit[1]]
