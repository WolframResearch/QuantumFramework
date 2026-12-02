#!/usr/bin/env wolframscript
(* Build documentation, deploy the Wolfram/QuantumFramework paclet resource to
   the project's Wolfram Cloud account, and publish its PacletPage documentation
   site (without submitting to the Paclet Repository; use submit.wls for that).

   Tutorial order comes directly from the numbered Titles in the tutorials;
   PacletPage 0.3.113+ strips the leading numbers in both the navigation rail
   and the built Cloud/Studio pages.

   Run with:

       wolframscript -f release.wls --dry-run
       wolframscript -f release.wls --no-build
       wolframscript -f release.wls
*)

$ProgressReporting = False
$minPacletPageVersion = "0.3.113"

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
dryRun = MemberQ[args, "--dry-run"]
skipBuild = MemberQ[args, "--no-build"]
republish = MemberQ[args, "--republish"]

targetAccount = Replace[
    Environment["PACLETPAGE_ACCOUNT"],
    Except[_String?(StringLength[#] > 0 &)] -> "wolframquantumframework@wolfram.com"
]

pages = Sort @ Select[
    FileNames["*.md", srcDir, Infinity],
    ! MemberQ[$excludedPages, FileBaseName[#]] && StringStartsQ[StringTrim @ Import[#, "Text"], "---"] &
]

cloudAccountFile = FileNameJoin[{$HomeDirectory, ".claude", "skills", "wolfram-cloud-account", "CloudAccount.wl"}]
If[ FileExistsQ[cloudAccountFile], Get[cloudAccountFile] ]

Block[{$AllowInternet = True},
    If[ FileExistsQ[cloudAccountFile] && (! TrueQ[$CloudConnected] || ToLowerCase[ToString[$WolframID]] =!= ToLowerCase[targetAccount]),
        connected = CloudAccount`CloudAccountConnect[targetAccount];
        If[ ! StringQ[connected],
            Print["FATAL: could not connect to Wolfram Cloud as ", targetAccount];
            Exit[1]
        ]
    ];

    Print["PacletPage ", pacletPage["Version"], ", account: ", $WolframID, If[dryRun, " (dry run)", ""]];

    result = PublishPacletPage[
        pacletDir,
        "QuantumFramework",
        "Account" -> targetAccount,
        "Build" -> ! skipBuild,
        "DryRun" -> dryRun,
        "Monitor" -> True,
        "BuildOptions" -> {
            "Source" -> srcDir,
            "Files" -> pages,
            "Prune" -> False,
            "Definition" -> None,
            "Parallel" -> False
        },
        "ResourceOptions" -> {
            "Republish" -> republish,
            "Incremental" -> True,
            "Parallel" -> False
        },
        "SiteOptions" -> {
            "StripTitleNumbers" -> True,
            "Feedback" -> True,
            "FeedbackOptions" -> {"Domains" -> {"wolframinstitute.org", "wolfram.com"}},
            "VersionLabel" -> True,
            "Footer" -> True
        }
    ];

    If[ ! AssociationQ[result],
        Print["FATAL: nothing was published: ", ToString[result, InputForm]];
        Exit[1]
    ];

    If[ AssociationQ[result["Build"]],
        Print["documentation: ", Length[result["Build"]["Notebooks"]], " page(s), failed: ", ToString[result["Build"]["Failed"], InputForm]];
        If[ result["Build"]["Failed"] =!= {} || result["Build"]["Unevaluated"] =!= <||>, Exit[1]]
    ];
    Print["resource: ", result["Resource"]["Resource"], If[TrueQ[result["Resource"]["Deployed"]], "", " (dry run)"]];
    If[ AssociationQ[result["Site"]], Print["site: ", result["Site"]["Site"]]];

    If[ AssociationQ[result["Check"]],
        Scan[
            Print["check failed: ", #["Check"], ": ", #["Detail"], " (", Lookup[#, "URL", ""], ")"] &,
            Select[Normal[result["Check"]["Checks"]], ! TrueQ[#["OK"]] &]
        ];
        Print["check: ", If[TrueQ[result["Check"]["OK"]], "everything is reachable", "problems found"]];
        Exit[If[TrueQ[result["Check"]["OK"]], 0, 1]]
    ]
]
