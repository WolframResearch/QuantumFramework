#!/usr/bin/env wolframscript
(* Deploy the Wolfram/QuantumFramework paclet resource to the project's Wolfram
   Cloud account and publish its PacletPage documentation site (without
   submitting to the Paclet Repository; use submit.wls for that).

   Tutorials are ordered in-memory on the catalog passed to DeployPacletPage
   with StripTitleNumbers -> True, so the left rail shows the logical order
   while every tutorial notebook keeps its clean unnumbered title.

   Run with:

       wolframscript -f release.wls --dry-run
       wolframscript -f release.wls --no-build
       wolframscript -f release.wls
*)

$ProgressReporting = False
$minPacletPageVersion = "0.3.111"

$excludedPages = {
    "BosonicAlgebra",
    "SecondQuantization",
    "QuantumObjectComposition",
    "QuantumOptimization"
}

(* Pedagogical tutorial order in the PacletPage left rail. Titles in .md/.nb
   stay unnumbered; numeric prefixes are applied only to the in-memory catalog
   and stripped by StripTitleNumbers -> True. *)
$tutorialOrder = {
    "tutorial/GettingStarted",
    "tutorial/Tutorial",
    "tutorial/CircuitDiagram",
    "tutorial/Quantumobjectabstraction",
    "tutorial/QuantumObjectComposition",
    "tutorial/TensorNetwork",
    "tutorial/TimeEvolution",
    "tutorial/SecondQuantization",
    "tutorial/BosonicAlgebra",
    "tutorial/Bellstheorem",
    "tutorial/ExploringFundamentalsOfQuantumTheory",
    "tutorial/TransmonGates",
    "tutorial/QuantumMachineLearning",
    "tutorial/QuantumOptimization",
    "tutorial/QPUServiceConnect",
    "tutorial/SendingQueriesToIBMQPUs",
    "tutorial/IBMQuantumErrorMap"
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

rankTutorials[catalog_Association] := With[
    {rank = AssociationThread[$tutorialOrder -> Range[Length[$tutorialOrder]]]},
    Append[
        catalog,
        "Pages" -> Association @ KeyValueMap[
            Function[{id, page},
                id -> If[ StringStartsQ[id, "tutorial/"],
                    With[{r = Lookup[rank, id, Length[$tutorialOrder] + 1]},
                        Append[page, "Title" -> ToString[r] <> ". " <> page["Title"]]
                    ],
                    page
                ]
            ],
            catalog["Pages"]
        ]
    ]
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

    If[ ! skipBuild,
        build = BuildPacletDocumentation[
            pacletDir,
            "Source" -> srcDir,
            "Files" -> pages,
            "Prune" -> False,
            "Definition" -> None,
            "Parallel" -> False,
            "Monitor" -> True
        ];
        If[ ! AssociationQ[build] || build["Failed"] =!= {} || build["Unevaluated"] =!= <||>,
            Print["FATAL: documentation build failed: ", ToString[build, InputForm]];
            Exit[1]
        ];
        Print["documentation: ", Length[build["Notebooks"]], " page(s), ", Length[build["Converted"]], " converted, ", Length[build["Cached"]], " cached"]
    ];

    resource = DeployPacletResource[
        pacletDir,
        "Account" -> targetAccount,
        "DryRun" -> dryRun,
        "Republish" -> republish,
        "Incremental" -> True,
        "Parallel" -> False,
        "Monitor" -> True
    ];

    If[ ! AssociationQ[resource],
        Print["FATAL: DeployPacletResource failed: ", ToString[resource, InputForm]];
        Exit[1]
    ];

    Print["resource: ", resource["Resource"], If[TrueQ[resource["Deployed"]], "", " (dry run)"]];
    Print["archive: ", resource["Archive"], ", ", resource["Pages"], " documentation pages"];

    If[ dryRun, Exit[0] ];

    catalog = Replace[
        PacletPageCatalog[resource["Resource"], "Documentation" -> pacletDir, "Monitor" -> True],
        c_Association :> Append[c, "Version" -> resource["Version"]]
    ];

    If[ ! AssociationQ[catalog],
        Print["FATAL: PacletPageCatalog failed: ", ToString[catalog, InputForm]];
        Exit[1]
    ];

    ranked = rankTutorials[catalog];

    site = DeployPacletPage[
        ranked,
        "QuantumFramework",
        "Account" -> targetAccount,
        "StripTitleNumbers" -> True,
        "Feedback" -> True,
        "FeedbackOptions" -> {"Domains" -> {"wolframinstitute.org", "wolfram.com"}},
        "VersionLabel" -> True,
        "Footer" -> True,
        "Source" -> pacletDir,
        "Monitor" -> True
    ];

    If[ ! AssociationQ[site],
        Print["FATAL: DeployPacletPage failed: ", ToString[site, InputForm]];
        Exit[1]
    ];

    Print["site: ", site["Site"]];
    If[ AssociationQ[site["Feedback"]],
        Print["feedback: ", site["Feedback"]["Form"], ", team page: ", site["Feedback"]["All"]]
    ];

    check = CheckPacletPage[ranked, "QuantumFramework", "Pages" -> All, "Wait" -> 120];
    If[ AssociationQ[check],
        Scan[
            Print["check failed: ", #["Check"], ": ", #["Detail"], " (", Lookup[#, "URL", ""], ")"] &,
            Select[Normal[check["Checks"]], ! TrueQ[#["OK"]] &]
        ];
        Print["check: ", If[TrueQ[check["OK"]], "everything is reachable", "problems found"]];
        Exit[If[TrueQ[check["OK"]], 0, 1]]
    ]
]
