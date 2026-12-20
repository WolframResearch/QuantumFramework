(* Regression tests for the audit-mistakes-followups cleanup batch.

   Covers:
     A.2 - Kernel/QuantumPartialTranspose.m rename (was QuatumPartialTranspose.m)
     A.3 - Kernel/ExampleRepository.m retirement; migration of unique exports
           (FubiniStudyMetricTensor 3-arg form, FubiniStudyMetricTensorLayers)
           into Kernel/QuantumOptimization.m
     A.4 - Guide links, tutorial order and X-basis measurement example
     B.1 - QuantumSimilarity Usage + reference page
     B.2 - Bulk Keywords/Tutorials/Related Guides fills

   Each test uses fully-qualified context names to bypass the wolframscript
   shadowing of bare symbols against any system-installed paclet. *)

(* Fixture paths anchor on the loaded paclet, not on the invoking script.
   Under TestReport[file] the kernel leaves $InputFileName pointing at the
   runner, so DirectoryName[$InputFileName] names whatever directory the
   runner happens to occupy rather than this file's own. Rebinding it is not
   an escape either: $InputFileName is a special symbol and Set on it raises
   Set::specset. The paclet location is the same wherever the run starts from,
   and it is the copy whose symbols these tests exercise. *)
$qfPacletDirectory = Replace[
  PacletObject["Wolfram/QuantumFramework"],
  {
    paclet_PacletObject :> paclet["Location"],
    _ :> Replace[
      FindFile["Wolfram`QuantumFramework`"],
      {init_String :> DirectoryName[init, 2], _ :> $Failed}
    ]
  }
];

qfPacletFile[parts__String] := FileNameJoin[{$qfPacletDirectory, parts}];
qfGuidePage[name_String] := qfPacletFile["Documentation", "English", "Guides", name];
qfSymbolPage[name_String] :=
  qfPacletFile["Documentation", "English", "ReferencePages", "Symbols", name];

(* The anchor itself is a test: everything below silently mis-resolves if the
   paclet cannot be located, and a mis-resolved fixture path fails as an
   Import error rather than as a statement about the documentation. *)
VerificationTest[
  DirectoryQ[$qfPacletDirectory]
  ,
  True
  ,
  TestID -> "A0-PacletDirectory-Resolves"
];


BeginTestSection["A.2 - QuantumPartialTranspose (renamed file)"]

(* The exported symbol must resolve in the framework context after the file
   rename. *)
VerificationTest[
  Context[Wolfram`QuantumFramework`QuantumPartialTranspose]
  ,
  "Wolfram`QuantumFramework`"
  ,
  TestID -> "A2-Symbol-Context"
];

(* QuantumPartialTranspose on a Bell state must return a QuantumState of the
   same dimensions. *)
VerificationTest[
  With[{
    qpt = Wolfram`QuantumFramework`QuantumPartialTranspose[
      Wolfram`QuantumFramework`QuantumState["Bell"], {1}]
  },
    {Head[qpt], qpt["Dimensions"]}
  ]
  ,
  {Wolfram`QuantumFramework`QuantumState, {2, 2}}
  ,
  TestID -> "A2-PartialTranspose-Bell"
];

(* Partial transpose is its own inverse: PT[PT[rho]] == rho. Also exercises
   the {1, 2} subsystem path. *)
VerificationTest[
  With[{
    bell = Wolfram`QuantumFramework`QuantumState["Bell"]
  },
    Wolfram`QuantumFramework`QuantumPartialTranspose[
      Wolfram`QuantumFramework`QuantumPartialTranspose[bell, {1}], {1}
    ]["DensityMatrix"] === bell["DensityMatrix"]
  ]
  ,
  True
  ,
  TestID -> "A2-PartialTranspose-Involution"
];

(* PT acts as identity on the un-traced subsystem: PT of |00><00| over {1} is
   itself a valid state (the |00><00| state is invariant under any partial
   transpose since it's a product state). *)
VerificationTest[
  Wolfram`QuantumFramework`QuantumPartialTranspose[
    Wolfram`QuantumFramework`QuantumState["00"], {1}
  ]["DensityMatrix"] === Wolfram`QuantumFramework`QuantumState["00"]["DensityMatrix"]
  ,
  True
  ,
  TestID -> "A2-PartialTranspose-ProductState"
];

EndTestSection[]


BeginTestSection["A.3 - ExampleRepository retirement; migration to QuantumOptimization"]

(* The deleted file's path must NOT resolve any more. The StringQ guard stops
   this from certifying a deletion it never looked for: with the anchor
   unresolved, qfPacletFile returns an unevaluated FileNameJoin and
   FileExistsQ of that is False for the wrong reason. *)
VerificationTest[
  StringQ[$qfPacletDirectory] &&
    ! FileExistsQ[qfPacletFile["Kernel", "ExampleRepository.m"]]
  ,
  True
  ,
  TestID -> "A3-File-Deleted"
];

(* All 9 ExampleRepository exports must still resolve through the
   QuantumOptimization context after the migration. *)
VerificationTest[
  AllTrue[
    {
      "GradientDescent", "QuantumNaturalGradientDescent",
      "SPSRGradientValues", "ASPSRGradientValues",
      "FubiniStudyMetricTensor", "FubiniStudyMetricTensorLayers",
      "QuantumLockingMechanism", "QuantumUnlockingMechanism",
      "QuantumLinearSolve"
    },
    Function[name,
      MatchQ[Names["Wolfram`QuantumFramework`QuantumOptimization`" <> name], {_String}]
    ]
  ]
  ,
  True
  ,
  TestID -> "A3-AllSymbolsResolve"
];

(* QuantumLockingMechanism + QuantumUnlockingMechanism: lock builds a list
   of verification circuits parameterised by the key; Unlock returns the
   string "Correct key" if the same key opens the lock, otherwise an
   "Incorrect key" message. Test both branches. *)
VerificationTest[
  With[{
    locked = Wolfram`QuantumFramework`QuantumOptimization`QuantumLockingMechanism["secret"]
  },
    {
      Wolfram`QuantumFramework`QuantumOptimization`QuantumUnlockingMechanism[locked, "secret"],
      Wolfram`QuantumFramework`QuantumOptimization`QuantumUnlockingMechanism[locked, "wrong!"]
    }
  ]
  ,
  {"Correct key", "Incorrect key, try again"}
  ,
  TestID -> "A3-LockingMechanism-VerifyKey"
];

(* QuantumLinearSolve on a 2x2 system. The QuantumLinearSolve is "up to
   global phase" (per mistakes.md:557-560) so we compare absolute values
   only with tolerance 1e-3. *)
VerificationTest[
  With[{
    m = N @ {{2, 0}, {0, 3}},
    b = N @ {1, 2},
    classical = LinearSolve[N @ {{2, 0}, {0, 3}}, N @ {1, 2}]
  },
    Max @ Abs[Abs[Wolfram`QuantumFramework`QuantumOptimization`QuantumLinearSolve[m, b]] - Abs[classical]] < 1.0*^-3
  ]
  ,
  True
  ,
  TestID -> "A3-QuantumLinearSolve-Diagonal"
];

(* FubiniStudyMetricTensor must have BOTH the single-state form (already in
   QO) and the 3-arg layers form (newly migrated from ExampleRepository).
   Two DownValues confirm both forms exist. *)
VerificationTest[
  Length[DownValues[Wolfram`QuantumFramework`QuantumOptimization`FubiniStudyMetricTensor]]
  ,
  2
  ,
  TestID -> "A3-FubiniStudy-TwoForms"
];

(* Numeric correctness of the migrated single-state FubiniStudyMetricTensor:
   the Bures metric for |psi(theta)> = cos(theta/2)|0> + sin(theta/2)|1>
   should be 1/4. *)
VerificationTest[
  Wolfram`QuantumFramework`QuantumOptimization`FubiniStudyMetricTensor[
    Wolfram`QuantumFramework`QuantumState[{Cos[\[Theta]/2], Sin[\[Theta]/2]}],
    "Matrix",
    "Parameters" -> {\[Theta]}
  ]
  ,
  {{1/4}}
  ,
  TestID -> "A3-FubiniStudy-BuresMetric"
];

(* GradientDescent on f(x) = x^2 starting at x=1.0 with rate 0.1 must converge
   towards the minimum at x=0. After 30 iterations, the value should be small. *)
VerificationTest[
  Abs[First[Last[Wolfram`QuantumFramework`QuantumOptimization`GradientDescent[
    Function[x, x^2],
    {1.0},
    "Gradient" -> Function[x, {2 x}],
    "MaxIterations" -> 30,
    "LearningRate" -> 0.1
  ]]]] < 0.01
  ,
  True
  ,
  TestID -> "A3-GradientDescent-Converges"
];

(* The legacy ExampleRepository context must NOT define these symbols any
   more (would indicate the file got reintroduced or auto-loaded somewhere). *)
VerificationTest[
  Names["Wolfram`QuantumFramework`ExampleRepository`*"]
  ,
  {}
  ,
  TestID -> "A3-NoLegacyContext"
];

EndTestSection[]


BeginTestSection["A.4 - Guide page integrity"]

(* The Guide notebook must parse as a valid Notebook. *)
VerificationTest[
  Head[Import[qfGuidePage["WolframQuantumComputationFramework.nb"], "Notebook"]]
  ,
  Notebook
  ,
  TestID -> "A4-Guide-Parses"
];

(* The 3 broken symbol references must be gone from the Guide. *)
VerificationTest[
  With[{
    txt = Import[qfGuidePage["WolframQuantumComputationFramework.nb"], "Text"]
  },
    {
      StringContainsQ[txt, "QuantumSchmidtDecomposition"],
      StringContainsQ[txt, "QuantumSpectralDecomposition"],
      StringContainsQ[txt, "QuantumCompile"]
    }
  ]
  ,
  {False, False, False}
  ,
  TestID -> "A4-Guide-NoBrokenSymbols"
];

(* The Guide must NOT have XXXX placeholders any more. *)
VerificationTest[
  StringCount[
    Import[qfGuidePage["WolframQuantumComputationFramework.nb"], "Text"],
    "XXXX"
  ]
  ,
  0
  ,
  TestID -> "A4-Guide-NoXXXX"
];

(* The repository sidebar follows URL order. The guide provides the reading
   order and must link each tutorial exactly once under its numbered title. *)
VerificationTest[
  Module[{guide, links, tutorials},
    guide = Import[qfGuidePage["WolframQuantumComputationFramework.nb"], "Notebook"];
    links = Cases[guide,
      Cell[TextData[ButtonBox[title_String, ___, ButtonData -> uri_String, ___]], "GuideTutorial", ___] :>
        {title, uri}, Infinity];
    tutorials = FileNames["*.nb", qfPacletFile["Documentation", "English", "Tutorials"]];
    Length[links] == Length[tutorials] && links =!= {} &&
      Sort[Last /@ links] === Sort[("paclet:Wolfram/QuantumFramework/tutorial/" <> FileBaseName[#]) & /@ tutorials] &&
      And @@ MapIndexed[StringStartsQ[First[#1], IntegerString[First[#2], 10, 2] <> ". "] &, links]
  ],
  True,
  TestID -> "A4-Guide-TutorialReadingOrder"
];

(* Read the example's input. A cached True can survive a property changing
   from an ordered list to an association. *)
VerificationTest[
  Module[{page, input},
    page = Import[qfSymbolPage["QuantumMeasurementOperator.nb"], "Notebook"];
    input = FirstCase[page,
      Cell[BoxData[boxes_List], "Input", ___, CellID -> 1356123665, ___] :> Cases[boxes, _RowBox],
      Missing["Example"], Infinity];
    BlockRandom[SeedRandom[217]; Block[{state}, Last[ToExpression[#, StandardForm] & /@ input]]]
  ],
  True,
  TestID -> "A4-Measurement-XBasis-Probabilities"
];

EndTestSection[]


BeginTestSection["B.1 - QuantumSimilarity reference page + Usage + math correctness"]

(* QuantumSimilarity must have a Usage message in the framework context. *)
VerificationTest[
  StringQ[ToString[Wolfram`QuantumFramework`QuantumSimilarity::usage]] &&
    StringContainsQ[
      ToString[Wolfram`QuantumFramework`QuantumSimilarity::usage],
      "QuantumSimilarity"]
  ,
  True
  ,
  TestID -> "B1-Usage-Defined"
];

(* The QuantumSimilarity reference page must exist and parse. *)
VerificationTest[
  Head[Import[qfSymbolPage["QuantumSimilarity.nb"], "Notebook"]]
  ,
  Notebook
  ,
  TestID -> "B1-RefPage-Parses"
];

(* The 4 transformation rules of the QuantumSimilarity definition in
   Kernel/QuantumDistance.m must hold exactly: similarity = f(distance) for
   each measure. The first three are tested on diag(1/4, 3/4) against |+>,
   where every distance lies strictly inside its range, so a rule that only
   pins the endpoints, such as 1 - d^2, fails; at an orthogonal pair every
   similarity is 0, and any such rule would pass. *)
VerificationTest[
  With[{
    rho = Wolfram`QuantumFramework`QuantumState[{{1/4, 0}, {0, 3/4}}],
    plus = Wolfram`QuantumFramework`QuantumState[{1, 1}/Sqrt[2]]
  },
    AllTrue[
      {"Fidelity", "Trace", "Bloch", "RelativePurity"},
      Function[m,
        FullSimplify[
          Wolfram`QuantumFramework`QuantumSimilarity[rho, plus, m] -
            (1 - Wolfram`QuantumFramework`QuantumDistance[rho, plus, m])
        ] === 0
      ]
    ]
  ]
  ,
  True
  ,
  TestID -> "B1-Math-LinearRule"
];

VerificationTest[
  With[{
    rho = Wolfram`QuantumFramework`QuantumState[{{1/4, 0}, {0, 3/4}}],
    plus = Wolfram`QuantumFramework`QuantumState[{1, 1}/Sqrt[2]]
  },
    AllTrue[
      {"Bures", "HilbertSchmidt"},
      Function[m,
        FullSimplify[
          Wolfram`QuantumFramework`QuantumSimilarity[rho, plus, m] -
            (1 - Wolfram`QuantumFramework`QuantumDistance[rho, plus, m]/Sqrt[2])
        ] === 0
      ]
    ]
  ]
  ,
  True
  ,
  TestID -> "B1-Math-Sqrt2Rule"
];

VerificationTest[
  With[{
    rho = Wolfram`QuantumFramework`QuantumState[{{1/4, 0}, {0, 3/4}}],
    plus = Wolfram`QuantumFramework`QuantumState[{1, 1}/Sqrt[2]]
  },
    FullSimplify[
      Wolfram`QuantumFramework`QuantumSimilarity[rho, plus, "BuresAngle"] -
        (1 - Wolfram`QuantumFramework`QuantumDistance[rho, plus, "BuresAngle"]/(Pi/2))
    ] === 0
  ]
  ,
  True
  ,
  TestID -> "B1-Math-PiOver2Rule"
];

(* The RelativeEntropy rule, similarity = 2^-d with d in bits, on |0> against
   diag(1/4, 3/4): d = -log2(1/4) = 2 bits and the similarity is 1/4, where
   the rules 1/(1 + d) and 1 - d/2 would give 1/3 and 0. An orthogonal pair
   would not do: its relative entropy is infinite, and 2^-d and 1/(1 + d)
   both send that to 0. *)
VerificationTest[
  With[{
    zero = Wolfram`QuantumFramework`QuantumState[{1, 0}],
    rho = Wolfram`QuantumFramework`QuantumState[{{1/4, 0}, {0, 3/4}}]
  },
    With[{
      d = QuantityMagnitude[
        Wolfram`QuantumFramework`QuantumDistance[zero, rho, "RelativeEntropy"]]
    },
      FullSimplify[{
        d,
        Wolfram`QuantumFramework`QuantumSimilarity[zero, rho, "RelativeEntropy"] - 2^(-d)
      }]
    ]
  ]
  ,
  {2, 0}
  ,
  TestID -> "B1-Math-ExpRule"
];

(* The examples of the QuantumSimilarity.nb reference page, their values
   pinned to what the kernel returns, in three tests. The inputs of these seven
   (Basic Examples, Scope, and Properties and Relations) are density matrices
   or normalized state vectors, for which every similarity lies in [0, 1], and
   none has a negative eigenvalue or a trace other than 1, so none raises a
   message. The last maps over two states with the same populations
   {1/2, 1/2}: the maximally mixed state commutes with diag(1/4, 3/4), so its
   fidelity similarity is the overlap Sqrt[1/4 1/2] + Sqrt[3/4 1/2] of the
   populations, while |+> does not commute with it and gives the smaller
   1/Sqrt[2]. *)
VerificationTest[
  With[{qst = Wolfram`QuantumFramework`QuantumState,
        qsim = Wolfram`QuantumFramework`QuantumSimilarity},
    {
      qsim[qst["0"], qst["1"]],
      qsim[qst[{{1/4, 0}, {0, 3/4}}], qst[{{1/2, 0}, {0, 1/2}}]],
      qsim[qst[{{1/4, 0}, {0, 3/4}}], qst[{1, 0}]],
      qsim[qst[{{1/4, 1/4}, {1/4, 3/4}}], qst["+"], "Trace"],
      qsim[qst["GHZ"], qst["W"], "HilbertSchmidt"],
      qsim[qst[{1, 0, 0}, 3], qst[{1/Sqrt[3], 0, Sqrt[2/3]}, 3]],
      qsim[qst[{{1/4, 0}, {0, 3/4}}], #] & /@ {qst[{{1/2, 0}, {0, 1/2}}], qst["+"]}
    }
  ]
  ,
  {0, Sqrt[3/2]/2 + 1/(2 Sqrt[2]), 1/2, 1 - 1/(2 Sqrt[2]), 0, 1/Sqrt[3],
    {Sqrt[3/2]/2 + 1/(2 Sqrt[2]), 1/Sqrt[2]}}
  ,
  TestID -> "B1-Examples-Match"
];

(* The first Possible Issues example compares two matrices that are Hermitian
   with unit trace but have a negative determinant, hence one negative
   eigenvalue each: neither is a density matrix, so QuantumDistance warns once
   with notphysical. Their trace distance exceeds 1, the largest trace distance
   two density matrices can have, so the similarity is negative. *)
VerificationTest[
  Wolfram`QuantumFramework`QuantumSimilarity[
    Wolfram`QuantumFramework`QuantumState[{{1/4, 1}, {1, 3/4}}],
    Wolfram`QuantumFramework`QuantumState[{{1/2, 2}, {2, 1/2}}],
    "Trace"
  ]
  ,
  1 - Sqrt[17]/4
  ,
  {Wolfram`QuantumFramework`QuantumDistance::notphysical}
  ,
  TestID -> "B1-Examples-Match-NonPSD"
];

(* The second Possible Issues example compares diag(1/4, 3/4) with the
   identity matrix, whose trace is 2: QuantumDistance divides it by its trace,
   with one notnormalized message, and reads it as the maximally mixed state,
   so the similarity is the one the maximally mixed state gives. *)
VerificationTest[
  Wolfram`QuantumFramework`QuantumSimilarity[
    Wolfram`QuantumFramework`QuantumState[{{1/4, 0}, {0, 3/4}}],
    Wolfram`QuantumFramework`QuantumState[{{1, 0}, {0, 1}}]
  ]
  ,
  Sqrt[3/2]/2 + 1/(2 Sqrt[2])
  ,
  {Wolfram`QuantumFramework`QuantumDistance::notnormalized}
  ,
  TestID -> "B1-Examples-Match-Unnormalized"
];

(* Identity and orthogonality boundary conditions: similarity of a state
   with itself must be 1 across all measures (where defined); similarity of
   orthogonal states must be 0 for the linear-rule measures. *)
VerificationTest[
  With[{qst = Wolfram`QuantumFramework`QuantumState,
        qsim = Wolfram`QuantumFramework`QuantumSimilarity,
        psi = Wolfram`QuantumFramework`QuantumState["0"]},
    AllTrue[
      {"Fidelity", "Trace", "Bures", "BuresAngle", "HilbertSchmidt", "RelativePurity"},
      qsim[psi, psi, #] === 1 &
    ]
  ]
  ,
  True
  ,
  TestID -> "B1-Boundary-SelfIs1"
];

VerificationTest[
  With[{qst = Wolfram`QuantumFramework`QuantumState,
        qsim = Wolfram`QuantumFramework`QuantumSimilarity},
    AllTrue[
      {"Fidelity", "Trace", "RelativePurity"},
      qsim[qst["0"], qst["1"], #] === 0 &
    ]
  ]
  ,
  True
  ,
  TestID -> "B1-Boundary-OrthogonalIs0"
];

EndTestSection[]


BeginTestSection["B.2 - Reference page bulk fills"]

(* Sample three modified reference pages and confirm they parse. *)
VerificationTest[
  AllTrue[
    {"QuantumState.nb", "QuantumChannel.nb", "QuantumCircuitOperator.nb"},
    MatchQ[Import[qfSymbolPage[#], "Notebook"], _Notebook] &
  ]
  ,
  True
  ,
  TestID -> "B2-SamplePages-Parse"
];

(* Keywords cells in the touched pages must contain real keywords (not
   "XXXX"). Spot-check QuantumState. Match on the parsed Notebook expression,
   not the raw file text: the front end wraps saved .nb files at 80 columns
   with backslash-newline continuations inside string literals, so a raw-text
   substring match breaks whenever the wrap point moves. *)
VerificationTest[
  With[{
    keywords = FirstCase[
      Import[qfSymbolPage["QuantumState.nb"], "Notebook"],
      Cell[s_String, "Keywords", ___] :> s,
      "",
      Infinity
    ]
  },
    StringContainsQ[keywords, "quantum state"] &&
      StringContainsQ[keywords, "density matrix"] &&
      ! StringContainsQ[keywords, "XXXX"]
  ]
  ,
  True
  ,
  TestID -> "B2-Keywords-Filled"
];

(* The Related Guides link to the framework Guide must exist on the touched
   pages. *)
VerificationTest[
  StringContainsQ[
    Import[qfSymbolPage["QuantumOperator.nb"], "Text"],
    "paclet:Wolfram/QuantumFramework/guide/WolframQuantumComputationFramework"
  ]
  ,
  True
  ,
  TestID -> "B2-RelatedGuide-Linked"
];

EndTestSection[]
