(* The package's side of check.py, run from the repository root.  Reads the circuits
   generate.py wrote and writes, into out/: the one-fault responses, the exact joint
   laws, the numerical joint laws and the logical failure rates. *)

PacletDirectoryLoad[FileNameJoin[{Directory[], "QuantumFramework"}]];
Needs["Wolfram`QuantumFramework`"];
Get[FileNameJoin[{Directory[], "OngoingProjects", "QEC", "QECCore", "QECCore.wl"}]];
Needs["Wolfram`QuantumFramework`QEC`"];

ps[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];
mix[name_String] := Symbol["Wolfram`QuantumFramework`QEC`Transform`PackagePrivate`" <> name];
here = FileNameJoin[{Directory[], "OngoingProjects", "QEC", "StimCrossCheck", "import"}];
out = FileNameJoin[{here, "out"}];
say[x___] := WriteString[$Output, x, "\n"];
str[x_] := ToString[x, InputForm];
q61 = 2^61 - 1;

circuitFile[r_] := FileNameJoin[{here, "memory-d3-r" <> ToString[r] <> ".stim"}];
models = Association @ Table[r -> First[QECCircuit[File[circuitFile[r]], 3/1000 -> p]["DetectorModel"]], {r, 3}];


(* ---- 1. one fault at a time: every outcome of every location, none dropped ---- *)

(* the Pauli letters of one outcome, in the order of its qubits *)
letters[outcome_] := StringJoin[Lookup[ps["$xzPauliLetter"], outcome["Faults"][[All, 3]]]];

Do[
    With[{parsed = ps["stimParse"][File[circuitFile[r]]]},
        {mech = ps["stimMechanisms"][parsed, 3/1000 -> p]},
        {eff = ps["stimEffects"][parsed, mech]},
        Export[FileNameJoin[{out, "package-responses-r" <> ToString[r] <> ".json"}],
            KeyValueMap[
                Function[{loc, rows}, <|
                    "loc" -> loc[[2]], "channel" -> loc[[1]], "qubits" -> mech[[First[rows], "Faults", All, 2]] - 1,
                    "responses" -> Association[
                        (letters[mech[[#]]] -> {Flatten[Position[eff[[1, #]], 1]] - 1, First[eff[[2, #]]]}) & /@ rows
                    ]
                |>],
                PositionIndex[Lookup[mech, "Location"]]
            ],
            "RawJSON"
        ];
        say["r = ", r, ": ", Length[mech], " outcomes at ", Length[parsed["Noise"]], " locations, ",
            Length[models[r]["Probabilities"]], " kept in the model, ", models[r]["Detectors"], " detectors"]
    ],
    {r, 3}
];


(* ---- 2. exact joint laws ---- *)

{t, poly} = AbsoluteTiming[ps["demJointLaw"][models[1], {}]];
say["r = 1 polynomial law: ", t, " s, sum = ", str[Expand[Total[poly]]]];
Export[FileNameJoin[{out, "package-law-r1-poly.json"}], Map[str, CoefficientList[#, p] & /@ poly, {2}], "RawJSON"];

exactLaws = <||>;
Do[
    {t, law} = AbsoluteTiming[ps["demJointLaw"][models[r], {p -> x}]];
    exactLaws[{r, x}] = law;
    Export[FileNameJoin[{out, "package-law-r" <> ToString[r] <> "-" <> ToString[Numerator[x]] <> ".json"}], <|
        "sha256" -> Hash[StringJoin[(ToString[Numerator[#]] <> "/" <> ToString[Denominator[#]] <> "\n") & /@ law], "SHA256", "HexString"],
        "residues" -> (ToString[Mod[Numerator[#] PowerMod[Denominator[#], -1, q61], q61]] & /@ law)
    |>, "RawJSON"];
    say["r = ", r, ", p = ", str[x], ": exact law in ", t, " s, sum = ", str[Total[law]]],
    {r, 2}, {x, {1/1000, 3/1000}}
];


(* ---- 3. numerical joint laws, the package's own routine ---- *)

Do[
    {t, law} = AbsoluteTiming[mix["demMixDistribution"][mix["demMixPlan"][models[r], {p -> ToExpression[x]}], ps["demBits"][models[r]], ps["demMixArithmetic"]["Real"]]];
    BinaryWrite[FileNameJoin[{out, "package-law-r" <> ToString[r] <> "-" <> x <> ".f64"}], law, "Real64", ByteOrdering -> -1];
    Close[FileNameJoin[{out, "package-law-r" <> ToString[r] <> "-" <> x <> ".f64"}]];
    say["r = ", r, ", p = ", x, ": numerical law in ", t, " s"],
    {r, 3}, {x, {"0.0005", "0.001", "0.003", "0.01"}}
];


(* ---- 4. logical failure ---- *)

(* The model with only the detectors in keep (1-based), rows left empty dropped. *)
project[a_Association, keep_List] := With[
    {dm = a["DetectorMatrix"][[All, keep]]},
    {rows = Select[Range[Length[dm]], MemberQ[dm[[#]], 1] || MemberQ[a["ObservableMatrix"][[#]], 1] &]},
    Join[a, <|"DetectorMatrix" -> dm[[rows]], "ObservableMatrix" -> a["ObservableMatrix"][[rows]],
        "HeraldMatrix" -> a["HeraldMatrix"][[rows]], "Probabilities" -> a["Probabilities"][[rows]],
        "Locations" -> a["Locations"][[rows]], "Detectors" -> Length[keep]|>]
];

(* The maximum-likelihood table frozen at p0, and its exact failure polynomial. *)
frozen[a_Association, p0_] := With[{table = ps["demMaximumLikelihoodTable"][a, p0]},
    {table, ps["demExactFailure"][a, table]}
];

(* The optimum straight from the exact law: the smaller of the two classes, summed. *)
optimum[law_List] := Total[Min /@ Partition[law, 2]];

logical = <||>;
report = <||>;
Do[
    With[{a = models[r]},
        Do[
            With[{f = frozen[a, p0]},
                logical[StringRiffle[{r, "frozen-p2", str[p0]}, "|"]] = str[Coefficient[f[[2]], p, 2]];
                logical[StringRiffle[{r, "opt", str[p0]}, "|"]] = str[f[[2]] /. p -> p0];
                report[{r, "frozen", p0}] = f[[2]];
                If[ r === 2,
                    logical[StringRiffle[{r, "pattern", str[p0]}, "|"]] = str[First[f[[1]]][[FromDigits["0110100001000000", 2] + 1]]]
                ];
                say["r = ", r, ", frozen at ", str[p0], ": failure ", N[f[[2]] /. p -> p0, 13], " at its own rate, ",
                    "optimum from the exact law ", N[optimum[exactLaws[{r, p0}]], 13],
                    ", equal exactly: ", (f[[2]] /. p -> p0) === optimum[exactLaws[{r, p0}]],
                    "; p^2 coefficient ", str[Coefficient[f[[2]], p, 2]], ", lowest power ", Exponent[f[[2]], p, Min]]
            ],
            {p0, {1/1000, 3/1000}}
        ];
        (* the optimum as p goes to 0: the table frozen at ever smaller rates *)
        With[{fs = frozen[a, #][[2]] & /@ {10^-6, 10^-9, 10^-12}},
            report[{r, "limit"}] = fs;
            logical[StringRiffle[{r, "opt-p2"}, "|"]] = str[Coefficient[Last[fs], p, 2]];
            say["r = ", r, ", p^2 coefficient of the table frozen at 10^-6, 10^-9, 10^-12: ", str[Coefficient[#, p, 2] & /@ fs]]
        ];
        If[ r === 2,
            With[{z = project[a, Complement[Range[16], {4, 6, 9, 11} + 1]]},
                Do[
                    With[{f = frozen[z, p0]},
                        logical[StringRiffle[{r, "optZ", str[p0]}, "|"]] = str[f[[2]] /. p -> p0];
                        report[{r, "frozenZ", p0}] = f[[2]];
                        say["r = 2, Z-check detectors only, frozen at ", str[p0], ": ", N[f[[2]] /. p -> p0, 13]]
                    ],
                    {p0, {1/1000, 3/1000}}
                ];
                With[{fs = frozen[z, #][[2]] & /@ {10^-6, 10^-9, 10^-12}},
                    logical[StringRiffle[{r, "optZ-p2"}, "|"]] = str[Coefficient[Last[fs], p, 2]];
                    say["r = 2, Z-check detectors only, p^2 coefficient frozen at 10^-6, 10^-9, 10^-12: ", str[Coefficient[#, p, 2] & /@ fs]]
                ]
            ]
        ]
    ],
    {r, 2}
];
Export[FileNameJoin[{out, "package-logical.json"}], logical, "RawJSON"];
Put[report, FileNameJoin[{out, "package-polynomials.m"}]];
say["done"];
