
Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

$qecProject = FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC"
}];

Get[FileNameJoin[{$qecProject, "QECCore", "QECCore.wl"}]];

(* With one readout scored, maximum likelihood weighs the classes that agree on that
   readout together.  The Steane code is symmetric under exchange of X and Z, so
   under depolarizing noise both readouts fail equally often, and less often than
   the readout of the most probable whole class would. *)
VerificationTest[
    With[{x = QECLogicalErrorRate[QECCode["SteaneCode"], QECNoiseModel["Depolarizing"[qecP]], "Basis" -> "X"],
          z = QECLogicalErrorRate[QECCode["SteaneCode"], QECNoiseModel["Depolarizing"[qecP]], "Basis" -> "Z"]},
        {Expand[x - z], Coefficient[z, qecP, 2]}],
    {0, 28/3},
    TestID -> "QEC-11-single-readout-likelihood-is-symmetric"
]
