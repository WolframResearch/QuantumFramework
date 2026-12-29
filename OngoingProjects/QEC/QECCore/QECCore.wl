(* ::Package:: *)

(* Loader for the rebuilt QEC core.

   During the rebuild these files live in OngoingProjects/QEC/QECCore/ and are
   read with a plain Get, so that a test cycle costs nothing.  They are written to
   move verbatim into QuantumFramework/Kernel/QEC/ once the core is clean, at
   which point this loader is replaced by the paclet's own and the contexts are
   registered in PacletInfo.wl. *)

Module[{dir = DirectoryName[$InputFileName]},
    Get[FileNameJoin[{dir, #}]] & /@ {
        "GF2.wl",
        "Pauli.wl",
        "Gate.wl",
        "Code.wl",
        "Structure.wl",
        "Syndrome.wl",
        "Encoder.wl",
        "Circuit.wl",
        "Gadget.wl",
        "Constructions.wl",
        "Families.wl",
        "Noise.wl",
        "ErrorRate.wl",
        "DetectorModel.wl",
        "Cat.wl",
        "Measurement.wl",
        "ErrorCorrection.wl",
        "Register.wl",
        "Transversal.wl",
        "FaultTolerant.wl",
        "Operational.wl",
        "WeightEnumerator.wl",
        "CliffordHierarchy.wl",
        "Transform.wl",
        "Posterior.wl",
        "Memory.wl",
        "Matching.wl",
        "Decoder.wl",
        "Pseudothreshold.wl",
        "Magic.wl",
        "ExRec.wl",
        "Malignant.wl",
        "Threshold.wl",
        "Stim.wl",
        "StimImport.wl",
        "QECCircuit.wl",
        "Bosonic.wl",
        "Objects.wl",
        "Cache.wl"
    }
]
