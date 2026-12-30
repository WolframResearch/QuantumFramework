(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECClearCache]

PackageScope[$QECMemoisedFunctions]
PackageScope[qecMemoKey]


(* MEMOISATION.  Derived properties of a code (standard form, logical operators, distance,
   decoder table, encoder) are each computed once and kept in the DownValues of the internal
   functions, keyed by the code's association.  A reload of a file leaves these answers in place,
   and they outrank its new general rules: QECClearCache[] drops them and keeps the definitions. *)

(* The store every memoised function goes through:  f[a_] := qecMemoKey[f[a]] = rhs.
   It keeps the answer only while the framework's property cache is on, so
   Block[{$QuantumFrameworkPropCache = False}, ...] turns off the QEC layer's caching
   together with the framework's, as QuantumState and QuantumOperator do.  Set holds
   its left side, so the key reaches the upvalue as written, with the arguments
   already substituted. *)
qecMemoKey /: Set[qecMemoKey[key_], value_] :=
    If[ TrueQ[Wolfram`QuantumFramework`PackageScope`$QuantumFrameworkPropCache], key = value, value]

QECClearCache::usage = "QECClearCache[] clears the memoised results of the QEC core (standard forms, logical operators, distances, decoder tables, encoders). Definitions are left intact. Call it after reloading the package during development, or to release memory held by cached results.";

(* Every function that caches its result on the code's data association. *)
$QECMemoisedFunctions := {
    codeBasis, codeSpanData, codeStandardForm, cssForm,
    codeLogicalVectors, codeMinimumLogical, codeSwapped, codeSyndromeTable,
    codeDecoderToWeight, codeEncodingGates, codeCircuitInstructions,
    codeLabelMatrix, codeDetectorModel, demRowKeys, demGroups,
    classRepresentatives, codeCosetRepresentatives,
    codeMinimumWeightDecoder, codeLogicalWires,
    gateTable, blockCode, blockLogicals,
    transversalCliffordWords, transversalGateNames, catFaultTolerantQ,
    ftGateWord, codeExtraction, magicWire, magicGate,
    codeEncoderMatrix, codeSyndromeProjectors, codeLogicalClassPaulis, demExactReport,
    codeStabilizerGroup, hierarchyPaulis, demMatchingGraph,
    exRecMalignantCounts, exRecMalignantSingles, blockTables, cssCorrectionTable, correctionResidualWeights, hadamardIsLogicalQ,
    demRestrictBasis, demMaximumLikelihoodData, demRunDecision, frameSensitivities, heraldOperator,
    bosonicElement, bosonicNorm,
    matchingEdgePairs, matchingGraph, genericNumber, realForRealsQ, whtHadamardBlock
};

(* A cached answer is a rule whose left-hand side holds no pattern: its arguments
   are literal.  Every defining rule carries one, so this keeps them all. *)
cachedRuleQ[rule_] := FreeQ[First[rule], Pattern | Blank | BlankSequence | BlankNullSequence]

QECClearCache[] := Total[
    Function[f,
        With[
            {kept = DeleteCases[DownValues[Evaluate[f]], _ ? cachedRuleQ]},
            {dropped = Length[DownValues[Evaluate[f]]] - Length[kept]},
            DownValues[Evaluate[f]] = kept;
            dropped
        ]
    ] /@ $QECMemoisedFunctions
]
