(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[QECCodeQ]
PackageScope[QECDecoderQ]
PackageScope[QECDetectorModelQ]
PackageScope[QECCircuitQ]
PackageScope[$QECObjectHeads]
PackageScope[QECThresholdQ]
PackageScope[QECPseudothresholdReportQ]
PackageScope[qecObjectDataQ]
PackageScope[qecOrderRules]


(* WHAT EVERY QEC OBJECT SHARES, as the framework's own objects have it.
   - HQ for every head H.  An object whose data has the keys its head needs is marked valid the
     first time it evaluates, and HQ reads that mark.
   - obj["ValidQ"] and obj["AllProperties"].
   - An unknown property gives H::undefprop, and a known one with wrong arguments H::propargs.
     Both leave the call unevaluated.
   Code.wl is read first and the other files in the order of their names, so qecOrderRules puts the general rule after
   every named property once all of them are read. QEC.m calls it. *)

(* head -> {predicate, the keys a valid object carries} *)
$qecObjects = {
    QECCode -> {QECCodeQ, {"CheckMatrix", "Phases", "Qubits"}},
    QECDecoder -> {QECDecoderQ, {"Code", "Method"}},
    QECDetectorModel -> {QECDetectorModelQ, {"DetectorMatrix", "ObservableMatrix", "Probabilities"}},
    QECThreshold -> {QECThresholdQ, {"Method", "Value"}},
    QECPseudothresholdReport -> {QECPseudothresholdReportQ, {"Value", "Code", "Noise"}},
    QECCircuit -> {QECCircuitQ, {"Kind", "Instructions", "Qubits"}}
};

$QECObjectHeads = Keys[$qecObjects];

SetAttributes[qecObjectDataQ, HoldFirst];
qecObjectDataQ[_[a_Association ? AssociationQ], keys_List] := AllTrue[keys, KeyExistsQ[a, #] &]
qecObjectDataQ[___] := False

(* the rules that pass q first, the others after them, each in its own order *)
rulesFirst[rules_List, q_] := Join[Select[rules, q], Select[rules, ! q[#] &]]

$undefpropTemplate = "`1` is not a property of `2`. Use obj[\"Properties\"] for the list.";
$propargsTemplate = "The property `1` of HEAD does not take the arguments `2`.";

(* The message for a property call no rule took: propargs when the object has the
   property, undefprop otherwise.  The three properties every object has are known
   without asking the object, so a call of "Properties" never comes back here. *)
qecPropertyMessage[h_, obj_, prop_String, args_List] := If[
    MemberQ[{"Properties", "AllProperties", "ValidQ"}, prop] ||
        MemberQ[Replace[obj["Properties"], Except[_List] -> {}], prop],
    Message[MessageName[h, "propargs"], prop, args],
    Message[MessageName[h, "undefprop"], prop]
]

Scan[
    Function[rule, With[{h = First[rule], q = rule[[2, 1]], keys = rule[[2, 2]]},

        q[obj_h] := System`Private`HoldValidQ[obj] || qecObjectDataQ[obj, keys];
        q[___] := False;

        obj_h /; System`Private`HoldNotValidQ[obj] && qecObjectDataQ[obj, keys] := System`Private`HoldSetValid[obj];

        obj_h["ValidQ"] := q[obj];
        h[a_Association]["AllProperties"] := Union[h[a]["Properties"], {"Properties", "AllProperties", "ValidQ"}];

        MessageName[h, "undefprop"] = StringReplace[$undefpropTemplate, "`2`" -> SymbolName[h]];
        MessageName[h, "propargs"] = StringReplace[$propargsTemplate, "HEAD" -> SymbolName[h]];
        h[a_Association][prop_String, args___] /; (qecPropertyMessage[h, h[a], prop, {args}]; False) := Null
    ]],
    $qecObjects
];

(* N leaves these as they are, since their matrices and counts are whole numbers.  Their results can be made decimal. *)
SetAttributes[{QECCode, QECCircuit, QECDetectorModel, QECDecoder}, NHoldAll];

(* A rule whose property is a pattern is not always placed after the named ones, and the
   catch-all would then speak before a named property is tried.  Moving it to the end of
   every head's rules keeps the message for the properties that do not exist. *)
qecCatchAllQ[rule_] := ! FreeQ[rule, qecPropertyMessage]


(* The rules acceptEitherSpelling (Code.wl) adds go before each function's own rules:
   a list in the public spelling is a List too, and an instr_List rule ordered first
   would take it for a list of tuples. *)
spellingRuleQ[rule_] := ! FreeQ[First[rule], Verbatim[_Rule]]
qecOrderRules[] := (
    Scan[(SubValues[#] = rulesFirst[SubValues[#], ! qecCatchAllQ[#] &]) &, $QECObjectHeads];
    Scan[(DownValues[#] = rulesFirst[DownValues[#], spellingRuleQ]) &, $eitherSpellingFunctions]
)
