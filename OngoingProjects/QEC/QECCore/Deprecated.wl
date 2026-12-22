(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[deprecated]


(* ============================================================================ *)
(* A deprecated name calls the function that does its job and, the first time  *)
(* in a session, says what to write instead.  Once, so that a loop over many    *)
(* calls prints one warning; per session, so that reloading the package warns   *)
(* again.                                                                       *)
(*                                                                              *)
(* QECCatState, QECPauliMeasurement, QECErrorCorrection, QECExtendedRectangle   *)
(* and QECFaultTolerantCircuit each call their builder through                  *)
(* deprecated[old, new], with the QECCircuit form as new.                       *)
(* ============================================================================ *)

General::qecdeprecated = "`1` is deprecated and will be removed in the next release; use `2` instead.";

$deprecationWarned = <||>;

SetAttributes[deprecated, HoldFirst];
deprecated[old_Symbol, new_String] := If[
    ! KeyExistsQ[$deprecationWarned, SymbolName[Unevaluated[old]]],
    $deprecationWarned[SymbolName[Unevaluated[old]]] = True;
    Message[MessageName[old, "qecdeprecated"], HoldForm[old], new]
]
