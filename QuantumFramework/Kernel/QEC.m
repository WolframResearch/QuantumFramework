(* ::Package:: *)

(* Reads all files of the QEC package once, Code.wl first because it starts the list that the
   others add to, then puts the general rules after the named ones. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "QEC", "Code.wl"}]]

Wolfram`QuantumFramework`QEC`PackageScope`qecOrderRules[]
