#!/usr/bin/env wolframscript

(* Runs every example of the documentation pages, in order, one fresh kernel for each page, and
   compares each result with the one printed below the example.

     wolframscript -file docs/validate.wls page.md          compare
     wolframscript -file docs/validate.wls page.md write    write the results into the page

   An example is a block that opens with ```wl.  Its result is the block that follows, opened with
   ```text, or a picture, ![words](img/name.png).  An example that ends with a semicolon has no result.
   The first example loads the package; the folder it names is replaced by the one this file is in. *)

$repo = ParentDirectory[AbsoluteFileName[DirectoryName[$InputFileName]], 3];
$page = AbsoluteFileName[$ScriptCommandLine[[2]]];
$write = Last[$ScriptCommandLine] === "write";
say[text__] := WriteString["stdout", text, "\n"];

(* The page as a list of prose and example[code, result as printed, name of the picture] *)
$parts = StringSplit[Import[$page, "Text"],
    RegularExpression["(?s)```wl\\n(.*?)\\n```(?:\\n\\n```text\\n(.*?)\\n```|\\n\\n(!\\[[^\\]]*\\]\\(img/([^)]*)\\)))?"] :>
        example["$1", "$2", "$3", "$4"]];

pictureQ[r_] := MatchQ[r, _Graphics | _Legended | _Graph | _Graphics3D | _Image | _GraphicsGrid | _GraphicsRow]

(* A result as text: tables in columns, failures by their name, everything else as input *)
shown[f_Failure] := "Failure[\"" <> f["Tag"] <> "\", ...]"
shown[r : _TableForm | _Column | _Grid] := StringTrim[StringReplace[ToString[r, OutputForm, PageWidth -> Infinity], "\n" .. -> "\n"], "\n" ..]
shown[r_] := ToString[r, InputForm, PageWidth -> 110, CharacterEncoding -> "UTF-8"]
trimmed[text_] := StringRiffle[StringTrim[StringSplit[text, "\n", All], WhitespaceCharacter .. ~~ EndOfString], "\n"]

(* The value of a piece of code and the text of its messages *)
evaluate[code_] := Module[{file = CreateFile[], stream, value, text},
    stream = OpenWrite[file, PageWidth -> Infinity];
    value = Block[{$Messages = {stream}}, ToExpression[StringReplace[code, "\"/path/to/QuantumFramework\"" -> ToString[$repo, InputForm]]]];
    Close[stream]; text = StringTrim[ReadString[file] /. EndOfFile -> ""]; DeleteFile[file];
    {value, text}
]

picture[r_] := UsingFrontEnd[Rasterize[Style[r, LightDark -> "Light"], "Image", ImageResolution -> 144, Background -> White]]

(* Two pictures are the same when they have the same size and nearly the same pixels *)
sameImageQ[file_, image_] := FileExistsQ[file] && With[{old = Import[file]},
    ImageDimensions[old] === ImageDimensions[image] && ImageDistance[old, image, DistanceFunction -> "MeanSquaredEuclideanDistance"] < 10^-3]

$count = 0; $wrong = 0;
run[part_String] := part
run[example[code_, printed_, line_, name_]] := Module[{time, value, messages, file, result, right},
    $count++;
    {time, {value, messages}} = AbsoluteTiming[evaluate[code]];
    file = FileNameJoin[{DirectoryName[$page], "img", name}];
    result = Which[
        pictureQ[value] && name === "", "a picture without a name",
        pictureQ[value], "",
        value === Null, messages,
        True, trimmed[StringRiffle[DeleteCases[{messages, shown[value]}, ""], "\n"]]];
    right = If[pictureQ[value] && name =!= "",
        With[{image = picture[value]}, If[$write, Export[file, image]; True, sameImageQ[file, image]]],
        name === "" && result === printed];
    If[! right, $wrong++];
    say["[", ToString[$count], "] ", If[right, "same", If[$write, "WRITTEN", "DIFFERENT"]], "  ", ToString[Round[time, 0.1]], " s  ", StringTake[StringReplace[code, "\n" -> " "], UpTo[90]]];
    If[! right, say["  now:     ", StringTake[result, UpTo[1500]]]; If[! $write, say["  printed: ", StringTake[printed, UpTo[1500]]]]];
    "```wl\n" <> code <> "\n```" <> Which[line =!= "", "\n\n" <> line, result === "", "", True, "\n\n```text\n" <> result <> "\n```"]
]

$new = StringJoin[run /@ $parts];
If[$write, Export[$page, $new, "Text", CharacterEncoding -> "UTF-8"]];
say[FileNameTake[$page], ": ", ToString[$count], " examples, ", ToString[$wrong], If[$write, " written", " different"]];
Exit[If[$wrong > 0 && ! $write, 1, 0]];
