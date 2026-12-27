(* Each streamed record is {exact coefficient, positive pairs, numerator pairs}.
   Pair labels start at 1. Repetition represents a higher numerator power. *)
BeginPackage["Correlator14`"]
CorrelatorTerms::usage = "CorrelatorTerms[loop, count] reads a finite prefix. IncludeZeroGraphs -> True includes vanishing coefficients through loop 13."
IncludeZeroGraphs::usage = "IncludeZeroGraphs specifies whether zero coefficients are included."
CorrelatorTerms::read = "Could not read the local data. `1`"
CorrelatorPython::usage = "CorrelatorPython is the path to the Python interpreter used by CorrelatorTerms."
Begin["`Private`"]
reader = FileNameJoin[{DirectoryName[$InputFileName],"correlator.py"}];
CorrelatorPython = "python3";
Options[CorrelatorTerms] = {IncludeZeroGraphs -> False};
CorrelatorTerms[l_Integer, n_Integer:10, OptionsPattern[]] /; 1<=l<=14 && n>0 :=
 Module[{run, lines},
  run = RunProcess[Join[{CorrelatorPython,"-B",reader,"export",ToString[l],
        "--format","wl","--limit",ToString[n]},If[TrueQ[OptionValue[IncludeZeroGraphs]],{"--include-zero"},{}]]];
  If[run["ExitCode"]=!=0,Message[CorrelatorTerms::read,run["StandardError"]];Return[$Failed]];
  lines = StringSplit[run["StandardOutput"],"\n"];
  If[!AllTrue[lines,StringMatchQ[#,RegularExpression["[-0-9{},/]+"]]&],Return[$Failed]];
  ToExpression /@ lines]
End[]
EndPackage[]
