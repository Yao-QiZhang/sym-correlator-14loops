(* ::Package:: *)

(*******************************************************************************************************)
(*******************************************************************************************************)
(*
   Database and Tools for Planar 4-Point Amplitudes/Correlators in sYM through 13-Loops
    Extended to 13 loops (17 points) from the 12-loop package of:
    "The Four-Point Correlator of Planar sYM at Twelve Loops"
       by Jacob Bourjaily, Song He, Canxin Shi, and Yichao Tang
               [arXiv:2503.15593].
*)
(*******************************************************************************************************)
(*******************************************************************************************************)


BeginPackage["CorrelatorTools`"]
Begin["Global`"]


(* ::Section:: *)
(*General Purpose Code*)


niceTime[timeInSec_]:=If[timeInSec<($TimeUnit/100)||Not[NumericQ[timeInSec]]||Precision[timeInSec]==0,"",Block[{measure=Select[Transpose[{(Quotient[Mod[timeInSec,#1],#2]&@@@Partition[{timeInSec 10,3.15569277216`*^7,3600*24.,3600.,60.,1.,10^-3,10.^-6,10.^-9},2,1]),{" years"," days"," hours"," minutes"," seconds"," ms"," \[Mu]s"," ns"}}],#[[1]]>0&]},If[Length[measure]>0,Row[Row[#,""]&/@measure[[1;;Min[2,Length[measure]]]],", "],""]]];

memory:=Block[{used=MemoryInUse[],used2=MemoryInUse[$FrontEnd],unitRules=Thread[Rule[Range[0,5],{"bytes","kB","MB","GB","TB","PB"}]],unit},unit=Floor[Log[Power[2,10],#]]&/@{used,used2};Row[{Row[{(Round[100used/(Power[Power[2,10],unit[[1]]])]/100.),(unit[[1]]/.unitRules)},Spacer[1]],Spacer[10],Row[{"("<>ToString[Round[100used2/(Power[Power[2,10],unit[[2]]])]/100.],(unit[[2]]/.unitRules),"for FrontEnd)"},Spacer[0]]}]]

byteCount[expression_]:=Module[{rawCount=ByteCount[expression],scale},scale=Floor[Log[Power[2,10],rawCount]];Row[{If[scale>0,Round[100rawCount/Power[2,10 scale]]/100.,rawCount],(scale/.{0->"B",1->"kB",2->"MB",3->"GB",4->"TB",6->"PB"})},Spacer[1]]];

randomPermutation[n_Integer]/;n>=1:=Nest[Join[#,(RandomInteger[{1,n-Length[#]},{1}]/.Thread[Rule[Range[n-Length[#]],Complement[Range[n],#]]])]&,{},n];randomPermutation[list_List]:=list[[randomPermutation[Length[list]]]];




(* ::Section:: *)
(*Local Correlation Function Data (for non-vanishing Contributions through 13 Loops)*)


(*Note: this directory can be re-directed to any source.*)
localDataDirectory=FileNameJoin[{DirectoryName[$InputFileName/.{"" :> NotebookDirectory[]}],"local_data"}];

correlatorChunkFiles[loop_Integer]:=SortBy[
  FileNames["correlator_contributions_"<>ToString[loop]<>"_*.txt",localDataDirectory],
  ToExpression[First[StringCases[FileBaseName[#],NumberString~~EndOfString]]]&
];

correlatorChunkCount[loop_Integer]:=Module[{single=FileNameJoin[{localDataDirectory,"correlator_contributions_"<>ToString[loop]<>".txt"}]},
  If[FileExistsQ[single],1,Length[correlatorChunkFiles[loop]]]
];

checkLocalData:=Module[{missingSingle,chunks12,chunks13},
  If[Not[DirectoryQ[localDataDirectory]],
    Print["Local data directory not found: ",localDataDirectory];
    Return[$Failed]
  ];
  missingSingle=Select[Range[11],Not[FileExistsQ[FileNameJoin[{localDataDirectory,"correlator_contributions_"<>ToString[#]<>".txt"}]]]&];
  chunks12=correlatorChunkFiles[12];
  chunks13=correlatorChunkFiles[13];
  If[Length[missingSingle]===0 && Length[chunks12]===12 && Length[chunks13]>0,
    Print["All local correlator files through 13 loops are in place (12-loop chunks: 12, 13-loop chunks: ",Length[chunks13],")."];,
    Print["Warning: some local files may be missing. Missing 1..11 loops: ",missingSingle,", 12-loop chunks found: ",Length[chunks12],", 13-loop chunks found: ",Length[chunks13]];
  ];
];


(* ::Section:: *)
(*General Graph-Theoretic Tools*)


(*Conversion from graph data encoded as "dial lists" into edge lists*)
dialsToEdges[dialList_List]:=Module[{edgeRules,fullEdgeList},(Join@@(Function[{v,dials},{v,#}&/@Select[dials,OrderedQ[{v,#}]&]]@@@(Transpose[{Sort[DeleteDuplicates[Flatten[dialList]]],dialList}][[1;;-2]])))];

(*Conversion from graph data encoded as "dial lists" into oriented lists of faces*)
dialsToFaces[dialsList_List]:=Module[{dials=dialsList,edgeRules,fullEdgeList},edgeRules=Join@@Function[{a,b},Rule[{#1,a},{a,#2}]&@@@Partition[b,2,1,1]]@@@Transpose[{Sort[DeleteDuplicates[Flatten[dials]]],dials}];fullEdgeList=edgeRules[[All,1]];edgeRules=Association[edgeRules];GatherBy[Sort[DeleteDuplicates[Function[{start},(Function[{term},Sort[Partition[Reverse@term,Length[term],1,1]][[1]]]@DeleteDuplicates[Join@@NestWhile[Append[#,(#[[-1]]/.edgeRules)]&,{start},Length[DeleteDuplicates[#]]==Length[#]&]])]/@fullEdgeList]],Length]];



(* ::Section:: *)
(*Extracting Compressed Correlator Contribution Data*)


(*Extracting compressed contribution data from local data directory*)
correlatorGraphStrings[loop_Integer]/;FileExistsQ[(localDataDirectory<>"/correlator_contributions_"<>ToString[loop]<>".txt")]:=correlatorGraphStrings[loop]=Uncompress[First[ReadList[(localDataDirectory<>"/correlator_contributions_"<>ToString[loop]<>".txt"),String]]];

correlatorGraphStrings[loop_Integer,part_Integer]/;FileExistsQ[(localDataDirectory<>"/correlator_contributions_"<>ToString[loop]<>"_"<>ToString[part]<>".txt")]:=Uncompress[First[ReadList[(localDataDirectory<>"/correlator_contributions_"<>ToString[loop]<>"_"<>ToString[part]<>".txt"),String]]];

correlatorGraphStrings[12]:=If[Length[correlatorChunkFiles[12]]===12,correlatorGraphStrings[12]=Join@@(Uncompress[First[ReadList[#,String]]]&/@correlatorChunkFiles[12])];

(*Note: loading all 13-loop strings at once requires tens of GB of Mathematica heap; prefer correlatorGraphStrings[13, part] or streaming coefficientCounts[13].*)
correlatorGraphStrings[13]:=If[Length[correlatorChunkFiles[13]]>0,Join@@(Uncompress[First[ReadList[#,String]]]&/@correlatorChunkFiles[13])];

planarGraphStrings[loop_Integer]/;FileExistsQ[(localDataDirectory<>"/planar_graph_data_"<>ToString[loop]<>".txt")]:=planarGraphStrings[loop]=Uncompress[First[ReadList[(localDataDirectory<>"/planar_graph_data_"<>ToString[loop]<>".txt"),String]]];


(* ::Section:: *)
(*Interpreting Encoded Graph Data from Strings*)


graphDials[graphString_String]:=Characters/@StringSplit[StringSplit[StringSplit[graphString,"%"][[-1]],"|"][[1]],","];graphDials[{graphStrings__String}]:=graphDials/@{graphStrings};

graphEdges[graphString_String]:=Module[{dials=graphDials[graphString]},If[Head[dials]===List,dialsToEdges[dials],{}]];graphEdges[{graphStrings__String}]:=graphEdges/@{graphStrings};

graphNumerators[graphString_String]:=Function[{numString},Module[{groups=StringSplit[numString,","],anchors,connections},If[Length[groups]==1,{},{anchors,connections}=({Characters[#[[1]]],#[[2;;-1]]}&@groups);If[Not[Length[anchors]===Length[connections]],"?",Sort@(Join@@(Function[{a,b},Sort[{a,#}]&/@Characters[b]]@@@Transpose[{anchors,connections}]))]]]]/@StringSplit[Last[StringSplit[Last[StringSplit[graphString,"%"]],"|"]],";"];graphNumerators[{graphStrings__String}]:=graphNumerators[#]&/@{graphStrings};

graphFaces[graphString_String]:=dialsToFaces[graphDials[graphString]];graphFaces[{graphStrings__String}]:=graphFaces/@{graphStrings};

fGraphs[graphString_String]:=Module[{numberRule={},edges=graphEdges[graphString],nums=graphNumerators[graphString]},Times@@@(x@@@#&/@(nums/.numberRule))/(Times@@x@@@(edges/.numberRule))];fGraphs[{graphStrings__String}]:=fGraphs/@{graphStrings};

coefficientDecodingRule=Association[Join[
  Thread[Rule[
    {"a","b","c","d","e","f","g","h","i","j","k","l","m","n","o","p","q","r","s","t","u","v","w","x","y","z","(","[","!","+","$","A","B","C","D","E","F","G","H","I","J","K","L","M","N","O","P","Q","R","S","T","U","V","W","X","Y","Z",")","]","'","-","*"},
    {1,2,1/2,3/2,5,1/4,3/4,5/4,7/4,5/2,9/4,14,4,3,11/4,1/8,3/8,5/8,7/8,9/8,11/8,13/8,17/8,15/8,19/8,21/8,17/4,7/2,13/4,15/4,27/8,-1,-2,-(1/2),-(3/2),-5,-(1/4),-(3/4),-(5/4),-(7/4),-(5/2),-(9/4),-14,-4,-3,-(11/4),-(1/8),-(3/8),-(5/8),-(7/8),-(9/8),-(11/8),-(13/8),-(17/8),-(15/8),-(19/8),-(21/8),-(17/4),-(7/2),-(13/4),-(15/4),-(27/8)}
  ]],
  Thread[Rule[ToString/@Range[0,7],{0,25/8,23/8,33/8,-(9/2),57/8,-10,-42}]],
  (*14 additional nonzero coefficient codes entering at 13 loops (17 points):*)
  Thread[Rule[
    {"8","9","<","{","/","=","~","@","#","?","^",">","_","}"},
    {29/8,31/8,35/8,9/2,19/4,11/2,6,-(23/8),-(25/8),-(29/8),-(33/8),-(35/8),-(19/4),-6}
  ]]
]];

graphCoefficients[graphString_String]:=(Characters[StringSplit[Last[StringSplit[graphString,"%"]],"|"][[2]]]/.coefficientDecodingRule);graphCoefficients[{graphStrings__String}]:=graphCoefficients/@{graphStrings};

(*Chunk-streaming tally so 12- and 13-loop tallies run in bounded memory*)
coefficientCounts[loopNumber_Integer]/;(1<=loopNumber<=13):=coefficientCounts[loopNumber]=Module[
  {single=FileNameJoin[{localDataDirectory,"correlator_contributions_"<>ToString[loopNumber]<>".txt"}],files,merged},
  files=If[FileExistsQ[single],{single},correlatorChunkFiles[loopNumber]];
  merged=Merge[
    Function[{fp},
      Module[{strs=Uncompress[First[ReadList[fp,String]]],chars},
        chars=Flatten[Characters[StringSplit[Last[StringSplit[#,"%"]],"|"][[2]]]&/@strs];
        KeyMap[#/.coefficientDecodingRule&,Counts[chars]]
      ]
    ]/@files,
    Total
  ];
  SortBy[Normal[merged]/.Rule->List,{-#[[2]],Abs[#[[1]]]}&]
];


(* ::Section:: *)
(*Graph Drawing and Canonicalization*)


denominatorGraph[graphString_String]:=Module[{edges=graphEdges[graphString]},PlanarGraph[UndirectedEdge@@@edges,VertexLabels->Automatic]];denominatorGraph[{graphStrings__String}]:=denominatorGraph/@{graphStrings};

baseGraphAutomorphisms[graphString_String]:=Module[{verts=Sort[DeleteDuplicates[Flatten[graphDials[graphString]]]],base=denominatorGraph[graphString]},Thread[Rule[verts,#]]&/@(verts/.FindGraphIsomorphism[base,base,All])];baseGraphAutomorphisms[{graphStrings__String}]:=baseGraphAutomorphisms/@{graphStrings};

graphAutomorphisms[graphString_String]:=Module[{graphs=decoratedGraphs[graphString],verts=Sort[DeleteDuplicates[Flatten[graphDials[graphString]]]]},(Thread[Rule[verts,#]]&/@(verts/.FindGraphIsomorphism[#,#,All]))&/@graphs];graphAutomorphisms[{graphStrings__String}]:=graphAutomorphisms/@{graphStrings};

graphSymmetryFactors[graphString_String]:=Length/@graphAutomorphisms[graphString];graphSymmetryFactors[{graphStrings__String}]:=graphSymmetryFactors/@{graphStrings};

decoratedGraphs[graphString_String]:=Module[{denEdges=Sort/@graphEdges[graphString],nums=Sort/@#&/@graphNumerators[graphString],parsedEdgeData},parsedEdgeData=Function[{num},{#1,Abs[#2]}&@@@DeleteCases[{#[[1,1]],Total[#[[All,2]]]}&/@GatherBy[Join[{#,1}&/@denEdges,{#,-Count[num,#]-1}&/@DeleteDuplicates[num]],First],{x_,0}]]/@nums;Graph[UndirectedEdge@@@#]&/@Function[{multi},Join@@(Function[{no},If[Last[multi[[no]]]===1,{First[multi[[no]]]},Partition[RotateLeft[Join[Reverse@multi[[no,1]],e[no,#]&/@Range[multi[[no,2]]]]],2,1]]]/@Range[Length[multi]])]/@(parsedEdgeData)];decoratedGraphs[{graphStrings__String}]:=decoratedGraphs/@{graphStrings};

decoratedGraphs[fGraphExpression_]/;Not[Head[fGraphExpression]===List]:=Module[{parsedEdges=DeleteCases[{#[[1,1]],Total[#[[All,2]]]}&/@GatherBy[(fGraphExpression)/.Times->List/.{Power[x[q__],z_]:>{Sort[{q}],-z},x[q__]:>{Sort[{q}],-1}},First],{x_,0}],multi},multi=If[Length[Select[parsedEdges,Last[#]>1&]]==0,Join[Select[parsedEdges,Last[#]===1&],{#1,Abs[#2]+1}&@@@Select[parsedEdges,Last[#]<0&]],Join[Select[parsedEdges,Last[#]===1&],{#1,2Abs[#2]}&@@@Select[parsedEdges,Last[#]<0&],{#1,2Abs[#2]-1}&@@@Select[parsedEdges,Last[#]>1&]]];Graph[UndirectedEdge@@@(Join@@(Function[{no},If[Last[multi[[no]]]===1,{First[multi[[no]]]},Partition[RotateLeft[Join[Reverse@multi[[no,1]],e[no,#]&/@Range[multi[[no,2]]]]],2,1]]]/@Range[Length[multi]]))]];decoratedGraphs[{fGraphExpressions__}]:=decoratedGraphs/@{fGraphExpressions};

canonicalGraphs[graphString_String]:=CanonicalGraph/@decoratedGraphs[graphString];canonicalGraphs[{graphStrings__String}]:=canonicalGraphs/@{graphStrings};

equivalentIntegrandsQ[fGraphExpressionA_,fGraphExpressionB_]:=SameQ@@(CanonicalGraph/@(decoratedGraphs/@{fGraphExpressionA,fGraphExpressionB}));

showContributions[graphString_String]:=Module[{denGraph=denominatorGraph[graphString],numList=graphNumerators[graphString],coords},coords=Thread[Rule[VertexList[denGraph],(VertexCoordinates/.AbsoluteOptions[denGraph])]];Function[{nums},Module[{padding=Join[Join[#]&@Select[DeleteDuplicates@nums,OddQ[Count[nums,#]]&]]},Graph[Join[EdgeList[denGraph],DirectedEdge@@@Join[padding],UndirectedEdge@@@Join[nums]],VertexLabels->Automatic,VertexCoordinates->coords,EdgeStyle->(Join[UndirectedEdge@@#->{Dashed,Red,Thick}&/@nums,DirectedEdge@@#->Opacity[0]&/@padding]),ImageSize->200,GraphLayout->"SpringElectricalEmbedding"]]]/@(numList)];showContributions[{graphStrings__String}]:=showContributions/@{graphStrings};



(* ::Subsection:: *)
(*Contributions to Amplitudes*)


fourCycles[graphString_String]:=If[Length[StringSplit[First[StringSplit[graphString,"|"]],","]]>5,Module[{faces=graphFaces[graphString],autos=graphAutomorphisms[graphString]},faces={Select[faces,Length[First[#]]==3&],Select[faces,Length[First[#]]==4&]};faces=Join[If[Length[faces[[1]]]==0,{},Function[{a,b},Sort[Partition[(Partition[#,2,1,1]&/@{a,b})/.({{q___,{r1_,r2_},s___},{t___,{r2_,r1_},u___}}:>{s,q,u,t}[[All,1]]),4,1,1]][[1]]]@@@Select[Subsets[faces[[1,1]],{2}],Length[Intersection@@#]==2&]],If[faces[[2]]==={},{},faces[[2,1]]]];Function[{auto},DeleteDuplicates[faces,Sort[Sort/@(#1/.auto)][[1]]===Sort[Sort/@(#2/.auto)][[1]]&]]/@autos],{{Alphabet[][[1;;4]]}}];fourCycles[{graphStrings__String}]:=fourCycles/@{graphStrings};

dciProjections[graphString_String]:=Module[{base=Times@@(x@@@graphEdges[graphString]),argList,nums=Times@@@(x@@@#&/@graphNumerators[graphString]),faces=fourCycles[graphString]},argList=Sort[DeleteDuplicates[Join@@graphEdges[graphString]]];(Function[{direct,face},Module[{newRule=Thread[Rule[DeleteDuplicates[Join[face,argList]],Join[Range[4],Alphabet[][[1;;Length[argList]-4]]]]]},(direct/.x[q__]:>x@@Sort[({q}/.newRule)])]]@@@#&/@(Transpose/@Transpose[{(nums*(Function[{face},Module[{factor=Times@@Join[x@@@Sort/@Partition[face,2,1,1],x@@@(Sort/@(Partition[face,3,1,1][[All,{1,-1}]]))]},factor]]/@#&/@faces)/base),faces}]))];dciProjections[{graphStrings__String}]:=dciProjections/@{graphStrings};



checkLocalData


End[]
EndPackage[]
