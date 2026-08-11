AppendTo[$Path,"/home/ykm/blade-clean/BLAddOns/BladeIBP"];
AppendTo[$Path,"/usr/local/src/fflow/finiteflow-master/mathlink"];
AppendTo[$LibraryPath,"/usr/local/src/fflow/finiteflow-master"];
If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName//SetDirectory;
<<BladeIBP.m;
<<FiniteFlow.m
<<topology.wl;
IntegralOrdering = 1;
CreateDirectory["results"];
Put[ZeroSectors[BLFSR212P],"results/zerosectors"];
If[NonZeroSectors[BLFSR212P]==={}, Print["this family is trivial."];Quit[]];

Module[{rank,maxdots,GetSectors,GetSeeds,cutposi,learn,maplearn,filters,prefix,famcount,selectedfiles,lirankmin,rawmasters},

rank=2;
maxdots=1;
GetSectors=Automatic;
cutposi=Position[{0, 0, 0, 0, 0},1]//Flatten;
learn={5 -> {1, 2}, 4 -> {1, 2}, 3 -> {1, 2}, _ -> {1, 2}};
maplearn=Map[{1,0}+#&,learn//Association]//Normal;
filters[learn_]:=Join[If[learn=!={},{If[-Plus@@Select[#[[2]],#<0&]>(Length@Select[#[[2]],#1>0&]/.learn)[[2]],False,True]&,
If[(Plus@@Select[#[[2]],#>0&]-Length@Select[#[[2]],#>0&])>(Length@Select[#[[2]],#1>0&]/.learn)[[1]],False,True]&},{}],
If[False,{If[(#[[2]][[cutposi]]=!=ConstantArray[1,Length[cutposi]]),False,True]&},{}]];
lirankmin[_]:=0;
GetSeeds["IBP"][sector_]:=GenSeeds[sector,{0,maxdots},0,rank,filters[learn]];
GetSeeds["LI"][sector_]:=GenSeeds[sector,{0,maxdots},lirankmin[sector],rank,filters[learn]];
GetSeeds["SR"][sector_]:=GenSeeds[sector,{0,0},0,rank,filters[learn]];
GetSeeds["Map"][sector_]:=GenSeeds[sector,{0,maxdots+1},0,rank,filters[maplearn]];
rawmasters=<|BL[BLFSR212P, {1, 1, 1, 1, 0}] -> {BL[BLFSR212P, {1, 1, 1, 1, 0}]}, BL[BLFSR212P, {0, 1, 0, 1, 1}] -> {BL[BLFSR212P, {0, 1, 0, 1, 1}]}, BL[BLFSR212P, {1, 0, 1, 0, 1}] -> {BL[BLFSR212P, {1, 0, 1, 0, 1}]}|>;
GetSeeds["SubSym"][sector_]:=Lookup[rawmasters,sector,{}];
GetSeeds["ExtMap"][sector_]:=GenSeeds[sector,{0,maxdots+1},0,rank];
FastGenIds[BLFSR212P,GetSeeds,"Directory"->"ibps","LaunchKernels"->8,"GetSectors"->GetSectors];
];

Module[{exints,usints,usZeroIntegrals},

exints = {BLInternalEX[1] -> BL[BLFSR212P, {1, 1, 1, 1, 0}], BLInternalEX[2] -> BL[BLFSR212P, {1, 0, 1, 0, 1}]};
Export["ibps/exints_def.m",exints];
Export["ibps/ids_BLFSR212P_exints.mx",(-#[[1]]+#[[2]])&/@exints,"MX"];
Export["ibps/ints_BLFSR212P_exints.mx",IntegralsIn[exints],"MX"];
usints = {BLInternalUS[1] -> -(BL[BLFSR212P, {1, 1, 1, 1, 0}]/s) - BL[BLFSR212P, {1, 1, 1, 2, 0}]/2 - BL[BLFSR212P, {1, 2, 1, 1, 0}]/2, BLInternalUS[2] -> -1/2*BL[BLFSR212P, {1, -1, 1, 0, 2}]/s - BL[BLFSR212P, {1, 0, 1, -1, 2}]/(2*s)};
Export["ibps/usints_def.m",usints];
Export["ibps/ids_BLFSR212P_usints.mx",(-#[[1]]+#[[2]])&/@usints,"MX"];
Export["ibps/ints_BLFSR212P_usints.mx",IntegralsIn[usints],"MX"];


If[!({s, eps}==={}),SerializeFastIds[FileNames["ibps/ids_BLFSR212P_*.mx"], {}, {s, eps}, "UserDefinedInts"->(First/@usints),"ExtraInts"->(First/@exints)]];
];
CloseKernels[];Pause[0.1];
Quit[];