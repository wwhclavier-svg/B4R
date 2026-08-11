AppendTo[$Path,"/tmp/blade/BLAddOns/BladeIBP"];
AppendTo[$Path,"/tmp/finiteflow/mathlink"];
AppendTo[$LibraryPath,"/tmp/finiteflow"];
If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName//SetDirectory;
<<BladeIBP.m;
<<FiniteFlow.m
<<topology.wl;
IntegralOrdering = 1;
CreateDirectory["results"];
Put[ZeroSectors[BLFTri],"results/zerosectors"];
If[NonZeroSectors[BLFTri]==={}, Print["this family is trivial."];Quit[]];

Module[{rank,maxdots,GetSectors,GetSeeds,cutposi,learn,maplearn,filters,prefix,famcount,selectedfiles,lirankmin,rawmasters},

rank=2;
maxdots=1;
GetSectors=Automatic;
cutposi=Position[{0, 0, 0},1]//Flatten;
learn={3 -> {1, 2}, 2 -> {1, 2}, 1 -> {1, 2}, _ -> {1, 2}};
maplearn=Map[{1,0}+#&,learn//Association]//Normal;
filters[learn_]:=Join[If[learn=!={},{If[-Plus@@Select[#[[2]],#<0&]>(Length@Select[#[[2]],#1>0&]/.learn)[[2]],False,True]&,
If[(Plus@@Select[#[[2]],#>0&]-Length@Select[#[[2]],#>0&])>(Length@Select[#[[2]],#1>0&]/.learn)[[1]],False,True]&},{}],
If[False,{If[(#[[2]][[cutposi]]=!=ConstantArray[1,Length[cutposi]]),False,True]&},{}]];
lirankmin[_]:=0;
GetSeeds["IBP"][sector_]:=GenSeeds[sector,{0,maxdots},0,rank,filters[learn]];
GetSeeds["LI"][sector_]:=GenSeeds[sector,{0,maxdots},lirankmin[sector],rank,filters[learn]];
GetSeeds["SR"][sector_]:=GenSeeds[sector,{0,0},0,rank,filters[learn]];
GetSeeds["Map"][sector_]:=GenSeeds[sector,{0,maxdots+1},0,rank,filters[maplearn]];
rawmasters=<|BL[BLFTri, {1, 0, 1}] -> {BL[BLFTri, {1, 0, 1}]}, BL[BLFTri, {1, 1, 0}] -> {BL[BLFTri, {1, 1, 0}]}|>;
GetSeeds["SubSym"][sector_]:=Lookup[rawmasters,sector,{}];
GetSeeds["ExtMap"][sector_]:=GenSeeds[sector,{0,maxdots+1},0,rank];
FastGenIds[BLFTri,GetSeeds,"Directory"->"ibps","LaunchKernels"->8,"GetSectors"->GetSectors];
];

Module[{exints,usints,usZeroIntegrals},

exints = {BLInternalEX[1] -> BL[BLFTri, {1, 0, 1}], BLInternalEX[2] -> BL[BLFTri, {1, 1, 0}]};
Export["ibps/exints_def.m",exints];
Export["ibps/ids_BLFTri_exints.mx",(-#[[1]]+#[[2]])&/@exints,"MX"];
Export["ibps/ints_BLFTri_exints.mx",IntegralsIn[exints],"MX"];
usints = {BLInternalUS[2] -> BL[BLFTri, {1, 1, 0}]/(8 - s1) + BL[BLFTri, {1, 2, -1}]/(-8 + s1)};
Export["ibps/usints_def.m",usints];
Export["ibps/ids_BLFTri_usints.mx",(-#[[1]]+#[[2]])&/@usints,"MX"];
Export["ibps/ints_BLFTri_usints.mx",IntegralsIn[usints],"MX"];


If[!({s1, eps}==={}),SerializeFastIds[FileNames["ibps/ids_BLFTri_*.mx"], {}, {s1, eps}, "UserDefinedInts"->(First/@usints),"ExtraInts"->(First/@exints)]];
];
CloseKernels[];Pause[0.1];
Quit[];