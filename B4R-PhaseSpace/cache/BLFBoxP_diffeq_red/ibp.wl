AppendTo[$Path,"/home/ykm/blade-clean/BLAddOns/BladeIBP"];
AppendTo[$Path,"/usr/local/src/fflow/finiteflow-master/mathlink"];
AppendTo[$LibraryPath,"/usr/local/src/fflow/finiteflow-master"];
If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName//SetDirectory;
<<BladeIBP.m;
<<FiniteFlow.m
<<topology.wl;
IntegralOrdering = 1;
CreateDirectory["results"];
Put[ZeroSectors[BLFBoxP],"results/zerosectors"];
If[NonZeroSectors[BLFBoxP]==={}, Print["this family is trivial."];Quit[]];

Module[{rank,maxdots,GetSectors,GetSeeds,cutposi,learn,maplearn,filters,prefix,famcount,selectedfiles,lirankmin,rawmasters},

rank=2;
maxdots=1;
GetSectors=Automatic;
cutposi=Position[{0, 0, 0, 0},1]//Flatten;
learn={4 -> {1, 2}, 3 -> {1, 2}, 2 -> {1, 2}, _ -> {1, 2}};
maplearn=Map[{1,0}+#&,learn//Association]//Normal;
filters[learn_]:=Join[If[learn=!={},{If[-Plus@@Select[#[[2]],#<0&]>(Length@Select[#[[2]],#1>0&]/.learn)[[2]],False,True]&,
If[(Plus@@Select[#[[2]],#>0&]-Length@Select[#[[2]],#>0&])>(Length@Select[#[[2]],#1>0&]/.learn)[[1]],False,True]&},{}],
If[False,{If[(#[[2]][[cutposi]]=!=ConstantArray[1,Length[cutposi]]),False,True]&},{}]];
lirankmin[_]:=0;
GetSeeds["IBP"][sector_]:=GenSeeds[sector,{0,maxdots},0,rank,filters[learn]];
GetSeeds["LI"][sector_]:=GenSeeds[sector,{0,maxdots},lirankmin[sector],rank,filters[learn]];
GetSeeds["SR"][sector_]:=GenSeeds[sector,{0,0},0,rank,filters[learn]];
GetSeeds["Map"][sector_]:=GenSeeds[sector,{0,maxdots+1},0,rank,filters[maplearn]];
rawmasters=<|BL[BLFBoxP, {1, 1, 1, 1}] -> {BL[BLFBoxP, {1, 1, 1, 1}]}, BL[BLFBoxP, {0, 0, 1, 1}] -> {BL[BLFBoxP, {0, 0, 1, 1}]}, BL[BLFBoxP, {0, 1, 1, 0}] -> {BL[BLFBoxP, {0, 1, 1, 0}]}, BL[BLFBoxP, {1, 0, 0, 1}] -> {BL[BLFBoxP, {1, 0, 0, 1}]}, BL[BLFBoxP, {1, 1, 0, 0}] -> {BL[BLFBoxP, {1, 1, 0, 0}]}|>;
GetSeeds["SubSym"][sector_]:=Lookup[rawmasters,sector,{}];
GetSeeds["ExtMap"][sector_]:=GenSeeds[sector,{0,maxdots+1},0,rank];
FastGenIds[BLFBoxP,GetSeeds,"Directory"->"ibps","LaunchKernels"->8,"GetSectors"->GetSectors];
];

Module[{exints,usints,usZeroIntegrals},

exints = {BLInternalEX[1] -> BL[BLFBoxP, {1, 1, 1, 1}], BLInternalEX[2] -> BL[BLFBoxP, {0, 0, 1, 1}], BLInternalEX[3] -> BL[BLFBoxP, {0, 1, 1, 0}], BLInternalEX[4] -> BL[BLFBoxP, {1, 0, 0, 1}], BLInternalEX[5] -> BL[BLFBoxP, {1, 1, 0, 0}]};
Export["ibps/exints_def.m",exints];
Export["ibps/ids_BLFBoxP_exints.mx",(-#[[1]]+#[[2]])&/@exints,"MX"];
Export["ibps/ints_BLFBoxP_exints.mx",IntegralsIn[exints],"MX"];
usints = {BLInternalUS[1] -> ((-5 + 6*s)*BL[BLFBoxP, {0, 1, 1, 2}])/(2*(2 - 5*s + 3*s^2)) + ((-5 + 6*s)*BL[BLFBoxP, {0, 1, 2, 1}])/(2*(2 - 5*s + 3*s^2)) + ((-5 + 6*s)*BL[BLFBoxP, {0, 2, 1, 1}])/(2*(2 - 5*s + 3*s^2)) - (s*BL[BLFBoxP, {1, 0, 1, 2}])/(2*(-1 + s)*(-2 + 3*s)) - (s*BL[BLFBoxP, {1, 0, 2, 1}])/(2*(-1 + s)*(-2 + 3*s)) + ((3 - 4*s)*BL[BLFBoxP, {1, 1, 0, 2}])/(2*(2 - 5*s + 3*s^2)) + ((5 - 6*s)*BL[BLFBoxP, {1, 1, 1, 1}])/(2*(2 - 5*s + 3*s^2)) + ((-1 + 2*s)*BL[BLFBoxP, {1, 1, 1, 2}])/(2*(-1 + s)) + ((2 - s)*BL[BLFBoxP, {1, 1, 2, 0}])/(2*(2 - 5*s + 3*s^2)) + BL[BLFBoxP, {1, 1, 2, 1}]/(2*(-1 + s)) + ((3 - 4*s)*BL[BLFBoxP, {1, 2, 0, 1}])/(2*(2 - 5*s + 3*s^2)) + ((2 - s)*BL[BLFBoxP, {1, 2, 1, 0}])/(2*(2 - 5*s + 3*s^2)) + ((3 - 2*s)*BL[BLFBoxP, {1, 2, 1, 1}])/(2*(-1 + s)), BLInternalUS[2] -> ((-5 + 6*s)*BL[BLFBoxP, {-1, 0, 1, 2}])/(2*(2 - 5*s + 3*s^2)) + ((-5 + 6*s)*BL[BLFBoxP, {-1, 0, 2, 1}])/(2*(2 - 5*s + 3*s^2)) - (s*BL[BLFBoxP, {0, -1, 1, 2}])/(2*(-1 + s)*(-2 + 3*s)) - (s*BL[BLFBoxP, {0, -1, 2, 1}])/(2*(-1 + s)*(-2 + 3*s)) - (5*BL[BLFBoxP, {0, 0, 1, 1}])/(2*(-2 + 3*s)) + ((-1 + 2*s)*BL[BLFBoxP, {0, 0, 1, 2}])/(2*(-1 + s)) + BL[BLFBoxP, {0, 0, 2, 1}]/(2*(-1 + s)), BLInternalUS[3] -> ((-5 + 6*s)*BL[BLFBoxP, {-1, 1, 2, 0}])/(2*(2 - 5*s + 3*s^2)) + ((-5 + 6*s)*BL[BLFBoxP, {-1, 2, 1, 0}])/(2*(2 - 5*s + 3*s^2)) + ((3 - 5*s)*BL[BLFBoxP, {0, 1, 1, 0}])/(2*(2 - 5*s + 3*s^2)) + ((2 - s)*BL[BLFBoxP, {0, 1, 2, -1}])/(2*(2 - 5*s + 3*s^2)) + BL[BLFBoxP, {0, 1, 2, 0}]/(2*(-1 + s)) + ((2 - s)*BL[BLFBoxP, {0, 2, 1, -1}])/(2*(2 - 5*s + 3*s^2)) + ((3 - 2*s)*BL[BLFBoxP, {0, 2, 1, 0}])/(2*(-1 + s)), BLInternalUS[4] -> -1/2*(s*BL[BLFBoxP, {1, -1, 0, 2}])/((-1 + s)*(-2 + 3*s)) + ((3 - 4*s)*BL[BLFBoxP, {1, 0, -1, 2}])/(2*(2 - 5*s + 3*s^2)) + ((2 - s)*BL[BLFBoxP, {1, 0, 0, 1}])/(2*(2 - 5*s + 3*s^2)) + ((-1 + 2*s)*BL[BLFBoxP, {1, 0, 0, 2}])/(2*(-1 + s)), BLInternalUS[5] -> -1/2*(s*BL[BLFBoxP, {1, 1, 0, 0}])/((-1 + s)*(-2 + 3*s)) + ((3 - 4*s)*BL[BLFBoxP, {1, 2, -1, 0}])/(2*(2 - 5*s + 3*s^2)) + ((2 - s)*BL[BLFBoxP, {1, 2, 0, -1}])/(2*(2 - 5*s + 3*s^2)) + ((3 - 2*s)*BL[BLFBoxP, {1, 2, 0, 0}])/(2*(-1 + s))};
Export["ibps/usints_def.m",usints];
Export["ibps/ids_BLFBoxP_usints.mx",(-#[[1]]+#[[2]])&/@usints,"MX"];
Export["ibps/ints_BLFBoxP_usints.mx",IntegralsIn[usints],"MX"];


If[!({s, eps}==={}),SerializeFastIds[FileNames["ibps/ids_BLFBoxP_*.mx"], {t -> 2, u -> 1}, {s, eps}, "UserDefinedInts"->(First/@usints),"ExtraInts"->(First/@exints)]];
];
CloseKernels[];Pause[0.1];
Quit[];