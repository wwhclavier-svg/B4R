(* ProbeBladeBub00.wl — learn Blade output structure on the massless bubble *)
Get["/home/ykm/work-knowledge/Projects/blade/Blade.wl"];
Print["Blade loaded. Context check: ", Context[BLFamilyDefine]];

family = bub00;
dimension = 4 - 2 eps;
loop = {k1};
leg = {p1};
conservation = {};
replacement = {p1^2 -> s};
propagator = {k1^2, (k1 - p1)^2};
topsector = {1, 1};
numeric = {};

BLFamilyDefine[family, dimension, propagator, loop, leg, conservation,
    replacement, topsector, numeric];
Print["Family defined."];

res = TimeConstrained[BLDifferentialEquation[{s}, "PreferredMI" -> "Dot"], 600, $Aborted];
If[res === $Aborted,
    Print["BLDifferentialEquation TIMEOUT"];
,
    {masters, invs, diffeq} = res;
    Print["masters: ", masters];
    Print["invs: ", invs];
    Print["diffeq dims: ", Dimensions[diffeq]];
    Print["diffeq: ", diffeq];
];

(* also try maximal-cut masters (no PreferredMI) *)
res2 = TimeConstrained[BLDifferentialEquation[{s}], 600, $Aborted];
If[res2 =!= $Aborted,
    Print["--- default (maxcut) ---"];
    Print["masters: ", res2[[1]]];
    Print["diffeq: ", res2[[3]]];
];

(* BLReduce probe: reduce j[1,2] *)
red = TimeConstrained[BLReduce[{BL[family, {1, 2}], BL[family, {1, 3}]}], 600, $Aborted];
If[red =!= $Aborted,
    Print["BLReduce j[1,2]: ", red[[1]]];
    Print["BLReduce j[1,3]: ", red[[2]]];
    Print["Blade masters: ", BLFamilyInf[family]["Masters"]];
];
Print["probe done."];
