(* ASCII probe v2: Blade on 1-loop Box family, Blade-native kinematics
   scalar products given directly; p4 = -p1-p2-p3
*)
Get["/home/ykm/work-knowledge/Projects/blade/Blade.wl"];
Print["[probe] Blade loaded"];

pd = {k1^2, (k1 - p1)^2, (k1 - p1 - p2)^2, (k1 + p4)^2};
lm = {k1}; em = {p1, p2, p3, p4}; cons = {p4 -> -p1 - p2 - p3};
sprule = {
    p1^2 -> s, p2^2 -> t, p3^2 -> u,
    p1*p2 -> (-s - t)/2, p2*p3 -> (-t - u)/2, p1*p3 -> (2 t - s - u)/2};
sector = {1, 1, 1, 1};
numeric = {t -> 2, u -> 1};
Print["[probe] sprule: ", sprule];

Blade`BLFamilyDefine[BLFBox2, 4 - 2 eps, pd, lm, em, cons, sprule, sector, numeric];
Print["[probe] family defined"];

res = TimeConstrained[Blade`BLDifferentialEquation[{s}, "PreferredMI" -> "Dot"], 1800, $Aborted];
If[res === $Aborted, Print["[probe] BLDifferentialEquation timed out"]; Abort[]];
Print["[probe] result head: ", Head[res]];
If[MatchQ[res, {_, _, _}],
    Print["[probe] masters: ", res[[1]]];
    Print["[probe] invs: ", res[[2]]];
    Print["[probe] diffeq dims: ", Dimensions[res[[3]]]];
    Print["[probe] diffeq[[1]] (d/ds): ", MatrixForm[res[[3, 1]]]];
];

If[MatchQ[res, {_, _, _}],
    red = TimeConstrained[Blade`BLReduce[{Blade`BL[BLFBox2, {1, 1, 1, 2}],
                                          Blade`BL[BLFBox2, {2, 1, 1, 1}]}], 1800, $Aborted];
    Print["[probe] BLReduce j[1,1,1,2], j[2,1,1,1] = ", red];
];
Print["[probe] DONE"];
