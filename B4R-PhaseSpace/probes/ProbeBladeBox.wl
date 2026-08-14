(* ProbeBladeBox.wl — Blade 判定无质量 Box 族 masters (2026-08-11, P2)
   FIDev 手装后端给出上界 11; 预期扇区间对称后 ~6。
   目标集: top corner + dots + 全部 subsector corners (triangle/bubble)。
*)
Get["/home/ykm/work-knowledge/Projects/blade/Blade.wl"];

pd = {k1^2, (k1 - p1)^2, (k1 - p1 - p2)^2, (k1 - p1 - p2 - p3)^2};
lm = {k1};
em = {p1, p2, p3};
cons = {};
sprule = {p1^2 -> s, p2^2 -> t, p3^2 -> u,
    (p1 + p2)^2 -> 0, (p2 + p3)^2 -> 0,
    (p1 + p2 + p3)^2 -> s + t + u,
    p1*p2 -> (-s - t)/2, p2*p3 -> (-t - u)/2, p1*p3 -> (2 t - s - u)/2};
sector = {1, 1, 1, 1};

BLFamilyDefine[BLFBox, 4 - 2 eps, pd, lm, em, cons, sprule, sector, {}];
Print["[probe] Box family defined"];

targets = {
    {1, 1, 1, 1},              (* top corner *)
    {2, 1, 1, 1}, {1, 1, 1, 2},(* dots *)
    {0, 1, 1, 1}, {1, 0, 1, 1}, {1, 1, 0, 1}, {1, 1, 1, 0},  (* triangle corners *)
    {1, 0, 1, 0}, {0, 1, 0, 1}, {1, 1, 0, 0}                 (* bubble corners *)
};
red = TimeConstrained[
    BLReduce[Blade`BL[BLFBox, #] & /@ targets], 3600, $Aborted];
If[red === $Aborted,
    Print["[probe] BLReduce TIMEOUT"];
,
    Print["[probe] rules:"];
    Do[Print["  ", targets[[i]], " -> ", red[[i]]], {i, Length[targets]}];
];
Print["[probe] DONE"];
