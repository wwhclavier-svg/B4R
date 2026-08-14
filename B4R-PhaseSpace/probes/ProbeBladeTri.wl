(* ProbeBladeTri.wl — Blade 对 Tri top sector 的归属性探测 (2026-08-11)
   问题: BLDifferentialEquation 只给 2 个 bubble masters {j[1,1,0], j[1,0,1]},
   三角形 j[1,1,1] 不在其中。直接 BLReduce j[1,1,1] 看 Blade 是否声称它
   可约化到 bubbles (数学上可疑: 质量三角带 1/eps^2 IR 极点)。
*)
Get["/home/ykm/work-knowledge/Projects/blade/Blade.wl"];

pd = {k1^2, (k1 - p1)^2, (k1 + p2)^2};
lm = {k1};
em = {p1, p2};
cons = {};
sprule = {p1^2 -> s1, p2^2 -> 8, (p1 + p2)^2 -> 0, p1*p2 -> (-8 - s1)/2};
sector = {1, 1, 1};

BLFamilyDefine[BLFTri, 4 - 2 eps, pd, lm, em, cons, sprule, sector, {}];
Print["[probe] family defined"];

(* 直接约化 top sector corner *)
red = TimeConstrained[BLReduce[{Blade`BL[BLFTri, {1, 1, 1}]}], 1200, $Aborted];
Print["[probe] BLReduce j[1,1,1] = ", red];

(* 以及 dotted triangle *)
red2 = TimeConstrained[BLReduce[{Blade`BL[BLFTri, {1, 1, 2}]}], 1200, $Aborted];
Print["[probe] BLReduce j[1,1,2] = ", red2];

Print["[probe] DONE"];
