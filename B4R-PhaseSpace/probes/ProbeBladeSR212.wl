(* ProbeBladeSR212.wl — Blade 判定 SR212 (2-loop 无质量 sunrise, 5 prop) masters
   2026-08-11, P2。FIDev 手装 IBP 生成器对该拓扑欠定 (756 eqs < 857 ints);
   SR212-5m 的固定 targets 收敛测试给 6 masters (可疑: corner 被约化掉)。
   这里对无质量 SR212 用 Blade 判定。
*)
Get["/home/ykm/work-knowledge/Projects/blade/Blade.wl"];

pd = {l1^2, (l1 + p)^2, l2^2, (l2 + p)^2, (l1 + l2 + p)^2};
lm = {l1, l2};
em = {p};
cons = {};
sprule = {p^2 -> s};
sector = {1, 1, 1, 1, 1};

BLFamilyDefine[BLFSR212, 4 - 2 eps, pd, lm, em, cons, sprule, sector, {}];
Print["[probe] SR212 family defined"];

targets = {
    {1, 1, 1, 1, 1},                 (* top corner *)
    {2, 1, 1, 1, 1}, {1, 1, 1, 1, 2},(* dots *)
    {0, 1, 1, 1, 1}, {1, 0, 1, 1, 1}, {1, 1, 0, 1, 1}, (* subsector corners *)
    {1, 1, 1, 0, 1}, {1, 1, 1, 1, 0}
};
red = TimeConstrained[
    BLReduce[Blade`BL[BLFSR212, #] & /@ targets], 7200, $Aborted];
If[red === $Aborted,
    Print["[probe] BLReduce TIMEOUT"];
,
    Print["[probe] rules:"];
    Do[Print["  ", targets[[i]], " -> ", red[[i]]], {i, Length[targets]}];
];
Print["[probe] DONE"];
