(* sr212_blade_bench_local.wl — SR212m3 Blade 对照 (本机路径版) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
kin = {s -> 3, msq -> 1};
top = Topology["SR212m3"];

(* 与 NeatIBP 相同的目标积分: corner + dot=1 *)
corners = Select[Tuples[{0, 1}, 5], Total[#] >= 1 &];
dot1 = DeleteDuplicates[Flatten[Table[
  If[c[[i]] == 1, ReplacePart[c, i -> 2], Nothing],
  {c, corners}, {i, 5}], 1]];
targets = Map["j"[fam, Sequence @@ #] &, Join[corners, dot1]];
Print["目标数: ", Length[targets], " (corner ", Length[corners], " + dot1 ", Length[dot1], ")"];

(* ── 阶段 1: master 发现 (BladeMasters) ── *)
t0 = AbsoluteTime[];
masters = TimeConstrained[BladeMasters[top, "Numeric" -> kin], 3600, $Aborted];
t1 = AbsoluteTime[] - t0;
If[masters === $Aborted || masters === $Failed, Print["BladeMasters FAILED"]; Quit[]];
Print["[Blade] master 发现: ", t1, " s   masters 数: ", Length[masters]];
Print["  masters: ", ToString[Rest[List @@ #] & /@ masters, InputForm]];

(* ── 阶段 2: 目标约化 (指定 masters) ── *)
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, targets, masters, "Numeric" -> kin], 7200, $Aborted];
t2 = AbsoluteTime[] - t0;
If[res === $Aborted || !AssociationQ[res], Print["BladeReduce FAILED"]; Quit[]];
Print["[Blade] 目标约化: ", t2, " s   规则数: ", Length[res["Rules"]]];

(* 保存 *)
DumpSave["/home/ykm/work-knowledge/Projects/B4R/B4R-Dimension/data/sr212_bench_blade.mx", {targets, masters, res}];
Print["saved sr212_bench_blade.mx"];
Print["DONE"];
Quit[];
