(* sr212_blade_bench.wl — Blade 对照: SR212m3, 111 目标 (corner+dot=1), 分阶段 + 端到端计时 *)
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
targets = Map[j[fam, Sequence @@ #] &, Join[corners, dot1]];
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
Print["[Blade] 目标约化 (指定 8 masters): ", t2, " s   规则数: ", Length[res["Rules"]]];

(* ── 端到端: 不带 masters, Blade 自动发现 + 约化 ── *)
t0 = AbsoluteTime[];
resE2E = TimeConstrained[BladeReduce[top, targets, "Numeric" -> kin], 7200, $Aborted];
t3 = AbsoluteTime[] - t0;
If[resE2E === $Aborted || !AssociationQ[resE2E], Print["BladeReduce E2E FAILED"]; Quit[]];
Print["[Blade] 端到端 (自动 masters): ", t3, " s   masters 数: ", Length[resE2E["Masters"]],
  "   规则数: ", Length[resE2E["Rules"]]];
Print["  自动 masters: ", ToString[Rest[List @@ #] & /@ resE2E["Masters"], InputForm]];

(* 保存 *)
DumpSave["sr212_bench_blade.mx", {targets, masters, res, resE2E}];
Print["saved sr212_bench_blade.mx"];

(* ── 一致性检查: 两种 Blade 结果的规则是否一致 ── *)
rules1 = Association[(#[[1]] -> #[[2]]) & /@ res["Rules"]];
rules2 = Association[(#[[1]] -> #[[2]]) & /@ resE2E["Rules"]];
common = Intersection[Keys[rules1], Keys[rules2]];
bad = Select[common, Together[rules1[#] - rules2[#]] =!= 0 &];
Print["两结果共同目标: ", Length[common], "/", Length[targets], "  不一致: ", Length[bad]];

(* 也对照已知 8-master 基 (与 NeatIBP MI 对比用) *)
Print["已知 8 masters (手工): ",
  ToString[{{1,0,1,0,0},{1,1,1,0,0},{0,1,0,1,1},{0,1,-1,1,1},{1,0,1,0,1},{1,-1,1,-1,1},{1,1,1,1,0},{1,1,1,1,1}}, InputForm]];
Print["DONE"];
Quit[];
