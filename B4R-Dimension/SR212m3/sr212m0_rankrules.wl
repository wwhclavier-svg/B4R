(* sr212m0_rankrules.wl — 无质量 SR212 rank(ISP 负指标)目标约化规则 *)
(* 输出: sr212m0_rankrules.mx ({rankRules, mastersR, rankTargets}) *)
Off[General::shdw];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

SetTopology["SR212m0", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2, (l1 + p)^2, l2^2, (l2 + p)^2, (l1 + l2 + p)^2},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 1, 1, 1, 1}
]];
fam = "SR212m0";
kin = {s -> 3/2};
top = Topology["SR212m0", kin];

(* rank 目标: 负指标在传播子位置 = 分子插入。rank = 负指标绝对值之和 *)
rankTargets = {
  "j"[fam, 1, -1, 1, 1, 1],   (* rank 1 *)
  "j"[fam, 1, 1, 1, -1, 1],
  "j"[fam, 1, -1, 1, -1, 1],  (* rank 2 *)
  "j"[fam, 1, -2, 1, 1, 1],
  "j"[fam, 1, 1, 1, 1, -2],
  "j"[fam, 1, -1, 1, -2, 1],  (* rank 3 (用户例) *)
  "j"[fam, 1, -2, 1, -1, 1],
  "j"[fam, 1, -3, 1, 1, 1],
  "j"[fam, 1, -2, 1, -2, 1],  (* rank 4 *)
  "j"[fam, 1, -1, 1, -3, 1],
  "j"[fam, 2, -1, 1, -1, 1],  (* dot=1 + rank=2 混合 *)
  "j"[fam, 2, -1, 1, -2, 1]   (* dot=1 + rank=3 混合 *)
};
Print["rank 目标数: ", Length[rankTargets]];

t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, rankTargets, "Numeric" -> kin], 5400, $Aborted];
If[res === $Aborted || ! AssociationQ[res], Print["BladeReduce FAILED/TIMEOUT: ", res]; Quit[]];
rankRules = res["Rules"];
mastersR = res["Masters"];
Print["elapsed: ", Round[AbsoluteTime[] - t0], " s   masters: ", Length[mastersR]];
Print["masters: ", Rest /@ (List @@ # & /@ mastersR)];
Print["规则数: ", Length[rankRules]];
DumpSave["sr212m0_rankrules.mx", {rankRules, mastersR, rankTargets}];
Print["Saved sr212m0_rankrules.mx"];
Print["DONE"];
