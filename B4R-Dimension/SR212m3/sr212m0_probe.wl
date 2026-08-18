(* sr212m0_probe.wl — 无质量 SR212: Blade 2-master 基重建 2x2 raising/lowering DRR *)
(* 2026-08-15 修正: 原"用户基={corner} 1x1"前提失败——Blade 判 2 masters
   ({1,0,1,0,1} sunset + {1,1,1,1,0} 双泡泡), corner 可约化, CM 退化为 1x2 非方。
   按 TB123 先例改用 effMaster 基重建方阵。 *)
Off[General::shdw];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

SetTopology["SR212m0", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2, (l1 + p)^2, l2^2, (l2 + p)^2, (l1 + l2 + p)^2},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 1, 1, 1, 1}
]];
fam = "SR212m0";
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kin = {s -> 3/2};
top = Topology["SR212m0", kin];

Print["=== [1] Blade 2-master 基 raising DRR ==="];
masters = {"j"[fam, 1, 0, 1, 0, 1], "j"[fam, 1, 1, 1, 1, 0]};
seeds = {{1, 0, 1, 0, 1}, {1, 1, 1, 1, 0}};
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds,
  Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[!AssociationQ[drR] || !KeyExistsQ[drR, "RaisingDRRMatrix"], Print["raising FAILED: ", drR]; Quit[]];
CM = drR["RaisingDRRMatrix"] /. normD;
effM = drR["BladeMasters"];
Print["CM dims: ", Dimensions[CM], "  effM: ", Length[effM]];
Print["C[1,1](d) = ", Together[CM[[1, 1]]]];
DumpSave["sr212m0_drr_raising.mx", {CM, masters, effM, drR}];
Print["Saved sr212m0_drr_raising.mx"];

Print["\n=== [2] lowering DRR ==="];
drL = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds,
  Direction -> "Lowering", Method -> "Blade"], 7200, $Aborted];
If[!AssociationQ[drL] || !KeyExistsQ[drL, "LoweringDRRMatrix"], Print["lowering FAILED: ", drL]; Quit[]];
LM = drL["LoweringDRRMatrix"] /. normD;
effL = drL["BladeMasters"];
Print["LM dims: ", Dimensions[LM], "  effL: ", Length[effL]];
Print["L[1,1](d) = ", Together[LM[[1, 1]]]];
DumpSave["sr212m0_drr_lowering.mx", {LM, masters, effL, drL}];
Print["Saved sr212m0_drr_lowering.mx"];
Print["DONE"];
