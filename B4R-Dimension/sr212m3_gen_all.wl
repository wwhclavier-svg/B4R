(* sr212m3_gen_all.wl — SR212m3 全数据生成 (本机路径版)
   输出 (DumpSave 到 data/):
     sr212m3_masters.mx  — {masters, targets, rulesAssoc}
     sr212m3_R.mx        — raising DRR R(d) (FIDev DimensionalRecurrence, Method->Blade)
     sr212m3_L.mx        — lowering DRR L(d)
*)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
dataDir = "/home/ykm/work-knowledge/Projects/B4R/B4R-Dimension/data";
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
kin = {s -> 3, msq -> 1};
top = Topology["SR212m3"];

(* 目标: corner + dot=1 (与 NeatIBP 相同) *)
corners = Select[Tuples[{0, 1}, 5], Total[#] >= 1 &];
dot1 = DeleteDuplicates[Flatten[Table[
  If[c[[i]] == 1, ReplacePart[c, i -> 2], Nothing],
  {c, corners}, {i, 5}], 1]];
targets = Map["j"[fam, Sequence @@ #] &, Join[corners, dot1]];
Print["目标数: ", Length[targets]];

(* ── 1+2. 端到端约化: Blade 自动发现 masters + 目标约化 ── *)
masterCache = FileNameJoin[{dataDir, "sr212m3_masters.mx"}];
If[FileExistsQ[masterCache],
  Get[masterCache];   (* 恢复 {masters, targets, rulesAssoc} *)
  Print["[1+2] 读缓存: masters ", Length[masters], ", 规则 ", Length[rulesAssoc]],
  t0 = AbsoluteTime[];
  res = TimeConstrained[BladeReduce[top, targets, "Numeric" -> kin], 7200, $Aborted];
  If[res === $Aborted || !AssociationQ[res], Print["BladeReduce FAILED"]; Quit[]];
  masters = res["Masters"];
  rulesAssoc = Association[(#[[1]] -> #[[2]]) & /@ res["Rules"]];
  Print["[1+2] 约化 (", Round[AbsoluteTime[] - t0], " s), masters: ", Length[masters],
    ": ", ToString[Rest[List @@ #] & /@ masters, InputForm], ", 规则: ", Length[rulesAssoc]];
  DumpSave[masterCache, {masters, targets, rulesAssoc}];
  Print["saved sr212m3_masters.mx"]];

(* ── 3. raising DRR ── *)
t0 = AbsoluteTime[];
seeds = Rest /@ (List @@ # & /@ masters);
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds,
  Direction -> "Raising", Method -> "Blade"], 5400, $Aborted];
If[drR === $Aborted || !AssociationQ[drR], Print["RAISING FAILED: ", drR]; Quit[]];
Print["[3] drR Keys: ", Keys[drR]];
(* Blade 路径返回 CMatrix; Native 路径返回 RaisingDRRMatrix *)
If[KeyExistsQ[drR, "RaisingDRRMatrix"],
  R = drR["RaisingDRRMatrix"] /. {"d" :> d, d :> d},
  If[KeyExistsQ[drR, "CMatrix"],
    R = drR["CMatrix"] /. {"d" :> d, d :> d},
    Print["RAISING: 无矩阵 key"]; Quit[]]];
Print["[3] R(d) (", Round[AbsoluteTime[] - t0], " s), 尺寸: ", Dimensions[R]];
DumpSave[FileNameJoin[{dataDir, "sr212m3_R.mx"}], R];
Print["saved sr212m3_R.mx"];

(* ── 4. lowering DRR ── *)
t0 = AbsoluteTime[];
drL = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds,
  Direction -> "Lowering", Method -> "Blade"], 5400, $Aborted];
If[drL === $Aborted || !AssociationQ[drL], Print["LOWERING FAILED: ", drL]; Quit[]];
Print["[4] drL Keys: ", Keys[drL]];
If[KeyExistsQ[drL, "LoweringDRRMatrix"],
  L = drL["LoweringDRRMatrix"] /. {"d" :> d, d :> d},
  If[KeyExistsQ[drL, "CMatrix"],
    L = drL["CMatrix"] /. {"d" :> d, d :> d},
    Print["LOWERING: 无矩阵 key"]; Quit[]]];
Print["[4] L(d) (", Round[AbsoluteTime[] - t0], " s), 尺寸: ", Dimensions[L]];
DumpSave[FileNameJoin[{dataDir, "sr212m3_L.mx"}], L];
Print["saved sr212m3_L.mx"];

(* ── 5. closure 检查: R(d+2)·L(d) = I ── *)
Print["closure R(d+2)L(d)=I: ", Quiet[AllTrue[Flatten[
  Together[(R /. d -> d + 2) . L - IdentityMatrix[Length[masters]]]], # === 0 &]]];
Print["DONE"];
Quit[];
