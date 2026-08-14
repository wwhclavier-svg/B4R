(* SR212m3 最终回归: 当前 BladeDRR.wl (含 MastersRules 展开 + 调试打印) vs 修复前 v2 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
(* 先读旧 v2 (修复前): Get 恢复符号 CM, masters, effR, drR *)
Get["sr212m3_drr8_v2.mx"];
CMold = CM; effRold = effR;
Print["旧 v2: dims ", Dimensions[CMold], "  effR len ", Length[effRold]];
(* 用当前 BladeDRR 重跑 raising *)
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};
seeds = Rest /@ (List @@ # & /@ masters);
drR = TimeConstrained[DimensionalRecurrence[Topology["SR212m3"], fam, masters, seeds,
      Direction -> "Raising", Method -> "Blade"], 3600, $Aborted];
If[drR === $Aborted || !AssociationQ[drR], Print["raising FAILED"]; Quit[]];
CMnew = drR["CMatrix"];
effMnew = drR["BladeMasters"];
Print["新 (当前代码): dims ", Dimensions[CMnew], "  effM len ", Length[effMnew]];
(* 数值比较: 任意上下文符号统一数值化 *)
num[M_] := (M /. {x_Symbol /; SymbolName[x] === "msq" -> 1,
                   x_Symbol /; SymbolName[x] === "s" -> 3/2,
                   x_Symbol /; SymbolName[x] === "d" -> 17/5}) // N;
diff = num[CMnew] - num[CMold];
Print["max|CM(当前) - CM(v2修复前)| = ", Max[Abs[diff]]];
Print["  无回归 (max < 10^-6)? ", Max[Abs[diff]] < 10^-6];
Print["det(新, d=17/5) = ", Det[num[CMnew]], "   det(旧) = ", Det[num[CMold]]];
Print["effM(当前) == effR(v2)? ", effMnew === effRold];
(* 闭合检查 (当前代码完整性) *)
Id = IdentityMatrix[8];
P = N[(CMnew /. {x_Symbol /; SymbolName[x] === "msq" -> 1,
                  x_Symbol /; SymbolName[x] === "s" -> 3/2,
                  x_Symbol /; SymbolName[x] === "d" -> 19} )
     . (LMold /. {x_Symbol /; SymbolName[x] === "msq" -> 1,
                  x_Symbol /; SymbolName[x] === "s" -> 3/2,
                  x_Symbol /; SymbolName[x] === "d" -> 17}) - Id];
Print["(仅 raising 数据, 闭合需 lowering — 跳过)  done"];
Quit[];
