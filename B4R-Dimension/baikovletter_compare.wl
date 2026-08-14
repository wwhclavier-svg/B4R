(* BaikovLetter 标准 Baikov 多项式 vs FIDev BaikovPolynomial *)
Off[General::shdw];
SetDirectory["/home/ykm/work-knowledge/Projects/LandauTools/Baikovletter"];
Get["BaikovAll.wl"];
Get["BaikovLetter.wl"];
ResetDirectory[];

dlist = {PD[l1, 0, -msq], PD[l1, p, 0], PD[l2, 0, -msq], PD[l2, p, 0], PD[l1 + l2, p, -msq]};
kinerep = {SProd[p, p] -> s};
krep = Join[BaikovTrans[dlist /. kinerep][[2]], kinerep];

(* 标准 Baikov 多项式: Gram 行列式 V(l1,l2,p) 用 Baikov 变量 x 表示 *)
Pstd = GramDet[{l1, l2, p}] /. krep // Expand;
Print["BaikovLetter 标准 Baikov 多项式 P(x) = ", Pstd];

(* FIDev 的 BaikovPolynomial *)
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
PFIDev = BaikovPolynomial[Topology["SR212m3"]];
Print["\nFIDev BaikovPolynomial B(z) = ", PFIDev];

(* 映射 x_i -> z_i 后对比 *)
PFIDevZ = PFIDev /. {z[i_] :> Subscript[x, i]};
diff = Expand[Pstd - PFIDevZ];
Print["\nPstd - PFIDev (x->z 映射后) = ", diff];
Print["一致? ", Simplify[diff === 0]];
