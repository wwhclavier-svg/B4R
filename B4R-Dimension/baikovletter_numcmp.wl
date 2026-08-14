Off[General::shdw];
SetDirectory["/home/ykm/work-knowledge/Projects/LandauTools/Baikovletter"];
Get["BaikovAll.wl"];
Get["BaikovLetter.wl"];
ResetDirectory[];
dlist = {PD[l1, 0, -msq], PD[l1, p, 0], PD[l2, 0, -msq], PD[l2, p, 0], PD[l1 + l2, p, -msq]};
kinerep = {SProd[p, p] -> s};
krep = Join[BaikovTrans[dlist /. kinerep][[2]], kinerep];
Pstd = GramDet[{l1, l2, p}] /. krep // Expand;

$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
PFIDev = BaikovPolynomial[Topology["SR212m3"]] /. FIDev`FIRep`Private`z[i_] :> Subscript[x, i];

(* 数值对比: 随机代入 msq, s, x1..x5 *)
vals = {msq -> 1, s -> 3/2, Subscript[x,1]->1.3, Subscript[x,2]->-0.7, Subscript[x,3]->0.5, Subscript[x,4]->2.1, Subscript[x,5]->-1.9};
v1 = N[Pstd /. vals];
v2 = N[PFIDev /. vals];
Print["Pstd(数值) = ", v1];
Print["PFIDev(数值) = ", v2];
Print["差值 = ", v1 - v2];
Print["一致? ", Abs[v1 - v2] < 10^-10];
