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
PFIDev = BaikovPolynomial[Topology["SR212m3"]];

(* 正确映射: FIDev Private z -> x *)
PFIDevX = PFIDev /. FIDev`FIRep`Private`z[i_] :> Subscript[x, i];
diff = Expand[Pstd - PFIDevX];
Print["Pstd - PFIDev(映射后) 项数: ", Length[diff]];
Print["一致? ", Simplify[diff === 0]];
If[diff =!= 0, Print["前 5 项差值: ", Take[diff, 5]]];
