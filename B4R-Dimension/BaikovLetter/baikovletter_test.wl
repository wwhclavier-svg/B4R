(* 用 LandauTools/BaikovLetter 生成 sunrise 的标准 Baikov 表示, 与 FIDev 对比 *)
Off[General::shdw];
SetDirectory["/home/ykm/work-knowledge/Projects/LandauTools/Baikovletter"];
Get["BaikovAll.wl"];
Get["BaikovLetter.wl"];
ResetDirectory[];

dlist = {PD[l1, 0, -msq], PD[l1, p, 0], PD[l2, 0, -msq], PD[l2, p, 0], PD[l1 + l2, p, -msq]};
kinerep = {SProd[p, p] -> s};
krep = Join[BaikovTrans[dlist /. kinerep][[2]], kinerep];
Print["krep (", Length[krep], " rules): ", krep];

intStd = BaikovRep[dlist, {l1, l2}, {p}, Abst -> True];
Print["\nBaikovRep output structure:"];
Print["  Head: ", Head[intStd], "  parts: ", If[ListQ[intStd], Length[intStd], "N/A"]];
Print["  intStd = ", Short[InputForm[intStd], 3]];
