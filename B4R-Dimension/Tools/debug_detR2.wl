(* debug_detR2.wl — 精简诊断 det R *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["../TB123/tb123_drr.mx"];
Print["CM dims: ", Dimensions[CM]];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
detR = Det[CMd];
Print["detR contains d: ", !FreeQ[detR, d]];
Print["detR degree in d: ", Exponent[detR, d]];
(* 数值抽查 detR 是否恒零 *)
vals = Table[{dd, N[detR /. {d -> dd, s -> 3, s1 -> 2, s2 -> 4}]}, {dd, {5/2, 7/2, 9/2, 11/2}}];
Print["detR numeric: ", vals];
(* 因子分解, 只打印 d-相关因子 *)
fac = Factor[detR];
Print["fac contains d: ", !FreeQ[fac, d]];
Print["fac d-factor: ", Select[FactorList[fac][[All, 1]], ! FreeQ[#, d] &]];
