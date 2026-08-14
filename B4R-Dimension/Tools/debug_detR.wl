(* debug_detR.wl — 诊断 det R 的 d 因子结构 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
If[!FileExistsQ["tb123_drr.mx"], Print["NO tb123_drr.mx"]; Quit[]];
Get["../TB123/tb123_drr.mx"];
Print["CM dims: ", Dimensions[CM]];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
Print["CM[[1,1]]: ", CMd[[1,1]]];
detR = Det[CMd];
Print["detR head: ", Head[detR]];
Print["detR contains d: ", !FreeQ[detR, d]];
Print["detR degree in d: ", Exponent[detR, d]];
Print["detR (factor): ", Factor[detR] // Short, "  len=", LeafCount[Factor[detR]]];
