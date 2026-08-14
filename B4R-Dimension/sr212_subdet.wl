(* 计算 {1,3,4,5,6} 子阵的可逆性 (raising C 与 lowering L) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

idx = {1,3,4,5,6};

(* lowering L *)
Get["sr212_lowering_drr.mx"];
Ld = (LM /. FIDev`FIDRR`Private`d -> d) /. {msq -> 1, s -> 3/2};
Ls = Ld[[idx, idx]];
detL = Together[Det[Ls]];
Print["=== Lowering L, submatrix {1,3,4,5,6} ==="];
Print["L[1,1] = ", Together[Ld[[1,1]]]];
Print["det(L[{1,3,4,5,6}]) = ", Factor[detL]];
Print["  d 零点: ", Solve[detL == 0, d]];
Print["  d 极点: ", Solve[Denominator[detL] == 0, d]];

(* raising C: 连通行来自 BladeReduce, 行1 用解析 *)
Get["sr212_raising_subgraph2.mx"];
Cd = CdNew /. {msq -> 1, s -> 3/2};
Cd[[1,1]] = (d - 2)^2/4;   (* 解析 tadpole^2 *)
Cs = Cd[[idx, idx]];
detC = Together[Det[Cs]];
Print["\n=== Raising C, submatrix {1,3,4,5,6} ==="];
Print["C[1,1] = ", Together[Cd[[1,1]]]];
Print["det(C[{1,3,4,5,6}]) = ", Factor[detC]];
Print["  d 零点: ", Solve[detC == 0, d]];
Print["  d 极点: ", Solve[Denominator[detC] == 0, d]];

(* 分块行列式 *)
Print["\n=== 分块 ==="];
Print["det({M3,M4}) of L = ", Factor[Together[Det[Ld[[{3,4},{3,4}]]]]]];
Print["det({M5,M6}) of L = ", Factor[Together[Det[Ld[[{5,6},{5,6}]]]]]];
Print["det({M3,M4}) of C = ", Factor[Together[Det[Cd[[{3,4},{3,4}]]]]]];
Print["det({M5,M6}) of C = ", Factor[Together[Det[Cd[[{5,6},{5,6}]]]]]];
DumpSave["sr212_subdet.mx", {detL, detC, Ls, Cs}];
Print["\nSaved sr212_subdet.mx"];
Print["DONE"];
