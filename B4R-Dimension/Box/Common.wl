(* Box/Common.wl — BOX 家族共用定义 (2026-08-15 从 13 脚本提取) *)
Get["../Common/B4RCommon.wl"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kin = {m1 -> 1, m2 -> 2, m3 -> 3, m4 -> 4, M1 -> 1, M2 -> 2, M3 -> 3, M4 -> 4, s -> 5, t -> 6};
coeffVec[t_] := Table[Coefficient[rulesA[t], m] /. normD, {m, masters}];
